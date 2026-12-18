"""Repack read partitions into a temporary per-junction sparse adjacency list."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import time
import tomllib

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from junctionatlas.source import files
from . import require_staging

DATASETS = ("srav3h", "gtexv2", "tcgav2", "encode1159")
PARTS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "other"]
COORD = "chrom,lo,hi,strand"


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def library(name, scratch):
    source = Path(__file__).with_name(name + ".cpp")
    key = sha(source)[:16]
    if name in ("discovery", "abundance", "concordance"):
        key += sha(source.with_name("reduce.cpp"))[:16]
    lib = scratch / (name + key + ".so")
    if not lib.exists():
        import os

        tmp = lib.with_suffix(f".{os.getpid()}.tmp")
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                "-fopenmp",
                str(source),
                *(["-lgsl", "-lgslcblas"] if name == "discovery" else []),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(lib)
    return ct.CDLL(str(lib))


def ptr(a):
    if not a.flags.c_contiguous:
        raise ValueError("noncontiguous buffer")
    return ct.c_void_p(a.ctypes.data)


def save_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def resumable(target, out, sig):
    try:
        metadata = json.loads((target / "ingest.json").read_text())
        return (
            metadata["inputs"] == sig
            and metadata == json.loads((out / "ingest.json").read_text())
            and (out / "map.parquet").stat().st_size == metadata["map_bytes"]
            and (target / "edges.bin").stat().st_size == metadata["temp_bytes"]
            and (target / "offsets.npy").stat().st_size == metadata["offset_bytes"]
        )
    except (OSError, ValueError, KeyError, TypeError):
        return False


def run(config, root, scratch, part, threads):
    require_staging(root)
    start = time.monotonic()
    target = scratch / part
    target.mkdir(exist_ok=True, parents=True)
    out = root / "base" / part
    out.mkdir(exist_ok=True, parents=True)
    cfg = tomllib.loads(config.read_text())
    for k in ("catalog", "raw"):
        cfg[k] = config.parent / cfg[k]
    sig = {
        "catalog": sha(cfg["catalog"]),
        "version": sha(__file__),
        "native": sha(Path(__file__).with_name("scatter.cpp")),
    }
    done = target / "ingest.json"
    if resumable(target, out, sig):
        return
    done.unlink(missing_ok=True)
    c = duckdb.connect(
        str(cfg["catalog"]),
        read_only=True,
        config={"threads": threads, "memory_limit": "12GB"},
    )
    paths = {d: files(c, cfg, d, part) for d in DATASETS}
    cond = (
        "chrom not in (" + ",".join(repr(p) for p in PARTS[:-1]) + ")"
        if part == "other"
        else f"chrom='{part}'"
    )
    # include reference-only introns, needed for missing paths and annotation
    inputs = [
        f"""select chromosome chrom,start lo,"end" hi,strand,
        {i} as src,snaptron_id sid,samples_count n,coverage_sum total,
        upper(left_motif||'-'||right_motif) raw_motif from '{p["junction"]}'"""
        for i, p in enumerate(paths.values())
    ]
    inputs.append(
        f"""select distinct {COORD},4 as src,NULL sid,0 n,0 total,NULL raw_motif from introns where {cond}"""
    )
    c.execute(f"""copy (select *, (dense_rank() over(order by {COORD})-1)::uinteger jid
        from ({" union all ".join(inputs)}) order by jid,src)
        to '{out}/map.parquet' (format parquet,compression zstd)""")
    m = pq.read_table(out / "map.parquet", columns=["jid", "src", "n", "sid"])
    ids = m["jid"].to_numpy()
    sizes = m["n"].to_numpy()
    ends = np.cumsum(sizes, dtype=np.uint64)
    offsets = np.r_[np.uint64(0), ends[:-1]]
    pos = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]])
    if not np.array_equal(ids[pos], np.arange(len(pos))):
        raise ValueError("noncontiguous junction keys")
    np.save(target / "offsets.npy", np.r_[offsets[pos], ends[-1]])
    num = int(ends[-1])
    edges = np.memmap(target / "edges.bin", dtype="u4", mode="w+", shape=(num, 2))
    lib = library("scatter", scratch)
    run_ids = c.sql("""select dataset,rail_id,(row_number() over(order by dataset,rail_id)-1)::uinteger rid
                     from samples where dataset!='ccle' order by dataset,rail_id""").fetchnumpy()
    print(
        part, len(pos), num, "mapping_s", round(time.monotonic() - start, 2), flush=True
    )

    def load(i):
        d = DATASETS[i]
        mask = run_ids["dataset"] == d
        rail = run_ids["rail_id"][mask]
        rmap = np.zeros(int(rail.max()) + 1, "u4")
        rmap[rail] = run_ids["rid"][mask] + 1
        rows = np.flatnonzero(m["src"].to_numpy() == i)
        sids = m["sid"].combine_chunks().fill_null(0).to_numpy()[rows].astype("u4")
        first = int(sids.min())
        idx = np.zeros(int(sids.max()) - first + 1, "u4")
        idx[sids - first] = rows + 1
        for k in ("gt3", "1", "2", "3"):
            f = pq.ParquetFile(paths[d][k])
            for batch in f.iter_batches(
                524288, columns=["snaptron_id", "rail_id", "reads"], use_threads=False
            ):
                a, b, x = [np.asarray(v, dtype=np.uint32) for v in batch.columns]
                rc = lib.scatter(
                    len(a),
                    ptr(a),
                    ptr(b),
                    ptr(x),
                    first,
                    len(idx),
                    ptr(idx),
                    len(rmap),
                    ptr(rmap),
                    ptr(offsets),
                    ptr(ends),
                    ptr(edges),
                )
                if rc:
                    raise ValueError((part, d, k, rc))
        if not np.array_equal(offsets[rows], ends[rows]):
            raise ValueError("read counts do not match source metadata " + d)
        print(part, d, "complete", round(time.monotonic() - start, 2), flush=True)

    pa.set_cpu_count(threads)
    with ThreadPoolExecutor(max_workers=min(threads, 4)) as pool:
        list(pool.map(load, range(4)))
    edges.flush()
    result = dict(
        inputs=sig,
        observations=num,
        junctions=len(pos),
        threads=threads,
        seconds=time.monotonic() - start,
        rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        source_bytes=sum(
            Path(p).stat().st_size for dd in paths.values() for p in dd.values()
        ),
        map_bytes=(out / "map.parquet").stat().st_size,
        temp_bytes=edges.nbytes,
    )
    print(part, result, flush=True)
    result["offset_bytes"] = (target / "offsets.npy").stat().st_size
    save_json(out / "ingest.json", result)
    save_json(done, result)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("config", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("scratch", type=Path)
    p.add_argument("part", choices=PARTS)
    p.add_argument("--threads", type=int, default=4)
    run(**vars(p.parse_args()))
