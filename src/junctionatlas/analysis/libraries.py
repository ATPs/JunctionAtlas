"""Whole-library denominators for the Atlas 3 junction abundance scale."""

import argparse
import ctypes
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from . import require_staging
from .ingest import PARTS, library, ptr, sha, save_json


def load_edges(root, scratch, part):
    folder = scratch / part
    info = json.loads((folder / "ingest.json").read_text())
    if info != json.loads((root / "base" / part / "ingest.json").read_text()):
        raise ValueError("Mismatched ingest markers")
    offsets = np.load(folder / "offsets.npy", mmap_mode="r")
    edges = np.memmap(folder / "edges.bin", dtype="u4", mode="r").reshape(-1, 2)
    if (
        len(offsets) != info["junctions"] + 1
        or offsets[0]
        or offsets[-1] != len(edges)
        or len(edges) != info["observations"]
    ):
        raise ValueError("Invalid sparse adjacency file")
    return offsets, edges


def totals(root, scratch, threads=6):
    require_staging(root)
    t = time.monotonic()
    c = duckdb.connect(config={"threads": 4})
    registry = root / "registry/runs.parquet"
    runs = c.execute(
        f"select rid,junction_count from '{registry}' order by dataset,rail_id"
    ).fetchnumpy()
    n = len(runs["rid"])
    if not np.array_equal(runs["rid"], np.arange(n)):
        raise ValueError("Registry order")
    lib = library("library_totals", scratch)

    def one(part):
        off, edges = load_edges(root, scratch, part)
        reads = np.zeros(n, "u8")
        obs = np.zeros(n, "u4")
        if lib.sum_library(
            ctypes.c_uint64(len(edges)), n, ptr(edges), ptr(reads), ptr(obs)
        ):
            raise ValueError(f"Invalid count in {part}")
        # Source ranking and annotation use the parent release's local IDs.
        with duckdb.connect(config={"threads": 2, "memory_limit": "5GB"}) as db:
            db.execute("set enable_progress_bar=false")
            mismatch = db.execute(f"""select count(*) from '{root}/base/{part}/map.parquet' m
                left join '{root}/numeric/{part}/junctions.parquet' j using(jid)
                where j.jid is null or m.chrom<>j.chrom or m.lo<>j.lo or m.hi<>j.hi or m.strand<>j.strand""").fetchone()[
                0
            ]
            expected = db.execute(
                f"""select count(*),sum(total) from '{root}/numeric/{part}/junctions.parquet'"""
            ).fetchone()
            if mismatch or expected != (len(off) - 1, int(reads.sum())):
                raise ValueError((part, mismatch, expected))
        print(
            part,
            len(edges),
            int(reads.sum()),
            round(time.monotonic() - t, 2),
            flush=True,
        )
        return reads, obs

    with ThreadPoolExecutor(max_workers=threads) as pool:
        r, o = zip(*pool.map(one, PARTS))
    readsum, obs = np.sum(r, axis=0), np.sum(o, axis=0)
    if not np.array_equal(obs, runs["junction_count"]):
        raise ValueError("Incomplete library counts")
    out = root / "libraries.parquet"
    pq.write_table(
        pa.table(dict(rid=runs["rid"], junction_reads=readsum, observations=obs)),
        out,
        compression="zstd",
    )
    save_json(
        root / "libraries.json",
        dict(
            records=n,
            reads=int(readsum.sum()),
            observations=int(obs.sum()),
            registry=sha(registry),
            digest=sha(out),
            seconds=time.monotonic() - t,
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["root", "scratch"]:
        p.add_argument(k, type=Path)
    totals(**vars(p.parse_args()))
