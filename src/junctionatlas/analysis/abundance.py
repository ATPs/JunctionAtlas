"""Descriptive per-million abundance across registry groups and contrasts."""

import argparse
import ctypes
import json
from pathlib import Path
import time

import duckdb
import numpy as np

from . import require_staging
from .ingest import PARTS, library, ptr, save_json, sha
from .libraries import load_edges
from .reduce import registry, layout, pack

SCHEMAS = {
    "abundance_breadth": layout(
        ("u4", "jid rid eligible_runs strong_runs strong_studies strong_groups"),
        ("f8", "peak_jpm"),
    ),
    "abundance": layout(
        ("u4", "jid gid eligible detected"),
        ("u8", "reads"),
        ("f8", "mean_jpm median_jpm weight"),
        ("u4", "contrast_cid other_eligible other_detected"),
        ("f8", "specificity"),
    ),
    "abundance_changes": layout(
        ("u4", "jid cid n_a n_b"), ("f8", "jpm_a jpm_b weight")
    ),
}


def partition_inputs(root, part):
    """Digests of the partition's sparse counts and junction index.

    A stage checkpoint must be invalidated when the ingest or the numeric
    junction IDs change, even if library totals and the registry are unchanged.
    """
    return [
        sha(root / "base" / part / "ingest.json"),
        sha(root / "numeric" / part / "junctions.parquet"),
    ]


def compute(root, scratch, threads):
    require_staging(root)
    lib = library("abundance", scratch)
    c = duckdb.connect(config={"threads": 4, "memory_limit": "8GB"})
    records, groups, units, members, contrasts, pairs = registry(c, root)
    depth = c.sql(
        f"select junction_reads from '{root}/libraries.parquet' order by rid"
    ).fetchnumpy()["junction_reads"]
    if depth.dtype != np.uint64 or len(depth) != len(records):
        raise ValueError("Library denominator mismatch")
    labels = dict(
        c.sql("""select gid,case when mode='gtex' then 0 when mode='ccle' then 1
        when mode like 'tcga%' then 2 when mode='encode' then 3 else 4 end from reg_groups""").fetchall()
    )
    buckets = np.array([labels[g] for g in groups[:, 0]], "u4")
    category = np.array(
        c.sql("""select case when field like '%disease%' or field in ('phenotype','infection') then 0
        when field in ('treatment','stimulus','screening_chemicals') then 1
        when field like '%tissue%' then 2 when field like 'cell%' then 3
        when field in ('genotype','genetic_perturbation','knockdown') then 4
        when field like 'time%' then 5 else 6 end from reg_comparisons order by cid""").fetchall(),
        "u4",
    )
    inputs = [
        sha(Path(__file__).with_name(x))
        for x in ("abundance.py", "abundance.cpp", "reduce.py", "reduce.cpp")
    ]
    inputs.extend(
        sha(root / x) for x in ("libraries.parquet", "registry/manifest.json")
    )
    for part in PARTS:
        folder = scratch / part
        mark = root / "base" / part / "abundance.json"
        files = {k: root / "web" / k / f"{part}.parquet" for k in SCHEMAS}
        part_inputs = inputs + partition_inputs(root, part)
        if (
            mark.exists()
            and json.loads(mark.read_text())["inputs"] == part_inputs
            and all(f.exists() for f in files.values())
        ):
            continue
        t = time.monotonic()
        off, edges = load_edges(root, scratch, part)
        flags = c.sql(
            f"""select (chrom<>'chrM' and strand in ('+','-'))::uinteger flag from '{root}/numeric/{part}/junctions.parquet' order by jid"""
        ).fetchnumpy()["flag"]
        if len(flags) + 1 != len(off):
            raise ValueError("Junction index length mismatch")
        lib.abundance.restype = None
        lib.abundance(
            threads,
            len(flags),
            len(depth),
            ptr(off),
            ptr(edges),
            ptr(records),
            ptr(flags),
            ptr(depth),
            len(groups),
            ptr(groups),
            len(units),
            ptr(units),
            ptr(members),
            len(contrasts),
            ptr(contrasts),
            ptr(buckets),
            ptr(category),
            ctypes.c_char_p(str(folder).encode()),
        )
        stats = {}
        for k, f in files.items():
            f.parent.mkdir(exist_ok=True)
            tmp = folder / f"{k}.parquet"
            stats[k] = pack(folder, k, SCHEMAS[k], threads, tmp)
            ordering = {
                "abundance": "jid,weight desc,gid",
                "abundance_changes": "jid,weight desc,cid",
                "abundance_breadth": "jid",
            }[k]
            c.execute(
                f"copy (from '{tmp}' order by {ordering}) to '{f}' (format parquet,compression zstd,row_group_size 16384)"
            )
            tmp.unlink()
        save_json(mark, dict(inputs=part_inputs, seconds=time.monotonic() - t, **stats))
        print(part, stats, round(time.monotonic() - t, 2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ["root", "scratch"]:
        p.add_argument(name, type=Path)
    p.add_argument("--threads", type=int, default=24)
    compute(**vars(p.parse_args()))
