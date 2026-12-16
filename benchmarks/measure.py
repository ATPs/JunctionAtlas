"""Benchmark the installed package against a local TOML configuration."""

import json
from concurrent.futures import ThreadPoolExecutor
from math import ceil
from resource import getrusage, RUSAGE_SELF
from statistics import median
from sys import argv
from time import perf_counter

from junctionatlas import JunctionAtlas, Query

atlas = JunctionAtlas.from_config(argv[1])
exact = Query("chr8:79613938-79615701:+", mode="exact")


def measure(fn):
    t = perf_counter()
    fn()
    return round((perf_counter() - t) * 1000, 2)


def run():
    return atlas.search(Query("STMN2"))


def broad():
    from junctionatlas import QueryError

    try:
        atlas.region("chr21:10000000-11000000", mode="overlap")
    except QueryError as exc:
        print("Broad query bounded", exc, flush=True)


print("release", atlas.config["release"], flush=True)
for name, fn in [
    ("autocomplete", lambda: atlas.suggest("STMN")),
    ("detail", lambda: atlas.detail(exact)),
    ("STMN2", run),
    ("TP53", lambda: atlas.gene("TP53")),
    ("MAPT", lambda: atlas.gene("MAPT")),
    ("run export", lambda: sum(map(len, atlas.export(exact, kind="runs")))),
]:
    first = measure(fn)
    results = sorted(measure(fn) for _ in range(20))
    print(
        json.dumps(
            dict(
                name=name,
                first_ms=first,
                p50_ms=median(results),
                p95_ms=results[ceil(0.95 * len(results)) - 1],
                peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
            )
        ),
        flush=True,
    )
print("broad ms", measure(broad), flush=True)
with ThreadPoolExecutor(4) as pool:
    times = sorted(pool.map(measure, [run] * 20))
print(
    "4 clients STMN2 ms",
    median(times),
    times[18],
    "max RSS KiB",
    getrusage(RUSAGE_SELF).ru_maxrss,
)
