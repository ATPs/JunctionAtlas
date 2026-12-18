"""Estimate donor-level changes for reviewed chondrogenesis and HCC cohorts."""

from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from ..samples import _sha256

CHROMOSOMES = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX", "chrY")
HCC_STUDIES = ("SRP062885", "SRP068976")
SERIAL_STUDY = "SRP130901"
DAYS = (0, 1, 3, 7, 14, 21)
EDGE_CHUNK = 8_000_000
MIN_DEPTH = 10
MIN_UNITS = 3
MIN_FOCAL = 4
MIN_FOCAL_UNITS = 2
MIN_SERIAL_SPAN = 7
T_95_DF1 = 12.7062047364
T_95_DF2 = 4.3026527297


def _units(db, registry, samples):
    for name in ("runs", "groups", "members", "comparisons"):
        db.read_parquet(str(registry / f"{name}.parquet")).create_view(name)
    escaped = str(samples).replace("'", "''")
    db.execute(f"ATTACH '{escaped}' AS specimen (READ_ONLY)")
    rows = db.execute("""
        SELECT c.study,r.rid,r.sample_id,
               CASE WHEN c.study='SRP062885' THEN r.analysis_donor ELSE
                   nullif(regexp_extract(s.title, '(?i)^patient *([0-9]+) +(tumor|normal)$', 1),'')
               END AS donor, NULL::INTEGER AS day, (m.gid=c.ga)::INTEGER AS arm
        FROM comparisons c JOIN members m ON m.gid IN (c.ga,c.gb)
        JOIN runs r USING(rid)
        LEFT JOIN specimen.sample_info s ON (s.dataset,s.rail_id)=(r.dataset,r.rail_id)
        WHERE r.dataset='srav3h' AND NOT r.scope_flag AND r.junction_count>0 AND (
            (c.study='SRP062885' AND c.source='preset'
                AND lower(c.label_a)='hepatocellular carcinoma (hcc)' AND lower(c.label_b)='non-tumor liver')
            OR (c.study='SRP068976' AND c.source='grouping_candidate'
                AND lower(c.label_a)='tumor' AND lower(c.label_b)='normal')
        )
        UNION ALL
        SELECT g.study,r.rid,r.sample_id,r.analysis_donor,
               replace(lower(g.label),'day ','')::INTEGER AS day,NULL::INTEGER AS arm
        FROM groups g JOIN members m USING(gid) JOIN runs r USING(rid)
        WHERE g.study=? AND g.mode='all_sources' AND g.scope='' AND g.field='time_point'
          AND lower(g.label) IN (SELECT unnest(?))
          AND r.dataset='srav3h' AND NOT r.scope_flag AND r.junction_count>0
        ORDER BY 1,4,5,6,2
    """, [SERIAL_STUDY, [f"day {day}" for day in DAYS]]).fetchall()
    if any(not (sample and donor) for _, _, sample, donor, _, _ in rows):
        raise ValueError("A selected record is missing study-resolved donor or sample identity")
    if len({row[1] for row in rows}) != len(rows):
        raise ValueError("A selected run occurs in multiple timepoints or HCC arms")
    if any(n != 1 for n in Counter(row[2] for row in rows).values()):
        raise ValueError("A selected sample accession occurs more than once")
    names = {}
    rid_count = db.execute("SELECT max(rid)+1 FROM runs").fetchone()[0]
    lookup = np.full(rid_count, -1, dtype="int16")
    for study, rid, _, donor, day, arm in rows:
        assigned = (study, donor, day, arm)
        uid = names.setdefault(assigned, len(names))
        lookup[rid] = uid
    enrolled = {}
    for study in (*HCC_STUDIES, SERIAL_STUDY):
        keys = [(d, day, arm) for s, d, day, arm in names if s == study]
        if study == SERIAL_STUDY:
            donors = {d for d, _, _ in keys}
            if len(donors) != 3 or {(d, day) for d, day, _ in keys} != {
                (d, day) for d in donors for day in DAYS
            }:
                raise ValueError("The chondrogenesis registry does not resolve three donors across all six days")
            enrolled[study] = {"donors": len(donors), "days": list(DAYS)}
        else:
            normal = {d for d, _, arm in keys if arm == 0}
            tumor = {d for d, _, arm in keys if arm == 1}
            if len(normal & tumor) < MIN_UNITS:
                raise ValueError(f"Insufficient verified matched tumor and normal donors in {study}")
            enrolled[study] = {"donors_tumor": len(tumor), "donors_normal": len(normal),
                               "matched": len(normal & tumor)}
    db.execute("CREATE TEMP TABLE units (study VARCHAR,donor VARCHAR,day INTEGER,arm INTEGER,uid INTEGER)")
    db.executemany("INSERT INTO units VALUES (?,?,?,?,?)", [(*key, uid) for key, uid in names.items()])
    return lookup, enrolled


def _collect(folder, lookup):
    """Read every edge sequentially and retain only the selected cohort records."""
    marker = json.loads((folder / "ingest.json").read_text())
    offsets = np.load(folder / "offsets.npy", mmap_mode="r")
    path = folder / "edges.bin"
    if (len(offsets) != marker["junctions"] + 1 or offsets[0] != 0
            or path.stat().st_size != marker["temp_bytes"]
            or path.stat().st_size != offsets[-1] * 8):
        raise ValueError(f"Incomplete sparse counts in {folder}")
    jid_parts, uid_parts, read_parts = [], [], []
    edges = np.memmap(path, dtype="u4", mode="r", shape=(int(offsets[-1]), 2))
    for start in range(0, len(edges), EDGE_CHUNK):
        rows = edges[start:start + EDGE_CHUNK]
        assigned = lookup[rows[:, 0]]
        keep = np.flatnonzero(assigned >= 0)
        if len(keep):
            locations = np.searchsorted(offsets, start + keep, side="right") - 1
            jid_parts.append(locations.astype("u4"))
            uid_parts.append(assigned[keep])
            read_parts.append(rows[keep, 1])
    return pa.table({
        name: np.concatenate(parts) if parts else np.empty(0, dtype=dtype)
        for name, parts, dtype in (
            ("jid", jid_parts, "u4"), ("uid", uid_parts, "i2"), ("reads", read_parts, "u4")
        )
    })


def _site_counts(db, mapping, counts):
    db.register("selected_counts", counts)
    db.execute("""
        CREATE OR REPLACE TEMP TABLE numerator AS
        SELECT jid,uid,sum(reads)::UBIGINT AS reads
        FROM selected_counts GROUP BY jid,uid
    """)
    db.execute("""
        CREATE OR REPLACE TEMP TABLE junctions AS
        SELECT jid,chrom,lo,hi,strand,bool_or(src=4) AS known
        FROM read_parquet(?) SEMI JOIN (SELECT DISTINCT jid FROM numerator) n USING(jid)
        WHERE strand IN ('+','-')
        GROUP BY jid,chrom,lo,hi,strand
    """, [str(mapping)])
    db.execute("""
        CREATE OR REPLACE TEMP TABLE site_numerator AS
        SELECT j.jid,u.site,u.position,j.strand,n.uid,n.reads
        FROM junctions j JOIN numerator n USING(jid),
        LATERAL (SELECT 'donor' AS site,if(j.strand='+',j.lo,j.hi) AS position
                 UNION ALL SELECT 'acceptor',if(j.strand='+',j.hi,j.lo)) u
    """)
    db.execute("""
        CREATE OR REPLACE TEMP TABLE informative AS
        WITH alternatives AS (
            SELECT site,position,strand,study,count(DISTINCT jid) AS supported
            FROM site_numerator n JOIN units u USING(uid)
            WHERE n.reads>=? GROUP BY site,position,strand,study
        ), eligible AS (
            SELECT n.site,n.position,n.strand,n.uid,sum(n.reads)::UBIGINT AS depth,u.study,u.donor,u.day,u.arm
            FROM site_numerator n JOIN units u USING(uid)
            JOIN alternatives a ON (n.site,n.position,n.strand,u.study)=(a.site,a.position,a.strand,a.study)
            WHERE a.supported>=2
            GROUP BY n.site,n.position,n.strand,n.uid,u.study,u.donor,u.day,u.arm
            HAVING sum(n.reads)>=?
        ), focal AS (
            SELECT n.site,n.position,n.strand,n.jid,e.study
            FROM site_numerator n JOIN eligible e USING(site,position,strand,uid)
            GROUP BY n.site,n.position,n.strand,n.jid,e.study
            HAVING count(*) FILTER (n.reads>=?)>=?
        )
        SELECT e.site,e.position,e.strand,f.jid,e.study,e.donor,e.day,e.arm,e.depth,
               coalesce(n.reads,0) AS reads,coalesce(n.reads,0)/e.depth AS usage
        FROM eligible e JOIN focal f USING(site,position,strand,study)
        LEFT JOIN site_numerator n USING(site,position,strand,jid,uid)
    """, [MIN_FOCAL, MIN_DEPTH, MIN_FOCAL, MIN_FOCAL_UNITS])
    db.unregister("selected_counts")


SERIAL_SQL = """
    WITH slopes AS (
        SELECT jid,site,position,study,donor,count(*)::INTEGER AS n_timepoints,
               min(day) AS first_day,max(day) AS last_day,
               regr_slope(usage,day) AS slope,
               list(struct_pack(day:=day,reads:=reads,depth:=depth,usage:=usage)
                    ORDER BY day) AS visits
        FROM informative WHERE study=?
        GROUP BY jid,site,position,study,donor
        HAVING count(*)>=3 AND max(day)-min(day)>=?
    ), estimates AS (
        SELECT jid,site,position,study,count(*)::INTEGER AS n_donors,
               min(n_timepoints) AS min_timepoints,max(n_timepoints) AS max_timepoints,
               max(first_day) AS latest_first_day,min(last_day) AS earliest_last_day,
               avg(slope) AS slope_per_day,stddev_samp(slope)/sqrt(count(*)) AS se,
               list(struct_pack(donor:=donor,slope:=slope,n_timepoints:=n_timepoints,
                    first_day:=first_day,last_day:=last_day,visits:=visits) ORDER BY donor) AS donors
        FROM slopes GROUP BY jid,site,position,study
        HAVING count(*)=3
    )
    SELECT j.chrom,j.lo,j.hi,j.strand,e.site,e.position,j.jid,j.known,e.study,
           n_donors,min_timepoints,max_timepoints,latest_first_day,earliest_last_day,
           slope_per_day,se,slope_per_day-?*se AS ci_low,slope_per_day+?*se AS ci_high,
           min_timepoints<6 AS incomplete_timepoints,donors
    FROM estimates e JOIN junctions j USING(jid)
    ORDER BY j.jid,e.site
"""

HCC_SQL = """
    WITH paired AS (
        SELECT a.jid,a.site,a.position,a.study,a.donor,a.usage-b.usage AS delta,
               a.reads AS tumor_reads,a.depth AS tumor_depth,
               b.reads AS normal_reads,b.depth AS normal_depth
        FROM informative a JOIN informative b USING(jid,site,position,study,donor)
        WHERE a.arm=1 AND b.arm=0
    ), study_effects AS (
        SELECT jid,site,position,study,count(*)::INTEGER AS n_pairs,
               count(*) FILTER (least(tumor_depth,normal_depth)>=20)::INTEGER AS n_pairs_depth20,
               avg(delta) AS delta,var_samp(delta)/count(*) AS sampling_variance,
               sum(CASE WHEN delta>0 THEN 1 ELSE 0 END)::INTEGER AS positive_pairs,
               median(tumor_depth) AS median_tumor_depth,median(normal_depth) AS median_normal_depth
        FROM paired GROUP BY jid,site,position,study HAVING count(*)>=?
    ), fixed AS (
        SELECT jid,site,position,count(*)::INTEGER AS n_studies,
               count(*) FILTER (sampling_variance>0)::INTEGER AS n_estimable_studies,
               min(n_pairs) AS min_pairs,min(n_pairs_depth20) AS min_pairs_depth20,
               sum(delta/nullif(sampling_variance,0))/sum(1.0/nullif(sampling_variance,0)) AS fixed_mean,
               sum(1.0/nullif(sampling_variance,0))
                -sum(pow(1.0/nullif(sampling_variance,0),2))/sum(1.0/nullif(sampling_variance,0)) AS scale,
               list(struct_pack(study:=study,n_pairs:=n_pairs,n_pairs_depth20:=n_pairs_depth20,
                    delta:=delta,se:=sqrt(sampling_variance),positive_pairs:=positive_pairs,
                    median_tumor_depth:=median_tumor_depth,median_normal_depth:=median_normal_depth)
                    ORDER BY study) AS studies
        FROM study_effects GROUP BY jid,site,position
    ), heterogeneity AS (
        SELECT f.jid,f.site,f.position,sum(pow(e.delta-f.fixed_mean,2)/e.sampling_variance) AS q,
               greatest(0.0,(sum(pow(e.delta-f.fixed_mean,2)/e.sampling_variance)-1.0)/f.scale)
                    AS tau_squared
        FROM fixed f JOIN study_effects e USING(jid,site,position)
        WHERE f.n_estimable_studies=2 AND f.scale>0
        GROUP BY f.jid,f.site,f.position,f.scale
    ), weighted AS (
        SELECT e.*,h.q,h.tau_squared,1.0/(e.sampling_variance+h.tau_squared) AS weight,
               sum(e.delta/(e.sampling_variance+h.tau_squared)) OVER w /
               sum(1.0/(e.sampling_variance+h.tau_squared)) OVER w AS pooled_delta
        FROM study_effects e JOIN heterogeneity h USING(jid,site,position)
        WINDOW w AS (PARTITION BY e.jid,e.site,e.position)
    ), meta AS (
        SELECT jid,site,position,q,tau_squared,pooled_delta,
               if(q>0,greatest(0.0,(q-1.0)/q),0.0) AS i_squared,
               sqrt(greatest(1.0,sum(weight*pow(delta-pooled_delta,2)))/sum(weight)) AS pooled_se
        FROM weighted GROUP BY jid,site,position,q,tau_squared,pooled_delta
    )
    SELECT j.chrom,j.lo,j.hi,j.strand,f.site,f.position,j.jid,j.known,
           f.n_studies,2::INTEGER AS expected_studies,f.n_estimable_studies,
           f.min_pairs,f.min_pairs_depth20,
           m.pooled_delta,m.pooled_se,m.pooled_delta-?*m.pooled_se AS ci_low,
           m.pooled_delta+?*m.pooled_se AS ci_high,m.tau_squared,m.q,m.i_squared,
           f.n_studies<2 OR f.min_pairs<5 OR f.min_pairs_depth20<3 AS sparse_coverage,
           CASE WHEN f.n_studies<2 THEN 'one_study_with_covered_pairs'
                WHEN f.n_estimable_studies<2 THEN 'sampling_variance_zero'
                WHEN m.pooled_delta IS NULL THEN 'numerically_unstable_heterogeneity' END AS status,
           f.studies
    FROM fixed f JOIN junctions j USING(jid) LEFT JOIN meta m USING(jid,site,position)
    ORDER BY j.jid,f.site
"""


def build(root, scratch, samples, output, parts=CHROMOSOMES, threads=4):
    """Fit reviewed analyses per chromosome and stage the combined artifacts."""
    root, scratch, output = map(Path, (root, scratch, output))
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    start = monotonic()
    with TemporaryDirectory(prefix=".advanced-", dir=output.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        with duckdb.connect(config={"threads": str(threads), "memory_limit": "12GB",
                                    "temp_directory": tmp}) as db:
            db.execute("SET enable_progress_bar=false")
            lookup, enrolled = _units(db, root / "registry", Path(samples))
            print("Verified study memberships", enrolled, flush=True)
            writers = {}
            totals = {}
            try:
                for part in parts:
                    pstart = monotonic()
                    counts = _collect(scratch / part, lookup)
                    _site_counts(db, root / "base" / part / "map.parquet", counts)
                    totals[part] = {}
                    for name, sql, bindings in (
                        ("longitudinal", SERIAL_SQL,
                         [SERIAL_STUDY, MIN_SERIAL_SPAN, T_95_DF2, T_95_DF2]),
                        ("hcc_meta", HCC_SQL, [MIN_UNITS, T_95_DF1, T_95_DF1]),
                    ):
                        table = db.execute(sql, bindings).to_arrow_table()
                        if name not in writers:
                            writers[name] = pq.ParquetWriter(stage / f"{name}.parquet", table.schema,
                                                             compression="zstd")
                        writers[name].write_table(table)
                        totals[part][name] = table.num_rows
                    print(part, counts.num_rows, totals[part],
                          f"{monotonic() - pstart:.1f}s", flush=True)
            finally:
                for writer in writers.values():
                    writer.close()
        manifest = {
            "experimental_units": enrolled,
            "counts_by_chromosome": totals,
            "minimum_site_depth": MIN_DEPTH,
            "minimum_focal_reads": MIN_FOCAL,
            "minimum_focal_units": MIN_FOCAL_UNITS,
            "minimum_serial_span_days": MIN_SERIAL_SPAN,
            "minimum_hcc_study_pairs": MIN_UNITS,
            "registry_sha256": {
                p.name: _sha256(p) for p in sorted((root / "registry").glob("*.parquet"))
            },
            "sample_index_sha256": _sha256(Path(samples)),
            "code_sha256": _sha256(Path(__file__)),
            "input_map_sha256": {p: _sha256(root / "base" / p / "map.parquet") for p in parts},
            "elapsed_seconds": round(monotonic() - start, 2),
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        stage.rename(output)
    return manifest


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("samples", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--part", action="append", choices=CHROMOSOMES)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    build(args.root, args.scratch, args.samples, args.output,
          parts=args.part or CHROMOSOMES, threads=args.threads)


if __name__ == "__main__":
    main()
