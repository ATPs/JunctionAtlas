"""All public operations use a bounded read-only catalog connection per request."""

from contextlib import contextmanager
from dataclasses import asdict, replace
import csv
from io import StringIO
import json
from pathlib import Path
from threading import BoundedSemaphore

from . import locus, source
from .query import (
    Query,
    QueryError,
    RegionTooLarge,
    Unavailable,
    resolve_config,
    junction_key,
)
from .ranking import rank, RULE

EMPTY = dict(
    id=None,
    runs=0,
    reads=0,
    samples=0,
    donors=0,
    studies=0,
    repeated=0,
    median=None,
    snaptron_annotated=None,
    source_runs=0,
    source_reads=0,
)


class JunctionAtlas:
    def __init__(self, config, connection_factory=None):
        self.config = config
        self.species = config.get("species", "human")
        self.assembly = config.get(
            "assembly", "GRCm38" if self.species == "mouse" else "GRCh38"
        )
        self.factory = connection_factory
        self.slots = BoundedSemaphore(int(config.get("concurrency", 2)))
        self.sizes = {}
        if config.get("fai"):
            with open(config["fai"]) as f:
                for line in f:
                    name, size, *_ = line.split()
                    self.sizes[name] = int(size)

    @classmethod
    def from_config(cls, path, species=None, assembly=None, **kwargs):
        return cls(resolve_config(path, species, assembly), **kwargs)

    @contextmanager
    def _connection(self):
        cfg = self.config
        if not self.slots.acquire(timeout=8):
            raise Unavailable("All query slots are busy. Try again shortly.")
        try:
            if not Path(cfg["catalog"]).is_file():
                raise Unavailable("The reference catalog is unavailable.")
            threads = int(cfg.get("threads", 4))
            memory = f"{int(cfg.get('memory_mb', 3072))}MB"
            if self.factory:
                con = self.factory(
                    cfg["catalog"], read_only=True, threads=threads, memory_limit=memory
                )
            else:
                import duckdb

                con = duckdb.connect(
                    cfg["catalog"],
                    read_only=True,
                    config={"threads": threads, "memory_limit": memory},
                )
            with con as c:
                info = dict(c.execute("SELECT key,value FROM catalog_info").fetchall())
                if (
                    info.get("release") != str(cfg["release"])
                    or info.get("schema_version") != "1"
                    or info.get("assembly") != self.assembly
                ):
                    raise Unavailable(
                        "Unexpected catalog version. Check the release configuration."
                    )
                yield c, info
        finally:
            self.slots.release()

    def doctor(self):
        with self._connection() as (c, info):
            for dataset, chrom in c.execute(
                "SELECT DISTINCT dataset,chrom FROM junction_files"
            ).fetchall():
                source.files(
                    c,
                    self.config,
                    dataset,
                    "chrM" if self.assembly == "GRCm39" and chrom == "other" else chrom,
                )
            return dict(
                catalog=info,
                genes=c.execute("SELECT count(*) FROM genes").fetchone()[0],
                datasets=locus.rows(
                    c,
                    "SELECT dataset,count(*) AS records FROM samples GROUP BY 1 ORDER BY 1",
                ),
            )

    def mapping(self, identifier):
        """Return both mouse coordinates or a rejection reason for an srav1m ID."""
        with self._connection() as (c, _):
            return source.mapping(c, self.config, identifier)

    def suggest(self, prefix):
        with self._connection() as (c, _):
            return locus.suggestions(c, prefix)

    def transcripts(self, identifier):
        """Load every exon of one annotated gene, independently of observation limits."""
        with self._connection() as (db, info):
            gene = locus.region(db, Query(identifier))
            if "gene_id" not in gene:
                raise QueryError("Select a gene or a transcript to draw its isoforms.")
            data = locus.rows(
                db,
                """
                SELECT transcript_id, list([lo,hi] ORDER BY lo,hi) AS exons,
                       sum(hi-lo+1)::BIGINT AS bases
                FROM exons WHERE gene_id=? GROUP BY transcript_id
                ORDER BY bases DESC, transcript_id
            """,
                [gene["gene_id"]],
            )
            if not data:
                raise QueryError("No exon models available for this gene.")
            from .cds import lookup

            coding = lookup(db, self.config, gene["gene_id"])
            if coding is not None:
                for tx in data:
                    tx["cds"] = coding.get(tx["transcript_id"], [])
            return {
                **gene,
                "transcripts": data,
                "reference": info["reference"],
                "assembly": self.assembly,
            }

    def filter_catalog(self, query, field):
        from .discovery import catalog_options

        with self._connection() as (db, _):
            return catalog_options(db, self.config, query, field)

    def options(self, q, field, prefix=""):
        with self._connection() as (c, _):
            return source.options(c, self.config, q, field, prefix)

    def gene(self, symbol, **filters):
        return self.search(Query(symbol, **filters))

    def region(self, coordinates, mode="contained", **filters):
        return self.search(Query(coordinates, mode=mode, **filters))

    def junction(self, coordinates, **filters):
        return self.detail(Query(coordinates, mode="exact", **filters))

    def _prepare(self, c, info, q):
        if q.compare == "auto":
            default = "gtex" if self.species == "human" else "smartseq"
            q = replace(q, compare="bulk" if q.cohort == default else default)
        loc = locus.region(c, q)
        if self.sizes and (
            loc["chrom"] not in self.sizes or loc["hi"] > self.sizes[loc["chrom"]]
        ):
            raise QueryError(
                f"Contig or coordinates outside the configured {self.assembly} assembly."
            )
        if q.mode != "exact" and loc["hi"] - loc["lo"] >= 2_000_000:
            raise RegionTooLarge(
                "Choose a region of at most 2 Mb or search an exact junction."
            )
        cohorts = []
        tracks = []
        for i, item in enumerate([q, q.second()] if q.compare else [q]):
            cohorts.append(source.load(c, self.config, item, loc, i))
            tracks.append(source.aggregate(c, i))
        records = {}
        for data in tracks:
            for key, r in data.items():
                records[key] = {k: r[k] for k in ["chrom", "lo", "hi", "strand"]}
        if q.mode == "exact" and not records:
            if not loc["strand"]:
                loc["strand"] = "."
            records[junction_key(loc)] = loc.copy()
        for key, row in records.items():
            row["key"] = key
            row["tracks"] = []
            for group, track in zip(cohorts, tracks):
                a = track.get(key, EMPTY.copy())
                a["fraction"] = (
                    a["runs"] / group["eligible"] if group["eligible"] else None
                )
                row["tracks"].append(a)
        locus.annotate(c, loc, list(records.values()))
        for item in cohorts:
            item["unit"] = "indexed record" if item["dataset"] == "gtexv2" else "run"
        return dict(
            location=loc,
            cohorts=cohorts,
            query={**asdict(q), "species": self.species, "assembly": self.assembly},
            version=info,
            ranking=RULE,
        ), records

    def _landscape(self, c, info, q):
        result, records = self._prepare(c, info, q)
        ordered, counts = rank(records.values(), q)
        if q.mode == "exact" and q.rank != "uncatalogued":
            ordered = sorted(records.values(), key=junction_key)
        pin = records.get(q.pin)
        shown = ordered[:30]
        if pin and pin not in shown and q.rank != "uncatalogued":
            shown = [pin, *shown[:29]]
        result.update(
            counts=counts, total=len(ordered), unfiltered=len(records), shown=shown
        )
        return result, ordered

    def search(self, q):
        with self._connection() as (c, info):
            result, ordered = self._landscape(c, info, q)
            result["models"] = locus.models(c, result["location"], q.transcript)
            m = result["models"]
            if m["selected"]:
                from .cds import lookup

                tx = next(
                    t for t in m["transcripts"] if t["transcript_id"] == m["selected"]
                )
                coding = lookup(c, self.config, tx["gene_id"], m["selected"])
                if coding is not None:
                    m["cds"] = coding.get(m["selected"], [])
            offset = (q.page - 1) * q.size
            result["rows"] = ordered[offset : offset + q.size]
            result["recommendations"] = []
            if q.rank != "uncatalogued" and q.cohort != "gtex" and result["shown"]:
                ids = [
                    r["tracks"][0]["id"]
                    for r in result["shown"]
                    if r["tracks"][0]["runs"]
                ]
                if ids:
                    result["recommendations"] = source.groups(
                        c, 0, result["cohorts"][0], ids, 5, union=True
                    )
            return result

    def detail(self, q, compare_page=1):
        if q.mode != "exact":
            raise QueryError("Details require an exact junction.")
        with self._connection() as (c, info):
            result, records = self._prepare(c, info, q)
            if len(records) > 1:
                raise QueryError("Multiple strands observed. Select a strand.")
            row = next(iter(records.values()))
            matching = locus.rows(
                c,
                """
                SELECT DISTINCT i.gene_id,g.symbol,i.transcript_id
                FROM introns i JOIN genes g USING(gene_id)
                WHERE i.chrom=? AND i.lo=? AND i.hi=? AND i.strand=?
                ORDER BY g.symbol,i.transcript_id
            """,
                [row["chrom"], row["lo"], row["hi"], row["strand"]],
            )
            result.update(
                junction=row, groups=[], studies=[], matching_transcripts=matching
            )
            for i, group in enumerate(result["cohorts"]):
                gt = group["dataset"] == "gtexv2"
                observed = row["tracks"][i]["id"]
                groups = source.groups(
                    c,
                    i,
                    group,
                    [] if observed is None else [observed],
                    100 if gt else q.size,
                    0 if gt else ((q.page if i == 0 else compare_page) - 1) * q.size,
                )
                result["groups"].append(groups)
                if i == 0 and not gt:
                    result["studies"] = groups
            return result

    def runs(self, q, track=0, group=None):
        if q.mode != "exact" or track not in (0, 1) or (track == 1 and not q.compare):
            raise QueryError("Select a junction and cohort first.")
        with self._connection() as (c, info):
            result, records = self._prepare(c, info, q)
            if len(records) != 1:
                raise QueryError("Select one strand.")
            sql, args = self._run_sql(result, track, group)
            page = locus.rows(
                c, sql + " LIMIT ? OFFSET ?", [*args, q.size, (q.page - 1) * q.size]
            )
            return dict(**result, rows=page)

    @staticmethod
    def _run_sql(result, i, group):
        field = "tissue" if result["cohorts"][i]["dataset"] == "gtexv2" else "study"
        sql = f"""SELECT id AS snaptron_id,rail_id,run,sample_id,study,tissue,cell_line,donor,reads,
            count(*) OVER() AS total FROM hit{i}"""
        if group is not None:
            sql += f" WHERE {field} IS NOT DISTINCT FROM ?"
        return sql + " ORDER BY reads DESC, rail_id", (
            [group or None] if group is not None else []
        )

    def export(self, q, kind="junctions", fmt="tsv", track=0, group=None):
        """Stream rectangular rows; each row carries machine-readable query provenance."""
        if fmt not in ("csv", "tsv") or kind not in ("runs", "junctions"):
            raise QueryError("Unknown export format or content.")
        if track not in (0, 1) or (track == 1 and not q.compare):
            raise QueryError("Invalid cohort index.")
        buf = StringIO()
        writer = csv.writer(
            buf, delimiter="," if fmt == "csv" else "\t", lineterminator="\n"
        )

        def line(values):
            # Prevent untrusted metadata from becoming a spreadsheet formula.
            writer.writerow(
                [
                    "'" + v
                    if isinstance(v, str)
                    and v.lstrip().startswith(("=", "+", "-", "@"))
                    and len(v) > 1
                    else v
                    for v in values
                ]
            )
            text = buf.getvalue()
            buf.seek(0)
            buf.truncate(0)
            return text

        with self._connection() as (c, info):
            result, ordered = self._landscape(c, info, q)
            meta = [
                info["assembly"],
                info["reference"],
                info["release"],
                RULE,
                json.dumps(result["query"], separators=(",", ":")),
            ]
            header = [
                "assembly",
                "reference_release",
                "release",
                "ranking",
                "query_json",
            ]
            if kind == "runs":
                if q.mode != "exact" or len(ordered) != 1:
                    raise QueryError("Run export requires a single exact junction.")
                cohort = result["cohorts"][track]
                eligible = cohort["eligible"]
                if group is not None:
                    field = "tissue" if cohort["dataset"] == "gtexv2" else "study"
                    eligible = c.execute(
                        f"SELECT count(*) FROM s{track} WHERE junction_count>0 AND {field} IS NOT DISTINCT FROM ?",
                        [group or None],
                    ).fetchone()[0]
                sql, args = self._run_sql(result, track, group)
                cursor = c.execute(sql, args)
                yield line(
                    [
                        "key",
                        "dataset",
                        "cohort",
                        "eligible",
                        "cohort_eligible",
                        "filter_group",
                        *[d[0] for d in cursor.description],
                        *header,
                    ]
                )
                while batch := cursor.fetchmany(1000):
                    yield "".join(
                        line(
                            [
                                ordered[0]["key"],
                                cohort["dataset"],
                                cohort["cohort"],
                                eligible,
                                cohort["eligible"],
                                group,
                                *r,
                                *meta,
                            ]
                        )
                        for r in batch
                    )
            else:
                measures = [
                    "id",
                    "runs",
                    "reads",
                    "samples",
                    "donors",
                    "studies",
                    "repeated",
                    "median",
                    "fraction",
                    "snaptron_annotated",
                ]
                if self.assembly == "GRCm39":
                    measures.extend(["mm10_start", "mm10_end", "mm10_strand"])
                site_fields = (
                    ["site_class", "donor_known", "acceptor_known"]
                    if q.rank == "uncatalogued"
                    else []
                )
                yield line(
                    [
                        "key",
                        "reference_match",
                        *site_fields,
                        "gene_ids",
                        "track",
                        "dataset",
                        "cohort",
                        "eligible",
                        *measures,
                        *header,
                    ]
                )
                pending = []
                for row in ordered:
                    for i, (group_info, r) in enumerate(
                        zip(result["cohorts"], row["tracks"])
                    ):
                        pending.append(
                            line(
                                [
                                    row["key"],
                                    row["reference"],
                                    *[row[k] for k in site_fields],
                                    ",".join(row["genes"]),
                                    i,
                                    group_info["dataset"],
                                    group_info["cohort"],
                                    group_info["eligible"],
                                    *[r.get(k) for k in measures],
                                    *meta,
                                ]
                            )
                        )
                        if len(pending) == 256:
                            yield "".join(pending)
                            pending.clear()
                if pending:
                    yield "".join(pending)
