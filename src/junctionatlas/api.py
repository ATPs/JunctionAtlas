"""All public operations use a bounded read-only catalog connection per request."""

from contextlib import contextmanager
from dataclasses import asdict, replace
import csv
from io import StringIO
import json
import re
from pathlib import Path
from threading import BoundedSemaphore

from . import locus, samples, source
from .query import (
    Query,
    QueryError,
    RegionTooLarge,
    Unavailable,
    resolve_config,
    junction_key,
    normalize_coordinates,
    parse_region,
    parse_sort,
    validate_filter,
    MAX_SELECTED_RUNS,
)
from .ranking import rank, sort_rows, RULE

# Per-run table orders: each name maps to a fixed output column, never to request text.
RUN_SORTS = {
    "reads": "reads",
    "donor_psi": "donor_psi",
    "acceptor_psi": "acceptor_psi",
    "gene_share": "gene_share",
    "study": "study",
    "tissue": "tissue",
    "cancer_type": "cancer_type",
    "run": "run",
    "title": "title",
}
PROJECT_SAMPLE_SORTS = ("run", "title", "junction_count", "sample_id")
MOTIF_FIELDS = ("left_motif", "right_motif", "snaptron_annotated")

EMPTY = dict(
    id=None,
    runs=0,
    reads=0,
    samples=0,
    donors=0,
    group_count=0,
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

    def highlights(
        self,
        view="discover",
        *,
        chrom="",
        lo=None,
        hi=None,
        strand="",
        key="",
        keys="",
        cid="",
        q="",
        kind="",
        badge="",
        order="rank",
        limit=50,
        tier="",
        page=1,
        source="",
        method="",
        strategy="",
        with_results="",
        registry_sort="-results",
        topic="",
        rare="",
        genes="",
        group="",
        min_group="",
    ):
        """Query global precomputed evidence by region, junction or comparison.

        Region coordinates are 1-based and inclusive. Pass a stranded junction key
        for detail, profiles or effects, a comparison ID for comparison, or text
        in q to search the registry. Discover is the genome-wide top list. Its
        genes, group (tissue or disease words) and min_group filters search every
        junction with evidence. Start
        picks up to eight known and eight novel junctions in a region, each with
        the reasons it was chosen. Shortlist takes up to 100 pipe-delimited keys
        from any chromosomes and returns them in order with their reasons. Topics
        lists diseases, treatments, infections and gene losses. Topic returns the
        junctions that change the same way in the studies of one of them, with one
        value per study. There, q names a gene to show all of its junctions.
        Diseases lists diseases with their tissues. Disease returns one of them,
        named by topic, in one tissue, named by group. Set rare to yes to keep
        junctions found in at most 1% of GTEx samples.
        """
        from .analysis import serving

        query = serving.HighlightQuery(
            view=view,
            chrom=chrom,
            lo=lo,
            hi=hi,
            strand=strand,
            key=key,
            keys=keys,
            cid=cid,
            q=q,
            kind=kind,
            badge=badge,
            order=order,
            limit=limit,
            tier=tier,
            page=page,
            source=source,
            method=method,
            strategy=strategy,
            with_results=with_results,
            registry_sort=registry_sort,
            topic=topic,
            rare=rare,
            genes=genes,
            group=group,
            min_group=min_group,
        )
        if self.species != "human":
            return serving.response(query)
        release = serving.release_manifest(self.config["catalog"])
        if release is None:
            return serving.response(query)
        root, manifest = release
        with self._connection() as (connection, info):
            if not serving.compatible(connection, info, manifest):
                return serving.response(query)
            return serving.response(
                query, serving.load(connection, root, query, manifest), manifest
            )

    def export_highlights(self, view="discover", **filters):
        """Return the bounded precomputed evidence result as a TSV string."""
        from .analysis.serving import to_tsv

        return to_tsv(self.highlights(view, **filters))

    def resolve(self, text):
        """Decide how to search pasted coordinates.

        Returns the coordinates in standard form with mode exact when that intron
        is in the reference or was observed, and contained for any other interval.
        Text that is not a pair of coordinates keeps mode auto.
        """
        text = str(text).strip()
        if not 1 <= len(text) <= 160:
            raise QueryError("Enter a gene, transcript or genomic region.")
        key = normalize_coordinates(text)
        if key is None:
            return dict(q=text, mode="auto")
        loc = parse_region(key)
        strand = loc["strand"]
        with self._connection() as (c, _):
            found = None
            if strand != ".":
                found = c.execute(
                    """SELECT 1 FROM introns WHERE chrom=? AND lo=? AND hi=?
                       AND strand IN (SELECT unnest(?)) LIMIT 1""",
                    [
                        loc["chrom"],
                        loc["lo"],
                        loc["hi"],
                        [strand] if strand else ["+", "-"],
                    ],
                ).fetchone()
            datasets = [
                name
                for (name,) in c.execute("SELECT dataset FROM sources ORDER BY dataset").fetchall()
                if name in ("srav3h", "gtexv2", "srav1m")
            ]
            for dataset in datasets:
                if found:
                    break
                try:
                    path = source.files(c, self.config, dataset, loc["chrom"])["junction"]
                except QueryError:  # A contig without projected junctions.
                    continue
                if strand == ".":
                    strand_sql, strand_args = " AND strand IN ('.', '?')", []
                elif strand in ("+", "-"):
                    strand_sql, strand_args = " AND strand=?", [strand]
                else:
                    strand_sql, strand_args = "", []
                found = c.execute(
                    f"""SELECT 1 FROM read_parquet(?) WHERE chromosome=? AND start=?
                       AND "end"=?{strand_sql} LIMIT 1""",
                    [path, loc["chrom"], loc["lo"], loc["hi"], *strand_args],
                ).fetchone()
        return dict(q=key, mode="exact" if found else "contained")

    def flanks(self, key, length=150):
        """Exon sequence on both sides of a junction, for primer or probe design."""
        from .flanks import flanks

        with self._connection() as (c, _):
            return flanks(c, self.config, key, length)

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

    def project_samples(
        self,
        cohort,
        field,
        value=None,
        page=1,
        size=25,
        text="",
        sort="",
        rail_ids="",
        *,
        values=None,
    ):
        """Paginate eligible samples from one group or restore runs across groups."""
        filters = {}
        if values is not None:
            if value is not None or not rail_ids:
                raise QueryError(
                    "Select run IDs and use only one group selection parameter."
                )
            if not isinstance(values, str) or len(values) > 512:
                raise QueryError("Group selections are limited to 512 characters.")
            if not all(item.strip() for item in values.split("|")):
                raise QueryError("Select a study, tissue, cancer type or cell line.")
            validate_filter(cohort, field)
            filters[field] = values
        else:
            if not isinstance(value, str) or not value.strip() or len(value) > 256:
                raise QueryError("Select a study, tissue, cancer type or cell line.")
            value = value.strip()
        q = Query("project", cohort=cohort, compare="", rail_ids=rail_ids, **filters)
        if not 1 <= page <= 100000 or not 1 <= size <= 100:
            raise QueryError("Invalid sample page or page size.")
        if len(text) > 160:
            raise QueryError("Search text is too long.")
        terms = re.findall(r'"([^"]+)"|([^"\s]+)', text)
        sort_key, desc = parse_sort(sort or "-junction_count", PROJECT_SAMPLE_SORTS)
        direction = "DESC" if desc else "ASC"
        with self._connection() as (c, _):
            dataset = source.dataset_for(self.config, q)
            design = None
            with (
                samples.attached(c, self.config) as sample_db,
                samples.grouping_index(c, self.config, dataset) as groups,
            ):
                relation, where, args, group_field = source.cohort_scope(
                    c, q, dataset, sample_db, field, value
                )
                cols = [
                    "s.rail_id",
                    "s.run",
                    "s.sample_id",
                    "s.donor",
                    "s.study",
                    "s.tissue",
                    "s.cell_line",
                    "s.junction_count",
                    "s.cancer_type"
                    if group_field == "cancer_type"
                    else "NULL::VARCHAR AS cancer_type",
                ]
                joins = []
                join_args = []
                if groups:
                    cols.extend(
                        [
                            "replace(gm.labels,repeat(chr(39),2),chr(39)) AS group_labels",
                            "gm.donor_id AS study_donor",
                        ]
                    )
                    joins.append(
                        f"LEFT JOIN {groups}.run_metadata gm USING(dataset,rail_id)"
                    )
                    if field == "study" and value and not rail_ids:
                        design = self._study_design(c, groups, cohort, value)
                for column in ("title", "attributes", "sex", "age"):
                    cols.append(
                        f"si.{column} AS {column}"
                        if sample_db
                        else f"NULL::VARCHAR AS {column}"
                    )
                if sample_db:
                    joins.append(
                        f"LEFT JOIN {sample_db}.sample_info si "
                        "ON si.dataset=? AND si.rail_id=s.rail_id"
                    )
                    join_args.append(dataset)
                for column in samples.CELL_LINE_FIELDS:
                    cols.append(
                        f"cl.{column} AS cl_{column}"
                        if sample_db
                        else f"NULL::VARCHAR AS cl_{column}"
                    )
                cols.append(
                    "cl.cell_line IS NOT NULL AS cl_found"
                    if sample_db
                    else "false AS cl_found"
                )
                if sample_db:
                    joins.append(
                        f"LEFT JOIN {sample_db}.cell_lines cl ON cl.cell_line=s.cell_line"
                    )
                text_cond = ""
                text_args = []
                if terms:
                    fields = [
                        "s.run",
                        "s.sample_id",
                        "s.donor",
                        "s.study",
                        "s.tissue",
                        "s.cell_line",
                        "s.rail_id::VARCHAR",
                    ]
                    if sample_db:
                        fields.extend(["si.title", "si.attributes", "si.sex", "si.age"])
                        fields.extend(
                            f"cl.{column}" for column in samples.CELL_LINE_FIELDS
                        )
                    if group_field == "cancer_type":
                        fields.append("s.cancer_type")
                    if groups:
                        fields.append("replace(gm.labels,repeat(chr(39),2),chr(39))")
                    haystack = f"lower(concat_ws(' ', {', '.join(fields)}))"
                    checks = []
                    for phrase, word in terms:
                        # Avoid accidentally selecting "female" records for "male".
                        if phrase or word.lower() in ("male", "female"):
                            literal = re.escape((phrase or word).lower())
                            checks.append(f"regexp_matches({haystack}, ?)")
                            text_args.append(
                                r"(^|[^[:alnum:]])" + literal + r"($|[^[:alnum:]])"
                            )
                        else:
                            checks.append(f"contains({haystack}, lower(?))")
                            text_args.append(word)
                    text_cond = " WHERE " + " AND ".join(checks)
                base = f"WITH base AS (SELECT * FROM {relation} WHERE {where} AND junction_count>0) "
                matched = f"FROM base s {' '.join(joins)}{text_cond}"
                sql = (
                    f"{base}SELECT {','.join(cols)}, count(*) OVER() AS total {matched} "
                    f"ORDER BY {sort_key} {direction} NULLS LAST, s.rail_id LIMIT ? OFFSET ?"
                )
                query_args = [*args, *join_args, *text_args]
                rows = locus.rows(
                    c,
                    sql,
                    [*query_args, size, (page - 1) * size],
                )
                if rows:
                    total = rows[0]["total"]
                elif page > 1:
                    total = c.execute(
                        f"{base}SELECT count(*) {matched}", query_args
                    ).fetchone()[0]
                else:
                    total = 0
            for r in rows:
                r.pop("total", None)
                found = r.pop("cl_found")
                facts = {k: r.pop(f"cl_{k}") for k in samples.CELL_LINE_FIELDS}
                r["cell_line_info"] = facts if found else None
            result = dict(
                cohort=q.cohort,
                dataset=dataset,
                field=field,
                group_field=group_field,
                value=value,
                total=total,
                page=page,
                size=size,
                sample_index=bool(sample_db),
                rows=rows,
            )
            if values is not None:
                result["values"] = q.filters()[field]
            if design:
                result["study_design"] = design
            return result

    @staticmethod
    def _study_design(c, groups, strategy, study):
        summary = locus.rows(
            c,
            f"""
            SELECT COLUMNS('^(assessment|fields|recovery_fields)$')
            FROM {groups}.study_metadata
            WHERE study=? AND strategy=?""",
            [study, strategy],
        )
        if not summary:
            return None
        comparisons = locus.rows(
            c,
            f"""
            SELECT comparison_id, grouping_field, group_a, group_b, a_ids, b_ids,
                   a_samples, b_samples FROM {groups}.comparison_presets
            WHERE study=? AND strategy=? AND len(a_ids) BETWEEN 1 AND ?
              AND len(b_ids) BETWEEN 1 AND ?
              AND least(a_samples,b_samples)>=2 AND NOT list_has_any(a_ids,b_ids)
            ORDER BY comparison_id LIMIT 50""",
            [study, strategy, MAX_SELECTED_RUNS, MAX_SELECTED_RUNS],
        )
        return dict(**summary[0], comparisons=comparisons)

    def options(self, q, field, prefix=""):
        with self._connection() as (c, _):
            return source.options(c, self.config, q, field, prefix)

    def gene(self, symbol, **filters):
        return self.search(Query(symbol, **filters))

    def region(self, coordinates, mode="contained", **filters):
        return self.search(Query(coordinates, mode=mode, **filters))

    def junction(self, coordinates, **filters):
        return self.detail(Query(coordinates, mode="exact", **filters))

    def _resolve(self, q):
        """Replace the automatic comparison cohort by a concrete one."""
        if q.compare == "auto":
            default = "gtex" if self.species == "human" else "smartseq"
            q = replace(q, compare="bulk" if q.cohort == default else default)
        return q

    def _prepare(self, c, info, q):
        q = self._resolve(q)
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
        for i, item in enumerate(source.comparison_items(self.config, q)):
            cohorts.append(source.load(c, self.config, item, loc, i))
            tracks.append(source.aggregate(c, i, cohorts[i]))
        records = {}
        for data in tracks:
            for key, r in data.items():
                record = records.setdefault(
                    key,
                    {k: r[k] for k in ["chrom", "lo", "hi", "strand"]}
                    | dict.fromkeys(MOTIF_FIELDS),
                )
                # The primary cohort decides; a comparison fills only what is missing.
                for k in MOTIF_FIELDS:
                    if record[k] is None:
                        record[k] = r.get(k)
                        if k.endswith("_motif") and record[k]:
                            # Snaptron stores mixed case. The rows show one spelling.
                            record[k] = record[k].upper()
        if q.mode == "exact" and not records:
            if not loc["strand"]:
                loc["strand"] = "."
            records[junction_key(loc)] = loc.copy() | dict.fromkeys(MOTIF_FIELDS)
        for key, row in records.items():
            row["key"] = key
            row["tracks"] = []
            for group, track in zip(cohorts, tracks):
                a = track.get(key, EMPTY.copy())
                a["fraction"] = (
                    a["runs"] / group["eligible"] if group["eligible"] else None
                )
                row["tracks"].append(a)
        if self.species == "human" and loc["chrom"] == "chrM":
            for row in records.values():
                row.update(
                    reference="mitochondrial split read",
                    genes=[],
                    donor_known=None,
                    acceptor_known=None,
                )
        else:
            locus.annotate(c, loc, list(records.values()))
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
        # The table order is a presentation choice. The arc selection above is final.
        return result, sort_rows(ordered, q.sort)

    def search(self, q, *, profile=None):
        """Search junctions, optionally including group profiles for the shown junctions."""
        if profile is not None and profile not in source.PROFILE_FIELDS:
            raise QueryError(
                "Invalid profile field. Use " + ", ".join(source.PROFILE_FIELDS) + "."
            )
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
            self._top_studies(c, result)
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
            if profile is not None:
                result["profiles"] = [
                    source.profile(
                        c,
                        self.config,
                        i,
                        cohort,
                        profile,
                        [r["tracks"][i]["id"] for r in result["shown"]],
                    )
                    for i, cohort in enumerate(result["cohorts"])
                ]
            return result

    def _top_studies(self, c, result):
        """Attach the best-supported group of the primary cohort to each row."""
        page = result["rows"]
        ids = [r["tracks"][0]["id"] for r in page if r["tracks"][0]["runs"]]
        top = {}
        if ids:
            cohort = result["cohorts"][0]
            field = cohort["group_field"]
            for r in locus.rows(
                c,
                f"""WITH per AS (
                  SELECT id,{field} AS label,count(*) AS runs FROM hit0
                  WHERE id IN (SELECT unnest(?::UINTEGER[])) AND {field} IS NOT NULL GROUP BY 1,2),
                denom AS (
                  SELECT {field} AS label,count(*) AS eligible FROM s0
                  WHERE junction_count>0 GROUP BY 1)
                SELECT id,label,title,runs,eligible FROM (
                  SELECT p.id,p.label,st.title,p.runs,d.eligible,
                    row_number() OVER (PARTITION BY p.id
                      ORDER BY p.runs DESC,p.runs/d.eligible DESC,p.label) AS rn
                  FROM per p JOIN denom d USING(label)
                  LEFT JOIN studies st ON ? AND st.dataset=? AND st.study=p.label) WHERE rn=1""",
                [ids, field == "study", cohort["dataset"]],
            ):
                top[r["id"]] = {k: r[k] for k in ("label", "title", "runs", "eligible")}
        for row in page:
            row["top_study"] = top.get(row["tracks"][0]["id"])

    def _matching(self, c, row):
        return locus.rows(
            c,
            """
            SELECT DISTINCT i.gene_id,g.symbol,i.transcript_id
            FROM introns i JOIN genes g USING(gene_id)
            WHERE i.chrom=? AND i.lo=? AND i.hi=? AND i.strand=?
            ORDER BY g.symbol,i.transcript_id
        """,
            [row["chrom"], row["lo"], row["hi"], row["strand"]],
        )

    @staticmethod
    def _usage_gene(c, row, matching):
        """The gene of the first matching reference transcript, else the tightest containing gene."""
        if row["strand"] not in ("+", "-"):
            return None
        if matching:
            found = locus.rows(
                c,
                "SELECT gene_id,symbol,lo,hi FROM genes WHERE gene_id=?",
                [matching[0]["gene_id"]],
            )
        else:
            found = locus.rows(
                c,
                """SELECT gene_id,symbol,lo,hi FROM genes
                WHERE chrom=? AND strand=? AND lo<=? AND hi>=?
                ORDER BY (hi-lo)::BIGINT,gene_id LIMIT 1""",
                [row["chrom"], row["strand"], row["lo"], row["hi"]],
            )
        return found[0] if found else None

    def _usage(self, c, item, row, gene, i):
        """Create u{i} and return its JSON summary, or None for an unknown strand."""
        if self.species == "human" and row["chrom"] == "chrM":
            return None
        state = source.usage(c, self.config, item, row, gene, i)
        if state is None:
            return None
        summary = dict(
            gene=None
            if gene is None
            else dict(gene_id=gene["gene_id"], symbol=gene["symbol"]),
            min_coverage=source.MIN_COVERAGE,
            **source.usage_summary(c, i),
        )
        if state["note"]:
            summary["note"] = state["note"]
        return summary

    def _run_usage(self, c, q, row, track):
        """Create u{track} for the run table; False when the strand is unknown."""
        if self.species == "human" and row["chrom"] == "chrM":
            return False
        gene = self._usage_gene(c, row, self._matching(c, row))
        item = q.second() if track else q
        return source.usage(c, self.config, item, row, gene, track) is not None

    def detail(self, q, compare_page=1):
        if q.mode != "exact":
            raise QueryError("Details require an exact junction.")
        q = self._resolve(q)
        with self._connection() as (c, info):
            result, records = self._prepare(c, info, q)
            if len(records) > 1:
                raise QueryError("Multiple strands observed. Select a strand.")
            row = next(iter(records.values()))
            matching = self._matching(c, row)
            result.update(
                junction=row,
                groups=[],
                studies=[],
                matching_transcripts=matching,
                usage=[],
            )
            gene = self._usage_gene(c, row, matching)
            items = [q, q.second()] if q.compare else [q]
            for i, group in enumerate(result["cohorts"]):
                gt = group["dataset"] == "gtexv2"
                result["usage"].append(self._usage(c, items[i], row, gene, i))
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

    def isoform(self, text, q, fmt="auto", tolerance=0, limit=25):
        """Classify transcript models against the reference and count supporting runs.

        ``limit`` caps the number of models; None removes the cap (each model costs
        about one second of junction reads per cohort).
        """
        from . import isoform as iso

        models, warnings, used = iso.parse(iso.decode(text), fmt, limit)
        q = self._resolve(q)
        items = source.comparison_items(self.config, q)
        with self._connection() as (c, info):
            result = iso.analyse(self, c, q, items, models, warnings, tolerance)
        result.update(
            format=used,
            tolerance=tolerance,
            query={**asdict(q), "species": self.species, "assembly": self.assembly},
            version=info,
            reference=info.get("reference"),
        )
        return result

    def runs(self, q, track=0, group=None, sort=""):
        parse_sort(sort, RUN_SORTS)
        q = self._resolve(q)
        if q.mode != "exact" or track not in (0, 1) or (track == 1 and not q.compare):
            raise QueryError("Select a junction and cohort first.")
        with self._connection() as (c, info):
            result, records = self._prepare(c, info, q)
            if len(records) != 1:
                raise QueryError("Select one strand.")
            row = next(iter(records.values()))
            has_usage = self._run_usage(c, q, row, track)
            with (
                samples.attached(c, self.config) as sample_db,
                samples.grouping_index(
                    c, self.config, result["cohorts"][track]["dataset"]
                ) as groups,
            ):
                sql, args = self._run_sql(
                    result, track, group, sort, has_usage, sample_db, groups=groups
                )
                page = locus.rows(
                    c, sql + " LIMIT ? OFFSET ?", [*args, q.size, (q.page - 1) * q.size]
                )
            for r in page:
                found = r.pop("cl_found")
                facts = {k: r.pop(f"cl_{k}") for k in samples.CELL_LINE_FIELDS}
                r["cell_line_info"] = facts if found else None
            return dict(**result, rows=page, sample_index=bool(sample_db))

    @staticmethod
    def _run_sql(
        result, i, group, sort="", usage=False, sample_db=None, flat=False, groups=None
    ):
        """Qualifying runs with optional splice-site usage and sample metadata.

        ``flat`` keeps only scalar columns for delimited export.
        """
        name, desc = parse_sort(sort, RUN_SORTS)
        cohort = result["cohorts"][i]
        dataset = cohort["dataset"]
        field = cohort["group_field"]
        columns = [
            "h.id AS snaptron_id",
            "h.rail_id",
            "h.run",
            "h.sample_id",
            "h.study",
            "h.tissue",
            "h.cell_line",
            "h.cancer_type",
            "h.donor",
            "h.reads",
        ]
        joins = []
        args = []
        if groups:
            columns.extend(
                [
                    "replace(gm.labels,repeat(chr(39),2),chr(39)) AS group_labels",
                    "gm.donor_id AS study_donor",
                ]
            )
            joins.append(
                f"LEFT JOIN {groups}.run_metadata gm ON gm.dataset=? AND gm.rail_id=h.rail_id"
            )
            args.append(dataset)
        for column, kind in (
            ("donor_psi", "DOUBLE"),
            ("acceptor_psi", "DOUBLE"),
            ("gene_share", "DOUBLE"),
            ("donor_total", "BIGINT"),
            ("acceptor_total", "BIGINT"),
            ("gene_total", "BIGINT"),
        ):
            columns.append(
                f"u.{column} AS {column}" if usage else f"NULL::{kind} AS {column}"
            )
        if usage:
            joins.append(f"LEFT JOIN u{i} u ON u.rail_id=h.rail_id")
        wanted = (
            ("title", "attributes") if flat else ("title", "attributes", "sex", "age")
        )
        for column in wanted:
            columns.append(
                f"si.{column} AS {column}"
                if sample_db
                else f"NULL::VARCHAR AS {column}"
            )
        if sample_db:
            joins.append(
                f"LEFT JOIN {sample_db}.sample_info si "
                "ON si.dataset=? AND si.rail_id=h.rail_id"
            )
            args.append(dataset)
        if not flat:
            for column in samples.CELL_LINE_FIELDS:
                columns.append(
                    f"cl.{column} AS cl_{column}"
                    if sample_db
                    else f"NULL::VARCHAR AS cl_{column}"
                )
            columns.append(
                "cl.cell_line IS NOT NULL AS cl_found"
                if sample_db
                else "false AS cl_found"
            )
            if sample_db:
                joins.append(
                    f"LEFT JOIN {sample_db}.cell_lines cl ON cl.cell_line=h.cell_line"
                )
        inner = f"SELECT {','.join(columns)},count(*) OVER() AS total FROM hit{i} h {' '.join(joins)}"
        if group is not None:
            inner += f" WHERE h.{field} IS NOT DISTINCT FROM ?"
            args.append(group or None)
        # Sort on the subquery's fixed output names, so no request text reaches the SQL.
        sql = f"SELECT * FROM ({inner})"
        direction = "DESC" if desc else "ASC"
        if not name:
            order = "reads DESC, rail_id"
        elif name == "reads":
            order = f"reads {direction}, rail_id"
        else:
            order = f"{RUN_SORTS[name]} {direction} NULLS LAST, reads DESC, rail_id"
        return sql + " ORDER BY " + order, args

    def export(self, q, kind="junctions", fmt="tsv", track=0, group=None, sort=""):
        """Stream rectangular rows; each row carries machine-readable query provenance.

        ``sort`` orders run exports (see RUN_SORTS). Junction exports follow q.sort.
        """
        if fmt not in ("csv", "tsv") or kind not in ("runs", "junctions"):
            raise QueryError("Unknown export format or content.")
        if kind == "runs":
            parse_sort(sort, RUN_SORTS)
        q = self._resolve(q)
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
            if kind == "runs":
                if q.mode != "exact":
                    raise QueryError("Run export requires a single exact junction.")
                result, records = self._prepare(c, info, q)
                if len(records) != 1:
                    raise QueryError("Run export requires a single exact junction.")
                ordered = list(records.values())
            else:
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
                    field = cohort["group_field"]
                    eligible = c.execute(
                        f"SELECT count(*) FROM s{track} WHERE junction_count>0 AND {field} IS NOT DISTINCT FROM ?",
                        [group or None],
                    ).fetchone()[0]
                has_usage = self._run_usage(c, q, ordered[0], track)
                with (
                    samples.attached(c, self.config) as sample_db,
                    samples.grouping_index(c, self.config, cohort["dataset"]) as groups,
                ):
                    sql, args = self._run_sql(
                        result,
                        track,
                        group,
                        sort,
                        has_usage,
                        sample_db,
                        flat=True,
                        groups=groups,
                    )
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
                    "group_count",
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
