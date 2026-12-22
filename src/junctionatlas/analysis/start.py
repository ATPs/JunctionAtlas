"""Pick a few junctions per gene, each with the reason it is worth a look.

No single score surfaces every kind of interesting junction. Each reason below
has its own condition and order. The picks take turns through the reasons, so a
junction that leads on one kind of evidence is not hidden by the others.
"""

from . import disease_view, repeats

PER_CLASS = 8
MIN_GROUP = 3  # Units in the smaller arm before a difference counts as a reason.

_SMALLER = "least(n_a,n_b)"
_TESTED = "method in ('paired','independent') and adjusted<=0.05"
_REPEATED = r"^(Matched|Related) · .+ · ([2-9]|[0-9]{2,})/[0-9]+ (donor|acceptor) (increases|decreases)$"

# kind: (condition, order). Differences shrink when the smaller arm has few units.
REASONS = {
    "disease": (
        "disease_hit is not null",
        "disease_hit.agree/disease_hit.covered*abs(disease_hit.mean)*least(disease_hit.covered,6) desc",
    ),
    "topic": ("topic_hit is not null", "topic_hit.chance, topic_hit.size desc"),
    "tested": (
        f"{_TESTED} and abs(delta)>=0.1 and {_SMALLER}>=5",
        f"abs(delta)*least(1,{_SMALLER}/20.0) desc",
    ),
    "observed": (
        f"method='descriptive' and abs(delta)>=0.2 and {_SMALLER}>={MIN_GROUP}",
        f"abs(delta)*least(1,{_SMALLER}/8.0) desc",
    ),
    "specific": (
        f"rare_units>={MIN_GROUP} and rare_specificity>=0.25",
        "rare_score desc",
    ),
    "repeated": (
        f"repeat_score>0 and regexp_matches(finding,'{_REPEATED}')",
        "repeat_score desc",
    ),
    "long_read": (
        r"not known and regexp_matches(badges,'(^|,)\s*Long read\s*(,|$)')",
        "rank_score desc",
    ),
    "protein": ("not known and starts_with(finding,'Predicted ')", "rank_score desc"),
    "recurrent": ("not known and replicated_studies>=3", "rank_score desc"),
}
_TIES = "rank_score desc nulls last,lo,hi,strand"


def _plural(n, word):
    return f"{n:,} {word}{'' if n == 1 else 's'}"


def _difference(row):
    points = abs(row["delta"]) * 100
    what = {"cassette": "Exon included", "donor": "Used", "acceptor": "Used"}.get(
        row["site"], "Used"
    )
    more = "more" if row["delta"] > 0 else "less"
    text = f"{what} {points:.0f} points {more} in {row['arm_a']} than in {row['arm_b']}"
    if row["method"] == "paired":
        sizes = _plural(row["n_a"], "matched pair")
    else:
        sizes = f"{row['n_a']:,} vs {row['n_b']:,} samples"
    return f"{text} ({row['study']}, {sizes})"


def describe(kind, row):
    """One plain sentence, with the group sizes that support it."""
    if kind == "tested":
        p = row["adjusted"]
        shown = "below 1e-300" if p == 0 else f"{p:.2g}"
        return f"{_difference(row)}. Adjusted P {shown}."
    if kind == "observed":
        return f"{_difference(row)}. Not statistically tested."
    if kind == "specific":
        units = row["rare_units"]
        eligible = max(units, round(units / row["rare_detection"]))
        return (
            f"Found in {units:,} of {eligible:,} samples of {row['rare_group']} "
            f"({row['rare_study']}), and less often in a comparison group."
        )
    if kind == "repeated":
        review, label, outcome = row["finding"].split(" · ", 2)
        # The label itself can contain the separator, so read the outcome from the end.
        label, _, outcome = f"{label} · {outcome}".rpartition(" · ")
        count, _, direction = outcome.split()
        found, total = count.split("/")
        change = "Used more" if direction == "increases" else "Used less"
        note = "" if review == "Matched" else " The study settings differ."
        return f"{change} in {found} of {total} studies of {label}.{note}"
    if kind == "disease":
        return disease_view.describe(row["disease_hit"])
    if kind == "topic":
        return repeats.describe(row["topic_hit"])
    if kind == "long_read":
        return "Present in GTEx long-read transcripts."
    if kind == "protein":
        change = row["finding"].removeprefix("Predicted ")
        return f"Predicted protein effect: {change}, if the rest of the transcript is unchanged."
    studies = _plural(row["replicated_studies"], "study").replace("studys", "studies")
    return f"Found in at least two samples in each of {studies}."


def choose(rows, limit=PER_CLASS):
    """Take turns through the reasons. rows carry one rank per reason, or None."""
    picked = {}
    for rank in range(1, limit + 1):
        for kind in REASONS:
            for row in rows:
                if row["ranks"][kind] != rank or len(picked) >= limit:
                    continue
                key = (row["chrom"], row["lo"], row["hi"], row["strand"])
                if key not in picked:
                    kinds = [kind, *(k for k in REASONS if k != kind and row["ranks"][k])]
                    picked[key] = (row, kinds)
    return list(picked.values())


def _projection(columns):
    return ",".join(
        "cast(cid as varchar) as cid" if name == "cid" else name for name in columns
    )


def _with_studies(web, where, values):
    """SQL for the evidence rows with the best topic and the best disease of each junction."""
    sql = f"select * from read_parquet(?,hive_partitioning=false) where {where}"
    paths = list(values)
    for name, best in (("topic_hit", repeats.best_topic), ("disease_hit", disease_view.best_disease)):
        found = best(web, where) if web else None
        if found is None:
            sql = f"select *,null as {name} from ({sql})"
            continue
        inner, files = found
        sql = f"select r.*,{name} from ({sql}) r left join ({inner}) using(chrom,lo,hi,strand)"
        paths += [*files, *values]
    return sql, paths


def load_keys(connection, folder, partition, columns, items, read):
    """Return named junctions in the given order, each with every reason that holds."""
    groups = {}
    for item in items:
        groups.setdefault(partition(item["chrom"]), []).append(item)
    flags = ",".join(
        f"coalesce({condition},false) as why_{kind}"
        for kind, (condition, _) in REASONS.items()
    )
    found = {}
    for name, members in groups.items():
        path = folder / name
        if not path.is_file():
            continue
        wanted = ",".join(["(?,?,?,?)"] * len(members))
        located, extra = _with_studies(
            folder.parent,
            f"lo in ({','.join('?' * len(members))}) and (chrom,lo,hi,strand) in ({wanted})",
            [
                *(m["lo"] for m in members),
                *(m[part] for m in members for part in ("chrom", "lo", "hi", "strand")),
            ],
        )
        rows = read(
            connection,
            f"select {_projection(columns)},topic_hit,disease_hit,{flags} from ({located})",
            [str(path), *extra],
        )
        for row in rows:
            held = [kind for kind in REASONS if row.pop(f"why_{kind}")]
            row["reasons"] = [dict(kind=k, text=describe(k, row)) for k in held]
            del row["topic_hit"], row["disease_hit"]
            found[row["chrom"], row["lo"], row["hi"], row["strand"]] = row
    keys = [(i["chrom"], i["lo"], i["hi"], i["strand"]) for i in items]
    return [found[key] for key in dict.fromkeys(keys) if key in found]


def load(connection, path, columns, where, values, read, web=None):
    """Return the known picks, then the novel picks. read runs the bounded query."""
    ranked = ",".join(
        f"if(coalesce({condition},false),row_number() over(partition by known,"
        f"coalesce({condition},false) order by {order} nulls last,{_TIES}),null) as why_{kind}"
        for kind, (condition, order) in REASONS.items()
    )
    names = _projection(columns)
    keep = " or ".join(f"why_{kind}<={PER_CLASS}" for kind in REASONS)
    located, values = _with_studies(web, where, values)
    found = read(
        connection,
        f"""with locus as materialized ({located}),
        ranked as (select *,{ranked} from locus)
        select {names},topic_hit,disease_hit,{",".join(f"why_{kind}" for kind in REASONS)} from ranked where {keep} order by {_TIES}""",
        [str(path), *values],
    )
    for row in found:
        row["ranks"] = {kind: row.pop(f"why_{kind}") for kind in REASONS}
    output = []
    for known in (True, False):
        for row, kinds in choose([r for r in found if r["known"] is known]):
            reasons = [dict(kind=k, text=describe(k, row)) for k in kinds]
            row = {**{name: row[name] for name in columns}, "reasons": reasons}
            output.append(row)
    return output
