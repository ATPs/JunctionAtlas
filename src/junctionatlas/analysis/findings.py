"""Bounded exact Atlas 3 lookups. Scores and read reductions are built offline."""

from ..locus import rows
from . import protein


def group_effects(effects):
    families = {}
    for e in effects:
        key = (e["family"], e["site"])
        f = families.setdefault(
            key,
            dict(
                family=e["family"],
                site=e["site"],
                label=e["label"],
                review=e["review"],
                positive=0,
                negative=0,
                neutral=0,
                missing=0,
                weak=0,
                uncertain=0,
                effects=[],
            ),
        )
        if e["review"] != "uncertain":
            f["review"] = e["review"]
        delta = e["delta"]
        bucket = (
            "missing"
            if delta is None
            else "positive"
            if delta >= 0.05
            else "negative"
            if delta <= -0.05
            else "neutral"
        )
        if e["review"] == "uncertain":
            bucket = "uncertain"
        elif (
            bucket in ("positive", "negative")
            and min(e["detected"], e["competing"]) < 2
        ):
            bucket = "weak"
        e["outcome"] = bucket
        f[bucket] += 1
        e.update(ci_low=None, ci_high=None)
        f["effects"].append(e)
    return sorted(
        families.values(),
        key=lambda f: (
            f["review"] != "exact",
            -max(f["positive"], f["negative"]),
            f["family"],
            f["site"],
        ),
    )


def load(c, web, partition, coords, jid, summary):
    root = web.parent

    def read(name, sql, *paths):
        return rows(
            c, sql, [str(web / name / partition), *(str(root / p) for p in paths), jid]
        )

    profiles = read(
        "abundance",
        """select a.* exclude(jid,weight),g.study,g.field,g.label,
        coalesce(u.unit,'run') unit from read_parquet(?) a join read_parquet(?) g using(gid)
        left join (select distinct unnest([ga,gb]) gid,unit from read_parquet(?)) u using(gid)
        where jid=? order by detected/eligible*least(1,detected/5) desc,weight desc,gid limit 5""",
        "registry/groups.parquet",
        "comparisons.parquet",
    )
    for profile in profiles:
        if "other_eligible" in profile and not profile["other_eligible"]:
            profile["contrast_cid"] = None
    if summary.get("rare_gid") is not None:
        profiles.sort(key=lambda x: x["gid"] != summary["rare_gid"])
        lead = profiles[0]
        if lead.get("contrast_cid") is not None:
            other = rows(
                c,
                """select if(ga=?,arm_b,arm_a) as label from read_parquet(?)
                where cid=? and ? in (ga,gb) limit 1""",
                [
                    lead["gid"],
                    str(root / "comparisons.parquet"),
                    lead["contrast_cid"],
                    lead["gid"],
                ],
            )
            if other:
                lead["other_label"] = other[0]["label"]
        if summary.get("rare_assay"):
            evidence = rows(
                c,
                "select reason from read_parquet(?) where gid=? limit 1",
                [str(root / "assays.parquet"), lead["gid"]],
            )
            if evidence:
                lead["assay_evidence"] = evidence[0]["reason"]
    breadth = read(
        "abundance_breadth",
        """select a.* exclude(jid,rid),r.study,r.dataset,r.run,r.rail_id
        from read_parquet(?) a left join read_parquet(?) r on a.rid=r.rid and a.eligible_runs>0 where jid=? limit 1""",
        "registry/runs.parquet",
    )
    if breadth and not breadth[0]["eligible_runs"]:
        # A pooled sample can clear the depth threshold when no library does.
        breadth[0]["peak_jpm"] = None
    contrasts = read(
        "abundance_changes",
        """select a.* exclude(jid,cid,weight),cast(cid as varchar) cid,
        c.study,c.field,c.arm_a,c.arm_b,c.unit from read_parquet(?) a join read_parquet(?) c using(cid)
        where jid=? order by weight desc,a.cid limit 7""",
        "comparisons.parquet",
    )
    studies = read(
        "families",
        """select a.* exclude(jid,cid),cast(cid as varchar) cid,
        f.study,f.family,f.label,f.review,f.context,f.details,f.provenance,
        f.positive_label arm_a,f.reference_label arm_b from read_parquet(?) a
        join read_parquet(?) f using(cid) where jid=? order by family,site,f.study limit 128""",
        "families.parquet",
    )
    predictions = protein.load(c, web, partition, coords)
    findings = []
    if summary["repeat_score"] > 0:
        findings.append(
            dict(
                kind="related"
                if summary["finding"].startswith("Related")
                else "replicated",
                text=summary["finding"],
            )
        )
    if predictions and predictions[0]["prediction_count"]:
        findings.append(
            dict(
                kind="protein",
                text=predictions[0]["protein_label"] + " in a modeled transcript.",
            )
        )
    if contrasts:
        x = contrasts[0]
        findings.append(
            dict(
                kind="abundance",
                text=(
                    f"{x['study']} · {x['field']} · {x['arm_a'][:60]} versus {x['arm_b'][:60]} "
                    f"({x['jpm_a']:.3g} vs {x['jpm_b']:.3g} mean JPM)."
                ),
            )
        )
    elif profiles:
        x = profiles[0]
        findings.append(
            dict(
                kind="abundance",
                text=f"{x['study']} · {x['label']} · {x['detected']}/{x['eligible']} detected, {x['mean_jpm']:.3g} mean JPM.",
            )
        )
    if summary["peak_usage"] is not None:
        findings.append(
            dict(
                kind="usage",
                text=f"{summary['peak_label']} · {summary['peak_usage']:.1%} peak site usage.",
            )
        )
    findings.append(
        dict(
            kind="support",
            text=f"{summary['n1']:,} records with reads. {summary['n4']:,} have at least four reads across {summary['studies']:,} identified studies.",
        )
    )
    return dict(
        findings=findings[:3],
        abundance=profiles,
        abundance_breadth=breadth[0] if breadth else None,
        abundance_changes=contrasts,
        families=group_effects(studies),
        protein=predictions,
    )


# Student t 0.975 quantiles by residual df, generated with scipy.stats.t.ppf.
# The largest paired HCC cohort has 49 complete pairs.
_T95 = (
    None,
    12.70620474,
    4.30265273,
    3.18244631,
    2.77644511,
    2.57058184,
    2.44691185,
    2.36462425,
    2.30600414,
    2.26215716,
    2.22813885,
    2.20098516,
    2.17881283,
    2.16036866,
    2.14478669,
    2.13144955,
    2.1199053,
    2.10981558,
    2.10092204,
    2.09302405,
    2.08596345,
    2.07961384,
    2.07387307,
    2.06865761,
    2.06389856,
    2.05953855,
    2.05552944,
    2.05183052,
    2.04840714,
    2.04522964,
    2.04227246,
    2.03951345,
    2.03693334,
    2.0345153,
    2.03224451,
    2.03010793,
    2.028094,
    2.02619246,
    2.02439416,
    2.02269092,
    2.02107539,
    2.01954097,
    2.0180817,
    2.0166922,
    2.01536757,
    2.01410339,
    2.0128956,
    2.01174051,
    2.01063476,
)


def paired_intervals(output):
    """Reuse the offline paired standard errors only for identical study estimates."""
    estimates = {
        (row["site"], x["study"]): x
        for row in output.get("hcc_meta", [])
        for x in row["studies"]
    }
    for family in output.get("families", []):
        if family["family"] != "hcc_tumor_normal":
            continue
        for e in family["effects"]:
            x = estimates.get((family["site"], e["study"]))
            n = e["n_a"]
            if (
                x
                and 3 <= n <= len(_T95)
                and n == e["n_b"] == x["n_pairs"]
                and x["se"]
                and abs(x["delta"] - e["delta"]) < 1e-9
            ):
                width = x["se"] * _T95[n - 1]
                e.update(
                    ci_low=max(-1.0, e["delta"] - width),
                    ci_high=min(1.0, e["delta"] + width),
                )
