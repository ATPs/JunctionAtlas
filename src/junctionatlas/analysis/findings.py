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


def rank_effects(effects):
    """Order screened hits by adjusted P, keeping magnitude order for other rows."""

    def priority(e):
        if (
            e["method"] in ("paired", "independent")
            and e["p"] is not None
            and e["adjusted"] is not None
            and 0 <= e["adjusted"] <= 0.05
            and e["delta"] is not None
            and abs(e["delta"]) >= 0.05
            and min(e["n_a"], e["n_b"]) >= 3
        ):
            return (0, e["adjusted"], -abs(e["delta"]), e["cid"], e["site"])
        return (1,)

    effects.sort(key=priority)
    return effects[0] if effects and priority(effects[0])[0] == 0 else None


def _differential(effect):
    site = effect["site"]
    metric = "cassette inclusion" if site == "cassette" else f"{site}-site usage"
    n_a, n_b = effect["n_a"], effect["n_b"]
    unit = effect.get("unit")
    if effect["method"] == "paired":
        units = f"{n_a:,} covered {'donor ' if unit == 'donor' else ''}pairs"
    else:
        label = {"cell_line": "cell lines", "donor": "donors"}.get(unit, "units")
        units = f"{n_a:,} vs {n_b:,} covered {label}"
    text = (
        f"{effect['study']} · {effect['arm_a']} vs {effect['arm_b']}. "
        f"{effect['delta'] * 100:+.1f} percentage points in {metric} "
        f"({units}, BH-adjusted P = {effect['adjusted']:.3g})."
    )
    if min(n_a, n_b) < 30:
        text += " Small covered cohort."
    return dict(kind="differential", text=text, cid=effect["cid"], site=site)


def _cross_study(summary, families):
    # Resolve the snapshot's leading family to the estimates in the detail view.
    if not summary.get("repeat_score") or not summary.get("finding"):
        return None
    parts = summary["finding"].split(" · ")
    if len(parts) != 3 or parts[0] not in ("Matched", "Related"):
        return None
    review = "exact" if parts[0] == "Matched" else "related"
    outcome = parts[2].split()
    if len(outcome) != 3:
        return None
    count, site, direction = outcome
    change = {"increases": "increased", "decreases": "decreased"}.get(direction)
    if not change:
        return None
    for f in families:
        if (f["label"], f["site"], f["review"]) == (parts[1], site, review):
            return dict(
                kind="replicated" if review == "exact" else "related",
                text=f"{f['label']}. {site.capitalize()}-site usage {change} in {count} studies.",
                family=f["family"],
                site=site,
            )
    return None


def prioritize(summary, detail, adjusted):
    """Summarize up to three distinct findings with evidence in detail."""
    highlights = [_differential(adjusted)] if adjusted else []
    repeat = _cross_study(summary, detail["families"])
    if repeat and repeat["kind"] == "replicated":
        highlights.append(repeat)
    direct = next(
        (
            r["long_read_model_count"]
            for layer in ("functional", "context")
            for r in detail[layer]
            if r.get("long_read_model_count")
        ),
        0,
    )
    if summary["known"] is False and direct:
        models = "model contains" if direct == 1 else "models contain"
        highlights.append(
            dict(
                kind="long_read",
                text=f"{direct:,} collapsed GTEx long-read transcript {models} this exact stranded junction.",
            )
        )
    if repeat and repeat["kind"] == "related":
        highlights.append(repeat)

    n1, n4 = summary["n1"], summary["n4"]
    support = dict(
        kind="support",
        text=f"{n1:,} records with reads. {n4:,} have at least four reads across {summary['studies']:,} identified studies.",
    )
    if n4 < 3:
        support["text"] += " Sparse support in the indexed RNA-seq records."
        highlights.append(support)

    groups = detail["abundance"]
    changes = detail["abundance_changes"]
    lead = groups[0] if groups else None
    if (
        lead
        and lead.get("other_label")
        and lead["detected"] >= 2
        and lead["eligible"]
        and lead["other_eligible"]
        and lead["detected"] / lead["eligible"]
        - lead["other_detected"] / lead["other_eligible"]
        >= 0.10
    ):
        assay = (
            f" This group used a specialized assay ({summary['rare_assay']})."
            if summary.get("rare_assay")
            else ""
        )
        highlights.append(
            dict(
                kind="rare",
                text=(
                    f"{lead['study']} · {lead['label']} had {lead['detected']:,}/{lead['eligible']:,} eligible units detected "
                    f"versus {lead['other_detected']:,}/{lead['other_eligible']:,} in {lead['other_label']}.{assay}"
                ),
            )
        )
    elif changes:
        x = changes[0]
        highlights.append(
            dict(
                kind="abundance",
                text=f"{x['study']} · {x['arm_a']} vs {x['arm_b']} ({x['jpm_a']:.3g} vs {x['jpm_b']:.3g} mean JPM).",
            )
        )
    elif lead and lead["detected"] >= 2:
        highlights.append(
            dict(
                kind="abundance",
                text=f"{lead['study']} · {lead['label']} · {lead['detected']:,}/{lead['eligible']:,} eligible units detected, {lead['mean_jpm']:.3g} mean JPM.",
            )
        )

    if not adjusted and summary.get("competitors") and summary.get("peak_usage"):
        for p in detail["profiles"]:
            if p["median"] is not None and (
                f"{p['study']} · {p['label']} · {p['site']}" == summary["peak_label"]
            ):
                highlights.append(
                    dict(
                        kind="usage",
                        text=f"{p['study']} · {p['label']} · {p['median']:.1%} median {p['site']}-site usage among {p['covered']:,} covered units.",
                    )
                )
                break
    predictions = detail["protein"]
    if predictions and predictions[0]["prediction_count"]:
        highlights.append(
            dict(
                kind="protein",
                text=predictions[0]["protein_label"] + ".",
            )
        )
    if n4 >= 3:
        highlights.append(support)
    return highlights[:3]


def load(c, web, partition, coords, jid, summary):
    root = web.parent

    def read(name, sql, *paths, params=()):
        return rows(
            c,
            sql,
            [
                str(web / name / partition),
                *(str(root / p) for p in paths),
                jid,
                *params,
            ],
        )

    profiles = read(
        "abundance",
        """select a.* exclude(jid,weight),g.study,g.field,g.label,
        coalesce(u.unit,'run') unit from read_parquet(?) a join read_parquet(?) g using(gid)
        left join (select distinct unnest([ga,gb]) gid,unit from read_parquet(?)) u using(gid)
        where jid=? order by gid is distinct from ?,detected/eligible*least(1,detected/5) desc,weight desc,gid limit 5""",
        "registry/groups.parquet",
        "comparisons.parquet",
        params=(summary.get("rare_gid"),),
    )
    for profile in profiles:
        if "other_eligible" in profile and not profile["other_eligible"]:
            profile["contrast_cid"] = None
    if profiles and profiles[0]["gid"] == summary.get("rare_gid"):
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
    return dict(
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
