#!/usr/bin/env python3
"""Compare floral visitor-size contrasts across sites differing in non-focal Bombus representation."""
import argparse
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from eupolltrait_plant_swap_summary import DRAWS, SEED
from external_eupolltrait_bee_genus_composition import study_means
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_floral_symmetry import STRICT, flower_source
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download


OUTCOMES = ["size_gap", "size_bilateral", "size_radial", "share_gap", "share_bilateral", "share_radial"]
PLANTS = ["plant_a", "plant_b"]
SITE_KEYS = ["study", "year", "site_a", "site_b"]
TOL = 1e-12


def background(first, second, plants, bil, rad):
    others = plants - {bil, rad}
    if len(others) < 3:
        return None
    pool1 = frozenset().union(*(first[g] for g in others if g in first))
    pool2 = frozenset().union(*(second[g] for g in others if g in second))
    if min(len(pool1), len(pool2)) < 5:
        return None
    return pool1, pool2


def collect(visits, traits, symmetry, monthly=False, shared_plants=False):
    period = ["Study_id", "year"] + (["month"] if monthly else [])
    fields = period + ["Latitude", "Longitude", PLANT, "name"]
    links = visits[fields].dropna().drop_duplicates()
    bombus = {s for s in traits if s.split()[0] == "bombus"}

    @lru_cache(maxsize=48000)
    def focal(roster):
        clean = sorted(roster - bombus)
        return (float(np.mean([traits[s] for s in sorted(roster)])), len(roster & bombus)/len(roster),
                float(np.mean([traits[s] for s in clean])) if clean else np.nan)

    rows = []
    flow = {"two_sites_with_both_focal_plants": 0, "background_support": 0, "ties_in_background_fraction": 0}
    for time, frame in links.groupby(period, sort=True):
        sites = []
        for point, cell in frame.groupby(["Latitude", "Longitude"], sort=True):
            rosters = cell.groupby(PLANT).name.agg(frozenset).to_dict()
            if len(rosters) >= 5 and cell.name.nunique() >= 5:
                sites.append((point, rosters))
        for (site1, first), (site2, second) in combinations(sites, 2):
            common = first.keys() & second.keys()
            bilaterals = sorted(g for g in common if symmetry.get(g) == "bilateral")
            radials = sorted(g for g in common if symmetry.get(g) == "radial")
            base = common if shared_plants else first.keys() | second.keys()
            for bil, rad in product(bilaterals, radials):
                if bil.split()[0] == rad.split()[0]:
                    continue
                flow["two_sites_with_both_focal_plants"] += 1
                pools = background(first, second, base, bil, rad)
                if pools is None:
                    continue
                flow["background_support"] += 1
                p1, p2 = pools
                n1, n2 = len(p1), len(p2)
                b1, b2 = len(p1 & bombus), len(p2 & bombus)
                if b1*n2 == b2*n1:
                    flow["ties_in_background_fraction"] += 1
                    continue
                # Positive orientation is higher minus lower background Bombus fraction.
                sign = 1 if b1*n2 > b2*n1 else -1
                x = sign * (b1/n1 - b2/n2)
                (u1, f1, c1), (v1, h1, d1) = focal(first[bil]), focal(first[rad])
                (u2, f2, c2), (v2, h2, d2) = focal(second[bil]), focal(second[rad])
                db, dr = sign*(u1-u2), sign*(v1-v2)
                fb, fr = sign*(f1-f2), sign*(h1-h2)
                rows.append((*time, site1, site2, bil, rad, x, min(b1,b2)==0,
                             2*max(n1,n2) <= 3*min(n1,n2), min(n1,n2), sign, db-dr, db, dr, fb-fr, fb, fr,
                             sign*((c1-d1)-(c2-d2))))
    cols = ["study", "year"] + (["month"] if monthly else []) + ["site_a", "site_b", *PLANTS, "x",
            "detection_switch", "richness_matched", "minimum_background_bees", "site_a_orientation", *OUTCOMES, "non_bombus_gap"]
    frame = pd.DataFrame.from_records(rows, columns=cols)
    assert len(frame) + flow["ties_in_background_fraction"] == flow["background_support"]
    return frame, flow


def summarize(rows, groups, outcomes, binary=False):
    pair_count = len(rows[PLANTS].drop_duplicates())
    nsites = len(rows[SITE_KEYS].drop_duplicates())
    study_count = rows.study.nunique()
    output = {"quartets": len(rows), "plant_pairs": pair_count, "study_year_site_pairs": nsites,
              "studies": int(study_count), "groups": len({groups[s] for s in rows.study.unique()}),
              "metrics": {}, "largest_group_denominator_share": None, "mean_difference_in_background_fraction": None}
    if not len(rows):
        return output
    # A binary detection switch has a unit predictor difference. Continuous estimates are
    # expressed per 0.10 increase in the non-focal Bombus richness fraction.
    predictor = np.ones(len(rows)) if binary else rows.x.to_numpy()
    terms = rows.copy()
    terms["denominator"] = predictor**2
    for v in outcomes:
        terms[v] = predictor * rows[v]
    moments = study_means(terms, ["denominator", "x", *outcomes])
    denom = moments.denominator.to_numpy()
    output["mean_difference_in_background_fraction"] = float(moments.x.mean())
    group_ids, codes = np.unique([groups[s] for s in moments.index], return_inverse=True)
    n = len(group_ids)
    group_weights = np.bincount(codes, weights=denom)
    output["largest_group_denominator_share"] = float(group_weights.max() / group_weights.sum())
    boot = None
    if n >= 2:
        counts = np.random.default_rng(SEED).multinomial(n, np.full(n, 1/n), size=DRAWS)
        boot = counts[:, codes]
    scale = 1. if binary else .10
    for v in outcomes:
        num = moments[v].to_numpy()
        slopes = scale * num / denom
        record = {"estimate": float(scale * num.sum()/denom.sum()), "ci95": None, "equal_survey_slopes": float(slopes.mean()),
                  "equal_survey_slopes_ci95": None, "positive_studies": int((slopes>TOL).sum()),
                  "negative_studies": int((slopes < -TOL).sum()), "delete_group_range": None}
        if boot is not None:
            sims = scale*(boot @ num)/(boot @ denom)
            deleted = [float(scale * num[codes!=i].sum()/denom[codes!=i].sum()) for i in range(n)]
            record.update(ci95=np.quantile(sims,[.025,.975]).tolist(),
                          equal_survey_slopes_ci95=np.quantile((boot @ slopes)/boot.sum(1),[.025,.975]).tolist(),
                          delete_group_range=[min(deleted), max(deleted)])
        output["metrics"][v] = record
    return output


def paired_backgrounds(all_rows, shared_rows, groups):
    keys = SITE_KEYS + PLANTS + (["month"] if "month" in all_rows else [])
    needed = keys + ["x", "size_gap", "site_a_orientation"]
    overlap = all_rows[needed].merge(shared_rows[needed], on=keys, suffixes=("_all", "_shared"),
                                     validate="one_to_one")
    out = {"quartets":len(overlap), "studies":int(overlap.study.nunique()),
           "groups":len({groups[s] for s in overlap.study.unique()}),
           "opposite_site_rank":int((overlap.site_a_orientation_all != overlap.site_a_orientation_shared).sum())}
    if overlap.empty:
        return {**out, "all_other_plants":None, "shared_plants":None, "shared_minus_all":None, "ci95":None}
    fields = []
    for k in ["all", "shared"]:
        x = overlap["x_"+k]
        overlap["xy_"+k] = x * overlap["size_gap_"+k]
        overlap["xx_"+k] = x**2
        fields += ["xy_"+k, "xx_"+k]
    m = study_means(overlap, fields)
    values = m.to_numpy()
    def slopes(w):
        parts = w @ values
        return .1*parts[...,0]/parts[...,1], .1*parts[...,2]/parts[...,3]
    a, s = slopes(np.ones(len(m)))
    labels, codes = np.unique([groups[st] for st in m.index], return_inverse=True)
    ci = None
    if len(labels) >= 2:
        n = len(labels)
        weights = np.random.default_rng(SEED).multinomial(n, np.full(n,1/n), size=DRAWS)[:, codes]
        ba, bs = slopes(weights)
        ci = np.quantile(bs-ba,[.025,.975]).tolist()
    return {**out, "all_other_plants":float(a), "shared_plants":float(s), "shared_minus_all":float(s-a), "ci95":ci}


def panel(visits, traits, labels, groups, monthly=False, sensitivities=False):
    rows, flow = collect(visits, traits, labels, monthly=monthly)
    switches = rows.loc[rows.detection_switch.eq(True)]
    positive = rows.dropna(subset=["non_bombus_gap"])
    results = {"flow": flow, "gradient": summarize(rows, groups, OUTCOMES),
               "one_background_nondetection": summarize(switches, groups, OUTCOMES, binary=True),
               "gradient_non_bombus": summarize(positive, groups, ["size_gap", "non_bombus_gap"]),
               "switch_non_bombus": summarize(switches.dropna(subset=["non_bombus_gap"]), groups,
                                              ["size_gap", "non_bombus_gap"], binary=True)}
    shared, common_flow = collect(visits, traits, labels, monthly=monthly, shared_plants=True)
    results["identical_background_plants"] = {"flow":common_flow, "gradient": summarize(shared, groups, OUTCOMES)}
    if sensitivities:
        results["same_comparisons_both_backgrounds"] = paired_backgrounds(rows, shared, groups)
        results["at_least_ten_background_bees"] = summarize(rows.loc[rows.minimum_background_bees.ge(10)], groups, OUTCOMES)
        comparable = rows.loc[rows.richness_matched.eq(True)]
        results["similar_background_richness"] = summarize(comparable, groups, OUTCOMES)
        results["switch_similar_background_richness"] = summarize(
            comparable.loc[comparable.detection_switch.eq(True)], groups, OUTCOMES, binary=True)
    return results


def self_test():
    plants = ["genus b", "other r", "third p", "fourth q", "fifth n"]
    bees = ["bombus one", "bombus two", "tiny one", "tiny two", "tiny three", "tiny four", "tiny five"]
    traits = dict(zip(bees, [4., 4., 1., 1., 1., 1., 1.]))
    records = []
    for site, rosters in [(1, [[0], [2], [0,2,3], [2,4], [5]]), (2, [[3], [2], [2,3], [4,5], [6]])]:
        for plant, members in zip(plants, rosters):
            records.extend(("a", 2020, site, 0, plant, bees[s]) for s in members)
    vis = pd.DataFrame(records + [records[0]], columns=["Study_id", "year", "Latitude", "Longitude", PLANT, "name"])
    labels = {plants[0]:"bilateral", plants[1]:"radial"}
    r, flow = collect(vis, traits, labels)
    assert len(r) == flow["background_support"] == 1 and r.iloc[0].x == .2
    assert r.iloc[0].size_gap == 3 and r.iloc[0].detection_switch and np.isnan(r.iloc[0].non_bombus_gap)
    out = summarize(r, {"a":"m"}, OUTCOMES)
    assert abs(out["metrics"]["size_gap"]["estimate"] - 1.5) < 1e-12
    switched = summarize(r, {"a":"m"}, OUTCOMES, binary=True)
    assert switched["metrics"]["size_gap"]["estimate"] == 3.
    # Swapping site orientation or symmetric fractional ties must leave support and sign well-defined.
    rev = vis.assign(Latitude=-vis.Latitude)
    assert collect(rev, traits, labels)[0].iloc[0].size_gap == 3.
    tied = vis.loc[vis.Latitude==1]
    assert collect(pd.concat([tied, tied.assign(Latitude=2)]), traits, labels)[1]["ties_in_background_fraction"] == 1
    assert len(collect(vis, traits, labels, shared_plants=True)[0]) == 1
    # Study-moment slope and arithmetic mean of survey slopes differ at unequal predictor spread.
    two = pd.concat([r,r.assign(study="b",x=.4,size_gap=0.)])
    check = summarize(two, {"a":"g1", "b":"g2"}, ["size_gap"])["metrics"]["size_gap"]
    assert np.allclose([check["estimate"], check["equal_survey_slopes"]], [.3,.75])
    assert np.allclose(check["ci95"], [0.,1.5])
    overlap = paired_backgrounds(two, two, {"a":"g1", "b":"g2"})
    assert overlap["ci95"] == [0.,0.] and overlap["opposite_site_rank"] == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required")
    taxonomy, measurements, _, bee_pins = load_traits()
    traits, _ = corrected_traits(measurements, "bee")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        sym, _, flower_pins = flower_source(folder)
        network_pins = {key: download(BASE + key, folder / key, sha, 5_000_000, blob)
                        for key, (sha,blob) in SOURCES.items()}
        raw = pd.read_csv(folder / "Interaction_data.csv.gz", dtype=str, encoding_errors="replace", low_memory=False)
        metadata = pd.read_csv(folder / "Metadata.csv", dtype=str)
    assert len(raw) == 623476
    groups, _ = components(metadata)
    keys, _ = scope(metadata)
    result = {"source_pins":{"bee_traits":bee_pins, "network":network_pins, "flowers":flower_pins},
              "bootstrap":{"draws":DRAWS, "seed":SEED}}
    studies = set()
    for cohort, selection in [("validation",keys), ("discovery",None)]:
        net, _ = prepare_network(raw, metadata, eligible_study_year=selection)
        assert studies.isdisjoint(net.Study_id)
        studies.update(net.Study_id)
        vis, _ = focal_visits(net, traits, taxonomy)
        result[cohort] = panel(vis, traits, sym[STRICT], groups, sensitivities=cohort=="validation")
        if cohort == "validation":
            result["validation_same_month"] = panel(vis, traits, sym[STRICT], groups, monthly=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("FD_EUPOLLTRAIT_BOMBUS_CONTEXT_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
