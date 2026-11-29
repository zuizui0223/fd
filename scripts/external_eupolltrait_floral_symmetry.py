#!/usr/bin/env python3
"""Does floral symmetry distinguish the visitor-size patterns of different plant genera?"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from eupolltrait_plant_swap import contrast_rows
from eupolltrait_plant_swap_summary import DRAWS, SEED, TIE_TOLERANCE
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, SOURCES, download
from external_wang_nhm_trait_bridge import FILES, ROOT, wang_keys, wang_tables
from tropical_pollinator_source_preflight import get


PAIR = ["plant_a", "plant_b"]
SITES = ["study", "year", "site_a", "site_b"]
STATES = ["same_symmetry", "opposite_symmetry"]
STRICT = "unannotated_without_four_families"


def flower_source(folder):
    pins = {}
    for filename, expected in FILES.items():
        data = get(ROOT + filename + "?download=1", maxbytes=15_000_000)
        if hashlib.md5(data).hexdigest() != expected:
            raise ValueError("Unexpected Wang source content: " + filename)
        (folder / filename).write_bytes(data)
        pins[filename] = {"md5": expected, "sha256": hashlib.sha256(data).hexdigest()}
    export = folder / "wang.csv"
    rdata = next(filename for filename in FILES if filename.endswith(".rdata"))
    expression = (
        'a<-commandArgs(TRUE); e<-new.env(parent=emptyenv()); obj<-load(a[1],envir=e); '
        'stopifnot(length(obj)==1L,is.data.frame(e[[obj]])); '
        'write.csv(e[[obj]],a[2],row.names=FALSE,na="")'
    )
    subprocess.run(["Rscript", "--vanilla", "-e", expression, str(folder / rdata), str(export)], check=True)
    frame = pd.read_csv(export, keep_default_na=False, dtype=str)
    lookup, _ = wang_tables(frame)
    keys, _ = wang_keys(frame)
    pairs = pd.DataFrame({"species": keys, "family": frame.Family_E.str.strip().str.casefold()})
    pairs = pairs.dropna().drop_duplicates()
    families = pairs.loc[~pairs.species.duplicated(keep=False)].set_index("species").family.to_dict()
    return lookup, families, pins


def prepare_roles(rows, labels, families):
    periods = SITES + (["month"] if "month" in rows else [])
    if rows.duplicated(periods + PAIR).any() or (rows.plant_a >= rows.plant_b).any():
        raise ValueError("Expected canonical, unique plant-pair/site-pair observations.")
    species = set(rows.plant_a) | set(rows.plant_b)
    complete = rows.plant_a.isin(labels) & rows.plant_b.isin(labels)
    intergenus = rows.plant_a.str.split().str[0] != rows.plant_b.str.split().str[0]
    paired = rows.loc[complete & intergenus].copy()
    paired["gain"] = paired.swapped - paired.same
    paired["category"] = np.where(paired.plant_a.map(labels) == paired.plant_b.map(labels), *STATES)
    roles = pd.concat([
        paired[periods + [first, second, "gain", "category"]].rename(columns={first:"focal", second:"alternative"})
        for first, second in [PAIR, PAIR[::-1]]
    ], ignore_index=True)
    for role in ["focal", "alternative"]:
        roles[role + "_family"] = roles[role].map(families)
    carrier = set(roles.focal)
    mixed = {}
    for field, taxon in [("genera", lambda s: s.split()[0]), ("families", families.get)]:
        states = {}
        for s in carrier:
            key = taxon(s)
            if key:
                states.setdefault(key, set()).add(labels[s])
        mixed[field] = {"total": len(states), "with_both_states": sum(len(v) == 2 for v in states.values())}
    audit = {"input_quartets": len(rows), "input_plants": len(species),
             "plants_with_label": len(species & labels.keys()), "both_plants_labelled": int(complete.sum()),
             "eligible_different_genus_quartets": len(paired), "eligible_plants": len(carrier),
             "eligible_states": dict(Counter(labels[s] for s in carrier)), "taxonomic_variation": mixed,
             "quartets_by_symmetry": {k: int(v) for k,v in paired.category.value_counts().items()}}
    return roles, audit


def paired_contexts(roles, exact_family=False):
    keys = SITES + (["month"] if "month" in roles else []) + ["focal"]
    if exact_family:
        keys += ["alternative_family"]
    table = roles.groupby(keys + ["category"]).gain.mean().unstack("category")
    return table.reindex(columns=STATES).dropna()


def study_estimates(context):
    # Average families within the fixed site pair for the exact-alternative-family diagnostic.
    if "alternative_family" in context.index.names:
        context = context.groupby(level=[k for k in context.index.names if k != "alternative_family"]).mean()
    keep = ["study", "year", "focal"]
    if "month" in context.index.names:
        context = context.groupby(level=keep + ["month"]).mean()
    plant = context.groupby(level=keep).mean()
    year = plant.groupby(level=["study", "year"]).mean()
    return year.groupby(level="study").mean()


def intervals(estimates, groups):
    membership = np.array([groups[s] for s in estimates.index])
    labels, codes = np.unique(membership, return_inverse=True)
    n = len(labels)
    if n < 2:
        return {"ci95": None, "delete_group_difference_range": None}
    counts = np.random.default_rng(SEED).multinomial(n, np.full(n, 1/n), size=DRAWS)
    weights = counts[:, codes]
    draws = (weights @ estimates.to_numpy()) / weights.sum(axis=1)
    deleted = [float(estimates[membership != group].mean()) for group in labels]
    return {"ci95": np.quantile(draws, [.025, .975]).tolist(),
            "delete_group_difference_range": [min(deleted), max(deleted)]}


def signed_size(rows, labels, groups, families=None):
    # Among opposite-symmetry pairs orient the two plant-specific means before aggregating.
    a, b = rows.plant_a.map(labels), rows.plant_b.map(labels)
    candidate = a.notna() & b.notna() & a.ne(b)
    keep = candidate & rows.plant_a.str.split().str[0].ne(rows.plant_b.str.split().str[0])
    pairs = rows.loc[keep].copy()
    raw = pairs.plant_b_mean_log2_itd - pairs.plant_a_mean_log2_itd
    pairs["delta"] = raw.where(b.loc[keep].eq("bilateral"), -raw)
    pair_year = ["study", "year", *PAIR]
    if "month" in pairs:
        cell = pairs.groupby([*pair_year, "month"]).delta.mean().groupby(level=pair_year).mean()
    else:
        cell = pairs.groupby(pair_year).delta.mean()
    study = cell.groupby(level=["study", "year"]).mean().groupby(level="study").mean()
    family_counts = {}
    if families is not None:
        same_family = pairs.loc[pairs.plant_a.map(families).eq(pairs.plant_b.map(families))]
        family_counts = {"same_family_quartets": len(same_family),
                         "same_family_plant_pairs": len(same_family[PAIR].drop_duplicates()),
                         "same_family_studies": int(same_family.study.nunique())}
    return {**family_counts, "quartets": len(pairs), "plant_pairs": len(pairs[PAIR].drop_duplicates()),
            "studies": len(study), "groups": len({groups[s] for s in study.index}),
            "study_directions": {"positive": int((study > TIE_TOLERANCE).sum()),
                                 "negative": int((study < -TIE_TOLERANCE).sum()),
                                 "tie": int((study.abs() <= TIE_TOLERANCE).sum())},
            "bilateral_minus_radial_log2_itd": float(study.mean()) if len(study) else None,
            **intervals(study, groups)}


def paired_summary(roles, groups, exact_family=False):
    matched = paired_contexts(roles, exact_family)
    studies = study_estimates(matched)
    gap = studies.opposite_symmetry - studies.same_symmetry
    study_groups = np.array([groups[s] for s in studies.index])
    group_ids = np.unique(study_groups)
    frame = matched.index.to_frame(index=False)
    focal = frame.focal.unique()
    result = {
        "contexts": len(matched), "focal_species": len(focal), "focal_genera": len({s.split()[0] for s in focal}),
        "study_year_site_pairs": len(frame[SITES].drop_duplicates()), "studies": len(studies), "groups": len(group_ids),
        "same_symmetry_gain": None, "opposite_symmetry_gain": None, "difference": None, "ci95": None,
        "study_directions": {"positive": 0, "negative": 0, "tie": 0}, "delete_group_difference_range": None,
    }
    if exact_family:
        result["contributing_alternative_families"] = sorted(frame.alternative_family.unique())
    if studies.empty:
        return result
    result.update(same_symmetry_gain=float(studies.same_symmetry.mean()),
                  opposite_symmetry_gain=float(studies.opposite_symmetry.mean()), difference=float(gap.mean()),
                  study_directions={"positive": int((gap > TIE_TOLERANCE).sum()),
                                    "negative": int((gap < -TIE_TOLERANCE).sum()),
                                    "tie": int((gap.abs() <= TIE_TOLERANCE).sum())})
    result.update(intervals(gap, groups))
    return result


def shared_calendar(annual, monthly, labels, families, groups):
    # Use identical alternatives, site pairs, focal plants and month weights for both periods.
    keys = SITES + PAIR
    shared = monthly.merge(annual[keys + ["same", "swapped"]], on=keys, validate="many_to_one",
                           suffixes=("", "_annual"))
    effects = {}
    for period in ["month", "annual"]:
        rows = shared if period == "month" else shared.assign(same=shared.same_annual, swapped=shared.swapped_annual)
        roles, _ = prepare_roles(rows, labels, families)
        matched = paired_contexts(roles)
        estimates = study_estimates(matched)
        effects[period] = estimates.opposite_symmetry - estimates.same_symmetry
    gap = effects["annual"] - effects["month"]
    assert gap.notna().all()
    return {"contexts": len(matched), "studies": len(gap), "groups": len({groups[s] for s in gap.index}),
            "month_difference": float(effects["month"].mean()) if len(gap) else None,
            "annual_difference": float(effects["annual"].mean()) if len(gap) else None,
            "annual_minus_month": float(gap.mean()) if len(gap) else None, **intervals(gap, groups)}


def panel(rows, labels, families, groups, diagnostics=False):
    roles, support = prepare_roles(rows, labels, families)
    result = {"coverage": support, "matched": paired_summary(roles, groups)}
    if diagnostics:
        known = roles.dropna(subset=["focal_family", "alternative_family"])
        assert len(known) == len(roles)  # the strict Wang scope requires a unique known family
        other = known.loc[known.focal_family != known.alternative_family]
        result["both_alternatives_outside_focal_family"] = paired_summary(other, groups)
        result["exact_alternative_family"] = paired_summary(known, groups, exact_family=True)
        result["one_plant_family_omitted"] = {}
        for family in sorted(known.focal_family.unique()):
            reduced = known.loc[(known.focal_family != family) & (known.alternative_family != family)]
            context = paired_contexts(reduced)
            study = study_estimates(context)
            gap = study.opposite_symmetry - study.same_symmetry
            result["one_plant_family_omitted"][family] = {
                "difference": float(gap.mean()) if len(gap) else None, "studies": len(study),
                "groups": len({groups[s] for s in study.index}), "contexts": len(context),
            }
    return result


def self_test():
    names = ["alba minor", "beta major", "gamma major", "theta minor", "zeta minor"]
    labels = dict(zip(names, ["radial", "radial", "bilateral", "bilateral", "bilateral"]))
    families = dict(zip(names, ["x", "y", "y", "z", "z"]))
    rows = pd.DataFrame([
        ("s", 1, 1, 2, names[0], names[1], 2, 3),
        ("s", 1, 1, 2, names[0], names[2], 0, 3),
        ("s", 1, 1, 2, names[0], names[3], 0, 9),
        ("t", 1, 1, 2, names[0], names[1], 2, 3),
        ("t", 1, 1, 2, names[0], names[2], 2, 2),
        ("u", 1, 1, 2, names[1], names[3], 0, 100),
    ], columns=SITES + PAIR + ["same", "swapped"])
    groups = {"s": "s", "t": "t", "u": "u"}
    result = panel(rows, labels, families, groups, diagnostics=True)
    assert result["matched"]["difference"] == 2 and result["matched"]["contexts"] == 2
    assert result["matched"]["ci95"] == [-1., 5.]
    assert result["exact_alternative_family"]["difference"] == .5
    assert result["one_plant_family_omitted"]["y"]["difference"] is None
    assert panel(rows.iloc[:1], {}, families, groups)["matched"]["difference"] is None
    monthly = pd.concat([rows.assign(month=4), rows.iloc[[0, 1]].assign(month=5)])
    assert panel(monthly, labels, families, groups)["matched"]["difference"] == 1.25
    shared = shared_calendar(rows, monthly, labels, families, groups)
    assert shared["annual_minus_month"] == 0. and shared["contexts"] == 3
    directed = rows.assign(plant_a_mean_log2_itd=1., plant_b_mean_log2_itd=3.)
    assert signed_size(directed, labels, groups)["bilateral_minus_radial_log2_itd"] == 2.
    reverse = {p: "radial" if state == "bilateral" else "bilateral" for p, state in labels.items()}
    assert signed_size(directed, reverse, groups)["bilateral_minus_radial_log2_itd"] == -2.
    assert signed_size(directed, {}, groups)["bilateral_minus_radial_log2_itd"] is None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if not args.out:
        parser.error("--out is required to run the empirical analysis")
    taxonomy, bee_measurements, _, trait_pins = load_traits()
    traits, _ = corrected_traits(bee_measurements, "bee")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        labels, families, flower_pins = flower_source(folder)
        network_pins = {key: download(BASE + key, folder / key, sha, 5_000_000, blob)
                        for key, (sha, blob) in SOURCES.items()}
        raw = pd.read_csv(folder / "Interaction_data.csv.gz", dtype=str, encoding_errors="replace", low_memory=False)
        metadata = pd.read_csv(folder / "Metadata.csv", dtype=str)
    assert len(raw) == 623476
    groups, _ = components(metadata)
    keys, _ = scope(metadata)
    validation_ids = set()
    results = {}
    for cohort, selection in [("validation", keys), ("discovery", None)]:
        net, _ = prepare_network(raw, metadata, eligible_study_year=selection)
        if cohort == "validation":
            validation_ids = set(net.Study_id)
        else:
            assert validation_ids.isdisjoint(net.Study_id)
        vis, _ = focal_visits(net, traits, taxonomy)
        annual, _ = contrast_rows(vis, traits, include_size_means=True)
        results[cohort] = panel(annual, labels[STRICT], families, groups, diagnostics=(cohort == "validation"))
        results[cohort]["directional_size"] = signed_size(annual, labels[STRICT], groups, families)
        if cohort == "validation":
            assert len(annual) == 23633
            results["validation_all_publisher_labels"] = panel(annual, labels["all_publisher_binary"], families, groups)
            monthly, _ = contrast_rows(vis.dropna(subset=["month"]), traits, month=True, include_size_means=True)
            results["validation_same_month"] = panel(monthly, labels[STRICT], families, groups)
            results["validation_same_month"]["directional_size"] = signed_size(monthly, labels[STRICT], groups, families)
            results["identical_annual_month_contexts"] = shared_calendar(annual, monthly, labels[STRICT], families, groups)
    result = {"source_pins": {"bee_traits": trait_pins, "network": network_pins, "flowers": flower_pins},
              "group_bootstrap": {"draws": DRAWS, "seed": SEED}, **results}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("FD_EUPOLLTRAIT_FLORAL_SYMMETRY_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
