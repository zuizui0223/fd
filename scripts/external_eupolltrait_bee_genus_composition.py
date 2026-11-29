#!/usr/bin/env python3
"""Partition the cross-symmetry bee ITD contrast using observed visitor genera."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from eupolltrait_plant_swap import contrast_rows
from eupolltrait_plant_swap_summary import DRAWS, SEED, TIE_TOLERANCE
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_floral_symmetry import PAIR, SITES, STRICT, flower_source, intervals
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download


def genus(name):
    return name.split()[0]


def reference(species, traits):
    names = sorted(set(species))
    by_genus = defaultdict(list)
    bombus, others = [], []
    for s in names:
        value = traits[s]
        by_genus[genus(s)].append(value)
        (bombus if genus(s) == "bombus" else others).append(value)
    if not bombus or not others:
        raise ValueError("Both Bombus and other species must occur in the reference pool.")
    means = {g: float(np.mean(v)) for g, v in by_genus.items()}
    return {"genus_mean": means, "bombus_mean": float(np.mean(bombus)), "other_mean": float(np.mean(others)),
            "species": len(names), "genera": len(means), "bombus_species": len(bombus)}


def mean_of(roster, value):
    return float(np.mean([value(s) for s in sorted(roster)]))


def contrast(rosters, value):
    bil1, rad1, bil2, rad2 = (mean_of(r, value) for r in rosters)
    return ((bil1 - rad1) + (bil2 - rad2)) / 2


def shared_genus_site(bilateral, radial, traits):
    genera = {genus(s) for s in bilateral} & {genus(s) for s in radial}
    differences, changed = [], []
    for g in sorted(genera):
        b = {s for s in bilateral if genus(s) == g}
        r = {s for s in radial if genus(s) == g}
        diff = mean_of(b, traits.__getitem__) - mean_of(r, traits.__getitem__)
        differences.append(diff)
        if b != r:
            changed.append(diff)
    return differences, changed


def study_means(rows, fields):
    keys = ["study", "year", *PAIR]
    if "month" in rows.columns:
        pair_year = rows.groupby(keys + ["month"])[fields].mean().groupby(level=keys).mean()
    else:
        pair_year = rows.groupby(keys)[fields].mean()
    return pair_year.groupby(level=["study", "year"]).mean().groupby(level="study").mean()


def summarize(rows, fields, groups):
    studies = study_means(rows, fields)
    def one(series):
        return {"estimate": float(series.mean()) if len(series) else None, **intervals(series, groups),
                "positive_studies": int((series > TIE_TOLERANCE).sum()),
                "negative_studies": int((series < -TIE_TOLERANCE).sum())}
    return {"quartets": len(rows), "plant_pairs": len(rows[PAIR].drop_duplicates()),
            "site_pairs_within_study_year": len(rows[SITES].drop_duplicates()),
            "studies": len(studies), "groups": len({groups[s] for s in studies.index}),
            "metrics": {field: one(studies[field]) for field in fields}}


def bombus_fraction_of_genus(rows, groups):
    values = study_means(rows, ["bombus_mix", "genus"])
    pooled = values.mean()
    result = {"estimate": None, "ci95": None, "positive_denominator_draws": 0}
    if values.empty or pooled["genus"] <= TIE_TOLERANCE:
        return result
    result["estimate"] = float(pooled["bombus_mix"] / pooled["genus"])
    membership = [groups[s] for s in values.index]
    labels, codes = np.unique(membership, return_inverse=True)
    n = len(labels)
    if n >= 2:
        counts = np.random.default_rng(SEED).multinomial(n, np.full(n, 1/n), size=DRAWS)
        sums = counts[:, codes] @ values.to_numpy()
        good = sums[:, 1] > TIE_TOLERANCE
        result["positive_denominator_draws"] = int(good.sum())
        if good.all():
            result["ci95"] = np.quantile(sums[:, 0]/sums[:, 1], [.025, .975]).tolist()
    return result


def genus_attribution(rosters, ref):
    # A common non-Bombus centre makes each contribution a signed, unit-invariant quantity.
    shares = [Counter(genus(s) for s in r) for r in rosters]
    results = {}
    for g in sorted(set().union(*shares)):
        if g == "bombus":
            raise ValueError("Genus attribution expects the non-Bombus rosters.")
        b = (shares[0][g]/len(rosters[0]) + shares[2][g]/len(rosters[2])) / 2
        r = (shares[1][g]/len(rosters[1]) + shares[3][g]/len(rosters[3])) / 2
        results[g] = (b, r, (b-r) * (ref["genus_mean"][g] - ref["other_mean"]))
    return results


def panel(visits, traits, labels, groups, ref, source_ref, monthly=False, by_genus=False):
    visits = visits.dropna(subset=["month"]) if monthly else visits
    quartets, _ = contrast_rows(visits, traits, month=monthly, include_size_means=True)
    a, b = quartets.plant_a.map(labels), quartets.plant_b.map(labels)
    keep = a.notna() & b.notna() & a.ne(b) & quartets.plant_a.map(genus).ne(quartets.plant_b.map(genus))
    selected = quartets.loc[keep]
    period = ["Study_id", "year"] + (["month"] if monthly else [])
    roster_keys = period + ["Latitude", "Longitude", PLANT]
    visitors = visits[roster_keys + ["name"]].drop_duplicates().groupby(roster_keys).name.agg(frozenset).to_dict()
    records, shared_counts, detail = [], Counter(), []
    cohort_genus_mean = lambda s: ref["genus_mean"][genus(s)]
    source_genus_mean = lambda s: source_ref["genus_mean"][genus(s)]
    for row in selected.itertuples():
        time = (row.study, row.year, row.month) if monthly else (row.study, row.year)
        bil, rad = (row.plant_a, row.plant_b) if labels[row.plant_a] == "bilateral" else (row.plant_b, row.plant_a)
        local = [visitors[(*time, *site, plant)] for site in (row.site_a, row.site_b) for plant in (bil, rad)]
        shared = (local[0] | local[1]) & (local[2] | local[3])
        rosters = [r - shared for r in local]
        if not all(rosters):
            raise ValueError("Empty roster after initial turnover filter.")
        full = contrast(rosters, traits.__getitem__)
        check = row.plant_a_mean_log2_itd - row.plant_b_mean_log2_itd
        if abs(full - (check if bil == row.plant_a else -check)) > 1e-12:
            raise ValueError("The signed quartet does not reproduce the published plant means.")
        proportions = [sum(genus(s) == "bombus" for s in r) / len(r) for r in rosters]
        bp, rp = (proportions[0] + proportions[2])/2, (proportions[1] + proportions[3])/2
        composition = contrast(rosters, cohort_genus_mean)
        binary = (bp-rp) * (ref["bombus_mean"] - ref["other_mean"])
        all_source = contrast(rosters, source_genus_mean)
        record = {k: getattr(row, k) for k in SITES + PAIR + (["month"] if monthly else [])}
        record.update(full=full, genus=composition, within=full-composition, bombus_mix=binary,
                      other_genus_mix=composition-binary, bombus_bilateral=bp, bombus_radial=rp,
                      bombus_share_gap=bp-rp, source_genus=all_source, source_within=full-all_source,
                      any_bombus=any(proportions), no_bombus=np.nan, no_bombus_genus=np.nan,
                      no_bombus_within=np.nan, loss=np.nan, common=np.nan, different_membership=np.nan)
        removed = [frozenset(s for s in r if genus(s) != "bombus") for r in rosters]
        if all(removed):
            after = contrast(removed, traits.__getitem__)
            after_genus = contrast(removed, cohort_genus_mean)
            record.update(no_bombus=after, loss=full-after, no_bombus_genus=after_genus,
                          no_bombus_within=after-after_genus)
            if by_genus:
                shares = genus_attribution(removed, ref)
                if abs(sum(v[2] for v in shares.values()) - after_genus) > 1e-12:
                    raise ValueError("Non-Bombus genus contributions do not sum to the genus contrast.")
                detail.append(shares)
        both_sites = [shared_genus_site(rosters[i], rosters[i+1], traits) for i in (0, 2)]
        if all(item[0] for item in both_sites):
            record["common"] = float(np.mean([np.mean(item[0]) for item in both_sites]))
            shared_counts["genus_site_occurrences"] += sum(len(item[0]) for item in both_sites)
            shared_counts["changed_memberships"] += sum(len(item[1]) for item in both_sites)
        if all(item[1] for item in both_sites):
            record["different_membership"] = float(np.mean([np.mean(item[1]) for item in both_sites]))
        records.append(record)
    if not records:
        raise ValueError("No strict opposite-symmetry quartet in the specified data panel.")
    data = pd.DataFrame(records)
    eligible = data.dropna(subset=["no_bombus"]).copy()
    shared_only = data.dropna(subset=["common"])
    full_fields = ["full", "genus", "within", "bombus_mix", "other_genus_mix", "bombus_bilateral",
                   "bombus_radial", "bombus_share_gap", "source_genus", "source_within"]
    drop_fields = ["full", "no_bombus", "loss", "no_bombus_genus", "no_bombus_within"]
    result = {
        "decomposition": summarize(data, full_fields, groups),
        "without_bombus": summarize(eligible, drop_fields, groups),
        "shared_genera_at_both_sites": summarize(shared_only, ["full", "common"], groups),
        "different_memberships_at_both_sites": summarize(data.dropna(subset=["different_membership"]),
                                                          ["full", "different_membership"], groups),
        "retention": {"quartets_with_bombus": int(data.any_bombus.sum()),
                      "retained_with_bombus_originally": int(eligible.any_bombus.sum()),
                      "retained_without_bombus_originally": int((~eligible.any_bombus).sum()),
                      "excluded_empty_after_bombus_deletion": len(data)-len(eligible)},
        "shared_genus_site_counts": dict(shared_counts),
        "cohort_reference": {k:v for k,v in ref.items() if k != "genus_mean"},
    }
    if by_genus:
        result["bombus_fraction_of_genus"] = bombus_fraction_of_genus(data, groups)
        genus_results = {}
        for g in sorted(set().union(*detail)):
            values = [entry.get(g, (0., 0., 0.)) for entry in detail]
            cols = ["bilateral_fraction", "radial_fraction", "genus_contribution"]
            eligible[cols] = values
            genus_results[g] = study_means(eligible, cols).mean().to_dict()
        result["non_bombus_genus_attribution"] = genus_results
    return result


def self_test():
    species = {"bombus one":3., "bombus two":5., "alpha one":0., "alpha two":2.,
               "theta one":1., "theta two":2.}
    ref = reference(species, species)
    assert ref["genus_mean"]["bombus"] == 4. and ref["other_mean"] == 1.25
    b, r = {"alpha two", "theta one"}, {"alpha one"}
    same, changed = shared_genus_site(b, r, species)
    assert same == changed == [2.]
    assert shared_genus_site(r, r, species) == ([0.], [])
    a = genus_attribution([b, r, b, r], ref)
    assert abs(a["theta"][2] + a["alpha"][2] - .25) < 1e-12
    # One contributor-group and multiple months exercise hierarchy and undefined intervals.
    test = pd.DataFrame([("A", 1, 1, 2, "p", "q", 4, 2.), ("A", 1, 2, 3, "p", "q", 4, 4.),
                         ("A", 1, 1, 2, "p", "q", 5, 9.)], columns=SITES + PAIR + ["month", "value"])
    result = summarize(test, ["value"], {"A": "A"})
    assert result["metrics"]["value"]["estimate"] == 6. and result["metrics"]["value"]["ci95"] is None
    stable_ratio = test.assign(bombus_mix=1., genus=2.)
    assert bombus_fraction_of_genus(stable_ratio, {"A": "A"})["estimate"] == .5
    empty = summarize(test.iloc[:0], ["value"], {})
    assert empty["quartets"] == 0 and empty["metrics"]["value"]["estimate"] is None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required for empirical analysis")
    taxonomy, bee_measurements, _, trait_pins = load_traits()
    traits, _ = corrected_traits(bee_measurements, "bee")
    source_ref = reference(traits, traits)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        labels, _, flower_pins = flower_source(folder)
        network_pins = {key: download(BASE + key, folder / key, sha, 5_000_000, blob)
                        for key, (sha, blob) in SOURCES.items()}
        raw = pd.read_csv(folder / "Interaction_data.csv.gz", dtype=str, encoding_errors="replace", low_memory=False)
        metadata = pd.read_csv(folder / "Metadata.csv", dtype=str)
    assert len(raw) == 623476
    groups, _ = components(metadata)
    keys, _ = scope(metadata)
    result = {"source_pins": {"bee_traits": trait_pins, "flowers": flower_pins, "network": network_pins},
              "source_reference": {k:v for k,v in source_ref.items() if k != "genus_mean"},
              "group_bootstrap": {"draws": DRAWS, "seed": SEED}}
    studies = set()
    for cohort, selection in [("validation", keys), ("discovery", None)]:
        net, _ = prepare_network(raw, metadata, eligible_study_year=selection)
        assert studies.isdisjoint(net.Study_id)
        studies.update(net.Study_id)
        vis, _ = focal_visits(net, traits, taxonomy)
        ref = reference(vis.name, traits)
        result[cohort] = panel(vis, traits, labels[STRICT], groups, ref, source_ref, by_genus=cohort=="validation")
        if cohort == "validation":
            result["validation_same_month"] = panel(vis, traits, labels[STRICT], groups, ref, source_ref, monthly=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("FD_EUPOLLTRAIT_BEE_GENUS_COMPOSITION_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
