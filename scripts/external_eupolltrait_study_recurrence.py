#!/usr/bin/env python3
"""Describe study-level recurrence of the two published annual validation estimates."""

import argparse
import json
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_local_dispersion import local_network
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits, network
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, SOURCES, download
from external_euppollnet_spatial_scaling import assign_genus, fixed_weights


ENDPOINTS = ("between_sites", "within_site")
METRICS = ["size_obs", "size_null", "size_gain"]
TIE_TOLERANCE = 1e-12
DIRECTIONS = ("positive", "negative", "tie")


def summarize_endpoint(rows, site_columns):
    """Apply the original plant-name rule globally, before splitting by study."""
    retained, name_audit = assign_genus(rows)
    cells = retained.groupby(["study", "year", "plant", "genus"], as_index=False)[METRICS].mean()
    records = retained.groupby("study")
    studies = {}
    for study, group in cells.groupby("study"):
        weights = fixed_weights(group)
        means = dict(zip(METRICS, np.average(group[METRICS], axis=0, weights=weights).tolist()))
        assert abs(means["size_null"] - means["size_obs"] - means["size_gain"]) < 1e-10
        source = records.get_group(study)
        studies[study] = {
            **means,
            "records": len(source),
            "study_years": int(group.year.nunique()),
            "plant_species": int(group.plant.nunique()),
            "plant_study_year_cells": len(group),
            "site_units": len(source[["year", *site_columns]].drop_duplicates()),
        }
    pooled = {
        "name_audit": name_audit,
        "studies": len(studies),
        "records": len(retained),
        "site_units": sum(row["site_units"] for row in studies.values()),
        "plant_species": int(cells.plant.nunique()),
        **dict(zip(METRICS, np.average(cells[METRICS], axis=0, weights=fixed_weights(cells)).tolist())),
    }
    for metric in METRICS:
        assert abs(np.mean([s[metric] for s in studies.values()]) - pooled[metric]) < 1e-10
    return studies, pooled


def direction(gain):
    if gain > TIE_TOLERANCE:
        return "positive"
    if gain < -TIE_TOLERANCE:
        return "negative"
    return "tie"


def distribution(values):
    if not values:
        return {"mean": None, "median": None, "min": None, "max": None}
    return {
        "mean": float(np.mean(values)),
        "median": float(np.median(values)),
        "min": min(values),
        "max": max(values),
    }


def sign_table(pairs):
    table = {a: {b: 0 for b in DIRECTIONS} for a in DIRECTIONS}
    for between, within in pairs:
        table[direction(between)][direction(within)] += 1
    return {
        "paired_units": len(pairs),
        "between_sign_by_within_sign": table,
        "gain_distribution": {
            endpoint: distribution([pair[i] for pair in pairs]) for i, endpoint in enumerate(ENDPOINTS)
        },
    }


def recurrence(studies, component_map, endpoints):
    """Keep absent endpoints explicit. For paired component means, match IDs first."""
    labels = {root: f"C{n:02d}" for n, root in enumerate(sorted(set(component_map.values())), start=1)}
    by_study = []
    paired = []
    by_component = defaultdict(list)
    paired_presence = {"both": 0, "between_only": 0, "within_only": 0, "neither": 0}
    marginals = {}
    for study in sorted(studies):
        group = labels[component_map[study]]
        between, within = (endpoints[ep].get(study) for ep in ENDPOINTS)
        by_study.append({"study_id": study, "component": group, "between_sites": between, "within_site": within})
        if between is not None and within is not None:
            pair = (between["size_gain"], within["size_gain"])
            paired.append(pair)
            by_component[group].append(pair)
            paired_presence["both"] += 1
        elif between is not None:
            paired_presence["between_only"] += 1
        elif within is not None:
            paired_presence["within_only"] += 1
        else:
            paired_presence["neither"] += 1
    for endpoint in ENDPOINTS:
        vals = [r[endpoint]["size_gain"] for r in by_study if r[endpoint] is not None]
        signs = [direction(x) for x in vals]
        marginals[endpoint] = {
            "contributing_studies": len(vals),
            "missing_studies": len(by_study) - len(vals),
            **{s: signs.count(s) for s in DIRECTIONS},
            "gain_distribution": distribution(vals),
        }

    component_rows = []
    component_pairs = []
    for group, pairs in sorted(by_component.items()):
        between, within = np.mean(pairs, axis=0).tolist()
        component_pairs.append((between, within))
        component_rows.append({
            "component": group,
            "matched_studies": len(pairs),
            "between_sites_gain": between,
            "within_site_gain": within,
        })
    return {
        "candidate_studies": len(by_study),
        "study_records": by_study,
        "study_endpoint_availability": paired_presence,
        "study_marginals": marginals,
        "matched_studies": sign_table(paired),
        "matched_component_records": component_rows,
        "matched_components": sign_table(component_pairs),
        "tie_absolute_tolerance": TIE_TOLERANCE,
    }


def self_test():
    # A has unequal years, plants per year and records per plant; A and B have different support.
    rows = pd.DataFrame([
        ("A", 1, "Rosa alba", 1, 0.0), ("A", 1, "Rosa alba", 2, 2.0),
        ("A", 1, "Salix alba", 1, 3.0), ("A", 2, "Rosa alba", 1, 8.0),
        ("B", 1, "Rosa alba", 1, 1.0),
    ], columns=["study", "year", "plant", "site", "size_gain"])
    rows["size_obs"] = 0.0
    rows["size_null"] = rows["size_gain"]
    data, pooled = summarize_endpoint(rows, ["site"])
    assert data["A"]["size_gain"] == 5 and pooled["size_gain"] == 3
    ids = list("ABCDE")
    roots = dict(zip(ids, ["x", "x", "y", "z", "w"]))
    def gains(values):
        return {s: {"size_gain": v} for s, v in values.items()}
    result = recurrence(ids, roots, {
        "between_sites": gains({"A": 0.3, "B": -0.3, "C": -0.1}),
        "within_site": gains({"A": 0.2, "B": 0.1, "C": 0.0, "D": -0.2}),
    })
    assert result["study_endpoint_availability"] == {"both": 3, "between_only": 0, "within_only": 1, "neither": 1}
    assert result["study_marginals"]["between_sites"]["missing_studies"] == 2
    assert result["matched_studies"]["between_sign_by_within_sign"]["negative"]["tie"] == 1
    assert result["matched_components"]["between_sign_by_within_sign"]["tie"]["positive"] == 1
    assert result["matched_components"]["paired_units"] == 2
    assert sum(row["matched_studies"] for row in result["matched_component_records"]) == 3
    assert direction(1e-14) == "tie"
    print("FD_EUPOLLTRAIT_RECURRENCE_SELF_TEST_PASS", flush=True)


def check_replay(pooled, counts, means):
    for key, expected in zip(("records", "site_units", "plant_species", "studies"), counts):
        assert pooled[key] == expected, (key, pooled[key], expected)
    np.testing.assert_allclose([pooled[k] for k in METRICS], means, rtol=0, atol=1e-10)


def validation_rows():
    """Reconstruct both original endpoints on the complete validation cohort."""
    tax, measurements, _, pins = load_traits()
    traits, _ = corrected_traits(measurements, "bee")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        network_pins = {}
        for name, (digest, blob) in SOURCES.items():
            network_pins[name] = download(BASE + name, work / name, digest, 5_000_000, blob)
        raw = pd.read_csv(work / "Interaction_data.csv.gz", dtype=str, encoding_errors="replace", low_memory=False)
        metadata = pd.read_csv(work / "Metadata.csv", dtype=str)
    assert len(raw) == 623476
    keys, selection = scope(metadata)
    studies = selection["validation_study_ids"]
    assert len(studies) == len(set(studies)) == 34
    validation, _ = prepare_network(raw, metadata, eligible_study_year=keys)
    component_map, _ = components(metadata)
    # Each original function starts its own seed and processes the complete cohort in its original order.
    cross_rows, _ = network(validation, traits, "bee", tax)
    local_rows, _ = local_network(validation, traits, tax)
    return cross_rows, local_rows, studies, component_map, pins, network_pins


def run():
    cross_rows, local_rows, studies, component_map, pins, network_pins = validation_rows()
    cross, cross_pooled = summarize_endpoint(cross_rows, ["site_a", "site_b"])
    check_replay(cross_pooled, (19618, 8073, 405, 29), (0.5458305637068172, 0.6553615384540565, 0.10953097474723927))
    local, local_pooled = summarize_endpoint(local_rows, ["site"])
    check_replay(local_pooled, (4390, 630, 571, 33), (0.48664528505345983, 0.618983878340045, 0.1323385932865852))
    assert (set(cross) | set(local)) <= set(studies)
    return {
        "source_pins": pins,
        "network_source_pins": network_pins,
        "pooled_replay": {"between_sites": cross_pooled, "within_site": local_pooled},
        **recurrence(studies, component_map, {"between_sites": cross, "within_site": local}),
        "scope": (
            "Descriptive recurrence of two existing annual endpoints on the same validation data. "
            "Direction refers to null minus observed mean absolute log2 ITD difference per study. "
            "Study and component sign counts describe point estimates, with no tests of individual "
            "studies or independent replication. Component means equally weight matched study IDs."
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required for an empirical run")
    result = run()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("FD_EUPOLLTRAIT_RECURRENCE_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
