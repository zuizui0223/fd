#!/usr/bin/env python3
"""Compare same and exchanged plant identities at the same two sites."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_month_match import calendar_dates
from external_eupolltrait_provenance import components
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_size_turnover import load_traits
from external_euppollnet_bee_loss import BASE, PLANT, SOURCES, download
from external_euppollnet_spatial_scaling import assign_genus


def focal_visits(network, traits, taxonomy):
    families = taxonomy.set_index("name").family.to_dict()
    matched = network.loc[
        network.group.eq("bee") & network.name.isin(traits) & network.name.map(families).eq(network.family),
        ["Study_id", "year", "Latitude", "Longitude", PLANT, "name", "Date"],
    ].copy().reset_index(drop=True)
    plants, names = assign_genus(pd.DataFrame({"plant": matched[PLANT].unique()}))
    matched_before = len(matched)
    matched[PLANT] = matched[PLANT].map(plants.set_index("plant").exact_name)
    matched = matched.dropna(subset=[PLANT])
    dated, dates = calendar_dates(matched)
    site_month = ["Study_id", "year", "Latitude", "Longitude", "month"]
    repeated = dated.groupby(site_month)["record_day"].transform("nunique") >= 2
    # Missing months affect monthly eligibility only. Keep all rows for the annual endpoint.
    matched = matched.assign(month=dated.loc[repeated, "month"].reindex(matched.index).astype("Int64"))
    return matched.drop(columns="Date"), {
        "trait_linked_rows": matched_before, "exact_plant_rows": len(matched),
        "exact_plant_names": names, "calendar_rows": dates["calendar_day_rows"],
        "rows_at_site_months_with_two_recorded_days": int(repeated.sum()),
    }


def one_panel(visits, traits, group_map, monthly=False, compare_genera=False):
    from eupolltrait_plant_swap import contrast_rows
    from eupolltrait_plant_swap_summary import summarize

    source = visits.dropna(subset=["month"]) if monthly else visits
    rows, flow = contrast_rows(source, traits, month=monthly)
    out = {"flow": flow, "all_plants": summarize(rows, group_map, monthly=monthly)}
    if compare_genera:
        from eupolltrait_matched_alternatives import matched_alternatives

        same_genus = rows.plant_a.str.split().str[0].eq(rows.plant_b.str.split().str[0])
        out["congeneric_focal_plants"] = summarize(rows.loc[same_genus], group_map)
        out["different_focal_genera"] = summarize(rows.loc[~same_genus], group_map)
        out["matched_alternatives"] = matched_alternatives(rows, group_map)
    return out


def primary_support(panel):
    stats = panel["all_plants"]
    support = stats["support"]
    size_ok = (support["groups"] >= 10 and support["plant_species"] >= 50
               and support["plant_genera"] >= 20 and support["study_year_site_pairs"] >= 30)
    intervals = (stats["component_bootstrap"]["gain_ci95"], stats["leave_one_group"]["gain_range"],
                 stats["leave_one_plant_genus"]["gain_range"])
    return {"sample_criteria_met": size_ok,
            "positive_interval_and_deletions": all(v is not None and v[0] > 0 for v in intervals)}


def analyze(raw, metadata, taxonomy, traits):
    keys, selection = scope(metadata)
    groups, _ = components(metadata)
    validation, _ = prepare_network(raw, metadata, eligible_study_year=keys)
    discovery, _ = prepare_network(raw, metadata)
    assert set(validation.Study_id).isdisjoint(set(discovery.Study_id))
    visits, intake = focal_visits(validation, traits, taxonomy)
    disc_visits, disc_intake = focal_visits(discovery, traits, taxonomy)
    assert intake["trait_linked_rows"] == 438950 and disc_intake["trait_linked_rows"] == 45164
    annual = one_panel(visits, traits, groups, compare_genera=True)
    return {
        "validation_candidate_studies": selection["validation_candidate_studies"],
        "intake": {"validation": intake, "discovery": disc_intake},
        "validation_annual": annual, "annual_support_checks": primary_support(annual),
        "validation_month": one_panel(visits, traits, groups, monthly=True),
        "discovery_annual": one_panel(disc_visits, traits, groups),
    }


def main():
    from eupolltrait_plant_swap import self_test as quartet_test
    from eupolltrait_plant_swap_summary import self_test as summary_test
    from eupolltrait_matched_alternatives import self_test as alternatives_test

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    quartet_test()
    summary_test()
    alternatives_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required for the empirical analysis")
    taxonomy, measurements, _, trait_pins = load_traits()
    traits, _ = corrected_traits(measurements, "bee")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        net_pins = {key: download(BASE + key, folder / key, digest, 5_000_000, blob)
                    for key, (digest, blob) in SOURCES.items()}
        raw = pd.read_csv(folder / "Interaction_data.csv.gz", dtype=str, encoding_errors="replace", low_memory=False)
        metadata = pd.read_csv(folder / "Metadata.csv", dtype=str)
    assert len(raw) == 623476
    result = {"trait_source_pins": trait_pins, "network_source_pins": net_pins, **analyze(raw, metadata, taxonomy, traits)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("FD_EUPOLLTRAIT_PLANT_IDENTITY_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
