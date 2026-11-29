#!/usr/bin/env python3
"""Compare magnitudes of two annual survey effects, including disjoint-site estimates."""

import argparse
import json
from pathlib import Path

import numpy as np

import eupolltrait_disjoint_sites as splits
import eupolltrait_magnitude_inference as inference
from external_eupolltrait_study_recurrence import validation_rows
from external_euppollnet_spatial_scaling import assign_genus


RECURRENCE = (
    Path(__file__).resolve().parents[1] / "results" / "20261128_external_euppollnet"
    / "eupolltrait_study_recurrence_verified.json"
)


def annual_gains(rows):
    cells = rows.groupby(["study", "year", "plant", "genus"]).size_gain.mean()
    annual = cells.groupby(level=["study", "year"]).mean()
    return annual.groupby(level="study").mean()


def analyze(between, within, archive):
    """Inputs are the same globally name-filtered records used for the archived survey gains."""
    records = archive["result"]["study_records"]
    for rows, endpoint in ((between, "between_sites"), (within, "within_site")):
        gains = annual_gains(rows)
        known = {r["study_id"]: r[endpoint] for r in records if r[endpoint] is not None}
        assert set(gains.index) == set(known)
        assert len(rows) == sum(r["records"] for r in known.values())
        assert rows.groupby("study").size().to_dict() == {s: r["records"] for s, r in known.items()}
        np.testing.assert_allclose(gains, [known[s]["size_gain"] for s in gains.index], atol=1e-12, rtol=0)
    matched = sorted(
        (r for r in records if r["between_sites"] is not None and r["within_site"] is not None),
        key=lambda r: r["study_id"],
    )
    studies = [r["study_id"] for r in matched]
    groups = [r["component"] for r in matched]
    assert len(studies) == 29 and len(set(groups)) == 14
    x = np.array([r["between_sites"]["size_gain"] for r in matched])
    y = np.array([r["within_site"]["size_gain"] for r in matched])
    x_null = np.array([r["between_sites"]["size_null"] for r in matched])
    y_null = np.array([r["within_site"]["size_null"] for r in matched])
    assert np.all(x_null > 0) and np.all(y_null > 0)
    split_x, split_y = splits.split_estimates(between, within, studies)
    assert split_x.shape == split_y.shape == (200, len(studies))
    paired = np.isfinite(split_x) & np.isfinite(split_y)
    # The two null means use identical site partitions and hierarchical weights as the gains.
    split_nx, split_ny = splits.split_estimates(
        between.assign(size_gain=between["size_null"]), within.assign(size_gain=within["size_null"]), studies
    )
    np.testing.assert_array_equal(np.isfinite(split_x), np.isfinite(split_nx))
    np.testing.assert_array_equal(np.isfinite(split_y), np.isfinite(split_ny))
    relative_x = np.divide(split_x, split_nx, out=np.full_like(split_x, np.nan), where=split_nx > 0)
    relative_y = np.divide(split_y, split_ny, out=np.full_like(split_y, np.nan), where=split_ny > 0)
    return {
        "parent_artifact_member_sha256": archive["receipt"]["artifact_member_sha256"],
        "checked_estimates": sum(r[k] is not None for r in records for k in ("between_sites", "within_site")),
        "matched_studies": len(studies),
        "matched_provenance_groups": len(set(groups)),
        "site_split_seed": 20261129,
        "coordinate_partitions": 100,
        "orientations": len(split_x),
        "valid_orientations_by_study": dict(zip(studies, paired.sum(axis=0).tolist())),
        "statistics": inference.summarize(x, y, groups, split_x, split_y),
        "proportional_scale_sensitivity": {
            "definition": "Ratio of the hierarchically weighted gain to the corresponding weighted null distance",
            "full_null_distance_rho": inference.scalar_rho(x_null, y_null),
            "paired_split_estimates_with_zero_denominator": int((paired & ((split_nx == 0) | (split_ny == 0))).sum()),
            "statistics": inference.summarize(x / x_null, y / y_null, groups, relative_x, relative_y),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    splits.self_test()
    inference.self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out is required for an empirical run")
    archive = json.loads(RECURRENCE.read_text(encoding="utf-8"))
    cross_rows, local_rows, _, _, trait_pins, network_pins = validation_rows()
    assert trait_pins == archive["result"]["source_pins"]
    assert network_pins == archive["result"]["network_source_pins"]
    between, _ = assign_genus(cross_rows)
    within, _ = assign_genus(local_rows)
    result = analyze(between, within, archive)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("FD_EUPOLLTRAIT_MAGNITUDE_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
