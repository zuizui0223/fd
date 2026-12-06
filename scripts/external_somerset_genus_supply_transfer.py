#!/usr/bin/env python3
"""Frozen, bounded spatial prediction of genus-resolved carried-pollen RRA.

Survey-only genus frame; exact specimen dates; no inferred ingestion, preference,
nutrient conservation, temporal transfer, or compensatory pollination.
"""
import argparse
import hashlib
import itertools
import json
import platform
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from external_available_resource_use_intake import SPECS
from external_measured_resource_network_intake import acquire
from external_somerset_genus_supply import load_data

ROOT = Path(__file__).resolve().parents[1]
RECEIPT = ROOT / "results/20261203_regional_lineage_shock/available_resource_pollen_loads_intake_verified_job_log.json"
PLAN = ROOT / "docs/EXTERNAL_SOMERSET_GENUS_SUPPLY_TRANSFER_20261206.md"
FARMS = ("B", "EM", "ET")
BEES = ("Bombus.lapidarius", "Bombus.pascuorum", "Bombus.terrestris")
BASELINES = ("FU", "nectar", "pollen")
MODELS = ("supply_only", "shared_additive", "identity_additive", "shared_no_supply", "identity_no_supply")
TIE_TOLERANCE = 1e-12


def simplex_projection(v):
    """Euclidean projection onto {x >= 0, sum(x)=1}; no floor or tuning."""
    v = np.asarray(v, dtype=float)
    if v.ndim != 1 or len(v) == 0 or not np.isfinite(v).all():
        raise ValueError("invalid simplex input")
    ordered = np.sort(v)[::-1]
    cumulative = np.cumsum(ordered) - 1
    n = np.arange(1, len(v) + 1)
    positive = np.flatnonzero(ordered - cumulative / n > 0)
    rho = positive[-1]
    theta = cumulative[rho] / (rho + 1)
    out = np.maximum(v - theta, 0)
    if not np.isclose(out.sum(), 1, atol=1e-12, rtol=0):
        raise ValueError("simplex projection failed")
    return out


def validate_model_inputs(y, q, farms, labels, weights=None):
    if y.shape != q.shape or y.ndim != 2 or y.shape[1] < 2:
        raise ValueError("unaligned or degenerate composition arrays")
    if len(farms) != len(y) or len(labels) != len(y):
        raise ValueError("unaligned metadata")
    for a in (y, q):
        if not np.isfinite(a).all() or np.any(a < 0) or not np.allclose(a.sum(axis=1), 1, atol=1e-10, rtol=0):
            raise ValueError("invalid normalized composition")
    if set(farms) != set(range(3)) or set(labels) != set(range(3)):
        raise ValueError("three farms and three source bee identities required")
    for f, s in itertools.product(range(3), repeat=2):
        if np.sum((farms == f) & (labels == s)) < 2:
            raise ValueError("fewer than two individuals in a farm-by-bee cell")
    w = np.ones(len(y)) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != (len(y),) or not np.isfinite(w).all() or np.any(w <= 0):
        raise ValueError("invalid positive individual weights")
    return w


def predictions(y, q, farms, labels, weights=None):
    w = validate_model_inputs(y, q, farms, labels, weights)
    residuals = np.stack([
        np.stack([np.average((y - q)[(farms == f) & (labels == s)], axis=0,
                             weights=w[(farms == f) & (labels == s)]) for s in range(3)])
        for f in range(3)
    ])
    means = np.stack([
        np.stack([np.average(y[(farms == f) & (labels == s)], axis=0,
                             weights=w[(farms == f) & (labels == s)]) for s in range(3)])
        for f in range(3)
    ])
    pred = {m: np.empty_like(y) for m in MODELS}
    pred["supply_only"][:] = q
    for held in range(3):
        training = [f for f in range(3) if f != held]
        identity_residual = residuals[training].mean(axis=0)
        shared_residual = identity_residual.mean(axis=0)
        identity_mean = means[training].mean(axis=0)
        shared_mean = identity_mean.mean(axis=0)
        for i in np.flatnonzero(farms == held):
            pred["shared_additive"][i] = simplex_projection(q[i] + shared_residual)
            pred["identity_additive"][i] = simplex_projection(q[i] + identity_residual[labels[i]])
            pred["shared_no_supply"][i] = shared_mean
            pred["identity_no_supply"][i] = identity_mean[labels[i]]
    return pred


def score(y, q, farms, labels, weights=None):
    pred = predictions(y, q, farms, labels, weights)
    w = np.ones(len(y)) if weights is None else np.asarray(weights, dtype=float)
    errors = {m: np.sum((y - p) ** 2, axis=1) for m, p in pred.items()}
    folds = []
    for f in range(3):
        cells = []
        for s in range(3):
            mask = (farms == f) & (labels == s)
            cells.append({"bee": BEES[s], "n": int(mask.sum()), "individual_weight_sum": float(w[mask].sum()),
                          "loss": {m: float(np.average(e[mask], weights=w[mask])) for m, e in errors.items()}})
        losses = {m: float(np.mean([c["loss"][m] for c in cells])) for m in MODELS}
        folds.append({"held_out_farm": FARMS[f], "cells": cells, "loss": losses,
                      "identity_gain": losses["shared_additive"] - losses["identity_additive"],
                      "no_supply_identity_gain": losses["shared_no_supply"] - losses["identity_no_supply"]})
    losses = {m: float(np.mean([f["loss"][m] for f in folds])) for m in MODELS}
    gain = losses["shared_additive"] - losses["identity_additive"]
    return {"loss": losses, "identity_gain": gain,
            "relative_error_reduction_percent": 100 * gain / losses["shared_additive"] if losses["shared_additive"] > 0 else None,
            "positive_farm_gains": sum(f["identity_gain"] > TIE_TOLERANCE for f in folds),
            "no_supply_identity_gain": losses["shared_no_supply"] - losses["identity_no_supply"],
            "folds": folds}


def correspondence_reference(y, q, farms, labels, observed, weights=None):
    """Enumerate 36 cross-farm alignments, retaining every local bee group."""
    permutations = list(itertools.permutations(range(3)))
    gains = []
    for p_em, p_et in itertools.product(permutations, repeat=2):
        renamed = labels.copy()
        for f, p in ((1, p_em), (2, p_et)):
            mask = farms == f
            renamed[mask] = np.array(p)[labels[mask]]
        result = score(y, q, farms, renamed, weights)
        gains.append({"EM_correspondence": list(p_em), "ET_correspondence": list(p_et),
                      "identity_gain": result["identity_gain"]})
    values = np.array([x["identity_gain"] for x in gains])
    g = observed["identity_gain"]
    if not np.isclose(values[0], g, atol=TIE_TOLERANCE, rtol=0):
        raise AssertionError("identity correspondence differs from observed result")
    above = int(np.sum(values > g + TIE_TOLERANCE))
    ties = int(np.sum(np.abs(values - g) <= TIE_TOLERANCE))
    return {"assignments": 36, "fixed_reference_farm": "B", "tie_tolerance": TIE_TOLERANCE,
            "observed_rank_best_first": above + 1, "tied_assignments": ties,
            "assignments_at_least_observed": above + ties,
            "fraction_at_least_observed": (above + ties) / 36,
            "interpretation": "Finite identity-correspondence reference including observed assignment; not a population-calibrated p-value or additional farm replication.",
            "all_assignments": gains}


def verified_members(cache_dir=None):
    expected = json.loads(RECEIPT.read_text())["result"]["pins"]
    if cache_dir is None:
        members, actual = acquire(SPECS["pollen_loads"])
        if actual["version_id"] != expected["version_id"] or actual["published_date"] != expected["published_date"]:
            raise ValueError("source version changed")
    else:
        members = {name: (cache_dir / name).read_bytes() for name in expected["selected_members"]}
        actual = {"doi": expected["doi"], "version_id": expected["version_id"],
                  "version_number": expected["version_number"], "published_date": expected["published_date"],
                  "acquisition": "local source cache reverified against archived publisher member pins"}
    checks = {}
    for name, pin in expected["selected_members"].items():
        b = members[name]
        digest = hashlib.sha256(b).hexdigest()
        if len(b) != pin["bytes"] or digest != pin["sha256"]:
            raise ValueError("source member mismatch: " + name)
        checks[name] = {"bytes": len(b), "sha256": digest, "verified": True}
    actual["verified_selected_members"] = checks
    return members, actual


def run(members, pins, audit_only=False):
    meta, y, qs, audit, genera, mappings = load_data(members)
    out = {"scope": "July workers, three Somerset farms in 2017; conditional genus-resolved carried-pollen composition and source-modeled daily supply. No temporal, nutrient, intake, causal-preference or functional-compensation claim.",
           "source_pins": pins, "source_audit": audit, "genus_frame": genera, "literal_mappings": mappings,
           "software": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__},
           "plan_sha256": hashlib.sha256(PLAN.read_bytes()).hexdigest(),
           "code_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__), Path(__file__).with_name("external_somerset_genus_supply.py"))}}
    counts = [{"farm": f, "bee": s, "n": int(((meta.farm == f) & (meta.species == s)).sum())}
              for f, s in itertools.product(FARMS, BEES)]
    support = {"exact_three_farms": set(meta.farm) == set(FARMS),
               "exact_three_bee_labels": set(meta.species) == set(BEES),
               "at_least_two_genera": len(genera) >= 2,
               "two_individuals_each_farm_bee_cell": all(c["n"] >= 2 for c in counts),
               "cells": counts}
    support["passed"] = all(support[k] for k in ("exact_three_farms", "exact_three_bee_labels", "at_least_two_genera", "two_individuals_each_farm_bee_cell"))
    out["support"] = support
    if audit_only or not support["passed"]:
        out["status"] = "source_and_support_only" if audit_only else "fixed_support_failed_no_effect"
        return out
    farms = np.array([FARMS.index(f) for f in meta.farm], dtype=int)
    labels = np.array([BEES.index(s) for s in meta.species], dtype=int)
    out["panels"] = {}
    out["coverage_weighted_sensitivity"] = {}
    coverage_weights = meta.retained_rra_fraction.to_numpy(dtype=float)
    for base in BASELINES:
        result = score(y, qs[base], farms, labels)
        result["correspondence_reference"] = correspondence_reference(y, qs[base], farms, labels, result)
        out["panels"][base] = result
        weighted = score(y, qs[base], farms, labels, coverage_weights)
        weighted["correspondence_reference"] = correspondence_reference(y, qs[base], farms, labels, weighted, coverage_weights)
        out["coverage_weighted_sensitivity"][base] = weighted
    out["status"] = "bounded_spatial_prediction_completed"
    out["primary_baseline"] = "FU"
    out["weighting"] = "Equal individuals within farm/bee cells; equal three bee cells within each farm; equal three farms. Training residuals equal farms and bees."
    out["coverage_sensitivity_weighting"] = "Individual retained RRA fraction weights both training means and scoring within every cell; outer farm/bee weights stay equal. Same individuals and genus frame; no cutoff. Not inverse-variance, pollen-mass or missing-data correction."
    return out


def self_test():
    np.testing.assert_allclose(simplex_projection(np.array([-.2, .8, .4])), [0, .7, .3], atol=1e-12)
    farms = np.repeat(np.arange(3), 6)
    labels = np.tile(np.repeat(np.arange(3), 2), 3)
    q = np.tile([.5, .5], (18, 1))
    y = np.tile(np.repeat([[.9, .1], [.5, .5], [.1, .9]], 2, axis=0), (3, 1))
    result = score(y, q, farms, labels)
    assert result["identity_gain"] > .1
    assert result["loss"]["identity_additive"] < 1e-25
    ref = correspondence_reference(y, q, farms, labels, result)
    assert ref["assignments"] == 36 and ref["observed_rank_best_first"] == 1
    assert score(q, q, farms, labels)["identity_gain"] == 0
    # Hold-out observations cannot affect their own fitted predictions.
    before = predictions(y, q, farms, labels)
    changed = y.copy()
    changed[farms == 2] = changed[farms == 2, ::-1]
    after = predictions(changed, q, farms, labels)
    for model in MODELS:
        np.testing.assert_allclose(before[model][farms == 2], after[model][farms == 2], atol=1e-12)
    # Replicating one group's identical observations does not change equal-cell weighting.
    extra = np.flatnonzero((farms == 0) & (labels == 0))
    enlarged = score(np.concatenate([y, y[extra]]), np.concatenate([q, q[extra]]),
                     np.concatenate([farms, farms[extra]]), np.concatenate([labels, labels[extra]]))
    for model in MODELS:
        np.testing.assert_allclose(enlarged["loss"][model], result["loss"][model], atol=1e-12)
    # Coverage weighting applies to the fitted mean, not just reported loss.
    altered = y.copy()
    first = np.flatnonzero((farms == 0) & (labels == 0))[0]
    altered[first] = [.1, .9]
    weights = np.ones(len(y)); weights[first] = .01
    expected = .5 * ((.01 * altered[first] + np.array([.9, .1])) / 1.01 + np.array([.9, .1]))
    weighted_pred = predictions(altered, q, farms, labels, weights)
    np.testing.assert_allclose(weighted_pred["identity_additive"][(farms == 2) & (labels == 0)][0], expected, atol=1e-12)
    equal_weighted = score(y, q, farms, labels, np.ones(len(y)))
    for model in MODELS:
        np.testing.assert_allclose(equal_weighted["loss"][model], result["loss"][model], atol=1e-12)
    print("FD_SOMERSET_GENUS_SUPPLY_TRANSFER_SELF_TEST_PASS", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--audit-only", action="store_true")
    p.add_argument("--cache-dir", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    self_test()
    if a.self_test:
        return
    if a.out is None:
        p.error("--out is required")
    members, pins = verified_members(a.cache_dir)
    out = run(members, pins, a.audit_only)
    out["execution_head_sha"] = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("FD_SOMERSET_GENUS_SUPPLY_TRANSFER_RESULT", json.dumps(out, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
