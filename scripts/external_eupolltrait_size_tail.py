#!/usr/bin/env python3
"""Do the large and small ends of changing bee visitor sets differ in coverage?"""
import argparse
import json
import pathlib
import tempfile
import numpy as np
import pandas as pd
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits, network, MIN_ACCEPT
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components, cluster_infer
from external_euppollnet_spatial_scaling import assign_genus
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE, SOURCES, download

METRICS = ("cross", "lower", "upper", "lower_minus_upper")


def distances(u, v, T):
    """Symmetric nearest counterpart distances for both extremes and cross mean."""
    i = np.fromiter(sorted(u), dtype=int)
    j = np.fromiter(sorted(v), dtype=int)
    assert len(i) and len(j) and not u & v
    x, y = T[i], T[j]
    D = np.abs(x[:, None] - y[None, :])
    lo = (D[np.argmin(x), :].min() + D[:, np.argmin(y)].min()) / 2
    hi = (D[np.argmax(x), :].min() + D[:, np.argmax(y)].min()) / 2
    return np.array([D.mean(), lo, hi, lo-hi])


def compare(a, b, sa, sb, T, F, K):
    u, v = a-b, b-a
    obs = distances(u, v, T)
    total = np.zeros(4)
    halves = [0, 0]
    shared = len(a & b)
    for k, (x, y) in enumerate(zip(sa, sb)):
        assert len(x) == len(a) and len(y) == len(b)
        if len(x & y) != shared:
            continue
        xx, yy = x-y, y-x
        assert len(xx) == len(u) and len(yy) == len(v)
        total += distances(xx, yy, T)
        halves[int(k >= len(sa)//2)] += 1
    n = sum(halves)
    if n < MIN_ACCEPT or min(halves) < 10:
        return {"accepted": n, "eligible": False}
    null = total/n
    gain = null-obs
    assert np.isclose(gain[3], gain[1]-gain[2], atol=1e-12)
    out = {"accepted": n, "eligible": True}
    for name, vals in (("obs", obs), ("null", null), ("gain", gain)):
        out.update({f"{m}_{name}": float(x) for m, x in zip(METRICS, vals)})
    return out


def metric(rows, mp, name):
    if rows.empty:
        return {"status": "no_rows", "supported": False}
    keys = ["study", "year", "plant", "site_a", "site_b"]
    cols = [f"{name}_{k}" for k in ("obs", "null", "gain")]
    r = rows[keys+cols].rename(columns=dict(zip(cols, ("size_obs", "size_null", "size_gain"))))
    return cluster_infer(r, mp)


def panel(rows, mp):
    out = {m: metric(rows, mp, m) for m in METRICS}
    if all("estimate" in out[m] for m in METRICS):
        assert abs(out["lower_minus_upper"]["estimate"] -
                   (out["lower"]["estimate"]-out["upper"]["estimate"])) < 1e-10
    return out


def self_test():
    t = np.array([0., 1., 2., 5.])
    a, b = {0, 1}, {2, 3}
    z = distances(a, b, t)
    assert np.allclose(z, [3., 1.5, 2.5, -1.])
    assert np.allclose(z, distances(b, a, t))
    assert np.allclose(z[:1], distances(a, b, -t)[:1])
    assert np.allclose(z[1:3], distances(a, b, -t)[1:3][::-1])
    assert np.allclose(distances(a, b, t+7), z)
    assert distances({0}, {3}, t)[3] == 0
    x, y = {0, 2}, {1, 3}
    n = max(40, MIN_ACCEPT+2)
    z = compare(a, b, [x]*n, [y]*n, t, None, None)
    assert z["eligible"] and np.isclose(z["lower_minus_upper_gain"],
        (distances(x, y, t)-distances(a, b, t))[3])
    assert not compare(a, b, [a]*n, [a]*n, t, None, None)["eligible"]
    # Tied trait labels must not change the metric with identifier order.
    assert np.allclose(distances({0,1},{2,3},np.array([1.,1.,2.,4.])),
                       distances({0,1},{2,3},np.array([1.,1.,4.,2.])))
    print("FD_EUPOLLTRAIT_SIZE_TAIL_SELF_TEST_PASS", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=pathlib.Path)
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        p.error("--out required")
    tax, m, meta, pins = load_traits()
    tab, selection = corrected_traits(m, "bee")
    with tempfile.TemporaryDirectory() as td:
        w = pathlib.Path(td)
        npins = {}
        for f, (sha, blob) in SOURCES.items():
            npins[f] = download(BASE+f, w/f, sha, 5_000_000, blob)
        raw = pd.read_csv(w/"Interaction_data.csv.gz", dtype=str,
                          encoding="utf-8", encoding_errors="replace", low_memory=False)
        assert len(raw) == 623476
        md = pd.read_csv(w/"Metadata.csv", dtype=str)
        keys, audit = scope(md)
        mp, ma = components(md)
        dc = {mp[s] for s in audit["discovery_study_ids"]}
        output = {}
        for label, eligible in (("validation", keys), ("discovery", None)):
            if eligible is None:
                d, na = prepare_network(raw, md)
            else:
                d, na = prepare_network(raw, md, eligible_study_year=eligible)
                assert not set(d.Study_id) & set(audit["discovery_study_ids"])
            rows, diag = network(d, tab, "bee", tax, pair_fn=compare)
            r, name_audit = assign_genus(rows)
            expected_n, expected_gain, expected_strict = {
                "validation": (19618, .10953097474723927, 6220),
                "discovery": (1261, .11064886953661242, 333),
            }[label]
            parent = metric(rows, mp, "cross")
            assert len(r) == expected_n and abs(parent["estimate"]-expected_gain) < 1e-10
            strict = rows.loc[rows.min_exclusive.ge(2)].copy()
            sr, _ = assign_genus(strict)
            assert len(sr) == expected_strict
            strict_panel = panel(strict, mp)
            output[label] = {"source_name_audit": na, "network": diag,
                "focal_name_audit": name_audit, "parent_cross_replay": parent,
                "strict_both_exclusive_ge2": strict_panel,
                "all_exclusive_sizes_descriptive": panel(rows, mp)}
            if label == "validation":
                separate = strict.loc[~strict.study.map(mp).isin(dc)]
                output[label]["strict_excluding_discovery_components_descriptive"] = panel(separate, mp)
            print("FD_EUPOLLTRAIT_SIZE_TAIL_PANEL", label,
                  json.dumps(output[label], allow_nan=False), flush=True)
        primary = output["validation"]["strict_both_exclusive_ge2"]["lower_minus_upper"]
        out = {"source_pins": pins, "network_source_pins": npins, "selection": selection,
               "scope_audit": audit, "metadata_components": ma, "panels": output,
               "primary_supported": primary["supported"],
               "scope": "Post-discovery single directional tail-asymmetry test on changing bee species only. Positive primary gain means the upper end has larger excess nearest-counterpart mismatch relative to the lower end under the same fixed-degree shared-count null. Neither signed component alone nor descriptive sensitivity is a primary test. No actual bee loss, functional equivalence, pollen transfer or island effect inferred."}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(out, indent=2, allow_nan=False))
        print("FD_EUPOLLTRAIT_SIZE_TAIL_RESULT", json.dumps(out, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
