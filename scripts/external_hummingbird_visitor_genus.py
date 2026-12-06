#!/usr/bin/env python3
"""One genus-conditioned follow-up to the original local hummingbird endpoint.

Original files and helper implementations are unchanged. Biological rows and
taxon labels stay in memory; only source receipts and aggregate results leave
this script. See EXTERNAL_HUMMINGBIRD_VISITOR_GENUS_20261206.md.
"""
import argparse
import collections
import io
import itertools
import json
from pathlib import Path, PurePosixPath
import re
import zipfile

import numpy as np
import pandas as pd

from external_hummingbird_v2_intake import get, matrix, table
from external_hummingbird_local_bill_dispersion import (
    PINS, groups as source_groups, measured_traits, prepare, source_metadata,
    valid_binomial,
)
from external_euppollnet_curveball import DRAWS, SEED, simulate
from external_eupolltrait_local_dispersion import distinct_dispersion, sampled_dispersion
from external_eupolltrait_provenance import cluster_infer
from external_eupolltrait_visitor_genus import genus_design
from external_euppollnet_spatial_scaling import assign_genus, fixed_weights

PERMUTATIONS = 999
PERMUTATION_SEED = SEED + 51
BASE_SHA = "9df4a26a475a5e4be833bc6633346dd6242a894c"
CELL_KEYS = ["study", "year", "plant", "genus"]
TOL = 1e-12
PARENT_OBSERVED = 0.49997333750918815
PARENT_NULL = 0.5630496218091353
PARENT_GAIN = 0.06307628429994723


def carrier_names(raw, tab):
    """Recover original local column order, before the five-bird filter.

    prepare() remains the authoritative network constructor. This second small
    archive read only recovers the name mapping that its return value omits.
    """
    mapping = {}
    linked = set()
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        members = sorted(
            name for name in archive.namelist()
            if PurePosixPath(name).suffix.lower() == ".csv"
            and "__MACOSX" not in PurePosixPath(name).parts
            and not PurePosixPath(name).name.startswith(".")
        )
        assert len(members) == 103
        for member in members:
            match = re.match(r"^(\d+)_", PurePosixPath(member).name)
            assert match
            network = int(match.group(1))
            assert network not in mapping
            parsed, count = matrix(archive.read(member))
            assert count == 1 and parsed is not None
            _, birds, values, _, _ = parsed
            names = [bird for bird, active in zip(birds, (values > 0).any(axis=0))
                     if active and bird in tab]
            assert len(names) == len(set(names))
            mapping[network] = names
            linked.update(names)
    return mapping, sorted(linked)


def pair_coefficients(observed, draws, local_to_global, species_count):
    """Null-minus-observed coefficients for distinct unordered bird pairs."""
    degree = len(observed)
    assert degree >= 2 and len(draws) > 0
    assert len(set(local_to_global)) == len(local_to_global)
    counts = collections.Counter()

    def add(roster, amount):
        assert len(roster) == degree
        ids = sorted(int(local_to_global[x]) for x in roster)
        assert len(set(ids)) == degree
        for left, right in itertools.combinations(ids, 2):
            assert 0 <= left < right < species_count
            counts[left * species_count + right] += amount

    for draw in draws:
        add(draw, 1)
    add(observed, -len(draws))
    denominator = len(draws) * degree * (degree - 1) / 2
    keys = np.array(sorted(key for key, value in counts.items() if value), dtype=int)
    coef = np.array([counts[int(key)] / denominator for key in keys], dtype=float)
    assert abs(coef.sum()) < TOL
    assert np.all(keys // species_count < keys % species_count)
    return keys, coef


def row_weights(rows):
    """Original equal-study/year/plant weights, split over a cell's sites."""
    cells = rows.groupby(CELL_KEYS, as_index=False).size()
    cell_weight = fixed_weights(cells)
    cell_weight = cell_weight / cell_weight.sum()
    scales = {
        tuple(row[:4]): float(weight / row[4])
        for row, weight in zip(cells[CELL_KEYS + ["size"]].itertuples(index=False, name=None),
                               cell_weight)
    }
    weights = np.array([scales[tuple(row)]
                       for row in rows[CELL_KEYS].itertuples(index=False, name=None)])
    assert np.isfinite(weights).all() and np.all(weights > 0)
    assert abs(weights.sum() - 1) < TOL
    return weights


def sparse_design(rows, weights):
    """One pair-distance vector supports both row and aggregate contrasts."""
    lengths = np.array([len(keys) for keys in rows.pair_keys], dtype=int)
    row_id = np.repeat(np.arange(len(rows)), lengths)
    keys = np.concatenate(rows.pair_keys.to_list()).astype(int)
    coefficients = np.concatenate(rows.pair_coef.to_list()).astype(float)
    pair_keys, pair_column = np.unique(keys, return_inverse=True)
    aggregate = np.bincount(pair_column, weights=coefficients * weights[row_id],
                            minlength=len(pair_keys))
    assert abs(aggregate.sum()) < TOL
    return row_id, pair_column, coefficients, pair_keys, aggregate


def evaluate_rows(design, distances, row_count):
    row_id, pair_column, coefficients, _, _ = design
    return np.bincount(row_id, weights=coefficients * distances[pair_column],
                       minlength=row_count)


def information_support(groups, movable, traits, active, row_active):
    active_movable = [group for group in movable if any(int(i) in active for i in group)]
    row_movable = [group for group in movable if any(int(i) in row_active for i in group)]
    active_species = sum(sum(int(i) in active for i in group) for group in active_movable)
    row_species = sum(sum(int(i) in row_active for i in group) for group in row_movable)
    sizes = collections.Counter(len(group) for group in groups)
    ranges = np.array([float(np.ptp(traits[group])) for group in groups])
    return {
        "reference_species": len(traits),
        "reference_genera": len(groups),
        "singleton_genera": sum(len(group) == 1 for group in groups),
        "multispecies_genera": sum(len(group) > 1 for group in groups),
        "nonconstant_multispecies_genera": len(movable),
        "genus_size_histogram": {str(size): int(count) for size, count in sorted(sizes.items())},
        "within_genus_log2_bill_range_quantiles": np.quantile(ranges, [0, .25, .5, .75, 1]).tolist(),
        "aggregate_active_species": len(active),
        "active_movable_genera": len(active_movable),
        "active_movable_species": int(active_species),
        "row_active_species": len(row_active),
        "row_active_movable_genera": len(row_movable),
        "row_active_movable_species": int(row_species),
        "permutation_support_gate": bool(len(active_movable) >= 10 and active_species >= 30),
        "active_definition": "Nonzero signed pair coefficients; aggregate uses absolute coefficient >1e-15. This is potential label mobility, not proof that a row contrast changes.",
    }


def permutation_summary(rows, weights, design, traits, codes, expected, groups, movable):
    _, _, _, keys, aggregate = design
    count = len(traits)
    left, right = keys // count, keys % count
    observed_rows = evaluate_rows(design, np.abs(traits[left] - traits[right]), len(rows))
    expected_rows = evaluate_rows(design, expected[codes[left], codes[right]], len(rows))
    observed = float(aggregate @ np.abs(traits[left] - traits[right]))
    exact_mean = float(aggregate @ expected[codes[left], codes[right]])
    assert np.allclose(observed_rows, rows.size_gain, atol=1e-10, rtol=0)
    assert np.allclose(expected_rows, rows.genus_gain, atol=1e-10, rtol=0)
    assert abs(observed - weights @ rows.size_gain.to_numpy()) < 1e-10
    assert abs(exact_mean - weights @ rows.genus_gain.to_numpy()) < 1e-10
    active_keys = keys[np.abs(aggregate) > 1e-15]
    active = set(active_keys // count) | set(active_keys % count)
    row_active = set(left) | set(right)
    support = information_support(groups, movable, traits, active, row_active)
    print("FD_HUMMINGBIRD_VISITOR_GENUS_DESIGN_SUPPORT", json.dumps(support, allow_nan=False), flush=True)

    rng = np.random.default_rng(PERMUTATION_SEED)
    samples = np.empty(PERMUTATIONS)
    row_min = np.full(len(rows), np.inf)
    row_max = np.full(len(rows), -np.inf)
    for index in range(PERMUTATIONS):
        permuted = traits.copy()
        # One label assignment per species, shared by every row and network.
        for group in movable:
            permuted[group] = rng.permutation(traits[group])
        distance = np.abs(permuted[left] - permuted[right])
        row_value = evaluate_rows(design, distance, len(rows))
        samples[index] = float(aggregate @ distance)
        assert abs(samples[index] - weights @ row_value) < 1e-10
        row_min = np.minimum(row_min, row_value)
        row_max = np.maximum(row_max, row_value)
    variable = row_max - row_min > TOL
    upper = (1 + int(np.sum(samples >= observed - TOL))) / (PERMUTATIONS + 1)
    lower = (1 + int(np.sum(samples <= observed + TOL))) / (PERMUTATIONS + 1)
    two_sided = min(1., 2 * min(upper, lower))
    sd = float(samples.std(ddof=1))
    return support, {
        "observed_gain": observed,
        "exact_expected_gain": exact_mean,
        "residual_gain": observed - exact_mean,
        "expected_over_observed_arithmetic_ratio": exact_mean / observed if abs(observed) > TOL else None,
        "monte_carlo_mean": float(samples.mean()),
        "monte_carlo_minus_exact_mean": float(samples.mean() - exact_mean),
        "monte_carlo_mean_standard_error": sd / np.sqrt(PERMUTATIONS),
        "permutation_interval95": np.quantile(samples, [.025, .975]).tolist(),
        "permutation_range": [float(samples.min()), float(samples.max())],
        "permutation_sd": sd,
        "aggregate_degenerate_in_draws": bool(np.ptp(samples) <= TOL),
        "upper_plus_one_tail": upper,
        "lower_plus_one_tail": lower,
        "two_sided_plus_one_p": two_sided,
        "p_definition": "min(1, 2*min(inclusive upper, inclusive lower)), each with +1 correction and 1e-12 numerical tie tolerance",
        "draws": PERMUTATIONS,
        "seed": PERMUTATION_SEED,
        "pair_coefficient_count": len(keys),
        "variable_focal_rows_in_draws": int(variable.sum()),
        "variable_focal_row_fraction_in_draws": float(variable.mean()),
        "variable_focal_row_weight_in_draws": float(weights[variable].sum()),
        "row_mobility_scope": "A contrast range >1e-12 across 999 coherent draws; an empirical diagnostic, not exhaustive identifiability enumeration. No rows dropped for this diagnostic.",
    }


def collect_rows(nets, metadata, names_by_network, names, traits, codes, expectation):
    ids, components = source_groups(metadata)
    meta = metadata.set_index("id")
    global_id = {name: index for index, name in enumerate(names)}
    rng = np.random.default_rng(SEED)
    records = []
    diagnostics = collections.Counter()
    moves, half_gaps = [], []
    for network, plants, rosters, local_traits in nets:
        local_names = names_by_network[network]
        local_to_global = np.array([global_id[name] for name in local_names], dtype=int)
        assert np.array_equal(local_traits, traits[local_to_global])
        distance = np.abs(local_traits[:, None] - local_traits[None, :])
        local_codes = codes[local_to_global]
        expected_distance = expectation[local_codes[:, None], local_codes[None, :]].copy()
        np.fill_diagonal(expected_distance, 0.)
        # Do not remap rosters before simulation: seeded choices depend on the
        # original per-matrix column ordering and unchanged network sequence.
        simulations, info = simulate(rosters, DRAWS, rng)
        moves.append(info["sample_changes"])
        if info["sample_changes"] == 0:
            diagnostics["frozen_networks"] += 1
            continue
        diagnostics["nonfrozen_networks"] += 1
        for plant, roster, draws in zip(plants, rosters, zip(*simulations)):
            if len(roster) < 2:
                diagnostics["single_visitor_focal_rows"] += 1
                continue
            exact = valid_binomial(plant)
            if exact is None:
                diagnostics["nonexact_focal_rows"] += 1
                continue
            observed = distinct_dispersion(roster, distance)
            genus_observed = distinct_dispersion(roster, expected_distance)
            values = sampled_dispersion(draws, distance, expected_distance)
            null = float(values[:, 0].mean())
            genus_null = float(values[:, 1].mean())
            half_gaps.append(abs(values[:DRAWS // 2, 0].mean() - values[DRAWS // 2:, 0].mean()))
            pair_keys, pair_coef = pair_coefficients(roster, draws, local_to_global, len(traits))
            left, right = pair_keys // len(traits), pair_keys % len(traits)
            assert abs(pair_coef @ np.abs(traits[left] - traits[right]) - (null - observed)) < 1e-10
            assert abs(pair_coef @ expectation[codes[left], codes[right]] - (genus_null - genus_observed)) < 1e-10
            records.append({
                "study": ids[meta.loc[network, "ref"]], "year": 0,
                "plant": exact, "site": int(network),
                "size_obs": observed, "size_null": null, "size_gain": null - observed,
                "genus_obs": genus_observed, "genus_null": genus_null,
                "genus_gain": genus_null - genus_observed,
                "pair_keys": pair_keys, "pair_coef": pair_coef,
            })
    rows, name_audit = assign_genus(pd.DataFrame(records))
    rows = rows.reset_index(drop=True)
    return rows, components, {
        **dict(diagnostics), "name_audit": name_audit,
        "median_sample_changes": float(np.median(moves)),
        "median_null_split_half_gap": float(np.median(half_gaps)),
    }


def infer_components(rows, components):
    options = {"site_columns": ("study", "year", "site")}
    raw = cluster_infer(rows, components, **options)
    genus_rows = rows.copy()
    residual_rows = rows.copy()
    for part in ("obs", "null", "gain"):
        genus_rows["size_" + part] = rows["genus_" + part]
        residual_rows["size_" + part] = rows["size_" + part] - rows["genus_" + part]
    genus = cluster_infer(genus_rows, components, **options)
    residual = cluster_infer(residual_rows, components, **options)
    residual["distance_field_definition"] = "observed/null are distances minus their genus-label expectations; estimate is raw gain minus genus-expected gain"
    assert abs(raw["estimate"] - genus["estimate"] - residual["estimate"]) < 1e-10
    return raw, genus, residual


def analyze(nets, metadata, names_by_network, names, tab):
    traits = np.array([tab[name] for name in names])
    families = {name: "Trochilidae" for name in names}
    bird_groups, codes, expectation, movable = genus_design(names, families, traits)
    rows, components, diagnostics = collect_rows(
        nets, metadata, names_by_network, names, traits, codes, expectation)
    weights = row_weights(rows)
    raw, genus, residual = infer_components(rows, components)
    assert len(rows) == 946 and rows.site.nunique() == 70
    assert raw["plant_species"] == 639 and raw["plant_genera"] == 259
    assert raw["component_count"] == 36
    for key, expected in (("observed", PARENT_OBSERVED), ("null", PARENT_NULL), ("estimate", PARENT_GAIN)):
        assert abs(raw[key] - expected) < 1e-10, "Original local endpoint did not replay"
    design = sparse_design(rows, weights)
    support, permutation = permutation_summary(rows, weights, design, traits, codes,
                                                expectation, bird_groups, movable)
    sample_gate = bool(raw["gate"] and rows.site.nunique() >= 30)
    support_gate = bool(sample_gate and support["permutation_support_gate"])
    positive = bool(support_gate and residual["supported"]
                    and permutation["two_sided_plus_one_p"] < .05
                    and permutation["residual_gain"] > 0
                    and not permutation["aggregate_degenerate_in_draws"])
    if not support_gate:
        status = "insufficient_support_descriptive_estimates_only"
    elif permutation["aggregate_degenerate_in_draws"]:
        status = "degenerate_permutation_contrast_no_positive_conditional_finding"
    elif positive:
        status = "positive_local_bird_genus_conditioned_residual_supported"
    else:
        status = "additional_local_bird_genus_conditioned_signal_not_supported"
    return {
        "parent_replay_verified": True,
        "diagnostics": diagnostics,
        "bird_genus_support": support,
        "primary": {
            "raw_local_gain": raw,
            "genus_label_expected_gain": genus,
            "residual_gain": residual,
            "coherent_permutation": permutation,
            "original_sample_gate": sample_gate,
            "combined_support_gate": support_gate,
            "supported_positive_residual": positive,
            "status": status,
        },
    }


def self_test():
    names = ["alpha aa", "alpha ab", "beta ba", "beta bb", "gamma ga"]
    traits = np.array([0., 2., 5., 8., 11.])
    families = {name: "Trochilidae" for name in names}
    groups, codes, expectation, movable = genus_design(names, families, traits)
    assert expectation[0, 0] == 2 and expectation[1, 1] == 3
    # All distinct within-genus pairs use no self-pairs in their expectation.
    assert len(movable) == 2 and expectation[2, 2] == 0
    observed = [{0, 2, 4}, {1, 3}]
    draws = [[{1, 2, 4}, {0, 3, 4}, {1, 3, 4}],
             [{0, 2}, {0, 3}, {1, 2}]]
    records = []
    distance = np.abs(traits[:, None] - traits[None, :])
    for roster, bank in zip(observed, draws):
        keys, coef = pair_coefficients(roster, bank, np.arange(5), 5)
        direct = np.mean([distinct_dispersion(row, distance) for row in bank]) - distinct_dispersion(roster, distance)
        assert abs(coef @ np.abs(traits[keys // 5] - traits[keys % 5]) - direct) < TOL
        assert np.all(keys // 5 != keys % 5)
        records.append({"pair_keys": keys, "pair_coef": coef})
    rows = pd.DataFrame(records)
    weights = np.array([.25, .75])
    design = sparse_design(rows, weights)
    keys, aggregate = design[3:]
    exact = float(aggregate @ expectation[codes[keys // 5], codes[keys % 5]])
    enumerated = []
    for allocations in itertools.product(*(itertools.permutations(group.tolist()) for group in groups)):
        permuted = traits.copy()
        for group, allocation in zip(groups, allocations):
            permuted[group] = traits[list(allocation)]
        pair_distance = np.abs(permuted[keys // 5] - permuted[keys % 5])
        row_values = evaluate_rows(design, pair_distance, 2)
        # A single global label map is shared across both focal records.
        full_distance = np.abs(permuted[:, None] - permuted[None, :])
        direct_rows = [np.mean([distinct_dispersion(row, full_distance) for row in bank])
                       - distinct_dispersion(roster, full_distance)
                       for roster, bank in zip(observed, draws)]
        assert np.allclose(row_values, direct_rows, atol=TOL, rtol=0)
        value = float(weights @ row_values)
        assert abs(value - aggregate @ pair_distance) < TOL
        enumerated.append(value)
    assert len(enumerated) == 4 and np.ptp(enumerated) > TOL
    assert abs(np.mean(enumerated) - exact) < TOL
    # Local ordering may be unrelated to the global order.
    mapping = np.array([4, 0, 2, 1, 3])
    keys, coef = pair_coefficients({0, 2}, [{1, 4}, {0, 3}], mapping, 5)
    local = distance[np.ix_(mapping, mapping)]
    direct = np.mean([distinct_dispersion(row, local) for row in [{1, 4}, {0, 3}]]) - distinct_dispersion({0, 2}, local)
    assert abs(coef @ np.abs(traits[keys // 5] - traits[keys % 5]) - direct) < TOL
    # Two exchangeable labels can still produce an invariant pair contrast.
    keys, coef = pair_coefficients({0, 1}, [{0, 1}, {0, 1}], np.arange(2), 2)
    assert len(keys) == len(coef) == 0
    singleton_names = ["alpha aa", "beta bb", "gamma cc"]
    sg, sc, se, sm = genus_design(singleton_names, {name: "f" for name in singleton_names}, traits[:3])
    assert not sm and np.array_equal(se[sc[:, None], sc[None, :]], distance[:3, :3])
    assert not information_support(sg, sm, traits[:3], {0, 1, 2}, {0, 1, 2})["permutation_support_gate"]
    for n_genera, n_species, should_pass in ((10, 3, True), (9, 4, False), (10, 2, False)):
        gg = [np.arange(g * n_species, (g + 1) * n_species) for g in range(n_genera)]
        tt = np.arange(n_genera * n_species, dtype=float)
        aa = set(range(len(tt)))
        assert information_support(gg, gg, tt, aa, aa)["permutation_support_gate"] is should_pass
    weighted_rows = pd.DataFrame({"study": ["a", "a", "a", "b"], "year": [0] * 4,
                                  "plant": ["A one", "A one", "B two", "C one"],
                                  "genus": ["A", "A", "B", "C"]})
    assert np.allclose(row_weights(weighted_rows), [.125, .125, .25, .5], atol=TOL, rtol=0)
    print("FD_HUMMINGBIRD_VISITOR_GENUS_SELF_TEST_PASS", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--source-dir", type=Path,
                        help="Original pinned files recovered through the official record-content API")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    if args.out is None:
        parser.error("--out required")
    assert DRAWS == 399 and SEED == 20261128
    source, receipts = {}, {}
    for name, expected_sha in PINS.items():
        if args.source_dir is None:
            contents, receipt = get(name)
        else:
            from external_hummingbird_source_recovery import read_verified_source
            contents, receipt = read_verified_source(args.source_dir, name)
        assert receipt["sha256"] == expected_sha
        source[name], receipts[name] = contents, receipt
    metadata = source_metadata(table(source["networkMetadata.csv"])[0])
    tab, trait_audit = measured_traits(table(source["hummingbirdTraits.csv"])[0])
    nets, metadata, source_support = prepare(source["1_networks.zip"], metadata, tab)
    names_by_network, names = carrier_names(source["1_networks.zip"], tab)
    assert source_support["counts"]["matrices"] == 103
    assert source_support["counts"]["eligible_carrier_networks"] == 70
    print("FD_HUMMINGBIRD_VISITOR_GENUS_SUPPORT", json.dumps({
        "trait_audit": trait_audit, "source_support": source_support,
        "linked_trait_permutation_pool_species": len(names),
        "pool_definition": "All positive exact measured carriers in all 103 original matrices before network-size exclusion",
    }, allow_nan=False), flush=True)
    result = {
        "source_doi": "10.5281/zenodo.16760450",
        "base_code_commit": BASE_SHA,
        "receipts": receipts,
        "trait_audit": trait_audit,
        "source_support": source_support,
        **analyze(nets, metadata, names_by_network, names, tab),
        "scope": "One exploratory bird-genus-conditioned local visitor bill-dispersion diagnostic on unchanged source networks. No bill-corolla matching, phylogenetic comparative model, independent replication, causal adaptation, island effect or pollination-function claim. Expected/observed ratios are arithmetic, not variance explained. Failed support retains descriptive estimates only; no threshold or endpoint rescue.",
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("FD_HUMMINGBIRD_VISITOR_GENUS_RESULT", json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
