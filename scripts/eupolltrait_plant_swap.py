"""Match two plant species across two sites and exchange plant identities."""

from functools import lru_cache
from itertools import combinations
from math import comb

import numpy as np
import pandas as pd

from external_euppollnet_bee_loss import PLANT


def _cross_distance(values):
    distances = np.abs(values[:, None] - values[None, :])

    @lru_cache(maxsize=32768)
    def mean_distance(first, second):
        # Species membership is binary. Both sets have already passed the turnover filter.
        if len(first) == len(second) == 1:
            return float(distances[next(iter(first)), next(iter(second))])
        return float(distances[np.ix_(sorted(first), sorted(second))].mean())

    return mean_distance


def _quartet(a1, b1, a2, b2, distance, size_mean=None):
    shared = (a1 | b1) & (a2 | b2)
    if shared:
        a1, b1, a2, b2 = (species - shared for species in (a1, b1, a2, b2))
    if not (a1 and b1 and a2 and b2):
        return None
    same = (distance(a1, a2) + distance(b1, b2)) / 2
    swapped = (distance(a1, b2) + distance(b1, a2)) / 2
    match = same, swapped, bool(shared), (a1 == b1 or a2 == b2)
    if size_mean is None:
        return match
    # Each site receives equal weight even when observed species richness differs.
    return (*match, (size_mean(a1) + size_mean(a2)) / 2, (size_mean(b1) + size_mean(b2)) / 2)


def contrast_rows(visits, traits, month=False, include_size_means=False):
    """Return a row per eligible study-time, site pair and unordered plant pair.

    Visits are positive, exact-name, trait-linked binary interactions or their
    repeated records. With month=True every comparison and local richness
    threshold applies within the same recorded year and month.
    """
    period = ["Study_id", "year"] + (["month"] if month else [])
    site = ["Latitude", "Longitude"]
    columns = period + site + [PLANT, "name"]
    links = visits[columns].drop_duplicates().copy()
    if links.isna().any().any():
        raise ValueError("Visits must have complete study, time, coordinate and species fields.")
    names = sorted(links["name"].unique())
    index = {name: i for i, name in enumerate(names)}
    values = np.array([traits[name] for name in names], dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Species log2 ITDs must be finite.")
    distance = _cross_distance(values)

    @lru_cache(maxsize=32768)
    def size_mean(species):
        return float(values[sorted(species)].mean())

    links["bee"] = links["name"].map(index)
    diagnostics = {
        "input_visits": len(visits),
        "binary_links": len(links),
        "input_site_networks": 0,
        "eligible_site_networks": 0,
        "site_pairs": 0,
        "site_pairs_with_two_shared_plants": 0,
        "candidate_quartets": 0,
        "excluded_empty_after_turnover": 0,
        "eligible_quartets": 0,
        "eligible_with_shared_bees_removed": 0,
        "eligible_with_identical_plant_sets_at_either_site": 0,
    }
    records = []
    for time, unit in links.groupby(period, sort=True):
        sites = []
        for coordinate, local in unit.groupby(site, sort=True):
            diagnostics["input_site_networks"] += 1
            plants = local.groupby(PLANT, sort=False).bee.agg(frozenset).to_dict()
            if len(plants) >= 5 and local.bee.nunique() >= 5:
                sites.append((coordinate, plants))
        diagnostics["eligible_site_networks"] += len(sites)
        diagnostics["site_pairs"] += comb(len(sites), 2)
        for (s1, first), (s2, second) in combinations(sites, 2):
            shared_plants = sorted(first.keys() & second.keys())
            if len(shared_plants) < 2:
                continue
            diagnostics["site_pairs_with_two_shared_plants"] += 1
            diagnostics["candidate_quartets"] += comb(len(shared_plants), 2)
            for a, b in combinations(shared_plants, 2):
                contrast = _quartet(first[a], first[b], second[a], second[b], distance,
                                    size_mean if include_size_means else None)
                if contrast is None:
                    diagnostics["excluded_empty_after_turnover"] += 1
                    continue
                same, swapped, removed, identical, *means = contrast
                diagnostics["eligible_with_shared_bees_removed"] += int(removed)
                diagnostics["eligible_with_identical_plant_sets_at_either_site"] += int(identical)
                records.append((*time, s1, s2, a, b, same, swapped, swapped - same, *means))
    diagnostics["eligible_quartets"] = len(records)
    assert len(records) + diagnostics["excluded_empty_after_turnover"] == diagnostics["candidate_quartets"]
    output_cols = ["study", *period[1:], "site_a", "site_b", "plant_a", "plant_b", "same", "swapped", "gain"]
    if include_size_means:
        output_cols += ["plant_a_mean_log2_itd", "plant_b_mean_log2_itd"]
    return pd.DataFrame.from_records(records, columns=output_cols), diagnostics


def self_test():
    dist = _cross_distance(np.array([0., 2., 4., 1., 0., 4., 50.]))
    a1, b1, a2, b2 = map(frozenset, ([0, 6], [1, 2], [3, 4], [5, 6]))
    assert _quartet(a1, b1, a2, b2, dist) == (.75, 3.25, True, False)
    assert _quartet(b1, a1, b2, a2, dist) == _quartet(a2, b2, a1, b1, dist)
    assert _quartet(a2, b2, a1, b1, dist) == (.75, 3.25, True, False)
    assert _quartet(a1, b1, b2, a2, dist)[:2] == (3.25, .75)
    assert _quartet(frozenset([6]), b1, a2, b2, dist) is None
    same, swapped, _, identical = _quartet(a1, a1, a2, b2, dist)
    assert same == swapped and identical

    # Only plants A and B recur at both networks. A repeated visit has unit weight.
    rows = []
    for coord, month, plant_sets in [
        ((0, 1), 5, {"A": a1, "B": b1, "C": {0}, "D": {3}, "E": {4}}),
        ((1, 1), 6, {"A": a2, "B": b2, "F": {0}, "G": {1}, "H": {2}}),
        ((2, 1), 5, {"A": {1}, "B": {2}}),
    ]:
        rows.extend(("study", 2020, month, *coord, plant, str(bee))
                    for plant, bees in plant_sets.items() for bee in bees)
    visits = pd.DataFrame(rows + [rows[0]], columns=["Study_id", "year", "month", "Latitude", "Longitude", PLANT, "name"])
    traits = dict(zip(map(str, range(7)), [0., 2., 4., 1., 0., 4., 50.]))
    table, flow = contrast_rows(visits, traits)
    assert len(table) == 1 and table.iloc[0]["gain"] == 2.5
    assert flow["input_site_networks"] == 3 and flow["eligible_site_networks"] == 2
    assert flow["candidate_quartets"] == flow["eligible_quartets"] == 1
    assert flow["input_visits"] == flow["binary_links"] + 1
    monthly, flow = contrast_rows(visits, traits, month=True)
    assert monthly.empty and flow["site_pairs"] == 0 and "month" in monthly.columns


if __name__ == "__main__":
    self_test()
    print("FD_EUPOLLTRAIT_PLANT_SWAP_SELF_TEST_PASS")
