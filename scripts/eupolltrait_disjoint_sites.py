"""Survey-level size gains estimated from disjoint sets of geographic coordinates."""

import numpy as np
import pandas as pd


N_SPLITS = 100
SEED = 20261129


def _cell_arrays(rows):
    """Index observations by plant species within year and cells by year."""
    if rows.empty:
        return np.empty(0), np.empty(0, dtype=np.intp), np.empty(0, dtype=np.intp)
    keys = pd.MultiIndex.from_frame(rows[["year", "plant"]])
    cell_id, cells = pd.factorize(keys, sort=True)
    year_id, _ = pd.factorize(cells.get_level_values(0), sort=True)
    return rows["size_gain"].to_numpy(float), cell_id, year_id


def _weighted_gain(arrays, keep):
    """Average retained observations within plant/year, plants within year, then years."""
    if not keep.any():
        return np.nan
    gains, cells, cell_years = arrays
    selected_cells = cells[keep]
    counts = np.bincount(selected_cells, minlength=len(cell_years))
    sums = np.bincount(selected_cells, weights=gains[keep], minlength=len(cell_years))
    observed = counts > 0
    cell_means = sums[observed] / counts[observed]
    years = cell_years[observed]
    year_counts = np.bincount(years)
    year_sums = np.bincount(years, weights=cell_means)
    available = year_counts > 0
    return (year_sums[available] / year_counts[available]).mean()


def split_estimates(between, within, studies):
    """Return (between, within) arrays of shape (2*N_SPLITS, len(studies)).

    Input rows have already passed each endpoint's original plant-name filter.
    Each survey's sorted union of coordinates spans all its years. Visiting
    studies in sorted order, independently permute their sites 100 times with
    one seeded generator. Even rows assign the floor(n/2) permuted sites to the
    between-site calculation. Odd rows exchange the two roles. Columns follow
    the caller's study order. An unavailable endpoint is NaN.
    """
    studies = list(studies)
    if len(set(studies)) != len(studies):
        raise ValueError("The study roster contains duplicate IDs.")
    study_positions = {study: i for i, study in enumerate(studies)}
    between_out = np.full((2 * N_SPLITS, len(studies)), np.nan)
    within_out = np.full_like(between_out, np.nan)
    rng = np.random.default_rng(SEED)
    for study in sorted(studies):
        col = study_positions[study]
        cross = between.loc[between["study"] == study]
        local = within.loc[within["study"] == study]
        sites = sorted(set(cross["site_a"]) | set(cross["site_b"]) | set(local["site"]))
        lookup = {coordinate: i for i, coordinate in enumerate(sites)}
        first_site, second_site, local_site = (
            np.fromiter((lookup[coordinate] for coordinate in column), dtype=np.intp, count=len(column))
            for column in (cross["site_a"], cross["site_b"], local["site"])
        )
        cross_cells = _cell_arrays(cross)
        local_cells = _cell_arrays(local)
        for repeat in range(N_SPLITS):
            shuffled = rng.permutation(len(sites))
            half = np.zeros(len(sites), dtype=bool)
            half[shuffled[:len(sites) // 2]] = True
            for orientation, cross_side in enumerate((half, ~half)):
                row = 2 * repeat + orientation
                keep_cross = cross_side[first_site] & cross_side[second_site]
                keep_local = ~cross_side[local_site]
                used_cross = np.zeros(len(sites), dtype=bool)
                used_cross[first_site[keep_cross]] = True
                used_cross[second_site[keep_cross]] = True
                assert not used_cross[local_site[keep_local]].any(), "Coordinates overlap between endpoints."
                between_out[row, col] = _weighted_gain(cross_cells, keep_cross)
                within_out[row, col] = _weighted_gain(local_cells, keep_local)
    return between_out, within_out


def self_test():
    from itertools import combinations

    coords = [(45., -3.), (45., -2.), (45., -1.), (45., 0.)]
    cross_rows, local_rows = [], []
    for year in (1, 2):
        for i, j in combinations(range(4), 2):
            cross_rows.append(("A", year, "Rosa alba", coords[i], coords[j], year + i + j))
        for i, site in enumerate(coords):
            local_rows.append(("A", year, "Rosa alba", site, year + i))
    local_rows.extend([("A", 1, "Salix alba", coords[0], 30), ("A", 1, "Salix alba", coords[1], 10)])
    # No two sites from B can fall in a single half. Its local endpoint remains available.
    cross_rows.append(("B", 1, "Rosa alba", coords[0], coords[1], 3))
    local_rows.extend([("B", 1, "Rosa alba", coords[0], 1), ("B", 1, "Rosa alba", coords[1], 2)])
    cross = pd.DataFrame(cross_rows, columns=["study", "year", "plant", "site_a", "site_b", "size_gain"])
    local = pd.DataFrame(local_rows, columns=["study", "year", "plant", "site", "size_gain"])
    roster = ["B", "A", "Missing"]
    bx, wy = split_estimates(cross, local, roster)
    assert bx.shape == wy.shape == (200, 3)
    assert np.isnan(bx[:, 0]).all() and set(wy[:, 0]) == {1., 2.}
    assert np.isnan(bx[:, 2]).all() and np.isnan(wy[:, 2]).all()
    assert np.isfinite(bx[:, 1]).all() and np.isfinite(wy[:, 1]).all()
    rx, ry = split_estimates(cross, local, roster[::-1])
    np.testing.assert_array_equal(rx, bx[:, ::-1])
    np.testing.assert_array_equal(ry, wy[:, ::-1])

    # Independent pandas reconstruction includes repeated coordinates across different years.
    rng = np.random.default_rng(SEED)
    for repeat in range(5):
        ordered = rng.permutation(len(coords))
        first = {coords[i] for i in ordered[:2]}
        second = set(coords) - first
        for orientation, (a_sites, b_sites) in enumerate(((first, second), (second, first))):
            cross_kept = cross.loc[(cross.study == "A") & cross.site_a.isin(a_sites) & cross.site_b.isin(a_sites)]
            local_kept = local.loc[(local.study == "A") & local.site.isin(b_sites)]
            assert (set(cross_kept.site_a) | set(cross_kept.site_b)).isdisjoint(set(local_kept.site))
            for records, matrix in ((cross_kept, bx), (local_kept, wy)):
                expected = records.groupby(["year", "plant"]).size_gain.mean().groupby("year").mean().mean()
                assert np.isclose(matrix[2 * repeat + orientation, 1], expected)


if __name__ == "__main__":
    self_test()
    print("Disjoint-site estimator self-test passed.")
