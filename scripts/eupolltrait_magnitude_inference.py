"""Rank association of observed survey estimates, with a study-group block bootstrap."""

import numpy as np


BOOTSTRAP_DRAWS = 4999
BOOTSTRAP_SEED = 20261129


def centered_midranks(values, weights):
    """Weighted midranks of replicated observations minus their weighted mean."""
    order = np.argsort(values, kind="stable")
    sorted_values = values[order]
    # A tied group spans [left, right) in the sorted array. Its midrank is
    # (cumulative weight before + through the tie + 1) / 2.
    _, inverse, counts = np.unique(sorted_values, return_inverse=True, return_counts=True)
    right = np.cumsum(counts)[inverse]
    left = right - counts[inverse]
    prefix = np.column_stack((np.zeros(len(weights)), np.cumsum(weights[:, order], axis=1)))
    centered_sorted = (prefix[:, left] + prefix[:, right] - prefix[:, -1:]) / 2
    return centered_sorted[:, np.argsort(order)]


def weighted_rho(x, y, weights):
    """Spearman rho for each row of integer multiplicities; undefined values are NaN."""
    out = np.full(len(weights), np.nan)
    if len(x) < 3:
        return out
    rx = centered_midranks(x, weights)
    ry = centered_midranks(y, weights)
    numerator = np.einsum("ij,ij,ij->i", weights, rx, ry)
    xx = np.einsum("ij,ij,ij->i", weights, rx, rx)
    yy = np.einsum("ij,ij,ij->i", weights, ry, ry)
    denominator = np.sqrt(xx * yy)
    valid = (np.count_nonzero(weights, axis=1) >= 3) & (denominator > 0)
    np.divide(numerator, denominator, out=out, where=valid)
    return np.clip(out, -1.0, 1.0)


def scalar_rho(x, y):
    value = weighted_rho(x, y, np.ones((1, len(x)), dtype=int))[0]
    return float(value) if np.isfinite(value) else None


def interval(values, quantiles):
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if not len(finite):
        return None
    return np.quantile(finite, quantiles).tolist()


def bootstrap_summary(rhos):
    return {
        "valid_draws": int(np.isfinite(rhos).sum()),
        "draws": len(rhos),
        "ci95": interval(rhos, [0.025, 0.975]),
    }


def count_summary(values):
    return {
        "min": int(np.min(values)),
        "median": float(np.median(values)),
        "max": int(np.max(values)),
    } if len(values) else None


def summarize(between, within, groups, split_between, split_within):
    """Use identical component draws across all fixed site splits.

    Each orientation first gets one equally weighted study-level association.
    Average the defined associations with equal orientation weights. Bootstrap
    the same point statistic on the fixed split maps; log all changing support.
    """
    x = np.asarray(between, dtype=float)
    y = np.asarray(within, dtype=float)
    group_ids = np.asarray(groups)
    sx = np.asarray(split_between, dtype=float)
    sy = np.asarray(split_within, dtype=float)
    if (x.ndim != 1 or len(x) < 3 or x.shape != y.shape or x.shape != group_ids.shape
            or sx.ndim != 2 or sx.shape != sy.shape or sx.shape[1] != len(x) or not len(sx)):
        raise ValueError("Expected matched study vectors and orientation-by-study split matrices.")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("Full association requires finite estimates for every matched study.")

    group_labels, codes = np.unique(group_ids, return_inverse=True)
    n_groups = len(group_labels)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    multiplicities = rng.multinomial(n_groups, np.full(n_groups, 1 / n_groups), size=BOOTSTRAP_DRAWS)
    weights = multiplicities[:, codes]
    deletion_weights = (np.arange(n_groups)[:, None] != codes[None, :]).astype(int)
    deletions = weighted_rho(x, y, deletion_weights)
    group_sizes = np.bincount(codes)
    group_x = np.bincount(codes, weights=x) / group_sizes
    group_y = np.bincount(codes, weights=y) / group_sizes
    result = {
        "method": {
            "statistic": "Spearman correlation of study-level point estimates, with average ranks for ties",
            "resampling": "Percentile bootstrap resampling whole DOI/ORCID groups with replacement; ranks recomputed using study multiplicities",
            "bootstrap_draws": BOOTSTRAP_DRAWS,
            "bootstrap_seed": BOOTSTRAP_SEED,
            "minimum_distinct_studies": 3,
        },
        "full": {
            "studies": len(x),
            "groups": n_groups,
            "rho": scalar_rho(x, y),
            "bootstrap": bootstrap_summary(weighted_rho(x, y, weights)),
            "leave_one_group_out_range": interval(deletions, [0, 1]),
            "valid_group_deletions": int(np.isfinite(deletions).sum()),
            "group_means_rho": scalar_rho(group_x, group_y),
        },
    }

    split_rhos = []
    reference_rhos = []
    support_studies = []
    support_groups = []
    bootstrap_sums = np.zeros(BOOTSTRAP_DRAWS)
    bootstrap_counts = np.zeros(BOOTSTRAP_DRAWS, dtype=int)
    for split_x, split_y in zip(sx, sy):
        valid = np.isfinite(split_x) & np.isfinite(split_y)
        pair_x, pair_y = split_x[valid], split_y[valid]
        rho = scalar_rho(pair_x, pair_y)
        if rho is None:
            # An orientation constant or too small before resampling cannot
            # acquire distinct information by duplicating its study records.
            continue
        split_rhos.append(rho)
        support_studies.append(int(valid.sum()))
        support_groups.append(len(np.unique(codes[valid])))
        reference_rho = scalar_rho(x[valid], y[valid])
        if reference_rho is not None:
            reference_rhos.append(reference_rho)
        simulated = weighted_rho(pair_x, pair_y, weights[:, valid])
        finite = np.isfinite(simulated)
        bootstrap_sums[finite] += simulated[finite]
        bootstrap_counts[finite] += 1

    bootstrap_means = np.full(BOOTSTRAP_DRAWS, np.nan)
    np.divide(bootstrap_sums, bootstrap_counts, out=bootstrap_means, where=bootstrap_counts > 0)
    result["disjoint"] = {
        "orientations": len(sx),
        "valid_orientations": len(split_rhos),
        "mean_rho": float(np.mean(split_rhos)) if split_rhos else None,
        "split_rho_10th_90th_percentiles": interval(split_rhos, [0.1, 0.9]),
        "study_counts_per_valid_orientation": count_summary(support_studies),
        "group_counts_per_valid_orientation": count_summary(support_groups),
        "bootstrap": bootstrap_summary(bootstrap_means),
        "valid_orientations_per_bootstrap_draw": count_summary(bootstrap_counts),
        "unrestricted_mean_rho_on_same_ids": float(np.mean(reference_rhos)) if reference_rhos else None,
        "valid_unrestricted_reference_orientations": len(reference_rhos),
    }
    return result


def self_test():
    """Check replication, no ties, degeneracy and incomplete orientation support."""
    import pandas as pd

    x = np.array([1., 1., -2., 5.])
    y = np.array([0., 4., 1., 4.])
    w = np.array([[2, 1, 0, 3], [1, 1, 1, 1], [1, 1, 0, 0], [0, 0, 0, 0]])
    observed = weighted_rho(x, y, w)
    for weights, value in zip(w[:2], observed[:2]):
        xr = pd.Series(np.repeat(x, weights)).rank()
        yr = pd.Series(np.repeat(y, weights)).rank()
        assert np.isclose(xr.corr(yr), value)
    assert np.isnan(observed[2:]).all()
    assert scalar_rho(x, np.ones(len(x))) is None
    z = np.arange(4.)
    revised = summarize(z, 2*z, ["a", "b", "b", "c"],
                        [z, [0., 1., 2., np.nan], [np.nan]*4],
                        [-z, [0., 2., 1., 3.], z])
    assert revised["full"]["rho"] == 1
    split = revised["disjoint"]
    assert split["valid_orientations"] == 2
    assert np.isclose(split["mean_rho"], (-1 + .5)/2)
    assert split["unrestricted_mean_rho_on_same_ids"] == 1
    assert split["study_counts_per_valid_orientation"]["min"] == 3
    assert split["group_counts_per_valid_orientation"]["min"] == 2
    assert 0 < split["bootstrap"]["valid_draws"] < BOOTSTRAP_DRAWS


if __name__ == "__main__":
    self_test()
    print("FD_EUPOLLTRAIT_MAGNITUDE_INFERENCE_SELF_TEST_PASS")
