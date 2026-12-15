"""Summarize paired plant-identity contrasts with equal study weights."""

import numpy as np
import pandas as pd


DRAWS = 9999
SEED = 20261129
TIE_TOLERANCE = 1e-12
DISTANCES = ["same", "swapped"]
PAIR = ["plant_a", "plant_b"]


def _estimate(means):
    if len(means) == 0:
        return dict(same=None, swapped=None, gain=None, percent=None)
    same, swapped = np.asarray(means).mean(axis=0)
    gain = swapped - same
    return dict(same=float(same), swapped=float(swapped), gain=float(gain),
                percent=float(100 * gain / swapped) if swapped > 0 else None)


def _study_means(pair_year):
    by_year = pair_year.groupby(["study", "year"])[DISTANCES].mean()
    return by_year.groupby(level="study").mean()


def _directions(gains):
    values = np.asarray(gains)
    return {
        "positive": int(np.sum(values > TIE_TOLERANCE)),
        "negative": int(np.sum(values < -TIE_TOLERANCE)),
        "tie": int(np.sum(np.abs(values) <= TIE_TOLERANCE)),
    }


def _bootstrap(study_means, groups):
    result = dict(draws=DRAWS, seed=SEED, valid_gain_draws=0,
                  valid_percent_draws=0, gain_ci95=None, percent_ci95=None)
    if len(set(groups)) < 2:
        return result
    # Average all studies in each replicate, retaining original cluster sizes.
    labels, codes = np.unique(groups, return_inverse=True)
    n = len(labels)
    draws = np.random.default_rng(SEED).multinomial(n, np.full(n, 1 / n), size=DRAWS)
    weights = draws[:, codes]
    distances = (weights @ study_means.to_numpy()) / weights.sum(axis=1)[:, None]
    gains = distances[:, 1] - distances[:, 0]
    positive_reference = distances[:, 1] > 0
    percents = 100 * gains[positive_reference] / distances[positive_reference, 1]
    result.update(valid_gain_draws=len(gains), valid_percent_draws=len(percents),
                  gain_ci95=np.quantile(gains, [.025, .975]).tolist())
    if len(percents) == DRAWS:
        result["percent_ci95"] = np.quantile(percents, [.025, .975]).tolist()
    return result


def _deletions(values, total):
    return {"total": total, "valid": len(values),
            "gain_range": [float(min(values)), float(max(values))] if values else None}


def _support(rows, monthly):
    site_keys = ["study", "year", "site_a", "site_b"]
    period_keys = ["study", "year"] + (["month"] if monthly else [])
    plants = set(rows["plant_a"]) | set(rows["plant_b"]) if len(rows) else set()
    return {
        "quartets": len(rows),
        "studies": int(rows["study"].nunique()) if len(rows) else 0,
        "plant_species": len(plants),
        "plant_genera": len({p.split()[0] for p in plants}),
        "plant_pairs": len(rows[PAIR].drop_duplicates()) if len(rows) else 0,
        "study_years": len(rows[["study", "year"]].drop_duplicates()) if len(rows) else 0,
        "study_year_site_pairs": len(rows[site_keys].drop_duplicates()) if len(rows) else 0,
        "study_year_month_site_pairs": (
            len(rows[site_keys + ["month"]].drop_duplicates()) if len(rows) else 0
        ) if monthly else None,
        "plant_pair_periods": len(rows[period_keys + PAIR].drop_duplicates()) if len(rows) else 0,
    }


def summarize(rows, study_to_group, monthly=False):
    """Estimate the reduction in distance for matched plants as swapped minus same.

    Each plant-pair/period weights site pairs equally. With monthly data, months
    receive equal weight inside plant-pair/year before averaging pairs, years and studies.
    """
    if not isinstance(rows, pd.DataFrame):
        rows = pd.DataFrame(rows)
    result = {
        "monthly": bool(monthly),
        "support": _support(rows, monthly),
        "estimate": _estimate([]),
        "component_bootstrap": _bootstrap(pd.DataFrame(columns=DISTANCES), []),
        "tie_absolute_tolerance": TIE_TOLERANCE,
        "study_directions": _directions([]),
        "group_directions": _directions([]),
        "leave_one_group": _deletions([], 0),
        "leave_one_plant_genus": _deletions([], 0),
        "study_records": [],
    }
    result["support"]["groups"] = 0
    if rows.empty:
        return result
    year_keys = ["study", "year", *PAIR]
    period_keys = year_keys + (["month"] if monthly else [])
    if rows[period_keys + ["site_a", "site_b"]].isna().any().any():
        raise ValueError("A quartet is missing its plant, survey, period or site key.")
    if (rows["plant_a"] >= rows["plant_b"]).any() or (rows["site_a"] == rows["site_b"]).any():
        raise ValueError("Expected two distinct ordered plant species and two distinct sites.")
    if rows.duplicated(period_keys + ["site_a", "site_b"]).any():
        raise ValueError("Found a duplicate plant-pair/site-pair/period quartet.")
    values = rows[DISTANCES].to_numpy()
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("Pairwise distances must be finite and nonnegative.")

    cells = rows.groupby(period_keys, as_index=False)[DISTANCES].mean()
    pair_year = cells.groupby(year_keys, as_index=False)[DISTANCES].mean() if monthly else cells
    study_means = _study_means(pair_year)
    groups = np.array([study_to_group[s] for s in study_means.index])
    group_means = study_means.groupby(groups).mean()
    result["estimate"] = _estimate(study_means)
    result["support"]["groups"] = len(group_means)
    result["component_bootstrap"] = _bootstrap(study_means, groups)
    result["study_directions"] = _directions(study_means.swapped - study_means.same)
    result["group_directions"] = _directions(group_means.swapped - group_means.same)
    if len(group_means) > 1:
        leave_group = [_estimate(study_means.loc[groups != g])["gain"] for g in group_means.index]
    else:
        leave_group = []
    result["leave_one_group"] = _deletions(leave_group, len(group_means))

    genus_a = pair_year.plant_a.str.split().str[0]
    genus_b = pair_year.plant_b.str.split().str[0]
    genera = sorted(set(genus_a) | set(genus_b))
    leave_genus = []
    for genus in genera:
        keep = (genus_a != genus) & (genus_b != genus)
        if keep.any():
            leave_genus.append(_estimate(_study_means(pair_year.loc[keep]))["gain"])
    result["leave_one_plant_genus"] = _deletions(leave_genus, len(genera))

    public_groups = {g: f"C{i:02d}" for i, g in enumerate(sorted(set(study_to_group.values())), 1)}
    for study, source in rows.groupby("study"):
        result["study_records"].append({
            "study_id": study, "component": public_groups[study_to_group[study]],
            "support": _support(source, monthly), **_estimate(study_means.loc[[study]]),
        })
    return result


def self_test():
    # For A, the Rosa/Salix January paired gain is (0 + 4)/2 = 2.
    # Its February gain 10 gives 6 over months, then averaging with the
    # Acer/Rosa gain 2 gives 4 for year 1. Year 2 has gain 8, so A has gain 6.
    keys = ["study", "year", "month", "site_a", "site_b", "plant_a", "plant_b", "same", "swapped"]
    rosa, salix, acer = "Rosa alba", "Salix alba", "Acer rubrum"
    rows = pd.DataFrame([
        ("A", 1, 1, 1, 2, rosa, salix, 1., 1.),
        ("A", 1, 1, 3, 4, rosa, salix, 1., 5.),
        ("A", 1, 2, 1, 2, rosa, salix, 1., 11.),
        ("A", 1, 1, 1, 2, acer, rosa, 1., 3.),
        ("A", 2, 1, 1, 2, rosa, salix, 1., 9.),
        ("B", 1, 1, 1, 2, acer, salix, 1., 1.),
        ("C", 1, 1, 1, 2, acer, salix, 2., 1.),
    ], columns=keys)
    result = summarize(rows, {"A": "x", "B": "x", "C": "y"}, monthly=True)
    assert [r["gain"] for r in result["study_records"]] == [6., 0., -1.]
    assert np.isclose(result["estimate"]["gain"], 5/3)
    assert np.isclose(result["estimate"]["percent"], 100*5/9)
    assert result["study_directions"] == {"positive": 1, "negative": 1, "tie": 1}
    assert result["group_directions"] == {"positive": 1, "negative": 1, "tie": 0}
    assert result["support"]["quartets"] == 7 and result["support"]["groups"] == 2
    assert result["support"]["plant_species"] == result["support"]["plant_pairs"] == 3
    assert result["support"]["study_year_site_pairs"] == 5
    assert result["support"]["study_year_month_site_pairs"] == 6
    assert result["component_bootstrap"]["gain_ci95"] == [-1., 3.]
    assert result["leave_one_group"]["gain_range"] == [-1., 3.]
    assert result["leave_one_plant_genus"]["gain_range"] == [-.5, 7.]
    annual = summarize(rows.loc[rows.month == 1], {"A": "x", "B": "x", "C": "y"})
    assert np.isclose(annual["estimate"]["gain"], 4/3)
    one = summarize(rows.loc[rows.study == "B"], {"B": "x"})
    assert one["component_bootstrap"]["gain_ci95"] is None
    assert one["leave_one_plant_genus"]["valid"] == 0
    assert summarize([], {})["estimate"]["gain"] is None
    zero = rows.loc[rows.study == "B"].assign(same=0., swapped=0.)
    assert summarize(zero, {"B": "x"})["estimate"]["percent"] is None


if __name__ == "__main__":
    self_test()
    print("Plant-swap weighting and survey-group inference self-test passed.")
