"""Compare alternative plant genera within the same focal plant and site pair."""

import numpy as np
import pandas as pd

from eupolltrait_plant_swap_summary import DRAWS, SEED, TIE_TOLERANCE


def matched_alternatives(rows, group_map):
    """Contrast mean heterogeneric and congeneric swap gains on common contexts."""
    result = {
        "support": {"input_quartets": len(rows), "eligible_focal_contexts": 0,
                    "matched_contexts": 0, "focal_species": 0, "focal_genera": 0,
                    "study_year_site_pairs": 0, "study_years": 0, "studies": 0, "groups": 0},
        "estimate": {"congeneric_gain": None, "heterogeneric_gain": None, "difference": None},
        "component_bootstrap": {"draws": DRAWS, "seed": SEED, "valid_draws": 0, "difference_ci95": None},
        "study_directions": {"positive": 0, "negative": 0, "tie": 0},
        "leave_one_group_difference_range": None,
        "study_records": [],
    }
    if len(rows) == 0:
        return result
    if "month" in rows.columns:
        raise ValueError("Expected annual plant-swap quartets.")
    sites = ["study", "year", "site_a", "site_b"]
    pair = ["plant_a", "plant_b"]
    if rows.duplicated(sites + pair).any() or (rows.plant_a >= rows.plant_b).any():
        raise ValueError("Expected unique quartets and canonical plant-pair order.")
    distance = rows[["same", "swapped"]].to_numpy()
    if not np.isfinite(distance).all() or (distance < 0).any():
        raise ValueError("Quartet distances must be finite and nonnegative.")
    gains = rows[sites + pair].copy()
    gains["gain"] = rows.swapped - rows.same
    gains["alternative"] = np.where(
        gains.plant_a.str.split().str[0] == gains.plant_b.str.split().str[0], "congeneric", "heterogeneric"
    )
    # Each species in a symmetric quartet can serve as the focal plant.
    roles = pd.concat([
        gains[sites + [plant, "alternative", "gain"]].rename(columns={plant: "focal"})
        for plant in pair
    ], ignore_index=True)
    keys = sites + ["focal"]
    context = roles.groupby(keys + ["alternative"]).gain.mean().unstack("alternative")
    result["support"]["eligible_focal_contexts"] = len(context)
    paired = context.reindex(columns=["congeneric", "heterogeneric"]).dropna()
    if paired.empty:
        return result

    by_plant = paired.groupby(level=["study", "year", "focal"]).mean()
    by_year = by_plant.groupby(level=["study", "year"]).mean()
    study = by_year.groupby(level="study").mean()
    differences = (study.heterogeneric - study.congeneric).to_numpy()
    groups = np.asarray([group_map[s] for s in study.index])
    labels, codes = np.unique(groups, return_inverse=True)
    focal = paired.index.get_level_values("focal").unique()
    counts = paired.groupby(level="study").size()
    result["support"].update(matched_contexts=len(paired), focal_species=len(focal),
                             focal_genera=len({p.split()[0] for p in focal}),
                             study_year_site_pairs=len(paired.index.droplevel("focal").unique()),
                             study_years=len(by_year), studies=len(study), groups=len(labels))
    result["estimate"].update(congeneric_gain=float(study.congeneric.mean()),
                              heterogeneric_gain=float(study.heterogeneric.mean()),
                              difference=float(differences.mean()))
    result["study_directions"].update(positive=int((differences > TIE_TOLERANCE).sum()),
                                      negative=int((differences < -TIE_TOLERANCE).sum()),
                                      tie=int((np.abs(differences) <= TIE_TOLERANCE).sum()))
    for s, estimates in study.iterrows():
        result["study_records"].append({
            "study_id": s, "matched_contexts": int(counts[s]), "congeneric_gain": float(estimates.congeneric),
            "heterogeneric_gain": float(estimates.heterogeneric),
            "difference": float(estimates.heterogeneric - estimates.congeneric),
        })
    if len(labels) >= 2:
        rng = np.random.default_rng(SEED)
        draws = rng.multinomial(len(labels), np.full(len(labels), 1 / len(labels)), size=DRAWS)
        weights = draws[:, codes]
        simulated = (weights @ differences) / weights.sum(axis=1)
        result["component_bootstrap"].update(valid_draws=len(simulated),
                                             difference_ci95=np.quantile(simulated, [.025, .975]).tolist())
        deleted = [differences[groups != g].mean() for g in labels]
        result["leave_one_group_difference_range"] = [float(min(deleted)), float(max(deleted))]
    return result


def self_test():
    keys = ["study", "year", "site_a", "site_b", "plant_a", "plant_b", "same", "swapped"]
    alba, canina, salix, ulmus = "Rosa alba", "Rosa canina", "Salix alba", "Ulmus rubra"
    rows = pd.DataFrame([
        ("A", 1, 1, 2, alba, canina, 0., 2.), ("A", 1, 1, 2, alba, salix, 0., 8.),
        ("A", 1, 1, 2, alba, ulmus, 0., 12.), ("A", 1, 1, 2, canina, salix, 0., 4.),
        ("A", 1, 3, 4, alba, canina, 0., 2.), ("A", 1, 3, 4, alba, salix, 0., 16.),
        ("A", 2, 1, 2, alba, canina, 0., 1.), ("A", 2, 1, 2, alba, salix, 0., 2.),
        ("B", 1, 1, 2, alba, canina, 0., 4.), ("B", 1, 1, 2, alba, salix, 0., 2.),
    ], columns=keys)
    result = matched_alternatives(rows, {"A": "x", "B": "y"})
    # A/year 1: alba (8 and 14) averages to 11, canina has 2, hence 6.5.
    # A/year 2 has 1, giving A 3.75. B has -2, so the study-equal mean is .875.
    assert result["estimate"]["difference"] == .875
    assert result["support"]["matched_contexts"] == 5 and result["support"]["focal_species"] == 2
    assert result["study_directions"] == {"positive": 1, "negative": 1, "tie": 0}
    assert result["component_bootstrap"]["difference_ci95"] == [-2., 3.75]
    assert result["leave_one_group_difference_range"] == [-2., 3.75]
    one = matched_alternatives(rows[rows.study == "B"], {"B": "x"})
    assert one["component_bootstrap"]["difference_ci95"] is None
    # No exact focal context has both an alternative from the same genus and another genus.
    no_overlap = matched_alternatives(rows.iloc[[0, 5]], {"A": "x"})
    assert no_overlap["support"]["matched_contexts"] == 0 and no_overlap["estimate"]["difference"] is None


if __name__ == "__main__":
    self_test()
    print("Matched alternative plant-genera self-test passed.")
