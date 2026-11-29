"""Compare visitors on held-out focal observation dates after classifying bumblebee records."""
from itertools import combinations

import numpy as np
import pandas as pd

from external_eupolltrait_bombus_replacement import summarize
from external_eupolltrait_month_match import calendar_dates
from external_euppollnet_bee_loss import PLANT


TEST_FIELDS = ["hoverfly_daily_richness", "other_bee_daily_richness", "hoverfly_daily_occurrence",
               "bombus_daily_occurrence", "bombus_heldout_occurrence", "heldout_focal_days"]
TRAIN_FIELDS = ["training_hoverfly_daily_richness", "training_other_bee_daily_richness"]
METRICS = TEST_FIELDS + TRAIN_FIELDS
OUTPUT_FIELDS = [f"{name}_{side}" for name in METRICS for side in ("p", "n", "change")]


def date_folds(frame):
    """Summarize two interleaved sets of dated records from one focal plant and site."""
    # One species can contribute at most once to each focal observation date.
    daily = (frame.drop_duplicates(["Date", "name"]).groupby(["Date", "kind"])
             .size().unstack(fill_value=0).reindex(columns=["h", "o", "b"], fill_value=0).sort_index())
    if len(daily) < 2:
        return None
    folds = []
    for parity in (0, 1):
        subset = daily.iloc[parity::2]
        has_bombus = bool(subset.b.any())
        has_others = bool((subset.h + subset.o).any())
        outcome = np.array([subset.h.mean(), subset.o.mean(), subset.h.gt(0).mean(),
                            subset.b.gt(0).mean(), float(has_bombus), float(len(subset))])
        folds.append((has_bombus, has_others, outcome))
    return folds


def paired_contrasts(folds_a, folds_b):
    """Positive and negative sites are defined anew from each training fold."""
    comparisons = []
    signs = []
    for train, test in ((0, 1), (1, 0)):
        train_a, train_b = folds_a[train], folds_b[train]
        if train_a[0] == train_b[0] or not (train_a[1] and train_b[1]):
            continue
        p, n = (folds_a, folds_b) if train_a[0] else (folds_b, folds_a)
        signs.append(train_a[0])
        pos = np.concatenate((p[test][2], p[train][2][:2]))
        neg = np.concatenate((n[test][2], n[train][2][:2]))
        comparisons.append(np.stack((pos, neg, neg - pos), axis=1))
    return comparisons, signs


def holdout_panel(visits, groups, monthly=False):
    period = ["Study_id", "year"] + (["month"] if monthly else [])
    key = period + ["Latitude", "Longitude"]
    source = visits.dropna(subset=period)
    support = source.groupby(key).agg(plants=(PLANT, "nunique"), visitors=("name", "nunique"))
    support = support.loc[(support.plants >= 5) & (support.visitors >= 5)].reset_index()[key]
    included = source.merge(support, on=key, how="inner", validate="many_to_one")
    dated, _ = calendar_dates(included)
    records = []
    eligible = 0
    valid_folds = 0
    duplicate_folds = 0
    reversed_pairs = 0
    keys = ["study", "year"] + (["month"] if monthly else [])
    for time, same_period in dated.groupby(period, sort=True):
        for plant, same_flower in same_period.groupby(PLANT, sort=True):
            sites = {}
            for point, local in same_flower.groupby(["Latitude", "Longitude"], sort=True):
                folds = date_folds(local)
                if folds is not None:
                    sites[point] = folds
            for (site1, a), (site2, b) in combinations(sites.items(), 2):
                eligible += 1
                contrasts, signs = paired_contrasts(a, b)
                if not contrasts:
                    continue
                valid_folds += len(contrasts)
                duplicate_folds += int(len(contrasts) == 2)
                reversed_pairs += int(len(set(signs)) > 1)
                row = dict(zip(keys, time))
                row.update(site1=site1, site2=site2, plant=plant)
                row.update(zip(OUTPUT_FIELDS, np.mean(contrasts, axis=0).ravel()))
                records.append(row)
    columns = keys + ["site1", "site2", "plant"] + OUTPUT_FIELDS
    paired = pd.DataFrame.from_records(records, columns=columns)
    return {"two_dated_sites_comparisons": eligible, "valid_training_folds": valid_folds,
            "comparisons_with_two_valid_folds": duplicate_folds, "reversed_orientation_pairs": reversed_pairs,
            "matched": summarize(paired, OUTPUT_FIELDS, groups)}


def holdout_self_test():
    a = pd.DataFrame([("2020-04-01", "b", "bombus one"), ("2020-04-01", "h", "fly one"),
                      ("2020-04-02", "b", "bombus one"), ("2020-04-03", "o", "bee two")],
                     columns=["Date", "kind", "name"])
    b = pd.DataFrame([("2020-04-01", "o", "bee one"), ("2020-04-02", "h", "fly one"),
                      ("2020-04-02", "h", "fly one")], columns=a.columns)
    a_folds = date_folds(a)
    assert a_folds[1][0] and not a_folds[1][1]
    assert date_folds(b.iloc[:1]) is None
    pairs, signs = paired_contrasts(a_folds, date_folds(b))
    assert len(pairs) == 1 and signs == [True]
    assert np.array_equal(pairs[0][:6, 2], [1, 0, 1, -1, -1, 0])
