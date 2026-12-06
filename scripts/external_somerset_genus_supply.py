#!/usr/bin/env python3
"""Build a source-defined Somerset genus frame, without fitting or scoring effects.

The frame is the intersection of genera explicitly represented in the floral
survey at all three farms. It never depends on pollen assignments or positive
floral predictions. Upward aggregation preserves source genus identity; it does
not expand unresolved family/tribe reads or infer species from a genus label.

Daily flower curves are modeled supply, and per-floral-unit rewards are compiled
coefficients. Y describes genus-resolved carried-pollen read composition, not
consumption. Zeros may reflect unresolved taxonomy rather than biological absence.
Acquisition, version selection, and byte-hash checks belong to the caller.
"""

from __future__ import annotations

import datetime as dt
import io
import re

import numpy as np
import openpyxl
import pandas as pd


FLORAL_FILE = "All_farms_floral_abundance_data.xlsx"
RRA_FILE = "Barcoding_data_all_specimens_RRA.xlsx"
FLORAL_SHEET = "floral_units_per_km2"
RRA_SHEET = "All specimens_RRA data"
META_SHEET = "specimen_information"
FARMS = ("B", "EM", "ET")
BEE_SPECIES = ("Bombus.lapidarius", "Bombus.pascuorum", "Bombus.terrestris")
PRIMARY_PERIOD = "July"
PRIMARY_CASTE = "Worker"
NECTAR = "Nectar/FU/day (µgrams)"
POLLEN = "Pollen/FU/day (µm3)"
SOURCE_GENUS_ANNOTATIONS = {"Salix.spp.": "Salix", "Arctium.agg.": "Arctium"}
GENUS_RE = re.compile(r"[A-Z][a-z]+\Z")
BINOMIAL_RE = re.compile(r"([A-Z][a-z]+)\.([a-z]+(?:-[a-z]+)*(?:\.[a-z]+(?:-[a-z]+)*)*)\Z")
QUALIFIERS = frozenset({"sp", "spp", "agg", "cf", "aff", "unknown", "unidentified"})


def genus_token(label, *, genus_only=False, source_annotation=False):
    """Return an explicit genus or None; reject compounds and generic qualifiers."""
    if not isinstance(label, str) or not label or label != label.strip():
        return None
    if source_annotation and label in SOURCE_GENUS_ANNOTATIONS:
        return SOURCE_GENUS_ANNOTATIONS[label]
    if genus_only and GENUS_RE.fullmatch(label):
        return label
    match = BINOMIAL_RE.fullmatch(label)
    if match and not (set(re.split(r"[.-]", match.group(2))) & QUALIFIERS):
        return match.group(1)
    return None


def _sheet(book_bytes, sheet_name):
    """Inspect raw headers before pandas can rename duplicate columns."""
    workbook = openpyxl.load_workbook(io.BytesIO(book_bytes), read_only=True, data_only=True)
    try:
        if sheet_name not in workbook.sheetnames:
            raise ValueError(f"Missing exact worksheet: {sheet_name}")
        headers = list(next(workbook[sheet_name].iter_rows(values_only=True)))
        if any(x is None for x in headers) or len(set(headers)) != len(headers):
            raise ValueError(f"Missing or duplicate raw headers: {sheet_name}")
    finally:
        workbook.close()
    frame = pd.read_excel(io.BytesIO(book_bytes), sheet_name=sheet_name, engine="openpyxl", dtype=object)
    if list(frame.columns) != headers:
        raise ValueError(f"Unexpected header reinterpretation: {sheet_name}")
    return frame


def _text_keys(frame, columns, name):
    missing = set(columns) - set(frame.columns)
    if missing:
        raise ValueError(f"{name}: missing columns {sorted(missing)}")
    for col in columns:
        if not frame[col].map(lambda v: isinstance(v, str) and bool(v) and v == v.strip()).all():
            raise ValueError(f"{name}: nonliteral, blank, or whitespace-padded key {col}")


def _numbers(values, name, *, nonnegative=True):
    try:
        if isinstance(values, pd.DataFrame):
            result = values.apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
        else:
            result = pd.to_numeric(values, errors="raise").to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name}: nonnumeric data") from exc
    if not np.isfinite(result).all():
        raise ValueError(f"{name}: missing or nonfinite data")
    if nonnegative and (result < 0).any():
        raise ValueError(f"{name}: negative data; no clipping is allowed")
    return result


def _date(value, name):
    if not isinstance(value, (dt.date, dt.datetime, pd.Timestamp)) or pd.isna(value):
        raise ValueError(f"{name}: capture/date-column key is not an explicit date")
    stamp = pd.Timestamp(value)
    if stamp.tzinfo is not None or stamp != stamp.normalize():
        raise ValueError(f"{name}: date must be a timezone-free calendar day")
    return stamp


def _summary(values):
    a = np.asarray(values, dtype=float)
    if not len(a):
        return {"n": 0}
    return {"n": int(len(a)), "min": float(a.min()), "max": float(a.max()),
            "mean": float(a.mean()), "median": float(np.median(a)),
            "q05": float(np.quantile(a, .05)), "q95": float(np.quantile(a, .95))}


def _assemble(floral, raw_rra, specimens):
    """Validated table-level builder; separated for meaningful synthetic checks."""
    floral = floral.copy()
    raw_rra = raw_rra.copy()
    specimens = specimens.copy()
    if list(floral.columns[:4]) != ["species", "farm", NECTAR, POLLEN]:
        raise ValueError("Unexpected floral leading columns")
    if list(raw_rra.columns[:4]) != ["Specimen code", "farm", "month", "species"]:
        raise ValueError("Unexpected RRA leading columns")
    _text_keys(floral, ["species", "farm"], "floral")
    _text_keys(raw_rra, list(raw_rra.columns[:4]), "RRA")
    _text_keys(specimens, ["Specimen code", "Farm", "Month", "Provisional ID.", "Caste"], "specimens")
    for name, frame, key in [("floral", floral, ["farm", "species"]),
                             ("RRA", raw_rra, ["Specimen code"]),
                             ("specimens", specimens, ["Specimen code"])]:
        if frame.duplicated(key).any():
            raise ValueError(f"{name}: duplicate exact keys {key}")
    if set(floral.farm) != set(FARMS):
        raise ValueError("Floral farm roster must be exactly B, EM, ET")
    if not set(raw_rra.farm).issubset(FARMS) or not set(specimens.Farm).issubset(FARMS):
        raise ValueError("Unexpected specimen/RRA farm key")

    date_columns = list(floral.columns[4:])
    dates = [_date(c, "floral") for c in date_columns]
    if not dates or len(set(dates)) != len(dates):
        raise ValueError("Missing or duplicated floral date columns")
    if any(x.year != 2017 for x in dates):
        raise ValueError("Unexpected year in the source daily curves")
    date_lookup = dict(zip(dates, date_columns))
    # Negative predictions outside the primary observations are counted, retained,
    # and never silently repaired. Selected farm/date supply must be nonnegative.
    annual = _numbers(floral[date_columns], "annual floral curves", nonnegative=False)
    reward = _numbers(floral[[NECTAR, POLLEN]], "floral reward coefficients")
    rra_labels = list(raw_rra.columns[4:])
    if not rra_labels or len(set(rra_labels)) != len(rra_labels):
        raise ValueError("Missing or duplicate RRA assignment columns")
    reads = _numbers(raw_rra[rra_labels], "full RRA matrix")
    full_sums = reads.sum(axis=1)

    floral_genus = [genus_token(x, source_annotation=True) for x in floral.species]
    sets = {farm: {g for g, f in zip(floral_genus, floral.farm) if f == farm and g is not None}
            for farm in FARMS}
    genus_frame = sorted(set.intersection(*(sets[f] for f in FARMS)))
    if not genus_frame:
        raise ValueError("No source-defined genus occurs in all three surveyed farm tables")
    genus_index = {g: i for i, g in enumerate(genus_frame)}
    rra_genus = [genus_token(x, genus_only=True) for x in rra_labels]
    mapped_reads = np.zeros((len(raw_rra), len(genus_frame)), dtype=float)
    for col, genus in enumerate(rra_genus):
        if genus in genus_index:
            mapped_reads[:, genus_index[genus]] += reads[:, col]
    covered_sums = mapped_reads.sum(axis=1)
    retained = np.divide(covered_sums, full_sums, out=np.zeros_like(full_sums), where=full_sums > 0)

    needed = ["Specimen code", "Farm", "Month", "Provisional ID.", "Caste", "Date"]
    if "Date" not in specimens:
        raise ValueError("Missing exact capture-date field")
    specimens["Date"] = [_date(v, "specimen") for v in specimens.Date]
    optional = [c for c in ["Plant caught on", "Habitat"] if c in specimens]
    meta = raw_rra.iloc[:, :4].copy()
    meta["source_rra_row"] = np.arange(len(meta))
    meta = meta.merge(specimens[needed + optional], on="Specimen code", how="left",
                      validate="one_to_one", indicator=True, sort=False)
    exact = ((meta.farm == meta.Farm) & (meta.month == meta.Month)
             & (meta.species == meta["Provisional ID."]) & (meta._merge == "both"))
    candidate = meta.month.eq(PRIMARY_PERIOD) & meta.species.isin(BEE_SPECIES)
    eligible = candidate & exact & meta.Caste.eq(PRIMARY_CASTE)
    zero_covered = eligible & (covered_sums == 0)
    keep = eligible & (covered_sums > 0)
    selected = meta.loc[keep].copy()
    if selected.empty:
        raise ValueError("No nonzero-covered exact-identity July workers")
    for date in selected.Date:
        if date not in date_lookup:
            raise ValueError(f"Exact capture date missing from daily curves: {date.date()}")
    if any(date.year != 2017 for date in selected.Date):
        raise ValueError("Unexpected primary capture year")

    qs = {name: np.zeros((len(selected), len(genus_frame))) for name in ("FU", "nectar", "pollen")}
    supply_totals = {name: [] for name in qs}
    supply_cache = {}
    for row_number, (_, obs) in enumerate(selected.iterrows()):
        key = (obs.farm, obs.Date)
        if key not in supply_cache:
            farm_mask = floral.farm.eq(obs.farm).to_numpy()
            available = _numbers(floral.loc[farm_mask, date_lookup[obs.Date]],
                                 f"selected floral supply {obs.farm} {obs.Date.date()}")
            indices = np.flatnonzero(farm_mask)
            sums = {name: np.zeros(len(genus_frame)) for name in qs}
            for local_index, source_index in enumerate(indices):
                genus = floral_genus[source_index]
                if genus not in genus_index:
                    continue
                j = genus_index[genus]
                value = available[local_index]
                sums["FU"][j] += value
                sums["nectar"][j] += value * reward[source_index, 0]
                sums["pollen"][j] += value * reward[source_index, 1]
            for name, vector in sums.items():
                if not np.isfinite(vector).all() or vector.sum() <= 0:
                    raise ValueError(f"Undefined {name} supply baseline for {key}; no imputation")
            supply_cache[key] = sums
        for name, sums in supply_cache[key].items():
            total = float(sums.sum())
            qs[name][row_number] = sums / total
            supply_totals[name].append(total)

    selected_indices = selected.source_rra_row.to_numpy(dtype=int)
    Y = mapped_reads[selected_indices] / covered_sums[selected_indices, None]
    selected["full_rra_sum"] = full_sums[selected_indices]
    selected["covered_rra_sum"] = covered_sums[selected_indices]
    selected["retained_rra_fraction"] = retained[selected_indices]
    selected = selected.rename(columns={"Specimen code": "specimen_code", "Caste": "caste", "Date": "date",
                                        "Plant caught on": "capture_plant", "Habitat": "habitat"})
    keep_columns = ["specimen_code", "farm", "month", "species", "caste", "date", "source_rra_row",
                    "full_rra_sum", "covered_rra_sum", "retained_rra_fraction"]
    keep_columns += [c for c in ("capture_plant", "habitat") if c in selected]
    selected = selected[keep_columns].reset_index(drop=True)

    # These mappings are reproducibility metadata, not a taxonomy crosswalk.
    mappings = {
        "explicit_source_genus_annotations": dict(SOURCE_GENUS_ANNOTATIONS),
        "floral_rows": [{"source_row": i, "farm": f, "label": label, "genus": genus,
                          "in_frame": genus in genus_index,
                          "explicit_annotation": label in SOURCE_GENUS_ANNOTATIONS}
                         for i, (f, label, genus) in enumerate(zip(floral.farm, floral.species, floral_genus))],
        "rra_columns": [{"source_column": i + 4, "label": label, "genus": genus,
                          "in_frame": genus in genus_index}
                         for i, (label, genus) in enumerate(zip(rra_labels, rra_genus))],
    }
    capture_dates = set(specimens.Date) & set(dates)
    capture_all_farms = _numbers(floral[[date_lookup[d] for d in sorted(capture_dates)]],
                                 "capture-date census", nonnegative=False)
    primary_dates = sorted(set(selected.date))
    primary_all_farms = _numbers(floral[[date_lookup[d] for d in primary_dates]],
                                 "primary-date census", nonnegative=False)
    mismatch = {"farm": int((meta.farm != meta.Farm).sum()),
                "month": int((meta.month != meta.Month).sum()),
                "species": int((meta.species != meta["Provisional ID."]).sum()),
                "missing_metadata": int((meta._merge != "both").sum())}
    groups = []
    for (farm, species), group in selected.groupby(["farm", "species"], sort=True):
        groups.append({"farm": farm, "species": species, "n": int(len(group)),
                       "dates": int(group.date.nunique()),
                       "retained_rra_fraction": _summary(group.retained_rra_fraction)})
    audit = {
        "status": "source_defined_genus_supply_ready_no_effects",
        "source_rows": {"floral": len(floral), "specimen_metadata": len(specimens), "RRA": len(raw_rra)},
        "source_key_mismatches": mismatch,
        "metadata_only_specimens": int((~specimens["Specimen code"].isin(raw_rra["Specimen code"])).sum()),
        "source_assignment_columns": len(rra_labels),
        "floral_dates": len(dates),
        "annual_negative_flower_predictions": int((annual < 0).sum()),
        "capture_dates_in_curves": len(capture_dates),
        "negative_cells_on_any_capture_date_all_farms": int((capture_all_farms < 0).sum()),
        "negative_cells_on_primary_dates_all_farms": int((primary_all_farms < 0).sum()),
        "invalid_floral_labels": sorted({x for x, g in zip(floral.species, floral_genus) if g is None}),
        "invalid_rra_labels": sorted({x for x, g in zip(rra_labels, rra_genus) if g is None}),
        "source_genus_frame_count": len(genus_frame),
        "source_genus_frame": genus_frame,
        "frame_genera_without_rra_column": [g for g in genus_frame if g not in rra_genus],
        "mapped_rra_columns": int(sum(g in genus_index for g in rra_genus)),
        "full_source_rra_row_sums": _summary(full_sums),
        "primary_rule": {"source_period": PRIMARY_PERIOD, "species": list(BEE_SPECIES),
                         "caste": PRIMARY_CASTE, "exact_specimen_farm_month_species": True},
        "exclusions": {"nonprimary_period_or_species": int((~candidate).sum()),
                       "primary_key_mismatch": int((candidate & ~exact).sum()),
                       "primary_nonworker": int((candidate & exact & ~meta.Caste.eq(PRIMARY_CASTE)).sum()),
                       "primary_zero_covered_profile": int(zero_covered.sum())},
        "primary_eligible_before_zero_coverage": int(eligible.sum()),
        "primary_retained_profiles": len(selected),
        "primary_farms": sorted(selected.farm.unique().tolist()),
        "primary_dates": [d.strftime("%Y-%m-%d") for d in primary_dates],
        "primary_farm_date_contexts": len(supply_cache),
        "primary_full_rra_row_sums": _summary(full_sums[selected_indices]),
        "primary_retained_rra_fraction": _summary(retained[selected_indices]),
        "primary_groups": groups,
        "supply_total_before_normalization": {name: _summary(v) for name, v in supply_totals.items()},
        "zero_supply_components": {name: int((q == 0).sum()) for name, q in qs.items()},
        "positive_resolved_read_at_zero_supply": {
            name: int(((Y > 0) & (q == 0)).sum()) for name, q in qs.items()},
        "limits": ["independent survey-defined common-genus frame; no RRA-selected taxa",
                   "modeled daily floral supply and compiled per-floral-unit reward coefficients",
                   "all positive source reads retained within frame; no 1-percent or coverage threshold",
                   "unassigned family/tribe and unmatched-genus reads excluded from covered fraction",
                   "zero genus-resolved reads do not establish biological absence",
                   "no reconstructed missing plant-farm rows, interpolation, clipping, or imputation",
                   "carried-pollen read composition, not consumption, pollination function, or fitness"],
    }
    return selected, Y, qs, audit, genus_frame, mappings


def load_data(members: dict[str, bytes]):
    """Return (meta, Y, qs, audit, genus_frame, mappings) in identical row order.

    ``qs`` has FU, nectar, and pollen arrays with Y's shape. Every array includes
    all fixed-frame genera, even when a genus has no resolved RRA column or zero
    supply. ``meta.date`` is the exact capture day, not a period-average date.
    """
    missing = {FLORAL_FILE, RRA_FILE} - set(members)
    if missing:
        raise ValueError(f"Missing original source members: {sorted(missing)}")
    return _assemble(_sheet(members[FLORAL_FILE], FLORAL_SHEET),
                     _sheet(members[RRA_FILE], RRA_SHEET),
                     _sheet(members[RRA_FILE], META_SHEET))


def self_test():
    """Check genus identity, exact context alignment, and invalid-source rejection."""
    assert genus_token("Rubus") is None
    assert genus_token("Rubus", genus_only=True) == "Rubus"
    assert genus_token("Capsella.bursa.pastoris") == "Capsella"
    assert genus_token("Hyacinthoides.non-scripta") == "Hyacinthoides"
    assert genus_token("Salix.spp.", source_annotation=True) == "Salix"
    for bad in ["Rubus/Rosa", "Rubus.Rosa", "Rubus & Rosa", "Rubus.unknown", "Rubus.spp", "rubus", "Rubus."]:
        assert genus_token(bad, genus_only=True) is None
    d1, d2 = pd.Timestamp("2017-07-01"), pd.Timestamp("2017-07-02")
    floral = pd.DataFrame([["Rubus.fruticosus", f, 2., 3., k, k + 10.]
                           for f, k in zip(FARMS, [1., 2., 3.])]
                          + [["Rosa.canina", f, 1., 4., 1., 1.] for f in FARMS]
                          + [["Salix.spp.", "B", 1., 1., 99., 99.]],
                          columns=["species", "farm", NECTAR, POLLEN, d1, d2])
    rra = pd.DataFrame([["a", "B", "July", BEE_SPECIES[0], .2, .3, .1, .4],
                        ["b", "EM", "July", BEE_SPECIES[1], .1, .2, .2, .5],
                        ["c", "ET", "July", BEE_SPECIES[2], 0., 0., 0., 1.]],
                       columns=["Specimen code", "farm", "month", "species", "Rubus", "Rubus.fruticosus", "Rosa.canina", "Rosaceae"])
    specimens = pd.DataFrame([["a", "B", "July", BEE_SPECIES[0], "Worker", d1],
                              ["b", "EM", "July", BEE_SPECIES[1], "Worker", d2],
                              ["c", "ET", "July", BEE_SPECIES[2], "Worker", d1]],
                             columns=["Specimen code", "Farm", "Month", "Provisional ID.", "Caste", "Date"])
    meta, Y, qs, audit, frame, mapping = _assemble(floral, rra, specimens)
    assert frame == ["Rosa", "Rubus"] and len(meta) == 2
    assert audit["exclusions"]["primary_zero_covered_profile"] == 1
    assert not mapping["rra_columns"][-1]["in_frame"]  # Family cannot expand to its genera.
    np.testing.assert_allclose(Y, [[1/6, 5/6], [.4, .6]])
    np.testing.assert_allclose(qs["FU"], [[.5, .5], [1/13, 12/13]])
    np.testing.assert_allclose(qs["nectar"], [[1/3, 2/3], [1/25, 24/25]])
    np.testing.assert_allclose(meta.retained_rra_fraction, [.6, .5])
    # A date outside the selected observations stays audited without clipping.
    extra_date = pd.Timestamp("2017-07-03")
    nonprimary_negative = floral.copy(); nonprimary_negative[extra_date] = 0.
    nonprimary_negative.loc[0, extra_date] = -2.
    assert _assemble(nonprimary_negative, rra, specimens)[3]["annual_negative_flower_predictions"] == 1
    # Selected negative supply cannot silently become zero.
    bad = floral.copy(); bad.loc[1, d2] = -1.
    try:
        _assemble(bad, rra, specimens)
    except ValueError as exc:
        assert "negative" in str(exc)
    else:
        raise AssertionError("Selected negative supply was not rejected")
    bad_specimens = specimens.copy(); bad_specimens.loc[0, "Date"] = pd.Timestamp("2017-07-03")
    try:
        _assemble(floral, rra, bad_specimens)
    except ValueError as exc:
        assert "capture date missing" in str(exc)
    else:
        raise AssertionError("Missing exact capture date was not rejected")
    try:
        _assemble(pd.concat([floral, floral.iloc[[0]]], ignore_index=True), rra, specimens)
    except ValueError as exc:
        assert "duplicate exact keys" in str(exc)
    else:
        raise AssertionError("Duplicate plant-farm row was not rejected")
    print("FD_SOMERSET_GENUS_SUPPLY_SELF_TEST_PASS", flush=True)


if __name__ == "__main__":
    self_test()
