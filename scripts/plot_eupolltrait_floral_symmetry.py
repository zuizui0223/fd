#!/usr/bin/env python3
"""Plot floral symmetry contrasts from the public-source bee visitor analysis."""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator


COHORTS = (
    ("validation", "Annual validation"),
    ("validation_same_month", "Same-month validation"),
    ("discovery", "Annual discovery"),
)
INK = "#20343b"
BORDER = "#80949a"


def observations(result, panel_key, point_key, percent=False):
    rows = []
    for key, _ in COHORTS:
        panel = result[key][panel_key]
        point = panel[point_key]
        bounds = panel["ci95"]
        if point is None or bounds is None:
            rows.append(None)
            continue
        values = np.array([point, *bounds], dtype=float)
        if values.shape != (3,) or not np.isfinite(values).all() or values[1] > values[2]:
            raise ValueError(f"Invalid estimate or interval for {key}/{panel_key}")
        if percent:
            values = 100 * np.expm1(np.log(2) * values)
        rows.append(values)
    return rows


def forest(fig, left, readings, color, title, subtitle, axis_title, digits):
    y0, height = .27, .45
    graph = fig.add_axes([left, y0, .190, height])
    numbers = fig.add_axes([left + .203, y0, .166, height])
    numbers.axis("off")
    for ax in (graph, numbers):
        ax.set_ylim(-.55, 2.55)
    numbers.set_xlim(0, 1)
    fig.text(left, .902, title, size=12, weight="bold")
    fig.text(left, .806, subtitle, size=9.4)
    extent = [0.]
    for i, item in enumerate(readings):
        y = 2 - i
        if item is None:
            numbers.text(0, y, "Not estimable", va="center")
            continue
        point, low, high = item
        extent.extend(item)
        graph.plot([low, high], [y, y], color=color, lw=1.65, zorder=2)
        graph.plot([low, high], [y, y], "|", color=color, ms=7, zorder=2)
        graph.plot(point, y, "o", mfc=color if i == 0 else "white", mec=color,
                   mew=1.6, ms=6.4, zorder=3)
        summary = f"{point:.{digits}f} [{low:.{digits}f}, {high:.{digits}f}]"
        numbers.text(0, y, summary.replace("-", "−"), va="center", fontsize=8.5)
    low, high = min(extent), max(extent)
    margin = .09 * (high - low) if high > low else 1
    graph.set_xlim(low - margin, high + margin)
    graph.xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    graph.axvline(0, color=BORDER, linestyle=(0, (3, 2)), lw=.95, zorder=1)
    for spine in ("left", "top", "right"):
        graph.spines[spine].set_visible(False)
    graph.spines["bottom"].set_color(BORDER)
    graph.tick_params(axis="x", length=3, width=.7, labelsize=8.2)
    graph.set_yticks([])
    graph.set_xlabel(axis_title, fontsize=8.7, labelpad=3.5)


def plot(result, out):
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "svg.fonttype": "none",
                         "svg.hashsalt": "fd-bee-floral-symmetry"}):
        fig = plt.figure(figsize=(10.1, 2.9), facecolor="white")
        labels = fig.add_axes([.016, .27, .17, .45])
        labels.axis("off")
        labels.set_ylim(-.55, 2.55)
        for i, (_, name) in enumerate(COHORTS):
            labels.text(0, 2 - i, name, va="center", weight="bold" if i == 0 else "normal")
        forest(fig, .189, observations(result, "matched", "difference"), "#12606a",
               "A   Plant identity across sites", "Extra matching gain for opposite vs. same symmetry",
               "Difference in gain (log₂ ITD distance)", 3)
        forest(fig, .602, observations(result, "directional_size", "bilateral_minus_radial_log2_itd", percent=True),
               "#77483c", "B   Bee size by floral symmetry", "Bilateral flowers compared with radial flowers",
               "Difference in geometric mean ITD (%)", 1)
        fig.text(.016, .042, "ITD = intertegular distance.  Whiskers and brackets show 95% intervals from resampling linked survey groups.",
                 fontsize=8.4)
        out.parent.mkdir(parents=True, exist_ok=True)
        metadata = {"Title": "Floral symmetry and visitor body size",
                    "Description": "Plant identity matching gains and geometric mean bee intertegular distance contrasts by cohort and calendar coverage.",
                    "Date": None}
        fig.savefig(out, dpi=180, metadata=metadata if out.suffix.lower() == ".svg" else None)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    raw = json.loads(args.input.read_text(encoding="utf-8"))
    plot(raw.get("result", raw), args.out)


if __name__ == "__main__":
    main()
