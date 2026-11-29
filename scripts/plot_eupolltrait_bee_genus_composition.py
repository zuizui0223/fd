#!/usr/bin/env python3
"""Render the bee-genus decomposition and matched Bombus removal from the analysis JSON."""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


COHORTS = (
    ("validation", "Annual validation"),
    ("validation_same_month", "Same-month validation"),
    ("discovery", "Annual discovery"),
)
ROWS = (
    ("decomposition", "full", "Observed size gap", 6.3),
    ("decomposition", "genus", "Genus composition", 5.4),
    ("decomposition", "within", "Within-genus remainder", 4.5),
    ("without_bombus", "full", "Before removing Bombus", 2.55),
    ("without_bombus", "no_bombus", "After removing Bombus", 1.65),
    ("without_bombus", "loss", "Paired reduction", .75),
)
INK = "#20343b"
MUTED = "#536871"
GRID = "#d7dfe0"
COLORS = {"decomposition": "#12606a", "without_bombus": "#77483c"}
Y_RANGE = (.12, 7.32)


def observations(result, cohort):
    data = []
    for group, key, _, _ in ROWS:
        row = result[cohort][group]["metrics"][key]
        if row["estimate"] is None or row["ci95"] is None:
            data.append(None)
            continue
        values = np.array([row["estimate"], *row["ci95"]], dtype=float)
        if len(values) != 3 or not np.isfinite(values).all() or values[1] > values[2]:
            raise ValueError(f"Invalid estimate or bounds for {cohort}/{group}/{key}")
        data.append(values)
    return data


def plot(result, out):
    panels = [observations(result, key) for key, _ in COHORTS]
    extent = [0.] + [v for panel in panels for row in panel if row is not None for v in row]
    low, high = min(extent), max(extent)
    margin = .06 * (high - low) if high > low else .1
    xlim = (low - margin, high + margin)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9.1, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "svg.fonttype": "none",
                         "svg.hashsalt": "fd-bee-genus-composition"}):
        fig = plt.figure(figsize=(10.6, 3.95), facecolor="white")
        labels = fig.add_axes([.017, .23, .255, .69])
        labels.set_ylim(Y_RANGE)
        labels.axis("off")
        for group, key, label, y in ROWS:
            labels.text(.045, y, label, va="center")
        labels.text(0, 7.15, "A   All eligible comparisons", weight="bold", va="center")
        labels.text(0, 3.4, "B   Matched Bombus removal", weight="bold", va="center")
        for i, ((_, title), panel) in enumerate(zip(COHORTS, panels)):
            left = .275 + .243 * i
            ax = fig.add_axes([left, .23, .166, .69])
            stats = fig.add_axes([left + .17, .23, .056, .69])
            stats.axis("off")
            for part in (ax, stats):
                part.set_ylim(Y_RANGE)
                part.axhline(3.92, lw=.6, color=GRID)
            ax.set_xlim(xlim)
            for y0, y1 in [(.34, 2.97), (4.1, 6.7)]:
                ax.plot([0, 0], [y0, y1], color="#7a9297", linestyle=(0, (3, 2)), lw=.85, zorder=0)
            fig.text(left, .943, title, size=10.5, weight="bold")
            for (group, key, _, y), row in zip(ROWS, panel):
                if row is None:
                    stats.text(0, y, "n/a", va="center", color=MUTED)
                    continue
                estimate, lower, upper = row
                color = COLORS[group]
                ax.plot([lower, upper], [y, y], color=color, lw=1.45)
                ax.plot([lower, upper], [y, y], "|", color=color, ms=6, mew=1)
                ax.plot(estimate, y, marker="o", mfc=color if key == "full" else "white",
                        mec=color, ms=5.5, mew=1.35)
                stats.text(0, y, f"{estimate:.3f}".replace("-", "−"), fontsize=8.1, va="center")
            ax.set_yticks([])
            ax.xaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 2.5, 5, 10]))
            for side in ["top", "left", "right"]:
                ax.spines[side].set_visible(False)
            ax.spines["bottom"].set_color("#879a9d")
            ax.tick_params(axis="x", labelsize=8.2, length=3, width=.65)
        fig.text(.60, .129, "Bilateral minus radial difference in mean log₂ ITD", ha="center", size=9.2)
        fig.text(.017, .045, "Whiskers show 95% intervals from resampling linked survey groups. Panel B requires a non-Bombus visitor on both plants at both sites.",
                 size=8.2, color=MUTED)
        out.parent.mkdir(parents=True, exist_ok=True)
        metadata = {"Title": "Bee genus composition and floral symmetry",
                    "Description": "Size differences between bee species visiting bilateral and radial flowers, with genus-level decomposition and paired removal of bumblebees.",
                    "Date": None}
        fig.savefig(out, dpi=180, metadata=metadata if out.suffix.lower() == ".svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    raw = json.loads(args.input.read_text(encoding="utf-8"))
    plot(raw.get("result", raw), args.out)
