#!/usr/bin/env python3
"""Plot full and disjoint-site associations using the archived estimates and intervals."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(result, out):
    panels = [
        ("Absolute gain", result["statistics"]),
        ("Proportional gain", result["proportional_scale_sensitivity"]["statistics"]),
    ]
    ink, accent = "#20343b", "#12606a"
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink,
                         "svg.fonttype": "none", "svg.hashsalt": "fd-bee-magnitude"}):
        fig = plt.figure(figsize=(6.75, 2.82), facecolor="white")
        grid = fig.add_gridspec(1, 3, width_ratios=[1.49, 2.95, 1.91],
                                left=.037, right=.98, bottom=.24, top=.96, wspace=.09)
        left, axis, right = [fig.add_subplot(grid[0, i]) for i in range(3)]
        for pane in (left, axis, right):
            pane.set_ylim(-.50, 4.15)
        left.axis("off")
        right.axis("off")
        axis.set_xlim(-1, 1)
        axis.set_xticks([-1, -.5, 0, .5, 1], labels=["−1", "−0.5", "0", "0.5", "1"])
        axis.set_xlabel("Spearman rank correlation (ρ)", color=ink)
        axis.set_yticks([])
        for side in ("top", "left", "right"):
            axis.spines[side].set_visible(False)
        axis.spines["bottom"].set_color("#829096")
        axis.tick_params(axis="x", labelsize=8, colors=ink, width=.7, length=3)
        axis.plot([0, 0], [-.1, 3.45], "--", color="#718288", lw=.8, zorder=1)
        right.text(.03, 3.95, "ρ [95% interval]", fontsize=9.5, weight="bold", va="center")

        for i, (label, section) in enumerate(panels):
            header_y = 3.95 - 2.28*i
            left.text(0, header_y, label, fontsize=10.5, weight="bold", va="center")
            for j, (sample, key, field, marker) in enumerate([
                ("All eligible sites", "full", "rho", "o"),
                ("Disjoint sites", "disjoint", "mean_rho", "D"),
            ]):
                position = header_y - .77 - .72*j
                left.text(.07, position, sample, va="center", fontsize=9)
                estimate = section[key][field]
                ci = section[key]["bootstrap"]["ci95"]
                if estimate is None or ci is None:
                    right.text(.03, position, "Not estimable", va="center", fontsize=9)
                    continue
                low, high = ci
                if (not np.isfinite([estimate, low, high]).all() or not -1 <= estimate <= 1
                        or not -1 <= low <= high <= 1):
                    raise ValueError(f"Invalid rank correlation or interval for {label}, {sample}")
                axis.plot([low, high], [position, position], color=accent, lw=1.5, solid_capstyle="butt")
                axis.plot([low, high], [position, position], linestyle="none", marker="|",
                          color=accent, markersize=5, markeredgewidth=1.05)
                axis.plot(estimate, position, marker=marker, ms=6.1, mfc=accent if j == 0 else "white",
                          mec=accent, mew=1.4, linestyle="none", zorder=3)
                text = f"{estimate:.3f} [{low:.3f}, {high:.3f}]".replace("-", "−")
                right.text(.03, position, text, va="center", fontsize=9)
        out.parent.mkdir(parents=True, exist_ok=True)
        meta = {"Title": "Correlations of bee size similarity within and between sites",
                "Description": "Survey-level Spearman correlations with group-bootstrap percentile intervals. "
                               "Filled circles show estimates for all eligible sites. Open diamonds show "
                               "mean correlations over disjoint-site orientations.", "Date": None}
        fig.savefig(out, dpi=220, metadata=meta if out.suffix.lower() == ".svg" else None)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    raw = json.loads(args.input.read_text(encoding="utf-8"))
    plot(raw.get("result", raw), args.out)


if __name__ == "__main__":
    main()
