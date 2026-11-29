#!/usr/bin/env python3
"""Illustrate reciprocal plant matching and plot its annual validation estimates."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator


def plot(result, out):
    annual = result["validation_annual"]
    panels = (
        ("All plant pairs", annual["all_plants"]),
        ("Different genera", annual["different_focal_genera"]),
        ("Same genus", annual["congeneric_focal_plants"]),
    )
    ink, accent, border = "#20343b", "#12606a", "#80949a"
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9,
                         "text.color": ink, "xtick.color": ink, "axes.labelcolor": ink,
                         "svg.fonttype": "none", "svg.hashsalt": "fd-bee-plant-identity"}):
        fig = plt.figure(figsize=(8.65, 2.72), facecolor="white")
        fig.text(.02, .925, "A   Pair bee visitors across sites", weight="bold", fontsize=10.5)
        fig.text(.36, .925, "B   How much closer in size are same-plant visitors?", weight="bold", fontsize=10.5)

        matrix = fig.add_axes([.02, .17, .305, .62])
        matrix.axis("off")
        matrix.set(xlim=(0, 1), ylim=(0, 1))
        x0, y0, width, height = .29, .04, .34, .31
        matrix.text(x0 + width, .95, "Site 2", ha="center", weight="bold")
        matrix.text(.04, y0 + height, "Site 1", rotation=90, va="center", ha="center", weight="bold")
        for j, name in enumerate(("Plant A", "Plant B")):
            matrix.text(x0 + (j+.5)*width, .74, name, ha="center", va="center")
        for i, name in enumerate(("Plant A", "Plant B")):
            y = y0 + (1-i)*height
            matrix.text(x0-.025, y+.5*height, name, ha="right", va="center")
            for j in range(2):
                match = i == j
                x = x0 + j*width
                matrix.add_patch(Rectangle((x, y), width, height, linewidth=.8,
                                           facecolor="#e0eff0" if match else "#f5f3ed", edgecolor=border))
                matrix.text(x+.5*width, y+.5*height, "Same" if match else "Swapped",
                            ha="center", va="center", color=accent if match else ink,
                            weight="bold" if match else "normal")

        label = fig.add_axes([.36, .23, .145, .55])
        axes = fig.add_axes([.512, .23, .295, .55])
        values = fig.add_axes([.823, .23, .17, .55])
        for ax in (label, axes, values):
            ax.set_ylim(-.55, 2.7)
        label.axis("off")
        values.axis("off")
        values.text(0, 2.58, "% [95% interval]", weight="bold", fontsize=8.2)
        all_limits = [0.]
        for i, (name, panel) in enumerate(panels):
            y = 2 - i
            label.text(0, y, name, va="center", weight="bold" if i == 0 else "normal")
            point = panel["estimate"]["percent"]
            ci = panel["component_bootstrap"]["percent_ci95"]
            if point is None or ci is None:
                values.text(0, y, "Not estimable", va="center")
                continue
            lo, hi = ci
            if not np.isfinite([point, lo, hi]).all() or lo > hi:
                raise ValueError(f"Invalid interval for {name}")
            all_limits.extend((point, lo, hi))
            axes.plot([lo, hi], [y, y], color=accent, lw=1.7, zorder=2)
            axes.plot([lo, hi], [y, y], "|", color=accent, ms=7, zorder=2)
            axes.plot(point, y, "o", mfc=accent if i == 0 else "white", mec=accent,
                      mew=1.5, ms=6, zorder=3)
            numbers = f"{point:.1f} [{lo:.1f}, {hi:.1f}]".replace("-", "−")
            values.text(0, y, numbers, va="center", fontsize=8.8)
        low, high = min(all_limits), max(all_limits)
        padding = max(1., .08*(high-low))
        axes.set_xlim(low-padding, high+padding)
        axes.xaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
        axes.set_yticks([])
        for spine in ("left", "top", "right"):
            axes.spines[spine].set_visible(False)
        axes.spines["bottom"].set_color(border)
        axes.tick_params(axis="x", length=3, width=.65, labelsize=8)
        axes.axvline(0, color=border, linestyle="--", lw=.9, zorder=1)
        axes.set_xlabel("Reduction relative to swapped pairing (%)", fontsize=8.5)
        out.parent.mkdir(parents=True, exist_ok=True)
        metadata = {"Title": "Reciprocal plant matching across two sites",
                    "Description": "Matched and exchanged plant identities, with group-bootstrap intervals for the percent reduction in visitor size distance.", "Date": None}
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
