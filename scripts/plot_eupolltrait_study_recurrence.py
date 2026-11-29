#!/usr/bin/env python3
"""Plot the paired study-level gains from the annual bee-size recurrence analysis."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator


def plot_study_recurrence(result, out):
    rows = [
        row for row in result["study_records"]
        if row["between_sites"] is not None and row["within_site"] is not None
    ]
    if not rows:
        raise ValueError("No validation study has both estimates.")
    gain = np.array([[r["between_sites"]["size_gain"], r["within_site"]["size_gain"]] for r in rows])
    if not np.isfinite(gain).all():
        raise ValueError("A matched estimate is nonfinite.")
    tolerance = result["tie_absolute_tolerance"]
    signs = np.where(np.abs(gain) <= tolerance, 0, np.sign(gain))
    levels = (("Both positive", 1, 1), ("Between +, within −", 1, -1),
              ("Between −, within +", -1, 1), ("Both negative", -1, -1))
    ordered_counts = [
        (label, int(((signs[:, 0] == x) & (signs[:, 1] == y)).sum()))
        for label, x, y in levels
    ]
    ties = int((signs == 0).any(axis=1).sum())
    reported = result["matched_studies"]
    names = {1: "positive", -1: "negative", 0: "tie"}
    for x in names:
        for y in names:
            n = int(((signs[:, 0] == x) & (signs[:, 1] == y)).sum())
            if n != reported["between_sign_by_within_sign"][names[x]][names[y]]:
                raise ValueError("Plotted signs differ from the archived sign table.")
    if len(rows) != reported["paired_units"]:
        raise ValueError("Plotted study count differs from the archived count.")
    if ties:
        ordered_counts.append(("Tied on either axis", ties))

    ink, muted, accent = "#172d35", "#465a61", "#125e66"
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9,
                         "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted,
                         "svg.fonttype": "none", "svg.hashsalt": "fd-bee-study-recurrence"}):
        fig = plt.figure(figsize=(6.65, 4.25), facecolor="white")
        fig.text(.065, .927, "Bee size similarity by study", fontsize=15, weight="bold")
        ax = fig.add_axes([.105, .258, .464, .585])
        low, high = min(0, gain.min()), max(0, gain.max())
        pad = .08 * (high - low) if high > low else .05
        limits = (low - pad, high + pad)
        ax.set(xlim=limits, ylim=limits, xlabel="Between-site gain (log₂ ITD)",
               ylabel="Within-site gain (log₂ ITD)", aspect="equal")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("bottom", "left"):
            ax.spines[side].set_color("#809197")
            ax.spines[side].set_linewidth(.6)
        ax.tick_params(length=3, width=.6, labelsize=8)
        ax.axhline(0, color="#536a71", lw=.8, ls=(0, (3, 2)), zorder=1)
        ax.axvline(0, color="#536a71", lw=.8, ls=(0, (3, 2)), zorder=1)
        ax.scatter(gain[:, 0], gain[:, 1], s=29, color=accent, alpha=.76,
                   edgecolors="white", linewidths=.5, zorder=2)

        table = fig.add_axes([.59, .255, .36, .572])
        table.axis("off")
        table.text(0, .91, "Direction of estimates", size=10, weight="bold")
        table.text(0, .79, f"{len(rows)} studies with both estimates", size=8.5, color=muted)
        for i, (label, count) in enumerate(ordered_counts):
            y = .57 - i * .115
            table.text(0, y, label, size=9)
            table.text(.97, y, str(count), ha="right", size=9, weight="bold")
        fig.text(.065, .09, "Gain is the randomized mean distance minus the observed mean distance.",
                 fontsize=8.4, color=muted)
        fig.text(.065, .048, "Positive values indicate closer bee sizes than expected. Each point is one study.",
                 fontsize=8.4, color=muted)
        out.parent.mkdir(parents=True, exist_ok=True)
        description = ". ".join(f"{label}: {count}" for label, count in ordered_counts)
        metadata = {"Title": "Bee size similarity by study",
                    "Description": f"Between-site and within-site gains in {len(rows)} matched studies. {description}.",
                    "Date": None} if out.suffix.lower() == ".svg" else None
        fig.savefig(out, dpi=220, metadata=metadata)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="Raw result JSON or archive with a result field")
    parser.add_argument("--out", required=True, type=Path, help="Output figure, e.g. study_recurrence.svg")
    args = parser.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    plot_study_recurrence(data.get("result", data), args.out)


if __name__ == "__main__":
    main()
