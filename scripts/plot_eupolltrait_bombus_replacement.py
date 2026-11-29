#!/usr/bin/env python3
"""Plot visitor size and candidate-size matching on plants with discordant Bombus records."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np


COHORTS = (("validation", "Annual validation"), ("validation_same_month", "Same-month validation"),
           ("discovery", "Annual discovery"))
TEAL = "#14656b"
RUST = "#824b3a"
INK = "#23383e"
MUTED = "#536970"


def interval(result, cohort, sample, field, percent=False):
    entry = result[cohort][sample]["metrics"][field]
    if entry["estimate"] is None or entry["ci95"] is None:
        return None
    points = np.array([entry["estimate"], *entry["ci95"]], dtype=float)
    if points.shape != (3,) or not np.isfinite(points).all() or points[1] > points[2]:
        raise ValueError(f"Invalid interval for {cohort}/{sample}/{field}")
    return 100 * np.expm1(np.log(2) * points) if percent else points


def forest(ax, rows, color, marker, shift=0.):
    for position, row in enumerate(rows):
        if row is None:
            continue
        point, lower, upper = row
        y = 2 - position + shift
        ax.plot([lower, upper], [y, y], color=color, lw=1.65, zorder=2)
        ax.plot([lower, upper], [y, y], "|", color=color, ms=5.2, mew=1.05)
        ax.plot(point, y, marker, color=color, mec=color, mfc=color if marker=="o" else "white",
                ms=5.6, mew=1.35, zorder=3)


def format_axis(ax, rows):
    values = [0.] + [v for r in rows if r is not None for v in r]
    lower, upper = min(values), max(values)
    pad = (upper - lower) * .11 if upper > lower else .1
    ax.set_xlim(lower - pad, upper + pad)
    ax.set_ylim(-.54, 2.55)
    for y in [.5, 1.5]:
        ax.axhline(y, color="#e5eaea", lw=.65, zorder=0)
    ax.axvline(0, color="#7d9398", lw=.9, ls=(0,(3,2)), zorder=0)
    ax.set_yticks([])
    ax.xaxis.set_major_locator(MaxNLocator(6, steps=[1,2,2.5,5,10]))
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color("#85989d")
    ax.tick_params(axis="x", length=3, width=.65, labelsize=8.8, colors=INK)


def plot(result, out):
    change = [interval(result,k,"primary","offset",True) for k,_ in COHORTS]
    distance = [interval(result,k,"primary","distance_gain") for k,_ in COHORTS]
    two = [interval(result,k,"two_other_bees_each","distance_gain") for k,_ in COHORTS]
    with plt.rc_context({"font.family":"DejaVu Sans","font.size":9.4,"text.color":INK,
                         "axes.labelcolor":INK,"svg.fonttype":"none","svg.hashsalt":"fd-bombus-replacement"}):
        fig = plt.figure(figsize=(10.45,3.8), facecolor="white")
        a = fig.add_axes([.185,.32,.325,.465])
        b = fig.add_axes([.625,.32,.335,.465])
        format_axis(a, change)
        format_axis(b, distance + two)
        for i,(_, label) in enumerate(COHORTS):
            a.text(-.075, 2-i, label, transform=a.get_yaxis_transform(), ha="right", va="center", size=9.2)
        forest(a, change, TEAL, "o")
        forest(b, distance, TEAL, "o", .115)
        forest(b, two, RUST, "D", -.115)
        fig.text(.185,.89,"A   Size of other bee visitors",weight="bold",size=11.7)
        fig.text(.625,.89,"B   Closest size match to bumblebees",weight="bold",size=11.7)
        a.set_xlabel("Difference in geometric mean ITD (%)", labelpad=6)
        b.set_xlabel("Gain in size match (absolute log₂ ITD units)", labelpad=6)
        handles = [Line2D([],[],ls="none",marker="o",mfc=TEAL,mec=TEAL,ms=6),
                   Line2D([],[],ls="none",marker="D",mfc="white",mec=RUST,mew=1.3,ms=5.3)]
        fig.legend(handles, ["All eligible comparisons","≥2 other bee species per site"],
                   loc="upper left",bbox_to_anchor=(.622,.867),ncol=2,frameon=False,fontsize=8.3,
                   handlelength=.8,columnspacing=1.,handletextpad=.35,borderpad=0)
        fig.text(.025,.115,"Positive values indicate larger other visitors (A) or a closer body-size match to recorded bumblebees (B) at the site without a focal bumblebee record.",size=8.45,color=MUTED)
        fig.text(.025,.052,"ITD = intertegular distance. Intervals are 95% survey-group bootstrap intervals. Panel B equalizes the candidate species count within each site pair.",size=8.45,color=MUTED)
        out.parent.mkdir(parents=True,exist_ok=True)
        meta = {"Title":"Visitor size and candidate matching across focal bumblebee records",
                "Description":"Paired sites with the same plant are compared by mean non-bumblebee size and by the gain in nearest size match to recorded bumblebees.","Date":None}
        fig.savefig(out,dpi=165,metadata=meta if out.suffix.lower()==".svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    data = json.loads(args.input.read_text(encoding="utf-8"))
    plot(data.get("result",data),args.out)
