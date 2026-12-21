"""Render the primary-window chain-context and spring-operation contrasts.

Run from any directory with Matplotlib installed. For the render-time quality
gate, put audit_panel_alignment.py on PYTHONPATH or next to this script.
Tables are read from ../tables; exports and QA use package-relative paths.
"""
from __future__ import annotations

import csv
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from audit_panel_alignment import require_matplotlib_panel_alignment


ROOT = Path(__file__).resolve().parents[1]
QA = ROOT / "figure_source"
OUT = ROOT / "figures"
BASE = "figureS4_chain_scope"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 7.7, "axes.titlesize": 8.2, "axes.labelsize": 7.6,
    "xtick.labelsize": 7.0, "ytick.labelsize": 7.0,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.65, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.unicode_minus": True, "pdf.fonttype": 42, "svg.fonttype": "none",
    "svg.hashsalt": "FigureS4ChainScope", "legend.frameon": False,
})
INK, BLUE, OCHRE, GRID, MUTED = "#19282E", "#397287", "#A44519", "#A9B4B8", "#4E6067"


def read_inputs():
    with (ROOT / "tables/chain_context_contrasts_unified.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 68 and Counter(r["model"] for r in rows) == {"M3": 34, "M2": 34}
    uniq = {(r["model"], r["condition"], r["one_three"], r["adjacent"]) for r in rows}
    assert len(uniq) == len(rows)
    for r in rows:
        r["x"], r["y"] = float(r["d_main"]), float(r["O_main"])
        assert math.isfinite(r["x"]) and math.isfinite(r["y"])
        assert r["x"] * r["y"] != 0
        r["exception"] = r["x"] * r["y"] > 0
        assert r["exception"] == (r["closer_shares_more_main"] == "False")
    exc = [r for r in rows if r["exception"]]
    assert len(exc) == 8 and all(r["model"] == "M2" and r["family"] == "KFF"
                                 and r["context"] in {"penta", "hepta"} for r in exc)

    with (ROOT / "tables/spring0_pair_effects.json").open() as fh:
        primary = json.load(fh)["tables"]["primary"]
    b_data = {}
    expected = {"d_nm": (-.04488, .10196), "O": (.05152, -.04316),
                "R100": (-.03446, -.04492)}
    for measure, check in expected.items():
        values = []
        src = primary[measure]
        assert src["cross_sequence_3x3_not_nine_independent_replicates"]
        for i, arm in enumerate(["A", "SPRING0"]):
            one = src["members"]["SWKWS"][arm]["values"]
            other = src["members"]["SKWWS"][arm]["values"]
            assert len(one) == len(other) == 3
            diffs = [a - b for a in one for b in other]
            center, low, high = mean(one) - mean(other), min(diffs), max(diffs)
            archive = src["SWKWS_minus_SKWWS"][arm]
            assert archive["status"] == "DESCRIPTIVE_RAW_RANGE_NOT_CI"
            for got, key in zip((center, low, high), ("mean", "min", "max")):
                assert math.isclose(got, archive[key], rel_tol=0, abs_tol=1e-10)
            assert round(center, 5) == check[i]
            values.append((center, low, high))
        b_data[measure] = values
    return rows, exc, b_data


def axis_style(ax):
    for spine in ax.spines.values():
        spine.set_color(MUTED)
    ax.tick_params(length=3, pad=3, color=MUTED, labelcolor=INK)
    ax.set_axisbelow(True)
    ax.axhline(0, color=GRID, lw=0.72, linestyle=(0, (3, 2)), zorder=0)


def draw():
    rows, exc, b_data = read_inputs()
    # The equal-span plots in both rows share edges and widths. The right-hand
    # detail is a display of the eight exceptions, not another population.
    fig = plt.figure(figsize=(7.2, 5.4), facecolor="white")
    grid = fig.add_gridspec(2, 3, left=.11, right=.979, bottom=.122, top=.842,
                           wspace=.37, hspace=.98, height_ratios=[1.22, .91])
    aa = [fig.add_subplot(grid[0, i]) for i in range(3)]
    bb = [fig.add_subplot(grid[1, i]) for i in range(3)]
    for ax in aa + bb:
        axis_style(ax)

    def band(y, letter, head, sub):
        fig.text(.023, y, letter, fontsize=12, weight="bold", color=INK, va="top")
        fig.text(.063, y, head, fontsize=10.2, weight="bold", color=INK, va="top")
        fig.text(.063, y-.043, sub, fontsize=7.7, color=MUTED, va="top")

    band(.985, "A", "Does the closer isomer share more of its partners?",
         "Each point is one primary-window contrast: the 1,3 arrangement minus an adjacent arrangement.")
    band(.468, "B", "Which orders change when backbone springs are switched off?",
         "SWKWS minus SKWWS in 600-peptide Martini 2.1 boxes. Zero denotes no difference between the isomers.")

    for ax, model, title in zip(aa[:2], ("M3", "M2"),
                                ("Adapted Martini 3", "Martini 2.1")):
        same = [r for r in rows if r["model"] == model and not r["exception"]]
        ax.scatter([r["x"] for r in same], [r["y"] for r in same],
                   s=15, facecolor="none", edgecolor=BLUE, linewidth=.85, zorder=2)
        if model == "M2":
            ax.scatter([r["x"] for r in exc], [r["y"] for r in exc],
                       s=20, marker="^", facecolor=OCHRE, edgecolor="white",
                       linewidth=.38, zorder=3)
        ax.axvline(0, color=GRID, lw=.72, linestyle=(0, (3, 2)), zorder=0)
        ax.set(xlim=(-.62, .31), ylim=(-.16, .41),
               xticks=[-.6, -.3, 0, .3], yticks=[-.1, 0, .1, .2, .3, .4])
        ax.set_title(title + "  |  " + str(len(same)) + "/34", loc="left", pad=6,
                     color=INK, weight="bold")
    aa[0].set_ylabel("Shared-partner fraction contrast")
    zoom = aa[2]
    zoom.scatter([r["x"] for r in exc], [r["y"] for r in exc],
                 s=24, marker="^", facecolor=OCHRE, edgecolor="white", linewidth=.4, zorder=2)
    zoom.set(xlim=(.078, .110), ylim=(0, .030), xticks=[.08, .09, .10, .11],
             yticks=[0, .01, .02, .03])
    zoom.set_title("Eight KFF exceptions  |  detail", loc="left", pad=6, color=OCHRE, weight="bold")
    for ax in aa:
        ax.set_xlabel("Site separation contrast (nm)", labelpad=4)

    metrics = [
        ("d_nm", "Site separation (nm)", 1, (-.088, .134), [-.05, 0, .05, .10]),
        ("O", "Shared-partner fraction (pp)", 100, (-8.4, 8.4), [-6, 0, 6]),
        ("R100", "100 ns partner retention (pp)", 100, (-8.4, 8.4), [-6, 0, 6]),
    ]
    for ax, (metric, title, unit_scale, lims, ticks) in zip(bb, metrics):
        values = b_data[metric]
        ax.set(xlim=(-.54, 1.54), xticks=[0, 1], xticklabels=["Retained", "Zero"],
               ylim=lims, yticks=ticks)
        ax.tick_params(axis="x", length=0, pad=5)
        ax.set_title(title, loc="left", pad=6, color=INK, weight="bold")
        for i, (mid, low, high) in enumerate(values):
            mid, low, high = [x * unit_scale for x in (mid, low, high)]
            ax.errorbar(i, mid, yerr=[[mid-low], [high-mid]], fmt="o", markersize=5,
                        markerfacecolor=BLUE if i else "white", markeredgecolor=BLUE,
                        markeredgewidth=1.1, ecolor=BLUE, elinewidth=1.2,
                        capsize=3, capthick=1.1, zorder=3)
    bb[0].set_ylabel("Isomer contrast")
    fig.text(.063, .041, "Dots: differences of means. Bars: full 3 × 3 cross-start range, not confidence intervals.  pp: percentage points.",
             fontsize=7.7, color=MUTED, va="center")
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, json_out=QA / (BASE + ".alignment.json"),
                                       tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    fig.savefig(OUT / (BASE + ".svg"))
    fig.savefig(OUT / (BASE + ".pdf"))
    fig.savefig(OUT / (BASE + ".png"), dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    draw()
