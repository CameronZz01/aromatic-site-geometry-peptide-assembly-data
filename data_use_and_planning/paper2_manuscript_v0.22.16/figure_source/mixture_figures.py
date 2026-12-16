#!/usr/bin/env python3
"""Render the two main mixture figures from packaged integer-count tables.

  python -B mixture_figures.py       # both, or --figure 3 / --figure 4
  python mixture_counts.py --help    # rebind the local tables to accepted inputs
"""
import argparse
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib import transforms

from audit_panel_alignment import require_matplotlib_panel_alignment
from mixture_counts import BINS, FORCEFIELDS, PAIRS, STARTS, interval, natural_points, paired_effects, read_local

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "figures"
INK, MUTED, GRID = "#203347", "#546778", "#dbe2e7"
STYLE = {"AA-C": ("#0072ad", "o"), "AA-F": ("#b34e11", "s")}
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.linewidth": 0.65, "xtick.major.width": .65, "xtick.major.size": 2.5,
    "ytick.major.size": 0, "axes.edgecolor": MUTED, "text.color": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "legend.frameon": False, "svg.fonttype": "none", "pdf.fonttype": 42,
    "savefig.facecolor": "white", "axes.unicode_minus": True,
})


def label(ax, code, title):
    shift = ax.transAxes + transforms.ScaledTranslation(0, 7/72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, code, transform=shift, va="bottom", fontweight="bold", fontsize=10)
    shift = ax.transAxes + transforms.ScaledTranslation(11/72, 7/72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, title, transform=shift, va="bottom", fontsize=8, fontweight="semibold")


def finish(fig, stem):
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, json_out=HERE / (stem + ".alignment.json"),
                                       tolerance_pt=1.5, gutter_tolerance_pt=1.5,
                                       require_panel_labels=True, strict=True)
    fig.savefig(OUT / (stem + ".pdf"), metadata={"CreationDate":None})
    fig.savefig(OUT / (stem + ".svg"), metadata={"Date":None})
    fig.savefig(OUT / (stem + ".png"), dpi=400)
    plt.close(fig)


def plot3(arms):
    effects = paired_effects(arms)
    fig, axes = plt.subplots(1, 4, figsize=(180/25.4, 74/25.4))
    fig.subplots_adjust(left=.147, right=.984, bottom=.235, top=.82, wspace=.18)
    groups = [(p,c) for p in PAIRS for c in FORCEFIELDS]
    levels = (3.3, 2.48, 1.27, .45)
    for ax, code, title, metric in zip(axes, "abcd",
            ("Biased side (X₂)", "Partner side (Y₂)", "Difference (X₂ − Y₂)", "Joint use (M)"),
            ("X2", "Y2", "X_minus_Y", "M")):
        label(ax, code, title)
        ax.set(xlim=(-14, 34), ylim=(0, 3.85), xticks=(-10,0,10,20,30), yticks=[])
        ax.axvline(0, color=MUTED, lw=.8, ls=(0,(2.4,2.4)), zorder=0)
        ax.axhline(1.89, color=GRID, lw=.75, zorder=0)
        for (pair,cfg), y in zip(groups, levels):
            v = [effects[pair,cfg,st][metric] for st in STARTS]
            mu, lo, hi = interval(v)
            col, marker = STYLE[cfg]
            # Fixed start order for the small vertical offsets, not sorted by outcome.
            for i, x in enumerate(v):
                ax.plot(x, y - .12 + (i-2.5)*.033, marker=marker, ms=3,
                        ls="none", mfc="white", mec=col, mew=.72)
            ax.errorbar(mu, y + .14, xerr=[[mu-lo],[hi-mu]], color=col, fmt=marker,
                        ms=4.1, elinewidth=1.25, capsize=2.0, capthick=.9, zorder=3)
            if ax is axes[0]:
                ax.text(-.065, y+.04, cfg, transform=ax.get_yaxis_transform(), ha="right", va="center",
                        fontsize=8, color=col)
                if cfg == "AA-C":
                    ax.text(-.065, y+.44, pair, transform=ax.get_yaxis_transform(),
                            ha="right", va="center", fontsize=8, fontweight="bold")
    fig.text(.564, .084, "Change in share of contacting unlike pair-times (percentage points)",
             ha="center", va="center", fontsize=8.5)
    finish(fig, "figure3_allocation")


def plot4(rows):
    data = natural_points(rows)
    fig, axes = plt.subplots(1, 3, figsize=(180/25.4, 80/25.4))
    fig.subplots_adjust(left=.162, right=.985, bottom=.20, top=.75, wspace=.205)
    ys = (3,2,1,0)
    for col, (ax, code, title) in enumerate(zip(axes, "abc", ("Contact population", "Strict WFD two-ring use",
                                                               "Strict WDF two-ring use"))):
        label(ax, code, title)
        ax.set_ylim(-.44,3.46)
        ax.set_yticks(ys, ["<0.60", "0.60–<0.70", "0.70–<0.95", "≥0.95"] if col == 0 else [])
        if col == 0:
            ax.set_ylabel("WFD ring distance (nm)", labelpad=8)
            ax.set_xlim(-2,100)
            ax.set_xticks((0,25,50,75,100))
            ax.set_xlabel("All contacts (%)", labelpad=6)
        else:
            ax.set_xlim(-1,36)
            ax.set_xticks((0,10,20,30))
            ax.set_xlabel("Contacts in bin (%)", labelpad=6)
        ax.tick_params(axis="y", pad=6)
        for y in (.5,1.5,2.5):
            ax.axhline(y, color=GRID, lw=.65, zorder=0)
        for b, y in zip(BINS,ys):
            for cfg, offset in zip(FORCEFIELDS,(.22,-.17)):
                color, marker = STYLE[cfg]
                v = [data[cfg,st,b][col] for st in STARTS]
                for i, x in enumerate(v):
                    ax.plot(x, y + offset - .075 + (i - 2.5)*.029, ls="none", marker=marker, ms=2.8,
                            mfc="white", mec=color, mew=.62)
                ax.plot(mean(v), y + offset + .075, marker=marker, ms=4.5, ls="none", mfc=color, mec=color)
    handles = [Line2D([], [], ls="none", marker=m, ms=4.5, color=c, label=cfg)
               for cfg,(c,m) in STYLE.items()]
    handles += [Line2D([], [], ls="none", marker="o", ms=3.3, mec=MUTED, mfc="white", label="Individual start"),
                Line2D([], [], ls="none", marker="o", ms=4.4, color=MUTED, label="Six-start mean")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.55,.994), ncols=4,
               fontsize=8, handletextpad=.4, columnspacing=1.45, handlelength=1.)
    finish(fig, "figure4_geometry")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", choices=(3,4), type=int)
    choice = parser.parse_args().figure
    arms, nat = read_local()
    if choice in (None,3):
        plot3(arms)
    if choice in (None,4):
        plot4(nat)


if __name__ == "__main__":
    main()
