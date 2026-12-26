"""Draw Figure S9 from s9.data.json."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation
import numpy as np
from scipy.stats import t
from audit_panel_alignment import require_matplotlib_panel_alignment

OUT = Path(__file__).resolve().parent
ART=OUT.parents[1]/"figures"
MODELS = ("AA-C", "AA-F")
CONDITIONS = ("Unrestrained", "Separated", "Near")
BLUE, ORANGE = "#0072ad", "#b34e11"
INK, MUTED, LIGHT = "#203347", "#516476", "#d7e0e7"


def heading(ax, letter, title, color):
    def offset(x):
        return ax.transAxes + ScaledTranslation(x / 72, 5 / 72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, letter, weight="bold", fontsize=10.5, transform=offset(0), va="baseline")



def plot(starts, values, responses, gaps):
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.6,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
        "axes.edgecolor": MUTED, "axes.linewidth": .65, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "text.color": INK,
        "figure.facecolor": "white", "savefig.facecolor": "white",
        "svg.fonttype": "none", "pdf.fonttype": 42, "svg.hashsalt": "S9",
        "legend.frameon": False, "axes.unicode_minus": True,
    })
    fig, axes = plt.subplots(1, 3, figsize=(178/25.4, 59/25.4))
    fig.subplots_adjust(left=.065, right=.983, top=.793, bottom=.19, wspace=.135)
    handles = [
        Line2D([], [], marker="D", markersize=4.1, color=MUTED, ls="none", label="Unrestrained reference"),
        Line2D([], [], marker="o", markersize=5.4, color=INK, mfc="white", mew=1.2, ls="none", label="Separated"),
        Line2D([], [], marker="o", markersize=5.4, color=INK, ls="none", label="Near"),
    ]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.225, .937), ncol=3,
               columnspacing=1.45, handlelength=1, handletextpad=.5, borderaxespad=0, borderpad=0, fontsize=8)
    for i, ax in enumerate(axes):
        ax.set(xlim=(-17.6, 20), ylim=(-.56, 5.72))
        ticks = [-15, -10, -5, 0, 5, 10, 15, 20]
        ax.set_xticks(ticks, [str(x).replace("-", "−") for x in ticks])
        ax.tick_params(axis="x", length=2.4, width=.65, pad=2.5)
        ax.tick_params(axis="y", length=0, pad=3.5)
        ax.axvline(0, color="#708293", lw=.9, ls=(0, (3, 2)), zorder=1)
        ax.set_xlabel(["AA-C: 100 × Δ′ (pp)", "AA-F: 100 × Δ′ (pp)", "AA-F − AA-C (pp)"][i], labelpad=2.7)
    for i, (machine, color) in enumerate(zip(MODELS, (BLUE, ORANGE))):
        ax = axes[i]
        heading(ax, "ab"[i], machine, color)
        parent, sep, near = values[machine]
        y = np.arange(5, -1, -1)
        ax.set_yticks(y, starts if i == 0 else [""] * 6)
        for row in (.5, 1.5, 2.5, 3.5, 4.5):
            ax.axhline(row + .07, color=LIGHT, lw=.5, zorder=0)
        ax.hlines(y, near, sep, color=color, lw=1.1, zorder=2)
        ax.plot(sep, y, ls="none", marker="o", ms=5.6, mfc="white", mec=color, mew=1.25, zorder=3)
        ax.plot(near, y, ls="none", marker="o", ms=5.6, mfc=color, mec=color, mew=.6, zorder=3)
        ax.plot(parent, y + .33, ls="none", marker="D", ms=4.1, mfc=MUTED, mec=MUTED, mew=.5, zorder=4)
    ax = axes[2]
    heading(ax, "c", "AA-F − AA-C", INK)
    ax.set_yticks([])
    for row in (1.6, 3.6):
        ax.axhline(row, color=LIGHT, lw=.5, zorder=0)
    for y, name in zip((4.6, 2.6, .6), CONDITIONS):
        v, lo, hi = gaps[name]
        ax.text(-17.3, y, name, fontsize=8, va="center")
        ax.errorbar(v, y, xerr=[[v - lo], [hi - v]], fmt="s", color=INK, ms=5.1,
                    lw=1.35, capsize=3.2, capthick=1.1, zorder=3)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, json_out=OUT / "s9.alignment.json",
        overlay_svg=OUT / "s9.alignment.svg", tolerance_pt=1.5, gutter_tolerance_pt=1.5,
        require_panel_labels=True, strict=True)
    fig.savefig(ART / "figureS9.pdf", metadata={"CreationDate": None})
    fig.savefig(ART / "figureS9.svg", metadata={"Date": None})
    fig.savefig(ART / "figureS9.png", dpi=600)
    plt.close(fig)



data=json.loads((OUT/"s9.data.json").read_text())
plot(data["starts"],data["values"],data["near_minus_separated_paired_95"],data["AA-F_minus_AA-C_Welch_95"])
