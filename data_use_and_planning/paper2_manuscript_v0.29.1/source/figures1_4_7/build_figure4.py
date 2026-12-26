#!/usr/bin/env python3
"""Draw Figure 4."""
import csv
import json
import statistics as st
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from trial_panel import draw as draw_probe
from audit_panel_alignment import require_matplotlib_panel_alignment
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ASSETS = HERE / "pymol_assets"
QA = ROOT / "qa/fig4"
QA.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "figures"

INK, MID, RULE, GRID = "#22303C", "#506174", "#C9D1D8", "#E1E7EC"
BLUE, ORANGE, TEAL, BLK_RED, AMBER = "#205A80", "#B75225", "#188F6C", "#C74724", "#CC8224"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 318.0

font_manager.findfont("Arial", fallback_to_default=False)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8.0,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "axes.edgecolor": MID,
    "axes.linewidth": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": False,
    "xtick.labelsize": 7.8,
    "xtick.color": INK,
    "xtick.major.size": 2.3,
    "xtick.major.width": 0.6,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "svg.hashsalt": "fig4-v0296",
    "text.color": INK,
    "savefig.facecolor": "white",
})


def load_tsv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def prep_data():
    site = {
        (r["arm"], int(r["start"])): r
        for r in load_tsv(ROOT / "assets/data/recount_three_cutoffs.tsv")
        if r["beads"] == "adapted" and r["seq"] == "WFD" and float(r["cutoff_nm"]) == 0.60 and r["arm"] in ("F25", "F5", "N25", "N5")
    }
    assert len(site) == 24
    raw = [x for x in load_tsv(ROOT / "source/arms.tsv") if x["probe"] == "WFD" and x["window"] == "all" and float(x["cut_nm"]) == 0.4]
    paths = {(x["arm"][-1] + x["arm"][4:-2], int(x["arm"][1])): x for x in raw}
    assert set(paths) == set(site)

    vals = []
    for name, lo_arm, hi_arm in [("RF", "F25", "F5"), ("RN", "N25", "N5"), ("D25", "F25", "N25"), ("D5", "F5", "N5")]:
        for i in range(1, 7):
            r = {"contrast": name, "packing": i}
            for var in ("I", "U", "G"):
                r[var] = (float(site[hi_arm, i][var]) - float(site[lo_arm, i][var])) * (100.0 if var == "G" else 1.0)
            for var in ("S", "A"):
                r[var] = float(paths[hi_arm, i][var]) - float(paths[lo_arm, i][var])
            vals.append(r)

    return vals


def pt_ax(fig, left, top, w, h, visible=False):
    ax = fig.add_axes([left / W_PT, 1.0 - (top + h) / H_PT, w / W_PT, h / H_PT])
    if not visible:
        ax.set_axis_off()
    return ax


def main():
    vals = prep_data()
    meta4a = json.loads((ASSETS / "fig4a_rays.json").read_text())
    assert meta4a["frame_tot_self_open"] == 38185 and meta4a["frame_tot_all_open"] == 972
    assert meta4a["n_self_open"] == 66 and meta4a["n_all_open"] == 3 and meta4a["n_neighbor_blocked"] == 63

    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0), dpi=300)

    def ftext(x, y, s, **kw):
        kw.setdefault("va", "baseline")
        return fig.text(x / W_PT, 1.0 - y / H_PT, s, **kw)

    def frule(x1, y, x2, col=RULE, lw=0.7):
        fig.add_artist(Line2D([x1 / W_PT, x2 / W_PT], [1.0 - y / H_PT] * 2, color=col, lw=lw))

    top = draw_probe(fig, ftext, pt_ax, meta4a)
    frule(4, 126, W_PT - 4)
    y_top, h_ax = 148.0, 139.0
    ax_b, ax_c, ax_d = [pt_ax(fig, x, y_top, 126, h_ax, visible=True)
                         for x in (74, 221, 368)]
    configs = [
        (ax_b, "b", 60, (-1.08, 1.08), [-1, -0.5, 0, 0.5, 1], "Δ Partners per peptide",
         [(0.09, "Distinct, U", "o", BLUE), (0.59, "Shared, I", "s", ORANGE)]),
        (ax_c, "c", 207, (-1.18, 0.56), [-1, -0.5, 0, 0.5], "Δ Open paths (pp)",
         [(0.06, "Target only", "o", BLUE), (0.56, "All peptides", "s", ORANGE)]),
        (ax_d, "d", 354, (-35, 22), [-30, -15, 0, 15], "Δ Largest-cluster fraction (pp)", []),
    ]
    for ax, code, tx, xlim, ticks, xlabel, leg in configs:
        ax.set(xlim=xlim, ylim=(-0.55, 3.55), xticks=ticks, yticks=[])
        ax.grid(axis="x", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.axvline(0, ls=(0, (3, 2)), color=MID, lw=0.8)
        ax.axhline(1.5, color=MID, lw=0.65)
        ax.set_xlabel(xlabel, labelpad=4, fontsize=8.4, color=INK)
        ax.annotate(code, (0, 1), xycoords='axes fraction',
                    xytext=(tx - ax.get_position().x0*W_PT, 6), textcoords='offset points',
                    weight="bold", fontsize=11.0)
        for xf, lbl, sym, col in leg:
            ax.plot(xf, 1.065, marker=sym, ms=4.3, color=col, transform=ax.transAxes, clip_on=False)
            ax.text(xf + 0.061, 1.065, lbl, transform=ax.transAxes, va="center", fontsize=8.1, color=INK, clip_on=False)

    for cname, y in [("RF", 3), ("RN", 2), ("D25", 1), ("D5", 0)]:
        sub = [r for r in vals if r["contrast"] == cname]
        assert len(sub) == 6
        for ax, vars_list in [(ax_b, ["U", "I"]), (ax_c, ["S", "A"]), (ax_d, ["G"])]:
            for j, vname in enumerate(vars_list):
                xs_v = [r[vname] for r in sub]
                m = st.mean(xs_v)
                lo, hi = min(xs_v), max(xs_v)
                assert ax.get_xlim()[0] < lo <= m <= hi < ax.get_xlim()[1]
                yy = y + (0.16 if j == 0 else -0.16) if vname != "G" else y
                col = [BLUE, ORANGE][j] if vname != "G" else INK
                sym = ["o", "s"][j] if vname != "G" else "D"
                ax.errorbar([m], [yy], xerr=[[m - lo], [hi - m]], fmt=sym, ms=4.4, color=col,
                            capsize=2.4, elinewidth=1.1, zorder=5)

    ax_b.set_yticks([3, 2, 1, 0])
    ax_b.set_yticklabels(["0.95 nm", "0.80 nm", "k = 25", "k = 5"], fontsize=7.9)
    ax_b.tick_params(axis="y", length=0, pad=4)

    for y_g, txt in [(2.5, "Weaker\ntorsion"), (0.5, "Shorter\nspacing")]:
        ax_b.text(-0.503, y_g, txt, rotation=90, rotation_mode="anchor", ha="center", va="center",
                  transform=ax_b.get_yaxis_transform(), fontsize=7.9, weight="bold", color=INK, linespacing=1.08)

    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, axes=top, panel_ids=['setup','alone','assembly'],
        row_groups=[['setup','alone','assembly']], strict=True, json_out=QA/'figure4a.alignment.json')
    require_matplotlib_panel_alignment(fig, axes=[ax_b,ax_c,ax_d], panel_ids=['b','c','d'],
        row_groups=[['b','c','d']], strict=True, require_panel_labels=True,
        json_out=QA/'figure4bcd.alignment.json')
    fig.savefig(OUT / "figure4.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUT / "figure4.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUT / "figure4.png", dpi=600)
    fig.savefig(QA / "figure4.preview.png", dpi=300)
    plt.close(fig)
    with Image.open(OUT / "figure4.png") as im:
        print(f"Figure 4 saved: {im.size} px, dpi={im.info.get('dpi')}")


if __name__ == "__main__":
    main()
