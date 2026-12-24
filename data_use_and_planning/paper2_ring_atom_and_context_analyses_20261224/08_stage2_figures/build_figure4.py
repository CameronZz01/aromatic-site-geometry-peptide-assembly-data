#!/usr/bin/env python3
"""Stage 2.1: Build corrected Figure 4 (178 mm wide, Arial >= 7 pt, editable SVG/PDF + 600 dpi PNG).

Key Stage 2.1 scientific fixes:
  - Panel a uses the EXACT frozen 24-trajectory probe library & seed 261219 from probe.py:
    whole frame 38,185 -> 972; WFD mol #134 at 200.5 ns: 66/384 (17.2%) -> 3/384 (0.8%), 63 blocked.
  - Embeds a dedicated miniature rigid-probe inset in the clean center column between the two 3D views,
    showing one real rigid 12-bead WFD probe molecule, its highlighted anchor bead, and its straight
    1.05 -> 0.55 nm approach path so readers immediately understand what translates along each ray.
  - Panel c removes the grid-crossing baseline label and adds a clean dedicated right-hand 'Assembly base'
    column reporting exact before -> after path share and relative % for all 4 rows (zero grid crossing!).
"""
import csv
import json
import statistics as st
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
from PIL import Image

ENG = Path(__file__).resolve().parents[1]
V29 = ENG.parent / "paper2_manuscript_v0.29.1"
ASSETS = ENG / "08_stage2_figures/pymol_assets"
QA = ENG / "08_stage2_figures/qa"
QA.mkdir(parents=True, exist_ok=True)
OUT = V29 / "figures"

INK, MID, RULE, GRID = "#22303C", "#506174", "#C9D1D8", "#E1E7EC"
BLUE, ORANGE, TEAL, BLK_RED, AMBER = "#205A80", "#B75225", "#188F6C", "#C74724", "#CC8224"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 456.0                # 160.9 mm (adds generous bottom clearance between x-labels & footnote)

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
    "text.color": INK,
    "savefig.facecolor": "white",
})


def load_tsv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def trim_rgba(path: Path, pad: int = 12):
    im = Image.open(path).convert("RGBA")
    arr = np.asarray(im)
    ys, xs = np.nonzero(arr[:, :, 3] > 10)
    y0, y1 = max(0, int(ys.min()) - pad), min(arr.shape[0], int(ys.max()) + pad)
    x0, x1 = max(0, int(xs.min()) - pad), min(arr.shape[1], int(xs.max()) + pad)
    return im.crop((x0, y0, x1, y1))


def prep_data():
    site = {
        (r["arm"], int(r["start"])): r
        for r in load_tsv(V29 / "assets/data/recount_three_cutoffs.tsv")
        if r["beads"] == "adapted" and r["seq"] == "WFD" and float(r["cutoff_nm"]) == 0.60 and r["arm"] in ("F25", "F5", "N25", "N5")
    }
    assert len(site) == 24
    raw = [x for x in load_tsv(V29 / "source/arms.tsv") if x["probe"] == "WFD" and x["window"] == "all" and float(x["cut_nm"]) == 0.4]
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

    lv = {
        (r["k"], r["band"]): r
        for r in load_tsv(ENG.parent / "paper2_P0P1_WFD_20261219/access/levels.tsv")
        if r["probe"] == "WFD" and r["cut_nm"] == "0.4" and r["window"] == "all"
    }
    return vals, lv


def pt_ax(fig, left, top, w, h, visible=False):
    ax = fig.add_axes([left / W_PT, 1.0 - (top + h) / H_PT, w / W_PT, h / H_PT])
    if not visible:
        ax.set_axis_off()
    return ax


def main():
    vals, lv = prep_data()
    meta4a = json.loads((ASSETS / "fig4a_rays.json").read_text())
    assert meta4a["frame_tot_self_open"] == 38185 and meta4a["frame_tot_all_open"] == 972
    assert meta4a["n_self_open"] == 66 and meta4a["n_all_open"] == 3 and meta4a["n_neighbor_blocked"] == 63

    im_iso = Image.open(ASSETS / "fig4a_isolated.png").convert("RGBA")
    im_asm = Image.open(ASSETS / "fig4a_assembled.png").convert("RGBA")
    im_inset = trim_rgba(ASSETS / "fig4a_probe_inset.png", pad=10)

    # Shared tight crop across BOTH 3D views so scale & target position stay 100% identical
    a1, a2 = np.asarray(im_iso)[:, :, 3] > 10, np.asarray(im_asm)[:, :, 3] > 10
    union_m = a1 | a2
    ys, xs = np.nonzero(union_m)
    pad = 22
    y0, y1 = max(0, int(ys.min()) - pad), min(a1.shape[0], int(ys.max()) + pad)
    x0, x1 = max(0, int(xs.min()) - pad), min(a1.shape[1], int(xs.max()) + pad)
    im_iso = im_iso.crop((x0, y0, x1, y1))
    im_asm = im_asm.crop((x0, y0, x1, y1))

    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0), dpi=300)

    def ftext(x, y, s, **kw):
        kw.setdefault("va", "baseline")
        return fig.text(x / W_PT, 1.0 - y / H_PT, s, **kw)

    def frule(x1, y, x2, col=RULE, lw=0.7):
        fig.add_artist(Line2D([x1 / W_PT, x2 / W_PT], [1.0 - y / H_PT] * 2, color=col, lw=lw))

    # --- Panel a: Frozen 3D rigid-probe illustration + Center Rigid Probe Inset ---
    ftext(4, 15, "a", weight="bold", fontsize=11.0)
    ftext(17, 15, "Frozen WFD conformation: isolated vs assembled rigid-probe access", weight="bold", fontsize=9.0)
    ftext(499, 15, r"0.80 nm, $k$ = 5 kJ mol$^{-1}$ (200.5 ns)", ha="right", fontsize=7.6, color=MID)

    # Two matched 3D cards (Left: 6..198, Right: 306..498; Center inset & transition: 202..302)
    panel_w, panel_h = 192.0, 152.0
    for bx, tag, stat_line, col_stat in [
        (6, "Target peptide alone", f"{meta4a['n_self_open']}/384 open ({100*meta4a['n_self_open']/384:.1f}%)", TEAL),
        (306, "Same peptide in assembly", f"{meta4a['n_all_open']}/384 open ({100*meta4a['n_all_open']/384:.1f}%) · {meta4a['n_neighbor_blocked']} of {meta4a['n_self_open']} blocked", BLK_RED),
    ]:
        ax_card = pt_ax(fig, bx, 23, panel_w, panel_h)
        ax_card.set_xlim(0, 1)
        ax_card.set_ylim(0, 1)
        ax_card.add_patch(FancyBboxPatch((0.005, 0.005), 0.99, 0.99, boxstyle="round,pad=0,rounding_size=0.03",
                                         fc="#FAFBFC", ec="#D8E0E6", lw=0.75))
        ftext(bx + 7, 35, tag, weight="bold", fontsize=8.1, color=INK)
        ftext(bx + 7, 46, stat_line, weight="bold", fontsize=7.25, color=col_stat)

    ax_iso = pt_ax(fig, 11, 50, panel_w - 10, panel_h - 30)
    ax_iso.imshow(im_iso, interpolation="lanczos")
    ax_iso.set_xlim(0, im_iso.width)
    ax_iso.set_ylim(im_iso.height, 0)

    ax_asm = pt_ax(fig, 311, 50, panel_w - 10, panel_h - 30)
    ax_asm.imshow(im_asm, interpolation="lanczos")
    ax_asm.set_xlim(0, im_asm.width)
    ax_asm.set_ylim(im_asm.height, 0)

    # Center column upper card: Real frozen rigid WFD probe schematic (not to scale)
    ax_in_box = pt_ax(fig, 203, 23, 98, 92)
    ax_in_box.set_xlim(0, 1)
    ax_in_box.set_ylim(0, 1)
    ax_in_box.add_patch(FancyBboxPatch((0.01, 0.01), 0.98, 0.98, boxstyle="round,pad=0,rounding_size=0.05",
                                       fc="#F4F8FA", ec="#BDD2E0", lw=0.75))
    ftext(252, 34, "Rigid-probe schematic", ha="center", weight="bold", fontsize=7.3, color=INK)
    ftext(252, 43, "whole WFD (not to scale)", ha="center", fontsize=6.6, color=MID)

    ax_in = pt_ax(fig, 208, 47, 88, 42)
    ax_in.imshow(im_inset, interpolation="lanczos")
    ax_in.set_xlim(0, im_inset.width)
    ax_in.set_ylim(im_inset.height, 0)

    ftext(221, 97, "Probe", ha="center", fontsize=6.6, color=INK, weight="bold")
    ftext(253, 97, "Anchor", ha="center", fontsize=6.6, color=TEAL, weight="bold")
    ftext(284, 97, "Target", ha="center", fontsize=6.6, color=BLUE, weight="bold")
    ftext(252, 108, "1.05 → 0.55 nm sweep", ha="center", fontsize=6.6, color=MID)

    # Center column lower transition arrow: identical frozen trials, add 599 neighbours
    ax_mid = pt_ax(fig, 204, 118, 96, 56)
    ax_mid.set_xlim(0, 1)
    ax_mid.set_ylim(0, 1)
    ax_mid.add_patch(FancyArrowPatch((0.08, 0.50), (0.92, 0.50), arrowstyle="-|>,head_length=5,head_width=3",
                                     lw=1.35, color=MID))
    ax_mid.text(0.50, 0.77, "add 599 neighbours", ha="center", va="center", fontsize=7.2, weight="bold", color=INK)
    ax_mid.text(0.50, 0.22, "same coords & 384\nfrozen library trials", ha="center", va="center",
                fontsize=6.6, color=MID, linespacing=1.12)

    # Compact legend strip under Panel a
    ax_la = pt_ax(fig, 6, 179, 494, 15)
    ax_la.set_xlim(0, 494)
    ax_la.set_ylim(0, 15)
    key_items = [
        (5, BLUE, "dot", "Target Trp / Phe"),
        (94, AMBER, "dot", "Target Asp"),
        (162, TEAL, "bar", "Open path (1.05→0.55 nm)"),
        (292, BLK_RED, "bar", "Blocked by neighbours"),
        (408, "#A5B7C5", "ring", "Neighbours (cutaway)"),
    ]
    for xk, col, kind, lbl in key_items:
        if kind == "dot":
            ax_la.plot(xk, 7.5, marker="o", ms=5.0, mfc=col, mec=INK, mew=0.4)
            ax_la.text(xk + 6.0, 7.5, lbl, va="center", fontsize=7.4)
        elif kind == "ring":
            ax_la.plot(xk, 7.5, marker="o", ms=5.3, mfc=col, mec=MID, mew=0.5, alpha=0.65)
            ax_la.text(xk + 6.0, 7.5, lbl, va="center", fontsize=7.4)
        else:
            ax_la.plot([xk - 3, xk + 7.5], [7.5, 7.5], color=col, lw=2.2)
            ax_la.text(xk + 11.0, 7.5, lbl, va="center", fontsize=7.4)

    frule(4, 198, W_PT - 4, MID, 0.7)

    # --- Bottom row: Panels b, c (+ dedicated Assembly base column), d ---
    ftext(252, 213, "Mean and range of paired changes across six packings (600 WFD peptides; 4b,d: 50.5–349.5 ns; 4c: 30 frames)",
          ha="center", fontsize=7.8, color=MID)

    y_top, h_ax = 252.0, 144.0
    ax_b = pt_ax(fig, 74, y_top, 102, h_ax, visible=True)
    ax_c = pt_ax(fig, 196, y_top, 108, h_ax, visible=True)
    ax_d = pt_ax(fig, 396, y_top, 102, h_ax, visible=True)

    configs = [
        (ax_b, "b", "Aromatic partners", 64, (-1.08, 1.08), [-1, -0.5, 0, 0.5, 1], "Change per peptide",
         [(0.02, "Distinct, U", "o", BLUE), (0.58, "Shared, I", "s", ORANGE)]),
        (ax_c, "c", "Open probe paths", 188, (-1.18, 0.56), [-1, -0.5, 0, 0.5], "Change in open paths (pp)",
         [(0.02, "Target only", "o", BLUE), (0.55, "All peptides", "s", ORANGE)]),
        (ax_d, "d", "Largest cluster", 388, (-35, 22), [-30, -15, 0, 15], "Change in box share (pp)",
         [(0.02, "Whole box, G", "D", INK)]),
    ]

    for ax, code, title, tx, xlim, ticks, xlabel, leg in configs:
        ax.set(xlim=xlim, ylim=(-0.55, 3.55), xticks=ticks, yticks=[])
        ax.grid(axis="x", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.axvline(0, ls=(0, (3, 2)), color=MID, lw=0.8)
        ax.axhline(1.5, color=MID, lw=0.65)
        ax.set_xlabel(xlabel, labelpad=4, fontsize=7.8)
        ftext(tx, 229, code, weight="bold", fontsize=11.0)
        ftext(tx + 12, 229, title, weight="bold", fontsize=8.8)
        for xf, lbl, sym, col in leg:
            ax.plot(xf, 1.06, marker=sym, ms=4.3, color=col, transform=ax.transAxes, clip_on=False)
            ax.text(xf + 0.065, 1.06, lbl, transform=ax.transAxes, va="center", fontsize=7.3, color=INK, clip_on=False)

    # Dedicated whitespace column to the right of Panel c for exact assembly baselines (ZERO grid crossing!)
    ftext(346, 241, "Assembly base", ha="center", weight="bold", fontsize=7.3, color=ORANGE)
    ftext(346, 249, "(before → after)", ha="center", fontsize=6.7, color=MID)
    frule(310, 252 + h_ax * (2.05 / 4.10), 382, MID, 0.55)

    row_specs = [
        ("RF", "0.95 nm", 3, ("25", "F"), ("5", "F")),
        ("RN", "0.80 nm", 2, ("25", "N"), ("5", "N")),
        ("D25", "k = 25", 1, ("25", "F"), ("25", "N")),
        ("D5", "k = 5", 0, ("5", "F"), ("5", "N")),
    ]
    for cname, rlab, y, lo_key, hi_key in row_specs:
        sub = [r for r in vals if r["contrast"] == cname]
        assert len(sub) == 6
        for ax, vars_list in [(ax_b, ["U", "I"]), (ax_c, ["S", "A"]), (ax_d, ["G"])]:
            for j, vname in enumerate(vars_list):
                xs_v = [r[vname] for r in sub]
                m = st.mean(xs_v)
                lo, hi = min(xs_v), max(xs_v)
                yy = y + (0.16 if j == 0 else -0.16) if vname != "G" else y
                col = [BLUE, ORANGE][j] if vname != "G" else INK
                sym = ["o", "s"][j] if vname != "G" else "D"
                ax.errorbar([m], [yy], xerr=[[m - lo], [hi - m]], fmt=sym, ms=4.8, color=col,
                            capsize=2.2, elinewidth=1.2, zorder=5)

        # Row-aligned assembly baseline in dedicated right-hand column (no grid overlap!)
        a_lo = float(lv[lo_key]["A"])
        a_hi = float(lv[hi_key]["A"])
        rel = 100.0 * (a_hi - a_lo) / a_lo
        y_fig = y_top + h_ax * ((3.55 - y) / 4.10)
        rel_str = f"{rel:+.0f}%".replace("-", "−")
        ftext(346, y_fig - 1.5, f"{a_lo:.2f} → {a_hi:.2f}%", ha="center", fontsize=7.1, color=INK)
        ftext(346, y_fig + 8.0, f"({rel_str} rel)", ha="center", fontsize=6.9, weight="bold", color=ORANGE)

    ax_b.set_yticks([3, 2, 1, 0])
    ax_b.set_yticklabels(["0.95 nm", "0.80 nm", "k = 25", "k = 5"], fontsize=7.9)
    ax_b.tick_params(axis="y", length=0, pad=4)

    for y_g, txt in [(2.5, "Weaker\ntorsion"), (0.5, "Shorter\nspacing")]:
        ax_b.text(-0.52, y_g, txt, rotation=90, ha="center", va="center",
                  transform=ax_b.get_yaxis_transform(), fontsize=7.9, weight="bold", color=INK, linespacing=1.08)

    s_f25, s_n25 = float(lv[("25", "F")]["S"]), float(lv[("25", "N")]["S"])
    # fontsize=7.3 keeps math superscript (-1) at 5.11 pt (> 5.0 pt) with +8 pt clearance below x-labels!
    ftext(252, 437,
          rf"Weaker torsion: 5 minus 25 kJ mol$^{{-1}}$.  Shorter spacing: 0.80 minus 0.95 nm.  Target-only bases ($k$ = 25): {s_f25:.1f}% (0.95 nm), {s_n25:.1f}% (0.80 nm).",
          ha="center", fontsize=7.3, color=MID)
    ftext(252, 449,
          "Panel 4c uses 30 frames (50.5–340.5 ns, 10 ns step); panels 4b,d use 300 frames (50.5–349.5 ns).  pp, percentage points.  Paths may start inside cavities.",
          ha="center", fontsize=7.3, color=MID)

    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"figure4.{ext}", dpi=600, metadata={"Date": None} if ext == "svg" else {"CreationDate": None})
    fig.savefig(OUT / "figure4.png", dpi=600)
    fig.savefig(QA / "figure4_stage2_2_qa.png", dpi=240)
    plt.close(fig)
    with Image.open(OUT / "figure4.png") as im:
        print(f"Figure 4 saved: {im.size} px, dpi={im.info.get('dpi')}")


if __name__ == "__main__":
    main()
