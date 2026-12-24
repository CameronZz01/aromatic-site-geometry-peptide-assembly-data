#!/usr/bin/env python3
"""Stage 2.1: Build polished 4-panel Figure 7 (178 mm wide, Arial >= 7 pt, editable SVG/PDF + 600 dpi PNG).

Key Stage 2.1 refinements:
  - Panel b removes all 5 floating distance callout boxes from the 3D render (retaining only a subtle
    purple '*' marker beside the 0.445 nm borderline dashed edge) and displays exact 3-decimal ring
    heavy-atom distances (0.357, 0.349 and 0.342, 0.333, 0.445*) in the two 2x2 matrices below.
  - Explicitly defines X (restrained component, 24 peptides) and Y (unrestrained partner, 8 peptides),
    specifies near minus separated (WFD/WDF) vs short minus middle (KWW/WKW), uses 'one-sided two-site
    contact' (no 'bridge'), and visually separates paired t rows from Welch AA-F minus AA-C rows.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image

ENG = Path(__file__).resolve().parents[1]
V29 = ENG.parent / "paper2_manuscript_v0.29.1"
AA_DIR = ENG / "02_AA_native_contacts"
ASSETS = ENG / "08_stage2_figures/pymol_assets"
QA = ENG / "08_stage2_figures/qa"
QA.mkdir(parents=True, exist_ok=True)
OUT = V29 / "figures"

INK, MID, RULE, GRID = "#22303C", "#506174", "#C9D1D8", "#E6ECEF"
BLUE, ORANGE, AMBER, PURPLE = "#205A80", "#B75225", "#C87D20", "#853B8A"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 482.0                # 170.0 mm (right at JACS Au 170 mm height limit!)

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
    "axes.linewidth": 0.62,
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


def fmt_sign(v: float, nd: int = 2) -> str:
    return f"{v:+.{nd}f}".replace("-", "−")


def fmt_ci(lo: float, hi: float, nd: int = 2) -> str:
    return f"[{lo:.{nd}f}, {hi:.{nd}f}]".replace("-", "−")


def trim_rgba(path: Path, pad: int = 16):
    im = Image.open(path).convert("RGBA")
    arr = np.asarray(im)
    ys, xs = np.nonzero(arr[:, :, 3] > 10)
    y0, y1 = max(0, int(ys.min()) - pad), min(arr.shape[0], int(ys.max()) + pad)
    x0, x1 = max(0, int(xs.min()) - pad), min(arr.shape[1], int(xs.max()) + pad)
    return im.crop((x0, y0, x1, y1))


def load_data():
    prows = list(csv.DictReader((AA_DIR / "paired_start_diffs.tsv").open(), delimiter="\t"))
    srows = list(csv.DictReader((AA_DIR / "summary_responses.tsv").open(), delimiter="\t"))
    wrows = list(csv.DictReader((AA_DIR / "cross_model_welch.tsv").open(), delimiter="\t"))
    s_by = {(r["window"], r["criterion"], r["system"], r["config"], r["metric"]): r for r in srows}
    w_by = {(r["window"], r["criterion"], r["system"], r["metric"]): r for r in wrows}
    p_by = {}
    for r in prows:
        key = (r["window"], r["criterion"], r["system"], r["config"])
        p_by.setdefault(key, []).append(r)
    return p_by, s_by, w_by


def pt_ax(fig, left, top, w, h, visible=False):
    ax = fig.add_axes([left / W_PT, 1.0 - (top + h) / H_PT, w / W_PT, h / H_PT])
    if not visible:
        ax.set_axis_off()
    return ax


def plot_ci_and_starts(ax, y, mean, lo, hi, starts_vals, col, marker="o", ms=5.0, lane_step=4.0):
    left, right = ax.get_xlim()
    assert left < min(lo, min(starts_vals)) and max(hi, max(starts_vals)) < right, (lo, hi, starts_vals, left, right)
    ax.plot([lo, hi], [y, y], color=col, lw=1.45, solid_capstyle="butt", zorder=3)
    ax.plot(mean, y, marker=marker, ms=ms, mfc=col, mec="white", mew=0.55, zorder=4)
    scale = (ax.get_position().width * W_PT) / (right - left)
    lanes = []
    for xv in sorted(starts_vals):
        slot = next((k for k, xp in enumerate(lanes) if (xv - xp) * scale >= 3.8), len(lanes))
        if slot == len(lanes):
            lanes.append(xv)
        lanes[slot] = xv
        ax.plot(xv, y + 5.2 + lane_step * slot, marker=marker, ms=2.55, mfc="white", mec=col, mew=0.68, zorder=3)


def draw_contact_matrix(ax, x0, y0, cell_w, cell_h, title, title_col, cells_spec):
    ax.text(x0 + cell_w, y0 + 2 * cell_h + 15.0, title, ha="center", va="center",
            fontsize=7.2, weight="bold", color=title_col)
    for c_i, clab in enumerate(("W1", "W3")):
        ax.text(x0 + (c_i + 0.5) * cell_w, y0 + 2 * cell_h + 5.5, clab, ha="center", va="center",
                fontsize=7.0, color=title_col, weight="bold")
    for r_i, rlab in enumerate(("W2", "W3")):
        ry = y0 + (1 - r_i + 0.5) * cell_h
        ax.text(x0 - 3.5, ry, rlab, ha="right", va="center", fontsize=7.0, color=BLUE, weight="bold")
    for r_i in (0, 1):
        for c_i in (0, 1):
            cx = x0 + c_i * cell_w
            cy = y0 + (1 - r_i) * cell_h
            fc, txt, tc, hatched = cells_spec[(r_i, c_i)]
            rect = Rectangle((cx, cy), cell_w, cell_h,
                             facecolor=fc if fc else "white",
                             edgecolor=PURPLE if hatched else MID,
                             linewidth=1.15 if hatched else 0.75,
                             linestyle="--" if hatched else "-")
            ax.add_patch(rect)
            if txt:
                ax.text(cx + cell_w / 2.0, cy + cell_h / 2.0, txt,
                        ha="center", va="center", fontsize=6.6, weight="bold", color=tc)


def main():
    p_by, s_by, w_by = load_data()
    e_meta = json.loads((ASSETS / "fig7b_edges.json").read_text())
    fm = e_meta["full_matrices_nm"]
    im_triad = trim_rgba(ASSETS / "fig7b_triad.png", pad=12)

    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0), dpi=300)

    def ftext(x, y, s, **kw):
        kw.setdefault("va", "baseline")
        return fig.text(x / W_PT, 1.0 - y / H_PT, s, **kw)

    def frule(x1, y, x2, col=RULE, lw=0.7):
        fig.add_artist(Line2D([x1 / W_PT, x2 / W_PT], [1.0 - y / H_PT] * 2, color=col, lw=lw))

    # =========================================================================
    # PANEL a (Top-left): WFD single-molecule partner coexistence
    # =========================================================================
    ftext(4, 14, "a", weight="bold", fontsize=11.0)
    ftext(16, 14, "Can sharing a partner coexist with other neighbours?", weight="bold", fontsize=8.7)
    ftext(16, 25, "All WFD peptide–frames (incl. no contact), 10–299 ns", fontsize=7.5, color=MID)

    ftext(198, 39, "0.45 nm [95% CI]", ha="center", weight="bold", fontsize=7.2, color=INK)
    ftext(246, 39, "0.60 map", ha="center", weight="bold", fontsize=7.2, color=MID)

    ax_a = pt_ax(fig, 34, 46, 128, 134, visible=True)
    ax_a.set(xlim=(-5, 52), ylim=(134, 0), xticks=[0, 15, 30, 45], yticks=[])
    ax_a.grid(axis="x", color=GRID, lw=0.45)
    ax_a.set_axisbelow(True)
    ax_a.set_xlabel("Percentage points, near minus separated", labelpad=3, fontsize=7.6)

    blocks_a = [
        ("h1_shared_plus_other_pct", "Shared partner + ≥1 other neighbour", BLUE, 0),
        ("h1_single_shared_pct", "One shared partner, no other neighbours", MID, 70),
    ]
    for metric, blk_lbl, col, y_off in blocks_a:
        ftext(4, 46 + y_off - 4, blk_lbl, weight="bold", fontsize=7.7, color=col if col == BLUE else INK)
        ax_a.plot([0, 0], [y_off + 2, y_off + 58], color=MID, lw=0.65, ls=(0, (3, 2)), zorder=0)
        for ci, cfg in enumerate(("AA-C", "AA-F")):
            yy = y_off + 11 + 29 * ci
            ftext(4, 46 + yy + 2.5, cfg, fontsize=7.8, color=INK)
            s45 = s_by[("main", "atom_0.45", "WFD/WDF", cfg, metric)]
            s60 = s_by[("main", "map_0.60", "WFD/WDF", cfg, metric)]
            st_vals = [float(r["d_" + metric]) for r in p_by[("main", "atom_0.45", "WFD/WDF", cfg)]]
            m45, lo45, hi45 = float(s45["mean"]), float(s45["ci95_lo"]), float(s45["ci95_hi"])
            m60 = float(s60["mean"])
            plot_ci_and_starts(ax_a, yy, m45, lo45, hi45, st_vals, col, marker="o", ms=5.0, lane_step=3.9)
            ftext(198, 46 + yy - 1.5, fmt_sign(m45), ha="center", weight="bold", fontsize=7.7, color=col)
            ftext(198, 46 + yy + 7.5, fmt_ci(lo45, hi45), ha="center", fontsize=6.9, color=MID)
            ftext(246, 46 + yy + 2.0, fmt_sign(m60), ha="center", fontsize=7.5, color=MID)

    fig.add_artist(Line2D([265 / W_PT, 265 / W_PT], [1.0 - 208 / H_PT, 1.0 - 6 / H_PT], color=RULE, lw=0.65))

    # =========================================================================
    # PANEL b (Top-right): 160 ns KWW/WKW 3D triad (CLEAN, NO floating numbers!) + exact 3-dec matrices
    # =========================================================================
    ftext(273, 14, "b", weight="bold", fontsize=11.0)
    ftext(285, 14, "One peptide in two simultaneous layouts", weight="bold", fontsize=8.7)
    ftext(285, 25, "KWW/WKW triad (AA-F short, 160 ns; ring heavy atoms ≤0.45 nm)", fontsize=7.1, color=MID)

    ax_b3d = pt_ax(fig, 273, 30, 226, 118)
    ax_b3d.imshow(im_triad, interpolation="lanczos")
    ax_b3d.set_xlim(-0.14 * im_triad.width, 1.24 * im_triad.width)
    ax_b3d.set_ylim(im_triad.height, -0.05 * im_triad.height)

    # Only clean molecule tags + single subtle '*' beside the purple borderline dashed edge!
    ax_b3d.text(0.46, 0.99, "KWW #5 (central)", transform=ax_b3d.transAxes, ha="center", va="top",
                fontsize=7.6, weight="bold", color=BLUE)
    ax_b3d.text(0.01, 0.80, "WKW #29\n(one-sided)", transform=ax_b3d.transAxes, ha="left", va="top",
                fontsize=7.2, weight="bold", color=ORANGE, linespacing=1.12)
    ax_b3d.text(0.99, 0.80, "WKW #25\n(joint 3-edge)", transform=ax_b3d.transAxes, ha="right", va="top",
                fontsize=7.2, weight="bold", color="#9E5E10", linespacing=1.12)
    # Single clean '*' in white air right next to the vertical purple dashed 0.445 nm borderline edge
    ax_b3d.text(0.608, 0.27, "*", transform=ax_b3d.transAxes, ha="left", va="center",
                fontsize=10.5, weight="bold", color=PURPLE)

    # Exact 3-decimal 2x2 contact matrices beneath the 3D render
    ax_mat = pt_ax(fig, 273, 149, 226, 62)
    ax_mat.set_xlim(0, 226)
    ax_mat.set_ylim(0, 62)

    m29 = fm["KWW5_WKW29"]
    m25 = fm["KWW5_WKW25"]
    m29_spec = {
        (0, 0): (None, "", MID, False),
        (0, 1): ("#F5DDD0", f"{m29['1_2']:.3f}", ORANGE, False),
        (1, 0): (None, "", MID, False),
        (1, 1): ("#F5DDD0", f"{m29['2_2']:.3f}", ORANGE, False),
    }
    draw_contact_matrix(ax_mat, 22, 12, 35, 16, "WKW #29 (one-sided)", ORANGE, m29_spec)

    m25_spec = {
        (0, 0): (None, "", MID, False),
        (0, 1): ("#D9E3EA", f"{m25['1_2']:.3f}", INK, False),
        (1, 0): ("#F1E3F3", f"{m25['2_1']:.3f}*", PURPLE, True),
        (1, 1): ("#D9E3EA", f"{m25['2_2']:.3f}", INK, False),
    }
    draw_contact_matrix(ax_mat, 140, 12, 35, 16, "WKW #25 (joint, E3)", "#9E5E10", m25_spec)
    ax_mat.text(113, 2.5, "Rows: KWW #5 (W2, W3) · Cols: partner (W1, W3) · nm (*drops at 0.40 nm)",
                ha="center", va="center", fontsize=6.2, color=MID)

    frule(4, 216, W_PT - 4, MID, 0.75)

    # =========================================================================
    # PANEL c (Bottom-left): Paired side difference Delta X2 - Delta Y2
    # =========================================================================
    ftext(4, 231, "c", weight="bold", fontsize=11.0)
    ftext(16, 231, "Which side gains two-site use?", weight="bold", fontsize=8.7)
    ftext(16, 242, r"$\Delta X_2 - \Delta Y_2$ (X: 24 restrained; Y: 8 unrestrained; contacting pairs)",
          fontsize=7.3, color=MID)

    ftext(202, 256, "0.45 nm", ha="center", weight="bold", fontsize=7.2, color=INK)
    ftext(238, 256, "0.60 map", ha="center", weight="bold", fontsize=7.2, color=MID)

    ax_c = pt_ax(fig, 68, 262, 114, 168, visible=True)
    ax_c.set(xlim=(-3, 33), ylim=(168, 0), xticks=[0, 10, 20, 30], yticks=[])
    ax_c.grid(axis="x", color=GRID, lw=0.45)
    ax_c.set_axisbelow(True)
    ax_c.axvline(0, color=MID, lw=0.75, ls=(0, (3, 2)), zorder=0)
    ax_c.set_xlabel("pp (WFD: near − sep; KWW: short − mid)", labelpad=3, fontsize=7.2)

    ax_c.text(32.0, 71, "24/24 starts > 0 per contact", ha="right", va="center", fontsize=6.9,
              weight="bold", color=BLUE,
              bbox=dict(boxstyle="round,pad=0.22", fc="#EEF4F8", ec="#BDD2E0", lw=0.6))

    row_y_cd = [14, 48, 100, 134]
    mix_cfgs = [("WFD/WDF", "AA-C"), ("WFD/WDF", "AA-F"), ("KWW/WKW", "AA-C"), ("KWW/WKW", "AA-F")]
    ftext(4, 262 + 31, "WFD\n+ WDF", weight="bold", fontsize=8.0, linespacing=1.15, va="center")
    ftext(4, 262 + 117, "KWW\n+ WKW", weight="bold", fontsize=8.0, linespacing=1.15, va="center")
    frule(4, 262 + 83, 252, RULE, 0.65)

    for idx, (sys_n, cfg) in enumerate(mix_cfgs):
        yy = row_y_cd[idx]
        ftext(61, 262 + yy + 2.5, cfg, ha="right", fontsize=7.8, color=INK)
        s45 = s_by[("main", "atom_0.45", sys_n, cfg, "X_minus_Y_cont_pp")]
        s60 = s_by[("main", "map_0.60", sys_n, cfg, "X_minus_Y_cont_pp")]
        st_vals = [float(r["d_X_minus_Y_cont_pp"]) for r in p_by[("main", "atom_0.45", sys_n, cfg)]]
        m45, lo45, hi45 = float(s45["mean"]), float(s45["ci95_lo"]), float(s45["ci95_hi"])
        m60 = float(s60["mean"])
        plot_ci_and_starts(ax_c, yy, m45, lo45, hi45, st_vals, BLUE, marker="o", ms=5.0, lane_step=3.8)
        ftext(202, 262 + yy + 2.0, fmt_sign(m45), ha="center", weight="bold", fontsize=7.6, color=BLUE)
        ftext(238, 262 + yy + 2.0, fmt_sign(m60), ha="center", fontsize=7.4, color=MID)

    fig.add_artist(Line2D([258 / W_PT, 258 / W_PT], [1.0 - 454 / H_PT, 1.0 - 222 / H_PT], color=RULE, lw=0.65))

    # =========================================================================
    # PANEL d (Bottom-right): Joint two-site share Delta M + Welch AA-F minus AA-C
    # =========================================================================
    ftext(266, 231, "d", weight="bold", fontsize=11.0)
    ftext(278, 231, "Do both peptides use two sites?", weight="bold", fontsize=8.7)
    ftext(278, 242, r"Joint two-site share $\Delta M$ (paired $t$) & model diff. (Welch)", fontsize=7.3, color=MID)

    ftext(446, 256, "0.45 nm", ha="center", weight="bold", fontsize=7.2, color=INK)
    ftext(484, 256, "0.60 map", ha="center", weight="bold", fontsize=7.2, color=MID)

    ax_d = pt_ax(fig, 318, 262, 106, 168, visible=True)
    ax_d.set(xlim=(-5, 20), ylim=(168, 0), xticks=[0, 5, 10, 15], yticks=[])
    ax_d.grid(axis="x", color=GRID, lw=0.45)
    ax_d.set_axisbelow(True)
    ax_d.axvline(0, color=MID, lw=0.75, ls=(0, (3, 2)), zorder=0)
    ax_d.set_xlabel("Percentage points", labelpad=3, fontsize=7.6)

    # Tighter Welch shaded bands (y_w=72, 158; half-height 6.0) keeping pure white air below AA-F hollow diamonds!
    for y_w in (72, 158):
        ax_d.axhspan(y_w - 6.0, y_w + 6.0, color="#FDF2EC", zorder=0)
        fig.add_artist(Line2D([266 / W_PT, 266 / W_PT],
                              [1.0 - (262 + y_w + 5.8) / H_PT, 1.0 - (262 + y_w - 5.8) / H_PT],
                              color=ORANGE, lw=2.2))
    frule(266, 262 + 83, 498, RULE, 0.65)

    for idx, (sys_n, cfg) in enumerate(mix_cfgs):
        yy = row_y_cd[idx]
        ftext(311, 262 + yy + 2.5, cfg, ha="right", fontsize=7.8, color=INK)
        s45 = s_by[("main", "atom_0.45", sys_n, cfg, "M_cont_pct")]
        s60 = s_by[("main", "map_0.60", sys_n, cfg, "M_cont_pct")]
        st_vals = [float(r["d_M_cont_pct"]) for r in p_by[("main", "atom_0.45", sys_n, cfg)]]
        m45, lo45, hi45 = float(s45["mean"]), float(s45["ci95_lo"]), float(s45["ci95_hi"])
        m60 = float(s60["mean"])
        plot_ci_and_starts(ax_d, yy, m45, lo45, hi45, st_vals, INK, marker="D", ms=4.6, lane_step=3.6)
        ftext(446, 262 + yy + 2.0, fmt_sign(m45), ha="center", weight="bold", fontsize=7.6, color=INK)
        ftext(484, 262 + yy + 2.0, fmt_sign(m60), ha="center", fontsize=7.4, color=MID)

    for sys_n, y_w in [("WFD/WDF", 72), ("KWW/WKW", 158)]:
        ftext(311, 262 + y_w + 2.5, "Welch F−C", ha="right", weight="bold", fontsize=6.9, color=ORANGE)
        w45 = w_by[("main", "atom_0.45", sys_n, "M_cont_pct")]
        w60 = w_by[("main", "map_0.60", sys_n, "M_cont_pct")]
        d45, lo45, hi45 = float(w45["aaf_minus_aac"]), float(w45["ci95_lo"]), float(w45["ci95_hi"])
        d60 = float(w60["aaf_minus_aac"])
        ax_d.plot([lo45, hi45], [y_w, y_w], color=ORANGE, lw=1.45, solid_capstyle="butt", zorder=3)
        ax_d.plot(d45, y_w, marker="s", ms=4.8, mfc=ORANGE, mec="white", mew=0.5, zorder=4)
        ftext(446, 262 + y_w + 2.0, fmt_sign(d45), ha="center", weight="bold", fontsize=7.6, color=ORANGE)
        ftext(484, 262 + y_w + 2.0, fmt_sign(d60), ha="center", fontsize=7.4, color=MID)

    ftext(252, 464,
          "Plotted: aromatic-ring heavy-atom contacts (≤0.45 nm, 10–299 ns; open symbols: 6 starts; circles/diamonds: paired t 95% CI; orange squares: Welch 95% CI).",
          ha="center", fontsize=6.7, color=MID)
    ftext(252, 475,
          "0.60 map: Table S2a mapped-bead means.  Per molecule, the restrained side gained more shared partners in 11 of 24 starts under both contact definitions (Table S83).",
          ha="center", fontsize=6.6, color=MID)

    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"figure7.{ext}", dpi=600, metadata={"Date": None} if ext == "svg" else {"CreationDate": None})
    fig.savefig(OUT / "figure7.png", dpi=600)
    fig.savefig(QA / "figure7_stage2_2_qa.png", dpi=240)
    plt.close(fig)
    with Image.open(OUT / "figure7.png") as im:
        print(f"Figure 7 saved: {im.size} px, dpi={im.info.get('dpi')}")


if __name__ == "__main__":
    main()
