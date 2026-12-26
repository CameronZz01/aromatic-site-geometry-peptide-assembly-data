#!/usr/bin/env python3
"""Draw Figure 7."""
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
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AA_DIR = ROOT / "numerical_supplement/source/aa29"
ASSETS = HERE / "pymol_assets"
QA = ROOT / "qa/fig7"
QA.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "figures"

INK, MID, RULE, GRID = "#22303C", "#506174", "#C9D1D8", "#E6ECEF"
BLUE, ORANGE, AMBER, PURPLE = "#205A80", "#B75225", "#C87D20", "#853B8A"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 390.0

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
    "svg.hashsalt": "fig7-v0296",
    "text.color": INK,
    "savefig.facecolor": "white",
})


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
            fontsize=8.1, weight="bold", color=title_col)
    for c_i, clab in enumerate(("W1", "W3")):
        ax.text(x0 + (c_i + 0.5) * cell_w, y0 + 2 * cell_h + 5.5, clab, ha="center", va="center",
                fontsize=7.7, color=title_col, weight="bold")
    for r_i, rlab in enumerate(("W2", "W3")):
        ry = y0 + (1 - r_i + 0.5) * cell_h
        ax.text(x0 - 3.5, ry, rlab, ha="right", va="center", fontsize=7.7, color=BLUE, weight="bold")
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
                        ha="center", va="center", fontsize=7.7, weight="bold", color=tc)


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

    comparison = []
    def response(ax, y, system, cfg, metric, color, marker="o"):
        for criterion in ("map_0.60", "atom_0.45"):
            key = ("main", criterion, system, cfg)
            stats = s_by[(*key, metric)]
            records = p_by[key]
            vals = [float(r["d_" + metric]) for r in records]
            mu, lo, hi = (float(stats[k]) for k in ("mean", "ci95_lo", "ci95_hi"))
            assert len(vals) == len({r["start_id"] for r in records}) == 6
            assert np.isclose(mu, np.mean(vals)) and lo <= mu <= hi
            comparison.append([criterion, system, cfg, metric, mu, lo, hi])
            if criterion == "atom_0.45":
                plot_ci_and_starts(ax, y, mu, lo, hi, vals, color, marker=marker)

    def contrast_axis(left, top, height, limits, ticks, xlabel):
        ax = pt_ax(fig, left, top, 170, height, visible=True)
        ax.set(xlim=limits, ylim=(height, 0), xticks=ticks, yticks=[])
        for tick in ticks:
            if tick != 0:
                ax.axvline(tick, color=GRID, lw=.55, zorder=0)
        ax.axvline(0, color=MID, lw=.75, ls=(0, (3, 2)), zorder=1)
        ax.set_xlabel(xlabel, labelpad=4, fontsize=8.4, color=INK)
        return ax

    ftext(4, 13, "a", weight="bold", fontsize=11)
    ax_a = contrast_axis(75, 18, 140, (-5, 52), [0, 10, 20, 30, 40, 50],
                         "WFD peptide–frames, near − separated (pp)")
    for block, (metric, label, col) in enumerate([
        ("h1_shared_plus_other_pct", "Shared +\n≥1 other\npartner", BLUE),
        ("h1_single_shared_pct", "One shared\npartner only", MID),
    ]):
        yy = 10 + 70 * block
        ftext(4, 18 + yy + 16, label, va="center", fontsize=7.9, color=col, weight="bold")
        for k, cfg in enumerate(("AA-C", "AA-F")):
            y = yy + k * 32
            ftext(69, 18 + y, cfg, ha="right", va="center")
            response(ax_a, y, "WFD/WDF", cfg, metric, col)
    frule(4, 86, 245)
    fig.add_artist(Line2D([252 / W_PT]*2, [1 - y / H_PT for y in (6, 184)], color=RULE, lw=.65))

    ftext(259, 13, "b", weight="bold", fontsize=11)
    ax_b3d = pt_ax(fig, 262, 16, 235, 112)
    ax_b3d.imshow(im_triad, interpolation="lanczos")
    ax_b3d.set_xlim(-0.19 * im_triad.width, 1.26 * im_triad.width)
    ax_b3d.set_ylim(im_triad.height, 0)
    ftext(373, 12, "KWW #5", ha="center", fontsize=8.2, weight="bold", color=BLUE)
    ftext(287, 40, "WKW #29", ha="center", fontsize=8.2, weight="bold", color=ORANGE)
    ftext(462, 40, "WKW #25", ha="center", fontsize=8.2, weight="bold", color="#9E5E10")
    ax_b3d.text(.614, .285, "*", transform=ax_b3d.transAxes, ha="left", va="center",
                fontsize=11, weight="bold", color=PURPLE)
    ax_mat = pt_ax(fig, 266, 128, 226, 56)
    ax_mat.set_xlim(0, 226)
    ax_mat.set_ylim(0, 56)
    m29 = fm["KWW5_WKW29"]
    m25 = fm["KWW5_WKW25"]
    m29_spec = {
        (0, 0): (None, "", MID, False),
        (0, 1): ("#F5DDD0", f"{m29['1_2']:.3f}", ORANGE, False),
        (1, 0): (None, "", MID, False),
        (1, 1): ("#F5DDD0", f"{m29['2_2']:.3f}", ORANGE, False),
    }
    draw_contact_matrix(ax_mat, 21, 2, 36, 17, "WKW #29", ORANGE, m29_spec)

    m25_spec = {
        (0, 0): (None, "", MID, False),
        (0, 1): ("#D9E3EA", f"{m25['1_2']:.3f}", INK, False),
        (1, 0): ("#F1E3F3", f"{m25['2_1']:.3f}*", PURPLE, True),
        (1, 1): ("#D9E3EA", f"{m25['2_2']:.3f}", INK, False),
    }
    draw_contact_matrix(ax_mat, 140, 2, 36, 17, "WKW #25", "#9E5E10", m25_spec)
    ax_mat.text(113, 18, "nm", ha="center", va="center", fontsize=8, color=MID)
    frule(4, 191, W_PT - 4, MID, .75)
    ftext(4, 206, "c", weight="bold", fontsize=11)
    ftext(259, 206, "d", weight="bold", fontsize=11)

    top, height = 207, 151
    ax_c = contrast_axis(75, top, height, (-3, 33), [0, 10, 20, 30],
                         r"Two-site use, $\Delta X_2 - \Delta Y_2$ (pp)")
    ax_d = contrast_axis(327, top, height, (-5, 20), [-5, 0, 5, 10, 15, 20],
                         "Joint two-site use, ΔM (pp)")
    for x in (4, 259):
        frule(x, top + 75, x + 238)
    for block, system in enumerate(("WFD/WDF", "KWW/WKW")):
        base = 75 * block
        ftext(4, top + base + 29, system.replace("/", "\n+ "), weight="bold", va="center")
        ftext(259, top + base + 29, system.replace("/", "\n+ "), weight="bold", va="center")
        for k, cfg in enumerate(("AA-C", "AA-F")):
            y = base + 10 + 29 * k
            for x in (69, 321):
                ftext(x, top + y, cfg, ha="right", va="center")
            response(ax_c, y, system, cfg, "X_minus_Y_cont_pp", BLUE)
            response(ax_d, y, system, cfg, "M_cont_pct", INK, marker="D")
        yw = base + 63
        ax_d.axhspan(yw - 6, yw + 6, facecolor="#FCEEE6", zorder=0)
        ftext(321, top + yw, "AA-F − AA-C", ha="right", va="center", color=ORANGE, weight="bold")
        for criterion in ("map_0.60", "atom_0.45"):
            welch = w_by[("main", criterion, system, "M_cont_pct")]
            mu, lo, hi = (float(welch[k]) for k in ("aaf_minus_aac", "ci95_lo", "ci95_hi"))
            means = [float(s_by[("main", criterion, system, cfg, "M_cont_pct")]["mean"])
                     for cfg in ("AA-C", "AA-F")]
            assert np.isclose(mu, means[1] - means[0])
            comparison.append([criterion, system, "AA-F minus AA-C", "M_cont_pct", mu, lo, hi])
            if criterion == "atom_0.45":
                assert ax_d.get_xlim()[0] < lo <= mu <= hi < ax_d.get_xlim()[1]
                ax_d.plot([lo, hi], [yw, yw], color=ORANGE, lw=1.45, solid_capstyle="butt", zorder=3)
                ax_d.plot(mu, yw, marker="s", ms=5, mfc=ORANGE, mec="white", mew=.5, zorder=4)

    with (QA / "comparison.tsv").open("w") as stream:
        rows = csv.writer(stream, delimiter="\t", lineterminator="\n")
        rows.writerow(["criterion", "system", "contrast", "metric", "mean", "ci95_lo", "ci95_hi"])
        rows.writerows(comparison)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, axes=[ax_a, ax_b3d, ax_mat, ax_c, ax_d], panel_ids=["a", "triad", "matrix", "c", "d"],
        row_groups=[["c", "d"]], column_groups=[["a", "c"]], strict=True,
        json_out=QA / "figure7.alignment.json", overlay_svg=QA / "figure7.alignment.svg")
    fig.savefig(OUT / "figure7.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUT / "figure7.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUT / "figure7.png", dpi=600)
    fig.savefig(QA / "figure7.preview.png", dpi=300)
    plt.close(fig)
    with Image.open(OUT / "figure7.png") as im:
        print(f"Figure 7 saved: {im.size} px, dpi={im.info.get('dpi')}")


if __name__ == "__main__":
    main()
