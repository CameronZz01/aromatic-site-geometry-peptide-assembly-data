#!/usr/bin/env python3
"""Stage 2.1: Build corrected SI Figure S27 — P0-AA Full 4-Cutoff Sensitivity (Main & Shift Windows)
and Contact-Layout Reclassification Matrices (map 0.60 -> atom 0.45 and atom 0.40 nm).

Key Stage 2.1 fixes:
  - Panels a-d place 8 strictly distinct non-overlapping horizontal slots per cutoff (verified >= 4.0 pt
    minimum center-to-center spacing in figure coordinates!).
  - Panels e-f format cells truthfully using exact integer counts: '0' ONLY when count == 0,
    '<0.05' when 0 < pct < 0.05 (flagging the 102 atom-only pair-frames in (None, E1) at 0.45 nm!),
    and '>99.95' when 99.95 < pct < 100 (so (None, None) at 0.45 nm prints '>99.95', not '100.0').
  - Replaces internal project codes (H1, H2, H3, Rule 1, transition) with clear physical panel titles.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

ENG = Path(__file__).resolve().parents[1]
V29 = ENG.parent / "paper2_manuscript_v0.29.1"
AA_DIR = ENG / "02_AA_native_contacts"
QA = ENG / "08_stage2_figures/qa"
QA.mkdir(parents=True, exist_ok=True)
OUT = V29 / "figures"

INK, MID, RULE, GRID = "#22303C", "#506174", "#C9D1D8", "#E6ECEF"
BLUE, ORANGE, TEAL, PURPLE = "#205A80", "#B75225", "#188F6C", "#7A3B88"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 462.0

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
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "text.color": INK,
    "savefig.facecolor": "white",
})


def fmt_cell(count: int, val_pct: float, row_total: int) -> str:
    if count == 0:
        return "0"
    if val_pct < 0.05:
        return "<0.05"
    if count < row_total and val_pct > 99.95:
        return ">99.95"
    return f"{val_pct:.1f}"


def main():
    srows = list(csv.DictReader((AA_DIR / "summary_responses.tsv").open(), delimiter="\t"))
    raw = json.loads((AA_DIR / "raw_counts_48runs.json").read_text())
    s_by = {(r["window"], r["criterion"], r["system"], r["config"], r["metric"]): r for r in srows}

    crits = ["atom_0.40", "atom_0.45", "atom_0.50", "atom_0.55", "map_0.60"]
    xlabs = ["0.40", "0.45*", "0.50", "0.55", "0.60\nmap"]
    xs = np.arange(len(crits), dtype=float)

    # 8 strictly non-overlapping horizontal slots per cutoff (paired main/shift per series)
    slot_step = 0.105
    slots_8 = (np.arange(8) - 3.5) * slot_step  # [-0.3675, ..., +0.3675]
    xlim_ab = (-0.58, 4.58)
    ax_w_pt = 208.0
    min_pt_gap = slot_step * ax_w_pt / (xlim_ab[1] - xlim_ab[0])
    assert min_pt_gap >= 4.0, f"Slot gap {min_pt_gap:.2f} pt < 4.0 pt!"
    inter_cutoff_gap = (1.0 - 2 * 3.5 * slot_step) * ax_w_pt / (xlim_ab[1] - xlim_ab[0])
    assert inter_cutoff_gap >= 9.0, f"Inter-cutoff gap {inter_cutoff_gap:.2f} pt too tight!"

    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0), dpi=300)

    def ftext(x, y, s, **kw):
        kw.setdefault("va", "baseline")
        return fig.text(x / W_PT, 1.0 - y / H_PT, s, **kw)

    def mk_ax(left, top, w, h):
        return fig.add_axes([left / W_PT, 1.0 - (top + h) / H_PT, w / W_PT, h / H_PT])

    # Top legend strip
    series = [
        ("WFD/WDF", "AA-C", "WFD/WDF AA-C", BLUE, "o"),
        ("WFD/WDF", "AA-F", "WFD/WDF AA-F", ORANGE, "s"),
        ("KWW/WKW", "AA-C", "KWW/WKW AA-C", TEAL, "^"),
        ("KWW/WKW", "AA-F", "KWW/WKW AA-F", PURPLE, "D"),
    ]
    ax_l = mk_ax(8, 5, 488, 16)
    ax_l.set_axis_off()
    ax_l.set_xlim(0, 488)
    ax_l.set_ylim(0, 16)
    for i, (_, _, lbl, col, mk) in enumerate(series):
        x0 = 6 + 96 * i
        ax_l.plot(x0, 8, marker=mk, ms=4.5, mfc=col, mec=col)
        ax_l.text(x0 + 7, 8, lbl, va="center", fontsize=7.5)
    ax_l.plot(396, 8, marker="o", ms=4.3, mfc=INK, mec=INK)
    ax_l.text(403, 8, "Main", va="center", fontsize=7.3)
    ax_l.plot(440, 8, marker="o", ms=4.3, mfc="white", mec=INK, mew=0.9)
    ax_l.text(447, 8, "Shift", va="center", fontsize=7.3)

    # 2x2 Sensitivity panels (a, b, c, d) with physical titles (NO internal H1/H2/H3 codes)
    panels = [
        ("a", "Single-molecule coexistence (shared + other, pp)", "h1_shared_plus_other_pct", 36, 36, ax_w_pt, 94, (0, 68)),
        ("b", "Disjoint two-site state (pp)", "h1_disjoint_pct", 286, 36, ax_w_pt, 94, (-28, 7)),
        ("c", r"Side asymmetry $\Delta X_2 - \Delta Y_2$ (pp)", "X_minus_Y_cont_pp", 36, 162, ax_w_pt, 94, (0, 34)),
        ("d", r"Joint two-site share $\Delta M$ (pp)", "M_cont_pct", 286, 162, ax_w_pt, 94, (-9, 20)),
    ]
    for code, title, metric, left, top, w, h, ylim in panels:
        ax = mk_ax(left, top, w, h)
        ftext(left - 24, top - 6, code, weight="bold", fontsize=10.5)
        ftext(left - 12, top - 6, title, weight="bold", fontsize=8.0)
        ax.axvspan(1.0 - 0.45, 1.0 + 0.45, color="#EEF4F8", zorder=0)
        ax.axhline(0, color=MID, lw=0.7, ls=(0, (3, 2)), zorder=1)
        ax.grid(axis="y", color=GRID, lw=0.45)
        ax.set_axisbelow(True)
        for s_idx, (sys_n, cfg, _, col, mk) in enumerate(series):
            for w_idx, (wname, filled) in enumerate([("main", True), ("shift", False)]):
                slot_dx = slots_8[2 * s_idx + w_idx]
                ms_v = [float(s_by[(wname, c, sys_n, cfg, metric)]["mean"]) for c in crits]
                los = [float(s_by[(wname, c, sys_n, cfg, metric)]["ci95_lo"]) for c in crits]
                his = [float(s_by[(wname, c, sys_n, cfg, metric)]["ci95_hi"]) for c in crits]
                xp = xs + slot_dx
                ax.errorbar(xp, ms_v, yerr=[np.array(ms_v) - np.array(los), np.array(his) - np.array(ms_v)],
                            fmt=mk, ms=3.1, mfc=col if filled else "white", mec=col, mew=0.78,
                            ecolor=col, elinewidth=0.72, alpha=0.95 if filled else 0.72, zorder=3 if filled else 2)
        ax.set_xticks(xs)
        ax.set_xticklabels(xlabs, fontsize=7.2)
        ax.set_ylim(ylim)
        ax.set_xlim(xlim_ab)

    # Bottom row (e, f): Contact-layout reclassification matrices (main window, 48 runs pooled)
    M_TO_C = np.array([0, 1, 1, 3, 1, 2, 4, 4, 1, 4, 2, 4, 3, 4, 4, 4], dtype=np.int32)
    CNAMES = ["None", "E1", "X only", "Y only", "M"]

    for code, cl, left, subtitle in [
        ("e", "atom_0.45", 50, "Contact-layout reclassification: 0.60 map → 0.45 nm"),
        ("f", "atom_0.40", 296, "Contact-layout reclassification: 0.60 map → 0.40 nm"),
    ]:
        tot = np.zeros((5, 5), dtype=np.int64)
        for v in raw.values():
            cm16 = np.asarray(v["windows"]["main"]["conf16"][cl], dtype=np.int64)
            for i in range(16):
                for j in range(16):
                    tot[M_TO_C[i], M_TO_C[j]] += cm16[i, j]
        row_sums = tot.sum(axis=1)
        pct = 100.0 * tot / row_sums[:, None]

        # Integrity check: exact non-zero reporting
        if cl == "atom_0.45":
            assert tot[0, 1] == 102, f"Expected 102 atom-only (None->E1), got {tot[0, 1]}"

        ax = mk_ax(left, 298, 188, 100)
        ftext(left - 22, 289, code, weight="bold", fontsize=10.5)
        ftext(left - 10, 289, subtitle, weight="bold", fontsize=7.6)
        ax.imshow(pct, cmap="Blues", vmin=0, vmax=100, aspect="auto")
        ax.set_xticks(range(5))
        ax.set_xticklabels(CNAMES, fontsize=7.2)
        ax.set_yticks(range(5))
        ax.set_yticklabels(CNAMES, fontsize=7.2)
        ax.set_xlabel(f"Atomic {cl.split('_')[1]} nm layout class", fontsize=7.4, labelpad=2)
        ax.set_ylabel("Mapped 0.60 nm class", fontsize=7.4, labelpad=2)
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color(RULE)
            sp.set_linewidth(0.6)
        for i in range(5):
            for j in range(5):
                cnt = int(tot[i, j])
                val = float(pct[i, j])
                label = fmt_cell(cnt, val, int(row_sums[i]))
                # Verify zero-truthfulness invariant
                if cnt > 0:
                    assert label != "0", f"Non-zero count {cnt} formatted as 0!"
                if cnt < row_sums[i]:
                    assert label != "100.0", f"Incomplete row {cnt}/{row_sums[i]} formatted as 100.0!"
                if val > 52:
                    txt_col = "white"
                elif cnt == 0:
                    txt_col = "#B0BAC2"
                elif val < 0.05:
                    txt_col = BLUE  # subtly highlights genuine non-zero <0.05% (e.g., 102 atom-only pair-frames)
                else:
                    txt_col = INK
                ax.text(j, i, label, ha="center", va="center",
                        fontsize=6.5 if len(label) >= 5 else 6.9,
                        weight="bold" if (i == j or (cnt > 0 and val < 0.05)) else "normal",
                        color=txt_col)

    ftext(252, 432,
          "*Primary ring heavy-atom criterion (0.45 nm). Error bars: 95% paired t intervals (6 starts; main 10–299 ns filled, shift 310–599 ns open).",
          ha="center", fontsize=6.7, color=MID)
    ftext(252, 443,
          "Matrices (e, f): row-normalized % across 48 runs (main window; 33.48% and 61.56% multi-edge reclassification).",
          ha="center", fontsize=6.7, color=MID)
    ftext(252, 454,
          "'0' denotes exact integer zero; '<0.05' and '>99.95' mark non-zero/incomplete cells (incl. 102 atom-only pair–frames in None → E1 at 0.45 nm).",
          ha="center", fontsize=6.7, color=MID)

    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"figureS27.{ext}", dpi=600, metadata={"Date": None} if ext == "svg" else {"CreationDate": None})
    fig.savefig(OUT / "figureS27.png", dpi=600)
    fig.savefig(QA / "figureS27_stage2_1_qa.png", dpi=240)
    plt.close(fig)
    with Image.open(OUT / "figureS27.png") as im:
        print(f"Figure S27 saved: {im.size} px, dpi={im.info.get('dpi')} | min_slot_gap={min_pt_gap:.2f} pt, inter_cutoff={inter_cutoff_gap:.2f} pt")


if __name__ == "__main__":
    main()
