#!/usr/bin/env python3
"""Stage 2.1: Build corrected Figure 1 (178 mm wide, Arial >= 7 pt, editable SVG/PDF + 600 dpi PNG).

Key Stage 2.1 scientific fixes:
  - Panel a uses GROMACS-verified AA conformers (extended: d=1.10 nm, phi=-167.6 deg vs CG ref -167.7 deg;
    compact: d=0.60 nm, phi=+2.5 deg) overlaid with EXACT production WFD_A.itp Martini 3 beads:
    ONLY 5 ring beads (4, 5, 6, 9, 10) undergo TC5 -> SC4; bead 4 (Trp SC3) is explicitly marked as a
    virtual site; unchanged aromatic beads (2: TC4, 3: TN6d, 8: SC4) keep distinct teal shading so the
    4-bead torsion (2-1-7-8) is visibly disjoint from the 5 ring substitutions.
  - Removes the misleading 'remove torsion ->' arrow between the two AA conformers; labels them strictly
    as 'Extended AA conformer' and 'Compact AA conformer' and reports CG ensemble means separately below.
  - Panel c reads from the immutable v0.28.4 600-dpi source boxes via fig1c_boxes_600dpi.png.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch
import numpy as np
from PIL import Image

ENG = Path(__file__).resolve().parents[1]
V29 = ENG.parent / "paper2_manuscript_v0.29.1"
ASSETS = ENG / "08_stage2_figures/pymol_assets"
QA = ENG / "08_stage2_figures/qa"
QA.mkdir(parents=True, exist_ok=True)
OUT = V29 / "figures"

INK, MID, RULE = "#22303C", "#506174", "#C9D1D8"
BLUE, NAVY, ORANGE, TEAL, AMBER, CORAL = "#205A80", "#193852", "#B75225", "#2E7D87", "#CC8224", "#D57458"
LIGHT_BLUE, GOLD_BOX = "#6FA6D6", "#D88C28"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 396.0                # 139.7 mm (full uncropped 4 boxes + crisp bottom margin)

font_manager.findfont("Arial", fallback_to_default=False)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8.2,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "text.color": INK,
    "savefig.facecolor": "white",
})


def trim_rgba(path: Path, pad: int = 16):
    im = Image.open(path).convert("RGBA")
    arr = np.asarray(im)
    mask = arr[:, :, 3] > 10
    ys, xs = np.nonzero(mask)
    y0, y1 = max(0, int(ys.min()) - pad), min(arr.shape[0], int(ys.max()) + pad)
    x0, x1 = max(0, int(xs.min()) - pad), min(arr.shape[1], int(xs.max()) + pad)
    return im.crop((x0, y0, x1, y1))


def pt_ax(fig, left, top, w, h):
    ax = fig.add_axes([left / W_PT, 1.0 - (top + h) / H_PT, w / W_PT, h / H_PT])
    ax.set_axis_off()
    return ax


def fmt_deg(val: float) -> str:
    return f"{val:+.1f}°".replace("-", "−")


def main():
    meta1a = json.loads((ASSETS / "fig1a_meta.json").read_text())
    m_ext, m_cmp = meta1a["extended"], meta1a["compact"]
    assert m_ext["substituted_ring_beads"] == [4, 5, 6, 9, 10]
    assert set(m_ext["substituted_ring_beads"]).isdisjoint(set(m_ext["torsion_beads"]))

    im_ext = trim_rgba(ASSETS / "fig1a_extended.png", pad=16)
    im_cmp = trim_rgba(ASSETS / "fig1a_compact.png", pad=16)
    im_box = Image.open(ASSETS / "fig1c_boxes_600dpi.png").convert("RGBA")

    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0), dpi=300)

    def ftext(x, y, s, **kw):
        kw.setdefault("va", "baseline")
        return fig.text(x / W_PT, 1.0 - y / H_PT, s, **kw)

    def frule(x1, y, x2, col=RULE, lw=0.7):
        fig.add_artist(Line2D([x1 / W_PT, x2 / W_PT], [1.0 - y / H_PT] * 2, color=col, lw=lw))

    # --- Panel a: AA conformers overlaid with exact production Martini 3 beads (NO CG operation arrow!) ---
    ftext(4, 15, "a", weight="bold", fontsize=11.0)
    ftext(17, 15, "WFD conformers and production AA–CG mapping", weight="bold", fontsize=9.1)

    ax_ext = pt_ax(fig, 6, 25, 140, 92)
    ax_ext.imshow(im_ext, interpolation="lanczos")
    ax_ext.set_xlim(-0.04 * im_ext.width, 1.06 * im_ext.width)
    ax_ext.set_ylim(1.06 * im_ext.height, -0.06 * im_ext.height)
    ax_ext.text(0.02, 0.93, "Trp", transform=ax_ext.transAxes, weight="bold", fontsize=7.9, color=BLUE)
    ax_ext.text(0.01, 0.02, "SC3 (vsite)", transform=ax_ext.transAxes, weight="bold", fontsize=6.8, color=NAVY)
    ax_ext.text(0.98, 0.96, "Asp", transform=ax_ext.transAxes, ha="right", weight="bold", fontsize=7.9, color="#A84B32")
    ax_ext.text(0.98, 0.02, "Phe", transform=ax_ext.transAxes, ha="right", weight="bold", fontsize=7.9, color=BLUE)

    # Subtle vertical dashed divider separating the two AA conformers (no misleading operation arrow!)
    fig.add_artist(Line2D([151 / W_PT, 151 / W_PT], [1.0 - 140 / H_PT, 1.0 - 28 / H_PT],
                          color="#DCE3E8", lw=0.7, ls=(0, (2.5, 2.5))))

    ax_cmp = pt_ax(fig, 156, 25, 140, 92)
    ax_cmp.imshow(im_cmp, interpolation="lanczos")
    ax_cmp.set_xlim(-0.04 * im_cmp.width, 1.06 * im_cmp.width)
    ax_cmp.set_ylim(1.06 * im_cmp.height, -0.06 * im_cmp.height)
    ax_cmp.text(0.08, 0.95, "Phe", transform=ax_cmp.transAxes, weight="bold", fontsize=7.9, color=BLUE)
    ax_cmp.text(0.02, 0.02, "Trp", transform=ax_cmp.transAxes, weight="bold", fontsize=7.9, color=BLUE)
    ax_cmp.text(0.98, 0.02, "Asp", transform=ax_cmp.transAxes, ha="right", weight="bold", fontsize=7.9, color="#A84B32")

    # Conformer sub-captions (exact GROMACS-verified dihedrals and mapped separations)
    ftext(76, 127, "Extended AA conformer", ha="center", weight="bold", fontsize=8.1)
    ftext(76, 137, f"d = {m_ext['d_mapped_nm']:.2f} nm · φ = {fmt_deg(m_ext['torsion_2_1_7_8_gmx_deg'])}",
          ha="center", fontsize=7.5, color=MID)
    ftext(226, 127, "Compact AA conformer", ha="center", weight="bold", fontsize=8.1)
    ftext(226, 137, f"d = {m_cmp['d_mapped_nm']:.2f} nm · φ = {fmt_deg(m_cmp['torsion_2_1_7_8_gmx_deg'])}",
          ha="center", fontsize=7.5, color=MID)

    # Separate CG ensemble mean line (explicitly distinguished from AA snapshots above)
    ftext(151, 150, "CG ensemble means: 1.12 nm (torsion retained) vs 0.60 nm (removed)",
          ha="center", fontsize=7.3, color=INK, style="italic")

    # Two-row chemical bead legend bar matching exact production WFD_A.itp vs PEP_0.itp
    ax_leg = pt_ax(fig, 4, 156, 296, 27)
    ax_leg.set_xlim(0, 296)
    ax_leg.set_ylim(0, 27)
    items_row1 = [
        (6, BLUE, "circle", "Ring sub. (5: TC5→SC4)"),
        (114, BLUE, "vsite", "SC3 vsite"),
        (166, TEAL, "circle", "Unchanged aro. (TC4/TN6d/SC4)"),
    ]
    items_row2 = [
        (6, AMBER, "circle", "Termini (Q5→Q4)"),
        (86, CORAL, "circle", "Asp (SQ5n)"),
        (146, ORANGE, "line", "Torsion 2–1–7–8 (disjoint)"),
        (250, INK, "dash", "Site sep."),
    ]
    for y_l, row_items in [(19.5, items_row1), (6.5, items_row2)]:
        for x0, col, kind, lbl in row_items:
            if kind == "circle":
                ax_leg.plot(x0, y_l, marker="o", ms=5.2, mfc=col, mec=INK, mew=0.4, alpha=0.72)
                ax_leg.text(x0 + 5.8, y_l, lbl, va="center", fontsize=7.0, color=INK)
            elif kind == "vsite":
                ax_leg.plot(x0, y_l, marker="o", ms=5.4, mfc=col, mec=NAVY, mew=0.95, alpha=0.78)
                ax_leg.plot(x0, y_l, marker="o", ms=1.8, mfc="white", mec="none")
                ax_leg.text(x0 + 5.8, y_l, lbl, va="center", fontsize=7.0, color=NAVY, weight="bold")
            elif kind == "line":
                ax_leg.plot([x0 - 2.5, x0 + 6.5], [y_l, y_l], color=col, lw=2.0)
                ax_leg.text(x0 + 9.5, y_l, lbl, va="center", fontsize=7.0, color=INK)
            else:
                ax_leg.plot([x0 - 2.5, x0 + 6.5], [y_l, y_l], color=col, lw=1.35, ls=(0, (2.6, 1.6)))
                ax_leg.text(x0 + 9.5, y_l, lbl, va="center", fontsize=7.0, color=INK)

    # Subtle vertical separator between a and b
    fig.add_artist(Line2D([304 / W_PT, 304 / W_PT], [1.0 - 184 / H_PT, 1.0 - 6 / H_PT], color=RULE, lw=0.6))

    # --- Panel b: Counting rule with FULL paper notation (N_W, N_F, L, I, U, U-I, I/U) ---
    ftext(312, 15, "b", weight="bold", fontsize=11.0)
    ftext(325, 15, "Aromatic partners of one peptide", weight="bold", fontsize=9.1)

    ax_b = pt_ax(fig, 310, 26, 190, 154)
    ax_b.set_xlim(0, 190)
    ax_b.set_ylim(0, 154)

    pts_top = {"A": (34, 132), "B": (95, 132), "C": (156, 132)}
    pts_bot = {"W": (62, 86), "F": (128, 86)}

    for s, p, col, lw in [
        ("W", "A", INK, 1.1), ("W", "B", BLUE, 1.5),
        ("F", "B", BLUE, 1.5), ("F", "C", INK, 1.1),
    ]:
        x1, y1 = pts_bot[s]
        x2, y2 = pts_top[p]
        ax_b.plot([x1, x2], [y1, y2], color=col, lw=lw, zorder=1)

    ax_b.plot([pts_bot["W"][0], pts_bot["F"][0]], [pts_bot["W"][1], pts_bot["F"][1]],
              color=MID, lw=4.0, solid_capstyle="round", zorder=2)

    for nm, (cx, cy) in pts_bot.items():
        ax_b.add_patch(Circle((cx, cy), 11.5, fc=BLUE, ec=INK, lw=0.8, zorder=3))
        ax_b.text(cx, cy, nm, ha="center", va="center", color="white", weight="bold", fontsize=9.0, zorder=4)

    for nm, (cx, cy) in pts_top.items():
        is_shared = (nm == "B")
        fc = "#DCE8F0" if is_shared else "#F4F6F8"
        ec = BLUE if is_shared else MID
        lw = 1.35 if is_shared else 0.85
        box = FancyBboxPatch((cx - 12, cy - 9.5), 24, 19, boxstyle="round,pad=0.3,rounding_size=4",
                             fc=fc, ec=ec, lw=lw, zorder=3)
        ax_b.add_patch(box)
        ax_b.text(cx, cy, nm, ha="center", va="center", color=BLUE if is_shared else INK,
                  weight="bold" if is_shared else "normal", fontsize=8.8, zorder=4)
    ax_b.text(95, 148, "shared", ha="center", va="center", fontsize=7.4, color=BLUE, weight="bold")
    ax_b.text(34, 148, "one-site", ha="center", va="center", fontsize=7.2, color=MID)
    ax_b.text(156, 148, "one-site", ha="center", va="center", fontsize=7.2, color=MID)

    ax_b.plot([6, 184], [67, 67], color=RULE, lw=0.65)
    rows_b = [
        ("Site contacts", r"$L = N_{\mathrm{W}} + N_{\mathrm{F}} = 2 + 2 = 4$", INK, False),
        ("Shared partners", r"$I = 1$ (B)", BLUE, True),
        ("Distinct partners", r"$U = L - I = 3$ (A, B, C)", INK, True),
        ("One-site partners", r"$U - I = 2$ (A, C)", MID, False),
        ("Sharing fraction", r"$O = I / U = 1/3$", MID, False),
    ]
    for idx, (lhs, rhs, col, bold) in enumerate(rows_b):
        yy = 57.0 - 12.6 * idx
        ax_b.text(7, yy, lhs, ha="left", va="center", fontsize=7.7, color=col, weight="bold" if bold else "normal")
        ax_b.text(184, yy, rhs, ha="right", va="center", fontsize=7.7, color=col, weight="bold" if bold else "normal")

    # Horizontal divider above Panel c
    frule(4, 191, W_PT - 4, MID, 0.7)

    # --- Panel c: 4 boxes of 600 WFD at 200.5 ns (immutable v0.28.4 600-dpi source) ---
    ftext(4, 207, "c", weight="bold", fontsize=11.0)
    ftext(17, 207, "Boxes of 600 WFD peptides, same starting packing (200.5 ns)", weight="bold", fontsize=9.1)

    ax_cl = pt_ax(fig, 286, 195, 214, 16)
    ax_cl.set_xlim(0, 214)
    ax_cl.set_ylim(0, 16)
    for x0, col, lbl in [(4, BLUE, "Largest cluster"), (82, LIGHT_BLUE, "Other clusters"), (152, GOLD_BOX, "Isolated")]:
        ax_cl.plot(x0, 8, marker="s", ms=5.5, mfc=col, mec="none")
        ax_cl.text(x0 + 6, 8, lbl, va="center", fontsize=7.8, color=INK)

    ftext(125, 226, "Original beads (Q5/TC5)", ha="center", weight="bold", fontsize=8.5, color=INK)
    frule(8, 231, 242, RULE, 0.9)
    ftext(379, 226, "Adapted beads (Q4/SC4)", ha="center", weight="bold", fontsize=8.5, color=INK)
    frule(262, 231, 496, RULE, 0.9)

    box_w = 492.0
    box_h = box_w * (im_box.height / im_box.width)  # ~114.2 pt (full uncropped boxes!)
    ax_c = pt_ax(fig, 6.3, 237, box_w, box_h)
    ax_c.imshow(im_box, interpolation="lanczos")
    ax_c.set_xlim(0, im_box.width)
    ax_c.set_ylim(im_box.height, 0)

    y_cap = 237 + box_h + 14
    for cx, top_l, bot_l in [
        (65, "Retained", "largest cluster 2.0%"),
        (185, "Removed", "largest cluster 8.8%"),
        (319, "Retained", "largest cluster 79.0%"),
        (439, "Removed", "largest cluster 33.8%"),
    ]:
        ftext(cx, y_cap, top_l, ha="center", weight="bold", fontsize=8.3)
        ftext(cx, y_cap + 11, bot_l, ha="center", fontsize=7.9, color=MID)

    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"figure1.{ext}", dpi=600, metadata={"Date": None} if ext == "svg" else {"CreationDate": None})
    fig.savefig(OUT / "figure1.png", dpi=600)
    fig.savefig(QA / "figure1_stage2_2_qa.png", dpi=240)
    plt.close(fig)
    with Image.open(OUT / "figure1.png") as im:
        print(f"Figure 1 saved: {im.size} px, dpi={im.info.get('dpi')}")


if __name__ == "__main__":
    main()
