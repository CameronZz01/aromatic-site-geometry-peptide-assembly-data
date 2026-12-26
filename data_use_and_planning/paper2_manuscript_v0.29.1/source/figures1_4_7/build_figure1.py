#!/usr/bin/env python3
"""Draw Figure 1."""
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
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ASSETS = HERE / "pymol_assets"
QA = ROOT / "qa/fig1"
QA.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "figures"

INK, MID, RULE = "#22303C", "#506174", "#C9D1D8"
BLUE, NAVY, ORANGE, TEAL, AMBER, CORAL = "#205A80", "#193852", "#B75225", "#2E7D87", "#CC8224", "#D57458"
LIGHT_BLUE, GOLD_BOX = "#6FA6D6", "#D88C28"

W_PT = 178.0 * 72.0 / 25.4  # 504.57 pt
H_PT = 334.0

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
    "svg.hashsalt": "fig1-v0296",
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

    ftext(4, 13, "a", weight="bold", fontsize=11.0)
    conformers = []
    for x, im, meta in [(76, im_ext, m_ext), (226, im_cmp, m_cmp)]:
        ax = pt_ax(fig, x - 69, 10, 138, 92)
        px_per_pt = max(im.width / 130, im.height / 84)
        ax.imshow(im, interpolation="lanczos")
        ax.set_xlim(im.width/2 + np.array([-69, 69]) * px_per_pt)
        ax.set_ylim(im.height/2 + np.array([46, -46]) * px_per_pt)
        conformers.append(ax)
        ftext(x, 112, f"d = {meta['d_mapped_nm']:.2f} nm   φ = {fmt_deg(meta['torsion_2_1_7_8_gmx_deg'])}",
              ha="center", fontsize=8.2, color=INK)
    for x, y, residue in [(23, 25, "Trp"), (135, 14, "Asp"), (136, 104, "Phe"),
                          (181, 11, "Phe"), (167, 106, "Trp"), (286, 106, "Asp")]:
        ftext(x, y, residue, ha="center", fontsize=8, weight="bold",
              color="#A84B32" if residue == "Asp" else BLUE)
    ftext(18, 87, "SC3", weight="bold", fontsize=7.6, color=NAVY)
    fig.add_artist(Line2D([151 / W_PT]*2, [1.0 - y / H_PT for y in (8, 114)],
                          color="#DCE3E8", lw=0.7, ls=(0, (2.5, 2.5))))

    ax_leg = pt_ax(fig, 4, 120, 296, 27)
    ax_leg.set_xlim(0, 296)
    ax_leg.set_ylim(0, 27)
    items_row1 = [
        (6, BLUE, "circle", "Ring beads (TC5→SC4)"),
        (105, BLUE, "vsite", "SC3 virtual site"),
        (177, TEAL, "circle", "Unchanged (TC4/TN6d/SC4)"),
    ]
    items_row2 = [
        (6, AMBER, "circle", "Termini (Q5→Q4)"),
        (84, CORAL, "circle", "Asp (SQ5n)"),
        (141, ORANGE, "line", "Torsion 2–1–7–8"),
        (219, INK, "dash", "Site separation"),
    ]
    for y_l, row_items in [(19.5, items_row1), (6.5, items_row2)]:
        for x0, col, kind, lbl in row_items:
            if kind == "circle":
                ax_leg.plot(x0, y_l, marker="o", ms=5.2, mfc=col, mec=INK, mew=0.4, alpha=0.72)
                ax_leg.text(x0 + 5.8, y_l, lbl, va="center", fontsize=7.5, color=INK)
            elif kind == "vsite":
                ax_leg.plot(x0, y_l, marker="o", ms=5.4, mfc=col, mec=NAVY, mew=0.95, alpha=0.78)
                ax_leg.plot(x0, y_l, marker="o", ms=1.8, mfc="white", mec="none")
                ax_leg.text(x0 + 5.8, y_l, lbl, va="center", fontsize=7.5, color=NAVY, weight="bold")
            elif kind == "line":
                ax_leg.plot([x0 - 2.5, x0 + 6.5], [y_l, y_l], color=col, lw=2.0)
                ax_leg.text(x0 + 9.5, y_l, lbl, va="center", fontsize=7.5, color=INK)
            else:
                ax_leg.plot([x0 - 2.5, x0 + 6.5], [y_l, y_l], color=col, lw=1.35, ls=(0, (2.6, 1.6)))
                ax_leg.text(x0 + 9.5, y_l, lbl, va="center", fontsize=7.5, color=INK)

    fig.add_artist(Line2D([304 / W_PT]*2, [1.0 - y / H_PT for y in (6, 146)], color=RULE, lw=0.6))

    # Panel b: one peptide, two sites and three partner molecules.
    ftext(312, 13, "b", weight="bold", fontsize=11.0)
    ax_b = pt_ax(fig, 310, 7, 190, 140)
    ax_b.set_xlim(0, 190)
    ax_b.set_ylim(0, 140)
    pts_top = {"A": (30, 111), "B": (95, 111), "C": (160, 111)}
    pts_bot = {"W": (60, 30), "F": (130, 30)}

    for s, p, col, lw in [
        ("W", "A", INK, 1.1), ("W", "B", BLUE, 1.5),
        ("F", "B", BLUE, 1.5), ("F", "C", INK, 1.1),
    ]:
        x1, y1 = pts_bot[s]
        x2, y2 = pts_top[p]
        ax_b.plot([x1 + (x2-x1)*t for t in (.14, .88)], [y1 + (y2-y1)*t for t in (.14, .88)],
                  color=col, lw=lw, zorder=1)

    ax_b.plot([pts_bot["W"][0] + 12, pts_bot["F"][0] - 12], [pts_bot["W"][1], pts_bot["F"][1]],
              color=MID, lw=4.0, solid_capstyle="round", zorder=2)

    for nm, (cx, cy) in pts_bot.items():
        ax_b.add_patch(Circle((cx, cy), 14, fc=BLUE, ec=INK, lw=0.8, zorder=3))
        ax_b.text(cx, cy, nm, ha="center", va="center", color="white", weight="bold", fontsize=10, zorder=4)

    for nm, (cx, cy) in pts_top.items():
        is_shared = (nm == "B")
        fc = "#DCE8F0" if is_shared else "#F4F6F8"
        ec = BLUE if is_shared else MID
        lw = 1.35 if is_shared else 0.85
        box = FancyBboxPatch((cx - 14, cy - 11), 28, 22, boxstyle="round,pad=0.3,rounding_size=4",
                             fc=fc, ec=ec, lw=lw, zorder=3)
        ax_b.add_patch(box)
        ax_b.text(cx, cy, nm, ha="center", va="center", color=BLUE if is_shared else INK,
                  weight="bold" if is_shared else "normal", fontsize=9.8, zorder=4)

    frule(4, 153, W_PT - 4, MID, 0.7)

    ftext(4, 168, "c", weight="bold", fontsize=11.0)
    ax_cl = pt_ax(fig, 143, 157, 218, 16)
    ax_cl.set_xlim(0, 218)
    ax_cl.set_ylim(0, 16)
    for x0, col, lbl in [(4, BLUE, "Largest cluster"), (86, LIGHT_BLUE, "Other clusters"), (166, GOLD_BOX, "Isolated")]:
        ax_cl.plot(x0, 8, marker="s", ms=6, mfc=col, mec="none")
        ax_cl.text(x0 + 6, 8, lbl, va="center", fontsize=8.4, color=INK)
    ftext(125, 184, "Original (Q5/TC5)", ha="center", weight="bold", fontsize=8.5)
    frule(8, 189, 242, RULE, 0.9)
    ftext(379, 184, "Adapted (Q4/SC4)", ha="center", weight="bold", fontsize=8.5)
    frule(262, 189, 496, RULE, 0.9)
    box_w = 492.0
    box_h = box_w * im_box.height / im_box.width
    ax_c = pt_ax(fig, 6.3, 195, box_w, box_h)
    ax_c.imshow(im_box, interpolation="lanczos")
    ax_c.set_xlim(0, im_box.width)
    ax_c.set_ylim(im_box.height, 0)
    for cx, name in [(65, "Retained"), (185, "Removed"), (319, "Retained"), (439, "Removed")]:
        ftext(cx, 195 + box_h + 15, name, ha="center", fontsize=8.5)

    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, axes=[*conformers, ax_b, ax_c], panel_ids=["left", "right", "b", "c"],
        row_groups=[["left", "right"]], column_groups=[], strict=True,
        json_out=QA / "figure1.alignment.json", overlay_svg=QA / "figure1.alignment.svg")
    fig.savefig(OUT / "figure1.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUT / "figure1.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUT / "figure1.png", dpi=600)
    fig.savefig(QA / "figure1.preview.png", dpi=300)
    plt.close(fig)
    with Image.open(OUT / "figure1.png") as im:
        print(f"Figure 1 saved: {im.size} px, dpi={im.info.get('dpi')}")


if __name__ == "__main__":
    main()
