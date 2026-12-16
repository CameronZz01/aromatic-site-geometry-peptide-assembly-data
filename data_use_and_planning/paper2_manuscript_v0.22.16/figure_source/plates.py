#!/usr/bin/env python3
"""v0.22.1: the six main-text figures as single full-width plates (178 mm, the A4 text width of the build),
and SI Figures S3 and S6 re-rendered as their own two-panel figures.

Nothing is re-estimated. Every number comes from the same pinned sources and the same loader functions that
v0.22 used (mixture_counts.py, figure5_physical.py, n200_and_transfer.py and the scripts under
../../paper2_core_figures/source/); the molecular renders are the panel images written by plate_panels.py and
snapshot_panels.py. What changes is the drawing: one width, one type scale, one colour code, lower-case bold
panel letters at a fixed offset, and a new schematic (Figure 1g) that shows which contact layouts each
reported quantity counts.

  python3 -B plates.py              # all
  python3 -B plates.py --only 3     # one of 1 2 3 4 5 6 S3 S6
Outputs: ../figures/<stem>.{pdf,svg,png}; alignment reports in qa/.
"""
from pathlib import Path
from statistics import mean
import argparse
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
OUT = PAPER / "figures"
QA = HERE / "qa"
PANELS = HERE / "panels"
SRC = HERE.parents[1] / "paper2_core_figures" / "source"
sys.path.insert(0, str(SRC))
sys.path.insert(0, str(HERE))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image

from audit_panel_alignment import require_matplotlib_panel_alignment

W_IN = 178 / 25.4                      # A4 minus the 16 mm side margins of build_pdf.py
INK, MUTED, GRID, FRAME, PALE = "#203347", "#546778", "#dbe2e7", "#8d9aa6", "#edf1f4"
MODEL = {"AA-C": ("#0072ad", "o"), "AA-F": ("#b34e11", "s")}        # the two atomistic configurations
PURPLE, GREEN = "#804799", "#08786b"                                   # biased peptide, unrestrained partner
CG = "#596876"                                                         # coarse-grained models
ARM = {"A": ("#203347", "-"), "H": ("#a23b72", (0, (5, 1.8))), "OFF": ("#8a6d00", (0, (1.3, 1.3)))}
SITE, SITE_BG, NEUTRAL_BG = "#23567d", "#e8f2fa", "#f0f1f3"
DASH = (0, (2.4, 2.4))


def style():
    matplotlib.rcdefaults()          # the imported v0.22 loaders set their own rcParams; start from the defaults every time
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.65, "xtick.major.width": 0.65, "ytick.major.width": 0.65,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "legend.frameon": False,
        "svg.fonttype": "none", "pdf.fonttype": 42, "svg.hashsalt": "paper2-v0221",
        "figure.facecolor": "white", "savefig.facecolor": "white", "axes.unicode_minus": True,
    })


class Plate:
    """A figure of the common width whose axes are placed in inches measured from the top-left corner."""

    def __init__(self, height):
        style()
        self.h = height
        self.fig = plt.figure(figsize=(W_IN, height))

    def axes(self, left, top, width, height, **kw):
        return self.fig.add_axes([left / W_IN, 1 - (top + height) / self.h, width / W_IN, height / self.h], **kw)

    def text(self, x, top, s, **kw):
        return self.fig.text(x / W_IN, 1 - top / self.h, s, **kw)


def letter(ax, code, title="", dx=0.0, dy=6.0, gap=12.0):
    """Bold lower-case panel letter at a fixed point offset from the top-left corner, then a short title."""
    at = ax.transAxes + ScaledTranslation(dx / 72, dy / 72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, code, transform=at, ha="left", va="bottom", fontsize=10, fontweight="bold")
    if title:
        at = ax.transAxes + ScaledTranslation((dx + gap) / 72, (dy + 0.7) / 72, ax.figure.dpi_scale_trans)
        ax.text(0, 1, title, transform=at, ha="left", va="bottom", fontsize=8, fontweight="bold")


def rows_axis(ax):
    """Horizontal dot plot: categories on y, no y axis line."""
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def gate(fig, stem, checks):
    """Render-time alignment gate. `checks` is a list of (suffix, require_labels, options)."""
    QA.mkdir(exist_ok=True)
    fig.canvas.draw()
    for suffix, labels, options in checks:
        require_matplotlib_panel_alignment(fig, json_out=QA / f"{stem}{suffix}.alignment.json", tolerance_pt=1.5,
                                           gutter_tolerance_pt=1.5, require_panel_labels=labels, strict=True, **options)


def save(fig, stem):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{stem}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / f"{stem}.svg", metadata={"Date": None})
    fig.savefig(OUT / f"{stem}.png", dpi=400)
    plt.close(fig)
    print("wrote", stem)


def picture(name, crop=None):
    with Image.open(PANELS / name) as im:
        im = im.convert("RGB")
        if crop is not None:
            im = im.crop(crop)
        return np.asarray(im)


def content_box(names, margin):
    """One crop (hence one scale) for a set of renders: the union of their non-background pixels plus a margin."""
    boxes = []
    for name in names:
        with Image.open(PANELS / name) as im:
            rgb = np.asarray(im.convert("RGB")).astype(int)
            size = im.size
        far = np.abs(rgb - rgb[0, 0]).sum(axis=2) > 12
        ii, jj = np.where(far)
        boxes.append((jj.min(), ii.min(), jj.max(), ii.max()))
    return (max(0, min(b[0] for b in boxes) - margin), max(0, min(b[1] for b in boxes) - margin),
            min(size[0], max(b[2] for b in boxes) + margin + 1), min(size[1], max(b[3] for b in boxes) + margin + 1))


def place(ax, array, left, bottom, width):
    """Put an image into an axes whose data units are inches, keeping the axes limits."""
    xlim, ylim = ax.get_xlim(), ax.get_ylim()
    height = width * array.shape[0] / array.shape[1]
    ax.imshow(array, extent=(left, left + width, bottom, bottom + height), interpolation="antialiased", zorder=1)
    ax.set(xlim=xlim, ylim=ylim)
    ax.set_aspect("auto")
    return height


# ------------------------------------------------------------------------------------------------ Figure 1

EDGE_BITS = {1: (0, 0), 2: (0, 1), 4: (1, 0), 8: (1, 1)}       # mask bit -> (ring of X, ring of Y), 0 = first ring
CLASSES = (                                                    # order chosen so that every quantity is one bar
    ("one\nedge", (1, 2, 4, 8)),
    ("partner\nonly", (3, 12)),
    ("two\ndisjoint", (9, 6)),
    ("three\nedges", (7, 11, 13, 14)),
    ("four\nedges", (15,)),
    ("biased\nonly", (5, 10)),
)


def layout_icon(ax, cx, cy, mask, dx=0.066, dy=0.078, scale=1.0, clip=True):
    y = (cy + dy, cy - dy)
    used_x, used_y = set(), set()
    for bit, (i, j) in EDGE_BITS.items():
        if mask & bit:
            ax.plot([cx - dx, cx + dx], [y[i], y[j]], color=INK, lw=0.95 * scale, solid_capstyle="round", zorder=2)
            used_x.add(i)
            used_y.add(j)
    for i in (0, 1):
        ax.plot(cx - dx, y[i], marker="o", ms=4.8 * scale, mfc=PURPLE if i in used_x else "white", mec=PURPLE,
                mew=0.85 * scale, ls="none", zorder=3, clip_on=clip)
        ax.plot(cx + dx, y[i], marker="s", ms=4.3 * scale, mfc=GREEN if i in used_y else "white", mec=GREEN,
                mew=0.85 * scale, ls="none", zorder=3, clip_on=clip)


def _bond(ax, p, q, trim=0.0):
    """A bond from p to q; `trim` shortens it at q so that it stops before a heteroatom label."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    if trim:
        q = q - trim * (q - p) / np.linalg.norm(q - p)
    ax.plot((p[0], q[0]), (p[1], q[1]), color=SITE, lw=1.1, solid_capstyle="round")


def _ring(ax, coords, doubles, hetero=None, trims=(0.0, 0.0)):
    centre = np.mean(coords, axis=0)
    n = len(coords)
    for i in range(n):
        p, q = np.asarray(coords[i]), np.asarray(coords[(i + 1) % n])
        if hetero is not None and (i + 1) % n == hetero:
            _bond(ax, p, q, trims[0])
        elif hetero is not None and i == hetero:
            _bond(ax, q, p, trims[1])
        else:
            _bond(ax, p, q)
        if i in doubles:
            p_in, q_in = 0.82 * p + 0.18 * centre, 0.82 * q + 0.18 * centre
            _bond(ax, 0.78 * p_in + 0.22 * q_in, 0.78 * q_in + 0.22 * p_in)


def phenyl(ax, x, y):
    """Benzyl side chain; same geometry as the v0.22 design panel."""
    r = 0.31
    points = [(x + r * np.cos(i * np.pi / 3), y + r * np.sin(i * np.pi / 3)) for i in range(6)]
    _ring(ax, points, (0, 2, 4))
    q = points[3]
    _bond(ax, q, (q[0] - 0.24, q[1]))
    ax.text(q[0] - 0.25, q[1], "–CH₂", ha="right", va="center", fontsize=7.3, color=SITE)


def indole(ax, x, y):
    """Indol-3-ylmethyl side chain; same geometry as the v0.22 design panel. The two bonds to N stop short of
    the NH label instead of running under a white mask."""
    p5 = [(x - 0.12, y + 0.19), (x - 0.40, y + 0.28), (x - 0.56, y + 0.04), (x - 0.40, y - 0.20), (x - 0.12, y - 0.16)]
    p6 = [p5[0], (x + 0.14, y + 0.34), (x + 0.40, y + 0.19), (x + 0.40, y - 0.16), (x + 0.14, y - 0.31), p5[4]]
    _ring(ax, p5, (1,), hetero=3, trims=(0.135, 0.165))
    _ring(ax, p6, (0, 2, 4))
    c3 = p5[1]
    _bond(ax, c3, (c3[0] - 0.19, c3[1] + 0.09))
    ax.text(c3[0] - 0.205, c3[1] + 0.09, "–CH₂", ha="right", va="center", fontsize=7.3, color=SITE)
    ax.text(*p5[3], "NH", ha="center", va="center", fontsize=7.3, color=SITE, zorder=5)


def figure1():
    import system_and_formation as sf
    sf.validate_chemistry()
    context = json.loads((PANELS / "figure1_panels.json").read_text())
    p = Plate(6.50)
    pitch, wide, gut = 1.752, 1.672, 0.08
    x0 = 0.04
    half = 2 * wide + gut
    top1, h1 = 0.04, 2.20
    top2, h2 = top1 + h1 + gut, 1.56
    top3, h3 = top2 + h2 + gut, 2.50
    assert abs(top3 + h3 + 0.04 - p.h) < 1e-9

    def box(left, top, width, height, units=None):
        ax = p.axes(left, top, width, height)
        ax.set(xlim=(0, units[0] if units else width), ylim=(0, units[1] if units else height))
        ax.set_xticks([])
        ax.set_yticks([])
        for side in ax.spines.values():
            side.set(visible=True, linestyle=(0, (3, 2)), linewidth=0.6, edgecolor=FRAME)
        return ax

    # a: the four tripeptides and their aromatic sites (drawing units of 0.6114 in, as in the v0.22 design panel)
    unit = half / 5.6
    a = box(x0, top1, half, h1, units=(5.6, h1 / unit))
    letter(a, "a", "Peptides and their two aromatic sites", dx=5, dy=-15)
    cols = (1.42, 2.22, 3.02)
    for x, i in zip(cols, (1, 2, 3)):
        a.text(x, 2.86, str(i), ha="center", va="center", fontsize=7.5, color=MUTED)
    for (seq, colour), y in zip((("KWW", PURPLE), ("WKW", GREEN), ("WFD", PURPLE), ("WDF", GREEN)), (2.52, 2.12, 1.58, 1.18)):
        a.text(0.34, y, seq, va="center", fontweight="bold", color=colour, fontsize=8.5)
        for ch, x in zip(seq, cols):
            aromatic = ch in "WF"
            a.add_patch(Rectangle((x - 0.29, y - 0.145), 0.58, 0.29, facecolor=SITE_BG if aromatic else NEUTRAL_BG,
                                  edgecolor=SITE if aromatic else "#aeb7c0", lw=0.7))
            a.text(x, y, ch, ha="center", va="center", color=SITE if aromatic else INK,
                   fontweight="bold" if aromatic else "normal", fontsize=8.5)
    indole(a, 4.62, 2.30)
    phenyl(a, 4.69, 1.26)
    a.text(5.12, 1.86, "W", ha="center", fontsize=8.5, color=SITE, fontweight="bold")
    a.text(5.12, 0.80, "F", ha="center", fontsize=8.5, color=SITE, fontweight="bold")
    a.text(0.34, 0.56, "K   –(CH₂)₄–NH₃⁺", fontsize=7.5, va="center")
    a.text(0.34, 0.24, "D   –CH₂–COO⁻", fontsize=7.5, va="center")

    # b: 24 biased + 8 unrestrained molecules and the two distance bands of each mixture (units: inches)
    b = box(x0 + half + gut, top1, half, h1)
    letter(b, "b", "Bias on every copy of one component", dx=5, dy=-15)
    b.add_patch(Rectangle((0.42, 1.05), 2.58, 0.80, lw=0.8, edgecolor="#6f7b88", facecolor="#f8fafc"))
    for j in range(4):
        for i in range(8):
            xy = (0.42 + 0.20 + i * 0.3114, 1.72 - j * 0.18)
            if j < 3:
                b.add_patch(Circle(xy, 0.058, fc=PURPLE, ec=INK, lw=0.35))
            else:
                b.add_patch(Rectangle((xy[0] - 0.052, xy[1] - 0.052), 0.104, 0.104, fc=GREEN, ec=INK, lw=0.35))
    b.add_patch(Circle((0.50, 0.87), 0.05, fc=PURPLE, ec=INK, lw=0.35))
    b.text(0.61, 0.87, "24 biased", va="center", fontsize=7.5, color=PURPLE, fontweight="bold")
    b.add_patch(Rectangle((1.62, 0.825), 0.09, 0.09, fc=GREEN, ec=INK, lw=0.35))
    b.text(1.77, 0.87, "8 unrestrained", va="center", fontsize=7.5, color=GREEN, fontweight="bold")
    b.text(1.16, 0.62, "band of its ring-centre distance (nm)", fontsize=7, color=MUTED, va="center")
    for y, (sx, sy, near, far) in zip((0.42, 0.20), (("WFD", "WDF", "near  ≤ 0.60", "separated  0.70–0.95"),
                                                      ("KWW", "WKW", "short  0.50–0.75", "middle  0.85–1.00"))):
        b.text(0.16, y, sx, fontsize=8, color=PURPLE, fontweight="bold", va="center")
        b.text(0.56, y, "+", fontsize=8, color=MUTED, va="center")
        b.text(0.70, y, sy, fontsize=8, color=GREEN, fontweight="bold", va="center")
        b.text(1.16, y, near, fontsize=7.5, va="center")
        b.text(2.16, y, far, fontsize=7.5, va="center")

    # c-f: renders written by plate_panels.py; one crop per pair of images keeps one scale within c,d and within e,f
    crop_cd = content_box(("conformer_separated.png", "conformer_near.png"), 30)
    crop_ef = content_box(("pair_wdf_two_to_one.png", "pair_joint_three_edges.png"), 30)
    tiles = (("c", f'Separated, {context["conformers"]["separated"]["ring_center_distance_nm"]:.2f} nm',
              "conformer_separated.png", crop_cd),
             ("d", f'Near, {context["conformers"]["near"]["ring_center_distance_nm"]:.2f} nm', "conformer_near.png", crop_cd),
             ("e", "Partner only", "pair_wdf_two_to_one.png", crop_ef),
             ("f", "Joint, three edges", "pair_joint_three_edges.png", crop_ef))
    assert [q["registered_mask"] for q in context["pairs"]] == [12, 14]
    row2 = []
    for k, (code, title, name, crop) in enumerate(tiles):
        ax = box(x0 + k * pitch, top2, wide, h2)
        letter(ax, code, title, dx=5, dy=-15)
        array = picture(name, crop)
        width = 1.34 if k < 2 else 1.58
        height = width * array.shape[0] / array.shape[1]
        place(ax, array, (wide - width) / 2, (h2 - 0.30 - height) / 2 + 0.03, width)
        row2.append(ax)
    row2[0].text(0.08, 0.09, "WFD", fontsize=7.5, color=PURPLE, fontweight="bold", va="center")
    row2[2].text(0.08, 0.09, "WFD", fontsize=7.5, color=PURPLE, fontweight="bold", va="center")
    row2[2].text(0.42, 0.09, "WDF", fontsize=7.5, color=GREEN, fontweight="bold", va="center")

    # g: the fifteen layouts of one contacting unlike pair and the classes each quantity counts
    g = box(x0, top3, W_IN - 2 * x0, h3)
    letter(g, "g", "The 15 layouts of a contacting pair and what each quantity counts", dx=5, dy=-15)
    icon_pitch, group_gap, start = 0.262, 0.150, 2.14
    y_icon, y_head = 1.66, 1.985
    spans, x = {}, start
    for name, masks in CLASSES:
        left = x
        for mask in masks:
            layout_icon(g, x + icon_pitch / 2, y_icon, mask)
            x += icon_pitch
        spans[name] = (left, x)
        g.text((left + x) / 2, y_head, name, ha="center", va="center", fontsize=7.5, linespacing=1.05)
        x += group_gap
    assert abs(x - group_gap - (W_IN - 2 * x0 - 0.10)) < 0.02
    # key
    g.plot(0.20, 1.97, marker="o", ms=4.8, mfc=PURPLE, mec=PURPLE, ls="none")
    g.text(0.36, 1.97, "ring of the biased peptide, X", fontsize=7.5, va="center")
    g.plot(0.20, 1.80, marker="s", ms=4.3, mfc=GREEN, mec=GREEN, ls="none")
    g.text(0.36, 1.80, "ring of its partner, Y", fontsize=7.5, va="center")
    g.plot(0.145, 1.63, marker="o", ms=4.8, mfc="white", mec=PURPLE, mew=0.85, ls="none")
    g.plot(0.255, 1.63, marker="s", ms=4.3, mfc="white", mec=GREEN, mew=0.85, ls="none")
    g.text(0.36, 1.63, "ring with no edge", fontsize=7.5, va="center")
    g.plot([0.13, 0.27], [1.46, 1.46], color=INK, lw=0.95, solid_capstyle="round")
    g.text(0.36, 1.46, "edge (mapped beads ≤ 0.60 nm)", fontsize=7.5, va="center")

    def bar(y, first, last, colour, height=0.105):
        left, right = spans[first][0] + 0.02, spans[last][1] - 0.02
        g.add_patch(FancyBboxPatch((left, y - height / 2), right - left, height,
                                   boxstyle=f"round,pad=0,rounding_size={height / 2}", fc=colour, ec="none", zorder=3))

    def band(y, first, last, height=0.19):
        left, right = spans[first][0] - 0.02, spans[last][1] + 0.02
        g.add_patch(FancyBboxPatch((left, y - height / 2), right - left, height,
                                   boxstyle="round,pad=0,rounding_size=0.04", fc=PALE, ec="none", zorder=1))

    first, last = CLASSES[0][0], CLASSES[-1][0]
    rows = (("X₂", "biased peptide uses both rings"), ("Y₂", "partner uses both rings"),
            ("M", "both use both rings (joint)"), ("Δ′", "partner only − biased only"),
            ("R", "second partner ring, given a bridge"))
    ys = [1.13 - 0.245 * k for k in range(5)]
    for (symbol, gloss), y in zip(rows, ys):
        g.text(0.14, y, symbol, fontsize=8.5, fontweight="bold", va="center")
        g.text(0.40, y, gloss, fontsize=7.5, va="center")
        band(y, "three\nedges" if symbol == "R" else first, last)
    bar(ys[0], "two\ndisjoint", "biased\nonly", PURPLE)
    bar(ys[1], "partner\nonly", "four\nedges", GREEN)
    bar(ys[2], "two\ndisjoint", "four\nedges", INK)
    bar(ys[3], "partner\nonly", "partner\nonly", GREEN, height=0.16)
    bar(ys[3], "biased\nonly", "biased\nonly", PURPLE, height=0.16)
    for name, sign in (("partner\nonly", "+"), ("biased\nonly", "−")):
        g.text(sum(spans[name]) / 2, ys[3], sign, color="white", fontsize=7.5, fontweight="bold", ha="center",
               va="center", zorder=4)
    bar(ys[4], "three\nedges", "four\nedges", INK)

    gate(p.fig, "figure1", [("", True, dict(axes=[a, b, *row2, g], panel_ids=list("abcdefg"),
                                            row_groups=[["a", "b"], ["c", "d", "e", "f"]],
                                            column_groups=[["a", "c"], ["b", "e"]],
                                            exemptions=[dict(panels=["a", "b", "c", "e"], checks=["column"],
                                                             reason="a and b each span two of the four lower tiles; "
                                                                    "only their left edges are shared, checked by label-x")]))])
    save(p.fig, "figure1")


# ------------------------------------------------------------------------------------------------ Figure 2

def figure2():
    import core_figures as cf
    binding = cf.load(cf.CI / "ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json")["result_sha256"]
    res, values = (cf.bound(cf.CI, f"direction/{k}.json", binding[f"direction/{k}.json"]) for k in ("RESULTS", "VALUES"))
    main = res["primary"]
    starts = res["start_order"]
    assert starts == ["A p1", "A p2", "A p3", "B p1", "B p2", "B p3"] and len(values["runs"]) == 24
    p = Plate(2.50)
    left, right, gutter, top, height = 0.62, 0.08, 0.22, 0.33, 1.70
    width = (W_IN - left - right - 2 * gutter) / 3
    axes = [p.axes(left + k * (width + gutter), top, width, height) for k in range(3)]
    offsets = np.linspace(-0.10, 0.10, 6)
    ticks = [-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15, 0.20]
    for ax, code, conf in zip(axes, "ab", cf.CONFIGS):
        colour, marker = MODEL[conf]
        natural = main["reference"]["values"][conf]
        arm = {}
        for key in ("far", "near"):
            rows = {f'{r["batch"]} p{r["packing"]}': r for r in values["runs"] if (r["configuration"], r["arm"]) == (conf, key)}
            assert set(rows) == set(starts)
            arm[key] = [rows[n]["windows"]["main"]["delta_prime"] for n in starts]
        tau = main["question1"][conf]["tau"]
        assert np.allclose(np.subtract(arm["near"], arm["far"]), tau, atol=1e-14) and max(tau) < 0
        for off, s, n in zip(offsets, arm["far"], arm["near"]):                # the same parent start in both arms
            ax.plot([1 + off, 2 + off], [s, n], color=colour, lw=0.55, alpha=0.55, zorder=2)
        for x, row in enumerate((natural, arm["far"], arm["near"])):
            ax.plot(x + offsets, row, ls="none", marker=marker, ms=3.4, mfc="white", mec=colour, mew=0.8, zorder=3)
            ax.plot(x + 0.27, mean(row), ls="none", marker=marker, ms=5.6, mfc=colour, mec=colour, zorder=4)
        letter(ax, code, conf)
    ax = axes[2]
    gaps = [main["reference"]["G_U"], main["question2"]["far"]["G_arm"], main["question2"]["near"]["G_arm"]]
    for x, g in enumerate(gaps):
        v = g["value"]
        ax.errorbar(x, v, yerr=[[v - g["lo"]], [g["hi"] - v]], color=INK, capsize=2.4, capthick=0.9, marker="D", ms=4.6,
                    lw=1.15, zorder=3)
    letter(ax, "c", "AA-F − AA-C")
    for k, ax in enumerate(axes):
        ax.axhline(0, color=MUTED, lw=0.75, ls=DASH, zorder=1)
        ax.set(xlim=(-0.42, 2.52), ylim=(-0.18, 0.212), xticks=[0, 1, 2], yticks=ticks)
        ax.set_xticklabels(["None", "Separated", "Near"])
        ax.set_xlabel("Bias on WFD ring distance", labelpad=3)
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
        ax.set_yticklabels([("%.2f" % t).replace("-", "−") for t in ticks] if k == 0 else [])
        if k:
            ax.tick_params(axis="y", length=0)
            ax.spines["left"].set_visible(False)
    axes[0].set_ylabel("Δ′  (WDF-only − WFD-only share)", labelpad=3)
    gate(p.fig, "figure2", [("", True, dict(axes=axes, panel_ids=list("abc"), row_groups=[["a", "b", "c"]]))])
    save(p.fig, "figure2")


# ------------------------------------------------------------------------------------------------ Figure 3

def figure3():
    from mixture_counts import FORCEFIELDS, PAIRS, STARTS, interval, paired_effects, read_local
    arms, _ = read_local()
    effects = paired_effects(arms)
    p = Plate(4.36)
    left, right, gutter, width_total = 1.00, 0.10, 0.26, W_IN
    width = (width_total - left - right - gutter) / 2
    tops, height = (0.33, 2.33), 1.55
    panels = (("a", "Biased peptide uses both rings (X₂)", "X2"), ("b", "Partner uses both rings (Y₂)", "Y2"),
              ("c", "Difference, X₂ − Y₂", "X_minus_Y"), ("d", "Joint: both use both rings (M)", "M"))
    groups = [(pair, cfg) for pair in PAIRS for cfg in FORCEFIELDS]
    levels = (3.3, 2.48, 1.27, 0.45)
    axes = []
    for k, (code, title, metric) in enumerate(panels):
        ax = p.axes(left + (k % 2) * (width + gutter), tops[k // 2], width, height)
        axes.append(ax)
        letter(ax, code, title)
        rows_axis(ax)
        ax.set(xlim=(-14, 34), ylim=(0, 3.85), xticks=(-10, 0, 10, 20, 30), yticks=[])
        ax.axvline(0, color=MUTED, lw=0.75, ls=DASH, zorder=0)
        ax.axhline(1.89, color=GRID, lw=0.7, zorder=0)
        for (pair, cfg), y in zip(groups, levels):
            v = [effects[pair, cfg, st][metric] for st in STARTS]
            assert -14 < min(v) and max(v) < 34
            mu, lo, hi = interval(v)
            colour, marker = MODEL[cfg]
            for i, x in enumerate(v):                                  # fixed start order, not sorted by outcome
                ax.plot(x, y - 0.13 + (i - 2.5) * 0.034, marker=marker, ms=3.2, ls="none", mfc="white", mec=colour, mew=0.75)
            ax.errorbar(mu, y + 0.15, xerr=[[mu - lo], [hi - mu]], color=colour, fmt=marker, ms=4.6, elinewidth=1.2,
                        capsize=2.0, capthick=0.9, zorder=3)
            if k % 2 == 0:
                ax.text(-0.035, y + 0.02, cfg, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.5,
                        color=colour)
                if cfg == "AA-C":
                    ax.text(-0.035, y + 0.47, pair, transform=ax.get_yaxis_transform(), ha="right", va="center",
                            fontsize=8, fontweight="bold")
        if k // 2 == 0:
            ax.set_xticklabels([])
    p.text(left + width + gutter / 2, p.h - 0.11, "Change in share of contacting unlike pair–times (percentage points)",
           ha="center", va="center", fontsize=8)
    gate(p.fig, "figure3", [("", True, dict(axes=axes, panel_ids=list("abcd"), row_groups=[["a", "b"], ["c", "d"]],
                                            column_groups=[["a", "c"], ["b", "d"]]))])
    save(p.fig, "figure3")


# ------------------------------------------------------------------------------------------------ Figure 4

def figure4():
    from mixture_counts import BINS, FORCEFIELDS, STARTS, natural_points, read_local
    _, nat = read_local()
    data = natural_points(nat)
    p = Plate(2.86)
    left, right, gutter, top, height = 1.10, 0.10, 0.22, 0.33, 2.04
    width = (W_IN - left - right - 2 * gutter) / 3
    ys = (3, 2, 1, 0)
    axes = []
    for col, (code, title) in enumerate((("a", "Where the contacts are"), ("b", "Only WFD uses both rings"),
                                         ("c", "Only WDF uses both rings"))):
        ax = p.axes(left + col * (width + gutter), top, width, height)
        axes.append(ax)
        letter(ax, code, title)
        rows_axis(ax)
        ax.set_ylim(-0.46, 3.46)
        ax.set_yticks(ys, ["< 0.60", "0.60 – < 0.70", "0.70 – < 0.95", "≥ 0.95"] if col == 0 else [])
        if col == 0:
            ax.set_ylabel("WFD ring-centre distance (nm)", labelpad=6)
            ax.set(xlim=(-2, 100), xticks=(0, 25, 50, 75, 100))
            ax.set_xlabel("Share of all unlike contacts (%)", labelpad=3)
        else:
            ax.set(xlim=(-1, 36), xticks=(0, 10, 20, 30))
            ax.set_xlabel("Share within the band (%)", labelpad=3)
        ax.tick_params(axis="y", pad=5)
        for y in (0.5, 1.5, 2.5):
            ax.axhline(y, color=GRID, lw=0.65, zorder=0)
        for b, y in zip(BINS, ys):
            for cfg, offset in zip(FORCEFIELDS, (0.21, -0.18)):
                colour, marker = MODEL[cfg]
                v = [data[cfg, st, b][col] for st in STARTS]
                for i, x in enumerate(v):
                    ax.plot(x, y + offset - 0.075 + (i - 2.5) * 0.029, ls="none", marker=marker, ms=3.0, mfc="white",
                            mec=colour, mew=0.7)
                ax.plot(mean(v), y + offset + 0.08, marker=marker, ms=5.0, ls="none", mfc=colour, mec=colour)
    handles = [Line2D([], [], ls="none", marker=m, ms=5, color=c, label=cfg) for cfg, (c, m) in MODEL.items()]
    axes[0].legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 0.0), handletextpad=0.2, borderaxespad=0.3,
                   labelspacing=0.35, handlelength=1.0)
    gate(p.fig, "figure4", [("", True, dict(axes=axes, panel_ids=list("abc"), row_groups=[["a", "b", "c"]]))])
    save(p.fig, "figure4")


# ------------------------------------------------------------------------------------------------ Figure 5

def figure5():
    import figure5_physical as f5
    e7, kw = f5.tables()
    style()                                             # figure5_physical sets its own rcParams when imported
    p = Plate(2.86)
    left, top, height = 0.98, 0.33, 2.04
    gut_ab, gut_bc = 0.93, 0.22
    width = (W_IN - left - gut_ab - gut_bc - 0.09) / 3
    xs = (left, left + width + gut_ab, left + 2 * width + gut_ab + gut_bc)
    assert xs[2] + width < W_IN - 0.05
    axes = [p.axes(x, top, width, height) for x in xs]
    for ax, code, title in zip(axes, "abc", ("Five springs removed", "Torsion in CG range", "A shared neighbour")):
        letter(ax, code, title)
        rows_axis(ax)
        ax.set_ylim(-0.65, 3.65)

    def marks(ax, vals, y, colour, shape):
        offsets = (-0.10, 0, 0.10) if len(vals) == 3 else (-0.225, -0.135, -0.045, 0.045, 0.135, 0.225)
        base, summit = (-0.13, 0.14) if len(vals) == 3 else (-0.18, 0.23)
        grow = 1.15 if shape == "h" else 1.0
        for v, off in zip(vals, offsets):              # open starts and filled mean on separate rows
            ax.plot(v, y + base + off, marker=shape, ls="none", ms=3.3 * grow, mfc="white", mec=colour, mew=0.75)
        ax.plot(mean(vals), y + summit, marker=shape, ls="none", ms=5.0 * grow, mfc=colour, mec=colour)

    ax = axes[0]
    ax.set(xlim=(-0.108, 0.135), xticks=(-0.10, 0, 0.10), yticks=(3, 2, 1, 0))
    ax.set_yticklabels(["Backbone", "Aromatic sites", "Backbone", "Aromatic sites"])
    ax.set_xticklabels(["−0.10", "0", "0.10"])
    ax.set_xlabel("Change in mean distance (nm)", labelpad=3)
    ax.tick_params(axis="y", pad=5)
    ax.axvline(0, color=MUTED, lw=0.75, ls=DASH, zorder=0)
    ax.axhline(1.5, color=GRID, lw=0.7, zorder=0)
    for seq, y in zip(f5.SEQS, (3, 1)):
        ax.text(-0.045, y + 0.50, seq, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8,
                fontweight="bold")
        for i, name in enumerate(("B", "d")):
            marks(ax, e7[seq, name], y - i, CG, "h")
    labels = ("CG, terms on", "CG, terms off", "AA-C", "AA-F")
    shapes = {"M3-A": (CG, "D"), "M3-OFF": (CG, "^"), "AA-C": MODEL["AA-C"], "AA-F": MODEL["AA-F"]}
    for ax, col, xlabel in ((axes[1], "reference_angle", "KWW peptide–frames (%)"),
                            (axes[2], "common_partner", "KWW peptide–frames (%)")):
        ax.set(xlim=(-7, 106), xticks=(0, 25, 50, 75, 100), yticks=(3, 2, 1, 0))
        ax.set_yticklabels(labels if ax is axes[1] else [])
        ax.set_xlabel(xlabel, labelpad=3)
        ax.tick_params(axis="y", pad=5)
        ax.axhline(1.5, color=GRID, lw=0.7, zorder=0)
        for model, y in zip(f5.MODELS, (3, 2, 1, 0)):
            marks(ax, kw[model, col], y, *shapes[model])
    for tick, model in zip(axes[1].get_yticklabels(), f5.MODELS):
        tick.set_color(shapes[model][0] if model.startswith("AA") else INK)
    gate(p.fig, "figure5", [("", True, dict(axes=axes, panel_ids=list("abc"), row_groups=[["a", "b", "c"]],
                                            exemptions=[dict(panels=["a"], checks=["horizontal-gutter"],
                                                             reason="the a-b gutter carries the model labels shared by b and c; "
                                                                    "b and c need none between them")]))])
    save(p.fig, "figure5")


# ------------------------------------------------------------------------------------------------ Figure 6

def figure6():
    from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
    import formation as fm
    import n200_and_transfer as n2
    root = next(path for path in PAPER.parents if (path / n2.REL).is_dir())
    rows = n2.data(root / n2.REL)
    # The two disjoint-edge layouts (SAME, CROSS) also use both sites on
    # both molecules. Keep the original three- or four-edge subset visible.
    archive = json.loads(n2.pinned(root / n2.REL / "RESULTS.json", n2.PINS["RESULTS.json"]))
    part, = [q for q in archive["parts"] if "earlier WFD term-operation four-cell design" in q["label"]]
    all_cells = {(r["cell"], r["batch"], r["metric"]): r["values"]
                 for r in part["corner_summaries"] if r["lag_ns"] == 1 and r["window"] == "primary"}
    cellmap = {"Neither":"X|X", "Neighbours only":"X|Y", "Target only":"Y|X", "Both":"Y|Y"}
    printed = {}
    for line in (PAPER / "tables" / "si_table_S4a_wfd_rows.md").read_text().splitlines():
        if not line.startswith("| WFD |"):
            continue
        fields = [f.strip() for f in line.strip("|").split("|")]
        if len(fields) != 6 or fields[1] not in cellmap:
            continue
        printed.setdefault(cellmap[fields[1]], []).append(fields[2:])
    # Table S4a prints every arm twice: the four exclusive multi-edge classes, then the totals M, X2, Y2.
    assert set(printed) == set(cellmap.values()) and all(len(v) == 2 for v in printed.values())
    for c, (classes, totals) in printed.items():
        for idx, b in enumerate(("A","B")):
            parts = {m: all_cells[c,b,"q."+m] for m in ("SAME","CROSS","E3","E4")}
            assert all(len(v) == 3 for v in parts.values())
            disjoint = 100 * mean(s + x for s, x in zip(parts["SAME"], parts["CROSS"]))
            m = 100 * mean(sum(s) for s in zip(*parts.values()))
            target, partner, e34 = rows[c,b]
            assert 0 <= e34 <= m <= 100 and abs(disjoint + e34 - m) < 1e-9
            shown = lambda col: float(col.split("/")[idx])
            assert all(abs(val - shown(col)) < .051 for val, col in zip((target, partner, disjoint, e34), classes))
            assert all(abs(val - shown(col)) < .051 for val, col in zip((m, target + m, partner + m), totals[:3]))
            rows[c,b] = (target, partner, e34, m)
    time_ns, curves, pins, _ = fm.load_curves()
    assert len(pins) == 18
    snaps = json.loads((PANELS / "figure6_snapshots.json").read_text())
    counts = {(s["seq"], s["arm"]): s["n"] for s in snaps["scenes"]}
    assert counts == {("KWW", "A"): 375, ("KWW", "H"): 142, ("KWW", "OFF"): 198,
                      ("WFD", "A"): 472, ("WFD", "H"): 203, ("WFD", "OFF"): 333}
    style()
    crop = content_box([f"cg_{seq}_{arm}.png" for seq in ("KWW", "WFD") for arm in fm.ARMS], 18)
    # geometry (inches from the top-left corner)
    icon_dx, icon_dy, icon_pitch = 0.052, 0.042, 0.215     # layout icons between the row labels of a and its axes
    icon_w = 2 * icon_pitch + 2 * icon_dx + 0.08
    label_w = 1.86                                          # rows are named by the sites each molecule of a contact uses
    f_left, f_gut, f_h = label_w + icon_w, 0.26, 0.86
    f_w = (W_IN - f_left - 0.10 - f_gut) / 2
    f_tops = (0.50, 0.50 + f_h + 0.24)
    t_left, t_w = 0.56, 2.06
    s_left, s_gap = t_left + t_w + 0.28, 0.05
    tile_w = (W_IN - 0.03 - s_left - 2 * s_gap) / 3
    tile_h = tile_w * (crop[3] - crop[1]) / (crop[2] - crop[0])
    key_pt = 12.0                       # one line for the A / H / OFF key between the title of b and its axes
    r_top = f_tops[1] + f_h + 0.80 + key_pt / 72
    r_tops = (r_top, r_top + tile_h + 0.36)
    p = Plate(r_tops[1] + tile_h + 0.46)
    assert s_left + 3 * tile_w + 2 * s_gap < W_IN - 0.02

    # a: target and neighbours, 2 x 2
    cells = (("X|X", "Neither"), ("X|Y", "The 199 neighbours"), ("Y|X", "The target"), ("Y|Y", "Target and neighbours"))
    facets = []
    for k, (cell, title) in enumerate(cells):
        ax = p.axes(f_left + (k % 2) * (f_w + f_gut), f_tops[k // 2], f_w, f_h)
        facets.append(ax)
        rows_axis(ax)
        ax.set(xlim=(-0.8, 31), ylim=(-0.5, 3.5), xticks=[0, 10, 20, 30], yticks=[3, 2, 1, 0])
        ax.set_yticklabels(["Target: 2 sites; partner: 1", "Target: 1 site; partner: 2", "Both: 2 sites each (3 or 4 edges)",
                            "Both: 2 sites each (all, M)"] if k % 2 == 0 else [])
        ax.tick_params(axis="y", pad=4 + (icon_w + 0.04) * 72)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.text(0, 1, title, transform=ax.transAxes + ScaledTranslation(0, 3 / 72, p.fig.dpi_scale_trans), ha="left",
                va="bottom", fontsize=7.5, fontweight="bold")
        if k // 2 == 0:
            ax.set_xticklabels([])
        for batch, off, shape, fill in (("A", 0.13, "o", INK), ("B", -0.13, "^", "white")):
            ax.plot(rows[cell, batch], [3 + off, 2 + off, 1 + off, off], ls="none", marker=shape, ms=4.3, mfc=fill, mec=INK, mew=0.8,
                    zorder=4)
    # one layout of every class a row counts, drawn as in Figure 1g (circles: sites of the target; squares: sites of a
    # neighbour). The two joint rows share their first two icons: all joint use = three or four edges + two disjoint edges.
    row_masks = {3: (5,), 2: (3,), 1: (11, 15), 0: (11, 15, 9)}
    for top in f_tops:
        ov = p.axes(f_left - icon_w - 0.07, top, icon_w, f_h)
        ov.set(xlim=(0, icon_w), ylim=(0, f_h))
        ov.set_axis_off()
        for value, masks in row_masks.items():
            for c, mask in enumerate(masks):
                layout_icon(ov, 0.04 + icon_dx + c * icon_pitch, (value + 0.5) / 4 * f_h, mask, dx=icon_dx, dy=icon_dy, scale=0.78,
                            clip=False)
    letter(facets[0], "a", "Orientation terms removed on (WFD, 200 peptides):", dx=-(f_left - t_left) * 72, dy=19)
    p.text(f_left + f_w + f_gut / 2, f_tops[1] + f_h + 0.35, "Share of the target’s contacts (%)", ha="center", va="center",
           fontsize=8)
    p.fig.legend(handles=[Line2D([], [], marker=m, ms=4.6, ls="none", color=INK, mfc=fc, label=f"Batch {b}")
                          for m, b, fc in (("o", "A", INK), ("^", "B", "white"))],
                 loc="upper right", bbox_to_anchor=(1 - 0.08 / W_IN, 1 - 0.10 / p.h), ncol=2, columnspacing=1.0,
                 handlelength=1.0, handletextpad=0.25, borderaxespad=0)

    # b, c: largest-component fraction; d: start 2 at 150.5 ns
    index = int(np.flatnonzero(time_ns == snaps["time_ns"]).item())
    traces, tiles = [], []
    for r, (seq, code) in enumerate((("KWW", "b"), ("WFD", "c"))):
        ax = p.axes(t_left, r_tops[r], t_w, tile_h)
        traces.append(ax)
        ax.axvline(snaps["time_ns"], color=MUTED, lw=0.7, ls=":", zorder=3)
        for arm in fm.ARMS:
            colour, dash = ARM[arm]
            for trace in curves[seq][arm]:
                ax.plot(time_ns, trace, color=colour, ls=dash, lw=0.6, alpha=0.40, zorder=2)
            ax.plot(time_ns, curves[seq][arm].mean(axis=0), color=colour, ls=dash, lw=1.7, zorder=4)
            value = curves[seq][arm][1, index]
            assert abs(600 * value - counts[seq, arm]) < 1e-9
            ax.plot(snaps["time_ns"], value, marker="o", ms=4.8, mfc="white", mec=colour, mew=1.0, ls="none", zorder=5)
        ax.set(xlim=(0, 350), ylim=(0, 1.02), xticks=[0, 100, 200, 300], yticks=[0, 0.5, 1])
        ax.set_yticklabels(["0", "0.5", "1"])
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
        letter(ax, code, f"{seq}, 600 peptides", dy=6.0 + (key_pt if r == 0 else 0.0))
        if r == 0:
            ax.set_xticklabels([])
            # line key directly under the title of b; it also serves c
            ax.legend(handles=[Line2D([], [], color=ARM[a][0], ls=ARM[a][1], lw=1.7, label=a) for a in fm.ARMS],
                      loc="lower left", bbox_to_anchor=(0, 1),
                      bbox_transform=ax.transAxes + ScaledTranslation(0, 1.5 / 72, p.fig.dpi_scale_trans),
                      ncol=3, handlelength=2.4, handletextpad=0.4, columnspacing=1.4, borderaxespad=0, borderpad=0,
                      labelcolor="linecolor", prop=dict(weight="bold", size=8))
        else:
            ax.set_xlabel("Time (ns)", labelpad=3)
        for c, arm in enumerate(fm.ARMS):
            im = p.axes(s_left + c * (tile_w + s_gap), r_tops[r], tile_w, tile_h)
            im.imshow(picture(f"cg_{seq}_{arm}.png", crop), interpolation="antialiased")
            im.set_axis_off()
            # each frame names its own arm (in the colour of its curve) and the size of its largest component
            tag = HPacker(children=[TextArea(arm, textprops=dict(color=ARM[arm][0], fontweight="bold", fontsize=7.5)),
                                    TextArea(f"{counts[seq, arm]} of 600", textprops=dict(color=INK, fontsize=7.5))],
                          align="baseline", pad=0, sep=3)
            im.add_artist(AnnotationBbox(tag, (0.5, -0.03), xycoords=im.transAxes, box_alignment=(0.5, 1.0),
                                         frameon=False, pad=0, annotation_clip=False))
            tiles.append(im)
    letter(tiles[0], "d", dy=6.0 + key_pt)
    p.text(0.13, (r_tops[0] + r_tops[1] + tile_h) / 2, "Largest-component fraction", rotation=90, rotation_mode="anchor",
           ha="center", va="center", fontsize=8)
    lettered = dict(axes=[facets[0], *traces, tiles[0]], panel_ids=["a", "b", "c", "d"], column_groups=[["b", "c"]],
                    row_groups=[["b", "d"]])
    ids = ["a1", "a2", "a3", "a4", "b", "c", "d1", "d2", "d3", "d4", "d5", "d6"]
    grid = dict(axes=[*facets, *traces, *tiles], panel_ids=ids,
                row_groups=[["a1", "a2"], ["a3", "a4"], ["b", "d1", "d2", "d3"], ["c", "d4", "d5", "d6"]],
                column_groups=[["a1", "a3"], ["a2", "a4"], ["b", "c"], ["d1", "d4"], ["d2", "d5"], ["d3", "d6"]],
                exemptions=[dict(panels=["b", "c"], checks=["panel-width", "horizontal-gutter"],
                                 reason="each time course is wider than the three snapshot tiles of its row and is set "
                                        "apart from them; the tiles are equal and equally spaced")])
    gate(p.fig, "figure6", [("", True, lettered), (".grid", False, grid)])
    save(p.fig, "figure6")


# ------------------------------------------------------------------------------------------------ SI Figures S3, S6

def _transfer():
    import transfer as tr
    c, d1 = tr.load_pinned(tr.C_PATH, tr.C_SHA), tr.load_pinned(tr.D1_PATH, tr.D1_SHA)
    units, _, _ = tr.validate(c, d1)
    style()
    return tr, d1, units


def _pair(height=2.72):
    p = Plate(height)
    left, right, gutter, top, h = 0.66, 0.08, 0.62, 0.33, height - 0.33 - 0.50
    width = (W_IN - left - right - gutter) / 2
    return p, [p.axes(left + k * (width + gutter), top, width, h) for k in range(2)]


def figureS6():
    tr, _, units = _transfer()
    p, axes = _pair()
    ticks = [-0.15, -0.10, -0.05, 0, 0.05, 0.10]
    for k, (ax, comp) in enumerate(zip(axes, ("X24Y08", "X08Y24"))):
        for x, config in enumerate(tr.CONFIGS):
            colour, _ = MODEL[config]
            for batch, marker, centre in (("A", "o", -0.105), ("B", "^", 0.105)):
                u = units[(config.replace("-", "_"), comp, batch, "main")]
                for packing, value in enumerate(u["values"]):
                    ax.plot(x + centre + (packing - 1) * 0.052, value, ls="none", marker=marker, ms=4.8, mfc=colour,
                            mec="white", mew=0.5, zorder=3)
        ax.axhline(0, color=MUTED, lw=0.75, ls=DASH, zorder=1)
        ax.set(xlim=(-0.48, 1.48), ylim=(-0.15, 0.115), yticks=ticks)
        ax.set_yticklabels([("%.2f" % t).replace("-", "−") for t in ticks])
        ax.set_xticks([0, 1], tr.CONFIGS)
        for lab, config in zip(ax.get_xticklabels(), tr.CONFIGS):
            lab.set_color(MODEL[config][0])
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.set_ylabel("Δ′  (WDF-only − WFD-only share)", labelpad=3)
        letter(ax, "ab"[k], "24 WFD + 8 WDF" if comp == "X24Y08" else "8 WFD + 24 WDF")
    axes[0].legend(handles=[Line2D([], [], ls="none", marker=m, color=MUTED, ms=4.8, label=f"Batch {b}")
                            for b, m in (("A", "o"), ("B", "^"))],
                   loc="lower right", handletextpad=0.3, borderaxespad=0.2)
    gate(p.fig, "figureS6_rules", [("", True, dict(axes=axes, panel_ids=["a", "b"], row_groups=[["a", "b"]]))])
    save(p.fig, "figureS6_rules")


def figureS3():
    tr, d1, _ = _transfer()
    p, axes = _pair(2.90)
    names = {"six_parent_mean": "Constant", "layer_mean": "Range mean", "registered": "Fine cell"}
    ticks = [0, 0.04, 0.08, 0.12, 0.16]
    for k, (ax, window) in enumerate(zip(axes, ("main", "main_shift300"))):
        for x, (config, arm) in enumerate(tr.GROUPS):
            colour, _ = MODEL[config]
            g = d1["windows"][window]["groups"][config][arm]
            for key, _, marker, offset in tr.METHODS:
                ax.plot(x + offset, g["errors"]["on_support"][key]["rmse"], ls="none", marker=marker, ms=4.9,
                        mfc="white" if key == "six_parent_mean" else colour, mec=colour, mew=1.0, zorder=3)
        ax.set(xlim=(-0.48, 3.48), ylim=(0, 0.178), yticks=ticks)
        ax.set_yticklabels(["%.2f" % t for t in ticks])
        ax.set_xticks(range(4), [f"{config}\n{'near' if arm == 'near' else 'separated'}" for config, arm in tr.GROUPS])
        for lab, (config, _) in zip(ax.get_xticklabels(), tr.GROUPS):
            lab.set_color(MODEL[config][0])
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.set_axisbelow(True)
        ax.set_ylabel("RMSE of predicted Δ′", labelpad=3)
        letter(ax, "ab"[k], "10–299 ns" if window == "main" else "310–599 ns")
    axes[0].legend(handles=[Line2D([], [], ls="none", marker=m, mec=MUTED, mfc="white" if key == "six_parent_mean" else MUTED,
                                   ms=4.8, label=names[key]) for key, _, m, _ in tr.METHODS],
                   loc="upper left", ncol=3, handletextpad=0.2, columnspacing=0.9, borderaxespad=0.0)
    gate(p.fig, "figureS3_rmse", [("", True, dict(axes=axes, panel_ids=["a", "b"], row_groups=[["a", "b"]]))])
    save(p.fig, "figureS3_rmse")


FIGURES = {"1": figure1, "2": figure2, "3": figure3, "4": figure4, "5": figure5, "6": figure6, "S3": figureS3, "S6": figureS6}

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--only", choices=tuple(FIGURES))
    choice = cli.parse_args().only
    for name, draw in FIGURES.items():
        if choice in (None, name):
            draw()
