"""Figures 6 and 7: aromatic site participation and paired changes."""
from pathlib import Path
import json
import sys

sys.dont_write_bytecode = True
OUT = Path(__file__).resolve().parent
PAPER = OUT.parents[1]
HERE = PAPER / "figure_source"
QA = OUT
PANELS = HERE / "panels"
SRC = HERE.parents[1] / "paper2_core_figures" / "source"
sys.path.insert(0, str(SRC))
sys.path.insert(0, str(HERE))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image

from audit_panel_alignment import require_matplotlib_panel_alignment

W_IN = 178 / 25.4
INK, MUTED, GRID, FRAME, PALE = "#203347", "#546778", "#dbe2e7", "#8d9aa6", "#edf1f4"
MODEL = {"AA-C": ("#0072ad", "o"), "AA-F": ("#b34e11", "s")}        # the two atomistic configurations
PURPLE, GREEN = "#804799", "#08786b"                                   # biased peptide, unrestrained partner
CG = "#596876"                                                         # coarse-grained models
ARM = {"A": ("#203347", "-"), "H": ("#a23b72", (0, (5, 1.8))), "OFF": ("#8a6d00", (0, (1.3, 1.3)))}
SITE, SITE_BG, NEUTRAL_BG = "#23567d", "#e8f2fa", "#f0f1f3"
DASH = (0, (2.4, 2.4))


def style():
    matplotlib.rcdefaults()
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
                                           overlay_svg=QA / f"{stem}{suffix}.alignment.svg",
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


# ------------------------------------------------------------------------------------------------ Figure 6

EDGE_BITS = {1: (0, 0), 2: (0, 1), 4: (1, 0), 8: (1, 1)}       # mask bit -> (site of X, site of Y), 0 = first site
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


def figure6():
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
    letter(a, "a", "Aromatic sites", dx=5, dy=-15)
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
    letter(b, "b", "Ring-distance restraints", dx=5, dy=-15)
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
    b.text(1.16, 0.62, "Ring spacing (nm)", fontsize=7, color=MUTED, va="center")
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
    letter(g, "g", "Contact layouts", dx=5, dy=-15)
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
    g.text(0.36, 1.97, "X: biased peptide", fontsize=7.5, va="center")
    g.plot(0.20, 1.80, marker="s", ms=4.3, mfc=GREEN, mec=GREEN, ls="none")
    g.text(0.36, 1.80, "Y: partner", fontsize=7.5, va="center")
    g.plot(0.145, 1.63, marker="o", ms=4.8, mfc="white", mec=PURPLE, mew=0.85, ls="none")
    g.plot(0.255, 1.63, marker="s", ms=4.3, mfc="white", mec=GREEN, mew=0.85, ls="none")
    g.text(0.36, 1.63, "Unengaged site", fontsize=7.5, va="center")
    g.plot([0.13, 0.27], [1.46, 1.46], color=INK, lw=0.95, solid_capstyle="round")
    g.text(0.36, 1.46, "Edge (beads ≤ 0.60 nm)", fontsize=7.5, va="center")

    def bar(y, first, last, colour, height=0.105):
        left, right = spans[first][0] + 0.02, spans[last][1] - 0.02
        g.add_patch(FancyBboxPatch((left, y - height / 2), right - left, height,
                                   boxstyle=f"round,pad=0,rounding_size={height / 2}", fc=colour, ec="none", zorder=3))

    def band(y, first, last, height=0.19):
        left, right = spans[first][0] - 0.02, spans[last][1] + 0.02
        g.add_patch(FancyBboxPatch((left, y - height / 2), right - left, height,
                                   boxstyle="round,pad=0,rounding_size=0.04", fc=PALE, ec="none", zorder=1))

    first, last = CLASSES[0][0], CLASSES[-1][0]
    rows = (("X₂", "Both X sites"), ("Y₂", "Both Y sites"),
            ("M", "All four sites"), ("Δ′", "Y only − X only"),
            ("R", "Second Y site given a bridge"))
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

    gate(p.fig, "figure6", [("", True, dict(axes=[a, b, *row2, g], panel_ids=list("abcdefg"),
                                            row_groups=[["a", "b"], ["c", "d", "e", "f"]],
                                            column_groups=[["a", "c"], ["b", "e"]],
                                            exemptions=[dict(panels=["a", "b", "c", "e"], checks=["column"],
                                                             reason="a and b each span two of the four lower tiles; "
                                                                    "only their left edges are shared, checked by label-x")]))])
    save(p.fig, "figure6")


# ------------------------------------------------------------------------------------------------ Figure 7

def figure7():
    from mixture_counts import FORCEFIELDS, PAIRS, STARTS, interval, paired_effects, read_local
    arms, _ = read_local()
    effects = paired_effects(arms)
    p = Plate(4.36)
    left, right, gutter, width_total = 1.00, 0.10, 0.26, W_IN
    width = (width_total - left - right - gutter) / 2
    tops, height = (0.33, 2.33), 1.55
    panels = (("a", "Biased peptide (X₂)", "X2"), ("b", "Partner (Y₂)", "Y2"),
              ("c", "Difference, X₂ − Y₂", "X_minus_Y"), ("d", "Joint use (M)", "M"))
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
    p.text(left + width + gutter / 2, p.h - 0.11, "Change in two-site use among unlike contacts (percentage points)",
           ha="center", va="center", fontsize=8)
    gate(p.fig, "figure7", [("", True, dict(axes=axes, panel_ids=list("abcd"), row_groups=[["a", "b"], ["c", "d"]],
                                            column_groups=[["a", "c"], ["b", "d"]]))])
    save(p.fig, "figure7")

if __name__ == "__main__":
    figure6()
    figure7()
