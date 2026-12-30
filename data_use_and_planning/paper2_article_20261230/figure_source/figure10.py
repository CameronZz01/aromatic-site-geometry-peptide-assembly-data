"""Draw Figure 10."""
import csv
from itertools import product
from pathlib import Path
from statistics import mean

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parents[1] / "paper2_manuscript_v0.29.1/source/fig48"
INK, BLUE, RUST, MID = "#192F41", "#176791", "#B54D23", "#425C70"
GRID, RULE = "#E1E9EE", "#C7D5DF"
COLORS = {"AA-C": BLUE, "AA-F": RUST, "M3-A": MID, "M3-OFF": MID}
KWW = ("reference_angle", "common_partner", "no_partner")
WF = ("mapped_site_spacing_nm", "O_frame_weighted")
ROWS = tuple(product(("AA-C", "AA-F"), ("147", "300")))
W, H = 504, 356


def read(stem):
    with (DATA / (stem + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(record, center, values):
    summary = tuple(float(record[k]) for k in ("center", "lo", "hi"))
    np.testing.assert_allclose(summary, (center, min(values), max(values)),
                               rtol=0, atol=1e-12)
    return summary


def verify_data():
    kr, ks = read("kww_runs"), read("kww_percent")
    assert (len(kr), len(ks)) == (24, 12)
    ids, upper = {}, {}
    for model in COLORS:
        runs = [r for r in kr if r["model"] == model]
        assert len(runs) == 6 and all(r["peptide_frames"] == "9280" for r in runs)
        ids[model] = {(r["batch"], r["packing"]): r["packing_id"] for r in runs}
        assert set(ids[model]) == set(product("AB", "123"))
        for event in KWW:
            p = [100 * int(r[event + "_count"]) / int(r["peptide_frames"]) for r in runs]
            ref, = [r for r in ks if (r["model"], r["event"]) == (model, event)]
            upper[model, event] = check(ref, mean(p), p)
    assert ids["M3-A"] == ids["M3-OFF"]
    assert len({r["packing_id"] for r in kr}) == 18

    wr, ws = read("wfd_runs"), read("wfd_contrasts")
    assert len(wr) == len({r["run_id"] for r in wr}) == 48 and len(ws) == 16
    assert all(r["frames"] == "29001" for r in wr)
    lower = {}
    for (model, level), batch, metric in product(ROWS, "AB", WF):
        key = model, level, batch, metric
        ref, = [r for r in ws if (r["configuration"], r["nominal_mM"],
                                  r["batch"], r["metric"]) == key]
        assert ref["units"] == ("nm" if metric == WF[0] else "pp")
        scale = 1 if metric == WF[0] else 100
        x, y = [[float(r[metric]) * scale for r in wr
                 if (r["configuration"], r["nominal_peptide_mM"], r["batch"],
                     r["sequence"]) == (model, level, batch, seq)]
                for seq in ("WFD", "WDF")]
        assert len(x) == len(y) == 3
        diffs = [i - j for i, j in product(x, y)]
        lower[key] = check(ref, mean(x) - mean(y), diffs)
        assert min(diffs) > 0 if metric == WF[1] and model == "AA-C" else max(diffs) < 0
    return upper, lower


def label(f, x, y, text, size=9, color=INK, bold=False, align="left"):
    f.text(x / W, 1 - y / H, text, ha=align, va="center", fontsize=size,
           fontweight="bold" if bold else "normal", color=color)


def key(f, x, y, marker, hollow, text):
    f.add_artist(mpl.lines.Line2D([x/W], [1-y/H], transform=f.transFigure,
                 marker=marker, markersize=5.5, color=INK,
                 markerfacecolor="white" if hollow else INK, markeredgewidth=1))
    label(f, x + 8, y, text)


def panel(f, x, y, limits, ticks, axis, contrast=False):
    ax = f.add_axes([x/W, 1-(y+116)/H, 193/W, 116/H])
    ax.set(xlim=limits, ylim=(3.5, -.5), yticks=[], xticks=ticks)
    ax.spines[["left", "right", "top"]].set_visible(False)
    ax.spines["bottom"].set(color=MID, linewidth=.65)
    ax.tick_params(axis="x", labelsize=8.5, length=2.4, width=.65, colors=MID, pad=2.8)
    ax.set_xlabel(axis, labelpad=5, fontsize=9.1, color=INK)
    for t in ticks:
        zero = contrast and t == 0
        ax.axvline(t, color=MID if zero else GRID, lw=.95 if zero else .55, zorder=0)
    ax.axhline(1.5, color=RULE, lw=.75, zorder=0)
    return ax


def mark(ax, y, summary, color, marker, hollow=False, bar=False):
    center, lo, hi = summary
    if bar:
        ax.barh(y, center, height=.21, color=color, alpha=.15, zorder=1)
    ax.hlines(y, lo, hi, color=color, lw=1, zorder=2)
    ax.vlines([lo, hi], y-.09, y+.09, color=color, lw=.95, zorder=2)
    ax.plot(center, y, marker=marker, ms=5.4, mec=color, mew=1,
            mfc="white" if hollow else color, zorder=3)


def draw():
    upper, lower = verify_data()
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42,
                         "svg.fonttype": "none", "svg.hashsalt": "fig9",
                         "figure.facecolor": "white", "axes.facecolor": "white"})
    f = plt.figure(figsize=(W/72, H/72))
    for letter, x, y in (("a", 4, 9), ("b", 283, 9), ("c", 4, 193), ("d", 283, 193)):
        label(f, x, y, letter, 11.5, bold=True)
    label(f, 22, 9, "KWW", 9.5, bold=True)
    label(f, 55, 9, "147 mM  ·  All peptide–frames")
    label(f, 268, 9, "6 runs  ·  range", color=MID, align="right")
    key(f, 312, 9, "o", False, "≥1 shared partner")
    key(f, 420, 9, "s", True, "No partner")
    a, b = [panel(f, x, 23, (-4, 104), [0, 25, 50, 75, 100],
                  name + " (%)")
            for x, name in ((76, "Reference orientation"), (301, "Partner state"))]
    names = ("AA-C", "AA-F", "M3 retained", "M3 off")
    for i, (model, color) in enumerate(COLORS.items()):
        label(f, 67, 23 + 29*(i+.5), names[i], 9.4, color, True, "right")
        mark(a, i, upper[model, KWW[0]], color, "^")
        mark(b, i-.18, upper[model, KWW[1]], color, "o")
        mark(b, i+.18, upper[model, KWW[2]], color, "s", True)
        for ax, event, y in ((a, KWW[0], i), (b, KWW[2], i+.18)):
            p = upper[model, event][0]
            if 0 < p < 1:
                ax.annotate(f"{p:.2f}%", (p, y), xytext=(7, 0),
                            textcoords="offset points", va="center", color=MID,
                            fontsize=8.5)
    f.add_artist(mpl.lines.Line2D([4/W, 500/W], [1-176/H]*2,
                 transform=f.transFigure, color=RULE, lw=.65))
    label(f, 22, 193, "WFD − WDF", 9.5, bold=True)
    label(f, 268, 193, "Range of 3 × 3 differences", color=MID, align="right")
    key(f, 312, 193, "D", False, "Batch A")
    key(f, 420, 193, "D", True, "Batch B")
    c = panel(f, 76, 207, (-.25, .025), [-.2, -.15, -.1, -.05, 0],
              "Δ Site spacing (nm)", True)
    d = panel(f, 301, 207, (-16, 16), [-15, -10, -5, 0, 5, 10, 15],
              "Δ Sharing fraction in peptides with partners (pp)", True)
    for i, (model, level) in enumerate(ROWS):
        color = COLORS[model]
        if i % 2 == 0:
            label(f, 4, 207 + (i+1)*29, model, 9.4, color, True)
        label(f, 67, 207 + 29*(i+.5), level + " mM", 8.8, INK, align="right")
        for ax, metric in zip((c, d), WF):
            for batch, offset in (("A", -.18), ("B", .18)):
                mark(ax, i+offset, lower[model, level, batch, metric], color, "D",
                     hollow=batch == "B", bar=True)
    out = ROOT.parent / "figures"
    out.mkdir(exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        f.savefig(out / ("figure10." + ext), dpi=600)
    plt.close(f)


if __name__ == "__main__":
    draw()
