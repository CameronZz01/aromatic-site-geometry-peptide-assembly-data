#!/usr/bin/env python3
"""Aromatic dihedral strength and observation window, Figures 4 and S12.

Question: does the WFD response require complete removal of the term, and
how do the H−A cluster gaps evolve? A nonzero change (25 to 5) already
separates sharing from cluster size. Both mean gaps narrow but a KWW
packing goes the other way. Neither convergence nor equilibrium is assumed.
Quantitative grids: a–c, d (nm), share and lcc (%) at four coefficients;
d/e, mean cluster trajectories; f/g, matched changes (percentage points).
S12 shows the twelve constituent trajectories without averaging over starts.

Run with Python, NumPy, matplotlib and audit_panel_alignment on PYTHONPATH.
Output: 178 mm wide PDF, editable SVG and 600 dpi PNG, plus alignment QA.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation
import numpy as np

from audit_panel_alignment import require_matplotlib_panel_alignment

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Liberation Sans"]
OUT = Path(__file__).resolve().parent
QA = OUT / "qa"
SRC = OUT.parents[1] / "tables" / "p1"
SEQS, STARTS = ("WFD", "KWW"), (1, 2, 3)
LEVELS = (75, 25, 5, 0)
ARMS = {75: "A", 25: "k25", 5: "k5", 0: "H"}
BLOCKS = np.arange(0, 700, 50)
WINDOWS = ((50, 350), (500, 700))
WINDOW_NAMES = [f"{lo+.5}–{hi-.5} ns" for lo, hi in WINDOWS]
FIELDS = ("d", "share", "lcc")
WIDTH_MM = 178
WIDTH = WIDTH_MM
INK, MUTED, GRID, FRAME, PALE = "#203347", "#546778", "#dbe2e7", "#8d9aa6", "#edf1f4"
MEAN = "#AD4F10"
STYLES = {75: (INK, "-", "o"), 0: ("#a23b72", (0, (5, 1.8)), "s")}
plt.rcParams.update({
    "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "orientation-window", "font.size": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "axes.edgecolor": MUTED, "text.color": INK, "axes.labelcolor": INK,
    "ytick.color": INK, "xtick.color": INK, "legend.frameon": False,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.width": .65,
    "ytick.major.width": .65, "figure.facecolor": "white", "savefig.facecolor": "white",
})


def rows(name, count):
    with (SRC / (name + ".tsv")).open(encoding="utf-8") as file:
        records = list(csv.DictReader(file, delimiter="\t"))
    if len(records) != count:
        raise ValueError(f"Unexpected row count for {name}: {len(records)}")
    for r in records:
        for key in ("k", "start", "lo", "hi", "from_k", "to_k", "frames"):
            if key in r:
                r[key] = int(r[key])
        v = np.array([float(r[field]) for field in FIELDS])
        if not np.isfinite(v).all():
            raise ValueError(f"Nonfinite measurement in {name}")
        yield r, v


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=2e-10, rtol=0)


def inputs():
    frames, names = {}, {}
    for r, v in rows("frames", 10500):
        key = (r["seq"], r["k"], r["start"])
        run = frames.setdefault(key, [])
        if (r["N"] != "600" or r["arm"] != ARMS[r["k"]] or r["start"] not in STARTS
                or float(r["t_ns"]) != len(run) + .5 or r["run"] != names.setdefault(key, r["run"])
                or abs(int(r["largest"]) / 600 - v[2]) > 2e-10):
            raise ValueError(f"Frame identity, sampling or denominator: {key}")
        run.append(v)
    if len(set(names.values())) != 18:
        raise ValueError("Expected 12 endpoint trajectories and 6 intermediate trajectories")
    for seq in SEQS:
        for k in (LEVELS if seq == "WFD" else (75, 0)):
            for packing in STARTS:
                if len(frames[seq, k, packing]) != (700 if k in STYLES else 350):
                    raise ValueError("Incomplete trajectory")

    runs = {}
    for r, v in rows("run_windows", 276):
        seq, k, s, lo, hi = (r[f] for f in ("seq", "k", "start", "lo", "hi"))
        key = (seq, k, lo, hi, s)
        block = frames[seq, k, s][lo:hi]
        if (key in runs or r["run"] != names[seq, k, s] or r["arm"] != ARMS[k]
                or hi - lo != len(block) or len(block) != r["frames"]
                or v[0] <= 0 or np.any((v[1:] < 0) | (v[1:] > 1))):
            raise ValueError(f"Invalid run window: {key}")
        check(np.mean(block, axis=0), v)
        runs[key] = v

    def starts(*window):
        return np.array([runs[(*window, s)] for s in STARTS])

    means = set()
    for r, v in rows("means", 92):
        key = (r["seq"], r["k"], r["lo"], r["hi"])
        check(starts(*key).mean(axis=0), v)
        means.add(key)
    if means != {key[:-1] for key in runs}:
        raise ValueError("Window or packing missing from the mean ledger")
    contrasts = {}
    for r, v in rows("contrasts", 234):
        seq, high, low = r["seq"], r["from_k"], r["to_k"]
        w = (r["lo"], r["hi"], r["start"])
        check(runs[seq, low, *w] - runs[seq, high, *w], v)
        contrasts[seq, high, low, *w] = v
    if len(contrasts) != 234:
        raise ValueError("Duplicate contrast")
    for r, v in rows("contrast_means", 78):
        key = (r["seq"], r["from_k"], r["to_k"], r["lo"], r["hi"])
        check(np.mean([contrasts[*key, s] for s in STARTS], axis=0), v)

    sweep = np.array([starts("WFD", k, *WINDOWS[0]) for k in LEVELS]) * [1, 100, 100]
    series, gaps = {}, {}
    for seq in SEQS:
        for k in STYLES:
            blocks = np.array([starts(seq, k, t, t + 50) for t in BLOCKS])
            for lo, hi in WINDOWS:
                check(blocks[lo//50:hi//50].mean(axis=0), starts(seq, k, lo, hi))
            series[seq, k] = 100 * blocks[:, :, 2]
        gaps[seq] = 100 * np.array([(starts(seq, 0, *w) - starts(seq, 75, *w))[:, 2]
                                   for w in WINDOWS])
        print(seq, "H−A (pp) by packing:", gaps[seq], "means:", gaps[seq].mean(axis=1))
    return sweep, series, gaps


def axis(fig, left, top, width, height, code, title, *, dy=6):
    page_h = fig.get_figheight() * 25.4
    ax = fig.add_axes([left/WIDTH, 1-(top+height)/page_h, width/WIDTH, height/page_h])
    for dx, y, s, size in [(0, dy, code, 10), (12, dy+.7, title, 8)]:
        offset = ScaledTranslation(dx/72, y/72, fig.dpi_scale_trans)
        ax.text(0, 1, s, transform=ax.transAxes + offset, fontsize=size,
                fontweight="bold", ha="left", va="bottom")
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=.5, color=GRID)
    return ax


def heading(fig, left, top, label):
    fig.text(left/WIDTH, 1-top/(fig.get_figheight()*25.4), label, ha="left", va="center",
             fontsize=8, fontweight="bold")


def key(fig, top, entries, *, align="right"):
    fig.legend(handles=entries, ncol=len(entries), loc="center " + align,
               bbox_to_anchor=((175 if align == "right" else 3)/WIDTH,
                               1-top/(fig.get_figheight()*25.4)),
               borderpad=0, borderaxespad=0, handlelength=2.1, handletextpad=.5, columnspacing=1.6)


def categorical(ax, data, ticks, limits):
    if not limits[0] < data.min() <= data.max() < limits[1]:
        raise ValueError("Outside categorical range")
    x = np.arange(4)
    ax.set(xlim=(-.5, 3.5), xticks=x, xticklabels=("75 (A)", "25", "5", "0 (H)"),
           ylim=limits, yticks=ticks)
    ax.tick_params(axis="x", length=0, pad=3)
    for j, center in enumerate(data.mean(axis=1)):
        ax.plot([j-.33, j+.33], [center]*2, color=MEAN, lw=2.1, solid_capstyle="butt")
    for i, offset in enumerate((-.195, 0, .195)):
        ax.plot(x+offset, data[:, i], marker="o", ls="none", ms=3.6, mew=.8,
                mfc="white", mec=INK, zorder=3)


def arm_style(k, si=False):
    color, ls, mark = STYLES[k]
    return dict(color=color, lw=1.15 if si else 1.55, ls=ls, marker=mark,
                mfc="white" if k == 0 else color, mew=.85, ms=3 if si else 3.5)


def time_key(fig, top):
    entries = [Line2D([], [], **arm_style(k), label=label)
               for k, label in [(75, "A: Both terms retained"), (0, "H: Only aromatic–aromatic term removed")]]
    entries.append(Line2D([], [], color=MUTED, lw=.9, ls=(0, (2, 2)),
                          label="Continuation at 350 ns"))
    key(fig, top, entries)


def timecourse(ax, seq, series, packing=None):
    si = packing is not None
    ax.set(xlim=(0, 700), xticks=range(0, 701, 100),
           ylim=(0, 105), yticks=range(0, 101, 25))
    if si:
        ax.tick_params(axis="x", labelsize=6.8)
    if not si or seq == "KWW":
        ax.set_xlabel("Time (ns)", labelpad=2)
    for (lo, hi), label in zip(WINDOWS, WINDOW_NAMES):
        ax.axvspan(lo+.5, hi-.5, fc=PALE, ec="none", zorder=0)
        if not si:
            ax.text((lo+hi)/2, 1.035, label, transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=7, color=MUTED)
    ax.axvline(350, color=MUTED, lw=.8, ls=(0, (2, 2)), zorder=1)
    for k in STYLES:
        data = series[seq, k]
        y = data[:, packing-1] if si else data.mean(axis=1)
        ax.plot(BLOCKS+25, y, **arm_style(k, si), zorder=3)
        if not si:
            ax.annotate(ARMS[k], (700, y[-1]), xytext=(2, 0), textcoords="offset points",
                        ha="left", va="center", weight="bold", color=STYLES[k][0])


def paired(ax, values):
    if not -80 < values.min() <= values.max() < 0:
        raise ValueError("Unexpected paired difference")
    ax.set(xlim=(-.7, 1.7), xticks=[0, 1], xticklabels=WINDOW_NAMES, ylim=(-80, 0),
           yticks=range(-80, 1, 20))
    ax.grid(False)
    for tick in range(-60, 1, 20):
        ax.axhline(tick, xmin=.23, xmax=.77, lw=.5, color=GRID, zorder=0)
    for pair, symbol in zip(values.T, ("o", "s", "^")):
        ax.plot([0, 1], pair, lw=1, color=MUTED, marker=symbol, ms=3.1, mfc="white",
                mec=INK, mew=.75)
    for x, center, side in zip((0, 1), values.mean(axis=1), (-1, 1)):
        ax.plot(x + side*np.array([.05, .15]), [center]*2, color=MEAN, lw=2.1,
                solid_capstyle="butt")
        ax.text(x+side*.18, center, f"{center:.2f}".replace("-", "−"), color=MEAN,
                fontweight="bold", fontsize=7.5, ha="right" if side < 0 else "left", va="center")
    ax.set_ylabel("H − A (pp)", labelpad=3)


def export(fig, name, row_groups, column_groups):
    fig.canvas.draw()
    QA.mkdir(exist_ok=True)
    require_matplotlib_panel_alignment(
        fig, axes=fig.axes, panel_ids=list("".join(row_groups)), row_groups=list(map(list, row_groups)),
        column_groups=list(map(list, column_groups)), require_panel_labels=True, strict=True,
        json_out=QA / f"{name}.alignment.json", overlay_svg=QA / f"{name}.alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5)
    fig.savefig(OUT / f"{name}.svg", metadata={"Date": None})
    fig.savefig(OUT / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / f"{name}.png", dpi=600)
    fig.savefig(QA / f"{name}.preview.png", dpi=300)
    plt.close(fig)


def main(sweep, series, gaps):
    fig = plt.figure(figsize=(WIDTH/25.4, 159/25.4))
    heading(fig, 3, 3.5, "Adapted Martini 3 beads, 600 peptides")
    heading(fig, 70, 3.5, "WFD, " + WINDOW_NAMES[0])
    mean = Line2D([], [], color=MEAN, lw=2.1, label="Mean")
    key(fig, 3.5, [Line2D([], [], marker="o", mfc="white", color=INK, mew=.8, ms=3.6,
                          ls="none", label="Individual run"), mean])
    for i, (left, code, title, ticks, limits) in enumerate(zip(
            (12, 70, 128), "abc", ("Trp–Phe spacing (nm)", "Shared partners (%)", "Largest cluster (%)"),
            ([.6, .8, 1, 1.2], range(15, 41, 5), range(0, 101, 25)),
            ((.5, 1.2), (12, 40), (0, 105)))):
        ax = axis(fig, left, 15, 45, 28.5, code, title)
        categorical(ax, sweep[:, :, i], ticks, limits)
        if i == 1:
            ax.set_xlabel("Trp–Phe dihedral coefficient (kJ/mol)", labelpad=3)
    time_key(fig, 57.5)
    for left, seq, code in zip((14, 102), SEQS, "de"):
        ax = axis(fig, left, 72.5, 70, 34, code, f"{seq}, 50 ns blocks (mean of 3 runs)", dy=14)
        timecourse(ax, seq, series)
        ax.set_ylabel("Largest cluster (%)", labelpad=3)
    key(fig, 119.5, [Line2D([], [], marker=m, mfc="white", color=INK, mew=.9, ms=4, ls="none",
                         label=f"Packing {i}") for i, m in zip(STARTS, ("o", "s", "^"))] + [mean])
    heading(fig, 3, 119.5, "Paired difference in largest cluster")
    for left, seq, code in zip((14, 102), SEQS, "fg"):
        ax = axis(fig, left, 128, 70, 25, code, seq)
        paired(ax, gaps[seq])
    export(fig, "figure4", ["abc", "de", "fg"], ["df", "eg"])


def supplement(series):
    fig = plt.figure(figsize=(WIDTH/25.4, 106/25.4))
    heading(fig, 3, 3.5, "Adapted Martini 3 beads, 600 peptides")
    heading(fig, 108, 3.5, "Individual trajectories, 50 ns blocks")
    time_key(fig, 10)
    for i, seq in enumerate(SEQS):
        for left, s, code in zip((13, 71, 129), STARTS, ("abc", "def")[i]):
            ax = axis(fig, left, 22 + 42*i, 44, 30, code, f"{seq}, packing {s}")
            timecourse(ax, seq, series, packing=s)
            if s == 1:
                ax.set_ylabel("Largest cluster (%)", labelpad=3)
    export(fig, "figureS12", ["abc", "def"], ["ad", "be", "cf"])


if __name__ == "__main__":
    sweep_data, series_data, paired_data = inputs()
    main(sweep_data, series_data, paired_data)
    supplement(series_data)

