#!/usr/bin/env python3
"""Figure 6. Discrete WFD coefficient series and extended WFD/KWW sampling.

Run python3 -B figure_source/p1.py. All values are full-window or block
averages; the three starts carry equal weight, including across 350 ns.
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from audit_panel_alignment import require_matplotlib_panel_alignment
from plates import ARM, FRAME, GRID, INK, PALE, Plate, letter

PUBLICATION_STYLE = {
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial", "Liberation Sans"],
    "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42,
}
plt.rcParams.update(PUBLICATION_STYLE)
HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "tables" / "p1"
OUT, QA = HERE.parent / "figures", HERE / "qa"
MM = 1 / 25.4
WIDTH_MM = 178
HEIGHT_MM = 122
SEQUENCES = ("WFD", "KWW")
LEVELS = (75, 25, 5, 0)
ARMS = {75: "A", 25: "k25", 5: "k5", 0: "H"}
STARTS = (1, 2, 3)
MEAN = "#AD4F10"
BLOCKS = tuple(range(0, 700, 50))
FIELDS = ("d", "share", "lcc")


def records(name, expected):
    with (SRC / (name + ".tsv")).open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != expected:
        raise ValueError(f"Unexpected {name} coverage: {len(rows)} rows")
    for row in rows:
        for field in ("start", "k", "from_k", "to_k", "lo", "hi", "frames"):
            if field in row:
                row[field] = int(row[field])
        values = np.array([float(row[f]) for f in FIELDS])
        if not np.isfinite(values).all():
            raise ValueError(f"Non-finite {name} readout")
        yield row, values


def inputs():
    runs = {}
    for r, values in records("run_windows", 276):
        key = (r["seq"], r["k"], r["lo"], r["hi"], r["start"])
        if (key in runs or r["arm"] != ARMS[r["k"]] or r["start"] not in STARTS
                or r["hi"] - r["lo"] != r["frames"] or values[0] <= 0
                or np.any((values[1:] < 0) | (values[1:] > 1))):
            raise ValueError(f"Invalid run window: {key}")
        runs[key] = values

    def starts(seq, k, lo, hi):
        return np.array([runs[seq, k, lo, hi, s] for s in STARTS])

    # Check the full ledger, in the original units, including unplotted windows.
    mean_keys = set()
    for r, values in records("means", 92):
        key = (r["seq"], r["k"], r["lo"], r["hi"])
        np.testing.assert_allclose(starts(*key).mean(axis=0), values, rtol=0, atol=2e-10)
        mean_keys.add(key)
    if mean_keys != {key[:-1] for key in runs}:
        raise ValueError("Incomplete mean coverage")
    paired = set()
    for r, delta in records("contrasts", 234):
        seq, high, low = r["seq"], r["from_k"], r["to_k"]
        window = (r["lo"], r["hi"], r["start"])
        expected = runs[(seq, low, *window)] - runs[(seq, high, *window)]
        np.testing.assert_allclose(delta, expected, rtol=0, atol=2e-10)
        paired.add((seq, high, low, *window))
    if len(paired) != 234:
        raise ValueError("Duplicate contrasts")

    sweep = np.array([starts("WFD", k, 50, 350) for k in LEVELS])
    series = {}
    for seq in SEQUENCES:
        for k in (75, 0):
            values = np.array([starts(seq, k, t, t + 50) for t in BLOCKS])
            for lo, hi in [(50, 350), (500, 700)]:
                np.testing.assert_allclose(values[lo//50:hi//50].mean(axis=0),
                                           starts(seq, k, lo, hi), rtol=0, atol=2e-10)
            series[seq, k] = values[:, :, 2] * 100
    return sweep * [1, 100, 100], series


def key(fig, top, entries):
    fig.legend(handles=entries, ncol=len(entries), loc="center right",
               bbox_to_anchor=(177 / WIDTH_MM, 1 - top / HEIGHT_MM), borderpad=0,
               handlelength=1.7 if top < 10 else 2.6,
               handletextpad=.4, columnspacing=1.4)


def categorical(ax, data, ticks, limits):
    if not limits[0] < data.min() <= data.max() < limits[1]:
        raise ValueError("Outside categorical axis range")
    x = np.arange(len(LEVELS))
    ax.set(xlim=(-.50, 3.53), xticks=x, xticklabels=("75 (full)", "25", "5", "0 (off)"), yticks=ticks, ylim=limits)
    ax.tick_params(axis="x", length=0, pad=4)
    # One glyph for one run. The line estimates the centre and is not a fourth run.
    for j, values in enumerate(data):
        ax.plot([j-.32, j+.32], [values.mean()]*2, color=MEAN, lw=2.1,
                solid_capstyle="butt", zorder=2)
    for i, offset in enumerate((-.195, 0, .195)):
        ax.plot(x+offset, data[:,i], marker="o", ls="none", ms=3.55, mew=.75,
                mfc="white", mec=INK, zorder=3)


def timecourse(ax, seq, series):
    ax.set(xlim=(0, 700), xticks=range(0, 701, 100), ylim=(0, 105), yticks=range(0, 101, 20))
    ax.set_xlabel("Time (ns)", labelpad=3)
    ax.axvspan(500, 700, color=PALE, ec="none", zorder=0)
    ax.axvline(350, color=FRAME, lw=.8, ls=(0, (2, 2)), zorder=1)
    midpoints = np.array(BLOCKS) + 25
    for k in (75, 0):
        colour, style = ARM[ARMS[k]]
        data = series[seq, k]
        ax.plot(midpoints, data, color=colour, lw=.73, alpha=.51, ls=style, zorder=2)
        ax.plot(midpoints, data.mean(axis=1), color=colour, lw=1.9, ls=style, zorder=3)


def main():
    sweep, series = inputs()
    p = Plate(HEIGHT_MM * MM)
    plt.rcParams.update(PUBLICATION_STYLE)
    fig = p.fig
    np.testing.assert_allclose(fig.get_size_inches(), [WIDTH_MM * MM, HEIGHT_MM * MM])
    p.text(1 * MM, 3.4 * MM, "WFD, 50.5–349.5 ns", va="center", fontweight="bold")
    points = [Line2D([], [], marker="o", color=INK, mfc="white", mew=.75, ms=3.55,
                     ls="none", label="Individual run"),
              Line2D([], [], color=MEAN, lw=2.1, label="Mean of 3 runs")]
    key(fig, 3.4, points)
    upper = [p.axes(x * MM, 16 * MM, 46 * MM, 32 * MM) for x in (11, 70, 129)]
    for j, (ax, code, title, ticks, limits) in enumerate(zip(
            upper, "abc", ("Trp–Phe spacing (nm)", "Shared neighbours (%)", "Largest cluster (%)"),
            ([.6, .8, 1, 1.2], range(15, 41, 5), range(0, 101, 20)),
            ((.5, 1.2), (12, 40), (0, 105)))):
        letter(ax, code, title)
        categorical(ax, sweep[:, :, j], ticks, limits)
    upper[1].set_xlabel("Trp–Phe dihedral coefficient (kJ/mol)", labelpad=3.6)
    p.text(1 * MM, 63 * MM, "Largest cluster (%)", va="center", fontweight="bold")
    lines = [Line2D([], [], color=ARM[arm][0], ls=ARM[arm][1], lw=1.9, label=label)
             for arm, label in (("A", "75 kJ/mol (full)"), ("H", "0 kJ/mol (off)"))]
    key(fig, 63, lines)
    lower = [p.axes(x * MM, 75 * MM, 75 * MM, 36 * MM) for x in (11, 100)]
    for ax, code, seq in zip(lower, "de", SEQUENCES):
        letter(ax, code, seq)
        timecourse(ax, seq, series)
    for ax in upper + lower:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=.5)

    QA.mkdir(exist_ok=True)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, axes=upper + lower, panel_ids=list("abcde"), row_groups=[list("abc"), list("de")],
        json_out=QA / "p1.alignment.json", overlay_svg=QA / "p1.alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True, strict=True)
    fig.savefig(OUT / "p1.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "p1.svg", metadata={"Date": None})
    fig.savefig(OUT / "p1.png", dpi=600)
    fig.savefig(OUT / "p1.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(QA / "p1.preview.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
