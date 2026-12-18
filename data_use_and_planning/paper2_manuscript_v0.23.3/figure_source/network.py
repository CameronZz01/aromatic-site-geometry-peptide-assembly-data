#!/usr/bin/env python3
"""Figure 5. Can similar or greater degree accompany a smaller component?

Schematic-led composite, 178 x 117 mm. The 6-node examples distinguish
triangle closure from reach. The matched WFD comparison is conditional on
post-intervention states; full-window contrasts check whether fewer contacts
are necessary. The three paired starts, never frames, receive equal weight.

Run python3 -B network.py. The two input tables are archived with the paper.
"""
import csv
from itertools import product
from pathlib import Path

from plates import ARM, FRAME, GRID, INK, MUTED, Plate, letter, rows_axis
from audit_panel_alignment import require_matplotlib_panel_alignment
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

STYLE = {"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
         "font.size": 8, "svg.fonttype": "none", "pdf.fonttype": 42}
plt.rcParams.update(STYLE)
ROOT = Path(__file__).resolve().parents[1]
QA = ROOT / "figure_source" / "qa"
WIDTH_MM = 178
HEIGHT_MM = 117
MEAN = "#AD4F10"
SEQ = ("KWW", "WFD", "KFF", "FFK")
START = ("1", "2", "3")
ARMS = ("A", "H")
FIELDS = ("degree", "transitivity", "lcc")
MM = 1 / 25.4


def load(name, expected_n, keep, fields, keys):
    with (ROOT / "tables" / f"network_{name}.tsv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    sub = [r for r in rows if keep(r)]
    data = {tuple(r[k] for k in fields): [float(r[f]) for f in FIELDS] for r in sub}
    if len(rows) != expected_n or len(data) != len(sub) or set(data) != set(keys):
        raise ValueError(f"Unexpected table coverage or duplicate keys: {name}")
    print(f"{name}: {len(sub)} of {len(rows)} rows; key = {fields}")
    array = np.array([data[key] for key in keys])
    if not np.isfinite(array).all():
        raise ValueError(f"Missing/non-finite measurement: {name}")
    # Only proportions change units: percent for levels, percentage points for differences.
    return array * [1, 100, 100]


def inputs():
    levels = load("matched", 12, lambda r: r["seq"] == "WFD" and r["gate"] == "primary",
                  ("start", "arm"), list(product(START, ARMS))).reshape(3, 2, 3)
    # Lag repeats the same static measurements; take exactly one copy per start.
    delta = load("paired", 648, lambda r: r["window"] == "main" and float(r["lag"]) == 1
                 and r["arm"] == "H", ("seq", "start"), list(product(SEQ, START))).reshape(4, 3, 3)
    print("Matched WFD, A and H:", levels.mean(axis=0))
    print("Full window, H minus A:", SEQ, delta.mean(axis=1))
    return levels, delta


def graph_pair(ax):
    ax.set_axis_off()
    ax.set(xlim=(0, 54), ylim=(0, 27))
    for x, n, radius, phase in [(13, 6, 8.6, 0), (32, 3, 5.7, 90), (46.5, 3, 5.7, 90)]:
        theta = np.deg2rad(phase + np.arange(n) * 360 / n)
        xy = np.c_[x + radius * np.cos(theta), 17.5 + radius * np.sin(theta)]
        ax.plot(*np.vstack([xy, xy[0]]).T, lw=1.2, color=MUTED)
        ax.plot(*xy.T, "o", ms=6.7, color=INK, mec="white", mew=.6)
    for x, closed, size in [(13, 0, 6), (39.5, 100, 3)]:
        ax.text(x, 5.6, f"Closure {closed}%", ha="center", va="center", fontsize=7.5)
        ax.text(x, 1.5, f"Largest {size}/6", ha="center", va="center", fontsize=7.5)


def matched(ax, values, title, ticks, labels):
    rows_axis(ax)
    ax.set(xlim=(ticks[0], ticks[-1]), xticks=ticks, ylim=(-.55, 3.5), yticks=[3, 2, 1, 0])
    ax.set_yticklabels(["Run pair 1", "Run pair 2", "Run pair 3", "Mean"] if labels else [])
    if labels:
        ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_title(title, pad=3)
    ax.axhline(.5, color=GRID, lw=.65, zorder=0)
    for y, pair in zip([3, 2, 1, 0], np.vstack([values, values.mean(axis=0)])):
        assert ticks[0] < min(pair) <= max(pair) < ticks[-1]
        ax.plot(pair, [y, y], color=FRAME if y else MUTED, lw=.9 if y else 1.5)
        for x, arm, marker in zip(pair, ARMS, ("o", "s")):
            ax.plot(x, y, marker, ms=4.8 if y else 5.8, color=ARM[arm][0], mew=0)


def contrast(ax, data, ticks, limits, labels):
    assert limits[0] < data.min() and data.max() < limits[1]
    rows_axis(ax)
    ax.set(yticks=range(4), yticklabels=SEQ, ylim=(3.54, -.54), xticks=ticks, xlim=limits)
    ax.tick_params(axis="y", labelleft=labels, pad=5)
    ax.set_axisbelow(True)
    for y in (.5, 1.5, 2.5):
        ax.axhline(y, lw=.5, color=GRID, zorder=0)
    ax.axvline(0, lw=.78, color=MUTED, zorder=1)
    for y, starts in enumerate(data):
        ax.plot([starts.mean()]*2, [y-.35, y+.35], color=MEAN, lw=2.1,
                solid_capstyle="butt", zorder=2)
        ax.plot(starts, y+np.array([-.21, 0, .21]), "o", mfc="white", mec=INK,
                mew=.75, ms=3.3, zorder=3)


def key(p, y, handles):
    p.fig.legend(handles=handles, loc="center right",
                 bbox_to_anchor=(177 / WIDTH_MM, 1 - y / HEIGHT_MM),
                 ncol=2, handlelength=1, handletextpad=.35, columnspacing=1.5, borderpad=0)


def main():
    levels, delta = inputs()
    p = Plate(HEIGHT_MM * MM)
    plt.rcParams.update(STYLE)
    np.testing.assert_allclose(p.fig.get_size_inches(), [WIDTH_MM * MM, HEIGHT_MM * MM])

    def axis(x, y, w, h):
        return p.axes(x * MM, y * MM, w * MM, h * MM)

    a = axis(1, 12, 54, 27)
    b1, b2 = [axis(x, 12, 44, 27) for x in (76, 131)]
    graph_pair(a)
    letter(a, "a", "Six links, one or two clusters", dy=20)
    deg_a, deg_h = levels[:, :, 0].mean(axis=0)
    letter(b1, "b", f"WFD: {deg_a:.2f} vs {deg_h:.2f} neighbours", dx=-15 * MM * 72, dy=20)
    key(p, 3.1, [Line2D([], [], marker=marker, color=ARM[arm][0], ms=5, mew=0,
                        ls="none", label=label) for arm, marker, label in
                 [("A", "o", "Retained"), ("H", "s", "Removed")]])
    matched(b1, levels[:, :, 1], "Triangle closure (%)", [30, 32, 34, 36, 38], True)
    matched(b2, levels[:, :, 2], "Largest cluster (%)", [20, 40, 60, 80, 100], False)

    p.text(1 * MM, 50 * MM, "Removing the orientation term between adjacent aromatic residues",
           va="center", fontweight="bold")
    p.text(1 * MM, 55 * MM, "Removed minus retained, 50.5–349.5 ns", va="center")
    key(p, 52.5, [Line2D([], [], marker="o", color=INK, ms=3.3, mfc="white", mew=.75,
                         ls="none", label="Run pair"),
                  Line2D([], [], marker="|", color=MEAN, ms=8, mew=2.1,
                         ls="none", label="Mean of 3 pairs")])
    bottom = [axis(x, 67, 49, 39) for x in (15, 70.5, 126)]
    for ax in bottom[1:]:
        ax.sharey(bottom[0])
    for j, (ax, code, title, ticks, limits) in enumerate(zip(
            bottom, "cde", ("Mean neighbour count", "Triangle closure", "Largest cluster"),
            ([-1.5, -1, -.5, 0, .5], [0, 2, 4, 6], [-80, -60, -40, -20, 0]),
            ((-1.56, .72), (-.3, 6), (-80, 4)))):
        letter(ax, code, title)
        contrast(ax, delta[:, :, j], ticks, limits, j == 0)
        ax.set_xlabel("Neighbours per peptide" if j == 0 else "Percentage points", labelpad=3)

    p.fig.canvas.draw()
    for stem, axes, names, groups in [
            ("network", [a, b1, *bottom], list("abcde"), [list("ab"), list("cde")]),
            ("network.pair", [b1, b2], ["closure", "cluster"], [["closure", "cluster"]])]:
        require_matplotlib_panel_alignment(
            p.fig, axes=axes, panel_ids=names, row_groups=groups, strict=True,
            tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=(stem == "network"),
            json_out=QA / f"{stem}.alignment.json", overlay_svg=QA / f"{stem}.alignment.svg")
    out = ROOT / "figures"
    p.fig.savefig(out / "network.pdf", metadata={"CreationDate": None})
    p.fig.savefig(out / "network.svg", metadata={"Date": None})
    p.fig.savefig(out / "network.png", dpi=600)
    p.fig.savefig(out / "network.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    p.fig.savefig(QA / "network.preview.png", dpi=300)
    plt.close(p.fig)


if __name__ == "__main__":
    main()
