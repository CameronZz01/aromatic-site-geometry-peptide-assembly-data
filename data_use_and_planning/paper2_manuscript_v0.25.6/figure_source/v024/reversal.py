#!/usr/bin/env python3
"""Plot the paired WFD bead-assignment contrast. Run: python -B reversal.py"""
import csv
from pathlib import Path
from statistics import fmean

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
from audit_panel_alignment import require_matplotlib_panel_alignment

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"

SOURCE = Path(__file__).resolve().parent
OUT = SOURCE.parent.parent / "figures"
QA = SOURCE / "qa"
INK = "#203347"

STYLES = {
    "native": ("Original", "#145979", "o"),
    "adapted": ("Adapted", "#AD4F10", "s"),
}
PACKINGS = ("1", "3", "2")  # Fixed display order keeps paired segments separate.
WIDTH_MM = 178
HEIGHT_MM = 108
mpl.rcParams.update({
    "font.sans-serif": ["DejaVu Sans", "Arial", "Liberation Sans"],
    "font.size": 8.25, "axes.labelsize": 8.25, "xtick.labelsize": 8.25, "ytick.labelsize": 8.25,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": 0.65,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.4,
    "ytick.major.size": 2.4, "xtick.major.pad": 3, "ytick.major.pad": 3,
    "legend.frameon": False, "svg.fonttype": "none", "pdf.fonttype": 42,
    "svg.hashsalt": "WFD-paired",
})


def read_rows(file, keys, expected):
    with (SOURCE / file).open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    indexed = {tuple(r[key] for key in keys): r for r in rows}
    assert len(rows) == len(indexed) == expected
    for r in rows:
        if "r_nm" in r:
            assert float(r["r_nm"]) == 0.6 and (r["lo"], r["hi"]) == ("50", "350")
        if "frames" in r:
            assert int(r["frames"]) == 300
    return indexed


def checked_values():
    # Use directly measured O (a conditional average), not mean I / mean U.
    levels = read_rows("levels.tsv", ("model", "start", "arm"), 12)
    diff = read_rows("differences.tsv", ("model", "start"), 6)
    comp = read_rows("composition.tsv", ("model", "packing"), 8)
    arm = {}
    delta = {}
    for model in STYLES:
        for key in ("O", "G", "I", "U", "noarom"):
            for condition in ("A", "H"):
                values = [float(levels[model, start, condition][key]) for start in PACKINGS]
                if key not in ("I", "U"):
                    assert all(0 <= value <= 1 for value in values)
                arm[model, key, condition] = values
            delta[model, key] = [
                off - full for off, full in zip(arm[model, key, "H"], arm[model, key, "A"])
            ]
        delta[model, "one_site_only"] = [
            union - shared for union, shared in zip(delta[model, "U"], delta[model, "I"])
        ]
        for key in ("O", "G", "I", "U", "one_site_only", "noarom"):
            changes = delta[model, key]
            for start, value in zip(PACKINGS, changes):
                if key != "one_site_only":
                    assert abs(value - float(diff[model, start][key])) < 1e-10
                assert abs(value - float(comp[model, start][key])) < 1e-10
            assert abs(fmean(changes) - float(comp[model, "mean"][key])) < 1e-10
        print(STYLES[model][0])
        for key in ("O", "G"):
            print(key, "75, 0, change (%)", *(round(100 * fmean(arm[model, key, a]), 4)
                  for a in ("A", "H")), round(100 * fmean(delta[model, key]), 4))
        for key in ("I", "one_site_only"):
            print(key, "change per peptide", round(fmean(delta[model, key]), 5))
    return arm, delta


def heading(ax, letter, title, dy):
    for label, dx, size in [(letter, -39, 10), (title, -25.8, 8.5)]:
        offset = ScaledTranslation(dx / 72, dy / 72, ax.figure.dpi_scale_trans)
        ax.text(0, 1, label, transform=ax.transAxes + offset, ha="left",
                va="baseline", weight="bold", fontsize=size)


def level_panel(ax, key, arm):
    """Offsets are fixed by packing, never obtained from the response."""
    ymax = 40 if key == "O" else 100
    step = 10 if key == "O" else 20
    ax.set(xlim=(0, 2), ylim=(0, ymax))
    ax.set_yticks(range(0, ymax + 1, step))
    ax.set_xticks([0.37, 0.63, 1.37, 1.63], ["75", "0", "75", "0"])
    ax.set_xlabel("Trp–Phe dihedral coefficient (kJ/mol)", labelpad=4)
    ax.set_axisbelow(True)
    ax.grid(False)
    for j, (model, (label, color, shape)) in enumerate(STYLES.items()):
        ax.text(j + 0.5, 1.045, label, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", color=color, fontsize=8.25, weight="bold")
        pairs = []
        for column, condition in enumerate(("A", "H")):
            values = [100 * v for v in arm[model, key, condition]]
            mid = j + (0.37 if column == 0 else 0.63)
            xpos = [mid + shift for shift in (-0.103, -0.018, 0.103)]
            ax.plot(xpos, values, ls="none", marker=shape, ms=3.95,
                    mec=color, mew=0.9, mfc="white", zorder=4)
            side = -1 if not column else 1
            center = fmean(values)
            label_y = max(center, 0.052 * ymax)
            ax.annotate(f"{center:.1f}", (mid + side * 0.103, label_y),
                        xytext=(side * 5.3, 0), textcoords="offset points",
                        ha="right" if not column else "left", va="center",
                        fontsize=8.25, color=color, weight="bold")
            pairs.append((xpos, values))
        for k in range(3):
            ax.plot([x[k] for x, _ in pairs], [y[k] for _, y in pairs],
                    lw=0.95, color=color, zorder=2)


def count_panel(ax, key, delta):
    ax.spines["left"].set_visible(False)
    ax.set(xlim=(-4.62, 2.18), ylim=(-0.56, 1.56))
    ax.set_xticks(range(-3, 3))
    ax.set_xlabel("Change in partners per peptide", labelpad=4)
    ax.spines["bottom"].set_bounds(-3.2, 2.18)
    ax.xaxis.set_label_coords(0.604, -0.27)
    ax.set_yticks([1, 0], [s[0] for s in STYLES.values()])
    ax.tick_params(axis="y", length=0, pad=4, labelsize=8.25)
    ax.axvline(0, color="#738494", lw=0.8, zorder=1)
    for j, (model, (_, color, shape)) in enumerate(STYLES.items()):
        tick = ax.get_yticklabels()[j]
        tick.set_color(color)
        tick.set_weight("bold")
        row = 1 - j
        values = delta[model, key]
        positions = [row + shift for shift in (0.205, 0, -0.205)]
        ax.hlines(positions, 0, values, color=color, linewidth=0.8, zorder=2)
        ax.plot(values, positions, ls="none", marker=shape, ms=3.95,
                mec=color, mew=0.9, mfc="white", zorder=3)
        mean = fmean(values)
        ax.text(-3.31, row, f"{mean:+.3f}".replace("-", "−"), ha="right",
                va="center", color=color, weight="bold", fontsize=8.25)


def render():
    arm, delta = checked_values()
    QA.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    fig, ((a, b), (c, d)) = plt.subplots(
        2, 2, figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4),
        gridspec_kw=dict(left=0.093, right=0.985, top=0.88, bottom=0.102,
                         hspace=0.57, wspace=0.26, height_ratios=(1.82, 1))
    )
    heading(a, "a", "Shared aromatic partners, O (%)", 23)
    heading(b, "b", "Peptides in the largest cluster, G (%)", 23)
    heading(c, "c", "Partners at both aromatic sites, ΔI", 9)
    heading(d, "d", "Partners at one aromatic site only, Δ(U − I)", 9)
    level_panel(a, "O", arm)
    level_panel(b, "G", arm)
    count_panel(c, "I", delta)
    count_panel(d, "one_site_only", delta)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, json_out=QA / "alignment.json", overlay_svg=QA / "alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True,
        strict=True,
    )
    fig.savefig(OUT / "reversal.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "reversal.svg", metadata={"Date": None})
    fig.savefig(OUT / "reversal.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    render()
