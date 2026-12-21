"""Ranked components, six block averages per arm and independent packing."""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation
import numpy as np

OUT = Path(__file__).resolve().parent
REV = OUT.parent
ROOT = REV.parent
sys.path.insert(0, str(ROOT / "figure_source"))
from audit_panel_alignment import require_matplotlib_panel_alignment

NAVY, TEAL, INK = "#344E68", "#007962", "#203347"
TIMES = np.arange(75, 326, 50)
ROWS = (("WFD", "A"), ("WFD", "H"), ("FFK", "A"), ("FFK", "H"))
PACK = (1, 2, 3)
TRACES = (("Largest", NAVY, "o", "-"), ("Second largest", TEAL, "s", (0, (3, 2))))
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.0, "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.linewidth": 0.6, "axes.edgecolor": "#7D909D",
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "legend.frameon": False, "svg.hashsalt": "rank-WFD-FFK",
})


def read(file, full=False):
    values = {}
    with file.open(newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row["model"] != "adapted" or row["seq"] not in ("FFK", "WFD"):
                continue
            key = (row["seq"], row["arm"], int(row["start"]))
            if not full:
                key += (int(row["block"]) + 25,)
            first, second = float(row["first"]), float(row["second"])
            assert key not in values and 0 <= second <= first <= 100
            assert first + second <= 100.000001
            values[key] = (first, second)
    return values


def panel(ax, letter, trace, row, col):
    ax.set(xlim=(60, 340), ylim=(-6, 106), xticks=TIMES, yticks=range(0, 101, 25))
    ax.tick_params(length=2.6, labelsize=7.5, color="#7D909D", pad=3)
    ax.tick_params(axis="x", labelbottom=(row == 3))
    ax.tick_params(axis="y", labelleft=(col == 0))
    ax.grid(axis="y", color="#DFE6EC", linewidth=0.5, zorder=0)
    off = ax.transAxes + ScaledTranslation(-3/72, 5/72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, letter, transform=off, fontsize=10, weight="bold")
    if col == 0:
        seq, arm = ROWS[row]
        for label, shift, weight in ((seq, 5.5, "bold"), ({"A": "Retained", "H": "Removed"}[arm], -6, "normal")):
            ax.annotate(label, (0, 0.5), xycoords="axes fraction", xytext=(-29, shift),
                        textcoords="offset points", fontsize=8.5, weight=weight, ha="right", va="center")
    for series, (_, color, marker, style) in zip(trace.T, TRACES):
        ax.plot(TIMES, series, lw=1.25, color=color, ms=4.7 if marker == "o" else 3.1,
                marker=marker, ls=style, mew=0.35, mec="white", zorder=3)


def main():
    raw = read(REV / "plate252" / "observed_blocks.tsv")
    assert len(raw) == 72 and raw == read(REV / "network252" / "degree_blocks.tsv")
    runs = read(REV / "network252" / "degree_arms.tsv", full=True)
    assert len(runs) == 12
    fig, axes = plt.subplots(4, 3, figsize=(178/25.4, 184/25.4), dpi=600)
    fig.subplots_adjust(left=0.17, right=0.981, top=0.881, bottom=0.079, wspace=0.14, hspace=0.30)
    for i, (seq, arm) in enumerate(ROWS):
        for j, p in enumerate(PACK):
            key = seq, arm, p
            trace = np.array([raw[key + (t,)] for t in TIMES])
            assert np.max(abs(trace.mean(axis=0) - runs[key])) < 2e-8
            panel(axes[i, j], chr(97 + i*3 + j), trace, i, j)
            assert np.array_equal(trace, np.stack([line.get_ydata() for line in axes[i, j].lines], axis=1))
    fig.text(0.019, 0.970, "Peptides in cluster (%)", weight="bold", fontsize=9, va="center")
    key = [Line2D([], [], color=c, lw=1.25, ms=4.7 if m == "o" else 3.1,
                  marker=m, ls=s, label=l, mew=0.35, mec="white")
           for l, c, m, s in TRACES]
    fig.legend(handles=key, loc="center right", bbox_to_anchor=(0.986, 0.970), ncol=2,
               columnspacing=1.6, handlelength=2.5, handletextpad=0.55)
    for j, ax in enumerate(axes[0]):
        fig.text(ax.get_position().x0 + ax.get_position().width / 2, 0.901,
                 "Packing " + str(j+1), weight="bold", fontsize=9.0, ha="center", va="center")
    fig.text(0.5755, 0.021, "Block centre (ns)", ha="center", fontsize=8.5)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, json_out=OUT / "alignment.json", overlay_svg=OUT / "alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True, strict=True)
    fig.savefig(OUT / "blocks254.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "blocks254.svg", metadata={"Date": None})
    fig.savefig(OUT / "blocks254.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(ROOT / "figures" / "blocks254.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
