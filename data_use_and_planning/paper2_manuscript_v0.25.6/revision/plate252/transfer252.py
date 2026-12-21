"""Reproduce the WFD matched-packing figure with the local alignment helper."""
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
MANUSCRIPT = OUT.parents[1]
sys.path.insert(0, str(MANUSCRIPT / "figure_source"))
from audit_panel_alignment import require_matplotlib_panel_alignment

INK = "#203347"
MODELS = {"native": ("Original", "#145979", "o"),
          "adapted": ("Adapted", "#ad4f10", "s")}
PANELS = [
    ("a", "Shared partner fraction, O (%)", 40, 10),
    ("b", "Largest all-bead cluster, G (%)", 100, 20),
    ("c", "Distinct partners per peptide, U", 12, 3),
    ("d", "Partners contacting only one site, U − I", 12, 3),
]
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.0, "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.spines.right": False, "axes.spines.top": False, "axes.spines.bottom": False,
    "axes.linewidth": 0.65, "axes.edgecolor": "#728190", "axes.facecolor": "none",
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "legend.frameon": False, "svg.hashsalt": "WFD",
})


def read_levels():
    """Read all model × packing × preparation combinations, keeping the pairing."""
    source = OUT.parent / "edge_overlap" / "figure1_checks_and_box.tsv"
    by_key = {}
    with source.open(encoding="utf8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["model"], int(row["packing"]), row["arm"])
            assert key not in by_key and int(row["frames"]) == 300
            assert float(row["coefficient"]) == {"A": 75, "H": 0}[key[2]]
            o, g, u, i = (float(row[field]) for field in ("O", "G", "U", "I"))
            assert 0 <= o <= 1 and 0 <= g <= 1 and 0 <= i <= u <= 599
            by_key[key] = (100 * o, 100 * g, u, u - i, i)
    assert len(by_key) == 12
    levels = {}
    for model in MODELS:
        values = np.array([[by_key[model, p, arm] for arm in ("A", "H")]
                           for p in (1, 2, 3)])
        assert np.isfinite(values).all()
        signs = [1, 1, 1, 1, 1] if model == "native" else [1, -1, -1, -1, 1]
        assert np.all(np.sign(values[:, 1] - values[:, 0]) == signs)
        levels[model] = values
    return levels


def plot_panel(ax, index, levels):
    letter, title, top, step = PANELS[index]
    ax.set(xlim=(0, 214), ylim=(0, top), yticks=range(0, top + 1, step))
    ax.set_xticks([43, 171], ["W–F term retained (A)", "W–F term removed (H)"])
    ax.tick_params(axis="x", length=0, pad=6.0)
    ax.tick_params(axis="y", length=2.6, color="#728190")
    for x, label, size in [(-21, letter, 10.5), (0, title, 8.8)]:
        trans = ax.transAxes + ScaledTranslation(x / 72, 8 / 72, ax.figure.dpi_scale_trans)
        ax.text(0, 1, label, transform=trans, fontsize=size, weight="bold")
    for model, (_, color, marker) in MODELS.items():
        y = levels[model][:, :, index]
        assert y.min() > 0 and y.max() < top
        center = y.mean(axis=0)
        for pair, x in zip(y, (33, 39, 45)):
            ax.plot([x, x + 128], pair, color=color, lw=0.5, alpha=0.8, zorder=2)
            ax.plot([x, x + 128], pair, color=color, marker=marker, ms=3.6,
                    mew=0.8, mfc="white", ls="none", zorder=4)
        ax.plot([52, 180], center, color=color, lw=1.65, zorder=3)
        ax.plot([52, 180], center, marker=marker, color=color, ms=6.2,
                mew=0, ls="none", zorder=5)
        for k, (x, side) in enumerate([(26, "right"), (187, "left")]):
            shift = 0
            if index == 0 and k == 1:
                # The two post-removal sharing fractions differ by only 2.69 points.
                shift = 1.8 if model == "adapted" else -1.8
            ax.annotate(f"{center[k]:.2f}", (x, center[k]), (0, shift),
                        textcoords="offset points", ha=side, va="center",
                        color=color, fontsize=8.0, weight="bold")


def main():
    levels = read_levels()
    fig, axes = plt.subplots(2, 2, figsize=(178 / 25.4, 118 / 25.4), dpi=600)
    fig.subplots_adjust(left=0.055, right=0.984, top=0.862, bottom=0.069,
                        wspace=0.175, hspace=0.51)
    for index, ax in enumerate(axes.flat):
        plot_panel(ax, index, levels)
    fig.text(0.055, 0.968, "WFD (600 peptides)", weight="bold", fontsize=8.8, va="center")
    keys = [Line2D([], [], marker=m, ms=6.1, color=c, mew=0, ls="none", label=name)
            for name, c, m in MODELS.values()]
    keys.extend([
        Line2D([], [], marker="o", color=INK, mfc="white", lw=0.5, ms=4.0,
               label="Paired runs (3 packings)"),
        Line2D([], [], marker="o", color=INK, lw=1.65, ms=6.2, mew=0,
               label="Mean"),
    ])
    fig.legend(handles=keys, loc="center right", bbox_to_anchor=(0.984, 0.968),
               ncol=4, handlelength=2.0, columnspacing=1.9, handletextpad=0.65)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, json_out=OUT / "alignment.json", overlay_svg=OUT / "alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True, strict=True,
    )
    fig.savefig(OUT / "transfer252.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "transfer252.svg", metadata={"Date": None})
    fig.savefig(OUT / "transfer252.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(MANUSCRIPT / "figures" / "transfer252.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
