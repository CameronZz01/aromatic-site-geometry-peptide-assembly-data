"""Paired direct-neighbour changes and time courses of all-bead components."""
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

INK, GREY = "#203347", "#728190"
MODELS = {"native": ("Original", "#145979", "o"),
          "adapted": ("Adapted", "#ad4f10", "s")}
ARMS = {"A": ("Retained (A)", "#535967", "o"),
        "H": ("Removed (H)", "#007962", "^")}
BLOCKS = np.arange(50, 350, 50)
PACKINGS = (1, 2, 3)
CLASSES = ("shared", "one", "none")
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.0, "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.linewidth": 0.65, "axes.edgecolor": GREY, "axes.facecolor": "none",
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "legend.frameon": False, "svg.hashsalt": "WFD-FFK",
})


def paired_changes():
    cells = {}
    with (OUT.parent / "edge_overlap" / "by_packing.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["model"], int(row["packing"]), row["arm"], row["focal_class"])
            assert key not in cells
            assert int(row["coefficient"]) == {"A": 75, "H": 0}[key[2]]
            cells[key] = (int(row["class_and_edge"]), int(row["directed_edges"]))
    assert len(cells) == 36
    result = {}
    for model in MODELS:
        values = np.array([[[cells[model, p, a, c] for c in CLASSES]
                            for a in ARMS] for p in PACKINGS])
        counts = values[..., 0]
        total = counts.sum(axis=-1, keepdims=True)
        assert np.all(total == values[..., 1])
        levels = np.concatenate([counts, total], axis=-1) / (600 * 300)
        result[model] = levels[:, 1] - levels[:, 0]
    return result


def block_series():
    observations = {}
    with (OUT / "observed_blocks.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["seq"], row["arm"], int(row["start"]), int(row["block"]))
            assert row["model"] == "adapted" and key not in observations
            f, s = float(row["first"]), float(row["second"])
            assert 0 <= s <= f <= 100 and s + f <= 100.000001
            observations[key] = (f, s)
    assert len(observations) == 72
    return {(seq, a): np.array([[observations[seq, a, p, t] for t in BLOCKS]
                                for p in PACKINGS])
            for seq in ("WFD", "FFK") for a in ARMS}


def heading(ax, letter, title):
    for x, label, size in [(-60, letter, 10.5), (-42, title, 8.8)]:
        trans = ax.transAxes + ScaledTranslation(x / 72, 8 / 72, ax.figure.dpi_scale_trans)
        ax.text(0, 1, label, transform=trans, fontsize=size, weight="bold")


def composition(ax, letter, model, changes):
    name, color, marker = MODELS[model]
    heading(ax, letter, "WFD, " + name.lower() + " beads")
    ax.set(xlim=(-2.10, 2.72), ylim=(-0.5, 3.5))
    ax.set_xticks([-2, -1, 0, 1, 2], ["−2", "−1", "0", "+1", "+2"])
    ax.set_yticks([3, 2, 1, 0], ["Both sites", "One site only", "No aromatic pair", "Total"])
    ax.get_yticklabels()[-1].set_weight("bold")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.tick_params(axis="x", length=2.5, color=GREY)
    ax.axvline(0, color=GREY, lw=0.75, zorder=0)
    ax.axhline(0.5, color="#b7c4ce", lw=0.55, zorder=0)
    for row, points in zip([3, 2, 1, 0], changes.T):
        mean = points.mean()
        ax.plot(points, row + np.array([0.31, 0.115, -0.08]), marker=marker,
                ms=3.6, mew=0.8, mfc="white", color=color, ls="none")
        ax.plot(mean, row - 0.30, marker=marker, ms=5.3, mew=0, color=color, ls="none")
        sign = 1 if mean >= 0 else -1
        anchor = max(points) if sign == 1 else min(points)
        label = f"{mean:+.2f}".replace("-", "−")
        ax.annotate(label, (anchor, row), (sign * 6, 0), textcoords="offset points",
                    ha="left" if sign == 1 else "right", va="center",
                    weight="bold", color=color)


def trajectories(ax, letter, seq, data):
    n = "600" if seq == "WFD" else "1,200"
    heading(ax, letter, f"{seq}, adapted beads ({n} peptides)")
    times = BLOCKS + 25
    ax.set(xlim=(50, 350), xticks=times, ylim=(-3, 103), yticks=range(0, 101, 20),
           xlabel="Time (ns)", ylabel="Peptides in cluster (%)")
    ax.spines["left"].set_bounds(0, 100)
    ax.tick_params(length=2.5, color=GREY)
    for arm, (_, color, marker) in ARMS.items():
        for rank, style in enumerate(["-", (0, (3.0, 2.0))]):
            levels = data[seq, arm][:, :, rank]
            for values in levels:
                ax.plot(times, values, color=color, alpha=0.48, lw=0.55,
                        ls=style, zorder=1)
            ax.plot(times, levels.mean(axis=0), color=color, marker=marker, ms=3.8,
                    mew=0.0, lw=1.65, ls=style, zorder=3)


def key(fig, entries, y, x=0.99, where="center right", gap=1.7):
    fig.legend(handles=entries, loc=where, bbox_to_anchor=(x, y), ncol=len(entries),
               columnspacing=gap, handlelength=2.1, handletextpad=0.5, borderaxespad=0)


def main():
    changes, data = paired_changes(), block_series()
    fig, axes = plt.subplots(2, 2, figsize=(178 / 25.4, 125 / 25.4), dpi=600)
    fig.subplots_adjust(left=0.14, right=0.98, top=0.88, bottom=0.097,
                        wspace=0.36, hspace=0.73)
    for ax, letter, model in zip(axes[0], "ab", MODELS):
        composition(ax, letter, model, changes[model])
    for ax, letter, seq in zip(axes[1], "cd", ("WFD", "FFK")):
        trajectories(ax, letter, seq, data)
    fig.text(0.021, 0.968, "Change in direct neighbours per peptide (H − A)",
             weight="bold", fontsize=8.8, va="center")
    key(fig, [
        Line2D([], [], color=INK, marker="o", ms=3.6, mew=0.8, mfc="white",
               ls="none", label="Packing (n = 3)"),
        Line2D([], [], color=INK, marker="o", ms=5.3, mew=0, ls="none", label="Mean"),
    ], 0.968, x=0.978)
    keys = [Line2D([], [], color=c, marker=m, ms=4.0, mew=0, lw=1.65, label=label)
            for label, c, m in ARMS.values()]
    keys += [Line2D([], [], color=INK, lw=1.5, label="Largest"),
             Line2D([], [], color=INK, lw=1.5, ls=(0, (3, 2)), label="Second largest"),
             Line2D([], [], color=GREY, lw=0.55, label="Packing"),
             Line2D([], [], color=INK, lw=1.65, label="Mean")]
    key(fig, keys, 0.497, x=0.5, where="center", gap=1.65)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, json_out=OUT / "organisation252.alignment.json",
        overlay_svg=OUT / "organisation252.alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True, strict=True,
    )
    fig.savefig(OUT / "organisation252.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "organisation252.svg", metadata={"Date": None})
    fig.savefig(OUT / "organisation252.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(MANUSCRIPT / "figures" / "organisation252.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
