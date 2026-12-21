"""Paired direct-neighbour changes and time courses of all-bead components."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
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
    with (OUT.parent / "plate252" / "observed_blocks.tsv").open(newline="") as handle:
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
    # The control and all individual packings are plotted separately in S11.
    n = "600" if seq == "WFD" else "1,200"
    heading(ax, letter, f"{seq}, {n} peptides")
    times = BLOCKS + 25
    ax.set(xlim=(60, 435), xticks=times, ylim=(-2, 103), yticks=range(0, 101, 25),
           ylabel="Peptides in cluster (%)")
    ax.set_xlabel("50 ns block centre (ns)", x=0.36)
    ax.spines["left"].set_bounds(0, 100)
    ax.spines["bottom"].set_bounds(60,332)
    ax.tick_params(length=2.6, color=GREY)
    for rank, (name, colour, marker, style) in enumerate([
            ("Largest", "#344E68", "o", "-"),
            ("2nd largest", "#007962", "s", (0,(3.2,1.85)))]):
        values = data[seq,"H"][:,:,rank].mean(axis=0)
        assert len(values) == 6
        ax.plot(times, values, color=colour, marker=marker, ms=4.4, mew=0.,
                ls=style, lw=1.75, zorder=3)
        ax.annotate(f"{name}\n{values[-1]:.1f}%", (times[-1],values[-1]), (6,0),
                    textcoords="offset points", ha="left", va="center", color=colour,
                    weight="bold", fontsize=8.15, linespacing=1.1)


def key(fig, entries, y, x=0.99, where="center right", gap=1.7):
    fig.legend(handles=entries, loc=where, bbox_to_anchor=(x, y), ncol=len(entries),
               columnspacing=gap, handlelength=2.1, handletextpad=0.5, borderaxespad=0)


HEIGHT_MM = 185
CATEGORIES = ("Largest cluster", "Other clusters (≥2 peptides)", "Isolated")
SHADES = ("#344E68", "#AFCBD6", "#CC7F35")
CONDITIONS = (("native", "WFD"), ("adapted", "WFD"), ("adapted", "KFF"), ("adapted", "FFK"))


def membership():
    cells = {}
    with (OUT.parent / "network252" / "degree_arms.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["model"], row["seq"], row["arm"], int(row["start"]))
            assert key not in cells
            first, isolated = float(row["first"]), float(row["isolates"])
            assert first > 100 / (600 if row["seq"] == "WFD" else 1200)
            cells[key] = (first, 100 - first - isolated, isolated)
            assert min(cells[key]) >= 0
            assert abs(sum(float(row[k]) for k in ["isolates","n2to7","n8to59","n60plus"]) - 100) < 3e-7
    assert len(cells) == 24
    shares = np.array([[[cells[model, seq, arm, p] for p in PACKINGS]
                        for arm in ARMS] for model, seq in CONDITIONS])
    differences = shares[:, 1] - shares[:, 0]
    assert (differences[:, :, 2] < 0).all()
    assert (differences[0, :, 0] > 0).all() and (differences[0, :, 1] < 0).all()
    assert (differences[1:, :, 0] < 0).all() and (differences[1:, :, 1] > 0).all()
    means = shares.mean(axis=2)
    assert np.allclose(means.sum(axis=2), 100)
    return means


def summary(ax, means):
    heading(ax, "e", "Full window (50.5–349.5 ns)")
    # Reserve the last 1/11 of this spanning panel for a separate text column.
    # The plotted categories share one linear 0–100% scale for every bar.
    ax.set_xlim(0, 110)
    ax.spines["bottom"].set_bounds(0, 100)
    ax.set_ylim(-0.85, 8.85)
    ax.set_xticks(range(0, 101, 20), [f"{p}%" for p in range(0,101,20)])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x", length=2.5, color=GREY)
    for i, (model, seq) in enumerate(CONDITIONS):
        y = 8 - 2.36 * i
        label = seq + ", " + MODELS[model][0].lower()
        ax.annotate(label, (0, y-0.46), (-17, 0), textcoords="offset points",
                    va="center", ha="right", fontsize=7.8)
    for i in range(len(CONDITIONS)):
        y = 8 - 2.36 * i
        for j, arm in enumerate(ARMS):
            loc = y - 0.92 * j
            ax.annotate(arm, (0, loc), (-5, 0), textcoords="offset points",
                        va="center", ha="right", color=ARMS[arm][1], weight="bold")
            left = 0
            for n, color in zip(means[i, j], SHADES):
                ax.barh(loc, n, left=left, height=0.75, color=color, linewidth=0)
                left += n
            assert abs(left - 100) < 1e-8
            ax.annotate(f"{means[i, j, 2]:.2f}%", (110, loc), (-3, 0),
                        textcoords="offset points", ha="right", va="center",
                        fontsize=7.8, color="#874B14")
    handles = [Patch(facecolor=color, label=label) for label, color in zip(CATEGORIES, SHADES)]
    ax.legend(handles=handles, loc="center right", ncol=3, bbox_to_anchor=(1, 1),
              bbox_transform=ax.transAxes + ScaledTranslation(0, 11/72, ax.figure.dpi_scale_trans),
              borderaxespad=0, handlelength=1.7, handletextpad=0.55, columnspacing=1.8)


def top_y(y):
    return 1 - (1 - y) * 125 / HEIGHT_MM


def main():
    changes, data = paired_changes(), block_series()
    fig, axes = plt.subplots(2, 2, figsize=(178 / 25.4, HEIGHT_MM / 25.4), dpi=600)
    fig.subplots_adjust(left=0.14, right=0.98, top=top_y(0.88), bottom=top_y(0.097),
                        wspace=0.36, hspace=0.73)
    for ax, letter, model in zip(axes[0], "ab", MODELS):
        composition(ax, letter, model, changes[model])
    for ax, letter, seq in zip(axes[1], "cd", ("WFD", "FFK")):
        trajectories(ax, letter, seq, data)
    fig.text(0.021, top_y(0.968), "Change in directly linked neighbours per peptide (H − A)",
             weight="bold", fontsize=8.8, va="center")
    key(fig, [
        Line2D([], [], color=INK, marker="o", ms=3.6, mew=0.8, mfc="white",
               ls="none", label="Packing (n = 3)"),
        Line2D([], [], color=INK, marker="o", ms=5.3, mew=0, ls="none", label="Mean"),
    ], top_y(0.968), x=0.978)
    fig.text(0.021, top_y(0.484), "Adapted beads without the aromatic torsion (H)",
             weight="bold", fontsize=8.8, va="center")
    fig.text(0.98, top_y(0.484), "Ranks per frame, mean of 3 packings", ha="right",
             fontsize=8.1, va="center")
    summary(fig.add_axes([0.14, 7 / HEIGHT_MM, 0.84, 44 / HEIGHT_MM]), membership())
    # Compare the spanning axis to the outer bounds of the upper grid.
    full = fig.axes[-1].get_position()
    for left, right in axes:
        assert abs(full.x0 - left.get_position().x0) < 1e-8
        assert abs(full.x1 - right.get_position().x1) < 1e-8
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, json_out=OUT / "figure2.alignment.json",
        overlay_svg=OUT / "figure2.alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, require_panel_labels=True, strict=True,
    )
    fig.savefig(OUT / "figure2.pdf", metadata={"CreationDate": None})
    fig.savefig(OUT / "figure2.svg", metadata={"Date": None})
    fig.savefig(OUT / "figure2.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
