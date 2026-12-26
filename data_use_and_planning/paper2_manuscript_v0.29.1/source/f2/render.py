"""Draw Figure 2."""
import json
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image
try:
    import pymupdf
except ModuleNotFoundError:
    pymupdf = None

from audit_panel_alignment import require_matplotlib_panel_alignment
from audit_figure_collisions import write_overlay_pdf
from data import CELLS, PACKINGS, QA, ROOT, validate

INK, MID, RULE, GRID = "#1d3346", "#53687a", "#bccbd5", "#dae3ea"
BLUE, ORANGE = "#205a80", "#b75225"
W, H = 178 * 72 / 25.4, 332
OUT = ROOT / "figures"
font_manager.findfont("Arial", fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8.3, "pdf.fonttype": 42, "svg.fonttype": "none",
    "svg.hashsalt": "wfd-four-cells-296", "savefig.facecolor": "white",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": MID, "axes.linewidth": .6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "xtick.color": MID, "xtick.labelsize": 8, "xtick.major.size": 2.5, "xtick.major.width": .6,
    "xtick.major.pad": 2.5, "legend.frameon": False,
})


def label(fig, x, y, text, **kwargs):
    fig.text(x / W, 1 - y / H, text, va="center", **kwargs)


def rule(fig, y, color=RULE, lw=.55):
    fig.add_artist(Line2D([4 / W, 1 - 4 / W], [1 - y / H] * 2, lw=lw, color=color))


def panel(fig, letter, left, top, width, height, limits, ticks, x, y):
    ax = fig.add_axes([left / W, 1 - (top + height) / H, width / W, height / H])
    ax.set(xlim=limits, ylim=(height, 0), xticks=ticks, yticks=[])
    ax.patch.set_visible(False)
    anchor = ax.transAxes + ScaledTranslation((x-left) / 72, (top-y) / 72, fig.dpi_scale_trans)
    ax.text(0, 1, letter, transform=anchor, weight="bold", fontsize=10.8, va="baseline")
    return ax


def direction(dx):
    return BLUE if dx > 0 else ORANGE if dx < 0 else MID


def plot_pair(ax, y, start, end):
    assert ax.get_xlim()[0] <= min(start, end) < max(start, end) <= ax.get_xlim()[1]
    unit = np.ptp(ax.get_xlim()) / (ax.get_position().width * W)
    color = direction(end - start)
    base = end - np.sign(end - start) * min(4.8 * unit, abs(end - start) * .45)
    ax.plot([start, base], [y, y], lw=1.2, color=color, solid_capstyle="butt")
    ax.plot(start, y, marker="o", ms=2.75, mec="none", mfc=color)
    ax.add_patch(Polygon([(base, y - 2), (end, y), (base, y + 2)], fc=color, lw=0))


def overview(fig, data):
    # All rows use the same treatment direction, even when the value falls.
    label(fig, 272, 10, "Retained", ha="right", size=8.5)
    fig.add_artist(Line2D([279/W, 301/W], [1-10/H]*2, color=INK, lw=1.2,
                          marker="o", ms=2.75, markevery=[0]))
    fig.add_artist(Line2D([301/W], [1-10/H], color=INK, marker=">", ms=3.6))
    label(fig, 308, 10, "Removed", size=8.5)
    columns = [
        ("a", "Shared partners, I (per peptide)", "I", 3.5, [0, 1, 2, 3]),
        ("b", "Distinct partners, U (per peptide)", "U", 11, [0, 5, 10]),
        ("c", "Largest cluster, G (% of peptides)", "G_pct", 100, [0, 25, 50, 75, 100]),
    ]
    top, width, step = 18, 129, 38
    plots = []
    for j, (letter, unit, metric, upper, ticks) in enumerate(columns):
        left = 63 + 151 * j
        ax = panel(fig, letter, left, top, width, 4 * step, (0, upper), ticks, left, 13)
        ax.set_xlabel(unit, labelpad=4)
        plots.append(ax)
        for k, cell in enumerate(CELLS):
            levels = data[cell, metric]
            base = k * step
            if j == 0:
                if k:
                    rule(fig, top + base, MID if k == 2 else RULE)
                label(fig, 4, top + base + step/2, cell.replace("_", "/"), weight="bold", size=8.5)
            for x in ticks:
                ax.plot([x, x], [base + 3, base + step - 3], lw=.55, color=GRID, zorder=0, clip_on=False)
            for p, (start, end) in zip(PACKINGS, levels):
                y = base + step/2 + 10.5 * (p - 2)
                if j == 0:
                    label(fig, 52, top + y, str(p), color=MID, ha="right", size=8)
                plot_pair(ax, y, start, end)
    return plots


def decomposition(fig, data):
    rule(fig, 202, MID, .75)
    ticks = [-1, -.5, 0, .5, 1, 1.5]
    ax = panel(fig, "d", 140, 209, 354, 92, (-1.08, 1.58), ticks, 4, 217)
    ax.set_xlabel("Removed − retained (count per peptide)", labelpad=4)
    label(fig, 4, 255, "Q5/SC4", weight="bold", size=8.5)
    for x in ticks:
        ax.axvline(x, lw=.8 if x == 0 else .5, color=MID if x == 0 else GRID, zorder=0)
    items = [("W", "Trp partners, W"), ("F", "Phe partners, F"),
             ("sites", "List entries, L"), ("I", "Shared partners, I"),
             ("U", "Distinct partners, U")]
    for i, (metric, name) in enumerate(items):
        y = 10 + 18 * i
        levels = data["Q5_SC4", metric]
        diffs = levels[:, 1] - levels[:, 0]
        assert ax.get_xlim()[0] < diffs.min() <= diffs.max() < ax.get_xlim()[1]
        mean = diffs.mean()
        tone = direction(mean)
        label(fig, 132, 209 + y, name, ha="right", weight="bold" if i == 4 else "normal")
        ax.barh(y, mean, height=10, fc=tone, lw=0, zorder=2)
        ax.plot(diffs, y + np.array([-4, 0, 4]), ls="none", marker="o",
                ms=3.35, mfc=INK, mec="white", mew=.65, zorder=4)
    return ax


def audit(name, output, *args):
    result = subprocess.run([sys.executable, "-B", "-m", name, *args],
                            cwd=ROOT, capture_output=True, text=True)
    (QA / output).write_text(result.stdout)
    if result.returncode:
        print(result.stdout, result.stderr)
        result.check_returncode()


def main():
    audit("validate_figure", "preflight.json", "source/f2/render.py", "--json")
    data = validate()
    fig = plt.figure(figsize=(178 / 25.4, H / 72), dpi=300)
    axes = [*overview(fig, data), decomposition(fig, data)]
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig, axes=axes, panel_ids=list("abcd"), row_groups=[list("abc")], column_groups=[],
        require_panel_labels=True, tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True,
        json_out=QA / "alignment.json", overlay_svg=QA / "alignment.svg")
    fig.savefig(OUT / "figure2.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUT / "figure2.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUT / "figure2.png", dpi=600)
    plt.close(fig)
    pdf = Path("figures/figure2.pdf")
    audit("audit_pdf_text", "fonts.json", pdf, "--min-pt", "5", "--json")
    if pymupdf is not None:
        audit("audit_figure_collisions", "collisions.txt", pdf, "--strict",
              "--json-out", QA / "collisions.json", "--overlay-pdf", QA / "collisions.pdf")
        write_overlay_pdf(ROOT / pdf, QA / "collisions.pdf", json.loads((QA / "collisions.json").read_text())["findings"])
        with pymupdf.open(ROOT / pdf) as doc:
            page = doc[0]
            assert len(doc) == 1 and abs(page.rect.width - W) < .001 and abs(page.rect.height - H) < .001
            assert all("Arial" in f[3] and f[2] != "Type3" for f in page.get_fonts())
            assert "\ufffd" not in page.get_text() and "Removed − retained" in page.get_text()
            for dpi in (96, 180):
                page.get_pixmap(dpi=dpi).save(QA / f"preview-{dpi}.png")
            page.get_pixmap(dpi=300, colorspace=pymupdf.csGRAY).save(QA / "gray.png")
    svg = ET.parse(OUT / "figure2.svg")
    assert len(svg.findall(".//{http://www.w3.org/2000/svg}text")) >= 40
    with Image.open(OUT / "figure2.png") as png:
        assert abs(png.width - 178 * 600 / 25.4) < 1 and abs(png.info["dpi"][0] - 600) < .01
    print("Figure 2 verified")


if __name__ == "__main__":
    main()
