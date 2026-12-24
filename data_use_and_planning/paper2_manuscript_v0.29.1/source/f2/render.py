"""Draw the four-cell WFD contrast. Place the figure QA modules on PYTHONPATH."""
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
import pymupdf

from audit_panel_alignment import require_matplotlib_panel_alignment
from audit_figure_collisions import write_overlay_pdf
from data import CELLS, PACKINGS, QA, ROOT, validate

INK, MID, RULE, GRID = "#1d3346", "#53687a", "#bccbd5", "#dae3ea"
BLUE, ORANGE = "#205a80", "#b75225"
W, H = 178 * 72 / 25.4, 403
OUT = ROOT / "figures"
font_manager.findfont("Arial", fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8.3, "pdf.fonttype": 42, "svg.fonttype": "none",
    "svg.hashsalt": "wfd-four-cells", "savefig.facecolor": "white",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": MID, "axes.linewidth": .6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "xtick.color": MID, "xtick.labelsize": 8, "xtick.major.size": 2.5, "xtick.major.width": .6,
    "xtick.major.pad": 2.5, "legend.frameon": False,
})


def label(fig, x, y, text, **kwargs):
    fig.text(x / W, 1 - y / H, text, va="center", **kwargs)


def rule(fig, y, color=RULE, lw=.55):
    fig.add_artist(Line2D([4 / W, 1 - 4 / W], [1 - y / H] * 2, lw=lw, color=color))


def panel(fig, letter, title, left, top, width, height, limits, ticks, x, y):
    ax = fig.add_axes([left / W, 1 - (top + height) / H, width / W, height / H])
    ax.set(xlim=limits, ylim=(height, 0), xticks=ticks, yticks=[])
    ax.patch.set_visible(False)
    anchor = ax.transAxes + ScaledTranslation((x-left) / 72, (top-y) / 72, fig.dpi_scale_trans)
    ax.text(0, 1, letter, transform=anchor, weight="bold", fontsize=10.8, va="baseline")
    fig.text((x + 13) / W, 1 - y / H, title, va="baseline", weight="bold", size=9.1)
    return ax


def direction(dx):
    return BLUE if dx > 0 else ORANGE if dx < 0 else MID


def plot_pair(ax, y, start, end):
    assert ax.get_xlim()[0] <= min(start, end) < max(start, end) <= ax.get_xlim()[1]
    unit = np.ptp(ax.get_xlim()) / (ax.get_position().width * W)
    color = direction(end - start)
    base = end - np.sign(end - start) * min(4.8 * unit, abs(end - start) * .45)
    ax.plot([start, base], [y, y], lw=1.2, color=color, solid_capstyle="butt")
    ax.add_patch(Polygon([(base, y - 2), (end, y), (base, y + 2)], fc=color, lw=0))


def overview(fig, data):
    label(fig, 4, 9, "WFD   |   Trp–Phe torsion retained → removed", weight="bold", size=9)
    label(fig, W - 4, 9, "600 peptides     3 matched packings     0.60 nm     50.5–349.5 ns",
          ha="right", color=MID)
    rule(fig, 19, MID, .75)
    columns = [
        ("a", "Shared partners, I", "per peptide", "I", 3.5, [0, 1, 2, 3]),
        ("b", "Distinct partners, U", "per peptide", "U", 11, [0, 5, 10]),
        ("c", "Largest cluster, G", "% of peptides", "G_pct", 100, [0, 50, 100]),
    ]
    top, width, step = 53, 108, 49
    plots = []
    label(fig, 4, 43, "Beads", weight="bold")
    linked_x = 466
    label(fig, linked_x, 32, "Non-isolated", ha="center", size=8.7, weight="bold")
    label(fig, linked_x, 43, "% of peptides", ha="center", color=MID)
    for j, (letter, title, unit, metric, upper, ticks) in enumerate(columns):
        left = 64 + 125 * j
        ax = panel(fig, letter, title, left, top, width, 4 * step, (0, upper), ticks, left, 35)
        plots.append(ax)
        label(fig, left + width / 2, 43, unit, ha="center", color=MID)
        for k, cell in enumerate(CELLS):
            levels = data[cell, metric]
            base = k * step
            if j == 0:
                if k:
                    rule(fig, top + base, MID if k == 2 else RULE)
                label(fig, 4, top + base + 17, cell.replace("_", "/"), weight="bold", size=8.5)
                label(fig, 54, top + base + 40, "Mean", ha="right", weight="bold", size=8)
            for x in ticks:
                ax.plot([x, x], [base + 3, base + 31], lw=.55, color=GRID, zorder=0, clip_on=False)
            for p, (start, end) in zip(PACKINGS, levels):
                y = base + 7 + 10 * (p - 1)
                if j == 0:
                    label(fig, 52, top + y, str(p), color=MID, ha="right", size=8)
                plot_pair(ax, y, start, end)
            m = levels.mean(axis=0)
            label(fig, left + width / 2, top + base + 40, f"{m[0]:.2f} → {m[1]:.2f}",
                  weight="bold", ha="center", size=8.8, color=direction(m[1] - m[0]))
            if j == 2:
                linked = data[cell, "linked_pct"]
                for y, (u, v) in zip([7, 17, 27, 40], [*linked, linked.mean(axis=0)]):
                    label(fig, linked_x, top + base + y, f"{u:.2f} → {v:.2f}",
                          ha="center", size=8, weight="bold" if y == 40 else "normal",
                          color=INK if y == 40 else MID)
    return plots


def decomposition(fig, data):
    rule(fig, 269, MID, .75)
    title = "Q5/SC4: Trp and Phe each gain partners, but the peptide reaches fewer molecules"
    ticks = [-1, -.5, 0, .5, 1, 1.5]
    ax = panel(fig, "d", title, 140, 303, 289, 82, (-1.08, 1.58), ticks, 4, 285)
    label(fig, 4, 296, "Count per peptide", color=MID)
    label(fig, 140, 296, "Removed − retained", color=MID)
    label(fig, 429, 296, "Bars: means     Dots: packings 1–3", color=MID, ha="right")
    label(fig, 466, 296, "Mean change", color=MID, ha="center")
    for x in ticks:
        ax.axvline(x, lw=.8 if x == 0 else .5, color=MID if x == 0 else GRID, zorder=0)
    items = [("W", "Trp partners, W"), ("F", "Phe partners, F"),
             ("sites", "List entries, L = W + F"), ("I", "Shared partners, I"),
             ("U", "Distinct partners, U = L − I")]
    for i, (metric, name) in enumerate(items):
        y = 8 + 16 * i
        levels = data["Q5_SC4", metric]
        diffs = levels[:, 1] - levels[:, 0]
        assert ax.get_xlim()[0] < diffs.min() <= diffs.max() < ax.get_xlim()[1]
        mean = diffs.mean()
        tone = direction(mean)
        label(fig, 4, 303 + y, name, weight="bold" if i == 4 else "normal")
        ax.barh(y, mean, height=10, fc=tone, lw=0, zorder=2)
        ax.plot(diffs, y + np.array([-3.6, 0, 3.6]), ls="none", marker="o",
                ms=3.35, mfc=INK, mec="white", mew=.65, zorder=4)
        label(fig, 466, 303 + y, f"{mean:+.3f}".replace("-", "−"),
              weight="bold", size=9, color=tone, ha="center")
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
    audit("audit_figure_collisions", "collisions.txt", pdf, "--strict",
          "--json-out", QA / "collisions.json", "--overlay-pdf", QA / "collisions.pdf")
    write_overlay_pdf(ROOT / pdf, QA / "collisions.pdf", json.loads((QA / "collisions.json").read_text())["findings"])
    audit("audit_pdf_text", "fonts.json", pdf, "--min-pt", "5", "--json")
    with pymupdf.open(ROOT / pdf) as doc:
        page = doc[0]
        assert len(doc) == 1 and abs(page.rect.width - W) < .001 and abs(page.rect.height - H) < .001
        assert all("Arial" in f[3] and f[2] != "Type3" for f in page.get_fonts())
        assert "\ufffd" not in page.get_text() and "−0.849" in page.get_text()
        for dpi in (96, 180):
            page.get_pixmap(dpi=dpi).save(QA / f"preview-{dpi}.png")
        page.get_pixmap(dpi=300, colorspace=pymupdf.csGRAY).save(QA / "gray.png")
    svg = ET.parse(OUT / "figure2.svg")
    assert len(svg.findall(".//{http://www.w3.org/2000/svg}text")) > 60
    with Image.open(OUT / "figure2.png") as png:
        assert abs(png.width - 178 * 600 / 25.4) < 1 and abs(png.info["dpi"][0] - 600) < .01
    print("Figure 2 verified")


if __name__ == "__main__":
    main()
