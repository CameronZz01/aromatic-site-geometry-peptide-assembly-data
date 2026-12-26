"""Draw Figure 3."""
import csv
import json
import sys
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image
try:
    import pymupdf
except ModuleNotFoundError:
    pymupdf = None
import audit_panel_alignment
from audit_panel_alignment import require_matplotlib_panel_alignment
from audit_figure_collisions import write_overlay_pdf

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
OUT = ROOT / "figures"
QA = ROOT / "qa/fig3"
QA.mkdir(parents=True, exist_ok=True)
AUDITS = Path(audit_panel_alignment.__file__).resolve().parent
INK, MID, RULE, LIGHT = "#22303C", "#506174", "#C9D1D8", "#EEF2F5"
LARGEST, OTHER, ISOLATED = "#205A80", "#86B9E1", "#D88C28"
WIDTH = 504
font_manager.findfont("Arial", fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.size": 8.5,
    "svg.fonttype": "none", "svg.hashsalt": "fig3-v0296", "pdf.fonttype": 42,
    "text.color": INK, "axes.edgecolor": MID, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
    "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.right": False,
    "axes.spines.top": False, "figure.facecolor": "white", "savefig.facecolor": "white",
    "legend.frameon": False, "axes.unicode_minus": True,
})


def read(name, n):
    with (BASE / f"data/figure{name}_packings.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == n
    return rows


def block(rows, fields, n=3, **groups):
    records = sorted((r for r in rows if all(r[k] == str(v) for k, v in groups.items())),
                     key=lambda r: int(r["packing"]))
    assert [int(r["packing"]) for r in records] == list(range(1, n+1))
    values = np.array([[float(r[k]) for k in fields] for r in records])
    assert np.isfinite(values).all()
    return values


class Figure:
    def __init__(self, h):
        self.h = h
        self.fig = plt.figure(figsize=(7.0, h/72), dpi=300)

    def ax(self, x, top, w, h, off=False):
        ax = self.fig.add_axes((x/WIDTH, 1-(top+h)/self.h, w/WIDTH, h/self.h))
        if off:
            ax.set_axis_off()
            ax.set(xlim=(0, w), ylim=(h, 0))
        return ax

    def label(self, x, top, s, **kw):
        return self.fig.text(x/WIDTH, 1-top/self.h, s, va="center", **kw)

    def rule(self, x, y, end, color=RULE, lw=.6):
        self.fig.add_artist(Line2D([x/WIDTH, end/WIDTH], [1-y/self.h]*2, color=color, lw=lw))

    def letter(self, ax, dx, dy, code):
        tr = ax.transAxes + ScaledTranslation(dx/72, dy/72, self.fig.dpi_scale_trans)
        ax.text(0, 1, code, va="baseline", ha="left", transform=tr, size=11, weight="bold")

    def export(self, stem, ids, rows, cols=(), labels=True):
        fig = self.fig
        fig.canvas.draw()
        require_matplotlib_panel_alignment(
            fig, panel_ids=list(ids), row_groups=rows, column_groups=cols,
            require_panel_labels=labels, strict=True, tolerance_pt=1.5, gutter_tolerance_pt=1.5,
            json_out=QA / f"{stem}.alignment.json", overlay_svg=QA / f"{stem}.alignment.svg")
        fig.savefig(OUT / f"{stem}.pdf", metadata={"CreationDate": None})
        fig.savefig(OUT / f"{stem}.svg", metadata={"Date": None})
        fig.savefig(OUT / f"{stem}.png", dpi=600)
        plt.close(fig)
        audit("audit_pdf_text", stem, str(OUT / f"{stem}.pdf"), "--min-pt", "7.5")
        if pymupdf is not None:
            audit("audit_figure_collisions", stem, str(OUT / f"{stem}.pdf"),
                  "--json-out", str(QA / f"{stem}.collision.json"),
                  "--overlay-pdf", str(QA / f"{stem}.collision.pdf"), "--strict")
            findings = json.loads((QA / f"{stem}.collision.json").read_text())["findings"]
            write_overlay_pdf(OUT / f"{stem}.pdf", QA / f"{stem}.collision.pdf", findings)
            with pymupdf.open(OUT / f"{stem}.pdf") as document:
                page = document[0]
                assert page.rect.width == WIDTH and page.rect.height == self.h
                assert all("Arial" in f[3] and f[2] != "Type3" for f in page.get_fonts())
                page.get_pixmap(dpi=300).save(QA / f"{stem}.preview.png")
        assert ET.parse(OUT / f"{stem}.svg").findall(".//{http://www.w3.org/2000/svg}text")
        with Image.open(OUT / f"{stem}.png") as im:
            assert im.width == 4200 and abs(im.info["dpi"][0] - 600) < .01
        print("Figure 3 verified")


def audit(script, stem, *args):
    result = subprocess.run([sys.executable, "-B", str(AUDITS / f"{script}.py"), *args],
                            capture_output=True, text=True, cwd=BASE)
    report = result.stdout + result.stderr
    (QA / f"{stem}.{script}.txt").write_text(report)
    if result.returncode:
        print(report)
    result.check_returncode()


def figure3():
    a_rows, b_rows, c_rows = read("3a", 30), read("3b", 12), read("3c", 24)
    p = Figure(462)
    a = p.ax(4, 5, 496, 185, off=True)
    p.letter(a, 0, -8, "a")
    colors = (LARGEST, OTHER, ISOLATED)
    fields = ("largest_pct", "other_clusters_pct", "isolated_pct")
    x0, span = 182, 306
    for x, title in [(34, "Sequence"), (77, "Beads"), (117, "Peptides"), (153, "Torsion")]:
        a.text(x, 5, title, ha="center", va="center", weight="bold", size=8.3)
    for x, cat, col in zip((213, 310, 407), ("Largest cluster", "Other clusters", "Isolated"), colors):
        a.plot(x, 5, "s", ms=6, mfc=col, mec="none")
        a.text(x+7, 5, cat, va="center")
    a.hlines(14, 0, 496, colors=MID, linewidths=.6)
    for tick in (0, 25, 50, 75, 100):
        x = x0 + span * tick/100
        a.vlines(x, 16, 165, colors=RULE, linewidths=.45, zorder=.5)
        a.text(x, 171, str(tick), ha="center", va="center", size=8)
    a.text(x0+span/2, 182, "Peptides (% of box)", ha="center", va="center")
    for i, (seq, model) in enumerate((("WFD", "original"), ("WFD", "adapted"), ("KWW", "adapted"),
                                      ("KFF", "adapted"), ("FFK", "adapted"))):
        y = 29+30*i
        n = 1200 if seq in ("KFF", "FFK") else 600
        a.text(34, y, seq, ha="center", va="center", weight="bold")
        a.text(77, y, model.capitalize(), ha="center", va="center")
        a.text(117, y, f"{n:,}", ha="center", va="center")
        for arm, yp in (("retained", y-6.3), ("removed", y+6.3)):
            parts = block(a_rows, fields, sequence=seq, beads=model, peptides=n, aromatic_term=arm)
            assert np.allclose(parts.sum(1), 100) and np.all(parts >= 0)
            a.text(153, yp, arm.capitalize(), ha="center", va="center")
            left = x0
            for v, col in zip(parts.mean(0), colors):
                w = span * v / 100
                a.add_patch(Rectangle((left, yp-4.6), w, 9.2, facecolor=col, linewidth=0))
                left += w
            assert np.isclose(left, x0 + span)
        a.hlines(y+15, 0, 496, colors=MID if i == 4 else RULE, linewidths=.6)

    fields = ("spacing_nm", "sharing_pct", "largest_pct")
    metrics = (("Site spacing (nm)", (.5, 1.2), (.6, .8, 1., 1.2), INK),
               ("Sharing fraction (%)", (0, 40), (0, 10, 20, 30, 40), INK),
               ("Largest cluster (%)", (0, 100), (0, 25, 50, 75, 100), LARGEST))
    free = np.stack([block(b_rows, fields, coefficient_kJ_per_mol=k) for k in (75, 25, 5, 0)], axis=1)
    held = [np.stack([block(c_rows, fields, n=6, target_nm=t, coefficient_kJ_per_mol=k)
                      for k in (25, 5)], axis=1) for t in (.95, .80)]
    for group, top in (("b", 213), ("c", 331)):
        for j, (title, limits, ticks, color) in enumerate(metrics):
            x = 42+166*j
            ax = p.ax(x, top, 121, 79)
            if j == 0:
                p.letter(ax, -38, 4, group)
            ax.set(ylim=limits, yticks=ticks)
            ax.tick_params(axis="both", pad=2)
            ax.set_ylabel(title, labelpad=3, size=8.5)
            for tick in ticks:
                ax.axhline(tick, color=RULE, lw=.5, zorder=0)
            if group == "b":
                series = [(np.arange(4), free)]
                ax.set(xlim=(-.4, 3.4), xticks=range(4), xticklabels=(75, 25, 5, 0))
            else:
                series = [([0, 1], held[0]), ([2.4, 3.4], held[1])]
                ax.set(xlim=(-.4, 3.8), xticks=(0, 1, 2.4, 3.4), xticklabels=(25, 5, 25, 5))
                for center, target in ((.5, .95), (2.9, .8)):
                    cx = x + (center+.4)*121/4.2
                    p.rule(cx-26, top+95, cx+26, MID)
                    p.label(cx, top+103, f"Target {target:.2f} nm", ha="center", size=8.2, weight="bold")
            for xx, a3 in series:
                assert np.all((a3[:, :, j] >= limits[0]) & (a3[:, :, j] <= limits[1]))
                for v in a3[:, :, j]:
                    ax.plot(xx, v, lw=.65, color="#8FA5B8", marker="o", ms=2.3, mew=0)
                ax.plot(xx, a3[:, :, j].mean(0), lw=1.65, color=color, marker="o", ms=4.2, mew=0)
        p.label(252, top+(102 if group == "b" else 120), "Trp–Phe coefficient (kJ/mol)", ha="center")
    p.export("figure3", ["a", "b1", "b2", "b3", "c1", "c2", "c3"],
             [["b1", "b2", "b3"], ["c1", "c2", "c3"]],
             [[f"b{i}", f"c{i}"] for i in (1, 2, 3)], labels=False)


if __name__ == "__main__":
    audit("validate_figure", "source", "figures23.py")
    figure3()
