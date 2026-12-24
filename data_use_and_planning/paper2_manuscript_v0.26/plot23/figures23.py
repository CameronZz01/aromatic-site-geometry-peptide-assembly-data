"""Regenerate Figures 2 and 3 from four local packing-level tables.

Requirements: NumPy, Matplotlib, Arial, PyMuPDF, Pillow; expose the
nature-figure QA scripts on PYTHONPATH. Run: python figures23.py
"""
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
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.transforms import ScaledTranslation
import numpy as np
from PIL import Image
import pymupdf
import audit_panel_alignment
from audit_panel_alignment import require_matplotlib_panel_alignment
from audit_figure_collisions import write_overlay_pdf

BASE = Path(__file__).resolve().parent
QA = BASE / "qa"
QA.mkdir(exist_ok=True)
AUDITS = Path(audit_panel_alignment.__file__).resolve().parent
INK, MID, RULE, LIGHT = "#22303C", "#506174", "#C9D1D8", "#EEF2F5"
LARGEST, OTHER, ISOLATED = "#1B5A96", "#5B9BD5", "#C9821A"
UP, DOWN = "#44576A", "#C8452B"
WIDTH = 504
font_manager.findfont("Arial", fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.size": 8.5,
    "svg.fonttype": "none", "svg.hashsalt": "two-three-26", "pdf.fonttype": 42,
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

    def heading(self, ax, dx, dy, code, s):
        for off, txt, size in ((0, code, 11), (13, s, 9.3)):
            tr = ax.transAxes + ScaledTranslation((dx+off)/72, dy/72, self.fig.dpi_scale_trans)
            ax.text(0, 1, txt, va="baseline", ha="left", transform=tr, size=size, weight="bold")

    def export(self, stem, ids, rows, cols=(), labels=True):
        fig = self.fig
        fig.canvas.draw()
        require_matplotlib_panel_alignment(
            fig, panel_ids=list(ids), row_groups=rows, column_groups=cols,
            require_panel_labels=labels, strict=True, tolerance_pt=1.5, gutter_tolerance_pt=1.5,
            json_out=QA / f"{stem}.alignment.json", overlay_svg=QA / f"{stem}.alignment.svg")
        fig.savefig(BASE / f"{stem}.pdf", metadata={"CreationDate": None})
        fig.savefig(BASE / f"{stem}.svg", metadata={"Date": None})
        fig.savefig(BASE / f"{stem}.png", dpi=600)
        plt.close(fig)
        audit("audit_figure_collisions", stem, f"{stem}.pdf", "--json-out", f"qa/{stem}.collision.json",
              "--overlay-pdf", f"qa/{stem}.collision.pdf", "--strict")
        # The CLI writes an overlay only for nonempty findings. Replace any stale diagnostic.
        findings = json.loads((QA / f"{stem}.collision.json").read_text())["findings"]
        write_overlay_pdf(BASE / f"{stem}.pdf", QA / f"{stem}.collision.pdf", findings)
        audit("audit_pdf_text", stem, f"{stem}.pdf", "--min-pt", "8")
        assert ET.parse(BASE / f"{stem}.svg").findall(".//{http://www.w3.org/2000/svg}text")
        with Image.open(BASE / f"{stem}.png") as im:
            assert im.width == 4200 and abs(im.info["dpi"][0] - 600) < .01
        with pymupdf.open(BASE / f"{stem}.pdf") as document:
            page = document[0]
            assert page.rect.width == WIDTH and page.rect.height == self.h
            assert all("Arial" in f[3] and f[2] != "Type3" for f in page.get_fonts())
            page.get_pixmap(dpi=300).save(QA / f"{stem}.preview.png")


def audit(script, stem, *args):
    result = subprocess.run([sys.executable, "-B", str(AUDITS / f"{script}.py"), *args],
                            capture_output=True, text=True, cwd=BASE)
    report = result.stdout + result.stderr
    (QA / f"{stem}.{script}.txt").write_text(report)
    print(report)
    result.check_returncode()


def num(value, digits=1, signed=False):
    return format(value, ("+" if signed else "") + f".{digits}f").replace("-", "−")


def arrow(ax, x1, x2, y, color, lw, head):
    dx = abs(ax.transData.transform((x1, y))[0] - ax.transData.transform((x2, y))[0])
    length = dx / ax.figure.dpi * 72
    if length < 3:
        ax.plot(x2, y, marker=">" if x2 > x1 else "<", ms=head*.74, color=color,
                mew=0, clip_on=False)
    else:
        head = min(head, .56*length)
        ax.add_patch(FancyArrowPatch((x1, y), (x2, y), lw=lw, color=color, shrinkA=0, shrinkB=0,
                                     arrowstyle=f"-|>,head_length={head},head_width={max(3,head)*.43}",
                                     joinstyle="miter", capstyle="butt", clip_on=False))


def figure2():
    rows = read("2", 12)
    p = Figure(288)
    fields = ("sharing_pct", "isolated_pct", "one_site", "largest_pct", "site_contacts", "shared")
    beads = ("original", "adapted")
    values = [np.stack([block(rows, fields, beads=b, aromatic_term=a)
                        for a in ("retained", "removed")], axis=1) for b in beads]
    panels = (("Sharing", "% of partners", 44, (0, 20, 40), (1, 1)),
              ("Isolated peptides", "% of peptides", 44, (0, 20, 40), (1, 2)),
              ("One-site partners", "per peptide", 10, (0, 5, 10), (2, 2)),
              ("Largest cluster", "% of peptides", 100, (0, 50, 100), (1, 1)))
    for x, txt in ((56, "Same direction in both bead sets"), (284, "Opposite directions")):
        p.label(x+105, 9, txt, weight="bold", size=9, ha="center")
        p.rule(x, 18, x+210, MID, .8)
    for k, (title, unit, limit, ticks, digits) in enumerate(panels):
        ax = p.ax(56+114*k, 48, 96, 88)
        p.heading(ax, -1, 15, "abcd"[k], title)
        ax.set(xlim=(0, limit), xticks=ticks, ylim=(88, 0), yticks=[])
        ax.spines["left"].set_visible(False)
        ax.text(.5, 1.01, unit, transform=ax.transAxes, ha="center", va="bottom", color=MID)
        ax.axhline(43, lw=.6, color=RULE)
        for m, y in enumerate((18, 62)):
            v = values[m][:, :, k]
            mean = v.mean(axis=0)
            sign = np.sign(v[:, 1]-v[:, 0])
            assert abs(sign.sum()) == 3
            color = UP if sign[0] > 0 else DOWN
            for x in ticks:
                ax.plot([x]*2, [y-15, y+6], lw=.55, color=RULE, zorder=0)
            for (x1, x2), off in zip(v, (-13, -9, -5)):
                arrow(ax, x1, x2, y+off, color, .7, 3.2)
            arrow(ax, *mean, y+2.5, color, 2, 6.4)
            t = " → ".join(num(x, digits[m]) for x in mean)
            ax.text(.5*limit, y+14, t, ha="center", va="center", weight="bold", color=color)
            if k == 0:
                p.label(45, 48+y+1, beads[m].capitalize()+"\nbeads", ha="right", weight="bold")
    p.label(4, 163, "Trp–Phe term retained → removed", weight="bold")
    for x, lw, s in ((173, .7, "One starting packing"), (300, 2., "Mean of three packings (also in numbers)")):
        p.fig.add_artist(FancyArrowPatch((x/WIDTH, 1-163/p.h), ((x+20)/WIDTH, 1-163/p.h),
                                         transform=p.fig.transFigure, arrowstyle="-|>", mutation_scale=9+lw*2,
                                         lw=lw, color=MID))
        p.label(x+24, 163, s)
    p.rule(4, 176, 500, MID, .7)
    e = p.ax(4, 207, 496, 78, off=True)
    p.heading(e, 0, 15, "e", "Change per peptide (removed minus retained)")
    p.label(500, 189, "Each shared partner counts at both sites.", ha="right")
    for x, s in ((0, "Bead set"), (145, "Δ Site contacts"), (279, "Δ Shared partners"), (423, "Δ One-site partners")):
        e.text(x, 4, s, ha="center" if x else "left", va="center", weight="bold")
    e.hlines([14, 43, 72], 0, 496, colors=[MID, RULE, MID], linewidths=.6)
    for m, y in enumerate((28, 57)):
        d = values[m][:, 1, :] - values[m][:, 0, :]
        assert np.allclose(d[:, 2], d[:, 4] - 2*d[:, 5])
        a, b, c = d.mean(0)[[4, 5, 2]]
        assert np.isclose(round(a, 1) - 2*round(b, 1), round(c, 1))
        e.text(0, y, beads[m].capitalize(), ha="left", va="center", weight="bold")
        for x, s in ((145, num(a, signed=True)), (205, "−"), (243, "2  ×"), (279, num(b)),
                     (351, "="), (423, num(c, signed=True))):
            e.text(x, y, s, ha="center", va="center", size=11, weight="bold" if x == 423 else "normal",
                   color=(UP if c > 0 else DOWN) if x == 423 else INK)
    p.export("figure2", "abcde", [list("abcd")])


def figure3():
    a_rows, b_rows, c_rows = read("3a", 30), read("3b", 12), read("3c", 24)
    p = Figure(504)
    a = p.ax(4, 22, 496, 166, off=True)
    p.heading(a, 0, 10, "a", "Cluster membership (% of all peptides in each box)")
    p.label(500, 9, "Mean of three starting packings", ha="right")
    columns = [(0, "Sequence"), (59, "Beads"), (101, "Peptides"), (144, "Term"),
               (245, "Composition (100%)"), (346, "Largest"), (412, "Other clusters"), (473, "Isolated")]
    colors = (LARGEST, OTHER, ISOLATED)
    fields = ("largest_pct", "other_clusters_pct", "isolated_pct")
    for x, title in columns:
        a.text(x, 5, title, ha="center" if x else "left", va="center", weight="bold", size=8.3)
    a.hlines(14, 0, 316, colors=MID, linewidths=.6)
    for (x, _), col in zip(columns[-3:], colors):
        a.hlines(14, x-23, x+23, colors=col, linewidths=2.5)
    for i, (seq, model) in enumerate((("WFD", "original"), ("WFD", "adapted"), ("KWW", "adapted"),
                                      ("KFF", "adapted"), ("FFK", "adapted"))):
        y = 29+30*i
        n = 1200 if seq in ("KFF", "FFK") else 600
        a.text(0, y, seq, va="center", weight="bold")
        a.text(59, y, model.capitalize(), ha="center", va="center")
        a.text(101, y, f"{n:,}", ha="center", va="center")
        for arm, yp in (("retained", y-6.3), ("removed", y+6.3)):
            parts = block(a_rows, fields, sequence=seq, beads=model, peptides=n, aromatic_term=arm)
            assert np.allclose(parts.sum(1), 100) and np.all(parts >= 0)
            a.text(144, yp, arm.capitalize(), ha="center", va="center")
            left = 174
            for k, (v, col) in enumerate(zip(parts.mean(0), colors)):
                w = 1.42*v
                a.add_patch(Rectangle((left, yp-4.6), w, 9.2, facecolor=col, linewidth=0))
                left += w
                s = "<0.01" if 0 < v < .005 else num(v, 2 if k == 2 else 1)
                a.text(columns[5+k][0], yp, s, ha="center", va="center",
                       weight="bold" if k == 0 else "normal")
        a.hlines(y+15, 0, 496, colors=MID if i == 4 else RULE, linewidths=.6)

    # Coefficient levels are discrete settings, not a continuous or fitted response.
    fields = ("spacing_nm", "sharing_pct", "largest_pct")
    metrics = (("Site spacing (nm)", (.5, 1.2), (.6, .8, 1., 1.2), INK),
               ("Sharing (% of partners)", (0, 40), (0, 10, 20, 30, 40), INK),
               ("Largest cluster (% of peptides)", (0, 100), (0, 25, 50, 75, 100), LARGEST))
    free = np.stack([block(b_rows, fields, coefficient_kJ_per_mol=k) for k in (75, 25, 5, 0)], axis=1)
    held = [np.stack([block(c_rows, fields, n=6, target_nm=t, coefficient_kJ_per_mol=k)
                      for k in (25, 5)], axis=1) for t in (.95, .80)]
    for group, top, n, label in (("b", 229, 3, "WFD, adapted beads: no spacing restraint"),
                                 ("c", 378, 6, "WFD, adapted beads: spacing restrained")):
        for j, (title, limits, ticks, color) in enumerate(metrics):
            x = 26+167*j
            ax = p.ax(x, top, 136, 75)
            if j == 0:
                p.heading(ax, -22, 24, group, label)
            ax.set(ylim=limits, yticks=ticks)
            ax.tick_params(axis="both", pad=2)
            ax.set_title(title, color=color, size=8.5, pad=6)
            for tick in ticks:
                ax.axhline(tick, color=RULE, lw=.5, zorder=0)
            if group == "b":
                series = [(np.arange(4), free)]
                ax.set(xlim=(-.4, 3.4), xticks=range(4), xticklabels=(75, 25, 5, 0))
            else:
                series = [([0, 1], held[0]), ([2.4, 3.4], held[1])]
                ax.set(xlim=(-.4, 3.8), xticks=(0, 1, 2.4, 3.4), xticklabels=(25, 5, 25, 5))
                for center, target in ((.5, .95), (2.9, .8)):
                    cx = x + (center+.4)*136/4.2
                    p.rule(cx-29, top+91, cx+29, MID)
                    p.label(cx, top+100, f"Target {target:.2f} nm", ha="center", size=8.2, weight="bold")
            for xx, a3 in series:
                assert np.all((a3[:, :, j] >= limits[0]) & (a3[:, :, j] <= limits[1]))
                for v in a3[:, :, j]:
                    ax.plot(xx, v, lw=.65, color="#8FA5B8", marker="o", ms=2.3, mew=0)
                ax.plot(xx, a3[:, :, j].mean(0), lw=1.65, color=color, marker="o", ms=4.2, mew=0)
        for x, w, sz, col, text in ((302, .65, 2.3, "#8FA5B8", f"{n} individual packings"),
                                    (425, 1.65, 4.2, INK, "Mean")):
            p.fig.add_artist(Line2D([x/WIDTH, (x+17)/WIDTH], [1-(top-27)/p.h]*2,
                                    color=col, marker="o", ms=sz, mew=0, lw=w))
            p.label(x+23, top-27, text)
        p.label(252, top+(98 if group == "b" else 116), "Trp–Phe coefficient (kJ/mol)", ha="center")
    p.rule(4, 336, 500, MID)
    p.export("figure3", ["a", "b1", "b2", "b3", "c1", "c2", "c3"],
             [["b1", "b2", "b3"], ["c1", "c2", "c3"]],
             [[f"b{i}", f"c{i}"] for i in (1, 2, 3)], labels=False)


if __name__ == "__main__":
    audit("validate_figure", "source", "figures23.py")
    figure2()
    figure3()
