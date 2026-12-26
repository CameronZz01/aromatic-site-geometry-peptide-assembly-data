"""Draw Figures 8 and 9 from the TSV files; optional argument: 8 or 9."""
from pathlib import Path
import csv
import itertools
from statistics import mean
import json
import subprocess
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation
try:
    import pymupdf
except ModuleNotFoundError:
    pymupdf = None

import audit_panel_alignment
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parents[1] / "figures"
QA = HERE.parents[1] / "qa" / "fig48"
AUDITS = Path(audit_panel_alignment.__file__).resolve().parent
INK, BLUE, RED, MUTED, GRID, LIGHT = "#22303C", "#165E8A", "#B63F27", "#526475", "#BFCDD5", "#E5EBEF"
BLUE_600, BLUE_1200 = "#1E5B88", "#9EC3DE"
RED_600, RED_1200 = "#B84327", "#ECA892"
BAND_BG = "#F4F7FA"

font_manager.findfont("Arial", fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 8.3, "text.color": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.linewidth": .65, "axes.edgecolor": MUTED, "legend.frameon": False,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "xtick.major.width": .6, "ytick.major.width": .6,
    "xtick.major.size": 2.4, "ytick.major.size": 0,
    "svg.fonttype": "none", "pdf.fonttype": 42, "svg.hashsalt": "presentation48-v296",
})


def data(name):
    with (HERE / (name + ".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def canvas(height):
    return plt.figure(figsize=(7, height / 72), dpi=600, facecolor="white")


def panel(f, x, top, width, height):
    h = f.get_figheight() * 72
    a = f.add_axes((x/504, 1 - (top+height)/h, width/504, height/h))
    a.set_axisbelow(True)
    return a


def offset(a, x, y):
    return a.transAxes + ScaledTranslation(x/72, y/72, a.figure.dpi_scale_trans)


def letter(a, code, dx, dy=7):
    a.text(0, 1, code, transform=offset(a, dx, dy), fontsize=11,
           fontweight="bold", va="baseline")


def key(a, x, y, text, symbol, color, hollow=False):
    a.plot(0, 1, marker=symbol, mec=color, mfc="white" if hollow else color,
           mew=.95, ms=4.3, transform=offset(a, x, y+2.7), clip_on=False, ls="none")
    a.text(0, 1, text, transform=offset(a, x+6, y), va="baseline", fontsize=8.1)


def bar_key(a, x, label, colors):
    for i, (face, edge) in enumerate(zip(colors, (BLUE_600, RED_600))):
        a.plot(0, 1, marker="s", ms=5.6, mfc=face, mec=edge, mew=.65,
               transform=offset(a, x+8*i, 26), clip_on=False, ls="none")
    a.text(0, 1, label, transform=offset(a, x+15, 23.4), va="baseline", fontsize=8.3)


def range_dot(a, y, center, lo, hi, color, marker="o", hollow=False):
    assert a.get_xlim()[0] < lo <= center <= hi < a.get_xlim()[1]
    a.errorbar(center, y, xerr=[[center-lo], [hi-center]], marker=marker, color=color,
               ms=4.6, mec=color, mew=.95, mfc="white" if hollow else color,
               capsize=2.4, elinewidth=1, zorder=4)


def axis(a, xlim, ticks, xlabel, labels, zero_reference=True):
    a.set_xlim(*xlim)
    a.set_xticks(ticks)
    a.set_xlabel(xlabel, labelpad=3.3, fontsize=8.4)
    a.set_yticks(range(len(labels)), labels)
    a.set_ylim(len(labels)-.45, -.55)
    a.grid(axis="x", color=LIGHT, lw=.5)
    if zero_reference and xlim[0] < 0 < xlim[1]:
        a.axvline(0, color=MUTED, lw=.72, zorder=1)


def isomer_panel(a, rows, code, model_name, ylim, ticks):
    assert len(rows) == 34
    assert sum(float(r["closer_minus_farther_main_pp"]) < 0 for r in rows) == (0 if code == "a" else 8)
    letter(a, code, -44, 7)
    if code == 'a':
        bar_key(a, 145, '600 peptides', (BLUE_600, RED_600))
        bar_key(a, 234, '1,200 peptides', (BLUE_1200, RED_1200))
    a.text(0,.5,model_name, transform=offset(a, -39, 0), ha="center", va="center",
           fontsize=8.7, weight="bold", rotation=90, rotation_mode="anchor")
    a.set_ylim(*ylim)
    a.set_yticks(ticks)
    a.set_ylabel("Δ Sharing, closer − farther (pp)", fontsize=8.2, labelpad=5)
    a.tick_params(axis="x", length=0, pad=3)
    a.spines["bottom"].set_visible(False)
    a.grid(axis="y", color=LIGHT, lw=.55, zorder=1)

    x = 0.0
    groups = []
    positions = []
    bar_w = 0.74
    for (length, family), members in itertools.groupby(rows, key=lambda r: (r["length"], r["family"])):
        subset = list(members)
        start = x
        for r in subset:
            positions.append(x)
            y = float(r["closer_minus_farther_main_pp"])
            assert ylim[0] < y < ylim[1]
            large = r["peptides"] == "1200"
            if y >= 0:
                fc = BLUE_1200 if large else BLUE_600
                ec = BLUE_600
            else:
                fc = RED_1200 if large else RED_600
                ec = RED_600
            a.bar(x, y, width=bar_w, bottom=0.0, color=fc, edgecolor=ec,
                  linewidth=0.75 if (large or y < 0) else 0.45, zorder=3)
            x += 1.0
        groups.append((length, family, start, x - 1.0))
        x += 0.92

    x_min, x_max = -0.95, groups[-1][3] + 0.95
    a.set_xlim(x_min, x_max)
    a.axhline(0, lw=.75, color=INK, zorder=4)

    for b_idx, (length, clusters) in enumerate(itertools.groupby(groups, key=lambda v: v[0])):
        batch = list(clusters)
        left = batch[0][2] - 0.95 if b_idx > 0 else x_min
        right = batch[-1][3] + 0.95 if b_idx < 3 else x_max
        if b_idx % 2 == 1:
            a.axvspan(left, right, color=BAND_BG, zorder=0)
        if b_idx > 0:
            a.axvline(left, color=GRID, lw=.65, zorder=2)
        a.annotate(f"{length} residues", xy=((left+right)/2, 1), xycoords=("data", "axes fraction"),
                   xytext=(0, 5), textcoords="offset points", ha="center", color=MUTED, weight="bold")

    a.set_xticks([(left+right)/2 for _, _, left, right in groups],
                 [family for _, family, _, _ in groups], fontsize=8.0)
    for tick, (length, family, _, _) in zip(a.get_xticklabels(), groups):
        if code == "b" and family == "KFF" and int(length) >= 5:
            tick.set_color(RED_600)
            tick.set_weight("bold")
    return positions


def sequence_track(a, b, columns):
    """Identify the closer sequence arrangement and shared 1–34 column numbers."""
    def tile(x, y, adjacent, gid):
        a.add_patch(Rectangle(
            ((x-4.0)/504, (y-2.9)/height), 8.0/504, 5.8/height,
            transform=a.figure.transFigure, clip_on=False, gid=gid,
            edgecolor=INK if adjacent else "#8CA5AE", facecolor=INK if adjacent else "#DAE7EB",
            linewidth=.55))

    def label(x, y, value, fontsize=8.1, **opts):
        a.figure.text(x/504, y/height, value, va="center", fontsize=fontsize, **opts)

    height = a.figure.get_figheight()*72
    base = a.get_position().y0 * height
    label(142, base-22, "Closer isomer:", weight="bold")
    for x, adjacent, name in ((216, True, "Adjacent"), (278, False, "One intervening residue")):
        tile(x, base-22, adjacent, "key-" + str(adjacent))
        label(x+8, base-22, name)
    for i, (ax, code, (rows, positions)) in enumerate(zip((a, b), "ab", columns)):
        y = base - 34 - 10*i
        label(42, y, f"Panel {code}", ha="right", weight="bold")
        for j, (row, position) in enumerate(zip(rows, positions), 1):
            d = float(row["d_main"])
            assert d and row["closer_main"] == ("adjacent" if d > 0 else "1,3")
            x = ax.transData.transform((position, 0))[0]*72/ax.figure.dpi
            tile(x, y, d > 0, f"closer-{code}-{j:02d}")
    y_col = base - 55
    label(42, y_col, "Col.", ha="right", weight="bold", color=MUTED, fontsize=7.5)
    for j, position in enumerate(columns[0][1], 1):
        x = a.transData.transform((position, 0))[0]*72/a.figure.dpi
        label(x, y_col, str(j), ha="center", color=MUTED, fontsize=7.0, gid=f"col-idx-{j:02d}")


def figure8():
    f = canvas(506)
    a, b = [panel(f, 48, top, 452, 124) for top in (36, 237)]
    c, d = [panel(f, x, 395, 176, 82) for x in (65, 320)]
    rows = data("isomers")
    columns = []
    for ax, model, code, title, ylim, ticks in (
        (a, "M3", "a", "Adapted Martini 3", (-7.5, 40), [-5, 0, 10, 20, 30, 40]),
        (b, "M2", "b", "Martini 2.1", (-7.5, 40), [-5, 0, 10, 20, 30, 40]),
    ):
        selected = [r for r in rows if r["model"] == model]
        positions = isomer_panel(ax, selected, code, title, ylim, ticks)
        columns.append((selected, positions))
    assert len(rows) == 68
    assert columns[0][1] == columns[1][1]
    for r, s in zip(columns[0][0], columns[1][0]):
        assert all(r[k] == s[k] for k in ("one_three", "adjacent", "peptides", "family", "length"))
    sequence_track(a, b, columns)

    letter(c, "c", -61)
    letter(d, "d", -61)
    key(c, 2, 7, "Trp backbone", "^", MUTED)
    key(c, 92, 7, "Aromatic sites", "v", BLUE, True)
    key(d, 0, 7, "Springs retained", "D", MUTED)
    key(d, 92, 7, "Springs off", "D", BLUE, True)
    axis(c, (-.105, .14), [-.1, -.05, 0, .05, .1], "Distance, springs off − retained (nm)",
         ["SWKWS", "SKWWS"])
    axis(d, (-8, 8), [-8, -4, 0, 4, 8], "SWKWS − SKWWS (pp)",
         ["Sharing", "100 ns\nretention"])
    sep = data("spring_distance")
    order = data("spring_order")
    for ax in c, d:
        ax.axhline(.5, color=LIGHT, lw=.5, zorder=0)
    for i, (seq, metric) in enumerate((("SWKWS", "O"), ("SKWWS", "R100"))):
        for v, arm, dy, col, mark, hollow in (
            ("B", "A", -.18, MUTED, "o", False),
            ("d", "SPRING0", .18, BLUE, "s", True),
        ):
            vals = [float(r[f"delta_{v}_nm"]) for r in sep if r["sequence"] == seq]
            assert len(vals) == 3
            range_dot(c, i+dy, mean(vals), min(vals), max(vals), col, "^" if v=="B" else "v", hollow)
            r, = [r for r in order if r["metric"] == metric and r["arm"] == arm]
            range_dot(d, i+dy, *[100*float(r[k]) for k in ("center", "lo", "hi")], col, "D", hollow)
    export(f, 8, [a,b,c,d], [["c", "d"]], [["a", "b"]])


def figure9():
    f = canvas(330)
    a, b, c, d = [panel(f, x, top, 181, 102) for top in (20, 188) for x in (63, 313)]
    for ax, code in zip((a,b,c,d), "abcd"):
        letter(ax, code, -9)
    key(b, 15, 7, "≥1 shared partner", "o", INK)
    key(b, 106, 7, "No partner", "s", INK, True)
    labels = ["AA-C", "AA-F", "M3 retained", "M3 off"]
    for ax in a, b:
        quantity = "Reference orientation" if ax is a else "Partner state"
        axis(ax, (-5, 105), [0, 25, 50, 75, 100], quantity + "\n(% of all KWW peptide–frames, 147 mM)", labels, zero_reference=False)
        ax.axhline(1.5, color=GRID, lw=.6, zorder=0)
    kw = data("kww_percent")
    colors = {"AA-C": BLUE, "AA-F": RED, "M3-A": MUTED, "M3-OFF": MUTED}
    for i, (model, col) in enumerate(colors.items()):
        for ax in (a, b):
            ax.get_yticklabels()[i].set_color(col)
        for ax, var, pos, symbol, open_mark in (
            (a, "reference_angle", i, "o", False),
            (b, "common_partner", i-.17, "o", False),
            (b, "no_partner", i+.17, "s", True),
        ):
            r, = [r for r in kw if r["model"] == model and r["event"] == var]
            range_dot(ax, pos, *[float(r[k]) for k in ("center", "lo", "hi")],
                      col, symbol, open_mark)
    key(c, 131, 7, "Batch A", "o", INK)
    key(c, 186, 7, "Batch B", "s", INK, True)
    wf = data("wfd_contrasts")
    groups = list(itertools.product(("AA-C", "AA-F"), ("147", "300")))
    for ax, metric, limits, ticks, title in (
        (c, "mapped_site_spacing_nm", (-.25, .025), [-.2, -.15, -.1, -.05, 0], "Site spacing (nm)\nWFD − WDF"),
        (d, "O_frame_weighted", (-16, 16), [-15, -10, -5, 0, 5, 10, 15], "Sharing fraction in peptides with partners (pp)\nWFD − WDF"),
    ):
        axis(ax, limits, ticks, title, [f"{m}   {n} mM" for m, n in groups])
        ax.axhline(1.5, color=GRID, lw=.6, zorder=0)
        for i, (model, level) in enumerate(groups):
            col = colors[model]
            ax.get_yticklabels()[i].set_color(col)
            for batch, dy, mark, hollow in (("A", -.17, "o", False), ("B", .17, "s", True)):
                r, = [r for r in wf if r["configuration"] == model and r["nominal_mM"] == level
                      and r["metric"] == metric and r["batch"] == batch]
                range_dot(ax, i+dy, *[float(r[k]) for k in ("center", "lo", "hi")],
                          col, mark, hollow)
    export(f, 9, [a,b,c,d], [["a","b"], ["c","d"]], [["a","c"], ["b","d"]])


def audit(script, *args):
    result = subprocess.run([sys.executable, "-B", str(AUDITS / (script + ".py")), *args],
                            text=True, capture_output=True)
    if result.stderr:
        print(result.stderr)
    if "--json" in args and not result.returncode:
        print(script, "OK")
    else:
        print(result.stdout)
    result.check_returncode()
    return result.stdout.replace(str(HERE) + "/", "").replace(str(OUTPUT) + "/", "")


def export(f, n, axes, row_groups, col_groups):
    stem = f"figure{n}"
    qa = QA
    qa.mkdir(parents=True, exist_ok=True)
    pdf = OUTPUT / (stem + ".pdf")
    f.canvas.draw()
    require_matplotlib_panel_alignment(
        f, axes=axes, panel_ids=list("abcd"), row_groups=row_groups, column_groups=col_groups,
        require_panel_labels=True, strict=True, tolerance_pt=1.5, gutter_tolerance_pt=1.5,
        json_out=qa / (stem + ".alignment.json"), overlay_svg=qa / (stem + ".alignment.svg"),
    )
    f.savefig(pdf, facecolor="white", metadata={"CreationDate": None})
    f.savefig(OUTPUT / (stem + ".svg"), facecolor="white", metadata={"Date": None})
    f.savefig(OUTPUT / (stem + ".png"), facecolor="white", dpi=600)
    plt.close(f)
    report = audit("audit_pdf_text", pdf, "--min-pt", "6.5" if n == 8 else "5", "--json")
    (qa / (stem + ".text.json")).write_text(report, encoding="utf-8")
    if pymupdf is not None:
        collision_file = qa / (stem + ".collisions.json")
        audit("audit_figure_collisions", pdf, "--json-out", collision_file,
              "--overlay-pdf", qa / (stem + ".collisions.pdf"))
        report = json.loads(collision_file.read_text(encoding="utf-8"))
        if "pdf" in report:
            report["pdf"] = pdf.name
            collision_file.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        with pymupdf.open(pdf) as doc:
            page = doc[0]
            assert page.rect.width == 504
            assert len(page.get_text().splitlines()) > 10
            page.get_pixmap(matrix=pymupdf.Matrix(2, 2)).save(qa / (stem + ".preview.png"))
    assert (OUTPUT / (stem + ".svg")).read_text(encoding="utf-8").count("<text") > 10


if __name__ == "__main__":
    report = audit("validate_figure", Path(__file__), "--json")
    numbers = sys.argv[1:] or ("8", "9")
    for number in numbers:
        qa = QA
        qa.mkdir(parents=True, exist_ok=True)
        (qa / f"figure{number}.source.json").write_text(report, encoding="utf-8")
        {"8": figure8, "9": figure9}[number]()
