"""Draw Figure 6."""
import csv
import hashlib
import json
import math
from collections import defaultdict
from itertools import product
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image
from scipy.stats import t
from alignment import check

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parents[1] / "paper2_manuscript_v0.29.1/numerical_supplement/source/aa29"
ASSETS = ROOT / "pymol_assets"
OUT = ROOT.parent / "figures"
W, H = 504, 504
INK, MID, BLUE, RUST = "#192F41", "#425C70", "#176791", "#B54D23"
GRID, RULE, AMBER, PURPLE = "#E1E9EE", "#C7D5DF", "#985A0C", "#853B8A"
ARMS = {"WFD/WDF": ("near", "far"), "KWW/WKW": ("short", "mid")}
MODELS = ("AA-C", "AA-F")
STARTS = tuple(f"{b}/p{p}" for b, p in product("AB", (1, 2, 3)))
MAIN = ("main", "atom_0.45")


def table(stem, n, keys):
    with (DATA / (stem + ".tsv")).open(encoding="utf-8", newline="") as fp:
        rows = list(csv.DictReader(fp, delimiter="\t"))
    indexed = {tuple(r[k] for k in keys): r for r in rows}
    assert len(indexed) == len(rows) == n
    return indexed


def verify():
    """Verify all arms, starts and CIs before selecting the main 0.45-nm panel."""
    keys = ["window", "criterion", "system"]
    runs = table("per_run_metrics", 480, keys + ["config", "start_id", "arm"])
    pairs = table("paired_start_diffs", 240, keys + ["config", "start_id"])
    stats = table("summary_responses", 1000, keys + ["config", "metric"])
    welch = table("cross_model_welch", 120, keys + ["metric"])
    for r in runs.values():
        assert 0 < int(r["D"]) < int(r["T"]) == 555072
        for m in ("X2", "Y2", "M"):
            assert abs(float(r[m+"_cont_pct"]) * int(r["D"]) / int(r["T"])
                       - float(r[m+"_all_pct"])) < 1e-10
        assert abs(sum(float(r["h1_"+m+"_pct"]) for m in
                       ("none", "one_site", "disjoint", "single_shared",
                        "shared_plus_other")) - 100) < 1e-10
        assert abs(float(r["X_minus_Y_cont_pp"]) - float(r["X2_cont_pct"])
                   + float(r["Y2_cont_pct"])) < 1e-10
        r["SX_minus_SY_mol"] = float(r["SX_mol"]) - float(r["SY_mol"])
    values = {}
    for key, ref in stats.items():
        group, metric = key[:-1], key[-1]
        x = np.array([float(pairs[group + (sid,)]["d_" + metric]) for sid in STARTS])
        a, b = ARMS[group[2]]
        check = [float(runs[group + (sid, a)][metric])
                 - float(runs[group + (sid, b)][metric]) for sid in STARTS]
        np.testing.assert_allclose(x, check, rtol=0, atol=1e-10)
        mu = x.mean()
        half = t.ppf(.975, 5) * x.std(ddof=1) / math.sqrt(6)
        np.testing.assert_allclose(
            (mu, mu-half, mu+half, x.min(), x.max(), sum(x > 0), sum(x < 0)),
            [float(ref[k]) for k in ("mean", "ci95_lo", "ci95_hi", "min", "max",
                                      "n_pos", "n_neg")], rtol=0, atol=1e-8)
        values[key] = x, mu, mu-half, mu+half
    for key, ref in welch.items():
        c, f = [values[key[:-1] + (model, key[-1])][0] for model in MODELS]
        u, v = c.var(ddof=1)/6, f.var(ddof=1)/6
        df = 5*(u+v)**2 / (u*u + v*v)
        mu = f.mean() - c.mean()
        half = t.ppf(.975, df) * math.sqrt(u+v)
        np.testing.assert_allclose(
            (mu, mu-half, mu+half, df), [float(ref[k]) for k in
            ("aaf_minus_aac", "ci95_lo", "ci95_hi", "welch_df")], rtol=0, atol=1e-8)
        values[key] = [], mu, mu-half, mu+half
    for criterion in ("map_0.60", "atom_0.45"):
        for metric, n in (("X_minus_Y_cont_pp", 24), ("SX_minus_SY_mol", 11)):
            x = np.concatenate([values["main", criterion, sys, m, metric][0]
                                for sys, m in product(ARMS, MODELS)])
            assert len(x) == 24 and sum(x > 0) == n
    return {k[2:]: v for k, v in values.items() if k[:2] == MAIN}


def triad():
    """Verify all 8 cells and 5 contacts on the archived single-frame coordinates."""
    image = ASSETS / "fig7b_triad.png"
    assert hashlib.sha256(image.read_bytes()).hexdigest() == (
        "047c9e63bff6ccc117489faa6392b59bb28903d3c070ca8400b9eafb8ab4880e")
    meta = json.loads((ASSETS / "fig7b_edges.json").read_text())
    assert (meta["run_id"], meta["time_ps"]) == ("AA_F__A__p1__short", 160000)
    rings = defaultdict(list)
    for line in (ASSETS / "fig7b_triad.pdb").read_text().splitlines():
        atom = line[12:16].strip()
        if line.startswith("ATOM") and line[17:20] == "TRP" and atom in (
                "CG", "CD1", "NE1", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CD2"):
            xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
            rings[line[21], int(line[22:26])].append((atom, xyz))
    assert len(rings) == 6 and all(len(r) == 9 for r in rings.values())
    edges = {(e["pair"], e["s1"], e["s2"]): e for e in meta["edges"]}
    assert len(edges) == len(meta["edges"]) == 5
    matrices = meta["full_matrices_nm"]
    for chain, key in (("B", "KWW5_WKW29"), ("C", "KWW5_WKW25")):
        for i, j in product((1, 2), repeat=2):
            d = matrices[key][f"{i}_{j}"]
            distance, a, b = min((math.dist(x, y) / 10, a, b)
                                 for a, x in rings["A", i+1] for b, y in rings[chain, 2*j-1])
            # 0.001 Å PDB precision; retain the deposited four-decimal nm values.
            assert abs(distance - d) < .00023
            e = edges.get((key, i, j))
            assert bool(e) == (d <= .45) == (distance <= .45)
            if e:
                assert (a, b, d, d <= .40) == (e["kww_atom"], e["wkw_atom"],
                                                e["d_atom_nm"], e["passes_040"])
    return Image.open(image), matrices


def main():
    points = verify()
    image, matrices = triad()
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 8.6, "text.color": INK,
        "xtick.color": MID, "xtick.major.size": 2.5, "xtick.major.width": .6,
        "axes.edgecolor": MID, "axes.labelcolor": INK, "axes.linewidth": .65,
        "axes.spines.left": False, "axes.spines.right": False, "axes.spines.top": False,
        "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "figure7-f7",
        "savefig.facecolor": "white",
    })
    assert W == 504
    fig = plt.figure(figsize=(7, H/72), dpi=300)

    def txt(x, y, s, c=INK, size=8.7, bold=False, align="center"):
        fig.text(x/W, 1-y/H, s, ha=align, va="center", color=c, fontsize=size,
                 weight="bold" if bold else "normal", linespacing=1.15)

    def line(x, y, end, y2=None):
        fig.add_artist(Line2D([x/W, end/W], [1-y/H, 1-(y if y2 is None else y2)/H],
                              color=RULE, lw=.7))

    def axis(x, y, h, limits, ticks, label, width=161, strips=None):
        ax = fig.add_axes([x/W, 1-(y+h)/H, width/W, h/H])
        ax.set(xlim=limits, xticks=ticks, ylim=(h, 0), yticks=[])
        for v in ticks:
            for a1,a2 in (strips or [(0,h)]):
                ax.plot([v,v],[a1,a2],color=GRID if v else MID,lw=.58 if v else .85,zorder=1)
        ax.tick_params(pad=2, labelsize=8.3)
        ax.set_xlabel(label, labelpad=4, fontsize=8.8, linespacing=1.2)
        return ax

    def draw(ax, y, key, c, marker="o"):
        samples, mu, lo, hi = points[key]
        left, right = ax.get_xlim()
        assert left < min(lo, *samples, mu) and max(hi, *samples, mu) < right
        ax.plot([lo, hi], [y, y], color=c, lw=1.4, solid_capstyle="butt", zorder=3)
        ax.plot([lo, hi], [y, y], color=c, marker="|", ms=4.4, mew=.82, ls="", zorder=3)
        ax.plot(mu, y, marker=marker, ms=5.0, mec="white", mew=.55, mfc=c, zorder=4)
        slots = []
        for v in sorted(samples):
            j = next((j for j, prev in enumerate(slots)
                      if (v-prev)*ax.get_position().width*W/(right-left) >= 4.5), len(slots))
            if j == len(slots):
                slots.append(v)
            slots[j] = v
            sy = y + 6.1 + 4.15*j
            assert sy < ax.get_ylim()[0]-2
            ax.plot(v, sy, marker=marker, ms=3.05, mec=c, mew=.76, mfc="white", zorder=3)

    lower = 296
    for x, y, letter in ((4, 10, "a"), (213, 10, "b"), (4, lower-7, "c"), (260, lower-7, "d")):
        txt(x, y, letter, size=11.5, bold=True, align="left")
    a = axis(37, 38, 194, (-5, 52), [0, 10, 20, 30, 40, 50],
             "Near − separated (pp)\nAll WFD peptide–frames",width=154,strips=[(0,79),(111,194)])
    a.set_facecolor('none')
    for i, (metric, label, color) in enumerate((
            ("h1_shared_plus_other_pct", "Shared + ≥1 other partner", BLUE),
            ("h1_single_shared_pct", "One shared partner only", MID))):
        base = 48 + 111*i
        txt(4, base-22, label, color, 9.2, True, "left")
        for j, cfg in enumerate(MODELS):
            y = base + 40*j
            txt(30, y, cfg, align="right")
            draw(a, y-38, ("WFD/WDF", cfg, metric), color)
    line(203, 5, 203, 268)

    l, t0, r, b = image.getbbox()
    pic = fig.add_axes([241/W, 1-190/H, 234/W, 172/H])
    pic.set_axis_off()
    pic.imshow(image, interpolation="lanczos")
    pic.set(xlim=((l+r)/2-(b-t0+24)*117/172, (l+r)/2+(b-t0+24)*117/172),
            ylim=(b+12, t0-12))
    txt(358, 9, "KWW #5", BLUE, 9.5, True)
    txt(400, 139, "*", PURPLE, 10, True)
    txt(237, 215, "nm", MID, 8.5)
    for i, residue in enumerate(("W2", "W3")):
        txt(237, 235+20*i, residue, BLUE, 9.0, True)
    for j, (partner, color, fill) in enumerate(((29, RUST, "#F8E3D7"), (25, AMBER, "#F8ECCF"))):
        left = 254+129*j
        txt(left+49, 200, f"WKW #{partner}", color, 9.5, True)
        for k, residue in enumerate(("W1", "W3")):
            txt(left+24.5+49*k, 215, residue, color, 9.0, True)
        matrix = matrices[f"KWW5_WKW{partner}"]
        for row, col in product((0, 1), repeat=2):
            d = matrix[f"{row+1}_{col+1}"]
            x, y = left+49*col, 225+20*row
            star = .40 < d <= .45
            fig.add_artist(Rectangle((x/W, 1-(y+20)/H), 49/W, 20/H, transform=fig.transFigure,
                           fc=fill if d <= .45 else "white", ec='#A5B7C5', lw=.6))
            if d <= .45:
                txt(x+24.5, y+10, f"{d:.3f}", INK, 9.0, True)
                if star:
                    txt(x+39, y+9, "*", PURPLE, 9.8, True)
    line(4, lower-17, 499)

    c = axis(83, lower, 167, (-3, 33), [0, 10, 20, 30],
             "Gain in two-site use, restrained − unrestrained (pp)\nAmong contacting unlike pairs")
    d = axis(338, lower, 167, (-5, 20), [-5, 0, 5, 10, 15, 20],
             "Change in joint two-site use (pp)\nAmong contacting unlike pairs")
    for x in (4, 259):
        line(x, lower+83, x+240)
    for i, system in enumerate(ARMS):
        base = i*83
        for x in (4, 259):
            txt(x, lower+base+28, system.replace("/", "\n+ "), bold=True, align="left")
        for j, cfg in enumerate(MODELS):
            y = base+10+30*j
            for x in (77, 332):
                txt(x, lower+y, cfg, align="right")
            draw(c, y, (system, cfg, "X_minus_Y_cont_pp"), BLUE)
            draw(d, y, (system, cfg, "M_cont_pct"), INK, "D")
        yw = base+69
        d.axhspan(yw-7, yw+7, facecolor="#FCEEE6", zorder=0)
        txt(332, lower+yw, "AA-F − AA-C", RUST, 8.5, True, "right")
        draw(d, yw, (system, "M_cont_pct"), RUST, "s")
    OUT.mkdir(exist_ok=True)
    fig.canvas.draw()
    check(fig,6,dict(a=a, b=pic, c=c, d=d),[['c','d']])
    fig.savefig(OUT / 'figure6.pdf',dpi=600,metadata={'CreationDate':None})
    fig.savefig(OUT / 'figure6.svg',dpi=600,metadata={'Date':None})
    fig.savefig(OUT / 'figure6.png',dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
