#!/usr/bin/env python3
"""Render the physical-control figure from portable tables.

Use --rebind with a local project archive to regenerate the tables and check
the frozen numerical receipts. Plotting by itself does not need that archive.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import ScaledTranslation

from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "figures"
TABLES = HERE.parent / "tables"
E7_NAME = "figure5_spring_distances.tsv"
KW_NAME = "figure5_kww_common_coordinates.tsv"
E7_COLS = ("sequence", "start", "B_retained_nm", "B_removed_nm",
           "d_retained_nm", "d_removed_nm", "delta_B_nm", "delta_d_nm")
KW_COLS = ("model", "batch", "packing", "packing_id", "peptide_frames",
           "reference_angle_count", "common_partner_count", "no_partner_count",
           "reference_angle_pct", "common_partner_pct")
MODELS = ("M3-A", "M3-OFF", "AA-C", "AA-F")
SEQS = ("SKWWS", "SWKWS")
LOCK = "13b3e9f3cc1627010efe0d25e5fe6e1040f6c1d31a802e32858d80165b4833da"
Q_PUBLIC = dict(zip(MODELS, (98.94, .25, 37.43, 39.47)))
Y_PUBLIC = dict(zip(MODELS, (82.53, 99.55, 53.39, 26.83)))
INK, MUTED, GRID = "#203347", "#546778", "#dbe2e7"
STYLES = {"M3-A": ("#596876", "D"), "M3-OFF": ("#596876", "^"),
          "AA-C": ("#0072ad", "o"), "AA-F": ("#b34e11", "s")}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
    "axes.linewidth": .65, "xtick.major.width": .65, "xtick.major.size": 2.5,
    "ytick.major.size": 0, "axes.edgecolor": MUTED, "text.color": INK,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "legend.frameon": False, "svg.fonttype": "none", "pdf.fonttype": 42,
    "savefig.facecolor": "white", "axes.unicode_minus": True,
})


def need(ok, label):
    if not ok:
        raise ValueError(label)


def read_bound(path, expected):
    raw = path.read_bytes()
    need(hashlib.sha256(raw).hexdigest() == expected, f"Digest mismatch: {path.name}")
    return json.loads(raw)


def tsv_write(filename, fields, rows):
    with (TABLES / filename).open("w", encoding="utf8", newline="") as fout:
        writer = csv.DictWriter(fout, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def tsv_read(filename, fields):
    with (TABLES / filename).open(encoding="utf8", newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        need(tuple(reader.fieldnames) == fields, f"Table schema: {filename}")
        return list(reader)


def rebind(archive):
    eng = archive / "PHYSICAL_VALUE_20261205"
    spring = read_bound(eng / "chain_extension/e7_physical_read/E7_MOMENTS.json",
                       "160d66cf065d86a9cf6ae0ae1c512aee57b07daa3d72db4f09efabc86c120e39")
    old = read_bound(TABLES / "spring0_pair_effects.json",
                     "b1a4afa4b85987109566aef36d711a6a83ccb13cfed162433e13a770b58e6277")
    need(spring["windows_frame_half_open"]["primary"] == [50, 350] and
         spring["window_n_peptide_frames"] == 180000, "E7 frozen window and denominator")
    e7 = []
    for seq in SEQS:
        for idx in (1, 2, 3):
            parent = f"{seq}_r{idx}"
            arm = [spring["runs"][f"{parent}_{arm_name}"]["windows"]["primary"]["arm_means"]
                   for arm_name in ("A", "SPRING0")]
            b0, b1 = (v["B_mean_nm"] for v in arm)
            d0, d1 = (v["d_mean_nm"] for v in arm)
            for key, j, val in (("B_nm", "A", b0), ("B_nm", "SPRING0", b1),
                                ("d_nm", "A", d0), ("d_nm", "SPRING0", d1)):
                check = old["tables"]["primary"][key]["members"][seq][j]["values"][idx - 1]
                need(math.isclose(check, val, abs_tol=1e-12, rel_tol=0.), f"E7 source replay {parent}: {key}")
            e7.append(dict(zip(E7_COLS, (seq, idx, b0, b1, d0, d1, b1-b0, d1-d0))))
    read_bound(eng / "approvals/kww/SCIENCE_LOCK.json", LOCK)
    score = eng / "runs/kww" / LOCK / "score"
    receipt = read_bound(score / "COMPLETE.json",
                         "8e86b8728a8699bc1ff7d3838c71ffb009ec793c74b732636c8b8720f6126c18")
    need((receipt["science_lock_sha256"], receipt["branch"], receipt["status"]) ==
         (LOCK, "kww", "COMPLETED_NUMERICAL_STAGE"), "KWW receipt")
    data = read_bound(score / "result.json", receipt["files"]["result.json"])
    need(data["design"] == "KWW low pure N32" and data["frames_per_box"] == 290
         and data["time_ps"] == {"first": 10500, "last": 299500, "step": 1000}, "KWW time window")
    folds = data["partner"]["folds"]
    need(len(folds) == 2 and all(f["status"] == "INSUFFICIENT_SUPPORT" and
         all(arm["retained_mass"] == 0 for arm in f["arms"].values()) for f in folds),
         "KWW all-four common-support condition")
    kw = []
    for model in MODELS:
        grp = [v for v in data["geometry"]["boxes"].values() if v["model"] == model]
        for b in sorted(grp, key=lambda v: (v["batch"], v["packing"])):
            n = b["n"]
            qn = round(b["phi_b"]["q"] * n)
            yn = b["Y_n"]
            need(math.isclose(qn/n, b["phi_b"]["q"], abs_tol=1e-14, rel_tol=0.) and
                 math.isclose(yn/n, b["Y_fraction"], abs_tol=1e-14, rel_tol=0.), "KWW proportions")
            kw.append(dict(zip(KW_COLS, (model, b["batch"], b["packing"], b["parent"],
                                        n, qn, yn, b["u_zero_n"], 100*qn/n, 100*yn/n))))
    tsv_write(E7_NAME, E7_COLS, e7)
    tsv_write(KW_NAME, KW_COLS, kw)


def tables():
    e7 = tsv_read(E7_NAME, E7_COLS)
    kw = tsv_read(KW_NAME, KW_COLS)
    need(len(e7) == 6 and {(r["sequence"], r["start"]) for r in e7} ==
         {(seq, str(i)) for seq in SEQS for i in (1, 2, 3)}, "E7 pairing")
    e7vals = {}
    for seq in SEQS:
        rows = sorted((r for r in e7 if r["sequence"] == seq), key=lambda r: r["start"])
        for col in ("B", "d"):
            vals = []
            for r in rows:
                delta = (float(r[f"{col}_removed_nm"]) - float(r[f"{col}_retained_nm"]))
                need(delta == float(r[f"delta_{col}_nm"]) and math.isfinite(delta), "E7 contrast")
                need((delta > 0) == (seq == "SWKWS" and col == "d"), f"E7 sign {seq} {col}")
                vals.append(delta)
            e7vals[seq, col] = vals
    need(len(kw) == 24 and len({r["packing_id"] for r in kw}) == 18, "KWW distinct starts")
    kwvals = {}
    packed = {}
    for model in MODELS:
        rows = sorted((r for r in kw if r["model"] == model),
                      key=lambda r: (r["batch"], r["packing"]))
        need(len(rows) == 6 and {(r["batch"], r["packing"]) for r in rows} ==
             {(b, str(i)) for b in ("A", "B") for i in (1, 2, 3)}, "KWW batch sizes")
        packed[model] = {r["packing_id"] for r in rows}
        for col, published in (("reference_angle", Q_PUBLIC), ("common_partner", Y_PUBLIC)):
            vals = []
            for r in rows:
                n = int(r["peptide_frames"])
                k = int(r[f"{col}_count"])
                num = 100*k/n
                need(n == 9280 and 0 <= k <= n and 0 <= int(r["no_partner_count"]) <= n and
                     num == float(r[f"{col}_pct"]), "KWW source proportion")
                vals.append(num)
            need(round(mean(vals), 2) == published[model], f"Printed SI centre {model} {col}")
            kwvals[model, col] = vals
    need(packed["M3-A"] == packed["M3-OFF"] and
         len(packed["M3-A"] | packed["AA-C"] | packed["AA-F"]) == 18, "KWW parent design")
    return e7vals, kwvals


def title(ax, letter, label):
    pos = ax.transAxes + ScaledTranslation(0, 7/72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, letter, transform=pos, ha="left", va="bottom", fontweight="bold", fontsize=10)
    pos = ax.transAxes + ScaledTranslation(11/72, 7/72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, label, transform=pos, ha="left", va="bottom", fontweight="semibold")


def marks(ax, vals, y, color, shape):
    offsets = (-.10, 0, .10) if len(vals) == 3 else (-.225, -.135, -.045, .045, .135, .225)
    base = -.13 if len(vals) == 3 else -.18
    summit = .14 if len(vals) == 3 else .23
    # Open starts and filled mean use separate rows so no point is hidden by its mean.
    for i, (v, off) in enumerate(zip(vals, offsets)):
        dot, = ax.plot(v, y + base + off, marker=shape, ls="none", ms=3.35, mfc="white", mec=color, mew=.75)
        dot.set_gid(f"{ax.get_label()}-start-{y}-{i+1}")
    centre, = ax.plot(mean(vals), y + summit, marker=shape, ls="none", ms=5, mfc=color, mec=color)
    centre.set_gid(f"{ax.get_label()}-mean-{y}")


def render(e7, kw):
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(180/25.4, 68/25.4))
    fig.subplots_adjust(left=.11, right=.98, bottom=.25, top=.80, wspace=.56)
    labels = ("CG retained", "CG off", "AA-C", "AA-F")
    y_kw = (3, 2, 1, 0)
    for pan, letter, lbl in zip((ax, bx, cx), "abc",
                               ("Pentapeptide spring removal", "KWW reference angle", "KWW common partner")):
        pan.set_label(letter)
        title(pan, letter, lbl)

    ax.set(xlim=(-.108, .135), ylim=(-.65, 3.65), xticks=(-.10, 0, .10),
           yticks=(2.5, .5), yticklabels=SEQS, xlabel="Change in mean distance (nm)")
    ax.tick_params(axis="y", pad=6)
    ax.axvline(0, color=MUTED, lw=.75, ls=(0, (2.4, 2.4)), zorder=0)
    ax.axhline(1.5, color=GRID, lw=.7, zorder=0)
    geometry = (("B", "#0072ad", "o"), ("d", "#b34e11", "s"))
    for seq, y in zip(SEQS, (3, 1)):
        for i, (name, color, marker) in enumerate(geometry):
            marks(ax, e7[seq, name], y-i, color, marker)

    for pan, col in ((bx, "reference_angle"), (cx, "common_partner")):
        pan.set(xlim=(-7, 106), ylim=(-.65, 3.65), xticks=(0, 25, 50, 75, 100),
                yticks=y_kw, yticklabels=labels if pan is bx else ())
        pan.set_xlabel("In reference range (%)" if pan is bx else "Two sites, same partner (%)")
        pan.tick_params(axis="y", pad=5)
        pan.axhline(1.5, color=GRID, lw=.7, zorder=0)
        for model, y in zip(MODELS, y_kw):
            c, m = STYLES[model]
            marks(pan, kw[model, col], y, c, m)
    bbox = ax.get_position()
    geom_handles = [Line2D([], [], ls="none", marker=shape, ms=4.1, color=color, label=label)
                    for (_, color, shape), label in zip(geometry, ("Backbone", "Aromatic sites"))]
    fig.legend(handles=geom_handles, loc="lower left", bbox_to_anchor=(bbox.x0-.009, .029),
               ncols=2, fontsize=7, handlelength=.9, handletextpad=.36, columnspacing=.9)
    start_handles = [Line2D([], [], ls="none", marker="o", ms=3.6, mfc="white", mec=MUTED,
                            label="Individual start"),
                     Line2D([], [], ls="none", marker="o", ms=4.7, color=MUTED, label="Start mean")]
    fig.legend(handles=start_handles, loc="lower center", bbox_to_anchor=(.744, .029),
               ncols=2, fontsize=7, handlelength=.9, handletextpad=.4, columnspacing=1.2)
    fig.canvas.draw()
    stem = "figure5_physical"
    require_matplotlib_panel_alignment(fig, json_out=HERE / (stem + ".alignment.json"),
                                       tolerance_pt=1.5, gutter_tolerance_pt=1.5,
                                       require_panel_labels=True, strict=True)
    fig.savefig(OUT / (stem + ".pdf"), metadata={"CreationDate": None})
    fig.savefig(OUT / (stem + ".svg"), metadata={"Date": None})
    fig.savefig(OUT / (stem + ".png"), dpi=400)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebind", type=Path, metavar="ARCHIVE",
                        help="Regenerate tables from local archived numerical results")
    args = parser.parse_args()
    if args.rebind:
        rebind(args.rebind)
    render(*tables())


if __name__ == "__main__":
    main()
