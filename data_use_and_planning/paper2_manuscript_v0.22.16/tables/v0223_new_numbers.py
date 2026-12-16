#!/usr/bin/env python3
"""Numbers added in v0.22.3 (execution line, 2026-12-07). No trajectory is read and no quantity is newly defined.

Sources, all existing files:
  (A) tables/figure3_arm_counts.tsv        integer layout counts of the 48 biased arms (primary window)
  (B) THREE_EDGE_MECHANISM_20261125/COMMON_GEOMETRY.json   run-level joint shares behind SI Table S8
  (C) GEOMETRIC_REFERENCE_KW_20261203/release/RESULTS.json sealed release behind SI Section S20 (read only)

  python3 -B tables/v0223_new_numbers.py            # print and rewrite tables/v0223_new_numbers.tsv
  python3 -B tables/v0223_new_numbers.py --check    # also assert that every printed string occurs in the two documents
"""
import csv, hashlib, json, sys
from math import sqrt
from pathlib import Path
from statistics import mean, stdev, variance
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DERIVED = ROOT.parent.parent / "peptide_martini" / "experiment_results" / "extension2" / "document_reading" / "paper2_derived"
COUNTS = HERE / "figure3_arm_counts.tsv"
assert hashlib.sha256(COUNTS.read_bytes()).hexdigest() == "8681ed06567f29f182a2f32e3d19d264d150520cbd73f4e4247dd593ea3df4b1"
T = 24 * 8 * 2891
STARTS = ("A1", "A2", "A3", "B1", "B2", "B3")
ARMS = {"WFD/WDF": ("near", "far"), "KWW/WKW": ("short", "mid")}
CFG = ("AA-C", "AA-F")
T975 = stats.t.ppf(0.975, 5)
out = []          # (block, row, column, value string)

def paired(d):
    m, h = mean(d), T975 * stdev(d) / sqrt(len(d))
    return m, m - h, m + h, sum(x > 0 for x in d)

def welch(a, b):
    va, vb, n = variance(a), variance(b), len(a)
    se = sqrt(va / n + vb / n)
    df = (va / n + vb / n) ** 2 / ((va / n) ** 2 / (n - 1) + (vb / n) ** 2 / (n - 1))
    h = stats.t.ppf(0.975, df) * se
    d = mean(a) - mean(b)
    return d, d - h, d + h

def s(x, nd=2):   # signed, typographic minus
    return f"{x:+.{nd}f}".replace("-", "−")

def u(x, nd=2):   # unsigned unless negative
    return f"{x:.{nd}f}".replace("-", "−")

def iv(m, lo, hi, nd=2):
    return f"{s(m, nd)} [{u(lo, nd)}, {u(hi, nd)}]"

# ---------------------------------------------------------------- (A) two denominators
C = {(r["pair"], r["config"], r["start"], r["arm"]): {k: int(r[k]) for k in ("single", "strict_X", "strict_Y", "disjoint", "three", "four")}
     for r in csv.DictReader(COUNTS.open(), delimiter="\t")}
assert len(C) == 48

def classes(c):
    j = c["disjoint"] + c["three"] + c["four"]
    return {"One edge": c["single"], "Biased peptide only": c["strict_X"], "Partner only": c["strict_Y"], "Joint": j,
            "Partner total": c["strict_Y"] + j, "Biased peptide total": c["strict_X"] + j,
            "Biased total minus partner total": c["strict_X"] - c["strict_Y"], "D": sum(c.values())}

ROWS = ("One edge", "Biased peptide only", "Partner only", "Joint", "Partner total", "Biased peptide total", "Biased total minus partner total")
print("== (A) closer minus farther arm, six starts, 95% paired t; share of contacts | per possible pair-time; positive starts")
for pair, (near, far) in ARMS.items():
    for cfg in CFG:
        n = {st: classes(C[pair, cfg, st, near]) for st in STARTS}
        f = {st: classes(C[pair, cfg, st, far]) for st in STARTS}
        col = f"{pair}, {cfg}"
        fl_far = mean(100 * f[st]["D"] / T for st in STARTS); fl_near = mean(100 * n[st]["D"] / T for st in STARTS)
        df_ = paired([100 * (n[st]["D"] - f[st]["D"]) / T for st in STARTS])
        out += [("A", "f level, farther -> closer (%)", col, f"{fl_far:.1f} → {fl_near:.1f}"), ("A", "change in f", col, iv(*df_[:3]))]
        print(f"-- {col}: f {fl_far:.2f} -> {fl_near:.2f}; change {iv(*df_[:3])}")
        for row in ROWS:
            sh = paired([100 * (n[st][row] / n[st]["D"] - f[st][row] / f[st]["D"]) for st in STARTS])
            oc = paired([100 * (n[st][row] - f[st][row]) / T for st in STARTS])
            out += [("A share", row, col, iv(*sh[:3])), ("A occupancy", row, col, iv(*oc[:3])),
                    ("A share 1dp", row, col, iv(*sh[:3], nd=1)), ("A positive starts", row, col, f"{sh[3]}/6 | {oc[3]}/6")]
            print(f"   {row:34s} {iv(*sh[:3])} ({sh[3]}/6) | {iv(*oc[:3])} ({oc[3]}/6)   full precision occ mean {oc[0]:+.5f}")
        # partner total: symmetric frequency / composition terms, within start
        fr, co = [], []
        for st in STARTS:
            fn, ff = n[st]["D"] / T, f[st]["D"] / T
            qn, qf = n[st]["Partner total"] / n[st]["D"], f[st]["Partner total"] / f[st]["D"]
            fr.append(100 * (fn - ff) * (qn + qf) / 2); co.append(100 * (qn - qf) * (fn + ff) / 2)
        out += [("A", "partner total: contact-frequency term", col, iv(*paired(fr)[:3])), ("A", "partner total: composition term", col, iv(*paired(co)[:3]))]
        print(f"   partner total terms: frequency {iv(*paired(fr)[:3])}; composition {iv(*paired(co)[:3])}")
print("-- AA-F minus AA-C, per possible pair-time (Welch)")
for pair, (near, far) in ARMS.items():
    for row in ("Partner total", "Biased total minus partner total", "Joint"):
        d = {}
        for cfg in CFG:
            d[cfg] = [100 * (classes(C[pair, cfg, st, near])[row] - classes(C[pair, cfg, st, far])[row]) / T for st in STARTS]
        w = welch(d["AA-F"], d["AA-C"])
        out.append(("A model difference, occupancy", row, pair, iv(*w)))
        print(f"   {pair} {row}: {iv(*w)}")

# ---------------------------------------------------------------- (B) Table S8, near and separated arm, joint share, AA-F minus AA-C
print("== (B) joint share within one arm, AA-F minus AA-C (points); Welch on six run-level values per configuration, common weights held fixed")
G = json.loads((DERIVED / "THREE_EDGE_MECHANISM_20261125" / "COMMON_GEOMETRY.json").read_text())["windows"]
for wname, wkey in (("Primary", "main"), ("Shifted", "main_shift300")):
    for arm, akey in (("Near", "near"), ("Separated", "far")):
        g = G[wkey][akey]["G3"]
        ids = g["run_ids"]
        ic = [i for i, r in enumerate(ids) if "__AA_C__" in r]; if_ = [i for i, r in enumerate(ids) if "__AA_F__" in r]
        assert len(ic) == len(if_) == 6
        cells = []
        for treat in ("full", "restricted", "weighted"):
            vals = [100 * r["joint"] for r in g["run_proportions"][treat]]
            w = welch([vals[i] for i in if_], [vals[i] for i in ic])
            assert abs(w[0] - 100 * g[treat]["F_minus_C"]["joint"]) < 1e-9, (wname, arm, treat)
            cells.append(iv(*w))
            out.append(("B", f"{wname} {arm}", treat, iv(*w)))
        print(f"   {wname:8s} {arm:10s} full {cells[0]} | common support {cells[1]} | reweighted {cells[2]}")

# ---------------------------------------------------------------- (C) Section S20, three columns from the sealed release
print("== (C) KWW/WKW, retained identities, short minus middle, 10-299 ns (points): observed | reference | observed minus reference")
R = json.loads((DERIVED / "GEOMETRIC_REFERENCE_KW_20261203" / "release" / "RESULTS.json").read_text())["summaries"]["pair2"]
NAMES = (("XmY", "Biased minus partner gain, Δ(X2−Y2)"), ("X2", "Biased-side two-site use, ΔX2"), ("Y2", "Partner-side two-site use, ΔY2"),
         ("B", "A partner ring spans both biased rings, ΔB"), ("M", "Both peptides use both sites, ΔM"), ("R", "Second partner ring present among bridges, ΔR"))
for key, label in NAMES:
    cells = []
    for cfg in ("AA_C", "AA_F"):
        for kind in ("samp", "ref", "samp-ref"):
            e = R[f"primary|{cfg}|short-mid|{key}|{kind}"]
            assert e["n_estimable"] == 6 and e["status"] == "SIX_PARENTS_RETAINED_SUPPORT", (key, cfg, kind, e["status"])
            cells.append(iv(*e["mean_ci"]))
            out.append(("C", label, f"{cfg} {kind}", iv(*e["mean_ci"])))
    print(f"   {label:46s} AA-C {cells[0]} | {cells[1]} | {cells[2]}   AA-F {cells[3]} | {cells[4]} | {cells[5]}")
for key in ("M",):
    for kind in ("samp", "ref", "samp-ref"):
        e = R[f"primary|F-C|short-mid|{key}|{kind}"]
        out.append(("C", "ΔM, AA-F minus AA-C", kind, iv(*e["mean_ci"])))
        print(f"   ΔM AA-F minus AA-C, {kind}: {iv(*e['mean_ci'])}")

# ---------------------------------------------------------------- (D) arithmetic location of the WFD/WDF arm difference (SI Table S1, displayed values)
print("== (D) share of the between-arm difference in Δ′ lying between the separated arm and the unrestrained mean (SI Table S1)")
for cfg, (un, sep, near) in {"AA-C": (-0.0765, 0.0387, -0.0958), "AA-F": (0.0446, 0.1564, -0.0638)}.items():
    print(f"   {cfg}: separated minus unrestrained {sep - un:+.4f}; unrestrained minus near {un - near:+.4f}; arm difference {sep - near:.4f}; share {100 * (sep - un) / (sep - near):.1f}%")
    out.append(("D", cfg, "share on the separated side (%)", f"{100 * (sep - un) / (sep - near):.1f}"))

with (HERE / "v0223_new_numbers.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(("block", "row", "column", "value")); w.writerows(out)
print(f"wrote {len(out)} values")

if "--check" in sys.argv:
    ms = (ROOT / "manuscript.md").read_text(); si = (ROOT / "supporting_information.md").read_text()
    missing = []
    for block, row, col, val in out:
        if block in ("A occupancy", "B", "C") or (block == "A" and (row.startswith("change in f") or (row.startswith("partner total:") and col.endswith("AA-F")))):
            if val not in si: missing.append((block, row, col, val, "SI"))
        if block == "A share 1dp" and row != "One edge" and val not in ms: missing.append((block, row, col, val, "main text"))
        if block == "A occupancy" and row in ("Partner total", "Biased peptide total", "Biased total minus partner total") and val not in ms:
            missing.append((block, row, col, val, "main text"))
        if block == "A model difference, occupancy" and row != "Joint" and val not in si: missing.append((block, row, col, val, "SI"))
    assert not missing, missing
    print("check: every recomputed value is present in the documents")
