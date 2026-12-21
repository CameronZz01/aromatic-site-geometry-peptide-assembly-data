"""Rebuild Tables S79–S82 from the supplied frame counts. No trajectory I/O."""
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from statistics import mean

if not __debug__:
    raise RuntimeError("Use Python without -O to enable all checks.")

REV = Path(__file__).resolve().parent
DATA = REV / "wfd25/readout"
MODELS = {"native": "Original", "adapted": "Adapted"}
CUTS = (0.55, 0.60, 0.65)
CASES = [("native", r) for r in CUTS] + [("adapted", 0.60)]
PACKS = (1, 2, 3)
MAIN, EARLY = (50, 350), (0, 50)
BLOCKS = [(lo, lo + 50) for lo in range(50, 350, 50)]
WINDOWS = {MAIN: "Main", EARLY: "First"}
SITES = ("N_W", "N_F", "S", "I", "U", "W_only", "F_only")
CORE = ("N_W", "N_F", "I", "U", "G_ar_pct", "G_all_pct")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def aggregate(frames):
    """Use integer totals, including zeros, and edge-specific denominators."""
    def total(field):
        return sum(int(row[field]) for row in frames)

    n = 600 * len(frames)
    w, f, i, u = [Q(total(x), n) for x in ("nW", "nF", "I", "U")]
    common = 100 * total("E_common")
    return dict(N_W=w, N_F=f, S=w+f, I=i, U=u, W_only=w-i, F_only=f-i, one_only=u-i,
                G_ar_pct=Q(100*total("L_ar"), n), G_all_pct=Q(100*total("L_all"), n),
                ar_links_in_all_pct=Q(common, total("E_ar")),
                all_links_in_ar_pct=Q(common, total("E_all")),
                degree=Q(2*total("E_all"), n), noarom_pct=Q(100*total("n_zero"), n),
                O_pct=mean(float(row["O_pct"]) for row in frames))


def rebuild():
    path = DATA / "frames.tsv"
    source = json.loads((DATA / "source.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(path.read_bytes()).hexdigest() == source["frames_sha256"]
    series = defaultdict(dict)
    for d in read(path):
        key = d["model"], float(d["r_nm"]), int(d["start"]), d["arm"]
        t, rest = divmod(int(d["t_ps"]), 1000)
        assert rest == 500 and t not in series[key], (key, t)
        w, f, i, u = [int(d[k]) for k in ("nW", "nF", "I", "U")]
        assert 0 <= i <= min(w, f) and w + f - i == u == 2*int(d["E_ar"])
        assert 0 <= int(d["E_common"]) <= min(int(d["E_ar"]), int(d["E_all"]))
        assert all(1 <= int(d[k]) <= 600 for k in ("L_ar", "L_all"))
        series[key][t] = d
    runs, pairs, levels, changes = {}, {}, {}, {}
    assert len(series) == 24
    for (m, r), win in product(CASES, [MAIN, EARLY, *BLOCKS]):
        case = m, r, *win
        for p in PACKS:
            for a in "AH":
                stream = series[m, r, p, a]
                assert stream.keys() == set(range(350))
                runs[case, p, a] = aggregate([stream[t] for t in range(*win)])
            old, new = [runs[case, p, a] for a in "AH"]
            pairs[case, p] = {k: new[k]-old[k] for k in old}
        for a in "AH":
            levels[case, a] = {k: mean(runs[case, p, a][k] for p in PACKS) for k in old}
        changes[case] = {}
        for k in old:
            values = [pairs[case, p][k] for p in PACKS]
            changes[case][k] = mean(values)
            changes[case][k+"_min"] = min(values)
            changes[case][k+"_max"] = max(values)
            changes[case][k+"_positive"] = sum(x > 0 for x in values)
            changes[case][k+"_negative"] = sum(x < 0 for x in values)
    return runs, pairs, levels, changes


def check_source(name, expected, index, fields=None, tolerance=1e-10, root=DATA):
    seen = set()
    for d in read(root / (name + ".tsv")):
        model = "native" if d["model"] == "original" else d["model"]
        case = model, float(d["r_nm"]), int(d["lo"]), int(d["hi"])
        key = index(case, d)
        assert key not in seen, (name, key)
        seen.add(key)
        row = expected[key]
        for k, (col, scale) in (fields or {c: (c, 1) for c in row}).items():
            assert abs(float(row[k])-float(d[col])*scale) < tolerance, (name, key, k)
    assert seen == expected.keys(), name
    print(f"{name}: checked {len(seen)} rows")


def check_overlap(runs):
    """The ordered classes in S78 provide both denominators for S81."""
    classes = defaultdict(dict)
    for d in read(REV / "edge_overlap/by_packing.tsv"):
        key = (d["model"], 0.60, *MAIN), int(d["packing"]), d["arm"]
        name = d["focal_class"]
        assert name not in classes[key]
        classes[key][name] = d
    assert len(classes) == 12
    for key, rows in classes.items():
        assert rows.keys() == {"shared", "one", "none"}
        aromatic = sum(int(rows[k]["class_count"]) for k in ("shared", "one"))
        common = sum(int(rows[k]["class_and_edge"]) for k in ("shared", "one"))
        linked = common + int(rows["none"]["class_and_edge"])
        assert runs[key]["ar_links_in_all_pct"] == Q(100 * common, aromatic)
        assert runs[key]["all_links_in_ar_pct"] == Q(100 * common, linked)
    print("Table S78 source: checked both overlap fractions for all 12 runs")


def check_data(runs, pairs, levels, changes):
    def run(case, d):
        return case, int(d["start"]), d["arm"]

    check_source("by_run", runs, run)
    check_source("by_pair", pairs, lambda case, d: (case, int(d["start"])))
    check_source("levels", levels, lambda case, d: (case, d["arm"]))
    check_source("changes", changes, lambda case, d: case)
    check_source("compact", changes, lambda case, d: case, {k: (k, 1) for k in CORE})
    check_source("assignments", runs, run,
                 dict(G_all_pct=("G", 100), I=("I", 1), U=("U", 1), degree=("degree", 1),
                      O_pct=("O", 100), noarom_pct=("noarom", 100)), 1e-7, REV / "new_si/data")
    check_overlap(runs)
    for m, r in CASES:
        sign = 1 if m == "native" else -1
        for p in PACKS:
            main = pairs[(m, r, *MAIN), p]
            assert all(main[k]*sign > 0 for k in CORE[4:])
            if r != 0.60:
                continue
            first = pairs[(m, r, *EARLY), p]
            assert all(first[k] > 0 for k in (*CORE[:3], "S"))
            for win in [EARLY, *BLOCKS]:
                change = pairs[(m, r, *win), p]
                assert change["I"] > 0 and all(change[k]*sign > 0 for k in CORE[3:])
            if m == "adapted":
                assert main["N_F"] < 0 and (main["N_W"] > 0) == (p != 3)
            else:
                assert min(main["N_F"], main["N_W"]) > 0
        retained = [runs[(m, 0.6, *win), p, "A"]["U"] for p, win in product(PACKS, BLOCKS)]
        limits = ("1.06", "1.13") if m == "native" else ("9.40", "11.08")
        assert tuple(f"{float(f(retained)):.2f}" for f in (min, max)) == limits
    blocks = {(p, win): pairs[("adapted", 0.6, *win), p] for p, win in product(PACKS, BLOCKS)}
    assert [k for k in blocks if blocks[k]["N_F"] >= 0] == [(3, BLOCKS[0])]
    assert fmt(blocks[3, BLOCKS[0]]["N_F"]) == "0.035"
    assert sum(x["N_W"] > 0 for x in blocks.values()) == 13
    assert sum(x["N_W"] < 0 for x in blocks.values()) == 5


def fmt(value, digits=3, signed=False):
    """Round exact fractions once, with decimal ties away from zero."""
    factor = 10**digits
    integer, fraction = divmod(int(abs(value)*factor + Q(1, 2)), factor)
    prefix = "−" if value < 0 else ("+" if signed else "")
    return f"{prefix}{integer}.{fraction:0{digits}d}"


def display_rows(pairs, levels, changes):
    tables = {n: [] for n in range(79, 83)}

    def add(n, *cells):
        tables[n].append("| " + " | ".join(map(str, cells)) + " |")

    for (win, title), (m, label) in product(WINDOWS.items(), MODELS.items()):
        case = m, 0.60, *win
        a, h = [levels[case, arm] for arm in "AH"]
        delta = changes[case]
        for k, row in [(75, a), (0, h), ("Δ", delta)]:
            add(79, title, label, k, *(fmt(row[c], signed=k=="Δ") for c in SITES))
        for p in PACKS:
            row = pairs[case, p]
            add(80, title, label, p, *(fmt(row[c], 2 if c.endswith("pct") else 3, True)
                                       for c in CORE))
        for graph, g, overlap in [("Aromatic", "G_ar_pct", "ar_links_in_all_pct"),
                                  ("All-bead", "G_all_pct", "all_links_in_ar_pct")]:
            add(81, title, label, graph, fmt(a[g], 2), fmt(h[g], 2), fmt(delta[g], 2, True),
                fmt(a[overlap], 2), fmt(h[overlap], 2))
    for (m, label), r in product(MODELS.items(), CUTS):
        row = changes.get((m, r, *MAIN))
        values = [fmt(row[k], 2 if k.endswith("pct") else 3, True) if row else "NA"
                  for k in CORE]
        add(82, label, f"{r:.2f}", *values)
    return tables


if __name__ == "__main__":
    runs, pairs, levels, changes = rebuild()
    check_data(runs, pairs, levels, changes)
    si = (REV / "si_tables_S66_S88.md").read_text(encoding="utf-8")
    for n, expected in display_rows(pairs, levels, changes).items():
        if "--emit" in sys.argv:
            print(n, *expected, sep="\n")
            continue
        table, = re.findall(rf"^\*\*Table S{n}\..*?\n\n((?:\|[^\n]*\n)+)", si, re.M)
        header, rule, *actual = table.splitlines()
        assert header.count("|") == rule.count("|") == expected[0].count("|")
        assert actual == expected, (n, "Check table against --emit")
        print(f"Table S{n}: {len(actual)} rows verified")
