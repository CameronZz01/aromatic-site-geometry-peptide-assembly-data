"""Rebuild SI Tables S83–S85 and check their TSVs from distributed counts.

Run python3 -B revision/check_S42.py (standard library only).
--emit prints the reconstructed Markdown rows; --emit NAME.tsv prints a TSV.
"""
import argparse
import csv
import hashlib
import re
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

if not __debug__:
    raise RuntimeError("Run without -O so all checks are active.")

ROOT = Path(__file__).resolve().parents[1]
ARMS = {"WFD/WDF": ("near", "far"), "KWW/WKW": ("short", "mid")}
CONFIGS = ("AA-C", "AA-F")
STARTS = ("A1", "A2", "A3", "B1", "B2", "B3")
MODELS = {"native": "Original", "adapted": "Adapted"}
PACKS = (1, 2, 3)
WINDOWS = {"Main": (50, 350), "First": (0, 50)}
T = 24 * 8 * 2891
T975_DF5 = 2.570581835636305


def read(name, digest=None):
    path = ROOT / name
    if digest:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    with path.open(encoding="utf-8-sig", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def atomic():
    """Independent totals for both sides, checked against the mean-map inputs."""
    counts = {}
    for r in read("tables/figure3_arm_counts.tsv",
                  "8681ed06567f29f182a2f32e3d19d264d150520cbd73f4e4247dd593ea3df4b1"):
        key = r["pair"], r["config"], r["start"], r["arm"]
        bins = [int(r[k]) for k in ("single", "strict_X", "strict_Y", "disjoint", "three", "four")]
        d = sum(bins)
        assert key not in counts and min(bins) >= 0 and 0 < d <= T
        counts[key] = d, d-bins[0]-bins[2], d-bins[0]-bins[1], sum(bins[3:])
    replay = {}
    for r in read("tables/mean_map_replay_input.tsv"):
        if r["window"] != "primary":
            continue
        arm = dict(zip(("near", "far"), ARMS[r["pair"]]))[r["arm"]]
        key = r["pair"], r["config"], r["start"], arm
        assert key not in replay
        replay[key] = tuple(int(r[k]) for k in ("contacts", "observed_X2", "observed_Y2", "observed_M"))
    assert replay == counts and len(counts) == 48

    rows = {}
    for pair, cfg, start in product(ARMS, CONFIGS, STARTS):
        key = pair, cfg, start
        (d1, x1, y1, _), (d0, x0, y0, _) = (counts[key + (a,)] for a in ARMS[pair])
        dx, dy = x1-x0, y1-y0
        qx, qy = Q(x1, d1)-Q(x0, d0), Q(y1, d1)-Q(y0, d0)
        px, py = Q(dx, T), Q(dy, T)
        x, y = Q(dx, 24*2891), Q(dy, 8*2891)
        assert x == 8*px and y == 24*py and qx > qy and px > py
        rows[key] = dict(delta_X2_pp=100*qx, delta_Y2_pp=100*qy, contact_gap_pp=100*(qx-qy),
                         delta_X_occupancy_pp=100*px, delta_Y_occupancy_pp=100*py,
                         possible_gap_pp=100*(px-py), delta_per_X=x, delta_per_Y=y,
                         per_peptide_gap=x-y)
    assert sum(r["per_peptide_gap"] > 0 for r in rows.values()) == 11
    return rows


def wfd_runs():
    """Use all frame counts at the primary cutoff, with separate denominators."""
    frames = defaultdict(dict)
    for r in read("revision/wfd25/readout/frames.tsv",
                  "ce9116eb808476e8d4550d0355e8d8e997c1e0f10f47c9dd2194951868064efe"):
        if float(r["r_nm"]) != 0.60:
            continue
        key = r["model"], int(r["start"]), r["arm"]
        t, rem = divmod(int(r["t_ps"]), 1000)
        assert rem == 500 and t not in frames[key]
        assert int(r["nW"])+int(r["nF"])-int(r["I"]) == int(r["U"]) == 2*int(r["E_ar"])
        assert 0 <= int(r["I"]) <= int(r["U"]) and 0 <= int(r["n_zero"]) < 600
        frames[key][t] = r
    assert set(frames) == set(product(MODELS, PACKS, "AH"))
    runs = {}
    for key, series in frames.items():
        assert series.keys() == set(range(350))
        for window, (lo, hi) in WINDOWS.items():
            def total(field):
                return sum(int(series[t][field]) for t in range(lo, hi))

            n = 600*(hi-lo)
            active = n-total("n_zero")
            alpha, u, i = Q(active, n), Q(total("U"), active), Q(total("I"), active)
            assert 0 < alpha <= 1 and 1 <= u <= 599 and 0 <= i <= u
            runs[(window,) + key] = dict(n_peptide_frames=n, n_U_positive=active, alpha=alpha,
                                      u=u, i=i, U=alpha*u, I=alpha*i,
                                      G_ar_pct=Q(100*total("L_ar"), n),
                                      G_pct=Q(100*total("L_all"), n))
    checked = set()
    for r in read("revision/wfd25/readout/by_run.tsv"):
        if float(r["r_nm"]) != 0.60:
            continue
        for window, interval in WINDOWS.items():
            if (int(r["lo"]), int(r["hi"])) != interval:
                continue
            key = window, r["model"], int(r["start"]), r["arm"]
            assert key not in checked
            checked.add(key)
            x = runs[key]
            for field, value in {"U": x["U"], "I": x["I"], "G_ar_pct": x["G_ar_pct"],
                                 "G_all_pct": x["G_pct"], "noarom_pct": 100*(1-x["alpha"])}.items():
                assert abs(float(r[field])-value) < 1e-10, (key, field)
    assert checked == runs.keys()
    return runs


def wfd_changes(runs):
    paired, contrasts = {}, {}
    for window, pack in product(WINDOWS, PACKS):
        for model in MODELS:
            key = window, model, pack
            a, h = (runs[key + (arm,)] for arm in "AH")
            d = {f: h[f]-a[f] for f in ("alpha", "u", "i", "U", "I", "G_ar_pct", "G_pct")}
            participation = d["alpha"]*(h["u"]+a["u"])/2
            conditional = d["u"]*(h["alpha"]+a["alpha"])/2
            assert participation+conditional == d["U"]
            assert d["i"] > 0 and d["I"] > 0
            assert (1 if model == "native" else -1)*d["u"] > 0
            paired[key] = dict(delta_alpha_pp=100*d["alpha"], delta_u=d["u"], delta_i=d["i"],
                               alpha_term=participation, u_term=conditional, delta_U=d["U"],
                               delta_I=d["I"], delta_G_ar_pp=d["G_ar_pct"], delta_G_pp=d["G_pct"])
        orig, adapt = [paired[window, m, pack] for m in MODELS]
        contrasts[window, pack] = {"delta_"+k: orig[k]-adapt[k] for k in
                                   ("delta_U", "delta_I", "delta_G_ar_pp", "delta_G_pp")}
    return paired, contrasts


def fmt(x, digits=3, signed=True):
    """Round once, ties away from zero, matching S41."""
    place = 10**digits
    whole, decimal = divmod(int(abs(x)*place + Q(1, 2)), place)
    prefix = "−" if x < 0 else ("+" if signed else "")
    return f"{prefix}{whole}.{decimal:0{digits}d}"


def markdown(aa, runs, paired, contrasts):
    tables = {n: [] for n in (83, 84, 85)}

    def add(n, *fields):
        tables[n].append("| " + " | ".join(map(str, fields)) + " |")

    for pair, cfg in product(ARMS, CONFIGS):
        rows = [aa[pair, cfg, s] for s in STARTS]
        v = [r["per_peptide_gap"] for r in rows]
        m = mean(v)
        width = T975_DF5*stdev(v)/sqrt(len(v))
        ci = f"{fmt(m)} [{fmt(m-width)}, {fmt(m+width)}]"
        add(83, pair, cfg, *(fmt(mean(r[k] for r in rows), 2 if k.endswith("_pp") else 3)
                              for k in ("contact_gap_pp", "possible_gap_pp", "delta_per_X", "delta_per_Y")),
            ci, f"{sum(x > 0 for x in v)}/6")

    for model, label in MODELS.items():
        for field, symbol in (("alpha", "α (%)"), ("u", "*u*"), ("i", "*i*")):
            factor, precision, key = (100, 2, "delta_alpha_pp") if field == "alpha" else (1, 3, "delta_"+field)
            levels = [factor*mean(runs["Main", model, p, arm][field] for p in PACKS) for arm in "AH"]
            diffs = [paired["Main", model, p][key] for p in PACKS]
            assert levels[1]-levels[0] == mean(diffs)
            add(84, label, symbol, *(fmt(x, precision, False) for x in levels),
                *(fmt(x, precision) for x in [mean(diffs), *diffs]))

    for window in WINDOWS:
        vectors = []
        for p in PACKS:
            terms = [paired[window, m, p][k] for m in MODELS for k in ("alpha_term", "u_term")]
            vectors.append(terms + list(contrasts[window, p].values()))
        vectors.append([mean(col) for col in zip(*vectors)])
        for p, vals in zip((*PACKS, "Mean"), vectors):
            add(85, window, p, *(fmt(v, 2 if i >= 6 else 3) for i, v in enumerate(vals)))
    return tables


def tsv(index, values):
    fields = list(next(iter(values.values())))
    lines = ["\t".join(index + fields)]
    for key, row in values.items():
        nums = [f"{float(row[f]):.10f}" if isinstance(row[f], Q) else str(row[f]) for f in fields]
        lines.append("\t".join([*map(str, key), *nums]))
    return "\n".join(lines) + "\n"


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--emit", nargs="?", const="tables")
    emit = args.parse_args().emit
    aa, runs = atomic(), wfd_runs()
    paired, contrasts = wfd_changes(runs)
    tables = markdown(aa, runs, paired, contrasts)
    outputs = {
        "aa_by_start.tsv": tsv(["pair", "config", "start"], aa),
        "wfd_by_arm.tsv": tsv(["window", "model", "packing", "arm"], runs),
        "wfd_by_packing.tsv": tsv(["window", "model", "packing"], paired),
        "wfd_contrasts.tsv": tsv(["window", "packing"], contrasts),
    }
    if emit == "tables":
        for n, rows in tables.items():
            print("S"+str(n), *rows, sep="\n")
        return
    if emit:
        print(outputs[emit], end="")
        return
    si = (ROOT / "revision" / "si_tables_S66_S88.md").read_text(encoding="utf-8")
    for n, rows in tables.items():
        block, = re.findall(rf"^\*\*Table S{n}\..*?\n\n((?:\|[^\n]*\n)+)", si, re.M)
        header, rule, *actual = block.splitlines()
        assert header.count("|") == rule.count("|") == rows[0].count("|")
        assert actual == rows, (n, "Compare with --emit")
        print(f"Table S{n}: verified {len(rows)} rows")
    for name, expected in outputs.items():
        path = "revision/s42/" + name
        # In v0.25.2 internal links are retained in the separate source index.
        index = (ROOT / "revision/quality252/source_map.tsv").read_text(encoding="utf-8")
        assert sum(l.startswith("S42\t") and l.endswith("\t" + path) for l in index.splitlines()) == 1, name
        assert (ROOT / path).read_text(encoding="utf-8") == expected, name
        print(f"{name}: verified {len(expected.splitlines())-1} rows")


if __name__ == "__main__":
    main()
