#!/usr/bin/env python3
"""Prepare or verify Figure 3/4 source tables against two immutable archived JSONs.

python mixture_counts.py --archive /path/to/derived-data --refresh   # authoring
python mixture_counts.py --archive /path/to/derived-data            # verify
Plotting uses only the two local per-run integer tables; no trajectory is read.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "tables"
FILES = {
    "wf": ("CONF_INTERVENTION_WFDWDF_20261119/JOINT_LAYOUT_AUDIT_20261125/RECOUNT.json",
           "23015e8490f5b68f317320dbaaf62544a9cc8cb0c8c857bc82e9143ede6350e4"),
    "kw": ("KW_PRODUCTION_20261130/readout_preparation/READ_20261202_FROZEN_BATCH/FROZEN_BATCH_READOUT.json",
           "11bedb6d796b5d1197d73baafb8af5315d919d01464bceff595bb0621e426c0c"),
}
STARTS = ("A1", "A2", "A3", "B1", "B2", "B3")
FORCEFIELDS = ("AA-C", "AA-F")
PAIRS = ("WFD/WDF", "KWW/WKW")
BINS = ("near", "middle", "far", "beyond")
LAYOUTS = ("single", "strict_X", "strict_Y", "disjoint", "three", "four")
METRICS = ("X2", "Y2", "X_minus_Y", "M", "strict_X", "strict_Y", "R")
ARM_NAME = "figure3_arm_counts.tsv"
NAT_NAME = "figure4_natural_bin_counts.tsv"
ARM_FIELDS = ("pair", "config", "start", "arm", *LAYOUTS)
NAT_FIELDS = ("config", "start", "bin", "all_contacts", "bin_contacts", "strict_X_count", "strict_Y_count")


def checked(root, key):
    filename, digest = FILES[key]
    raw = (root / filename).read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Archive digest changed: {filename}")
    return json.loads(raw)


def proportions(c):
    one, sx, sy, dis, three, four = c
    n, joint, bridge = sum(c), dis + three + four, sx + three + four
    if not (n > 0 and bridge > 0 and min(c) >= 0):
        raise ValueError("Invalid count or empty denominator.")
    return dict(zip(METRICS, (100 * (sx + joint) / n, 100 * (sy + joint) / n,
                              100 * (sx - sy) / n, 100 * joint / n,
                              100 * sx / n, 100 * sy / n, 100 * (three + four) / bridge)))


def extract(root):
    wf, kw = checked(root, "wf"), checked(root, "kw")
    assert wf["class_order"] == ["E1", "FOCAL2", "PARTNER2", "SAME", "CROSS", "E3", "E4"]
    arm, nat = [], []
    for x in wf["runs"].values():
        w = x["windows"]["main"]
        c = w["full"]
        field, start, a = x["config"], x["start"], x["arm"]
        if a in ("near", "far"):
            arm.append((PAIRS[0], field, start, a, *c[:3], c[3] + c[4], *c[5:]))
        else:
            assert a == "natural"
            assert [sum(w[b][i] for b in BINS) for i in range(7)] == c
            for b in BINS:
                n = sum(w[b])
                assert 0 < n <= sum(c)
                nat.append((field, start, b, sum(c), n, w[b][1], w[b][2]))
    for k, x in kw["integer_windows"].items():
        config, start, a = k.split("|")
        v = x["primary"]["0.60"]
        h = v["hist"]
        assert len(h) == 16 and sum(h[1:]) == v["contacts"] and sum(h) == v["opportunities"]
        counts = tuple(sum(h[i] for i in masks) for masks in (
            (1, 2, 4, 8), (5, 10), (3, 12), (6, 9), (7, 11, 13, 14), (15,)))
        assert sum(counts) == v["contacts"] and sum(counts[3:]) == v["joint"]
        arm.append((PAIRS[1], config.replace("_", "-"), start, a, *counts))
    assert len(arm) == 48 and len(nat) == 48
    arm.sort()
    nat.sort(key=lambda r: (r[0], r[1], BINS.index(r[2])))
    return arm, nat, kw


def encode(head, rows):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(head)
    w.writerows(rows)
    return out.getvalue()


def paired_effects(arm):
    by = {(pair, cfg, start, a): proportions(counts) for pair, cfg, start, a, *counts in arm}
    assert len(by) == 48
    data = {}
    for pair in PAIRS:
        for cfg in FORCEFIELDS:
            hi, lo = ("near", "far") if pair == PAIRS[0] else ("short", "mid")
            for start in STARTS:
                a, b = by[pair, cfg, start, hi], by[pair, cfg, start, lo]
                delta = {k: a[k] - b[k] for k in METRICS}
                assert abs(delta["X_minus_Y"] - delta["X2"] + delta["Y2"]) < 1e-10
                assert abs(delta["Y2"] - delta["strict_Y"] - delta["M"]) < 1e-10
                data[pair, cfg, start] = delta
    return data


def interval(v):
    assert len(v) == 6
    m = mean(v)
    half = 2.570581835636314 * stdev(v) / math.sqrt(6)  # t[0.975, 5]
    return m, m - half, m + half


def natural_points(rows):
    by = {(cfg, st, b): (total, n, sx, sy) for cfg, st, b, total, n, sx, sy in rows}
    assert len(by) == 48
    pts = {}
    for cfg in FORCEFIELDS:
        for st in STARTS:
            denominators = {by[cfg, st, b][0] for b in BINS}
            assert len(denominators) == 1 and denominators == {sum(by[cfg, st, b][1] for b in BINS)}
            for b in BINS:
                total, n, sx, sy = by[cfg, st, b]
                assert 0 < n <= total and 0 <= sx + sy <= n
                pts[cfg, st, b] = (100 * n / total, 100 * sx / n, 100 * sy / n)
    return pts


def read_local():
    def read(fname, fields, p):
        with (TABLES / fname).open() as f:
            lines = list(csv.reader(f, delimiter="\t"))
        assert tuple(lines[0]) == fields
        return [(*r[:p], *map(int, r[p:])) for r in lines[1:]]
    return read(ARM_NAME, ARM_FIELDS, 4), read(NAT_NAME, NAT_FIELDS, 3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--refresh", action="store_true", help="write tables; default is byte-for-byte check only")
    args = parser.parse_args()
    arm, nat, kw = extract(args.archive)
    data = paired_effects(arm)
    pts = natural_points(nat)
    f3, f4 = [], []
    for pair in PAIRS:
        for cfg in FORCEFIELDS:
            for met in METRICS:
                v = [data[pair, cfg, st][met] for st in STARTS]
                m, l, u = interval(v)
                if pair == PAIRS[1] and met != "X_minus_Y":
                    key = {"strict_X": "contact/SDX", "strict_Y": "contact/SDY", "R": "R_Y"}.get(met, f"contact/{met}")
                    ref = kw["windows"]["primary"]["secondary"][cfg.replace("-", "_")]["metrics"][key]["paired"]
                    assert max(abs(a-b) for a, b in zip([m,l,u], [ref["mean"], *ref["ci95"]])) < 1e-7
                f3.append((pair, cfg, met, *(f"{x:.8f}" for x in (m,l,u)), sum(x > 0 for x in v), 6))
    for cfg in FORCEFIELDS:
        for b in BINS:
            rows = [r for r in nat if (r[0], r[2]) == (cfg, b)]
            obs = [r[4] for r in rows]
            v = [pts[cfg, st, b] for st in STARTS]
            f4.append((cfg, b, len(v), sum(obs), min(obs), max(obs), *(f"{mean(col):.8f}" for col in zip(*v))))
    outputs = {
        ARM_NAME: encode(ARM_FIELDS,arm), NAT_NAME: encode(NAT_FIELDS,nat),
        "figure3_effect_summary.tsv": encode(("pair","config","metric","mean_pp","ci95_low_pp","ci95_high_pp","n_positive","n_starts"), f3),
        "figure4_bin_summary.tsv": encode(("config","bin","n_starts","total_pairtimes","min_per_start","max_per_start",
                                            "population_pct","strict_X_pct_in_bin","strict_Y_pct_in_bin"), f4)}
    for filename, data in outputs.items():
        f = TABLES / filename
        if args.refresh:
            f.write_bytes(data.encode())
        if f.read_bytes() != data.encode():
            raise ValueError(f"Unmatched table: {filename}")
    print("Verified two archived digests, integer closure, six matched starts, localized shares, source tables and KWW/WKW published intervals.")


if __name__ == "__main__":
    main()
