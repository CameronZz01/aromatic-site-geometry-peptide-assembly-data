#!/usr/bin/env python3
"""Second calculation of the joint-use contrasts from the archived layout counts."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[3]
SOURCE = BASE / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json"
SEQUENCES = {"WFD": "wfdn200", "KWW": "g4n200"}
WINDOWS = ("primary", "late")
BATCH = {b: [b + i for i in "123"] for b in "AB"}
STARTS = BATCH["A"] + BATCH["B"]
ARMS = {"Neither": "X|X", "Target only": "Y|X", "Neighbors only": "X|Y", "Both": "Y|Y"}
CLASSES = {"N": [0], "E1": [1, 2, 4, 8], "COL2": [3, 12], "ROW2": [5, 10],
           "SAME": [9], "CROSS": [6], "E3": [7, 11, 13, 14], "E4": [15]}
ENDPOINTS = 299


def check(ok, message):
    if not ok:
        raise ValueError(message)


def measure(record):
    rid = record["rid"]
    n = {k: record["n." + k] for k in CLASSES}
    check(all(type(v) is int and v >= 0 for v in n.values()), rid)
    check(sum(n.values()) == 199 * ENDPOINTS, rid + ": endpoint coverage")
    n00, n10, n01 = n["E1"], n["ROW2"], n["COL2"]
    disjoint, bridge = n["SAME"] + n["CROSS"], n["E3"] + n["E4"]
    n11 = disjoint + bridge
    d = n00 + n10 + n01 + n11
    check(d == record["M"] and d > 0, rid + ": contact denominator")
    determinant = n00*n11 - n10*n01
    if record["cell"] == "Y|X":
        n10, n01 = n01, n10
    raw = dict(observed=n11, target_only=n10, partner_only=n01, disjoint=disjoint,
               bridge=bridge, target=n10+n11, partner=n01+n11, records=d)
    values = {k + "_pp": F(100*v, d) for k, v in raw.items() if k != "records"}
    values.update({k + "_time": F(v, ENDPOINTS) for k, v in raw.items()})
    values["residual_pp"] = F(100 * determinant, d*d)
    values["product_pp"] = F(100 * raw["target"] * raw["partner"], d*d)
    check(values["residual_pp"] + values["product_pp"] == values["observed_pp"], rid)
    return values


def load_runs(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    check(data["classes"] == CLASSES, "layout dictionary")
    wanted = {}
    for seq, start, arm in product(SEQUENCES, STARTS, ARMS.values()):
        t, p = ("A" if x == "X" else "OFF" for x in arm.split("|"))
        wanted[f"{SEQUENCES[seq]}__{seq}__T{t}__P{p}__{start}"] = (seq, start, arm)
    rows = {}
    for part in data["parts"]:
        for r in part["runs"]:
            if r["rid"] not in wanted or r["lag_ns"] != 1:
                continue
            seq, start, arm = wanted[r["rid"]]
            key = (r["window"], seq, start, arm)
            check(key not in rows and r["block"] == start and r["cell"] == arm, key)
            rows[key] = measure(r)
    check(set(rows) == set(product(WINDOWS, SEQUENCES, STARTS, ARMS.values())), "run grid")
    return rows


def mean(xs):
    return sum(xs) / len(xs)


def responses(rows, w, seq, starts, k):
    a, t, p, b = ([rows[w, seq, s, arm][k] for s in starts] for arm in ARMS.values())
    return [(a, t), (p, b)]


def delta(pair):
    return [hi-lo for lo, hi in zip(*pair)]


def effects(rows, w, seq, starts, k):
    unmodified, modified = map(delta, responses(rows, w, seq, starts, k))
    return unmodified, modified, delta((unmodified, modified))


def output(rows, out):
    keys = ["observed_pp", "product_pp", "residual_pp", "target_only_pp", "partner_only_pp",
            "target_pp", "partner_pp", "disjoint_pp", "bridge_pp", "observed_time"]
    print("window", "sequence", "start", *keys, sep="\t", file=out)
    for w, seq, group in product(WINDOWS, SEQUENCES, STARTS + list(BATCH)):
        starts = BATCH.get(group, [group])
        values = [mean(effects(rows, w, seq, starts, k)[2]) for k in keys]
        m, p, c, tx, py, x, y, d, b, _ = values
        check(m == p+c == x-tx == y-py == d+b, (w, seq, group))
        print(w, seq, group, *(f"{float(v):.12f}" for v in values), sep="\t", file=out)


if __name__ == "__main__":
    with (Path(__file__).resolve().parent / "independent.tsv").open("w") as out:
        output(load_runs(SOURCE), out)
