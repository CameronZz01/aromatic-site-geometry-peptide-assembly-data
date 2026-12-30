"""Second calculation of the Section S59 tables and comparison of the Q4/SC4 runs with earlier tables."""
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import mean

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def number(v):
    return float(v) if v != "NA" else math.nan


def same(x, y, key):
    x, y = number(x), number(y)
    require(abs(x-y) < 1e-9 or (math.isnan(x) and math.isnan(y)), (key, x, y))


def index(rows, keys):
    idx = {tuple(z[k] for k in keys.split()): z for z in rows}
    require(len(idx) == len(rows), ("duplicate", keys))
    return idx


def history_check(runs, frames, events, counts, contacts, starts):
    old = index([z for z in read(starts) if z["seq"] == "KWW"], "start")
    prior = [z for z in read(counts)
             if z["seq"] == "KWW" and z["beads"] == "adapted" and z["arm"] in ("A", "H")]
    require(len(prior) == 18, "missing 3-cut references")
    report = []
    for z in prior:
        p, arm, cut = z["start"], z["arm"], str(float(z["cutoff_nm"]))
        run = runs["Q4_SC4", cut, p, arm]
        for k, v in dict(U="U", I="I", degree="degree", O="O_pct", G="G_pct").items():
            same(float(z[k])*(100 if v.endswith("_pct") else 1), run[v], (run["uid"], cut, k))
        same((1-float(z["isolated"]))*100, run["linked_pct"], "nonisolated")
        same((1-float(z["no_aromatic"]))*100, run["coverage_pct"], "active")
        if cut != "0.6":
            continue
        ref = old[p,]
        require(ref["run_"+arm] == run["uid"], "identity")
        row = dict(uid=run["uid"], cut_nm=cut)
        for k, v in dict(U="U", I="I", degree="degree", O="O_pct", G="G_pct", d="d_nm").items():
            a = float(ref[k+"_"+arm])*(100 if v.endswith("_pct") else 1)
            b = float(run[v])
            row.update({v+"_historical": a, v+"_E1": b, v+"_error": b-a})
        row["U_count_error"] = round(row["U_E1"]*180000)-round(row["U_historical"]*180000)
        require(row["U_count_error"] == (-2 if run["uid"] == "KWW_slo3_A" else 0), row)
        require(all(abs(row[k+"_error"]) < 1e-9 for k in ("G_pct", "I", "degree")), row)
        report.append(row)
    require(len(report) == 6, "historical references")
    with np.load(contacts) as z:
        for row in report:
            uid = row["uid"]
            evt = events[uid, "30"]
            term = "unmodified" if uid.endswith("_A") else "aromatic term"
            i = list(z["boxes"]).index(f"adapted|600|KWW|{term}|{uid[-3]}")
            r = z["risk"][z["risk_box"] == i]
            c = z["contact_box"] == i
            t = z["together"][c, :20][z["contact"][c, 3] > 10]
            full = t[np.isfinite(t).all(1)]
            same(evt["opportunities"], (r[:, 4] > 10).sum(), uid)
            same(evt["contacts"], len(t), uid)
            same(evt["complete"], len(full), uid)
            same(evt["kept_pct"], full.mean()*100, uid)
    return report


def check_events(dest, events, n):
    all_evt = defaultdict(list)
    for r in read(dest/"contact_history.tsv"):
        key = r["uid"], r["minimum"]
        q = [number(r["S"+str(j)]) for j in range(20)]
        avail = min(20, int(350.5-float(r["contact_ns"])))
        require(1 <= avail <= 20 and q[0] >= .5 and int(r["apart"]) > 10
                and int(r["larger"]) >= int(r["smaller"]) >= int(r["minimum"])
                and all(0 <= x <= 1+1e-12 for x in q[:avail])
                and all(math.isnan(x) for x in q[avail:]) and int(r["complete"]) == (avail == 20), r)
        all_evt[key].append(mean(q))
    for key, r in events.items():
        hits = all_evt[key]
        valid = [v for v in hits if math.isfinite(v)]
        opp = int(r["opportunities"])
        require(len(hits) == int(r["contacts"]) <= opp and int(r["complete"]) == len(valid), key)
        same(r["kept_pct"], 100*mean(valid) if valid else math.nan, key)
        same(r["per1000"], 1000*len(hits)/opp if opp else math.nan, key)
    lookup = index(list(events.values()), "cell packing minimum arm")
    pairs = index(read(dest/"event_pairs.tsv"), "cell packing minimum")
    means = index(read(dest/"event_means.tsv"), "cell minimum")
    require(len(pairs) == n*6 and len(means) == n*2 and len(events) == 12*n, "event inventory")
    for key, row in pairs.items():
        a, h = (lookup[(*key, mode)] for mode in "AH")
        low = min(int(a["complete"]), int(h["complete"])) < 5
        d = number(h["kept_pct"])-number(a["kept_pct"])
        require(row["support"] == ("LOW_SUPPORT" if low else "OK")
                and row["sign"] == ("UNJUDGED" if low else "+" if d > 0 else "-" if d < 0 else "zero"), key)
        same(row["D_kept_pp"], d, key)
        same(row["D_per1000"], number(h["per1000"])-number(a["per1000"]), key)
    for (cell, m), row in means.items():
        selected = [pairs[cell, p, m] for p in "123"]
        support = sum(z["support"] == "OK" for z in selected)
        require(support == int(row["supported_pairs"]) and (row["sign"] == "UNJUDGED") == (support < 3), row)
        for key in ("D_kept_pp", "D_per1000"):
            same(row[key], mean(number(z[key]) for z in selected), key)


def check_factors(dest, runs):
    f = index(read(dest/"factor.tsv"), "cut_nm measure packing")
    signs = index(read(dest/"signs.tsv"), "cut_nm measure")
    require(len(f) == 24 and len(signs) == 6, "factor inventory")
    for (cut, col), s in signs.items():
        field = "G_pct" if col == "D_G_pp" else "U"
        block = [f[cut, col, p] for p in "123"]
        for p, z in zip("123", block):
            def diff(c):
                return float(runs[c, cut, p, "H"][field])-float(runs[c, cut, p, "A"][field])
            for cell in ("Q4_TC5", "Q5_TC5", "Q4_SC4", "Q5_SC4"):
                same(diff(cell), z[cell], cell)
            for q in ("Q4", "Q5"):
                same(z["ring_"+q], diff(q+"_SC4")-diff(q+"_TC5"), q)
            for r in ("TC5", "SC4"):
                same(z["terminal_"+r], diff("Q4_"+r)-diff("Q5_"+r), r)
            same(z["difference"], float(z["terminal_SC4"])-float(z["terminal_TC5"]), "double difference")
        passed = True
        for k, v in f[cut, col, "mean"].items():
            if k in ("cut_nm", "measure", "packing"):
                continue
            vals = [float(z[k]) for z in block]
            same(v, mean(vals), k)
            if k.startswith("Q"):
                sign = "+" if min(vals) > 0 else "-" if max(vals) < 0 else "zero" if 0 in vals else "mixed"
                require(sign == s[k], k)
                passed &= sign == ("+" if k.endswith("TC5") else "-")
        require(str(passed) == s["matches_WFD"], s)


def audit(dest, cells, counts, contacts, starts):
    n = len(cells)
    runs = index(read(dest/"runs.tsv"), "cell cut_nm packing arm")
    pairs = index(read(dest/"pairs.tsv"), "cell cut_nm packing")
    means = index(read(dest/"means.tsv"), "cell cut_nm")
    frames = index(read(dest/"frames.tsv"), "uid cut_nm ps")
    events = index(read(dest/"events.tsv"), "uid minimum")
    require((len(runs), len(pairs), len(means), len(frames)) ==
            (n*18, n*9, n*3, n*5400), "output size")
    for (cell, cut, p, mode), v in runs.items():
        block = [frames[v["uid"], cut, str(ps)] for ps in range(50500, 350000, 1000)]
        vals = {k: mean(int(r[k+"_count"]) for r in block)/600
                for k in ("G", "linked", "covered", "U", "I", "W2", "W3", "angle")}
        expected = dict(G_pct=100*vals["G"], linked_pct=100*vals["linked"],
                        coverage_pct=100*vals["covered"], U=vals["U"], I=vals["I"],
                        W2=vals["W2"], W3=vals["W3"], L=vals["U"]+vals["I"], one=vals["U"]-vals["I"],
                        angle_pct=100*vals["angle"], degree=mean(int(r["edges"]) for r in block)/300,
                        d_nm=mean(float(r["d_nm"]) for r in block),
                        O_pct=mean(float(r["O_pct"]) for r in block))
        for k, val in expected.items():
            same(v[k], val, (v["uid"], cut, k))
            same(pairs[cell, cut, p][k+"_"+mode], val, k)
    for key, row in pairs.items():
        for k in expected:
            d = float(row[k+"_H"])-float(row[k+"_A"])
            same(d, row["D_"+k.replace("_pct", "_pp")], (key, k))
        same(row["D_one"], float(row["D_L"])-2*float(row["D_I"]), key)
    for (cell, cut), row in means.items():
        for k in row:
            if k not in ("cell", "cut_nm", "sign_G", "sign_U"):
                same(row[k], mean(float(pairs[cell, cut, p][k]) for p in "123"), (cell, cut, k))
    check_events(dest, events, n)
    if n == 4:
        check_factors(dest, runs)
    report = history_check(runs, frames, events, counts, contacts, starts)
    return report


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    data = here.parents[1]
    rows = audit(here, ("Q4_TC5", "Q4_SC4", "Q5_TC5", "Q5_SC4"),
                 data/"paper2_manuscript_v0.29.1/assets/data/recount_three_cutoffs.tsv",
                 data/"paper2_cluster_contact_reanalysis_20261222/source/data/contact_events/cc5.npz",
                 data/"paper2_P0P1_WFD_20261219/science/family/starts.tsv")
    with (here/"history_check.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("tables agree;", len(rows), "reference runs")
