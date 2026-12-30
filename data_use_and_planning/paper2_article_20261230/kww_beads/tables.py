"""Paired results for the four bead assignments (Section S59) from frames.tsv and events.tsv."""
from collections import defaultdict
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CUTS = (.60, .55, .65)
OLD = "Q4_SC4"
CELLS = ("Q4_TC5", OLD, "Q5_TC5", "Q5_SC4")
PRIMARY = list(range(50500, 350000, 1000))


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


DEN = dict(G_pct=1800, U=180000, I=180000, W2=180000, W3=180000, L=180000,
           one=180000, linked_pct=1800, coverage_pct=1800, angle_pct=1800, degree=90000)
METRICS = [*DEN, "O_pct", "d_nm"]
TARGET = {"G_pct": "D_G_pp", "U": "D_U"}
PACK = (1, 2, 3)


def level(rows):
    check([r["ps"] for r in rows] == PRIMARY, "main grid")
    totals = {k: sum(r[k+"_count"] for r in rows)
              for k in ("G", "U", "I", "W2", "W3", "covered", "linked", "angle")}
    values = dict(G_pct=totals["G"], U=totals["U"], I=totals["I"], W2=totals["W2"],
                  W3=totals["W3"], L=totals["W2"]+totals["W3"], one=totals["U"]-totals["I"],
                  linked_pct=totals["linked"], coverage_pct=totals["covered"], angle_pct=totals["angle"],
                  degree=sum(r["edges"] for r in rows))
    check(values["L"] == values["U"] + values["I"], "site arithmetic")
    return {k: v/DEN[k] for k, v in values.items()} | {
        k: float(np.mean([r[k] for r in rows])) for k in ("O_pct", "d_nm")}


def delta(k):
    return TARGET.get(k, "D_"+(k[:-4]+"_pp" if k.endswith("_pct") else k))


def diff(k, a, h):
    return (round(h*DEN[k])-round(a*DEN[k]))/DEN[k] if k in DEN else h-a


def strict(vals):
    check(len(vals) == 3, "three packings required")
    if all(v > 0 for v in vals):
        return "+"
    if all(v < 0 for v in vals):
        return "-"
    return "zero" if any(v == 0 for v in vals) else "mixed"


def average(rows, fields):
    check(len(rows) == 3, "three packings required")
    return {k: sum(r[k] for r in rows)/3 for k in fields}


def factor_table(cut, metric, pairs):
    out = []
    scale = DEN[metric]
    for p in PACK:
        vals = {row["cell"]: round(row[delta(metric)]*scale) for row in pairs
                if row["cut_nm"] == cut and row["packing"] == p}
        a, b, c, d = (vals[k] for k in CELLS)
        vals.update(ring_Q4=b-a, ring_Q5=d-c, terminal_TC5=a-c,
                    terminal_SC4=b-d, difference=(b-a)-(d-c))
        out.append(dict(cut_nm=cut, measure=delta(metric), packing=p,
                        **{k: v/scale for k, v in vals.items()}))
    out.append(dict(cut_nm=cut, measure=delta(metric), packing="mean", **average(out, vals)))
    return out


def tabulate(t, cells):
    grouped = defaultdict(list)
    for r in t["frames"]:
        grouped[r["cell"], r["cut_nm"], r["packing"], r["arm"]].append(r)
    check(len(grouped) == 18*len(cells), "arm inventory")
    runs, pairs, means, factors, signs = [], [], [], [], []
    for cut in CUTS:
        for cell in cells:
            block = []
            for p in PACK:
                tags = dict(cell=cell, cut_nm=cut, packing=p)
                vals = {}
                for arm in "AH":
                    rows = grouped[cell, cut, p, arm]
                    v = vals[arm] = level(rows)
                    runs.append(dict(**tags, arm=arm, uid=rows[0]["uid"], **v))
                a, h = vals["A"], vals["H"]
                contrast = {delta(k): diff(k, a[k], h[k]) for k in METRICS}
                raw = {k+"_"+arm: vals[arm][k] for k in METRICS for arm in "AH"}
                block.append(dict(**tags, **contrast, **raw))
            pairs.extend(block)
            means.append(dict(cell=cell, cut_nm=cut, **average(block, [*contrast, *raw]),
                              sign_G=strict([v["D_G_pp"] for v in block]),
                              sign_U=strict([v["D_U"] for v in block])))
        if len(cells) == 4:
            for metric, measure in TARGET.items():
                factors.extend(factor_table(cut, metric, pairs))
                directions = {v["cell"]: v["sign_G" if metric == "G_pct" else "sign_U"]
                              for v in means if v["cut_nm"] == cut}
                passed = {k: s == ("+" if k.endswith("TC5") else "-") for k, s in directions.items()}
                signs.append(dict(cut_nm=cut, measure=measure, **directions,
                                  matches_WFD=all(passed.values()),
                                  contrary=",".join(k for k, v in passed.items() if not v and directions[k] in "+-"),
                                  unresolved=",".join(k for k, s in directions.items() if s not in "+-")))
    evt = {(v["cell"], v["packing"], v["minimum"], v["arm"]): v for v in t["events"]}
    check(len(evt) == len(t["events"]) == 12*len(cells), "event keys")
    event_pairs, event_means = [], []
    for cell in cells:
        for minimum in (30, 6):
            tags = dict(cell=cell, cut_nm=.6, minimum=minimum)
            block = []
            for p in PACK:
                a, h = (evt[cell, p, minimum, arm] for arm in "AH")
                raw = {k+"_"+e["arm"]: e[k] for k in ("opportunities", "contacts", "per1000", "complete", "kept_pct")
                       for e in (a, h)}
                raw.update(D_kept_pp=h["kept_pct"]-a["kept_pct"], D_per1000=h["per1000"]-a["per1000"])
                support = min(a["complete"], h["complete"]) >= 5
                d = raw["D_kept_pp"]
                block.append(dict(**tags, packing=p, **raw, support="OK" if support else "LOW_SUPPORT",
                                  sign="UNJUDGED" if not support else "+" if d > 0 else "-" if d < 0 else "zero"))
            event_pairs.extend(block)
            n = sum(v["support"] == "OK" for v in block)
            event_means.append(dict(**tags, supported_pairs=n, **average(block, raw),
                                    sign=strict([v["D_kept_pp"] for v in block]) if n == 3 else "UNJUDGED"))
    t.update(runs=runs, pairs=pairs, means=means, event_pairs=event_pairs, event_means=event_means)
    if len(cells) == 4:
        t.update(factor=factors, signs=signs)


def table(path, rows):
    check(rows, path.name+" empty table")
    with path.open("w", newline="") as f:
        fmt = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        fmt.writeheader()
        for row in rows:
            fmt.writerow({k: ("NA" if isinstance(v, float) and np.isnan(v) else v) for k, v in row.items()})


def number(v):
    if v == "NA":
        return float("nan")
    try:
        return int(v)
    except ValueError:
        try:
            return float(v)
        except ValueError:
            return v


if __name__ == "__main__":
    out = {n: [{k: number(v) for k, v in r.items()} for r in read(HERE/(n+".tsv"))] for n in ("frames", "events")}
    tabulate(out, CELLS)
    for n in ("runs", "pairs", "means", "factor", "signs", "event_pairs", "event_means"):
        table(HERE/(n+".tsv"), out[n])
        print(n, len(out[n]))
