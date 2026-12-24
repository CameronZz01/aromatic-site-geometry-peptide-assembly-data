"""Verify existing WFD TSVs. Default: check delivered outputs in place; --show NAME: print one."""
from pathlib import Path
import csv
import io
import sys
from collections import Counter
from statistics import mean

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "assets/data"
BLOCK = HERE.parent / "time"
BANDS = {"0.95": "F", "0.80": "N"}
ARMS = {f"{k} at {d} nm": (d, k) for d in BANDS for k in (25, 5)}
KEYS = [(d, p) for d in BANDS for p in range(1, 7)]
STATES = ("neither", "only25", "only5", "both")
BASE = (95, 20)
RULES = [(q, h) for q in (90, 95, 99) for h in (10, 20, 50)]
DEN = 600 * 300 // 100   # peptide-samples per percentage point of the full-window mean


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def require(ok, detail):
    if not ok:
        raise ValueError(str(detail))


def assert_number(raw, value):
    if value is None:
        require(raw == "nan", (raw, value))
    else:
        require(abs(float(raw) - value) < 1e-9, (raw, value))


def load_counts():
    series = {(d, p, k): [] for d, p in KEYS for k in (25, 5)}
    for r in rows(DATA / "largest_cluster_time.tsv"):
        if r["change"] not in ARMS:
            continue
        d, k = ARMS[r["change"]]
        g = series[d, int(r["packing"]), k]
        require((r["sequence"], r["peptides"]) == ("WFD", "600"), r)
        assert_number(r["time_ns"], len(g) + 0.5)
        size = round(float(r["largest_cluster_pct"]) * 6)
        require(1 <= size <= 600 and f"{size/6:.4f}" == r["largest_cluster_pct"], r)
        g.append(size)
    require(all(len(g) == 350 for g in series.values()), "Wrong frame count")
    return series


def start(g, q, h, offset):
    # i denotes time i + 0.5 ns. Report the beginning, not the last confirming sample.
    run = 0
    for i in range(offset, len(g)):
        run = run + 1 if g[i] >= 6 * q else 0
        if run == h:
            return i + 1.5 - h
    return None


def order(a, b):
    if a is None:
        return "open" if b is None else "earlier"
    if b is None or b > a:
        return "later"
    return "earlier" if b < a else "same"


def audit_clocks(series):
    hits = {}
    for r in rows(DATA / "single_cluster_times.tsv"):
        if r["change"] not in ARMS:
            continue
        d, k = ARMS[r["change"]]
        key = d, int(r["packing"]), k
        require(key not in hits and (r["sequence"], r["peptides"]) == ("WFD", "600"), r)
        assert_number(r["last_frame_ns"], 349.5)
        hits[key] = {}
        for q, h in RULES:
            raw = start(series[key], q, h, 0)
            assert_number(r[f"from_ns_{q}pct_{h}frames"], raw)
            hit = start(series[key], q, h, 50)
            require(raw == hit, ("clock differs between windows", key, q, h))
            hits[key][q, h] = hit
    require(hits.keys() == series.keys(), "Missing arm")
    seen = set()
    for r in rows(DATA / "single_cluster_pairs.tsv"):
        if r["before"] not in ARMS or r["after"] not in ARMS:
            continue
        d, k = ARMS[r["before"]]
        if ARMS[r["after"]] != (d, 5) or k != 25:
            continue
        p = int(r["packing"])
        require((d, p) not in seen and (r["sequence"], r["peptides"]) == ("WFD", "600"), r)
        seen.add((d, p))
        assert_number(r["compared_to_ns"], 349.5)
        a, b = hits[d, p, 25], hits[d, p, 5]
        assert_number(r["before_ns"], a[BASE])
        assert_number(r["after_ns"], b[BASE])
        for q, h in RULES:
            require(order(a[q, h], b[q, h]) == r[f"after_is_{q}pct_{h}frames"], r)
    require(seen == set(KEYS), "Missing matched pair")
    return hits


def audit_means(series):
    seen = set()
    for r in rows(BLOCK / "packings.tsv"):
        d = r["cell"]
        if d not in BANDS:
            continue
        p, i = int(r["packing"]), int(float(r["t0"]))
        require((d, p, i) not in seen, r)
        seen.add((d, p, i))
        assert_number(r["t0"], i + 0.5)
        assert_number(r["t1"], i + 49.5)
        a, b = [sum(series[d, p, k][i:i+50]) / 300 for k in (25, 5)]
        for col, num in zip(("reference_G", "changed_G", "d_G"), (a, b, b-a)):
            assert_number(r[col], num)
    require(seen == {(d, p, i) for d, p in KEYS for i in range(50, 350, 50)}, "Block grid")
    seen.clear()
    for r in rows(BLOCK / "crossed.tsv"):
        if r["contrast"] not in ("RF", "RN"):
            continue
        tag, p = r["contrast"][1], int(r["packing"])
        d = {"F": "0.95", "N": "0.80"}[tag]
        require((d, p) not in seen and (r["first"], r["second"]) == (tag+"25", tag+"5"), r)
        seen.add((d, p))
        assert_number(r["G"], (sum(series[d, p, 5][50:]) - sum(series[d, p, 25][50:])) / DEN)
    require(seen == set(KEYS), "Missing full-window pair")


def split(g25, g5, t25, t5, offset):
    n = [0] * 4
    total = [0] * 4
    for i in range(50, 350):
        t = i + 0.5
        a = t25 is not None and t >= t25 + offset
        b = t5 is not None and t >= t5 + offset
        j = int(a) + 2 * int(b)
        n[j] += 1
        total[j] += g5[i] - g25[i]
    require(sum(n) == 300 and sum(total) == sum(g5[50:]) - sum(g25[50:]), "Additivity")
    return {**{s+"_n": n[j] for j, s in enumerate(STATES)},
            **{s+"_pp": total[j] / DEN for j, s in enumerate(STATES)}}


def tabulate(series, hits):
    pairs, variants = [], []
    for d, p in KEYS:
        g25, g5 = (series[d, p, k] for k in (25, 5))
        common = dict(nm=d, packing=p, G25_pct=sum(g25[50:]) / DEN, G5_pct=sum(g5[50:]) / DEN,
                      dG_pp=(sum(g5[50:]) - sum(g25[50:])) / DEN)
        for q, h in RULES:
            a, b = (hits[d, p, k][q, h] for k in (25, 5))
            row = dict(**common, pct=q, frames=h, last_testable_ns=350.5-h, T25_ns=a, T5_ns=b,
                       confirm25_ns=None if a is None else a+h-1,
                       confirm5_ns=None if b is None else b+h-1,
                       order5=order(a, b), dT_ns=None if None in (a, b) else b-a)
            variants.append(row)
            if (q, h) == BASE:
                for clock, offset in (("start", 0), ("confirmed", h-1)):
                    pairs.append(dict(**row, clock=clock, **split(g25, g5, a, b, offset)))
    summary = []
    for d in BANDS:
        for clock in ("start", "confirmed"):
            subset = [r for r in pairs if r["nm"] == d and r["clock"] == clock]
            counts = Counter(r["order5"] for r in subset)
            avg = {col: mean(r[col] for r in subset) for col in subset[0] if col.endswith(("_pp", "_pct"))}
            require(len(subset) == 6 and abs(sum(avg[s+"_pp"] for s in STATES)-avg["dG_pp"]) < 1e-9, avg)
            summary.append(dict(nm=d, clock=clock, n=6, later=counts["later"], earlier=counts["earlier"],
                                same=counts["same"], open=counts["open"], **avg))
    return {"pairs.tsv": pairs, "sensitivity.tsv": variants, "means.tsv": summary}


def tsv(table):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for r in table:
        writer.writerow({k: (f"{v:.8f}" if k.endswith(("_pct", "_pp")) else v) for k, v in r.items()})
    return buf.getvalue()


if __name__ == "__main__":
    series = load_counts()
    hits = audit_clocks(series)
    audit_means(series)
    tables = tabulate(series, hits)
    if sys.argv[1:2] == ["--show"]:
        sys.stdout.write(tsv(tables[sys.argv[2]]))
    else:
        for name, table in tables.items():
            require((HERE / name).read_bytes() == tsv(table).encode("utf-8"), name)
        print("PASS: 8400 frames; 216 arm clocks; 108 paired orders; 72 block pairs; 12 window contrasts; 24 additive splits.")
        print(tsv(tables["means.tsv"]), end="")
