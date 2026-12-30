"""Opportunities to join and follow-up of joins by box (Table S90b, Figure 8b,c)."""
from pathlib import Path
import csv
import math

import numpy as np

OUT = Path(__file__).resolve().parent
DATA = OUT.parents[1]
ARCHIVE = DATA / "paper2_cluster_contact_reanalysis_20261222/source/data/contact_events/cc5.npz"
SOURCE = DATA / "paper2_manuscript_v0.29.1/source"
REPLAY = DATA / "paper2_manuscript_v0.29.1/numerical_supplement/earlier/series282/events"
SEQ = {"WFD": 600, "KWW": 600, "KFF": 1200, "FFK": 1200}
ARMS = {"retained": "unmodified", "removed": "aromatic term"}
NAN = float("nan")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: "NA" if isinstance(v, float) and math.isnan(v) else v for k, v in r.items()})


def mean(a):
    return float(np.mean(a)) if len(a) else NAN


def eq(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-10, equal_nan=True)


def load_inputs():
    with np.load(ARCHIVE, allow_pickle=False) as z:
        names, rb, risk, cb, event, y, link = (z[k] for k in (
            "boxes", "risk_box", "risk", "contact_box", "contact", "together", "links"))
    with np.load(REPLAY / "opportunities.npz", allow_pickle=False) as z:
        pkg = z["cc5"]
    old = [r for r in read(REPLAY / "runs.tsv") if r["archive"] == "cc5"]
    assert [r["run_id"] for r in old] == names.tolist()
    assert len(set(names)) == len(names)
    assert np.array_equal(pkg[0], rb)
    idx = np.flatnonzero((risk[:, 3] == 1) & (risk[:, 4] > 5))
    assert np.array_equal(cb, rb[idx])
    assert np.array_equal(event, risk[idx][:, [0, 1, 2, 4]])
    curves = [r for r in read(SOURCE / "fig25/data/curves.tsv") if r["size_limit"] == "5%"]
    return names.tolist(), pkg, risk, rb, event, cb, y[:, :20], link, old, curves


def rowid(r, keys):
    return "|".join(r[k] for k in keys.split())


def box(seq, n, packing, arm, inputs):
    names, pkg, risk, rb, event, cb, y, link, old, curves = inputs
    name = f"adapted|{n}|{seq}|{ARMS[arm]}|{packing}"
    i = names.index(name)
    r = risk[rb == i]
    x = pkg[:, rb == i].T.astype(int)
    eq(x[:, 1] + .5, r[:, 0])
    eq(x[:, 2:4], r[:, 1:3] * n)
    eq(x[:, 4:], r[:, 3:])
    assert np.all((x[:, 1] >= 1) & (x[:, 1] <= 349))
    assert np.all((x[:, 2] >= n // 20) & (x[:, 2] <= x[:, 3]) & (x[:, 2] + x[:, 3] <= n))
    assert np.all((x[:, 4] <= 1) & (x[:, 5] >= 1) & (x[:, 5] <= 21))
    # Keep one row per unordered pair and selection frame, including repeated sizes.
    eligible = x[x[:, 5] > 10]
    hits = eligible[eligible[:, 4] == 1]
    mask = (cb == i) & (event[:, 3] > 10)
    Y, L = y[mask], link[mask]
    eq(event[mask, 0], hits[:, 1] + .5)
    eq(event[mask, 1:3] * n, hits[:, 2:4])
    observed = hits[:, 1, None] + np.arange(20) < 350
    assert np.array_equal(observed, np.isfinite(Y))
    assert np.array_equal(observed, np.isfinite(L))
    assert np.all((Y[observed] >= 0) & (Y[observed] <= 1)) and np.all(Y[:, 0] >= .5)
    assert np.all((L[observed] >= 0) & (L[observed] == np.floor(L[observed])))
    full = observed.all(axis=1)
    direct = L[:, 0] > 0
    ten = hits[:, 1] >= 11
    ten_e = eligible[:, 1] >= 11
    row = dict(sequence=seq, peptides=n, packing=packing, term=arm,
               candidate_pair_ns=len(x), excluded_history=len(x) - len(eligible))
    for prefix, sel, hit in (("", np.ones(len(eligible), bool), np.ones(len(hits), bool)),
                             ("ten_", ten_e, ten)):
        opp = int(sel.sum())
        joins = int(hit.sum())
        complete = hit & full
        count = int(complete.sum())
        stats = dict(pair_ns=opp, joins=joins, rate_1000=1000 * joins / opp if opp else NAN,
                     incomplete=joins-count, complete=count, direct_all=int((hit & direct).sum()),
                     direct_complete=int((complete & direct).sum()), no_exposure=int(opp == 0),
                     no_joins=int(joins == 0), no_complete=int(count == 0),
                     conn_pct=100 * mean(Y[complete].mean(axis=1)))
        row.update({prefix+k: v for k, v in stats.items()})
    row.update(direct_pct=100 * mean(Y[full & direct].mean(axis=1)),
               lag1_pct=100 * mean(Y[full, 1:].mean(axis=1)),
               direct_lag1_pct=100 * mean(Y[full & direct, 1:].mean(axis=1)))
    for group, rows in (("opportunity", eligible), ("join", hits), ("complete", hits[full])):
        row[group + "_small"] = mean(rows[:, 2])
        row[group + "_large"] = mean(rows[:, 3])
    for target, key in (("raw_pair_ns", "candidate_pair_ns"), ("excluded_history", "excluded_history"),
                        ("eligible_pair_ns", "pair_ns"), ("new_joins", "joins"),
                        ("complete20", "complete"), ("truncated20", "incomplete")):
        assert int(old[i][target]) == row[key], (name, target)
    assert int(old[i]["short_history_pair_ns"]) == int((~ten_e).sum())
    series = sorted([r for r in curves if rowid(r, "beads peptides sequence change packing") == name],
                    key=lambda r: int(r["ns_after_contact"]))
    assert [int(r["ns_after_contact"]) for r in series] == list(range(20))
    assert all(int(r["contacts"]) == row["complete"] for r in series)
    eq([float(r["together"]) for r in series], Y[full].mean(axis=0))
    eq([float(r["no_link"]) for r in series], (L[full] == 0).mean(axis=0))
    eq([float(r["links_mean"]) for r in series], L[full].mean(axis=0))
    return row


def reconcile(boxes, pairs):
    assert len(boxes) == 24 and len(pairs) == 12
    assert [sum(r[k] for r in boxes) for k in ("pair_ns", "joins", "complete")] == [65568, 444, 438]
    for idx, (total, direct) in enumerate(((144, 113), (294, 277))):
        assert sum(p[idx]["complete"] for p in pairs) == total
        assert sum(p[idx]["direct_complete"] for p in pairs) == direct
    for k, exp in (("conn_pct", [71.7, 38.1]), ("lag1_pct", [70.7, 34.9]),
                   ("direct_pct", [73.2, 38.7]), ("direct_lag1_pct", [72.3, 35.6])):
        assert [round(mean([p[i][k] for p in pairs]), 1) for i in range(2)] == exp
        assert all(b[k] < a[k] for a, b in pairs)
    refs = [r for r in read(SOURCE / "fig25/data/pairs.tsv")
            if r["size_limit"] == "5%" and r["change"] == "aromatic term" and r["beads"] == "adapted"]
    assert len(refs) == len(pairs)
    for a, b in pairs:
        ref, = [r for r in refs if (r["sequence"], int(r["packing"])) == (a["sequence"], a["packing"])]
        for r, end in ((a, "before"), (b, "after")):
            eq(r["rate_1000"], float(ref["meetings_"+end]))
            eq(r["conn_pct"], 100 * float(ref["kept_"+end]))
            assert r["complete"] == int(ref["followed_"+end])


def verify_si(boxes, changes, summary, totals):
    lines = [s for s in (OUT / "S90b.md").read_text().splitlines() if s.startswith("|")][2:]
    assert len(lines) == len(boxes)
    for line, row in zip(lines, boxes):
        fields = [s.strip() for s in line[1:-1].split("|")]
        assert len(fields) == 12
        assert fields[:2] == [f"{row['sequence']} {row['packing']}", row["term"]]
        for j, k in ((2, "pair_ns"), (3, "joins"), (5, "complete"), (6, "direct_complete"),
                     (9, "ten_pair_ns"), (10, "ten_complete")):
            assert int(fields[j]) == row[k]
        small, large = fields[7].split("/")
        for s, k in ((fields[4], "rate_1000"), (small, "complete_small"), (large, "complete_large"),
                     (fields[8], "conn_pct"), (fields[11], "ten_conn_pct")):
            if math.isnan(row[k]):
                assert s == "—"
            else:
                assert abs(float(s) - row[k]) <= .0500000001
    assert [sum(r[k] > 0 for r in changes) for k in ("d_pair_ns", "d_joins")] == [12, 11]
    assert all(r["d_rate_1000"] < 0 for r in changes)
    assert [(r["sequence"], r["packing"], r["term"]) for r in boxes if r["ten_no_exposure"]] == [
        ("FFK", 2, "retained")]
    assert [(r["pair_ns"], r["joins"], r["complete"], r["ten_complete"], r["matched_ten_complete"])
            for r in totals] == [(8788, 144, 144, 90, 90), (56780, 300, 294, 294, 254)]
    for k, v in (("ten", 75.0), ("main_matched_to_ten", 72.7)):
        s, = [r for r in summary if r["sequence"] == "All" and r["metric"] == k]
        assert s["pairs"] == s["lower"] == 11
        assert [round(s[q], 1) for q in ("retained", "removed")] == [v, 39.3]


def main():
    inputs = load_inputs()
    pairs = [tuple(box(seq, n, p, arm, inputs) for arm in ARMS)
             for seq, n in SEQ.items() for p in (1, 2, 3)]
    boxes = [r for p in pairs for r in p]
    reconcile(boxes, pairs)
    changes = []
    for a, b in pairs:
        valid = all(r["ten_complete"] for r in (a, b))
        for r in (a, b):
            r["ten_comparable_pair"] = int(valid)
        changes.append(dict(sequence=a["sequence"], packing=a["packing"], ten_comparable_pair=int(valid),
                            d_pair_ns=b["pair_ns"] - a["pair_ns"], d_joins=b["joins"] - a["joins"],
                            d_rate_1000=b["rate_1000"] - a["rate_1000"],
                            d_small=b["complete_small"] - a["complete_small"],
                            d_large=b["complete_large"] - a["complete_large"],
                            d_conn_pp=b["conn_pct"] - a["conn_pct"],
                            d_direct_pp=b["direct_pct"] - a["direct_pct"],
                            d_ten_pp=b["ten_conn_pct"] - a["ten_conn_pct"]))
    summary = []
    for seq in [*SEQ, "All"]:
        subset = [p for p in pairs if seq in (p[0]["sequence"], "All")]
        for name, key in (("main", "conn_pct"), ("lag1", "lag1_pct"), ("direct", "direct_pct"),
                          ("direct_lag1", "direct_lag1_pct"), ("ten", "ten_conn_pct"),
                          ("main_matched_to_ten", "conn_pct"), ("rate_1000", "rate_1000")):
            good = [p for p in subset if (name != "main_matched_to_ten" or p[0]["ten_comparable_pair"])
                    and all(np.isfinite(r[key]) for r in p)]
            means = [mean([p[i][key] for p in good]) for i in range(2)]
            summary.append(dict(sequence=seq, metric=name, pairs=len(good),
                                lower=sum(b[key] < a[key] for a, b in good),
                                retained=means[0], removed=means[1], change=means[1] - means[0]))
    totals = []
    for arm in ARMS:
        group = [r for r in boxes if r["term"] == arm]
        counts = ("pair_ns", "joins", "complete", "direct_complete", "no_exposure", "no_joins", "no_complete")
        totals.append(dict(term=arm, **{prefix+k: sum(r[prefix+k] for r in group)
                                       for prefix in ("", "ten_") for k in counts},
                           matched_ten_complete=sum(r["ten_complete"] for r in group if r["ten_comparable_pair"])))
    verify_si(boxes, changes, summary, totals)
    save("boxes.tsv", boxes)
    save("paired_changes.tsv", changes)
    save("paired_summary.tsv", summary)
    save("totals.tsv", totals)
    print("24 boxes, 480 lag rows and 12 pairs agree")


if __name__ == "__main__":
    main()
