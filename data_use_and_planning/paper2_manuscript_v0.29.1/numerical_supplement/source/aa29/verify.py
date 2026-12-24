"""Check the numerical supplement against integer site counts (NumPy and SciPy).

Run with python verify.py. No trajectory I/O or figure rendering is required.
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t

DATA = Path(__file__).resolve().parent


def load(name):
    with (DATA / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(values, expected):
    np.testing.assert_allclose(values, expected, rtol=0, atol=1e-8)


def key(r):
    return r["run_id"], r["window"], r["criterion"]


def run():
    runs = {key(r): r for r in load("per_run_metrics")}
    counts = {key(r): r for r in load("counts")}
    assert len(runs) == len(counts) == 480 and runs.keys() == counts.keys()
    histograms = {}
    arms = defaultdict(dict)
    for k, r in counts.items():
        h = np.array([int(r[f"mask_{i}"]) for i in range(16)])
        histograms[k] = h
        total = h.sum()
        contacts = total - h[0]
        one = h[[1, 2, 4, 8]].sum()
        x = h[[5, 10]].sum()
        y = h[[3, 12]].sum()
        joint = contacts - one - x - y
        states = np.array([int(r[name]) for name in
                           ("none", "one_site", "disjoint", "single_shared", "shared_plus_other")])
        n = states.sum()
        assert total == 555072 and n == 69384
        n1, n2, i, u = [float(r[v]) for v in ("N1", "N2", "I", "U")]
        assert n1 + n2 - i == u and float(r["n_U_positive"]) == n - states[0]
        values = dict(zip(("h1_none_pct", "h1_one_site_pct", "h1_disjoint_pct",
                           "h1_single_shared_pct", "h1_shared_plus_other_pct"), 100 * states / n))
        values.update(h1_both_engaged_pct=100 * states[2:].sum() / n, N1=n1/n, N2=n2/n,
                      L=(n1+n2)/n, I=i/n, U=u/n, O_pct=100*float(r["sum_O"])/(n-states[0]),
                      X2_cont_pct=100*(x+joint)/contacts, Y2_cont_pct=100*(y+joint)/contacts,
                      X_minus_Y_cont_pp=100*(x-y)/contacts, M_cont_pct=100*joint/contacts,
                      F2_cont_pct=100*x/contacts, P2_cont_pct=100*y/contacts, E1_cont_pct=100*one/contacts,
                      X2_all_pct=100*(x+joint)/total, Y2_all_pct=100*(y+joint)/total,
                      M_all_pct=100*joint/total, SX_mol=(x+joint)/n, SY_mol=(y+joint)/(n/3))
        row = runs[k]
        assert int(row["D"]) == contacts and int(row["T"]) == total
        check(list(values.values()), [float(row[m]) for m in values])
        values["SX_minus_SY_mol"] = values["SX_mol"] - values["SY_mol"]
        block = tuple(row[q] for q in ("window", "criterion", "system", "config", "start_id"))
        arms[block][row["arm"]] = values

    conf = defaultdict(dict)
    for row in load("layout_matrix"):
        conf[key(row)][int(row["mapped_mask"])] = [int(row[f"atomic_{j}"]) for j in range(16)]
    assert len(conf) == 384
    for k, rows in conf.items():
        matrix = np.array([rows[i] for i in range(16)])
        assert np.array_equal(matrix.sum(0), histograms[k])
        assert np.array_equal(matrix.sum(1), histograms[k[:2]+("map_0.60",)])

    by_start = load("paired_start_diffs")
    assert len(by_start) == len(arms) == 240
    series = defaultdict(list)
    for row in by_start:
        block = tuple(row[q] for q in ("window", "criterion", "system", "config", "start_id"))
        values = arms.pop(block)
        a, b = ("near", "far") if block[2] == "WFD/WDF" else ("short", "mid")
        for name in values[a]:
            d = values[a][name] - values[b][name]
            assert abs(d - float(row["d_" + name])) < 1e-10
            series[block[:-1] + (name,)].append(d)
    assert not arms and len(series) == 1000
    summary = load("summary_responses")
    assert len(summary) == 1000
    for row in summary:
        block = tuple(row[q] for q in ("window", "criterion", "system", "config", "metric"))
        v = np.asarray(series[block])
        assert len(v) == 6
        m = v.mean()
        hw = t.ppf(.975, 5)*v.std(ddof=1)/np.sqrt(6)
        check([m, m-hw, m+hw, v.min(), v.max(), (v>0).sum(), (v<0).sum()],
              [float(row[q]) for q in ("mean", "ci95_lo", "ci95_hi", "min", "max", "n_pos", "n_neg")])

    model = load("cross_model_welch")
    assert len(model) == 120
    for row in model:
        block = tuple(row[q] for q in ("window", "criterion", "system"))
        a, b = [np.asarray(series[block + (config, row["metric"])]) for config in ("AA-F", "AA-C")]
        v = a.var(ddof=1)/6
        w = b.var(ddof=1)/6
        df = 5*(v+w)**2/(v**2+w**2)
        d = a.mean() - b.mean()
        h = t.ppf(.975, df)*np.sqrt(v+w)
        check([d, d-h, d+h, df],
              [float(row[q]) for q in ("aaf_minus_aac", "ci95_lo", "ci95_hi", "welch_df")])
    print("Verified 480 run summaries, 384 layout matrices, 240 paired-start rows, 1000 paired intervals, 120 model contrasts.")


if __name__ == "__main__":
    run()
