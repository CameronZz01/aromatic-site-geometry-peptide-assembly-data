"""Independent v0.23.2 check, local cache only. Run with Python -B."""
import csv
import json
import math
import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT.parent / "paper2_P1_science_readout_20261218" / "cache"
OUT = ROOT / "tables" / "edge_test"
PREFIX = {"WFD": "WFD_r", "KWW": "KWW_slo"}
N = 600


def check(ok, context):
    if not ok:
        raise ValueError(context)


def graph(codes):
    g = nx.Graph()
    g.add_nodes_from(range(N))
    for x in codes.tolist():
        u, v = divmod(x, N)
        check(0 <= u < v < N, x)
        g.add_edge(u, v)
    check(g.number_of_edges() == len(codes), "duplicate edge")
    return g


def delete_one(g, edge):
    """Remove one edge, recount every component and restore before the next test."""
    g.remove_edge(*edge)
    try:
        return list(nx.connected_components(g))
    finally:
        g.add_edge(*edge)


def recount(g, run, t, old):
    # A nonbridge deletion preserves all component memberships: D=0.
    bridges = list(nx.bridges(g))
    original = list(nx.connected_components(g))
    largest = max(map(len, original))
    n_edges = g.number_of_edges()
    bulk = 0
    loss = []
    for edge in bridges:
        parts = delete_one(g, edge)
        check(len(parts) == len(original)+1, (run, t, edge))
        left, right = (next(part for part in parts if u in part) for u in edge)
        check(left.isdisjoint(right), (run, t, edge))
        bulk += min(len(left), len(right)) >= 8
        loss.append(largest - max(map(len, parts)))
    for k, v in dict(largest=largest, edges=n_edges, bridges=len(bridges),
                     bulk_bridges=bulk, components=len(original)).items():
        check(int(old[k]) == v, (run, t, k, old[k], v))
    check(old["run"] == run and float(old["t_ns"]) == t and old["grid"] == "std",
          (run, t, old["run"], old["t_ns"]))
    return dict(run=run, t_ns=t, largest=largest, edges=n_edges, worst=max(loss, default=0),
                sum_loss=sum(loss), random_loss=sum(loss)/n_edges if n_edges else 0)


def identity(connected):
    """Fix the split at 517.5 ns, then test the exact members at all connected frames."""
    anchor = connected[517.5]
    edge, = nx.bridges(anchor)
    a, b = sorted(delete_one(anchor, edge), key=len)
    check(len(connected) == 14, len(connected))
    same = {}
    for t in (515.5, 517.5):
        g = connected[t]
        check(g.has_edge(*edge), (t, edge))
        same[t] = sorted(map(len, delete_one(g, edge)), reverse=True)
    cases = []
    for t, g in sorted(connected.items()):
        cross = sorted(sorted(e) for e in nx.edge_boundary(g, a, b))
        intact = [nx.is_connected(g.subgraph(group)) for group in (a, b)]
        check(all(intact), (t, "induced component split"))
        cases.append(dict(t_ns=t, cross_edges=cross, connected_within=intact))
    return dict(run="WFD_r2_H", zero_based=True, edge=sorted(edge),
                components_after_deletion=same, members=[sorted(a), sorted(b)], cases=cases)


def scan(run, counts, connected):
    with np.load(CACHE / (run + ".npz"), allow_pickle=False) as data:
        times, ptr, codes = data["time_ps"], data["ptr"], data["e"]
    with (CACHE / (run + ".f.tsv")).open(newline="") as stream:
        reference = list(csv.DictReader(stream, delimiter="\t"))
    check(np.array_equal(times, np.arange(350500, 700000, 1000)), run)
    check(len(reference) == 350 and len(ptr) == 351 and ptr[0] == 0
          and ptr[-1] == len(codes) and np.all(ptr[1:] >= ptr[:-1]), run)
    frames = []
    for i in range(150, 350):
        t = float(times[i])/1000
        g = graph(codes[ptr[i]:ptr[i+1]])
        frame = recount(g, run, t, reference[i])
        frames.append(frame)
        for k in counts:
            counts[k] += int(reference[i][k])
        if run == "WFD_r2_H" and frame["largest"] == N:
            connected[t] = g
    return frames


def stats(rows, denominator):
    n = len(rows)
    total = sum(r["worst"] for r in rows)
    rand = math.fsum(r["random_loss"] for r in rows)
    peak = max((r["worst"] for r in rows), default=None)
    heavy = sum(r["worst"] >= 8 for r in rows)
    return dict(n=n, mean_worst=total/n if n else None, mean_random=rand/n if n else None,
                sum_worst=total, frames_ge8=heavy, fraction_ge8=heavy/n if n else None,
                peak=peak, peak_ns=[r["t_ns"] for r in rows if peak and r["worst"] == peak],
                worst_contribution=total/denominator, random_contribution=rand/denominator,
                ge8_contribution=heavy/denominator)


def summarize(runs, lo, hi):
    result = {}
    for seq, prefix in PREFIX.items():
        by_run, paired = {}, []
        for start in (1, 2, 3):
            key = f"{prefix}{start}_"
            for arm in ("A", "H"):
                subset = [r for r in runs[key+arm] if lo < r["t_ns"] < hi]
                check(len(subset) == hi-lo, (key, arm, lo, hi))
                by_run[key+arm] = {
                    "all": stats(subset, hi-lo),
                    "connected": stats([r for r in subset if r["largest"] == N], hi-lo),
                    "disconnected": stats([r for r in subset if r["largest"] < N], hi-lo)}
            a, h = by_run[key+"A"], by_run[key+"H"]
            paired.append({f"{group}_{field}": h[group][field]-a[group][field]
                           for group in a for field in (
                               "frames_ge8", "worst_contribution", "random_contribution",
                               "ge8_contribution")})
        result[seq] = dict(by_run=by_run, H_minus_A_starts_123=paired,
                           H_minus_A_equal={k: math.fsum(d[k] for d in paired)/3 for k in paired[0]})
    return result


def main():
    connected = {}
    counts = dict(edges=0, bridges=0, bulk_bridges=0)
    runs = {run: scan(run, counts, connected)
            for prefix in PREFIX.values() for s in (1, 2, 3) for arm in ("A", "H")
            for run in [f"{prefix}{s}_{arm}"]}
    rows = [r for run in runs.values() for r in run]
    check(len(rows) == 2400, len(rows))
    report = dict(networkx=nx.__version__, n_frames=len(rows), verified_counts=counts,
                  algorithm="NetworkX bridges; independent single-edge removal and all-component recount",
                  units="peptides; contribution uses all frames in each window as denominator",
                  selected_example=identity(connected),
                  windows={f"{lo}-{hi}": summarize(runs, lo, hi)
                           for lo, hi in ((500, 700), (500, 600), (600, 700))})
    payload = json.dumps(report, indent=2, allow_nan=False)
    with (OUT / "independent.tsv").open("w", newline="") as out:
        table = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    (OUT / "independent.json").write_text(payload+"\n", encoding="utf-8")
    print("PASS:", len(rows), counts)
    for window, seqs in report["windows"].items():
        for seq, data in seqs.items():
            print(window, seq, data["H_minus_A_equal"])


if __name__ == "__main__":
    main()
