"""P0 spot checks from archived graph edges. No analysis outputs are read."""
import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import csv
import hashlib
import json
import signal
import sys
from collections import deque
from itertools import combinations
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parents[2] / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
ORG = BASE / "ORGANIZATION_INTEGRATION_20261111"
G1 = BASE / "G1_HIGH_AOFF_R_READ_20261018/GRAPH_PREPARATION_20261019"
REC = BASE / "NODE_SOURCE_REVALIDATION_20261124"
STARTS = (0, 50, 150, 310)
GRID = [500 + i * 1000 for i in range(350)]


def checked(path, expected):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError(f"SHA mismatch: {path}")
    return path


def child(receipt, path):
    item, = (x for x in json.loads(receipt.read_text())["inputs"] if x["path"] == str(path))
    return checked(path, item["sha256"])


def frames600(run):
    receipt = checked(ORG / "ROOT_ACCEPTANCE_1A_1B_20261119.json",
                      "5b10d01a8a383f6798eb87feb40c57937e775355fcec50c7cdebcbbf1e61a7e1")
    rel = "analysis_1b/ROOT_REVIEW/VERIFICATION.json"
    index = checked(ORG / rel, json.loads(receipt.read_text())["bindings"][rel])
    record = json.loads(index.read_text())["array_bindings"][run][0]
    path = checked(ORG / record["path"], record["sha256"])
    info = json.loads(checked(path.with_suffix(".json"), record["metadata_sha256"]).read_text())
    is_kww = run.startswith("KWW")
    assert info["run"] == run and info["npz"]["sha256"] == record["sha256"]
    assert info["status"] == ("REGRESSION_EXACT" if is_kww else "CACHE_EXACT")
    with np.load(path, allow_pickle=False) as z:
        times = z["time_ps"].tolist()
        assert times == ([0] if is_kww else []) + GRID
        ptr, u, v = z["eg_ptr"], z["eg_u"], z["eg_v"]
        frac = z["lcc"]
        for i in STARTS:
            group = []
            for t in GRID[i:i+3]:
                k = times.index(t)
                x, y = ptr[k:k+2]
                group.append(frame(600, zip(u[x:y], v[x:y]), frac[k],
                                   info["crosslayer_rows"][k]["E_G"]))
            yield i, group


def frames1200(run):
    receipt = checked(G1 / "ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json",
                      "94580e020f2f32cf1c8cc573e9e8802ea0d0d9849c8298cc614fbd955f908fe0")
    records = child(child(receipt, G1 / "ROOT_RESULT_AUDIT.json"), G1 / "local_results/readout.jsonl")
    data, = (r for r in (json.loads(line)["result"] for line in records.read_text().splitlines())
             if r["run"] == run)
    rows = data["graph_frames"]
    assert [r["logical_time_ps"] for r in rows] == GRID
    root = checked(REC / "ROOT_ACCEPTANCE.json",
                   "f60622d74abba2bcb83abbd69c9e4a5dca52a87a41927e060f3420626a73c794")
    index = checked(REC / "ARRAY_RECOVERY.json", json.loads(root.read_text())["source_sha256"]["ARRAY_RECOVERY.json"])
    path = REC / "recovered_arrays/G1_AOFF_GRAPH18" / run / (run + ".graph_edges.npz")
    item, = (x for x in json.loads(index.read_text())["recovered"] if x["path"] == str(path))
    assert item["sha256"] == data["integer_edges"]["sha256"]
    with np.load(checked(path, item["sha256"]), allow_pickle=False) as z:
        for i in STARTS:
            group = []
            for j in range(i, i+3):
                edge_data = z[f"g_{j}"]
                assert edge_data.shape[1] == 5
                group.append(frame(1200, edge_data[:, :2], rows[j]["lcc"],
                                   rows[j]["crosslayer"]["E_G"]))
            yield i, group


def walk(adjacency, start, stop=None):
    reached = {start}
    queue = deque([start])
    while queue:
        for nxt in adjacency[queue.popleft()]:
            if nxt not in reached:
                reached.add(nxt)
                if nxt == stop:
                    return reached
                queue.append(nxt)
    return reached


def frame(n, rows, lcc, count):
    adjacency = [set() for _ in range(n)]
    edges = set()
    for a, b in rows:
        x, y = int(a), int(b)
        assert 0 <= x < y < n and (x, y) not in edges
        adjacency[x].add(y)
        adjacency[y].add(x)
        edges.add((x, y))
    assert len(edges) == count
    labels = np.full(n, -1, dtype=int)
    largest = 0
    for x in range(n):
        if labels[x] == -1:
            members = walk(adjacency, x)
            labels[list(members)] = x
            largest = max(largest, len(members))
    assert abs(largest/n - lcc) < 1e-12
    same = np.triu(np.equal.outer(labels, labels), k=1)
    return edges, adjacency, same, largest/n


def bridges(edges, graph):
    count = 0
    for x, y in edges:
        graph[x].remove(y)
        graph[y].remove(x)
        count += y not in walk(graph, x, y)
        graph[x].add(y)
        graph[y].add(x)
    return count


def audit(run, i, group):
    (old, graph, a, lcc), (new, _, b, _), (last, _, c, _) = group
    closed = wedges = 0
    for neighbors in graph:
        for x, y in combinations(neighbors, 2):
            wedges += 1
            closed += y in graph[x]
    additions = new - old
    cross = {e for e in additions if not a[e]}
    gains = b & ~a
    loss = a & ~b
    assert gains.sum() - loss.sum() == b.sum() - a.sum()
    return (run, i, len(old), lcc, closed / wedges if wedges else "",
            bridges(old, graph) if i == 50 else "", len(additions), len(cross),
            gains.sum(), loss.sum(), len(cross & last), (gains & c).sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    signal.alarm(120)
    output = []
    for run in ("KWW_slo1_A", "WFD_r2_H", "FKF_saz3_OFF"):
        source = frames1200 if run.startswith("FKF") else frames600
        output.extend(audit(run, i, group) for i, group in source(run))
    assert len(output) == 12
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("run,i,edges,lcc,transitivity,bridges,add,cross,G,L,cross_kept,G_kept".split(","))
    writer.writerows(output)
