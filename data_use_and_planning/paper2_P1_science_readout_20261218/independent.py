"""P1 independent audit. Run with python3 -B independent.py.

No trajectory input, production code, or new summary tables. Save a JSON report
only on success. This checks derivation from cached arrays,
not the geometry or provenance of an XTC extraction or matching procedure.
"""
import csv
import hashlib
import json
import math
import os
from pathlib import Path

for setting in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[setting] = "1"
import numpy as np


ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
P0 = ROOT.parent / "paper2_P0_network_organization_and_P1_plan_20261217" / "results"
N, LENGTH = 600, 350
STARTS = (1, 2, 3)
PREFIX = {"WFD": "WFD_r", "KWW": "KWW_slo"}
LAGS = (1, 10)
FIELDS = ("share", "angle_fraction", "d_nm", "degree", "lcc", "lcc2",
          "transitivity", "reach", "isolate_fraction")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def verify(row, values, context):
    for key, expected in values.items():
        actual = row[key]
        if isinstance(expected, str):
            ok = actual == expected
        elif isinstance(expected, int):
            ok = int(actual) == expected
        else:
            # P0 frame table rounded to 12 significant digits.
            ok = math.isclose(float(actual), expected, rel_tol=0, abs_tol=1e-10)
        require(ok, f"{context}: {key} observed={actual}, expected={expected}")


def graph(codes):
    """DFS of a simple graph including isolated vertices; triangles by common neighbors."""
    links = set(codes.tolist())
    require(len(links) == len(codes), "duplicated edge")
    adj = [set() for _ in range(N)]
    for code in links:
        u, v = divmod(code, N)
        require(0 <= u < v, f"invalid edge: {code}")
        adj[u].add(v)
        adj[v].add(u)
    labels = [-1] * N
    sizes = []
    for root in range(N):
        if labels[root] != -1:
            continue
        stack = [root]
        labels[root] = root
        size = 0
        while stack:
            u = stack.pop()
            size += 1
            for v in adj[u]:
                if labels[v] == -1:
                    labels[v] = root
                    stack.append(v)
        sizes.append(size)
    sizes.sort(reverse=True)
    degree2 = sum(len(s)**2 for s in adj)
    wedges = degree2 // 2 - len(links)
    closed = sum(len(s & adj[v]) for u, s in enumerate(adj) for v in s if u < v)
    same = sum(n * (n - 1) // 2 for n in sizes)
    second = sizes[1] if len(sizes) > 1 else 0
    isolates = sizes.count(1)
    counts = dict(largest=sizes[0], second=second, components=len(sizes),
                  isolates=isolates, degree2=degree2, same=same, edges=len(links),
                  wedges=wedges, closed=closed, degree=2*len(links)/N,
                  lcc=sizes[0]/N, lcc2=second/N, isolate_fraction=isolates/N,
                  reach=same/math.comb(N, 2), transitivity=closed/wedges)
    return counts, (links, np.array(labels, dtype=np.int32))


def transitions(frames, i, lag):
    """Count all unordered pairs directly for a selected two/three-frame test."""
    e0, a = frames[i]
    e1, b = frames[i+lag]
    added = e1 - e0
    cross = {x for x in added if a[x//N] != a[x%N]}
    p = np.triu(a[:, None] == a, 1)
    q = np.triu(b[:, None] == b, 1)
    new = q & ~p
    same, gained = int(p.sum()), int(new.sum())
    result = dict(add=len(added), lost=len(e0-e1), cross=len(cross),
                  inside=len(added-cross), cross_opp=math.comb(N, 2)-same,
                  inside_opp=same-len(e0), G=gained, L=int((p & ~q).sum()),
                  same0=same, E0=len(e0), triples=0, cross_kept=0,
                  G_kept=0, cross_test=0, G_test=0)
    if i+2*lag < LENGTH:
        e2, c = frames[i+2*lag]
        result.update(triples=1, cross_test=len(cross), G_test=gained,
                      cross_kept=len(cross & e2),
                      G_kept=int((new & (c[:, None] == c)).sum()))
    return result


def arrays(path, seq, old):
    with np.load(path, allow_pickle=False) as src:
        t = src["time_ps"]
        d = src["d_nm"]
        if old:
            phi = src["phi_deg"][..., 1 if seq == "KWW" else 0]
            both = src["n_shared"].astype(int)
            union = src["n_site0"].astype(int) + src["n_site1"] - both
            edges = N * src["eg_u"].astype(np.int32) + src["eg_v"]
            ptr = src["eg_ptr"]
        else:
            phi = src["phi"]
            both, union = src["arom_I"], src["arom_U"]
            edges, ptr = src["e"], src["ptr"]
    require(t.shape == (LENGTH + int(old and seq == "KWW"),), path)
    require(all(x.shape == (len(t), N) and np.isfinite(x).all()
                for x in [d, phi, both, union]), path)
    require(np.all((both >= 0) & (both <= union) & (union < N)), path)
    require(edges.ndim == 1 and ptr.shape == (len(t)+1,) and ptr[0] == 0
            and ptr[-1] == len(edges) and np.all(ptr[1:] >= ptr[:-1]), path)
    start = len(t)-LENGTH
    if start:
        require(t[0] == 0, path)
    # Equivalent circular test using the cosine, avoiding branch cuts at 180°.
    ref = 16.5 if seq == "KWW" else 12.3
    arc = np.cos(np.deg2rad(phi.astype(float) - (ref - 180))) >= math.cos(math.pi/6)
    for j in range(start, len(t)):
        valid = union[j] > 0
        require(valid.any(), f"{path}: no aromatic partners at row {j}")
        yield (float(t[j])*0.001, edges[ptr[j]:ptr[j+1]],
               dict(share=float(np.mean(both[j, valid]/union[j, valid])),
                    angle_fraction=float(arc[j].mean()),
                    d_nm=float(d[j].mean(dtype=float))))


def run_audit(seq, start, arm, original, sources, p0_rows):
    run = f"{PREFIX[seq]}{start}_{arm}"
    identity = dict(run=run, seq=seq, start=start, arm=arm, N=N, grid="std")
    if original:
        path, sha = sources[run]
        require(hashlib.sha256(path.read_bytes()).hexdigest() == sha, path)
        table = p0_rows[run]
    else:
        path = CACHE / f"{run}.npz"
        table = list(rows(CACHE / f"{run}.f.tsv"))
    require(len(table) == LENGTH, run)
    base = LENGTH if arm in ("A", "H") and not original else 0
    # One fixed start per 50 ns, plus terminal pair without a third frame.
    probes = {(i, lag) for lag in LAGS for i in [*range(0, LENGTH, 50), LENGTH-1-lag]}
    keep = {i+k*lag for i, lag in probes for k in (0, 1, 2) if i+k*lag < LENGTH}
    frames, series = {}, []
    for i, (t, edges, molecular) in enumerate(arrays(path, seq, original)):
        context = f"{path.name} row={i}"
        require(t == base+i+0.5, f"{context}: time={t}")
        metrics, endpoints = graph(edges)
        metrics["share"] = molecular["share"]
        verify(table[i], dict(identity, i=base+i, t_ns=t, **metrics), context)
        if not original and i in keep:
            frames[i] = endpoints
        metrics.update(molecular)
        series.append({k: metrics[k] for k in FIELDS})
    if not original:
        pending = {(i, lag) for lag in LAGS for i in range(LENGTH-lag)}
        for row in rows(CACHE / f"{run}.s.tsv"):
            i, lag = int(row["i"])-base, int(row["lag"])
            context = f"{run} i={i+base} lag={lag}"
            require((i, lag) in pending, context)
            pending.remove((i, lag))
            verify(row, dict(identity, triples=int(i+2*lag < LENGTH)), context)
            if (i, lag) in probes:
                verify(row, transitions(frames, i, lag), context)
        require(not pending, f"{run}: missing {len(pending)} steps")
    return series


def compare(data, arms, low, high):
    """Startwise time means, equal-weight averages and successive contrasts."""
    report = {}
    for key in FIELDS:
        levels = {}
        for arm in arms:
            values = [math.fsum(r[key] for r in data[s, arm][low:high]) / (high-low)
                      for s in STARTS]
            levels[arm] = dict(starts=values, mean=math.fsum(values)/len(STARTS))
        deltas = {}
        for a, b in zip(arms, arms[1:]):
            diffs = [y-x for x, y in zip(levels[a]["starts"], levels[b]["starts"])]
            signs = "".join("+" if v > 0 else "-" if v < 0 else "0" for v in diffs)
            deltas[b+"-"+a] = dict(starts=diffs, mean=math.fsum(diffs)/len(STARTS),
                                   signs=signs)
        report[key] = dict(levels=levels, deltas=deltas)
    return report


def main():
    old = {f"{p}{s}_{a}": [] for p in PREFIX.values()
           for s in STARTS for a in ("A", "H")}
    expected = set(old) | {f"WFD_r{s}_k{k}" for s in STARTS for k in (25, 5)}
    for suffix in (".npz", ".f.tsv", ".s.tsv"):
        found = {p.name[:-len(suffix)] for p in CACHE.glob("*"+suffix)}
        require(found == expected, f"{suffix} inventory mismatch: {found ^ expected}")
    for row in rows(P0 / "frames.tsv"):
        if row["grid"] == "std" and row["run"] in old:
            old[row["run"]].append(row)
    sources = {}
    for row in rows(P0 / "sources.tsv"):
        path = ROOT.parent.parent / row["source"]
        if path.suffix == ".npz" and path.stem in old:
            require(path.stem not in sources, path)
            sources[path.stem] = path, row["sha256"]
    require(sources.keys() == old.keys(), "missing P0 arrays")
    report = dict(
        scope="Unmatched frames. Fractions (not percentage points), degree, distance in nm.",
        order="starts 1/2/3. P1b: A=75, k25=25, k5=5, H=0. Differences are later minus earlier arm.",
        frames_new=len(expected)*LENGTH, frames_original=len(old)*LENGTH,
        new_steps_indexed=len(expected)*sum(LENGTH-lag for lag in LAGS),
        steps_recounted_per_lag=len(expected)*(LENGTH//50+1),
        step_lags_ns=LAGS, P1a={})
    for seq in PREFIX:
        arms = ("A", "H")
        before = {(s, a): run_audit(seq, s, a, True, sources, old)
                  for s in STARTS for a in arms}
        after = {(s, a): run_audit(seq, s, a, False, sources, old)
                 for s in STARTS for a in arms}
        report["P1a"][seq] = {
            "50-350": compare(before, arms, 50, 350),
            "500-700": compare(after, arms, 150, 350),
            "500-600": compare(after, arms, 150, 250),
            "600-700": compare(after, arms, 250, 350),
        }
        if seq == "WFD":
            for s in STARTS:
                for arm in ("k25", "k5"):
                    before[s, arm] = run_audit(seq, s, arm, False, sources, old)
            report["P1b"] = compare(before, ("A", "k25", "k5", "H"), 50, 350)
    payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
    target = ROOT / "sci" / "independent_check.json"
    target.parent.mkdir(exist_ok=True)
    target.write_text(payload, encoding="utf-8")
    print(f"PASS: {target}")


if __name__ == "__main__":
    main()
