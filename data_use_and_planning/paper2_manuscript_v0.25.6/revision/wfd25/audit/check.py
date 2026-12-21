"""Offline WFD audit; run with /opt/anaconda3/bin/python3 -B audit/check.py."""
import csv
import hashlib
import json
import sys
import time
from pathlib import Path

import MDAnalysis
import numpy as np
import scipy
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
N = 600
B = 12
SITES = np.array([0, 1, 1, 1, 1, 1, 0, 2, 2, 2, 0, 0])
NATIVE_TIMES = range(50500, 350000, 10000)
ALL_TIMES = range(500, 350000, 1000)
FIELDS = 'model start arm t_ps nW nF I U L_ar L_all'.split()


def largest(left, right):
    # Union by size; absent vertices are singleton components.
    parent = list(range(N))
    size = [1] * N
    for i, j in zip(left.tolist(), right.tolist()):
        while i != parent[i]:
            i = parent[i]
        while j != parent[j]:
            j = parent[j]
        if i != j:
            if size[i] < size[j]:
                i, j = j, i
            parent[j] = i
            size[i] += size[j]
    return max(size)


def measure(w, f, edges):
    # w and f are directed boolean adjacency matrices (row = focal peptide).
    both, either = w & f, w | f
    assert np.array_equal(either, either.T) and not np.any(either.diagonal())
    nw, nf, common, union = [np.count_nonzero(m, axis=1) for m in (w, f, both, either)]
    assert np.array_equal(nw + nf, union + common)
    left, right = np.nonzero(np.triu(either, 1))
    assert np.array_equal(np.bincount(np.r_[left, right], minlength=N), union)
    return nw.sum(), nf.sum(), common.sum(), union.sum(), largest(left, right), largest(*edges)


def full_graph(i, j, a, b):
    # In a bipartite contact set a matching of size 2 exists iff both
    # endpoints span >=2 distinct beads: a pair of contacts using two
    # left beads either works, or shares a right bead; then any other
    # right bead works with at least one of those two contacts.
    pairs, index = np.unique(i * N + j, return_inverse=True)
    index = index.reshape(-1)
    aa, bb = np.zeros((2, len(pairs)), dtype=np.uint16)
    np.bitwise_or.at(aa, index, 1 << a)
    np.bitwise_or.at(bb, index, 1 << b)
    keep = ((aa & (aa - 1)) != 0) & ((bb & (bb - 1)) != 0)
    return divmod(pairs[keep], N)


def from_xtc(path):
    seen = []
    with XTCFile(str(path)) as frames:
        for frame in frames:
            if frame.time not in NATIVE_TIMES:
                continue
            t = int(frame.time)
            seen.append(t)
            lengths = frame.box.diagonal().astype(float)
            assert np.array_equal(np.diag(lengths), frame.box) and lengths.min() > 1.2
            xyz = frame.x[:N * B].astype(float)
            assert xyz.shape == (N * B, 3) and np.isfinite(xyz).all()
            tree = cKDTree(xyz % lengths, boxsize=lengths)
            x, y = tree.query_pairs(0.600001, output_type='ndarray').T
            d = xyz[x] - xyz[y]
            d -= np.rint(d / lengths) * lengths
            keep = ((d*d).sum(axis=1) <= 0.36) & (x // B != y // B)
            i, a = divmod(x[keep], B)
            j, b = divmod(y[keep], B)
            assert np.all(i < j)
            edges = full_graph(i, j, a, b)
            w, f = np.zeros((2, N, N), dtype=bool)
            for k, graph in enumerate([w, f], 1):
                ij = (SITES[a] == k) & (SITES[b] != 0)
                ji = (SITES[b] == k) & (SITES[a] != 0)
                graph[i[ij], j[ij]] = True
                graph[j[ji], i[ji]] = True
            yield t, *measure(w, f, edges)
    assert seen == list(NATIVE_TIMES)


def from_npz(path):
    with np.load(path, allow_pickle=False) as raw:
        t, ptr, code, g, u, v = [raw[name] for name in 't ptr code g u v'.split()]
    assert np.array_equal(t*1000, list(ALL_TIMES))
    assert len(ptr) == len(t)+1 and ptr[0] == 0 and np.all(np.diff(ptr) >= 0)
    assert ptr[-1] == len(code) == len(g) == len(u) == len(v)
    assert np.all((g == 0) | (g == 2)) and max(u.max(), v.max()) <= 3
    assert np.array_equal(u == 0, v == 0) and np.all((g != 0) | (u != 0))
    for ps, lo, hi in zip(ALL_TIMES, ptr[:-1], ptr[1:]):
        block = slice(lo, hi)
        c = code[block]
        i, j = divmod(c, N)
        assert np.all(np.diff(c) > 0) and np.all((0 <= i) & (i < j))
        mask = np.zeros((N,N), dtype=np.uint8)
        mask[i,j], mask[j,i] = u[block], v[block]
        is_edge = g[block] == 2
        yield ps, *measure((mask & 1) > 0, (mask & 2) > 0, (i[is_edge], j[is_edge]))


def sha(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def main():
    assert __debug__
    audit = dict(executable=sys.executable, version=sys.version, numpy=np.__version__,
                 scipy=scipy.__version__, mda=MDAnalysis.__version__, script_sha256=sha(Path(__file__)),
                 inputs=[], assumptions="W=bit1 (indices 1..5), F=bit2 (7..9), 12 beads/peptide, 600 peptides; native nm float64, squared distance <=0.36; adapted g==2, code=i*600+j.")
    out = HERE / "check.tsv"
    with out.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for model in ["native", "adapted"]:
            for start in (1, 2, 3):
                for arm in ("A", "H"):
                    before = time.monotonic()
                    key = f"r{start}_{arm}"
                    if model == "native":
                        path = BASE / "paper2_P0P1_WFD_20261219/validation/grid" / f"{key}.xtc"
                        rows = list(from_xtc(path))
                    else:
                        path = BASE / "paper2_P0_connection_mechanism_20261218/early" / f"WFD_{key}.npz"
                        rows = list(from_npz(path))
                    for row in rows:
                        writer.writerow([model,start,arm,*row])
                    fh.flush()
                    audit["inputs"].append(dict(path=str(path), sha256=sha(path), rows=len(rows),
                                                seconds=round(time.monotonic()-before, 3)))
                    print(model, key, len(rows), flush=True)
    audit.update(status="passed internal assertions; no main output inspected", tsv_sha256=sha(out))
    (HERE / "run.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2)+"\n")


if __name__ == "__main__":
    main()
