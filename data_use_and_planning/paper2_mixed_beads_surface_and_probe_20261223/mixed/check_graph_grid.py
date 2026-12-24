"""Independent fixed-frame graph audit. Offline, diagnostic only.

python3 -B check_graph_grid.py raw/Final01.json
"""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, product
import math
from pathlib import Path

import grid_read as grid
from grid_read import np, rd, require


SAMPLES = (50, 200, 349)  # zero-based offsets on the 0.5, 1.5, ..., 349.5 ns grid
CUTOFF = .60
N = 600
NB = 12


def bead_pairs(x, box):
    """Periodic cell list, with independent minimum-image distance checks."""
    ncell = np.floor(box / CUTOFF).astype(int)
    require(np.all(ncell >= 3), "insufficient cells for half-neighborhood traversal")
    nx, ny, nz = ncell.tolist()
    bins = defaultdict(list)
    # Cell widths are at least the cutoff. No tree or trajectory rewrapping
    # is used to compute distances; only the cell numbers are made periodic.
    cells = np.floor(x / (box / ncell)).astype(int) % ncell
    for atom, cell in enumerate(cells.tolist()):
        bins[tuple(cell)].append(atom)
    offsets = [s for s in product((-1, 0, 1), repeat=3) if s > (0, 0, 0)]
    candidates = []
    for (a, b, c), atoms in bins.items():
        candidates.extend(combinations(atoms, 2))
        for da, db, dc in offsets:
            other = bins.get(((a + da) % nx, (b + db) % ny, (c + dc) % nz))
            if other:
                candidates.extend(product(atoms, other))
    pairs = np.asarray(candidates, dtype=int).reshape(-1, 2)
    delta = x[pairs[:, 0]] - x[pairs[:, 1]]
    delta -= box * np.rint(delta / box)
    keep = (delta ** 2).sum(axis=1) <= CUTOFF ** 2
    return np.sort(pairs[keep], axis=1)


def largest(edges):
    parent = list(range(N))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in edges:
        parent[root(i)] = root(j)
    return max(Counter(root(i) for i in range(N)).values())


def independent(uv):
    by_pair = defaultdict(list)
    w, f = [set() for _ in range(N)], [set() for _ in range(N)]
    sites = {**dict.fromkeys(range(2, 7), w), **dict.fromkeys(range(8, 11), f)}
    for a, b in uv.tolist():
        i, j = a // NB, b // NB
        if i == j:
            continue
        by_pair[i, j].append((a, b))
        left, right = a % NB + 1, b % NB + 1
        if left in sites and right in sites:
            sites[left][i].add(j)
            sites[right][j].add(i)
    edges = {pair for pair, contacts in by_pair.items()
             if any(a != c and b != d for (a, b), (c, d) in combinations(contacts, 2))}
    U = I = one = 0
    ratios = []
    for a, b in zip(w, f):
        U += len(a | b)
        I += len(a & b)
        one += len(a ^ b)
        if a or b:
            ratios.append(len(a & b) / len(a | b))
    O = math.fsum(ratios) / len(ratios) if ratios else math.nan
    return edges, largest(edges), U, I, one, O


def check_frame(fr, sample, arm):
    tag = (arm, sample + .5)
    require(fr.step == sample * 50000 + 25000 and
            abs(fr.time - (sample + .5) * 1000) < 1e-3, (tag, "time grid"))
    box = np.diag(fr.box).astype(float)
    xyz = fr.x[:N * NB].astype(float)
    uv = bead_pairs(xyz, box)
    edges, G_count, U, I, one, O = independent(uv)

    # Production comparisons. Compare integer counts before dividing by 600.
    i, j = rd.links(xyz, box, NB, N, CUTOFF)
    require(len(i) == len(edges) and set(zip(i, j)) == edges, (tag, "direct edges"))
    mat = rd.coo_matrix((np.ones(len(i)), (i, j)), shape=(N, N))
    labels = rd.connected_components(mat, directed=False)[1]
    require(G_count == np.bincount(labels).max(), (tag, "G"))
    w = np.mod(xyz, box)
    w[w >= box] = 0
    ref = rd.cKDTree(w, boxsize=box).query_pairs(CUTOFF, output_type="ndarray")
    def ids(p):
        return np.sort(p[:, 0] * (N * NB) + p[:, 1])
    require(np.array_equal(ids(uv), ids(ref)), (tag, "bead contacts"))
    u, shared, _, _, ratio = rd.exposure(ref)
    require((U, I, one) == (u, shared, u - shared), (tag, "U/I/single-site"))
    require(math.isclose(O, ratio, rel_tol=0, abs_tol=1e-14) or
            (math.isnan(O) and math.isnan(ratio)), (tag, "O"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    files = grid.preflight(args.snapshot)
    checked = 0
    for arm in grid.names:
        with rd.XTCFile(str(grid.GRID / (arm + ".xtc"))) as x:
            for sample in SAMPLES:
                x.seek(sample)
                check_frame(x.read(), sample, arm)
                checked += 1
    require(checked == 36, "sampling coverage")
    for p, digest in files.items():
        require(not p.is_symlink() and grid.sha(p) == digest, (p, "changed during audit"))
    print("PASS 12 arms x 3 frames (50.5/200.5/349.5 ns): 36/36 at 0.60 nm;"
          " exact bead pairs, peptide edges, G counts, U, I and single-site counts;"
          " O absolute tolerance 1e-14. Diagnostic only.")


if __name__ == "__main__":
    main()
