"""Fill the adapted-bead rows of SI Table S82 (WFD, 600 peptides, 50.5-349.5 ns) and reproduce the published rows.

  python table_S82.py ADAPTED_DIR ORIGINAL_DIR OUT.tsv     directories hold WFD_r{1,2,3}_{A,H}__E1_peptide_1ns_grid.xtc"""
import csv, sys
from multiprocessing import Pool
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
SITE = np.array([-1, 0, 0, 0, 0, 0, -1, 1, 1, 1, -1, -1]); NB, N = 12, 600
KEYS = ("N_W", "N_F", "I", "U", "G_ar", "G")
PUBLISHED = {("original", 0.55): (1.613, 1.434, 0.966, 2.081, 8.51, 10.68), ("original", 0.60): (1.750, 1.562, 1.108, 2.203, 8.48, 11.35),
             ("original", 0.65): (1.932, 1.734, 1.298, 2.368, 8.50, 11.93), ("adapted", 0.60): (0.040, -0.238, 1.283, -1.481, -40.79, -39.36)}


def largest(i, j):
    return 100 * np.bincount(connected_components(coo_matrix((np.ones(len(i)), (i, j)), shape=(N, N)), directed=False)[1]).max() / N


def one(job):
    path, cut = job; acc = []
    with XTCFile(path) as x:
        for f in x:
            t = f.time / 1000
            if not 50.25 < t < 349.75 or abs(t % 1 - 0.5) > 1e-3:
                continue
            box = np.diag(f.box).astype(float); w = np.mod(np.asarray(f.x[:N * NB], float), box); w[w >= box] = 0
            p = cKDTree(w, boxsize=box).query_pairs(cut, output_type="ndarray"); a, b = p[:, 0], p[:, 1]; k = a // NB != b // NB; a, b = a[k], b[k]
            s = a > b; a, b = np.where(s, b, a), np.where(s, a, b); pa, pb = a // NB, b // NB
            ar = (SITE[a % NB] >= 0) & (SITE[b % NB] >= 0)
            q = np.unique(np.r_[(pa[ar] * N + pb[ar]) * 2 + SITE[a[ar] % NB], (pb[ar] * N + pa[ar]) * 2 + SITE[b[ar] % NB]])   # focal, partner, focal site
            pair, c = np.unique(q // 2, return_counts=True); e = np.unique(pa[ar] * N + pb[ar])
            code = pa * N + pb; ua, ca = np.unique(np.unique(code * NB + a % NB) // NB, return_counts=True); ub, cb = np.unique(np.unique(code * NB + b % NB) // NB, return_counts=True)
            link = ua[(ca >= 2) & (cb >= 2)]
            acc.append(((q % 2 == 0).sum() / N, (q % 2 == 1).sum() / N, (c == 2).sum() / N, len(pair) / N, largest(e // N, e % N), largest(link // N, link % N)))
    assert len(acc) == 300; return np.mean(acc, 0)


if __name__ == "__main__":
    src = dict(adapted=sys.argv[1], original=sys.argv[2]); jobs = [(m, c, s, a) for m in ("original", "adapted") for c in (0.55, 0.60, 0.65) for s in (1, 2, 3) for a in "AH"]
    with Pool(7) as pool:
        val = dict(zip(jobs, pool.map(one, [(f"{src[m]}/WFD_r{s}_{a}__E1_peptide_1ns_grid.xtc", c) for m, c, s, a in jobs], chunksize=1)))
    rows = []
    for m in ("original", "adapted"):
        for c in (0.55, 0.60, 0.65):
            d = np.array([val[m, c, s, "H"] - val[m, c, s, "A"] for s in (1, 2, 3)]); pub = PUBLISHED.get((m, c))
            if pub:
                np.testing.assert_allclose(d.mean(0)[:4], pub[:4], atol=5.1e-4); np.testing.assert_allclose(d.mean(0)[4:], pub[4:], atol=5.1e-3)
            rows.append(dict(beads=m, cutoff_nm=c, published=bool(pub), **{k: v for k, v in zip(KEYS, d.mean(0))}, **{f"{k}_packings": ";".join(f"{v:+.4f}" for v in d[:, i]) for i, k in enumerate(KEYS)}))
            print(m, c, "reproduced" if pub else "filled    ", "  ".join(f"{k} {v:+.3f}" for k, v in zip(KEYS, d.mean(0))), " G by packing", d[:, 5].round(2), "G_ar", d[:, 4].round(2))
    with open(sys.argv[3], "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
