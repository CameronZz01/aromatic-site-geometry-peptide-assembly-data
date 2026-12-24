"""Partners and clusters while the adapted-bead boxes are still weakly associated (exploratory).

Input: saved per-nanosecond contact records of WFD and KWW, aromatic term retained (A) or removed (H), 600 peptides, three packings.
  python early_state.py CONTACT_DIR OUT.tsv"""
import csv, sys
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
SRC, N = Path(sys.argv[1]), 600


def series(name):
    z = np.load(SRC / f"{name}.npz"); t, p, c, g, u, v = (z[k] for k in ("t", "ptr", "code", "g", "u", "v")); out = []
    for k in range(len(t)):
        s = slice(p[k], p[k + 1]); i, j = c[s] // N, c[s] % N; U, I = np.zeros(N), np.zeros(N); ar = u[s] > 0
        np.add.at(U, i[ar], 1); np.add.at(U, j[ar], 1); np.add.at(I, i[u[s] == 3], 1); np.add.at(I, j[v[s] == 3], 1)
        link = g[s] == 2; lab = connected_components(coo_matrix((np.ones(link.sum()), (i[link], j[link])), shape=(N, N)), directed=False)[1]
        deg = np.bincount(np.r_[i[link], j[link]], minlength=N)
        out.append((t[k], U.mean(), (U - I).mean(), 100 * (deg == 0).mean(), 100 * np.bincount(lab).max() / N))
    return np.array(out)


rows = []
for seq, pre in (("WFD", "WFD_r"), ("KWW", "KWW_slo")):
    a, h = (np.stack([series(f"{pre}{n}_{arm}") for n in (1, 2, 3)]) for arm in "AH")
    for k in range(a.shape[1]):
        rows.append(dict(sequence=seq, time_ns=a[0, k, 0], U_retained=a[:, k, 1].mean(), U_removed=h[:, k, 1].mean(), one_site_retained=a[:, k, 2].mean(), one_site_removed=h[:, k, 2].mean(),
                         isolated_pct_retained=a[:, k, 3].mean(), isolated_pct_removed=h[:, k, 3].mean(), largest_pct_retained=a[:, k, 4].mean(), largest_pct_removed=h[:, k, 4].mean(),
                         **{f"change_largest_start{n + 1}": h[n, k, 4] - a[n, k, 4] for n in range(3)}, **{f"change_one_site_start{n + 1}": h[n, k, 2] - a[n, k, 2] for n in range(3)}))
with open(sys.argv[2], "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
