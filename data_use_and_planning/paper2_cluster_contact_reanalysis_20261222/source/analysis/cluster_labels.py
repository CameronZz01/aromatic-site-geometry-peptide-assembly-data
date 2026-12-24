"""Cluster membership and direct links for every 1 ns frame, saved once so that later analyses need no trajectories.

  python cluster_labels.py SMALL_DIR LARGE_DIR OUT_DIR      directories as for single_cluster_times.py; reads only
  python cluster_labels.py --files OUT_DIR NAME=TRAJ.xtc ...  600 WFD peptides with original beads (peptides first in the file)
Direct link = two bead pairs within 0.60 nm with no bead in common; cluster = connected component of direct links."""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
NB = dict(WFD=12, WDF=12, KWW=15, WKW=15, KFF=11, FFK=11, FKF=11)


def links(xyz, box, nb, n, r=0.60):
    w = np.mod(np.asarray(xyz[:n * nb], float), box); w[w >= box] = 0.0
    p = cKDTree(w, boxsize=box).query_pairs(r, output_type="ndarray"); a, b = p[:, 0], p[:, 1]; k = a // nb != b // nb; a, b = a[k], b[k]
    s = a > b; a, b = np.where(s, b, a), np.where(s, a, b); code = (a // nb) * n + b // nb
    ua, ca = np.unique(np.unique(code * nb + a % nb) // nb, return_counts=True); _, cb = np.unique(np.unique(code * nb + b % nb) // nb, return_counts=True)
    e = ua[(ca >= 2) & (cb >= 2)]; return e // n, e % n


def one(job):
    path, out = job[:2]; name = Path(path).stem
    if len(job) == 3: name, seq, n, frames = job[2], "WFD", 600, 350
    elif name.startswith("N200@"): seq, n, frames = name.split("__")[1], 200, 600
    else: seq = name.split("_")[0]; n, frames = 1200 if seq in ("KFF", "FFK", "FKF") else 600, 350
    L, E, T = [], [], []
    with XTCFile(path) as x:
        for f in x:
            if abs(f.time / 1000 % 1 - 0.5) < 1e-3:
                u, v = links(f.x, np.diag(f.box).astype(float), NB[seq], n); assert len(f.x) == n * NB[seq] or len(job) == 3
                L.append(connected_components(coo_matrix((np.ones(len(u)), (u, v)), shape=(n, n)), directed=False)[1].astype(np.int16)); E.append(np.c_[u, v].astype(np.int16)); T.append(round(f.time / 1000, 1))
    assert len(L) == frames, (path, len(L))
    np.savez_compressed(Path(out) / f"{name.split('__E1')[0]}.npz", time=np.array(T), label=np.array(L), edge=np.concatenate(E), offset=np.cumsum([0] + [len(e) for e in E])); return name


if __name__ == "__main__":
    if sys.argv[1] == "--files": out = sys.argv[2]; jobs = [(a.split("=", 1)[1], out, a.split("=", 1)[0]) for a in sys.argv[3:]]
    else:
        small, large, out = sys.argv[1:4]
        jobs = [(str(p), out) for p in sorted(Path(large).glob("*__E1_peptide_1ns_grid.xtc")) + sorted(Path(small).glob("N200@*.xtc")) if not (Path(out) / f"{p.stem.split('__E1')[0]}.npz").exists()]
    with Pool(7) as pool:
        for i, n in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1): pass
    print(len(jobs), "trajectories")
