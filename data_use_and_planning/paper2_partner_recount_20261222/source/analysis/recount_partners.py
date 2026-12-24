"""Exact partner counts for every tripeptide in the public 1 ns trajectories. Reads only; writes one TSV.
Definitions follow the Experimental Section: aromatic contact = any pair of aromatic side-chain beads <= 0.60 nm;
direct link = two bead pairs <= 0.60 nm with no bead in common; window 50.5-349.5 ns, 300 frames."""
import csv, hashlib, json, sys
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
ROOT, OUT = Path(sys.argv[1]), Path(sys.argv[2])
R = float(sys.argv[3]) if len(sys.argv) > 3 else 0.60      # contact cutoff, nm; both contact criteria use it
SITE = {"FFK": [-1, 0, 0, 0, -1, 1, 1, 1, -1, -1, -1], "KFF": [-1, -1, -1, -1, 0, 0, 0, -1, 1, 1, 1], "FKF": [-1, 0, 0, 0, -1, -1, -1, -1, 1, 1, 1],
        "WFD": [-1, 0, 0, 0, 0, 0, -1, 1, 1, 1, -1, -1], "WDF": [-1, 0, 0, 0, 0, 0, -1, -1, -1, 1, 1, 1],
        "KWW": [-1, -1, -1, -1, 0, 0, 0, 0, 0, -1, 1, 1, 1, 1, 1], "WKW": [-1, 0, 0, 0, 0, 0, -1, -1, -1, -1, 1, 1, 1, 1, 1]}


def one(path):
    # accepts RUN/E1_peptide_1ns_grid.xtc or RUN__E1_peptide_1ns_grid.xtc with E_meta.json beside it
    flat = "__" in path.name; run = path.name.split("__")[0] if flat else path.parent.name
    seq, start, arm = run.split("_"); start = int(start[-1])
    meta = json.loads((path.with_name(run + "__E_meta.json") if flat else path.with_name("E_meta.json")).read_text())
    want = meta["outputs"]["E1_peptide_1ns_grid.xtc"]["sha256"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == want, run
    site = np.array(SITE[seq]); nb = len(site); acc = []
    with XTCFile(str(path)) as x:
        for f in x:
            t = f.time / 1000
            if not 50.25 < t < 349.75 or abs(t % 1 - 0.5) > 1e-3:
                continue
            xyz = np.asarray(f.x, float); box = np.diag(f.box).astype(float); n = len(xyz) // nb
            assert n in (600, 1200) and n * nb == len(xyz) and np.allclose(f.box, np.diag(box), atol=1e-5)
            w = np.mod(xyz, box); w[w >= box] = 0.0
            p = cKDTree(w, boxsize=box).query_pairs(R, output_type="ndarray")
            a, b = p[:, 0], p[:, 1]; pa, pb = a // nb, b // nb; keep = pa != pb
            a, b, pa, pb = a[keep], b[keep], pa[keep], pb[keep]
            swap = pa > pb; a, b = np.where(swap, b, a), np.where(swap, a, b); pa, pb = np.minimum(pa, pb), np.maximum(pa, pb)
            # aromatic partners, per focal peptide and site
            sa, sb = site[a % nb], site[b % nb]; ar = (sa >= 0) & (sb >= 0)
            focal = np.concatenate([pa[ar], pb[ar]]); other = np.concatenate([pb[ar], pa[ar]]); s = np.concatenate([sa[ar], sb[ar]])
            key = np.unique((focal * n + other) * 2 + s); pair, cnt = np.unique(key // 2, return_counts=True)
            U = np.bincount(pair // n, minlength=n); I = np.bincount(pair[cnt == 2] // n, minlength=n)
            has = U > 0; O = (I[has] / U[has]).mean()
            # direct links: not all bead pairs share a bead
            code = pa * n + pb
            da = np.unique(code * nb + a % nb) // nb; db = np.unique(code * nb + b % nb) // nb
            ua, ca = np.unique(da, return_counts=True); ub, cb = np.unique(db, return_counts=True); assert (ua == ub).all()
            link = ua[(ca >= 2) & (cb >= 2)]; u, v = link // n, link % n
            A = csr_matrix((np.ones(2 * len(u)), (np.r_[u, v], np.r_[v, u])), shape=(n, n))
            deg = np.asarray(A.sum(1)).ravel(); size = np.sort(np.bincount(connected_components(A, directed=False)[1]))[::-1]
            tri = (A @ A).multiply(A).sum(); clo = tri / (deg * (deg - 1)).sum()
            acc.append((O, U.mean(), I.mean(), size[0] / n, deg.mean(), clo, (deg == 0).mean(), (size[1] if len(size) > 1 else 0) / n, (U == 0).mean()))
    assert len(acc) == 300, (run, len(acc))
    return dict(seq=seq, start=start, arm=arm, **dict(zip(("O", "U", "I", "G", "degree", "closure", "isolated", "second", "no_aromatic"), np.mean(acc, 0))))


if __name__ == "__main__":
    files = sorted(ROOT.rglob("*E1_peptide_1ns_grid.xtc"))
    with Pool(7) as pool:
        rows = pool.map(one, files, chunksize=1)
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r["seq"], r["start"], r["arm"], " ".join(f"{k}={r[k]:.6f}" for k in list(r)[3:]))
