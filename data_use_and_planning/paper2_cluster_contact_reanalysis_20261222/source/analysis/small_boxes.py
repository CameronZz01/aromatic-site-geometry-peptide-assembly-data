"""The same measures in the 32- and 200-peptide boxes that also remove orientation terms. Reads only; writes two TSVs.

  python small_boxes.py XTC_DIR RUNS.tsv OUT_runs.tsv OUT_directions.tsv [cutoff_nm]

XTC_DIR holds SET@RUN_ID.xtc, one public 1 ns trajectory each (Zenodo 10.5281/zenodo.25194114); every SHA-256 is checked
against RUNS.tsv. Definitions as in recount_partners.py. Windows: 50.5-349.5 ns, as in the larger boxes, and 300.5-599.5 ns."""
import csv, hashlib, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
SITE = {"WFD": [-1, 0, 0, 0, 0, 0, -1, 1, 1, 1, -1, -1], "WDF": [-1, 0, 0, 0, 0, 0, -1, -1, -1, 1, 1, 1],
        "KWW": [-1, -1, -1, -1, 0, 0, 0, 0, 0, -1, 1, 1, 1, 1, 1], "WKW": [-1, 0, 0, 0, 0, 0, -1, -1, -1, -1, 1, 1, 1, 1, 1],
        "KFF": [-1, -1, -1, -1, 0, 0, 0, -1, 1, 1, 1], "FFK": [-1, 0, 0, 0, -1, 1, 1, 1, -1, -1, -1]}
WINDOWS = {"50.5-349.5": (50.25, 349.75), "300.5-599.5": (300.25, 599.75)}
KEYS = ("linked", "O", "U", "one", "degree", "closure", "G"); R = float(sys.argv[5]) if len(sys.argv) > 5 else 0.60


def frame(xyz, box, site, n):
    nb = len(site); w = np.mod(np.asarray(xyz, float), box); w[w >= box] = 0.0
    p = cKDTree(w, boxsize=box).query_pairs(R, output_type="ndarray"); a, b = p[:, 0], p[:, 1]; k = a // nb != b // nb; a, b = a[k], b[k]
    s = a > b; a, b = np.where(s, b, a), np.where(s, a, b); pa, pb = a // nb, b // nb
    sa, sb = site[a % nb], site[b % nb]; ar = (sa >= 0) & (sb >= 0)
    q = np.unique((np.r_[pa[ar], pb[ar]] * n + np.r_[pb[ar], pa[ar]]) * 2 + np.r_[sa[ar], sb[ar]]); pair, c = np.unique(q // 2, return_counts=True)
    U = np.bincount(pair // n, minlength=n); I = np.bincount(pair[c == 2] // n, minlength=n); has = U > 0
    code = pa * n + pb; ua, ca = np.unique(np.unique(code * nb + a % nb) // nb, return_counts=True); _, cb = np.unique(np.unique(code * nb + b % nb) // nb, return_counts=True)
    e = ua[(ca >= 2) & (cb >= 2)]; u, v = e // n, e % n; A = csr_matrix((np.ones(2 * len(u)), (np.r_[u, v], np.r_[v, u])), shape=(n, n))
    deg = np.asarray(A.sum(1)).ravel(); big = np.bincount(connected_components(A, directed=False)[1]).max(); t = (deg * (deg - 1)).sum()
    return 100 * (deg > 0).mean(), 100 * (I[has] / U[has]).mean() if has.any() else np.nan, U.mean(), (U - I).mean(), deg.mean(), 100 * (A @ A).multiply(A).sum() / t if t else np.nan, 100 * big / n


def one(job):
    path, sha = job; path = Path(path); assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, path.name
    kind, run = path.stem.split("@")
    if kind == "N200":
        _, seq, t, p, pack = run.split("__"); arm = {("TA", "PA"): "A", ("TOFF", "POFF"): "OFF", ("TA", "POFF"): "neighbours", ("TOFF", "PA"): "target"}[t, p]; label, n = "200 peptides", 200
    else:
        arm, seq, pack = run.split("_"); arm = arm[3:]; n = 32; label = "32 peptides, 300 mM" if "HIGH" in kind else "32 peptides, 147 mM"
    site = np.array(SITE[seq]); acc = {k: [] for k in WINDOWS}; edge = []
    with XTCFile(str(path)) as x:
        for f in x:
            t = f.time / 1000; hit = [k for k, (lo, hi) in WINDOWS.items() if lo < t < hi and abs(t % 1 - 0.5) < 1e-3]
            if not hit: continue
            assert len(f.x) == n * len(site); m = frame(f.x, np.diag(f.box).astype(float), site, n); edge.append(f.box[0][0])
            for k in hit: acc[k].append(m)
    assert all(len(v) == 300 for v in acc.values()), (run, {k: len(v) for k, v in acc.items()})
    return [dict(boxes=label, sequence=seq, arm=arm, packing=pack, window_ns=k, box_nm=np.mean(edge), **dict(zip(KEYS, np.nanmean(v, 0)))) for k, v in acc.items()]


if __name__ == "__main__":
    runs = {(r["path_in_archive"].split("/")[1] if r["group"] == "cg_pure_tripeptide_boxes" else "N200", r["run_id"]): r["main_trajectory_sha256"] for r in csv.DictReader(open(sys.argv[2], encoding="utf-8"), delimiter="\t")}
    jobs = [(str(p), runs[tuple(p.stem.split("@"))]) for p in sorted(Path(sys.argv[1]).glob("*.xtc"))]
    with Pool(7) as pool: rows = [r for v in pool.imap_unordered(one, jobs, chunksize=1) for r in v]
    rows.sort(key=lambda r: tuple(str(r[k]) for k in ("boxes", "sequence", "window_ns", "arm", "packing")))
    with open(sys.argv[3], "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    look = {tuple(r[k] for k in ("boxes", "sequence", "arm", "packing", "window_ns")): r for r in rows}; out = []
    for b, q, w in sorted({(r["boxes"], r["sequence"], r["window_ns"]) for r in rows}):
        packs = sorted({r["packing"] for r in rows if (r["boxes"], r["sequence"]) == (b, q)})
        for m in KEYS:
            a, z = (np.array([look[b, q, arm, p, w][m] for p in packs]) for arm in ("A", "OFF")); d = z - a
            out.append(dict(boxes=b, sequence=q, window_ns=w, measure=m, before=a.mean(), after=z.mean(), change=d.mean(), packings=len(d), up=int((d > 0).sum()), down=int((d < 0).sum()), direction="up" if (d > 0).all() else "down" if (d < 0).all() else "mixed", values=";".join(f"{v:.6g}" for v in d)))
    with open(sys.argv[4], "w", newline="") as f:
        w = csv.DictWriter(f, out[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
    print(len(jobs), "runs, SHA-256 checked")
    for b, q, w in dict.fromkeys((r["boxes"], r["sequence"], r["window_ns"]) for r in out):
        print(f"{b:20s} {q} {w:12s}", "  ".join(f"{r['measure']} {r['before']:.2f}->{r['after']:.2f} ({r['direction']})" for r in out if (r["boxes"], r["sequence"], r["window_ns"]) == (b, q, w)))
