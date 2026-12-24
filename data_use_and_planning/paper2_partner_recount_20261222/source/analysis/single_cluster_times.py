"""When does a box become a single cluster? Every adapted single-sequence tripeptide box of 200 or more peptides. Reads only.

  python single_cluster_times.py SMALL_DIR LARGE_DIR FRAMES.tsv OUT_frames.tsv OUT_times.tsv OUT_pairs.tsv

SMALL_DIR as for small_boxes.py (200 peptides, 600 ns); LARGE_DIR holds RUN__E1_peptide_1ns_grid.xtc for the 600- and
1,200-peptide boxes (350 ns); FRAMES.tsv is the paper's tables/p1/frames.tsv (WFD and KWW with the aromatic term retained or
removed, 700 ns), which replaces the 350 ns trajectories of the same runs.
Single cluster: the largest cluster holds at least `share` % of the peptides in `keep` successive 1 ns frames; the time is the
first of them. The paper-facing definition is 95% and 20 frames; the other combinations test how much that choice matters.
A pair is compared over the time both boxes were simulated. It is open if neither box had become a single cluster by then."""
import csv, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.argv, args = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, str(Path(__file__).parent))
from small_boxes import SITE, XTCFile, frame
SITE = {**SITE, "FKF": [-1, 0, 0, 0, -1, -1, -1, -1, 1, 1, 1]}
SMALL = {("TA", "PA"): "unmodified", ("TOFF", "PA"): "both terms, one peptide", ("TA", "POFF"): "both terms, the other 199", ("TOFF", "POFF"): "both terms"}
LARGE = dict(A="unmodified", H="aromatic term", HPRIME="other term", OFF="both terms", k25="25", k5="5", F25="25 at 0.95 nm", F5="5 at 0.95 nm", N25="25 at 0.80 nm", N5="5 at 0.80 nm")
PAIRS = [("unmodified", x) for x in ("aromatic term", "both terms", "other term", "both terms, one peptide", "both terms, the other 199", "25", "5")] + [("25", "5"), ("25 at 0.95 nm", "5 at 0.95 nm"), ("25 at 0.80 nm", "5 at 0.80 nm"), ("25 at 0.95 nm", "25 at 0.80 nm"), ("5 at 0.95 nm", "5 at 0.80 nm")]


def one(path):
    name = Path(path).stem; out = []
    if name.startswith("N200@"):
        _, seq, t, p, pack = name.split("@")[1].split("__"); n, frames, change = 200, 600, SMALL[t, p]
    else:
        seq, pack, arm = name.split("__")[0].split("_"); n, frames, change, pack = 1200 if seq in ("KFF", "FFK", "FKF") else 600, 350, LARGE[arm], pack[-1]
    site = np.array(SITE[seq])
    with XTCFile(path) as x:
        for f in x:
            if abs(f.time / 1000 % 1 - 0.5) < 1e-3: assert len(f.x) == n * len(site); out.append((round(f.time / 1000, 1), frame(f.x, np.diag(f.box).astype(float), site, n)[-1]))
    assert len(out) == frames, path
    return (n, seq, change, pack), np.array(out)


def start(series, share, keep, until):
    s = series[series[:, 0] <= until + 1e-6]; ok = s[:, 1] >= share - 1e-9; run = np.convolve(ok, np.ones(keep, int), "valid") == keep
    return s[np.flatnonzero(run)[0], 0] if run.any() else np.nan


def verdict(a, z):
    return "open" if np.isnan(a) and np.isnan(z) else "later" if np.isnan(z) or z > a else "earlier" if np.isnan(a) or z < a else "same"


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    paths = [str(p) for p in sorted(Path(args[0]).glob("N200@*.xtc")) + sorted(Path(args[1]).glob("*__E1_peptide_1ns_grid.xtc"))]
    with Pool(7) as pool: S = dict(pool.map(one, paths, chunksize=1))
    big = {}
    for r in csv.DictReader(open(args[2]), delimiter="\t"):
        if r["k"] in ("75", "0"): big.setdefault((600, r["seq"], {"75": "unmodified", "0": "aromatic term"}[r["k"]], r["start"]), []).append((float(r["t_ns"]), 100 * float(r["lcc"])))
    for k, v in big.items():
        v = np.array(sorted(v)); assert len(v) == 700
        if k in S: assert np.allclose(v[:350], S[k], atol=1e-6), k          # table and trajectory agree on the shared 350 ns
        S[k] = v
    write(args[3], [dict(peptides=k[0], sequence=k[1], change=k[2], packing=k[3], time_ns=t, largest_cluster_pct=f"{g:.4f}") for k, v in sorted(S.items()) for t, g in v])
    D = [(95, 20)] + [(s, n) for s in (90, 95, 99) for n in (10, 20, 50) if (s, n) != (95, 20)]
    write(args[4], [dict(peptides=k[0], sequence=k[1], change=k[2], packing=k[3], last_frame_ns=v[-1, 0], **{f"from_ns_{s}pct_{n}frames": start(v, s, n, v[-1, 0]) for s, n in D}) for k, v in sorted(S.items())])
    rows = []
    for a, z in PAIRS:
        for n, q, c, p in sorted(S):
            if c == a and (n, q, z, p) in S:
                x, y = S[n, q, a, p], S[n, q, z, p]; end = min(x[-1, 0], y[-1, 0])
                rows.append(dict(peptides=n, sequence=q, before=a, after=z, packing=p, compared_to_ns=end, before_ns=start(x, 95, 20, end), after_ns=start(y, 95, 20, end), **{f"after_is_{s}pct_{m}frames": verdict(start(x, s, m, end), start(y, s, m, end)) for s, m in D}))
    write(args[5], rows)
    for r in dict.fromkeys((r["before"], r["after"], r["peptides"], r["sequence"]) for r in rows):
        m = [x for x in rows if (x["before"], x["after"], x["peptides"], x["sequence"]) == r]
        print(f"{r[0]:14s} -> {r[1]:26s} {r[2]:5d} {r[3]}  to {m[0]['compared_to_ns']:.1f}", " ".join(f"{x['before_ns']:.1f}/{x['after_ns']:.1f}:{x['after_is_95pct_20frames']}" for x in m))
