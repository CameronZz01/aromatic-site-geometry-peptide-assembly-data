"""Verify WFD site counts and reproduce them from XTC files. No file writes."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
N = 600
NFRAMES = 300
TOTAL = N * NFRAMES
TARGETS = {"free": "none", "F": "0.95", "N": "0.80"}
SUMS = ("angle_count", "W_count", "F_count", "I_count", "U_count", "G_count")


def read(file):
    with file.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def summarize(rows):
    """Validate 30 records and print differences of matched packing means."""
    indexed = {}
    for row in rows:
        group, i, k = row["condition"], int(row["packing"]), int(row["k"])
        check(row["target_nm"] == TARGETS[group], "target label")
        expect = f"WFD_r{i}_k{k}" if group == "free" else f"s{i}_k{k}_{group}"
        check(row["run_id"] == expect, "run identifier")
        check((int(row["n_peptides"]), int(row["n_frames"])) == (N, NFRAMES), expect)
        angle, w, f, inter, union, g = (int(row[n]) for n in SUMS)
        check(w + f == inter + union and 0 <= inter <= min(w, f), expect)
        check(0 <= angle <= TOTAL and NFRAMES <= g <= TOTAL and 0 < float(row["d_nm"]) < 3, expect)
        for key, numerator in zip(("W", "F", "L", "I", "U", "angle_pct", "G_pct"),
                                  (w, f, w+f, inter, union, 100*angle, 100*g)):
            check(float(row[key]) == numerator / TOTAL, (expect, key))
        indexed[group, i, k] = row
    check(len(indexed) == len(rows) == 30, "Expected 30 distinct runs")
    print("condition\tmetric\tk25\tk5\tpaired_delta\tn_positive\tn_pairs")
    for group in TARGETS:
        n = 3 if group == "free" else 6
        for key in ("d_nm", "angle_pct", "W", "F", "L", "I", "U", "G_pct"):
            x, y = [[float(indexed[group, i, k][key]) for i in range(1, n+1)] for k in (25, 5)]
            d = [b-a for a, b in zip(x, y)]
            print(group, key, mean(x), mean(y), mean(d), sum(q > 0 for q in d), n, sep="\t")


def frame(coords, box, free):
    """Orthorhombic minimum image; input in nm, sorted by peptide then production bead."""
    import numpy as np
    from scipy.spatial import cKDTree
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    b = np.diag(box).astype(float)
    check(np.allclose(box, np.diag(b)) and min(b) > 10, "Unsupported box")
    per = np.asarray(coords[:N*12], dtype=float).reshape(N, 12, 3)

    def mic(dr):
        return dr - b*np.rint(dr/b)

    def center(ring):
        origin = ring[:, :1]
        return (origin + mic(ring-origin)).mean(axis=1)

    d = np.linalg.norm(mic(center(per[:, 7:10])-center(per[:, 1:6])), axis=1)
    ab, bc, cd = [mic(per[:, j]-per[:, i]) for i, j in ((1, 0), (0, 6), (6, 7))]
    normal1, normal2 = np.cross(ab, bc), np.cross(bc, cd)
    sin = (np.cross(normal1, normal2)*bc).sum(1) / np.linalg.norm(bc, axis=1)
    cos = (normal1*normal2).sum(1)
    phi = np.degrees(np.arctan2(sin, cos))
    if free:   # These runs used the earlier single-precision geometry cache.
        d = d.astype("f4").astype(float)
        phi = phi.astype("f4").astype(float)
    angle = (np.abs((phi+167.7+180) % 360-180) <= 30).sum()

    # Each Trp or Phe site counts every neighboring peptide at most once.
    sites = per[:, [1, 2, 3, 4, 5, 7, 8, 9]].reshape(-1, 3) % b

    def interpeptide_pairs(positions, beads):
        u, v = cKDTree(positions, boxsize=b).query_pairs(0.6000000001, output_type="ndarray").T
        dr = mic(positions[u]-positions[v])
        keep = (u//beads != v//beads) & ((dr**2).sum(1) <= 0.36)
        return u[keep], v[keep]

    u, v = interpeptide_pairs(sites, 8)
    a, z = np.r_[u, v], np.r_[v, u]
    codes = np.unique((a//8*N + z//8)*2 + (a%8 >= 5))
    w, f = np.bincount(codes%2, minlength=2)
    partners, nsites = np.unique(codes//2, return_counts=True)
    union = np.bincount(partners//N, minlength=N)
    inter = np.bincount(partners[nsites == 2]//N, minlength=N)
    check(w+f == union.sum()+inter.sum(), "Site-list identity failed")

    # The cluster graph uses all 12 beads, not only the eight aromatic beads.
    u, v = interpeptide_pairs(per.reshape(-1, 3) % b, 12)
    pairs = u//12*N + v//12
    codes, first = np.unique(pairs, return_index=True)
    # Two disjoint bead contacts exist iff both sides use >=2 distinct endpoints.
    group = np.searchsorted(codes, pairs)
    keep = np.zeros((2, len(codes)), dtype=bool)
    for i, ends in enumerate((u, v)):
        keep[i, group[ends != ends[first[group]]]] = True
    a, z = np.divmod(codes[keep.all(axis=0)], N)
    graph = csr_matrix((np.ones(len(a)), (a,z)), shape=(N,N))
    _, labels = connected_components(graph, directed=False)
    largest = np.bincount(labels).max()
    return d, np.array([angle, w, f, inter.sum(), union.sum(), largest]), union, inter


def locate(tr, rid):
    """Frame numbers of the 300 sampled times. The deposited 1 ns grids hold 0, 0.5, 1.5, ... ns (uneven)."""
    if len(tr) < 1000:
        index = {tr.read().time: k for k in range(len(tr))}
        check(all(50500+1000*j in index for j in range(NFRAMES)), f"{rid}: sampled time missing")
        return [index[50500+1000*j] for j in range(NFRAMES)]
    first, step = tr.read().time, tr.read().time
    step -= first
    check(step > 0, f"{rid}: nonpositive time step")
    return [round((50500+1000*j-first)/step) for j in range(NFRAMES)]


def replay(row, m, args):
    import numpy as np
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    rid = row["run_id"]
    rel = Path(m["trajectory"])
    check(not rel.is_absolute() and ".." not in rel.parts, "Manifest requires relative paths")
    file = args.root / rel
    if args.hash:
        digest = hashlib.sha256()
        with file.open("rb") as f:
            for part in iter(lambda: f.read(1 << 20), b""):
                digest.update(part)
        check(digest.hexdigest() == m["production_xtc_sha256"], f"{rid}: production SHA-256")
    free = row["condition"] == "free"
    if args.cache:
        with np.load(args.cache / (rid+".npz"), allow_pickle=False) as ref:
            u0, i0 = ((ref["arom_U"][50:], ref["arom_I"][50:]) if free else (ref["U"], ref["I"]))
            check(u0.shape == i0.shape == (NFRAMES, N), rid)
    total = np.zeros(len(SUMS), dtype=np.int64)
    ds = []
    with XTCFile(str(file)) as tr:
        where = locate(tr, rid)
        for j in range(NFRAMES):
            time = 50500+1000*j
            tr.seek(where[j])
            fr = tr.read()
            check(fr.time == time, (rid, time, fr.time))
            d, counts, u, i = frame(fr.x, fr.box, free)
            if args.cache:
                check(np.array_equal(u, u0[j]) and np.array_equal(i, i0[j]), (rid, time))
            total += counts
            ds.append(d)
    for key, value in zip(SUMS, total):
        check(abs(value-int(row[key])) <= (2 if args.deposited else 0), (rid, key, value, row[key]))
    avg = np.mean(ds)
    check(math.isclose(avg, float(row["d_nm"]), abs_tol=1e-7 if args.deposited else 1e-10, rel_tol=0), (rid, avg))
    print("VERIFIED", rid, *map(int, total), avg, sep="\t", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, help="XTC collection root")
    p.add_argument("--manifest", type=Path, default=HERE/"manifest.tsv")
    p.add_argument("--cache", type=Path, help="Optional reference NPZ directory")
    p.add_argument("--hash", action="store_true", help="Check original production XTC hashes")
    p.add_argument("--deposited", action="store_true", help="Accept re-encoded grids: 2 counts per sum, 1e-7 nm")
    p.add_argument("--run", action="append", help="One or more run IDs (repeat option)")
    args = p.parse_args()
    rows = read(HERE/"per_run.tsv")
    summarize(rows)
    inputs = {m["run_id"]: m for m in read(args.manifest)}
    check(set(inputs) == {row["run_id"] for row in rows}, "Run manifest mismatch")
    check(not (args.deposited and args.hash), "--hash applies to the original production files")
    if args.root is None:
        check(not (args.hash or args.run or args.cache), "--root required for trajectory options")
        return
    wanted = set(args.run or inputs)
    check(wanted <= inputs.keys(), "Unknown run ID")
    for row in rows:
        if row["run_id"] in wanted:
            replay(row, inputs[row["run_id"]], args)


if __name__ == "__main__":
    main()
