"""Frames with two large components and the distance between them, as support for a branch design."""
import csv
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent / "P0d1"))
import replay as io
from replay import np, cKDTree, csr_matrix, csgraph, check, N


def candidates(run):
    prefix = io.P1 / "cache"
    with np.load(io.signed(prefix / (run + ".npz")), allow_pickle=False) as f:
        times, ptr, edges, u, i = (f[k] for k in ("time_ps", "ptr", "e", "arom_U", "arom_I"))
    check(np.array_equal(times, np.arange(500, 350000, 1000)) and
          len(ptr) == 351 and ptr[0] == 0 and ptr[-1] == len(edges), run)
    selected = {}
    rows = io.rows(prefix / (run + ".f.tsv"))
    for h in range(325):
        row = next(rows)
        if h < 50:
            continue
        ps = int(times[h])
        e = edges[ptr[h]:ptr[h+1]]
        a, b = divmod(e, N)
        check(np.all(a < b) and np.all(e[1:] > e[:-1]), run)
        g = csr_matrix((np.ones(len(e)), (a,b)), shape=(N,N))
        nc, lab = csgraph.connected_components(g, directed=False)
        sizes = np.bincount(lab)
        ordered = sorted(range(nc), key=lambda c: (-sizes[c], np.flatnonzero(lab == c)[0]))
        big = [int(sizes[c]) for c in ordered[:2]]
        if nc == 1:
            big.append(0)
        check([int(row[t]) for t in ("edges","components","largest","second")] ==
              [len(e), nc, *big] and float(row["t_ns"]) == ps/1000 and row["run"] == run, run)
        if big[1] >= 60:
            left, right = [np.flatnonzero(lab == c) for c in ordered[:2]]
            selected[ps] = (left, right, e, u[h], i[h])
    return selected


def scan(start, k):
    run = f"WFD_r{start}_k{k}"
    selected = candidates(run)
    natoms, labels = io.topology(run, k)
    frames = []
    for j, (ps, x, box) in enumerate(io.coords(run, selected, natoms)):
        left, right, edges, u, i = selected[ps]
        if j % 50 == 0:
            io.rebuild(x, box, labels, edges, {}, u, i)
        xyz = x.reshape(N,12,3)
        a, b = [xyz[idx].reshape(-1,3) % box for idx in (left,right)]
        distance, idx = cKDTree(a, boxsize=box).query(b, workers=1)
        at = int(distance.argmin())
        delta = a[idx[at]] - b[at]
        d = float(np.linalg.norm(delta - box*np.rint(delta/box)))
        check(abs(d-distance[at]) < 1e-10, "minimum image")
        if j % 50 == 0:
            d2 = cKDTree(b, boxsize=box).query(a, workers=1)[0].min()
            check(abs(d-d2) < 1e-10, "reverse distance")
        frames.append(dict(run=run, start=start, k=k, t_ns=ps/1000, n1=len(left), n2=len(right),
                           other=N-len(left)-len(right), min_nm=d, near08=int(d<=.8), near10=int(d<=1)))
    check(len(frames) == len(selected), run)
    print(run, len(frames), flush=True)
    return frames


def summary(start, a, b):
    result = dict(start=start, grid_per_arm=275)
    for k, rows in ((25,a),(5,b)):
        result[f"k{k}_eligible"] = len(rows)
        for flag in ("near08","near10"):
            result[f"k{k}_{flag}"] = sum(r[flag] for r in rows)
    for name, dt in (("same",0),("within5",5)):
        pairs = [(x,y) for x in a for y in b if abs(x["t_ns"]-y["t_ns"]) <= dt]
        result[name+"_both"] = len(pairs)
        for flag in ("near08","near10"):
            result[name+"_"+flag] = sum(x[flag] and y[flag] for x,y in pairs)
        size = [(x,y) for x,y in pairs if all(abs(x[n]-y[n]) <= 30 for n in ("n1","n2"))]
        common = [(x,y) for x,y in size if x["near08"] and y["near08"]]
        result[name+"_size30"] = len(size)
        result[name+"_size30_near08"] = len(common)
        for at,k in enumerate((25,5)):
            result[f"{name}_size30_near08_unique_k{k}"] = len({p[at]["t_ns"] for p in common})
    return result


def save(name, rows):
    with (D/name).open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    frames, results = [], []
    for start in (1,2,3):
        a, b = [scan(start,k) for k in (25,5)]
        frames.extend(a+b)
        results.append(summary(start,a,b))
    valid = sum(r["within5_size30_near08"] > 0 for r in results)
    save("frames.tsv", frames)
    save("support.tsv", results)
    audit = dict(starts_supported=valid, frames_decoded=len(frames), inputs=io.inputs,
                 receipts=io.receipts, script_sha256=io.sha(Path(__file__)),
                 reader_sha256=io.sha(Path(io.__file__)), scope_sha256=io.sha(D/"SCOPE.md"))
    with (D/"audit.json").open("x") as f:
        json.dump(audit,f,indent=2,ensure_ascii=False)
    print(valid, "/3 starts supported")
