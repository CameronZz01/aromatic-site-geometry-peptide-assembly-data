"""Independent, local-only checks of prespecified WFD sample frames. See README."""
import os
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

from pathlib import Path
import argparse
import csv
import hashlib
import json

import numpy as np
from scipy.spatial import cKDTree
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RAW = ROOT / "raw/experiments/2026.12.19_WFD_WFD-B-261219-004"
SAMPLE_PS = {"native": (50500, 99500, 150500, 200500, 249500, 300500, 349500),
             "short": (20, 1000, 5000, 12500, 25000)}
CUTS = {"native": (.55, .60, .65), "short": (.60,)}
N = 600
W = [1, 2, 3, 4, 5]
F = [7, 8, 9]
WF = W + F


def require(cond, key):
    if not cond:
        raise ValueError(key)


def disjoint(pairs):
    """Direct enumeration of two links with no common endpoint."""
    return any(a != c and b != d for i, (a, b) in enumerate(pairs) for c, d in pairs[i+1:])


def components(edges):
    adjacency = [set() for _ in range(N)]
    for a, b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    unseen = set(range(N))
    parts = []
    while unseen:
        stack = [unseen.pop()]
        group = set(stack)
        while stack:
            fresh = adjacency[stack.pop()] & unseen
            group.update(fresh)
            unseen.difference_update(fresh)
            stack.extend(fresh)
        parts.append(sorted(group))
    return sorted(parts, key=lambda s: (-len(s), s[0]))


def pbc(delta, box):
    return delta - np.round(delta / box) * box


def candidates(x, box, cutoff):
    # Bound each peptide by a sphere, then measure the full 12x12 distance
    # matrix for each candidate. No bead-level neighbour list or main kernels.
    y = x[:, :1] + pbc(x - x[:, :1], box)
    centers = y.mean(axis=1)
    radius = np.linalg.norm(y - centers[:, None], axis=2).max(axis=1)
    tree = cKDTree(centers % box, boxsize=box)
    pad = cutoff + 1.e-8
    i, j = tree.query_pairs(2*radius.max() + pad, output_type="ndarray").T
    dist = np.linalg.norm(pbc(centers[i] - centers[j], box), axis=1)
    keep = dist <= radius[i] + radius[j] + pad
    i, j = i[keep], j[keep]
    delta = pbc(x[i, :, None, :] - x[j, None, :, :], box)
    return i, j, np.einsum("...i,...i->...", delta, delta)


def read_graph(x, box, cuts):
    i, j, d2 = candidates(x, box, max(cuts))
    for cutoff in cuts:
        hit = d2 <= cutoff**2
        left, right = [set() for _ in range(N)], [set() for _ in range(N)]
        rr = set()
        for site, partners in [(W, left), (F, right)]:
            for m in np.flatnonzero(hit[:, site][:, :, WF].any(axis=(1, 2))):
                partners[i[m]].add(j[m])
                rr.add((i[m], j[m]))
            for m in np.flatnonzero(hit[:, WF][:, :, site].any(axis=(1, 2))):
                partners[j[m]].add(i[m])
                rr.add((i[m], j[m]))
        pairs = set()
        for m in np.flatnonzero(hit.sum(axis=(1, 2)) >= 2):
            if disjoint(np.argwhere(hit[m]).tolist()):
                pairs.add((i[m], j[m]))
        parts = components(pairs)
        union = np.array([len(w | f) for w, f in zip(left, right)])
        shared = np.array([len(w & f) for w, f in zip(left, right)])
        active = union > 0
        require(active.any(), "no aromatic partners")
        stats = dict(n_edges=len(pairs), degree=2*len(pairs)/N, G=len(parts[0])/N,
                     second=len(parts[1])/N if len(parts) > 1 else 0,
                     O=np.mean(shared[active]/union[active]),
                     I=shared.mean(), U=union.mean(), no_arom=1-active.mean())
        yield cutoff, stats, pairs, rr, parts


def cross_links(edges, rr, group_a, group_b):
    links = []
    for a, b in edges:
        if a in group_a and b in group_b:
            links.append((a, b))
        elif a in group_b and b in group_a:
            links.append((b, a))
    nar = sum((min(a,b), max(a,b)) in rr for a, b in links)
    return dict(direct=int(bool(links)), n_links=len(links), two=int(disjoint(links)), n_arom=nar)


def save(rows, name):
    with (HERE / name).open("x", newline="") as fh:
        out = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)



def check_mothers():
    manifest = json.loads((ROOT / "branches/manifest.json").read_text())
    with (ROOT / "branches/selected.tsv").open() as f:
        selected = {r["arm"]: r for r in csv.DictReader(f, delimiter="\t")}
    require(len(manifest) == 24 and selected.keys() == manifest.keys(), "mother inventory")
    fixed = {}
    records = []
    for key, m in sorted(manifest.items()):
        src = (ROOT / "branches" / key / "system.gro").read_bytes()
        require(hashlib.sha256(src).hexdigest() == m["sha256"], key)
        lines = src.splitlines()
        require(int(lines[1]) == m["n"] and len(lines) == m["n"] + 3, key)
        xyz = np.array([s[20:].split() for s in lines[2:2+N*13]], dtype=np.float32)
        x = xyz.reshape(N, 13, 3)[:, :12].astype(float)
        box = np.array(lines[-1].split(), dtype=np.float32).astype(float)
        require(box.shape == (3,) and min(box) > 10, key)
        _, _, edges, rr, parts = next(read_graph(x, box, (.6,)))
        a, b = parts[:2]
        require((a,b) == (m["a"],m["b"]) and len(b) >= 60, key)
        digest = hashlib.sha256(b";".join(np.array(v, dtype="<i4").tobytes() for v in [a,b])).hexdigest()
        row = selected[key]
        require(digest == row["xtc_members_sha"] == row["trr_members_sha"], key)
        require(m["ps"] == int(row["t_ps"]), key)
        fixed[key] = (set(a), set(b))
        require(not cross_links(edges, rr, *fixed[key])["direct"], key)
        xa, xb = (x[g].reshape(-1,3) % box for g in (a,b))
        distance = float(cKDTree(xa, boxsize=box).query(xb, workers=1)[0].min())
        require(distance <= .80 and abs(distance - float(row["trr_min_nm"])) < 1.e-10, key)
        records.append(dict(name=key, source_ps=m["ps"], n1=len(a), n2=len(b),
                            min_nm=distance, members_sha256=digest))
    return fixed, records


def inventory(kind):
    runs = {}
    for host in ("westc", "weste"):
        lanes = json.loads((ROOT / (host + ".json")).read_text())["lanes"]
        for lane in lanes:
            for pair in lane:
                for rel in pair:
                    task, name = rel.split("/")
                    if task == kind:
                        require(name not in runs, name)
                        runs[name] = RAW / host / rel / "md.xtc"
    require(len(runs) == (6 if kind == "native" else 96), "run inventory")
    return runs


def sample(kind, grid):
    rows = []
    require(not grid or kind == "native", "grid applies only to native")
    source_ps = ([0, *range(500,350000,1000), 350000] if grid else
                 range(0, (25000 if kind == "short" else 350000)+1, 20))
    if kind == "short":
        fixed, mothers = check_mothers()
    for name, path in sorted(inventory(kind).items()):
        if grid:
            path = ROOT / "validation/grid" / (name + ".xtc")
        if kind == "short":
            group = name.rsplit("_v", 1)[0]
            indices = (ROOT / kind / name / "index.ndx").read_text().split("[ Physical ]")[1].split("[")[0]
            require(list(map(int, indices.split())) == [i for i in range(1, 7801) if i % 13], name)
            count = 7200
        else:
            with (ROOT / kind / name / "system.gro").open() as gro:
                next(gro)
                count = int(next(gro))
        with XTCFile(str(path), "r") as src:
            require(len(src) == len(source_ps), name)
            for ps in SAMPLE_PS[kind]:
                src.seek(source_ps.index(ps))
                frame = src.read()
                require(frame.time == ps and frame.step == ps*50, (name, ps))
                require(frame.x.shape == (count,3) and np.isfinite(frame.x).all(), name)
                box = np.diag(frame.box).astype(float)
                require(np.array_equal(np.diag(box), frame.box) and min(box) > 10, name)
                x = frame.x[:N*12].astype(float).reshape(N,12,3)
                for cutoff, stats, edges, rr, _ in read_graph(x, box, CUTS[kind]):
                    row = dict(name=name, ps=ps, r_nm=cutoff, source=str(path.relative_to(ROOT)), **stats)
                    if kind == "short":
                        row.update(cross_links(edges, rr, *fixed[group]))
                    rows.append(row)
    if kind == "short":
        save(mothers, "mothers.tsv")
    save(rows, kind + ".tsv")
    print(kind, len(rows), "sample records")


def compare(kind):
    with (HERE / (kind + ".tsv")).open() as src:
        sample_rows = {(r["name"],int(r["ps"]),float(r["r_nm"])):r
                       for r in csv.DictReader(src, delimiter="\t")}
    require(len(sample_rows) == (126 if kind == "native" else 480), kind)
    main = HERE.parent / ("native" if kind == "native" else "branch") / "frames.tsv"
    fields = ("O","G","degree","second","n_edges","I","U") if kind == "native" else (
        "direct","n_links","two","n_arom")
    errors = {k:0. for k in fields}
    seen = set()
    with main.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = (r["name"], int(r["t_ps"]), float(r["r_nm"])) if kind == "native" else (
                r["name"], int(r["ps"]), .60)
            require(key not in seen, ("duplicate", key))
            if key not in sample_rows:
                continue
            seen.add(key)
            test = sample_rows.pop(key)
            for field in fields:
                got = float(test[field])
                ref = float(r["edges" if field == "n_edges" else field])
                delta = abs(got - ref)
                require(delta <= 1.e-10, (key, field, got, ref, delta))
                errors[field] = max(errors[field],delta)
    require(not sample_rows, list(sample_rows)[:3])
    paths = [Path(__file__).resolve(), HERE / (kind + ".tsv"), main]
    if kind == "short":
        paths.extend([HERE / "mothers.tsv", ROOT / "branches/manifest.json", ROOT / "branches/selected.tsv"])
    digest = {str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    report = dict(sample_ps=SAMPLE_PS[kind], cutoffs_nm=CUTS[kind], n_checked=len(seen),
                  max_abs_error=errors, sha256=digest)
    with (HERE / (kind + "_comparison.json")).open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(kind, errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=["sample", "compare"])
    parser.add_argument("kind", choices=sorted(SAMPLE_PS))
    parser.add_argument("--grid", action="store_true", help="use 352-frame native XTC subset")
    args = parser.parse_args()
    if args.operation == "sample":
        sample(args.kind, args.grid)
    else:
        compare(args.kind)
