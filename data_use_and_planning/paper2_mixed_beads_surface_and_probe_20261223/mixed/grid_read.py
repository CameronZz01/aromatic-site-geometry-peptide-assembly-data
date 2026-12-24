"""Offline PLAN_FIXED reader for 12 byte-sliced XTC grids, not full local originals.

Run: python3 -B grid_read.py raw/Final01.json
The source scan (all 17,501 frames) is attested by the upstream sidecars.
This reader independently verifies dispatch, identities and all 350 local frames
per arm before calculating any scientific endpoint.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
from tempfile import TemporaryDirectory

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import readout as rd
from gate import HERE, audit, jobs, load, names, require, save, sha


INDICES = range(25, 17501, 50)
GRID = HERE / "raw" / "grid"
DEST = HERE / "accepted_grid"


def check_metadata(arm, meta, md, grid_hash):
    """Bind sidecar to one audited job, its source, and this exact local slice."""
    expected = dict(arm=arm, source_sha256=md["endpoint"]["files"]["md.xtc"],
                    source_size=md["outputs"]["md.xtc"]["B"], grid_sha256=grid_hash,
                    nframes=17501, ngrid=len(INDICES), n_atoms=jobs[arm]["job"]["n"],
                    full_finite=True)
    for k, v in expected.items():
        require(type(meta.get(k)) is type(v) and meta[k] == v, (arm, k))


def frames(path, n):
    with rd.XTCFile(str(path)) as x:
        require(x.n_atoms == n and len(x) == len(INDICES), (path, "grid dimensions"))
        for idx in INDICES:
            fr = x.read()
            box = np.diag(fr.box).astype(float)
            require(fr.step == idx * 1000 and abs(fr.time - idx * 20) < 1e-3
                    and np.isfinite(box).all() and np.all(box > 0)
                    and np.array_equal(np.diag(box), fr.box)
                    and fr.x.shape == (n, 3) and np.isfinite(fr.x).all(), (path, idx))
            yield idx, fr.x[:rd.N * 12], box


def preflight(snapshot):
    require(snapshot.is_file() and not snapshot.is_symlink(), "snapshot file")
    files = {snapshot: sha(snapshot)}
    data = load(snapshot)
    rows, verified = audit(data)
    require(verified and len(rows) == len(names) == 12, "dispatch4 not verified")
    require(GRID.is_dir() and not GRID.is_symlink(), "missing local grid directory")
    for ext in ("xtc", "json"):
        require({p.name for p in GRID.glob("*." + ext)} == {n + "." + ext for n in names},
                "expected exactly twelve arm files: " + ext)
    for arm in names:
        path, receipt = (GRID / (arm + suffix) for suffix in (".xtc", ".json"))
        for f in (path, receipt):
            require(f.is_file() and not f.is_symlink(), (arm, f.name))
            files[f] = sha(f)
        md = data["jobs"][arm]["stages"]["md"]
        check_metadata(arm, load(receipt), md, files[path])
    for arm in names:
        for _ in frames(GRID / (arm + ".xtc"), jobs[arm]["job"]["n"]):
            pass
    return files


def inventory(risk, con, tog):
    """30-peptide inventory, restricted to the fixed 10/20 event definition."""
    r = (risk[:, 4] > 10) & (risk[:, 1] >= 30 / rd.N - 1e-8)
    c = (con[:, 3] > 10) & (con[:, 1] >= 30 / rd.N - 1e-8)
    return dict(risk=risk[r], contact=con[c], together20=tog[c, :20])


def event_tables(labels, edges):
    """Keep the direct 30p and 6p outputs; filtering 6p to 30p is diagnostic only."""
    summaries = []
    with TemporaryDirectory() as temp:
        p = Path(temp) / "WFD_r1_A.npz"  # r2.one requires this basename grammar
        np.savez(p, time=np.arange(len(INDICES)) + .5, label=labels,
                 edge=np.concatenate(edges), offset=np.cumsum([0] + list(map(len, edges))))
        for m in (30, 6):
            _, risk, con, tog, _, _ = rd.r2.one((str(p), str(m) + "p"))
            summaries.append(rd.event_summary(risk, con, tog, m))
            if m == 30:
                direct = inventory(risk, con, tog)
            else:
                filtered = inventory(risk, con, tog)
                via6 = rd.event_summary(risk, con, tog, 30)

    checks = {key + "_same": np.array_equal(direct[key], filtered[key], equal_nan=True)
              for key in direct}
    checks["status"] = "MATCH" if all(checks.values()) else "REVIEW"
    for key, val in via6.items():
        if key != "minimum":
            checks["direct30_" + key] = summaries[0][key]
            checks["via6_" + key] = val
    return summaries, checks


def analyze(path, n):
    # Same frame reduction as readout.readout; local offsets now differ from source
    # indices, and only the event inventory check is additional.
    rows = {c: [] for c in rd.CUTS}
    labels, edges = [], []
    for idx, coords, box in frames(path, n):
        if idx >= 2525:
            w = np.mod(coords.astype(float), box)
            w[w >= box] = 0
            tree = rd.cKDTree(w, boxsize=box)
        for cutoff in (rd.CUTS if idx >= 2525 else (.60,)):
            i, j = rd.links(coords, box, 12, rd.N, cutoff)
            mat = rd.coo_matrix((np.ones(len(i)), (i, j)), shape=(rd.N, rd.N))
            label = rd.connected_components(mat, directed=False)[1]
            if cutoff == .60:
                labels.append(label)
                edges.append(np.c_[i, j])
            if idx >= 2525:
                cnt = np.bincount(label)
                uv = tree.query_pairs(cutoff, output_type="ndarray")
                rows[cutoff].append([cnt.max(), rd.N - (cnt == 1).sum(), *rd.exposure(uv)])
    require(len(labels) == 350, "event grid")
    values = {}
    for cutoff, z in rows.items():
        require(len(z) == 300, "readout grid")
        G, L, U, I, W, F, O = np.asarray(z).mean(axis=0)
        require(rd.eq(W + F, U + I), "site balance")
        values[cutoff] = dict(**rd.quantities(G / rd.N, L / rd.N, U / rd.N, I / rd.N, O),
                              W=W / rd.N, F=F / rd.N)
    events, checks = event_tables(np.asarray(labels), edges)
    return values, events, checks


def one(arm):
    return analyze(GRID / (arm + ".xtc"), jobs[arm]["job"]["n"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    require(not DEST.exists() and not DEST.is_symlink(), "accepted_grid already present")
    sources = preflight(args.snapshot)
    print("PASS dispatch and source receipts; 12 local grids x 350 frames.", flush=True)
    for p in (Path(__file__), HERE / "gate.py", HERE / "readout.py",
              rd.R2 / "analysis/cluster_contacts.py", rd.R2 / "analysis/cluster_labels.py",
              rd.R2 / "data/recount_three_cutoffs.tsv", rd.R2 / "data/contact_events/cco6.npz",
              rd.V27 / "fig25/data/partners.tsv", rd.V27 / "threshold_wfd.tsv",
              rd.V27 / "fig25/data/sha256.json"):
        sources[p] = sha(p)
    vals, ev = rd.diagonals()
    crosschecks = []
    # Four single-thread analysis workers. The coordinator and tracker do not evaluate trajectories.
    with ProcessPoolExecutor(max_workers=4) as pool:
        for arm, (z, events, checks) in zip(names, pool.map(one, names)):
            j = jobs[arm]["job"]
            k = j["cell"], j["r"], j["arm"]
            for c in rd.CUTS:
                vals[(*k, c)] = z[c]
            for e in events:
                ev[(*k, e["minimum"])] = e
            crosschecks.append(dict(arm=arm, **checks))
            print(arm, "direct30 vs via6:", checks["status"], flush=True)
    tables = rd.assemble(vals, ev)
    require(len(crosschecks) == 12, "event inventories")
    tables["threshold_crosscheck"] = crosschecks
    for p, digest in sources.items():
        require(not p.is_symlink() and sha(p) == digest, (p, "changed during readout"))
    tables["sources"] = [dict(file=p.name, sha256=v) for p, v in sources.items()]
    # Publish only a complete table set. Existing accepted/ is never touched.
    with TemporaryDirectory(dir=HERE) as tmp:
        stage = Path(tmp) / DEST.name
        stage.mkdir()
        for name, rows in tables.items():
            save(stage / (name + ".tsv"), rows)
        require(not DEST.exists() and not DEST.is_symlink(), "accepted_grid already present")
        stage.rename(DEST)
    print("Output:", DEST, "REVIEW arms:",
          [r["arm"] for r in crosschecks if r["status"] != "MATCH"])


if __name__ == "__main__":
    main()
