"""Re-extract two archived frames; run with -B and path to the P1 analysis folder.
No trajectory or GROMACS is needed to replot from scene.npz with interface.py.
"""
import os
from pathlib import Path
import sys
import re
import subprocess
import hashlib
import json

for var in "VECLIB_MAXIMUM_THREADS OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS".split():
    os.environ[var] = "1"
import numpy as np
import networkx as nx


DATA = Path(__file__).resolve().parents[1] / "tables" / "edge_test"
RUN = "WFD_r2_H"
TIMES = (515500, 517500)
TEST = (278, 416)
PAIR = ((36, 416), TEST)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def archive(folder):
    sys.path.insert(0, str(folder.resolve()))
    import extract
    (xtc, info), = extract.data_for(RUN).values()
    tpr = xtc.parent / (RUN + ".tpr")
    gro = xtc.with_suffix(".gro")
    for p in (tpr, gro, xtc):
        check(sha(p) == (info["tpr_sha256"] if p == tpr else info["sha256"][p.name]), p.name)
    dump = subprocess.check_output(["gmx", "dump", "-s", tpr], text=True)
    check(re.search(r'molblock \(0\):\s+moltype\s+= 0 "PEP_0"\s+#molecules\s+= 600\b', dump),
          "TPR molecule count")
    pep = dump.split("moltype (0):")[1].split("moltype (1):")[0]
    names = re.findall(r'atom\[\d+\]=\{name="(\w+)"', pep)
    res = re.findall(r'residue\[\d+\]=\{name="(\w+)"', pep)
    check(res == ["TRP", "PHE", "ASP"] and len(names) == 12, "TPR identity")
    bead = [res[int(i)] + "-" + n for i, n in zip(re.findall(r"resind=\s+(\d+)", pep), names)]
    rows = gro.read_text().splitlines()[2:7202]
    check([r[5:10].strip() + "-" + r[10:15].strip() for r in rows] == bead * 600, "GRO order")
    bonds = np.array(re.findall(r"\((?:BONDS|CONSTR)\)\s+(\d+)\s+(\d+)", pep), int)
    check(bonds.shape == (13, 2) and "ptype=   VSite" in pep, "TPR geometry")
    frames = [(int(t), x.reshape(600, 12, 3), b)
              for t, x, b in extract.read_xtc(RUN) if t in TIMES]
    check(tuple(t for t, _, _ in frames) == TIMES, "time")
    with np.load(folder / "cache" / (RUN + ".npz")) as z:
        cached = []
        for t in TIMES:
            j, = np.flatnonzero(z["time_ps"] == t)
            cached.append(z["e"][z["ptr"][j]:z["ptr"][j + 1]])
    return dict(raw_nm=np.stack([x for _, x, _ in frames]), box_nm=np.stack([b for _, _, b in frames]),
                bead_names=bead, links0=bonds, time_ps=TIMES, edges0=cached[0], edges1=cached[1],
                xtc_sha256=info["xtc"]["sha256"], tpr_sha256=info["tpr_sha256"],
                gro_sha256=info["sha256"][gro.name])


def mic(d, b):
    return d - b * np.rint(d / b)


def graph(x, b, expected):
    """Independent of the cached tree and its edge criterion: exhaustive pairs
    screened by a rigorous centre-distance bound, explicit bead matchings.
    """
    y = x[:, :1] + mic(x - x[:, :1], b)
    centers = y.mean(axis=1)
    radii = np.linalg.norm(y - centers[:, None], axis=-1).max(axis=1)
    check(radii.max() * 4 + 1.2 < min(b), "ambiguous nearest images")
    u, v = np.triu_indices(600, 1)
    near = np.linalg.norm(mic(centers[u] - centers[v], b), axis=1) <= .6 + radii[u] + radii[v]
    g = nx.Graph()
    g.add_nodes_from(range(600))
    for i, j in zip(u[near].tolist(), v[near].tolist()):
        d = mic(x[i, :, None] - x[j], b)
        s, t = np.nonzero((d*d).sum(axis=-1) <= .36)
        if len(s) >= 2 and ((s[:, None] != s) & (t[:, None] != t)).any():
            g.add_edge(i, j)
    check(nx.is_connected(g) and sorted(600*i + j for i, j in g.edges) == sorted(expected),
          "independent edges vs P1")
    shifts = np.zeros((600, 3), int)
    for i, j in nx.bfs_edges(g, source=416):
        shifts[j] = shifts[i] + np.rint((centers[i] - centers[j]) / b).astype(int)
    xyz = y + shifts[:, None] * b
    i, j = np.array(list(g.edges)).T
    d = xyz[i, :, None] - xyz[j, None, :]
    np.testing.assert_allclose(d, mic(x[i, :, None] - x[j, None, :], b), atol=1e-10, rtol=0)
    return g, xyz


def verify(data):
    layouts = [graph(x, b, data["edges" + str(k)])
               for k, (x, b) in enumerate(zip(data["raw_nm"], data["box_nm"]))]
    cut = [g.copy() for g, xyz in layouts]
    for g in cut:
        g.remove_edge(*TEST)
    small, large = sorted(nx.connected_components(cut[1]), key=len)
    check(len(small) == 253 and 416 in small and nx.is_connected(cut[0]), "cut result")
    group = np.array([int(i in large) for i in range(600)])
    for k, (g, _) in enumerate(layouts):
        check(tuple(sorted((i, j) for i, j in g.edges if group[i] != group[j])) == PAIR[k:], "interface")
        check(all(nx.is_connected(g.subgraph(s)) for s in [small, large]), "group connectivity")
    return np.array([xyz for _, xyz in layouts]), group


if __name__ == "__main__":
    data = archive(Path(sys.argv[1]))
    xyz, group = verify(data)
    np.savez_compressed(DATA / "scene.npz", **data, unwrapped_nm=xyz, group=group)
    print("replayed", sha(DATA / "scene.npz"), "bbox", xyz.min((0, 1, 2)), xyz.max((0, 1, 2)))
    print("local centers", xyz[:, [36, 278, 416]].mean(2))
    print("group centers", [xyz[:, group == i].mean((1, 2)) for i in [0, 1]])
