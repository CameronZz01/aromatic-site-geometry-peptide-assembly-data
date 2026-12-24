"""Display scenes for the four WFD boxes of Figure 1 (packing 2, 200.5 ns).

The frame is not hand-picked: among the seven frame times stored for the adapted runs in the analysis window and the
three packings, it has the smallest summed deviation of G from the four 50.5-349.5 ns condition means.
Coordinates, links and components are rebuilt with the functions used for the accepted gallery scenes. A component that
does not span the periodic box is drawn in one piece; the arbitrary box origin is shifted so that little of it falls
outside the frame. Chains: A = largest cluster, B-G = other clusters (two or more peptides), H = isolated peptides.

  python boxes.py PROJECT_ROOT      (needs numpy, scipy and MDAnalysis; nothing outside this folder is written)
"""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
ROOT = Path(sys.argv[1]); HERE = Path(__file__).resolve().parent; OUT = HERE / "scenes"; OUT.mkdir(exist_ok=True)
MORPHO = ROOT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived/MORPHOLOGY_RENDER_20261112"
sys.path.insert(0, str(MORPHO / "scripts"))
import mdframes as M
import build_scenes as B
DATA = ROOT / "data_use_and_planning"
FRAMES = DATA / "paper2_manuscript_v0.25.7/revision/wfd25/readout/frames.tsv"
TIMES = (50.5, 100.5, 150.5, 200.5, 250.5, 300.5, 349.5)
CONDITIONS = (("native", "A"), ("native", "H"), ("adapted", "A"), ("adapted", "H"))


def choose():
    g = {}
    for r in csv.DictReader(FRAMES.open(encoding="utf8"), delimiter="\t"):
        if float(r["r_nm"]) == 0.6:
            g[r["model"], r["arm"], int(r["start"]), float(r["t_ps"]) / 1000] = 100 * int(r["L_all"]) / 600
    mean = {c: np.mean([g[(*c, s, t)] for s in (1, 2, 3) for t in np.arange(50.5, 350)]) for c in CONDITIONS}
    score = {(s, t): sum(abs(g[(*c, s, t)] - mean[c]) for c in CONDITIONS) for s in (1, 2, 3) for t in TIMES}
    s, t = min(score, key=score.get)
    return s, t, {c: g[(*c, s, t)] for c in CONDITIONS}, mean


def coordinates(model, arm, start, t):
    if model == "adapted":
        f = np.load(MORPHO / "frames_nodes/bj1" / f"WFD_r{start}_{arm}.npz")
        k = int(np.flatnonzero(f["time_ps"] == t * 1000)[0])
        return f["xyz_nm"][k].astype(float), f["box_nm"][k].astype(float)
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    with XTCFile(str(DATA / "paper2_P0P1_WFD_20261219/validation/grid" / f"r{start}_{arm}.xtc")) as x:
        for f in x:
            if abs(f.time - t * 1000) < 0.5:
                return np.asarray(f.x[:7200], float), np.diag(f.box).astype(float)
    raise ValueError("frame not found")


def place(x, box, edges, label, ranked, counts, grid=16, cut_weight=40.0):
    bodies, links, spanning = [], [], []
    for l, c in zip(ranked, counts):
        members = np.flatnonzero(label == l)
        if c > 1 and B.spans(x, box, edges, members):
            spanning.append(int(l)); inside = set(map(int, members))
            links += [(int(u), int(v)) for u, v in edges if int(u) in inside and int(v) in inside]
            bodies += [(np.array([m]), x[[m]]) for m in members]
        elif c > 1:
            bodies.append((members, M.unfold_component(x, box, edges, members)[members]))
        else:
            bodies.append((members, x[members]))
    centres = np.array([b[1].reshape(-1, 3).mean(0) for b in bodies])
    offsets = [b[1].reshape(-1, 3) - c for b, c in zip(bodies, centres)]
    owner = {int(m): i for i, b in enumerate(bodies) for m in b[0]}
    links = np.array([(owner[u], owner[v]) for u, v in links], int).reshape(-1, 2)

    def cost(shift):
        placed = np.mod(centres - shift, box)
        out = sum(np.clip(-(o + c), 0, None).sum() + np.clip(o + c - box, 0, None).sum() for o, c in zip(offsets, placed))
        cuts = int((np.abs(placed[links[:, 0]] - placed[links[:, 1]]) > box / 2).any(1).sum()) if len(links) else 0
        return out + cut_weight * cuts
    steps = np.arange(grid) / grid
    best = min((cost(np.array([a, b, c]) * box), (a, b, c)) for a in steps for b in steps for c in steps)[1]
    shift = np.array(best) * box
    shown = x.copy()
    for (members, xyz), o, c in zip(bodies, offsets, np.mod(centres - shift, box)):
        shown[members] = (o + c).reshape(xyz.shape)
    assert np.allclose(shown - shown.mean(1, keepdims=True), x - x.mean(1, keepdims=True), atol=1e-9)
    assert np.array_equal(M.qualified_edges(M.wrap_by_molecule(shown, box), box), edges)
    return shown, spanning, best


def main():
    start, t, shown_g, mean = choose()
    atoms, bonds = M.parse_itp(M.TOPOLOGY / "PEP_WFD.itp")
    record = dict(packing=start, time_ns=t, rule="smallest summed |G - window mean| over the four conditions", boxes=[])
    for model, arm in CONDITIONS:
        xyz, box = coordinates(model, arm, start, t)
        x = M.wrap_by_molecule(M.make_whole(xyz, box, len(atoms)), box)
        edges = M.qualified_edges(x, box)
        label, ranked, counts = M.components(len(x), edges)
        assert abs(100 * counts[0] / 600 - shown_g[model, arm]) < 1e-9, "largest cluster differs from the stored count"
        shown, spanning, shift = place(x, box, edges, label, ranked, counts)
        rank = {int(l): r for r, l in enumerate(ranked)}; size = {int(l): int(c) for l, c in zip(ranked, counts)}
        chain = ["H" if size[int(l)] == 1 else B.RANK_CHAINS[rank[int(l)]] if rank[int(l)] < 6 else "G" for l in label]
        name = f"{model}_{arm}.pdb"
        M.write_pdb(OUT / name, shown, atoms, bonds, chain, [100 * size[int(l)] / 600 for l in label], box=box, title=name)
        record["boxes"].append(dict(model=model, arm=arm, box_nm=box.tolist(), sizes=[int(c) for c in counts[:8]],
            largest_pct=100 * counts[0] / 600, isolated_pct=100 * int((counts == 1).sum()) / 600, clusters=int((counts > 1).sum()),
            window_mean_pct=mean[model, arm], spanning=len(spanning), origin_shift=list(shift),
            sha256=hashlib.sha256((OUT / name).read_bytes()).hexdigest()))
        print(record["boxes"][-1], flush=True)
    (HERE / "boxes.json").write_text(json.dumps(record, indent=1, default=float) + "\n")


main()
