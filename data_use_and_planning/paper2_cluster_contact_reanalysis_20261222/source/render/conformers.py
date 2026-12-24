"""Two WFD conformers for Figure 1a, adapted beads, same frame as the boxes (packing 2, 200.5 ns).

Rule: among the 600 peptides, take the one whose site spacing d and SC1-BB-BB-SC1 torsion are jointly closest to the
condition (d to its 50.5-349.5 ns mean, torsion to the circular median of the frame), each scaled by its spread.
  python conformers.py PROJECT_ROOT
"""
import json, sys
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
ROOT = Path(sys.argv[1]); HERE = Path(__file__).resolve().parent
MORPHO = ROOT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived/MORPHOLOGY_RENDER_20261112"
sys.path.insert(0, str(MORPHO / "scripts"))
import mdframes as M
atoms, bonds = M.parse_itp(M.TOPOLOGY / "PEP_WFD.itp")
names = [(a["resname"], a["name"]) for a in atoms]
trp = [i for i, n in enumerate(names) if n[0] == "TRP" and n[1] != "BB"]
phe = [i for i, n in enumerate(names) if n[0] == "PHE" and n[1] != "BB"]
quad = [names.index(q) for q in (("TRP", "SC1"), ("TRP", "BB"), ("PHE", "BB"), ("PHE", "SC1"))]
MEAN = {"A": 1.124, "H": 0.601}
box = json.loads((HERE / "boxes.json").read_text())
out = {}
for arm in "AH":
    f = np.load(MORPHO / "frames_nodes/bj1" / f"WFD_r{box['packing']}_{arm}.npz")
    k = int(np.flatnonzero(f["time_ps"] == box["time_ns"] * 1000)[0])
    x = M.make_whole(f["xyz_nm"][k], f["box_nm"][k].astype(float), len(atoms))
    d = np.linalg.norm(x[:, trp].mean(1) - x[:, phe].mean(1), axis=1)
    p = [x[:, q] for q in quad]; b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    u = b1 / np.linalg.norm(b1, axis=1, keepdims=True)
    v, w = b0 - (b0 * u).sum(1, keepdims=True) * u, b2 - (b2 * u).sum(1, keepdims=True) * u
    phi = np.degrees(np.arctan2((np.cross(u, v) * w).sum(1), (v * w).sum(1)))
    z = np.exp(1j * np.radians(phi)); centre = np.degrees(np.angle(z.mean()))
    dev = np.abs((phi - centre + 180) % 360 - 180)
    score = np.abs(d - MEAN[arm]) / d.std() + dev / np.median(dev)
    m = int(score.argmin())
    out[arm] = dict(peptide=m, d_nm=float(d[m]), torsion_deg=float(phi[m]), frame_mean_d=float(d.mean()), circular_mean_deg=float(centre))
    y = x[m] - x[m, quad[1:3]].mean(0)
    # common view: N-to-C along +x, Trp side chain up, so that the Phe side shows the change in orientation
    e1 = y[quad[2]] - y[quad[1]]; e1 /= np.linalg.norm(e1)
    t = y[trp].mean(0); e2 = t - (t @ e1) * e1; e2 /= np.linalg.norm(e2); e3 = np.cross(e1, e2)
    y = y @ np.c_[e1, e2, e3]
    M.write_pdb(HERE / "scenes" / f"conformer_{arm}.pdb", y[None] + 3, atoms, bonds, ["A"], [0.0], box=[6, 6, 6], title=f"WFD {arm}")
    out[arm]["sites_xyz_nm"] = [(y[trp].mean(0)).tolist(), (y[phe].mean(0)).tolist()]
(HERE / "conformers.json").write_text(json.dumps(out, indent=1) + "\n"); print(json.dumps(out, indent=1))
