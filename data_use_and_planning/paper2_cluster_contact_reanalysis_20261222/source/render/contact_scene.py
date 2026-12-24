"""Display scenes for Figure 5a: one typical contact between two WFD clusters with the torsion retained and one without it.

The contacts were chosen by rule (analysis/pick_contact.py, data/contact_pick.json). Only the peptides that formed the two
clusters just before contact are drawn, coloured by that membership at all later times. Every frame is drawn whole across the
periodic boundary and turned so that the line between the two cluster centres is horizontal and the next longest direction
of the pair is vertical. All six views share one scale.

  python contact_scene.py PROJECT_ROOT TRAJ_DIR      TRAJ_DIR holds the public 1 ns peptide trajectories WFD_sfd<r>_<arm>*.xtc
"""
import json, sys
from pathlib import Path
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
sys.dont_write_bytecode = True
ROOT, TRAJ = Path(sys.argv[1]), Path(sys.argv[2]); HERE = Path(__file__).resolve().parent; OUT = HERE / "scenes"; OUT.mkdir(exist_ok=True)
MORPHO = ROOT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived/MORPHOLOGY_RENDER_20261112"
sys.path.insert(0, str(MORPHO / "scripts"))
import mdframes as M
pick = json.loads((HERE.parent / "data/contact_pick.json").read_text()); atoms, bonds = M.parse_itp(M.TOPOLOGY / "PEP_WFD.itp"); n = len(atoms)
AFTER = (0, 5, 15); record = []


def whole(x, box, a, b):
    """Coordinates of the members of a and b, drawn in one piece; the parts that are not linked keep their closest image."""
    ids = np.r_[a, b]; y = x[ids]; e = M.qualified_edges(y, box); label, ranked, counts = M.components(len(y), e); out = y.copy(); done = None
    for l in ranked:
        m = np.flatnonzero(label == l); piece = M.unfold_component(y, box, e, m)[m] if len(m) > 1 else y[m]
        if done is None: done = piece.reshape(-1, 3); out[m] = piece; continue
        p = piece.reshape(-1, 3); s1 = done[::3]; d = p[::3, None] - s1[None]; k = np.round(d / box); r = np.linalg.norm(d - k * box, axis=2); i, j = np.unravel_index(r.argmin(), r.shape)
        piece = piece - k[i, j] * box; out[m] = piece; done = np.r_[done, piece.reshape(-1, 3)]
    link = int(((e[:, 0] < len(a)) != (e[:, 1] < len(a))).sum()); return out, link


for name in ("retained", "removed"):
    c = pick[name]; path = next(TRAJ.glob(f"WFD_*{c['packing']}_{c['arm']}__*.xtc")); want = {round(c["last_apart_ns"] + 1 + s, 1): s for s in AFTER}; a, b = np.array(c["larger"]), np.array(c["smaller"])
    with XTCFile(str(path)) as f:
        for q in f:
            t = round(q.time / 1000, 1)
            if t not in want: continue
            box = np.diag(q.box).astype(float); x = M.make_whole(np.asarray(q.x[:600 * n], float), box, n); y, link = whole(x, box, a, b); s = want[t]; assert link == c["links"][s], (name, t, link, c["links"][s])
            ca, cb = y[:len(a)].reshape(-1, 3).mean(0), y[len(a):].reshape(-1, 3).mean(0); u = (cb - ca) / np.linalg.norm(cb - ca); r = y.reshape(-1, 3) - (ca + cb) / 2; perp = r - np.outer(r @ u, u)
            w, v = np.linalg.eigh(perp.T @ perp); up = v[:, 2]; up = up - u * (up @ u); up /= np.linalg.norm(up); rot = np.c_[u, up, np.cross(u, up)]; z = (r @ rot).reshape(y.shape); lo, hi = z.reshape(-1, 3).min(0), z.reshape(-1, 3).max(0); z = z - (lo + hi) / 2
            pdb = f"contact_{name}_{s}.pdb"; M.write_pdb(OUT / pdb, z, atoms, bonds, ["A"] * len(a) + ["B"] * len(b), [0.0] * len(z), title=pdb)
            record.append(dict(condition=name, packing=c["packing"], ns_after_contact=s, time_ns=t, peptides=[len(a), len(b)], links=link, centre_distance_nm=float(np.linalg.norm(cb - ca)), extent_nm=(hi - lo).tolist(), gap_nm=float(min(np.linalg.norm(z[:len(a)].reshape(-1, 3)[:, None] - z[len(a):].reshape(-1, 3)[None, k:k + 200], axis=2).min() for k in range(0, len(b) * n, 200))))); print(record[-1])
(HERE / "contacts.json").write_text(json.dumps(record, indent=1) + "\n")
