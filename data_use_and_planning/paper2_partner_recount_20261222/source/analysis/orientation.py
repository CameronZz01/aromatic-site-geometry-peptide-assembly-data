"""Orientation of the Trp and Phe side chains about the backbone in WFD, all saved 1 ns frames of 50.5-349.5 ns.

Torsion SC1(Trp)-BB(Trp)-BB(Phe)-SC1(Phe), the angle that the removed term acts on. Same side: |torsion| < 60 deg;
opposite sides: |torsion| > 120 deg. One row per run; packings are the replicates.

  python orientation.py OUT.tsv  model:arm:start:trajectory.xtc ..."""
import csv, sys
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
rows = []
for a in sys.argv[2:]:
    model, arm, start, path = a.split(":", 3); same = opp = n = 0; hist = np.zeros(36, int)
    with XTCFile(path) as x:
        for f in x:
            t = f.time / 1000
            if not (50 < t < 350 and abs(t % 1 - 0.5) < 1e-3):
                continue
            p = np.asarray(f.x[:7200], float).reshape(600, 12, 3); box = np.diag(f.box).astype(float)
            w = lambda d: d - box * np.round(d / box)
            b1, b2, b3 = w(p[:, 0] - p[:, 1]), w(p[:, 6] - p[:, 0]), w(p[:, 7] - p[:, 6])
            n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
            phi = np.degrees(np.arctan2((np.cross(n1, n2) * b2).sum(1) / np.linalg.norm(b2, axis=1), (n1 * n2).sum(1)))
            same += (np.abs(phi) < 60).sum(); opp += (np.abs(phi) > 120).sum(); n += 1; hist += np.histogram(phi, 36, (-180, 180))[0]
    assert n == 300, (a, n)
    rows.append(dict(model=model, arm=arm, start=start, frames=n, same_side_pct=100 * same / (600 * n), opposite_pct=100 * opp / (600 * n)))
with open(sys.argv[1], "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for r in rows:
    print(r)
