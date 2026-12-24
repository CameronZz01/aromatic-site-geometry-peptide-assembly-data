"""Largest / other / isolated shares for KWW (adapted beads), from the saved all-bead links of the first 350 ns.
KWW is absent from SI Table S88. G must reproduce the published window means before anything is written."""
import csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from style import *
SRC = ROOT / "data_use_and_planning/paper2_P0_connection_mechanism_20261218/early"
N, KNOWN = 600, {(1, "A"): 62.615, (2, "A"): 83.825, (3, "A"): 99.08, (1, "H"): 30.1838888889, (2, "H"): 38.9133333333, (3, "H"): 23.9661111111}
rows = []
for (start, arm), g in KNOWN.items():
    with np.load(SRC / f"KWW_slo{start}_{arm}.npz") as z:
        t, ptr, code, link = z["t"], z["ptr"], z["code"], z["g"]
    keep = np.flatnonzero((t > 50) & (t < 350)); assert len(keep) == 300
    share = []
    for k in keep:
        c = code[ptr[k]:ptr[k + 1]][link[ptr[k]:ptr[k + 1]] == 2]
        size = np.bincount(connected_components(coo_matrix((np.ones(len(c)), (c // N, c % N)), shape=(N, N)), directed=False)[1])
        iso = (size == 1).sum(); share.append((size.max(), N - size.max() - iso, iso))
    m = 100 * np.mean(share, 0) / N
    assert abs(m[0] - g) < 1e-6, (start, arm, m[0], g)
    rows.append(dict(seq="KWW", start=start, arm=arm, largest=m[0], other=m[1], isolated=m[2]))
DATA.mkdir(exist_ok=True)
with (DATA / "kww_partition.tsv").open("w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for arm in "AH":
    print(arm, np.mean([[r["largest"], r["other"], r["isolated"]] for r in rows if r["arm"] == arm], 0).round(2))
