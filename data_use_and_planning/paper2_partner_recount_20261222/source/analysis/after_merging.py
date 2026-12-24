"""Do the local counts still differ once both matched 200-peptide boxes hold a single cluster? Last 100 ns, 500.5-599.5 ns.

  python after_merging.py XTC_DIR OUT.tsv      XTC_DIR as for small_boxes.py; reads only"""
import csv, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.argv, args = sys.argv[:1], sys.argv[1:]
sys.path.insert(0, str(Path(__file__).parent))
from small_boxes import KEYS, SITE, XTCFile, frame


def one(path):
    _, seq, t, p, pack = Path(path).stem.split("@")[1].split("__"); site = np.array(SITE[seq])
    with XTCFile(path) as x:
        v = [frame(f.x, np.diag(f.box).astype(float), site, 200) for f in x if 500.25 < f.time / 1000 < 599.75 and abs(f.time / 1000 % 1 - 0.5) < 1e-3]
    assert len(v) == 100; return (seq, "retained" if t == "TA" else "removed", pack), np.mean(v, 0)


if __name__ == "__main__":
    with Pool(7) as pool: V = dict(pool.map(one, [str(p) for a in ("TA__PA", "TOFF__POFF") for p in sorted(Path(args[0]).glob(f"N200@*__{a}__*.xtc"))], chunksize=1))
    rows = []
    for seq, arm, pack in sorted(V):
        if arm == "retained":
            a, z = V[seq, arm, pack], V[seq, "removed", pack]; one_cluster = min(a[-1], z[-1]) >= 95
            rows.append(dict(sequence=seq, packing=pack, both_single_cluster=one_cluster, **{f"{k}_retained": x for k, x in zip(KEYS, a)}, **{f"{k}_removed": x for k, x in zip(KEYS, z)}))
    with open(args[1], "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    for r in rows: print(r["sequence"], r["packing"], r["both_single_cluster"], "  ".join(f"{k} {r[k + '_retained']:.2f}->{r[k + '_removed']:.2f}" for k in ("G", "O", "one", "U", "degree")))
    m = [r for r in rows if r["both_single_cluster"]]
    for k in ("O", "one", "degree"): d = [r[f"{k}_removed"] - r[f"{k}_retained"] for r in m]; print(len(m), "pairs with one cluster in both:", k, "change", round(min(d), 2), "to", round(max(d), 2))
