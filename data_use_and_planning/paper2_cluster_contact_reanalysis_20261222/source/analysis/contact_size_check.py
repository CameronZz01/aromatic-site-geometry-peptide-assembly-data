"""Do contacts between clusters last less long because the clusters are smaller? Clusters of at least 5% of the box, adapted beads.

  python contact_size_check.py CC5.npz OUT_DIR
cluster_contacts_by_size.tsv: time kept together and meetings, by the size of the smaller cluster, packings pooled.
cluster_contacts_size_adjusted.tsv: difference in time kept together (term or terms removed minus unmodified), as measured and
after a least-squares fit with quadratic terms in the logarithms of both cluster sizes; intervals from resampling whole boxes."""
import csv, sys
from pathlib import Path
import numpy as np
z = np.load(sys.argv[1]); OUT = Path(sys.argv[2]); boxes = [tuple(b.split("|")) for b in z["boxes"]]; R, rb, C, cb, T = z["risk"], z["risk_box"], z["contact"], z["contact_box"], z["together"]
full = np.isfinite(T[:, :20]).all(1) & (C[:, 3] > 10); kept = T[:, :20].mean(1); rng = np.random.default_rng(1)
KEYS = [(n, q) for q in ("WFD", "KWW") for n in ("200", "600")] + [("1200", "KFF"), ("1200", "FFK")]; REMOVED = ("aromatic term", "both terms")
sel = lambda keys, changes: [i for i, b in enumerate(boxes) if b[0] == "adapted" and b[1:3] in keys and b[3] in changes]


def write(name, rows):
    with (OUT / name).open("w", newline="") as f: w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


rows = []
for key in KEYS:
    for ch in ("unmodified", *REMOVED):
        idx = sel([key], [ch])
        for lo, hi in ((.05, .1), (.1, .2), (.2, .5001)) if idx else ():
            c = np.isin(cb, idx) & full & (C[:, 1] >= lo - 1e-9) & (C[:, 1] < hi - 1e-9); r = np.isin(rb, idx) & (R[:, 4] > 10) & (R[:, 1] >= lo - 1e-9) & (R[:, 1] < hi - 1e-9)
            rows.append(dict(peptides=key[0], sequence=key[1], change=ch, smaller_cluster_pct=f"{100 * lo:.0f}-{100 * min(hi, .5):.0f}", contacts=int(c.sum()), kept=kept[c].mean() if c.any() else np.nan, pair_ns=int(r.sum()), meetings_per_1000=1000 * R[r, 3].mean() if r.any() else np.nan))
write("cluster_contacts_by_size.tsv", rows)


def fit(a, h):
    ca, ch = (np.concatenate([np.flatnonzero((cb == i) & full) for i in q]) for q in (a, h)); c = np.r_[ca, ch]; x, y = np.log(C[c, 1]), np.log(C[c, 2]); b, *_ = np.linalg.lstsq(np.c_[np.ones(len(c)), np.r_[np.zeros(len(ca)), np.ones(len(ch))], x, y, x * x, y * y, x * y], kept[c], rcond=None); return b[1], kept[ch].mean() - kept[ca].mean()


out = []
for name, keys, changes in [(" ".join(k[::-1]), [k], [c]) for k in KEYS for c in REMOVED if sel([k], [c])] + [("all four sequences", KEYS, REMOVED)]:
    a, h = sel(keys, ["unmodified"]), sel(keys, changes); e = fit(a, h); b = [fit(rng.choice(a, len(a)), rng.choice(h, len(h)))[0] for _ in range(1000)]; lo, hi = np.quantile(b, [.025, .975])
    out.append(dict(system=name, change=" or ".join(changes), boxes_before=len(a), boxes_after=len(h), difference=e[1], size_adjusted=e[0], low=lo, high=hi)); print(f"{name:20s}{' or '.join(changes):30s} {e[1]:+.2f}  adjusted {e[0]:+.2f} [{lo:+.2f}, {hi:+.2f}]")
write("cluster_contacts_size_adjusted.tsv", out)
