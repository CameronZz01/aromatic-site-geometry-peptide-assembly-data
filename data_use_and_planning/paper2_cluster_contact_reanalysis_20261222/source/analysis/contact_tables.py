"""Tables from the output of cluster_contacts.py.

  python contact_tables.py CC_DIR OUT_DIR
     CC_DIR holds cc2.5.npz, cc5.npz, cc10.npz (percent of the box) and cco6.npz, cco10.npz (peptides; original and adapted WFD)

  cluster_contacts_runs.tsv     one row per box, size limit and definition
  cluster_contacts_pairs.tsv    matched boxes, removed against retained
  cluster_contacts_curves.tsv   links between the two groups and the probability of being together, by box and time since contact

Meetings: new contacts per 1000 pair-ns, a pair counting only when the two groups were not together in the previous GAP frames.
Kept: mean probability of being together over the first FOLLOW frames from contact, mean over contacts with full follow-up."""
import csv, sys
from pathlib import Path
import numpy as np
SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2])
FILES = [("2.5%", "cc2.5.npz"), ("5%", "cc5.npz"), ("10%", "cc10.npz"), ("6 peptides", "cco6.npz"), ("10 peptides", "cco10.npz")]
DEFS = [(5, 20), (10, 10), (10, 20), (10, 50), (20, 20)]
MAIN = (10, 20)
BASE = {"aromatic term": "unmodified", "other term": "unmodified", "both terms": "unmodified", "both terms, one peptide": "unmodified", "both terms, the other 199": "unmodified",
        "5": "25", "5 at 0.95 nm": "25 at 0.95 nm", "5 at 0.80 nm": "25 at 0.80 nm"}


def write(name, rows):
    with (OUT / name).open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(name, len(rows), "rows")


runs, pairs, curves = [], [], []
for limit, file in FILES:
    z = np.load(SRC / file); boxes = [b.split("|") for b in z["boxes"]]; risk, rb, con, cb = z["risk"], z["risk_box"], z["contact"], z["contact_box"]; tog, lnk = z["together"], z["links"]
    for gap, follow in DEFS:
        for i, (beads, n, seq, change, pack) in enumerate(boxes):
            r = risk[(rb == i) & (risk[:, 4] > gap)]; early = r[r[:, 0] < 50]; c = (cb == i) & (con[:, 3] > gap); q = tog[c][:, :follow]; full = np.isfinite(q).all(1)
            runs.append(dict(size_limit=limit, gap_ns=gap, follow_ns=follow, beads=beads, peptides=int(n), sequence=seq, change=change, packing=pack, pair_ns=len(r), contacts=int(r[:, 3].sum()), meetings_per_1000=1000 * r[:, 3].mean() if len(r) else np.nan,
                             meetings_per_1000_first_50ns=1000 * early[:, 3].mean() if len(early) else np.nan, followed=int(full.sum()), kept=q[full].mean() if full.any() else np.nan))
    look = {(r["size_limit"], r["gap_ns"], r["follow_ns"], r["beads"], r["peptides"], r["sequence"], r["change"], r["packing"]): r for r in runs}
    for (lim, gap, follow, beads, n, seq, change, pack), r in list(look.items()):
        if lim != limit or change not in BASE: continue
        b = look[lim, gap, follow, beads, n, seq, BASE[change], pack]; sign = lambda k: "na" if np.isnan(r[k]) or np.isnan(b[k]) else "less" if r[k] < b[k] else "more" if r[k] > b[k] else "equal"
        pairs.append(dict(size_limit=limit, gap_ns=gap, follow_ns=follow, beads=beads, peptides=n, sequence=seq, change=change, packing=pack, meetings_before=b["meetings_per_1000"], meetings_after=r["meetings_per_1000"], meetings=sign("meetings_per_1000"),
                          first_50ns=sign("meetings_per_1000_first_50ns"), kept_before=b["kept"], kept_after=r["kept"], kept=sign("kept"), followed_before=b["followed"], followed_after=r["followed"]))
    for i, (beads, n, seq, change, pack) in enumerate(boxes):
        full = (cb == i) & (con[:, 3] > MAIN[0]) & np.isfinite(tog[:, :MAIN[1]]).all(1); head = dict(size_limit=limit, beads=beads, peptides=int(n), sequence=seq, change=change, packing=pack)
        for s in range(MAIN[1]) if full.any() else ():
            v = lnk[full][:, s]; curves.append(dict(**head, contacts=int(full.sum()), ns_after_contact=s, together=tog[full][:, s].mean(), links_mean=v.mean(), links_median=np.median(v), no_link=(v == 0).mean()))
write("cluster_contacts_runs.tsv", runs); write("cluster_contacts_pairs.tsv", pairs); write("cluster_contacts_curves.tsv", curves)

core = lambda r: r["beads"] == "adapted" and r["sequence"] in ("WFD", "KWW", "KFF", "FFK") and r["change"] in ("aromatic term", "both terms")
for lim in ("2.5%", "5%", "10%"):
    for gap, follow in DEFS:
        s = [r for r in pairs if (r["size_limit"], r["gap_ns"], r["follow_ns"]) == (lim, gap, follow) and core(r)]; f = lambda k: "/".join(str(sum(r[k] == v for r in s)) for v in ("less", "more", "na"))
        print(f"{lim:5s} gap {gap:2d} follow {follow:2d}  n {len(s)}  meetings {f('meetings'):9s} first 50 ns {f('first_50ns'):9s} kept {f('kept'):9s}  mean kept {np.nanmean([r['kept_before'] for r in s]):.2f} -> {np.nanmean([r['kept_after'] for r in s]):.2f}  meetings {np.nanmean([r['meetings_before'] for r in s]):.1f} -> {np.nanmean([r['meetings_after'] for r in s]):.1f}")
print("\nother changes, 5%, gap 10, follow 20")
for k in dict.fromkeys((r["beads"], r["peptides"], r["sequence"], r["change"]) for r in pairs):
    s = [r for r in pairs if (r["size_limit"], r["gap_ns"], r["follow_ns"]) == ("5%", *MAIN) and (r["beads"], r["peptides"], r["sequence"], r["change"]) == k]
    if s: print(f"{k[1]:5d} {k[2]} {k[3]:26s} n {len(s)}  meetings {np.nanmean([r['meetings_before'] for r in s]):6.1f} -> {np.nanmean([r['meetings_after'] for r in s]):6.1f} (less {sum(r['meetings']=='less' for r in s)}, more {sum(r['meetings']=='more' for r in s)})   kept {np.nanmean([r['kept_before'] for r in s]):.2f} -> {np.nanmean([r['kept_after'] for r in s]):.2f} (less {sum(r['kept']=='less' for r in s)}, more {sum(r['kept']=='more' for r in s)})  contacts followed {sum(r['followed_before'] for r in s)} / {sum(r['followed_after'] for r in s)}")
print("\nWFD at 600 peptides, both bead sets, clusters of at least 6 or 10 peptides")
for r in pairs:
    if r["size_limit"] in ("6 peptides", "10 peptides") and (r["gap_ns"], r["follow_ns"]) == MAIN: print(r["size_limit"], r["beads"], r["packing"], f"meetings {r['meetings_before']:.1f} -> {r['meetings_after']:.1f}  kept {r['kept_before']:.2f} -> {r['kept_after']:.2f}  followed {r['followed_before']}/{r['followed_after']}")
