"""How long two clusters stay together after contact, for the 23 matched comparisons of directions.py.

Kept = probability that a random member of each cluster is in the same cluster, averaged over 0-19 ns after contact, then
over the contacts of a run (data/cluster_contacts_runs.tsv, made by analysis/cluster_contacts.py and contact_tables.py).
Clusters of at least 5% of the box; in the pair with original beads, where few reach 5%, clusters of at least six peptides."""
import csv
import numpy as np
from style import DATA
from directions import ROWS

R = {}
for r in csv.DictReader((DATA / "cluster_contacts_runs.tsv").open(), delimiter="\t"):
    if (r["gap_ns"], r["follow_ns"]) == ("10", "20"):
        R[r["size_limit"], r["beads"], int(r["peptides"]), r["sequence"], r["change"], r["packing"]] = (float(r["kept"]), float(r["meetings_per_1000"]), int(r["followed"]))
SIZE = dict(KFF=1200, FFK=1200, FKF=1200)
CHANGE = {"one": ("unmodified", "aromatic term"), "both": ("unmodified", "both terms"), "other term removed": ("unmodified", "other term"), "25 to 5": ("25", "5"), "25 to 5 at 0.95 nm": ("25 at 0.95 nm", "5 at 0.95 nm"),
          "75 to 25": ("unmodified", "25"), "5 to 0": ("5", "aromatic term"), "25 to 5 at 0.80 nm": ("25 at 0.80 nm", "5 at 0.80 nm"), "0.95 to 0.80 nm at 25": ("25 at 0.95 nm", "25 at 0.80 nm"), "0.95 to 0.80 nm at 5": ("5 at 0.95 nm", "5 at 0.80 nm")}


def kept(group, seq, note, packs, which=0):
    """Before and after, one value per packing (which: 0 kept, 1 meetings per 1000 pair-ns, 2 contacts followed)."""
    beads, limit = ("original", "6 peptides") if note == "original beads" else ("adapted", "5%"); n = 200 if note == "200 peptides" else SIZE.get(seq, 600); a, b = CHANGE.get(note) or CHANGE[group]
    return tuple(np.array([R[limit, beads, n, seq, c, str(p)][which] for p in packs]) for c in (a, b))


def table(which=0):
    out = {}
    for group, seq, note, _, _, packs in ROWS:
        a, b = kept(group, seq, note, packs, which); d = b - a; out[group, seq, note] = dict(before=a.mean(), after=b.mean(), change=d.mean(), packings=len(d), direction="up" if (d > 0).all() else "down" if (d < 0).all() else "mixed", values=d.tolist())
    return out


if __name__ == "__main__":
    import directions as D
    _, look = D.resolved(D.table()); K, M = table(), table(1); rows = []; tally = {}
    for k in K:
        g = look[(*k, "G")]; rows.append(dict(group=k[0], sequence=k[1], note=k[2], packings=g["packings"], kept_before=100 * K[k]["before"], kept_after=100 * K[k]["after"], kept=K[k]["direction"], meetings_before=M[k]["before"], meetings_after=M[k]["after"], meetings=M[k]["direction"], largest_change=g["change"], largest=g["direction"]))
        for name, q in (("kept", K), ("meetings", M)):
            if g["direction"] != "mixed": v = "unresolved" if q[k]["direction"] == "mixed" else "same" if q[k]["direction"] == g["direction"] else "opposite"; tally[name, v] = tally.get((name, v), 0) + 1
        r = rows[-1]; print(f"{k[0]:7s}{k[1]} {k[2]:24s} kept {r['kept_before']:5.1f} -> {r['kept_after']:5.1f} {r['kept']:5s}  meetings {r['meetings_before']:6.1f} -> {r['meetings_after']:6.1f} {r['meetings']:5s}  largest {r['largest_change']:+6.1f} {r['largest']}")
    with (DATA / "holding_directions.tsv").open("w", newline="") as f: w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(tally)
