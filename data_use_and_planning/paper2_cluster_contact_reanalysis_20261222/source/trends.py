"""Local counts against the time that clusters stay joined, one mean per condition, under several definitions of a contact.

Writes data/conditions.tsv (32 conditions, main definition), data/trend_correlations.tsv and data/partner_balance.tsv (the
23 comparisons of figure 4b).  python trends.py"""
import csv
import numpy as np
from scipy import stats
import directions as D, holding as H
from style import DATA

RUN = {(r["size_limit"], r["gap_ns"], r["follow_ns"], r["beads"], int(r["peptides"]), r["sequence"], r["change"], r["packing"]): float(r["kept"]) for r in csv.DictReader((DATA / "cluster_contacts_runs.tsv").open(), delimiter="\t")}
SEQ = ("WFD", "KWW", "KFF", "FFK", "WDF", "WKW", "FKF"); COL = {m: i for i, m in enumerate(D.MEASURES)}


def conditions(limit, gap, follow):
    """(beads, peptides, sequence, terms) -> local measures and kept, averaged over packings."""
    out = {}
    for group, q, note, before, after, packs in D.ROWS:
        old = note == "original beads"; n = 200 if note == "200 peptides" else H.SIZE.get(q, 600)
        for c, f in zip(H.CHANGE.get(note) or H.CHANGE[group], (before, after)):
            k = ("original" if old else "adapted", n, q, c)
            if k not in out: out[k] = np.r_[np.mean([f(s) for s in packs], 0), 100 * np.nanmean([RUN["6 peptides" if old else limit, gap, follow, *k, str(p)] for p in packs])]
    return out


def write(name, rows):
    with (DATA / name).open("w", newline="") as f: w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


rows = []
for limit, gap, follow in (("5%", "10", "20"), ("2.5%", "10", "20"), ("10%", "10", "20"), ("5%", "5", "20"), ("5%", "20", "20"), ("5%", "10", "10"), ("5%", "10", "50")):
    C = conditions(limit, gap, follow); new = [k for k in C if k[0] == "adapted"]; y, ally = (np.array([C[k][-1] for k in s]) for s in (new, C)); q = np.array([k[2] for k in new])
    for m in ("one", "O", "U", "degree", "closure", "linked"):
        x, allx = (np.array([C[k][COL[m]] for k in s]) for s in (new, C)); r = lambda a, b: stats.pearsonr(a, b)[0]
        inside = lambda v: np.concatenate([v[q == s] - v[q == s].mean() for s in SEQ])          # differences between conditions of one sequence only
        rows.append(dict(size_limit=limit, gap_ns=gap, follow_ns=follow, measure=m, conditions=len(new), pearson=r(x, y), spearman=stats.spearmanr(x, y)[0], weakest_without_one_sequence=min((r(x[q != s], y[q != s]) for s in SEQ), key=abs),
                         within_sequences=r(inside(x), inside(y)), spearman_with_original_beads=stats.spearmanr(allx, ally)[0], pearson_with_original_beads=r(allx, ally)))
write("trend_correlations.tsv", rows); C = conditions("5%", "10", "20")
write("conditions.tsv", [dict(beads=k[0], peptides=k[1], sequence=k[2], terms=k[3], **{m: v[i] for m, i in COL.items()}, kept=v[-1]) for k, v in C.items()])
_, look = D.resolved(D.table()); bal = []
for group, q, note, *_ in D.ROWS:
    d = {m: look[group, q, note, m]["change"] for m in ("U", "one", "G")}; I = d["U"] - d["one"]; bal.append(dict(group=group, sequence=q, note=note, site_contacts=d["U"] + I, shared=I, different_partners=d["U"], one_site=d["one"], largest=d["G"], largest_direction=look[group, q, note, "G"]["direction"]))
write("partner_balance.tsv", bal)
if __name__ == "__main__":
    for r in rows: print(r["size_limit"], r["gap_ns"], r["follow_ns"], r["measure"], *(f"{k} {v:+.2f}" for k, v in r.items() if isinstance(v, float)))
    for r in bal: print(f"{r['group']:7s}{r['sequence']} {r['note']:24s} contacts {r['site_contacts']:+.2f} shared {r['shared']:+.2f} one-site {r['one_site']:+.2f} largest {r['largest']:+.1f} {r['largest_direction']}")
