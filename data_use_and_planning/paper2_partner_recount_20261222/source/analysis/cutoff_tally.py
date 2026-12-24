"""Do the directions in Figure 4 depend on the contact cutoff? 96 larger-box runs and the 200-peptide KWW boxes, 3 cutoffs.

  python cutoff_tally.py ../data/recount_three_cutoffs.tsv ../data/small_box_runs.tsv ../data/cutoff_directions.tsv"""
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1], encoding="utf8"), delimiter="\t"))
D = {(r["cutoff_nm"], r["beads"], r["seq"], r["arm"], int(r["start"])): {k: float(v) for k, v in r.items() if k not in ("cutoff_nm", "beads", "seq", "arm", "start")} for r in rows}
for r in csv.DictReader(open(sys.argv[2], encoding="utf8"), delimiter="\t"):
    if (r["boxes"], r["window_ns"]) == ("200 peptides", "50.5-349.5"):      # same measures, stored in percent
        D[r["cutoff_nm"], "adapted, 200 peptides", r["sequence"], r["arm"], r["packing"]] = dict(O=float(r["O"]) / 100, U=float(r["U"]), I=float(r["U"]) - float(r["one"]), G=float(r["G"]) / 100, degree=float(r["degree"]), closure=float(r["closure"]) / 100, isolated=1 - float(r["linked"]) / 100)
COMPARE = [("original", "WFD", "A", "H")] + [("adapted", q, "A", "H") for q in ("WFD", "KWW", "KFF", "FFK")] + [("adapted", q, "A", "OFF") for q in ("WFD", "KWW", "KFF", "FFK", "WDF", "WKW", "FKF")]
COMPARE += [("adapted", "WFD", "k25", "k5"), ("adapted", "WFD", "F25", "F5"), ("adapted, 200 peptides", "KWW", "A", "OFF")]
F = dict(linked=lambda r: 1 - r["isolated"], closure=lambda r: r["closure"], degree=lambda r: r["degree"], U=lambda r: r["U"], O=lambda r: r["O"], one=lambda r: r["U"] - r["I"], G=lambda r: r["G"])
out = []
for c in ("0.55", "0.60", "0.65"):
    same, opp = dict.fromkeys(F, 0), dict.fromkeys(F, 0)
    for b, q, a, z in COMPARE:
        s = sorted(k[4] for k in D if k[:4] == (c, b, q, a)); row = dict(cutoff_nm=c, beads=b, sequence=q, before=a, after=z, packings=len(s))
        for m, f in F.items():
            d = [f(D[c, b, q, z, i]) - f(D[c, b, q, a, i]) for i in s]; row[m] = "up" if min(d) > 0 else "down" if max(d) < 0 else "mixed"
        for m in F:
            same[m] += row[m] == row["G"] != "mixed"; opp[m] += {row[m], row["G"]} == {"up", "down"}
        out.append(row)
    print(c, "same as G", same, "opposite", opp)
with open(sys.argv[3], "w", newline="") as f:
    w = csv.DictWriter(f, out[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
