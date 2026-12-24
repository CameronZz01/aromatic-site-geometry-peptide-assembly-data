"""The 23 comparisons of directions.py at contact cutoffs of 0.55, 0.60 and 0.65 nm, all counted from the archived 1 ns frames.

Writes data/cutoff_directions.tsv and prints, for each cutoff, how often every local measure follows the largest cluster."""
import csv
import numpy as np
import directions as D, holding as H
from style import DATA

rd = lambda n: csv.DictReader((DATA / n).open(encoding="utf8"), delimiter="\t"); V = {}
for r in rd("recount_three_cutoffs.tsv"):
    U, I = float(r["U"]), float(r["I"]); V[r["cutoff_nm"], r["beads"], 600 if r["seq"][0] == "W" or r["seq"][1] == "W" else 1200, r["seq"], r["arm"], r["start"]] = (1 - float(r["isolated"]), float(r["O"]), U, U - I, float(r["degree"]), float(r["closure"]), float(r["G"]))
for r in rd("small_box_runs.tsv"):
    if (r["boxes"], r["window_ns"]) == ("200 peptides", "50.5-349.5"): V[r["cutoff_nm"], "adapted", 200, r["sequence"], r["arm"], r["packing"]] = tuple(float(r[m]) for m in D.MEASURES)
ARM = {"unmodified": "A", "aromatic term": "H", "both terms": "OFF", "other term": "HPRIME", "25": "k25", "5": "k5", "25 at 0.95 nm": "F25", "5 at 0.95 nm": "F5", "25 at 0.80 nm": "N25", "5 at 0.80 nm": "N5"}
rows = []
for c in ("0.55", "0.60", "0.65"):
    tally = {m: dict(same=0, opposite=0, unresolved=0) for m in D.MEASURES}; n = 0; odd = {m: [] for m in ("one", "O")}
    for group, q, note, _, _, packs in D.ROWS:
        beads = "original" if note == "original beads" else "adapted"; size = 200 if note == "200 peptides" else H.SIZE.get(q, 600); a, b = (ARM[x] for x in H.CHANGE.get(note) or H.CHANGE[group])
        d = np.array([np.subtract(V[c, beads, size, q, b, str(p)], V[c, beads, size, q, a, str(p)]) for p in packs]); way = ["up" if (x > 0).all() else "down" if (x < 0).all() else "mixed" for x in d.T]
        rows.append(dict(cutoff_nm=c, group=group, sequence=q, note=note, packings=len(d), **dict(zip(D.MEASURES, way)))); g = way[-1]
        if g == "mixed": continue
        n += 1
        for m, w in zip(D.MEASURES, way): tally[m]["unresolved" if w == "mixed" else "same" if w == g else "opposite"] += 1
        for m, want in (("one", g), ("O", {"up": "down", "down": "up"}[g])):
            if rows[-1][m] != want: odd[m].append(f"{q} {note}")
    print(c, "nm: largest cluster has a direction in", n, "of", len(D.ROWS), {m: tuple(t.values()) for m, t in tally.items()}, "exceptions", odd)
with (DATA / "cutoff_directions.tsv").open("w", newline="") as f: w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
old = {(r["group"], r["sequence"], r["note"]): {} for r in D.table()}
for r in D.table(): old[r["group"], r["sequence"], r["note"]][r["measure"]] = r["direction"]
print("differences from directions.tsv at 0.60 nm:", [(r["sequence"], r["note"], m, r[m], old[r["group"], r["sequence"], r["note"]][m]) for r in rows if r["cutoff_nm"] == "0.60" for m in D.MEASURES if r[m] != old[r["group"], r["sequence"], r["note"]][m]])
