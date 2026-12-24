"""Every matched change of an orientation term or of the site spacing in single-sequence boxes of 200 or more tripeptides.

Six local measures and the largest cluster, 50.5-349.5 ns, one value per run. A direction is reported only if every
matched packing has the same sign. Figure 4 shows the comparisons in which the largest cluster itself has a direction;
data/directions.tsv lists all of them. The 32-peptide boxes are left out because one cluster holds 96-100% of the
peptides in every condition (data/small_box_runs.tsv). Reads the paper's own tables plus the exact recount of the public trajectories."""
import csv
import numpy as np
from style import *

rd = lambda p: list(csv.DictReader(p.open(encoding="utf8"), delimiter="\t"))
MEASURES = ("linked", "O", "U", "one", "degree", "closure", "G")
box = {(r["arm"], int(r["packing"])): r for r in rd(PAPER / "revision/edge_overlap/figure1_checks_and_box.tsv") if r["model"] != "adapted"}
iso = {(r["arm"], int(r["start"])): float(r["isolates"]) for r in rd(PAPER / "revision/network252/degree_arms.tsv") if r["seq"] == "WFD" and r["model"] != "adapted"}
count = {(r["seq"], r["arm"], int(r["start"])): r for r in rd(DATA / "partner_recount.tsv")}
strength = {(r["k"], int(r["run"].split("_")[1][1:])): r for r in rd(PAPER / "tables/p1/run_windows.tsv") if (r["seq"], r["lo"], r["hi"]) == ("WFD", "50", "350")}
small = {(r["sequence"], r["arm"], r["packing"]): r for r in rd(DATA / "small_box_runs.tsv") if (r["boxes"], r["window_ns"], r["cutoff_nm"]) == ("200 peptides", "50.5-349.5", "0.60")}
crossed = {(r["k"], r["band"], int(r["start"])): r for r in rd(PAPER / "revision/new_si/data/crossed.tsv")}


def original(arm):
    def f(s):
        r = box[arm, s]; U, I = float(r["U"]), float(r["I"])
        return (100 - iso[arm, s], 100 * float(r["O"]), U, U - I, float(r["degree"]), 100 * float(r["closure"]), 100 * float(r["G"]))
    return f


def tri(seq, arm):
    def f(s):
        r = {k: float(v) for k, v in count[seq, arm, s].items() if k not in ("seq", "start", "arm")}
        return (100 * (1 - r["isolated"]), 100 * r["O"], r["U"], r["U"] - r["I"], r["degree"], 100 * r["closure"], 100 * r["G"])
    return f


def free(k):
    def f(s):
        r = strength[k, s]; U, I = float(r["U"]), float(r["I"])
        return (100 * (1 - float(r["isolate_fraction"])), 100 * float(r["share"]), U, U - I, float(r["degree"]), 100 * float(r["transitivity"]), 100 * float(r["lcc"]))
    return f


def held(k, band):
    def f(s):
        r = crossed[k, band, s]; U, I = float(r["U_all"]), float(r["I_all"])
        return (100 * (1 - float(r["isolates"]) / 600), 100 * float(r["O"]), U, U - I, float(r["degree"]), 100 * float(r["closure"]), 100 * float(r["G"]))
    return f


def few(seq, arm):
    return lambda s: tuple(float(small[seq, arm, s][m]) for m in MEASURES)


THREE, SIX, BATCHES = (1, 2, 3), (1, 2, 3, 4, 5, 6), ("A1", "A2", "A3", "B1", "B2", "B3")
# group, sequence, note, before, after, packings
ROWS = [("one", "WFD", "original beads", original("A"), original("H"), THREE)]
ROWS += [("one", q, "", tri(q, "A"), tri(q, "H"), THREE) for q in ("WFD", "KWW", "KFF", "FFK")]
for q in ("WFD", "KWW", "KFF", "FFK", "WDF", "WKW", "FKF"):
    ROWS += [("both", q, "", tri(q, "A"), tri(q, "OFF"), THREE)] + ([("both", q, "200 peptides", few(q, "A"), few(q, "OFF"), BATCHES)] if q in ("WFD", "KWW") else [])
ROWS += [("weaker", "WFD", "25 to 5", free("25"), free("5"), THREE), ("weaker", "WFD", "25 to 5 at 0.95 nm", held("25", "F"), held("5", "F"), SIX)]
ROWS += [("other", q, "other term removed", tri(q, "A"), tri(q, "HPRIME"), THREE) for q in ("WFD", "KWW")]
ROWS += [("other", "WFD", "75 to 25", free("75"), free("25"), THREE), ("other", "WFD", "5 to 0", free("5"), free("0"), THREE),
         ("other", "WFD", "25 to 5 at 0.80 nm", held("25", "N"), held("5", "N"), SIX),
         ("other", "WFD", "0.95 to 0.80 nm at 25", held("25", "F"), held("25", "N"), SIX), ("other", "WFD", "0.95 to 0.80 nm at 5", held("5", "F"), held("5", "N"), SIX)]


def table():
    out = []
    for group, seq, note, before, after, packs in ROWS:
        a, b = (np.array([g(s) for s in packs]) for g in (before, after)); d = b - a
        for j, q in enumerate(MEASURES):
            up, down = int((d[:, j] > 0).sum()), int((d[:, j] < 0).sum())
            out.append(dict(group=group, sequence=seq, note=note, measure=q, before=a[:, j].mean(), after=b[:, j].mean(), change=d[:, j].mean(),
                            packings=len(d), up=up, down=down, direction="up" if up == len(d) else "down" if down == len(d) else "mixed", values=";".join(f"{v:.6g}" for v in d[:, j])))
    return out


def resolved(t):
    """Comparisons in which the largest cluster changes in one direction in every packing, in the order of ROWS."""
    keys = list(dict.fromkeys((r["group"], r["sequence"], r["note"]) for r in t))
    look = {(r["group"], r["sequence"], r["note"], r["measure"]): r for r in t}
    return [k for k in keys if look[(*k, "G")]["direction"] != "mixed"], look


if __name__ == "__main__":
    t = table(); keep, look = resolved(t)
    with (DATA / "directions.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, t[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(t)
    for group, seq, note, *_ in ROWS:
        k = (group, seq, note); print(f"{'*' if k in keep else ' '} {group:7s}{seq:4s}{note:22s}", "  ".join(f"{q}:{look[(*k, q)]['direction']:5s}{look[(*k, q)]['change']:+7.2f}" for q in MEASURES))
    print(len(ROWS), "comparisons,", len(keep), "with a direction for the largest cluster")
    for q in MEASURES[:-1]:
        s = [(look[(*k, q)]["direction"], look[(*k, "G")]["direction"]) for k in keep]
        print(f"{q:8s} same {sum(a == b for a, b in s):2d}  opposite {sum(a != b and a != 'mixed' for a, b in s):2d}  mixed {sum(a == 'mixed' for a, b in s):2d}")
