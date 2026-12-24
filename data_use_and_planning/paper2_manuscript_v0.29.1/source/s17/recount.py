"""Rebuild the data of Figure S17 from the packing records and check them against the archived summaries."""
from collections import defaultdict
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "assets" / "data"
ARMS = {"A":"unmodified", "H":"aromatic term", "OFF":"both terms",
        "HPRIME":"other term", "k25":"25", "k5":"5",
        "N25":"25 at 0.80 nm", "N5":"5 at 0.80 nm",
        "F25":"25 at 0.95 nm", "F5":"5 at 0.95 nm"}


def read(table):
    with (DATA / (table + ".tsv")).open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def box(seq):
    return 1200 if seq in ("KFF","FFK","FKF") else 600


def key(row, field):
    return row["beads"], row["sequence"], int(row["peptides"]), row[field]


def put(db, cond, packing, value):
    assert packing not in db[cond] and np.isfinite(value)
    db[cond][packing] = value


def recalculate():
    partner, contact = defaultdict(dict), defaultdict(dict)
    for r in read("recount_three_cutoffs"):
        if float(r["cutoff_nm"]) == .6:
            k = (r["beads"], r["seq"], box(r["seq"]), ARMS[r["arm"]])
            put(partner, k, r["start"], float(r["U"]) - float(r["I"]))
    for r in read("small_box_runs"):
        if (r["boxes"] == "200 peptides" and float(r["cutoff_nm"]) == .6
                and r["arm"] in ("A","OFF") and r["window_ns"] == "50.5-349.5"):
            k = ("adapted", r["sequence"], 200, ARMS[r["arm"]])
            put(partner, k, r["packing"], float(r["one"]))
    conditions = read("conditions")
    assert len(conditions) == len(partner) == 32 and set(partner) == {key(r,"terms") for r in conditions}
    for r in read("cluster_contacts_runs"):
        lim, k = r["size_limit"], key(r,"change")
        if (r["gap_ns"], r["follow_ns"]) != ("10","20") or lim not in ("5%","6 peptides"):
            continue
        if k not in partner:
            assert k[2] == 200 and k[3].startswith("both terms, ")
            continue
        value = float(r["kept"])
        assert 0 <= value <= 1 and int(r["followed"]) > 0
        put(contact, (lim,) + k, r["packing"], 100 * value)
    points, raw = {}, {}
    for c, y in contact.items():
        lim, beads, seq, n, arm = c
        x = partner[c[1:]]
        assert x.keys() == y.keys() and len(x) == (6 if n == 200 or " at " in arm else 3)
        raw[c] = np.array([[x[i],y[i]] for i in sorted(x)])
        points[c] = raw[c].mean(axis=0)
    main = {c[1:]:p for c,p in points.items() if c[0] == "5%"}
    assert len(main) == 30 and all(k[0]=="adapted" for k in main)
    assert len(points) == 34 and sum(len(raw[c]) for c in raw if c[0]=="5%") == 114
    for r in conditions:
        c = ("5%" if r["beads"] == "adapted" else "6 peptides",) + key(r,"terms")
        np.testing.assert_allclose(points[c], [float(r["one"]), float(r["kept"])], atol=2e-10, rtol=0)
    reference = [r for r in read("trend_correlations")
                 if (r["size_limit"],r["gap_ns"],r["follow_ns"],r["measure"]) == ("5%","10","20","one")]
    assert len(reference) == 1 and int(reference[0]["conditions"]) == 30
    corr = np.corrcoef(np.array(list(main.values())).T)[0,1]
    np.testing.assert_allclose(corr, float(reference[0]["pearson"]), rtol=0, atol=1e-12)
    pairs = {}
    for label in ("WDF","WKW","FKF","adapted","original"):
        prefix = (("5%", "adapted", label, box(label)) if label.isupper()
                  else ("6 peptides", label, "WFD", 600))
        before = prefix + ("unmodified",)
        after = prefix + ("both terms" if label.isupper() else "aromatic term",)
        assert contact[before].keys() == contact[after].keys()
        diff = (raw[after]-raw[before]).mean(axis=0)
        np.testing.assert_allclose(diff, points[after] - points[before], rtol=0, atol=1e-12)
        pairs[label] = np.vstack([points[before],points[after],diff])
        for r in read("cluster_contacts_pairs"):
            if (r["size_limit"],r["gap_ns"],r["follow_ns"]) == (prefix[0],"10","20") and key(r,"change") == after[1:]:
                for cond, side in ((before,"before"),(after,"after")):
                    np.testing.assert_allclose(contact[cond][r["packing"]],100*float(r["kept_"+side]))
    with (HERE/"coordinates.tsv").open("w",encoding="utf-8",newline="") as out:
        w = csv.writer(out,delimiter="\t")
        w.writerow(["size_limit","beads","sequence","peptides","arm","packings","one","kept_pct","in_r"])
        for c,p in points.items():
            w.writerow([*c,len(raw[c]),*p,c[0]=="5%"])
    print("Pearson r:",corr)
    for label, entry in pairs.items():
        print(label, entry)
    return main, pairs, corr


if __name__ == "__main__":
    recalculate()
