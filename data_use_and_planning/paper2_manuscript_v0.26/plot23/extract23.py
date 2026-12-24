"""Build the four plotting tables from archived run-level windows.

Usage: python extract23.py <manuscript-root> <figure-review-root>
The tables are sufficient to run figures23.py without either archive.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "data"
SIZES = {"WFD": 600, "KWW": 600, "KFF": 1200, "FFK": 1200}


def read(path):
    with path.open(encoding="utf-8") as rows:
        return list(csv.DictReader(rows, delimiter="\t"))


def index(rows, *keys):
    result = {tuple(row[k] for k in keys): row for row in rows}
    assert len(result) == len(rows)
    return result


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-7)


def save(name, rows, n):
    assert len(rows) == n
    fields = tuple(rows[0].keys())
    OUT.mkdir(exist_ok=True)
    with (OUT / f"{name}.tsv").open("w", encoding="utf-8", newline="") as fh:
        table = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    print(f"{name}: {n} rows")


def main(archive, review):
    src = review / "source/data"
    ref2, ref3 = [json.loads((src / f"figure{i}.json").read_text()) for i in (2, 3)]
    tables = archive / "revision"
    box = index(read(tables / "edge_overlap/figure1_checks_and_box.tsv"), "model", "packing", "arm")
    partitions = index(read(tables / "network252/degree_arms.tsv"), "model", "seq", "start", "arm")
    kww = index(read(src / "kww_partition.tsv"), "seq", "start", "arm")
    two, three_a, three_b, three_c = [], [], [], []
    for seq, model in (("WFD", "native"), *((seq, "adapted") for seq in SIZES)):
        beads = "original" if model == "native" else "adapted"
        for s in range(3):
            pair = []
            for j, arm in enumerate(("A", "H")):
                start = str(s + 1)
                run = dict(sequence=seq, beads=beads, peptides=SIZES[seq], packing=start,
                           aromatic_term=("retained", "removed")[j])
                if seq == "KWW":
                    row = kww[seq, start, arm]
                    first, other, iso = (float(row[k]) for k in ("largest", "other", "isolated"))
                else:
                    row = partitions[model, seq, start, arm]
                    first, iso = (float(row[k]) for k in ("first", "isolates"))
                    other = 100 - first - iso
                check([first, other, iso], ref3[f"{model}/{seq}/{arm}"][s])
                check(first + other + iso, 100)
                assert min(first, other, iso) >= 0
                three_a.append(dict(run, largest_pct=first, other_clusters_pct=other, isolated_pct=iso))
                if seq == "WFD":
                    b = box[model, start, arm]
                    assert int(b["frames"]) == 300 and float(b["coefficient"]) == (75, 0)[j]
                    u, i, o, g = (float(b[k]) for k in ("U", "I", "O", "G"))
                    check(first, 100 * g)
                    for key, v in zip(("O", "iso", "one", "G"), (100 * o, iso, u - i, 100 * g)):
                        check(v, ref2[f"{model}/{key}"][s][j])
                    pair.append([u + i, i, u - i])
                    two.append(dict(run, sharing_pct=100 * o, isolated_pct=iso, one_site=u-i,
                                    largest_pct=100*g, site_contacts=u+i, shared=i))
            if seq == "WFD":
                delta = np.subtract(pair[1], pair[0])
                check(delta, [ref2[f"{model}/balance"][k][s] for k in ("contacts", "shared", "one_site")])
                check(delta[2], delta[0] - 2 * delta[1])

    free = index([r for r in read(archive / "tables/p1/run_windows.tsv")
                  if (r["seq"], r["lo"], r["hi"]) == ("WFD", "50", "350")], "start", "k")
    held = index(read(tables / "new_si/data/crossed.tsv"), "band", "start", "k")
    for band, target in (("free", None), ("F", 0.95), ("N", 0.80)):
        for s in range(3 if not target else 6):
            for j, k in enumerate((75, 25, 5, 0) if not target else (25, 5)):
                run = dict(sequence="WFD", beads="adapted", packing=s+1, coefficient_kJ_per_mol=k)
                if target:
                    row = held[band, str(s+1), str(k)]
                    run.update(target_nm=target)
                    d, o, g = (float(row[k]) for k in ("d_nm_300", "O", "G"))
                else:
                    row = free[str(s+1), str(k)]
                    assert int(row["frames"]) == 300
                    d, o, g = (float(row[k]) for k in ("d", "share", "lcc"))
                for key, v in zip(("Site spacing", "Sharing", "Largest cluster"), (d, 100*o, 100*g)):
                    check(v, ref3[f"held/{band}/{key}"][s][j] if target else ref3[f"free/{k}/{key}"][s])
                (three_c if target else three_b).append(dict(run, spacing_nm=d, sharing_pct=100*o,
                                                             largest_pct=100*g))
    save("figure2_packings", two, 12)
    save("figure3a_packings", three_a, 30)
    save("figure3b_packings", three_b, 12)
    save("figure3c_packings", three_c, 24)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive", type=Path)
    ap.add_argument("review", type=Path)
    main(**vars(ap.parse_args()))
