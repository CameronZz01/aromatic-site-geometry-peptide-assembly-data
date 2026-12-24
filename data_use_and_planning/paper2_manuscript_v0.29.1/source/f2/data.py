"""Validate signed WFD arm and pairing exports, then extract the primary contrast."""
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
QA = ROOT / "qa" / "fig2"
QA.mkdir(parents=True, exist_ok=True)
DIGESTS = {
    "runs": "f5d3b0d97c0299a7f2b96afc62ed9940a6bb93184505d0f6c1e1ed66043424c2",
    "pairs": "c4f34a9e7ae0362c3bc852b5a551c6ca8c9e289fe9ef8150975ae1db38062f58",
}
CELLS = ("Q5_TC5", "Q4_TC5", "Q5_SC4", "Q4_SC4")
PACKINGS = (1, 2, 3)
SHELLS = (0.55, 0.60, 0.65)
ARMS = ("A", "H")
METRICS = ("I", "U", "G_pct", "linked_pct", "W", "F", "sites")


def load(table):
    path = HERE / (table + ".tsv")
    if sha256(path.read_bytes()).hexdigest() != DIGESTS[table]:
        raise ValueError(f"Input differs from signed export: {table}")
    records = {}
    with path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (float(row.pop("cutoff")), row.pop("cell"), int(row.pop("packing")))
            if table == "runs":
                key += (row.pop("arm"),)
            else:
                assert row.pop("match_G") == "MATCH"
            assert key not in records
            records[key] = {k: float(v) for k, v in row.items()}
    return records


def validate():
    runs, pairs = load("runs"), load("pairs")
    assert set(runs) == set(product(SHELLS, CELLS, PACKINGS, ARMS))
    assert set(pairs) == set(product(SHELLS, CELLS, PACKINGS))
    residuals = []
    for (cut, cell, num), pair in pairs.items():
        a, h = (runs[cut, cell, num, arm] for arm in ARMS)
        partial = cut != 0.60 and cell in ("Q5_TC5", "Q4_SC4")
        for arm in (a, h):
            assert 0 < arm["G_pct"] <= arm["linked_pct"] <= 100
            assert 0 <= arm["I"] <= arm["U"] <= 599 and 0 <= arm["O_pct"] <= 100
            residuals.extend((arm["U"] - arm["I"] - arm["one"],
                              arm["U"] + arm["I"] - arm["sites"]))
            if partial:
                assert np.isnan([arm["W"], arm["F"]]).all()
            else:
                assert arm["I"] <= min(arm["W"], arm["F"]) <= max(arm["W"], arm["F"]) <= arm["U"]
                residuals.append(arm["W"] + arm["F"] - arm["sites"])
        residuals.extend([a["G_pct"] - pair["G75"], h["G_pct"] - pair["G0"],
                          a["linked_pct"] - pair["linked75"]])
        for key, col in (("G_pct", "D_pp"), ("U", "d_U"), ("I", "d_I"), ("sites", "d_sites"),
                         ("one", "d_one"), ("O_pct", "d_O_pp")):
            residuals.append(h[key] - a[key] - pair[col])
    assert np.isfinite(residuals).all() and np.max(np.abs(residuals)) < 1e-9
    print(len(runs), "arms and", len(pairs), "pairs at three cutoffs; max residual",
          np.max(np.abs(residuals)))

    values = {}
    with (QA / "primary.tsv").open("w") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["cell", "metric", "packing", "retained", "removed", "change"])
        for cell, metric in product(CELLS, METRICS):
            levels = np.array([[runs[0.60, cell, p, t][metric] for t in ARMS] for p in PACKINGS])
            assert levels.shape == (3, 2) and np.isfinite(levels).all()
            diffs = levels[:, 1] - levels[:, 0]
            values[cell, metric] = levels
            for p, level, diff in zip(PACKINGS, levels, diffs):
                out.writerow([cell, metric, p, *level, diff])
            out.writerow([cell, metric, "mean", *levels.mean(axis=0), diffs.mean()])
    return values
