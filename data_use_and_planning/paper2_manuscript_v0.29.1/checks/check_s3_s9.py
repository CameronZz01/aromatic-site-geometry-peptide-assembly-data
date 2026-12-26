#!/usr/bin/env python3
"""Check the values drawn in Figures S3 and S9 against the result files."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
VALUES = HERE.parent / "source" / "si_vectors"
sys.path.insert(0, str(HERE.parents[1] / "paper2_manuscript_v0.25.6" / "figure_source"))
import plates
import core_figures as cf

tr, d1, _ = plates._transfer()
with (VALUES / "s3.values.csv").open() as f:
    bars = list(csv.DictReader(f))
want = [(window, config, arm, method, d1["windows"][key]["groups"][config][a]["errors"]["on_support"][method]["rmse"])
        for key, window in (("main", "Primary"), ("main_shift300", "Shifted"))
        for config, a in tr.GROUPS for arm in ({"near": "Near", "far": "Separated"}[a],)
        for method in ("six_parent_mean", "layer_mean", "registered")]
assert len(bars) == len(want) == 24
for r, w in zip(bars, want):
    assert (r["window"], r["configuration"], r["arm"], r["method"]) == w[:4]
    assert float(r["rmse"]) == w[4] and float(r["rmse_points"]) == 100 * w[4]

binding = cf.load(cf.CI / "ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json")["result_sha256"]
res, values = (cf.bound(cf.CI, f"direction/{k}.json", binding[f"direction/{k}.json"]) for k in ("RESULTS", "VALUES"))
main = res["primary"]
drawn = json.loads((VALUES / "s9.data.json").read_text())
assert drawn["starts"] == res["start_order"]
for conf in cf.CONFIGS:
    arms = [list(main["reference"]["values"][conf])]
    for key in ("far", "near"):
        by = {f'{r["batch"]} p{r["packing"]}': r["windows"]["main"]["delta_prime"] for r in values["runs"]
              if (r["configuration"], r["arm"]) == (conf, key)}
        arms.append([by[n] for n in res["start_order"]])
    assert np.allclose(drawn["values"][conf], 100 * np.array(arms), rtol=0, atol=1e-10)
    tau = 100 * np.array(main["question1"][conf]["tau"])
    half = t.ppf(.975, 5) * tau.std(ddof=1) / np.sqrt(6)
    assert np.allclose(drawn["near_minus_separated_paired_95"][conf], [tau.mean(), tau.mean() - half, tau.mean() + half], rtol=0, atol=1e-9)
for name, g in (("Unrestrained", main["reference"]["G_U"]), ("Separated", main["question2"]["far"]["G_arm"]),
                ("Near", main["question2"]["near"]["G_arm"])):
    assert np.allclose(drawn["AA-F_minus_AA-C_Welch_95"][name], [100 * g[k] for k in ("value", "lo", "hi")], rtol=0, atol=1e-10)
print("PASS: 24 bars of Figure S3; 36 points, 2 paired and 3 model differences of Figure S9")
