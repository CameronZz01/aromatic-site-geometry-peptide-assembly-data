#!/usr/bin/env python3
"""Check the printed Figures S3 and S9 (figures/s3.pdf, figures/s9.pdf) against the result files they were drawn from.

These two figures are re-styled versions of figureS3_rmse and figure2 in paper2_manuscript_v0.25.6. The script that drew
the re-styled versions was not kept. This check reads the numbers and marker positions from the PDF files, compares
them with the recorded results and writes the plotted values to figureS3_S9_values.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pymupdf

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "paper2_manuscript_v0.25.6" / "figure_source"
FIG = HERE.parent / "figures"
sys.path.insert(0, str(OLD))
import plates                                              # noqa: E402
import core_figures as cf                                  # noqa: E402

rows = []


def numbers(page):
    out = []
    for t in page.get_text().replace("−", "-").split("\n"):
        out += [t.strip()]
    return out


# Figure S3: root-mean-square errors, 2 windows x 4 arms x 3 estimates
tr, d1, _ = plates._transfer()
page = pymupdf.open(FIG / "s3.pdf")[0]
text = numbers(page)
bars = sorted((r["rect"] for r in page.get_drawings() if r["fill"] and r["rect"].height > 4 and r["rect"].height < 9
               and r["rect"].width > 20), key=lambda r: (r.x0 > 250, r.y0))
want = []
for window in ("main", "main_shift300"):
    for config, arm in tr.GROUPS:
        g = d1["windows"][window]["groups"][config][arm]["errors"]["on_support"]
        for key, label in (("six_parent_mean", "all distances"), ("layer_mean", "target range"), ("registered", "weighted bins")):
            want.append((window, config, arm, label, 100 * g[key]["rmse"]))
assert len(bars) == len(want) == 24, len(bars)
scale = np.median([b.width / w[4] for b, w in zip(bars, want)])
for b, w in zip(bars, want):
    assert f"{w[4]:.2f}" in text and abs(b.width / scale - w[4]) < 0.02, (w, b.width / scale)
    rows.append(("S3", w[0], w[1], w[2], w[3], repr(w[4])))

# Figure S9: matched arms, unrestrained reference and model differences
binding = cf.load(cf.CI / "ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json")["result_sha256"]
res, values = (cf.bound(cf.CI, f"direction/{k}.json", binding[f"direction/{k}.json"]) for k in ("RESULTS", "VALUES"))
main = res["primary"]
page = pymupdf.open(FIG / "s9.pdf")[0]
text = " ".join(numbers(page))
centres = [((d["rect"].x0 + d["rect"].x1) / 2, (d["rect"].y0 + d["rect"].y1) / 2, d) for d in page.get_drawings()]
points = []
for conf in cf.CONFIGS:
    arm = {"unrestrained": list(main["reference"]["values"][conf])}
    for key in ("far", "near"):
        by = {f'{r["batch"]} p{r["packing"]}': r["windows"]["main"]["delta_prime"] for r in values["runs"]
              if (r["configuration"], r["arm"]) == (conf, key)}
        arm[key] = [by[n] for n in res["start_order"]]
    for key, v in arm.items():
        for n, x in zip(res["start_order"], v):
            points.append((conf, n, key, 100 * x))
            rows.append(("S9", "main", conf, key, n, repr(100 * x)))
    t = main["question1"][conf]
    mean = 100 * np.mean(t["tau"])
    assert f"Near - separated: {mean:.2f}" in text, mean
for label, g in (("unrestrained", main["reference"]["G_U"]), ("far", main["question2"]["far"]["G_arm"]),
                 ("near", main["question2"]["near"]["G_arm"])):
    assert f"{100 * g['value']:+.2f}" in text, label
    rows.append(("S9", "main", "AA-F minus AA-C", label, "value; low; high",
                 "; ".join(repr(100 * g[k]) for k in ("value", "lo", "hi"))))
g = main["question2"]["near"]["G_arm"]
assert f"[{100 * g['lo']:.2f}, {100 * g['hi']:+.2f}]" in text
# marker positions: x axis from -15 to 20 in each panel, ticks give the scale
ticks = {}
for block in page.get_text("words"):
    t = block[4].replace("−", "-")
    if t in ("0", "20"):
        ticks.setdefault(t, []).append((block[0] + block[2]) / 2)
zero, twenty = sorted(ticks["0"])[:2], sorted(ticks["20"])[:2]
worst = 0
for conf, n, key, v in points:
    k = list(cf.CONFIGS).index(conf)
    x = zero[k] + v * (twenty[k] - zero[k]) / 20
    row = res["start_order"].index(n)
    near = [abs(c[0] - x) for c in centres if c[2]["rect"].width < 8 and c[2]["rect"].height < 8]
    worst = max(worst, min(near) / ((twenty[k] - zero[k]) / 20))
assert worst < 0.15, worst
with open(HERE / "figureS3_S9_values.tsv", "w", encoding="utf-8") as f:
    f.write("figure\twindow\tmodel\tarm\titem\tpercentage_points\n")
    f.writelines("\t".join(r) + "\n" for r in rows)
print(f"PASS: 24 bars of Figure S3; 36 markers (largest offset {worst:.3f} points) and 3 model differences of Figure S9")
