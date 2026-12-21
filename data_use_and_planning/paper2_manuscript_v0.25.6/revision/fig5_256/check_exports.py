"""Independent, read-only regression of the final files against the archived plate."""
from pathlib import Path
import hashlib
import json
import re
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
import pymupdf

HERE = Path(__file__).resolve().parent


def read_svg(path):
    svg = ET.parse(path)
    assert len(svg.findall(".//{*}text")) > 10
    return [g for g in svg.iterfind(".//{*}g") if g.get("id", "").startswith("axes_")]


def direct_lines(ax):
    return [g for g in ax.findall("{*}g") if g.get("id", "").startswith("line2d_")]


def contact_pct(ax):
    # Independent x calibration from ticks 0 and 30. Marker order is A then B.
    ticks = [float(g.find(".//{*}use").get("x")) for g in ax.iterfind(".//{*}g")
             if g.get("id", "").startswith("xtick_")]
    assert len(ticks) == 4
    points = np.array([[float(use.get("x")) for use in g.iterfind(".//{*}use")]
                       for g in direct_lines(ax)])
    assert points.shape == (2, 4)
    return 30 * (points - ticks[0]) / (ticks[-1] - ticks[0])


def plotted_traces(ax):
    # Each path has only M/L coordinates. The two exports differ by translation.
    paths = [g.find("{*}path") for g in direct_lines(ax) if g.find("{*}path") is not None]
    assert len(paths) == 13  # 9 starts, 3 means and the vertical time reference
    for path in paths:
        d = path.get("d")
        assert not re.search("[A-KN-Za-z]", d)
        yield path.get("style"), np.fromstring(re.sub("[ML]", "", d), sep=" ").reshape(-1, 2)


for name, images in [("figure5", 0), ("figureS13", 6)]:
    with Image.open(HERE / f"{name}.png") as im:
        assert abs(im.info["dpi"][0] - 600) < 0.1
        assert abs(im.width / 600 * 25.4 - 178) < 0.05
        print(name, im.size, "px")
    with pymupdf.open(HERE / f"{name}.pdf") as doc:
        page = doc[0]
        assert len(doc) == 1 and abs(page.rect.width * 25.4 / 72 - 178) < 0.001
        assert page.get_text().strip()
        assert len(page.get_image_info()) == images
        print(name, round(page.rect.height * 25.4 / 72, 3), "mm tall")
    for check in ["alignment", "collision-audit"]:
        assert json.loads((HERE / f"{name}.{check}.json").read_text())["verdict"] == "PASS"

legacy_file = HERE.parents[1] / "figures" / "figure6.svg"
assert hashlib.sha256(legacy_file.read_bytes()).hexdigest() == (
    "0ac6c743b07b6afaf6c41e63e7decf907fdb421d8c240e69e62a1683e6935d9d")
legacy = read_svg(legacy_file)
assert json.loads((HERE / "figureS13.grid.alignment.json").read_text())["verdict"] == "PASS"
main = read_svg(HERE / "figure5.svg")
supp = read_svg(HERE / "figureS13.svg")
assert (len(legacy), len(main), len(supp)) == (14, 6, 8)
means = json.loads((HERE / "figure5.data.json").read_text())["plotted_means"]
fields = ["target_only_pct", "partner_only_pct", "three_four_edges_pct", "M_pct"]
want = np.array([[q[k] for k in fields] for q in means]).reshape(4, 2, 4)
for n in range(4):
    for img in (legacy, main):
        np.testing.assert_allclose(contact_pct(img[n]), want[n], rtol=0, atol=1e-6)
print("32 WFD means verified against old and new SVG markers")

for n in (0, 4):
    old, new = list(plotted_traces(legacy[6+n])), list(plotted_traces(supp[n]))
    shift = old[0][1][0] - new[0][1][0]
    for (style, pts), (style2, pts2) in zip(old, new):
        assert style == style2
        np.testing.assert_allclose(pts, pts2 + shift, rtol=0, atol=2e-6)
print("18 start traces, six means and two time references match after translation")
