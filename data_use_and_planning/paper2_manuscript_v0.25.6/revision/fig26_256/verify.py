"""Check the delivered figures against their rendered and numerical sources."""
import json

import numpy as np
import pymupdf
from PIL import Image, ImageChops

from figure2 import OUT, MANUSCRIPT, membership


def check(number, reference, replacements, dpi):
    stem = f"figure{number}"
    base = MANUSCRIPT / reference
    src_svg = base.with_suffix(".svg").read_text()
    dst_svg = (OUT / f"{stem}.svg").read_text()
    for old, new in replacements.items():
        assert src_svg.count(old) == dst_svg.count(new) == 1
        src_svg = src_svg.replace(old, new)
    if number in (6, 7):
        # This includes every embedded image, vector, colour, anchor and marker.
        assert src_svg == dst_svg
    with Image.open(OUT / f"{stem}.png") as image, Image.open(base.with_suffix(".png")) as prior:
        assert image.size == prior.size and abs(image.info["dpi"][0] - dpi) < 0.1
        if number == 2:
            region = (0, 150, image.width, 3200)
            assert not ImageChops.difference(image.crop(region).convert("RGB"),
                                            prior.crop(region).convert("RGB")).getbbox()
    for audit in ["alignment", "collisions"]:
        result = json.loads((OUT / f"{stem}.{audit}.json").read_text())
        assert result["verdict"] == "PASS" and not result["findings"]
    with pymupdf.open(OUT / f"{stem}.pdf") as pdf:
        page = pdf[0]
        assert abs(page.rect.width * 25.4 / 72 - 178) < 0.01
        if number == 2:
            verify_isolates(page)
        if number == 6:
            assert len(page.get_image_info()) == 4
    print(stem, "PASS")


def verify_isolates(page):
    rectangles = [d["rect"] for d in page.get_drawings() if d["fill"] is not None
                  and 380 < d["rect"].y0 < 500 and d["rect"].width > 0]
    labels = [w for w in page.get_text("words") if 380 < w[1] < 500 and w[4].endswith("%")]
    assert len(rectangles) == 24 and len(labels) == 8
    means = membership().reshape(8, 3)
    widths = np.array([r.width for r in rectangles]).reshape(8, 3)
    np.testing.assert_allclose(100 * widths / widths.sum(axis=1, keepdims=True),
                               means, rtol=0, atol=0.00003)
    assert [w[4] for w in labels] == [f"{v:.2f}%" for v in means[:, 2]]
    clearance = min(w[0] - r.x1 for w, r in zip(labels, rectangles[2::3]))
    assert clearance > 9
    print(f"2e: all 24 segment widths and 8 labels checked; minimum gap {clearance:.2f} pt.")


if __name__ == "__main__":
    check(2, "revision/display254/figure2", {
        "Change in direct neighbours": "Change in directly linked neighbours"}, 600)
    check(6, "figures/figure1", {
        "Unengaged ring": "Unengaged site", "Both X rings": "Both X sites",
        "Both Y rings": "Both Y sites", "All four rings": "All four sites",
        "Second Y ring given a bridge": "Second Y site given a bridge"}, 400)
    check(7, "figures/figure3", {"two-ring use": "two-site use"}, 400)
