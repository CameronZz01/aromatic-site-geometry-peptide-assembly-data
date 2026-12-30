#!/usr/bin/env python3
"""Draw Figure 1."""
from hashlib import sha256
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyBboxPatch
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "pymol_assets", ROOT.parent / "figures"
INK, MID, BLUE, RUST = "#192F41", "#425C70", "#176791", "#B54D23"
RULE = "#BCCDD8"
W, H, DPI = 504, 342, 600
font_manager.findfont("Arial", fallback_to_default=False)
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 8.8, "text.color": INK,
    "svg.fonttype": "none", "pdf.fonttype": 42, "svg.hashsalt": "wfd-figure1-f3",
    "savefig.facecolor": "white", "image.composite_image": False,
})

HASHES = {
    "fig1a_extended.png": "464076c0c5eac357ce16626f39c1e18cfe88a2837abeafd2fd025cee5a7764d6",
    "fig1a_compact.png": "28c54e52f442581822d41dbd4146d88936192fdcfbe338a16ef7b14b0f4ad44e",
    "fig1a_meta.json": "6cb03a39df3463a6faeb855ecfa7d885a4c38a6748d5e6a355568f8e276adaba",
    "fig1c_boxes_600dpi.png": "688b7ceaf8bc386957375ea85113dc46fe3df116d5c1027e42d039dbd5440061",
}


def coordinates(path):
    return {(r[17:20], r[12:16].strip()): np.array(r[30:54].split(), dtype=float)
            for r in path.read_text().splitlines() if r.startswith("ATOM")}


def validate_mapping(tag, meta):
    """Repeat the 12-bead projection from the 0.001 Å precision heavy-atom PDB."""
    aa = coordinates(DATA / f"fig1a_{tag}_aa.pdb")
    cg = coordinates(DATA / f"fig1a_{tag}_cg.pdb")
    assert len(aa) == 34 and len(cg) == 12

    def center(res, names, weights):
        return np.average([aa[res, name] for name in names.split()], axis=0, weights=weights)

    for res in ("TRP", "PHE", "ASP"):
        names = "N CA C O" + (" OXT" if res == "ASP" else "")
        xyz = center(res, names, [14, 12, 12, 16] + ([16] if res == "ASP" else []))
        np.testing.assert_allclose(xyz, cg[res, "BB"], atol=.0011)
    trp = [center("TRP", names, weights) for names, weights in
           [("CB CG", [12, 12]), ("CD1 NE1", [12, 14]),
            ("CE3 CZ3", [12, 12]), ("CZ2 CH2", [12, 12])]]
    trp.insert(2, np.mean(trp, axis=0))
    phe = [center("PHE", "CB CG CD1 CD2", [12, 12, 4, 4]),
           center("PHE", "CD1 CE1 CZ", [8, 12, 6]),
           center("PHE", "CD2 CE2 CZ", [8, 12, 6])]
    asp = [center("ASP", "CB CG OD1 OD2", [12, 12, 16, 16])]
    for res, points in zip(("TRP", "PHE", "ASP"), (trp, phe, asp)):
        for i, point in enumerate(points, 1):
            np.testing.assert_allclose(point, cg[res, f"SC{i}"], atol=.0011)
    assert meta["substituted_ring_beads"] == [4, 5, 6, 9, 10]
    assert meta["unchanged_aromatic_beads"] == [2, 3, 8]
    assert meta["virtual_site_bead"] == 4 and meta["torsion_beads"] == [2, 1, 7, 8]
    assert not set(meta["substituted_ring_beads"]).intersection(meta["torsion_beads"])
    d = np.linalg.norm(np.mean(trp, axis=0) - np.mean(phe, axis=0)) / 10
    x, y, z = np.diff([cg["TRP", "SC1"], cg["TRP", "BB"],
                       cg["PHE", "BB"], cg["PHE", "SC1"]], axis=0)
    phi = np.degrees(np.arctan2(np.linalg.norm(y) * np.dot(x, np.cross(y, z)),
                                np.dot(np.cross(x, y), np.cross(y, z))))
    assert abs(d - meta["d_mapped_nm"]) < .0002
    assert abs(phi - meta["torsion_2_1_7_8_gmx_deg"]) < .05
    print(f"{tag}: 12/12 mapped positions checked, d={d:.5f} nm, phi={phi:+.3f} deg")


def label(ax, x, y, s, **kwargs):
    kwargs.setdefault("ha", "center")
    ax.text(x, y, s, va="center", **kwargs)


def place(ax, im, cx, cy, width):
    height = im.height * width / im.width
    assert im.width * 72 / width >= DPI - .01
    ax.imshow(im, extent=[cx-width/2, cx+width/2, cy+height/2, cy-height/2],
              interpolation="none", origin="upper", zorder=0)


def geometry(ax):
    label(ax, 4, 10, "a", ha="left", weight="bold", size=11.2)
    meta = json.loads((DATA / "fig1a_meta.json").read_text())
    for tag, x in [("extended", 79), ("compact", 233)]:
        m = meta[tag]
        validate_mapping(tag, m)
        im = Image.open(DATA / f"fig1a_{tag}.png").convert("RGBA")
        im = im.crop(im.getchannel("A").getbbox())
        place(ax, im, x, 59, min(132, 86 * im.width / im.height))
        angle = f"{m['torsion_2_1_7_8_gmx_deg']:+.1f}°".replace("-", "−")
        label(ax, x, 121, f"d = {m['d_mapped_nm']:.2f} nm     φ = {angle}", size=9.0)
    for x, y, residue in [(34, 24, "Trp (W)"), (128, 12, "Asp"), (126, 106, "Phe (F)"),
                          (193, 9, "Phe (F)"), (182, 108, "Trp (W)"), (279, 107, "Asp")]:
        label(ax, x, y, residue, size=8.5, color=RUST if residue == "Asp" else BLUE)
    ax.plot([156, 156], [9, 126], color="#DAE4EA", lw=.6, ls=(0, (3, 3)))
    y = 141
    ax.plot([26, 40], [y, y], color=INK, lw=1.25, ls=(0, (2.5, 1.65)))
    label(ax, 45, y, "Site separation, d", ha="left", size=8.5)
    ax.plot([126, 139], [y, y], color=RUST, lw=2)
    label(ax, 144, y, "Torsion, φ", ha="left", size=8.5)
    ax.add_patch(Circle((207, y), 4.2, fc="#BCCFDC", ec=INK, lw=.8, ls=(0, (2, 2))))
    label(ax, 216, y, "Trp virtual site", ha="left", size=8.5)


def contacts(ax):
    ax.plot([310, 310], [5, 147], color=RULE, lw=.6)
    label(ax, 318, 10, "b", ha="left", weight="bold", size=11.2)
    pos = {"A": (345, 37), "B": (407, 37), "C": (469, 37),
           "W": (373, 116), "F": (441, 116)}
    partners = {"W": {"A", "B"}, "F": {"B", "C"}}
    shared = partners["W"] & partners["F"]
    assert shared == {"B"} and partners["W"] | partners["F"] == {"A", "B", "C"}
    for site, entries in partners.items():
        for p in sorted(entries):
            focus = p in shared
            ax.plot(*zip(pos[site], pos[p]), color=BLUE if focus else "#8499A9",
                    lw=2.6 if focus else .95, zorder=1)
    ax.plot(*zip(pos["W"], pos["F"]), lw=3, color=MID, zorder=1)
    for name, (x, y) in pos.items():
        if name in partners:
            ax.add_patch(Circle((x, y), 14, fc="#ECF4F8", ec=INK, lw=1, zorder=2))
            label(ax, x, y, name, weight="bold", size=10.6)
        else:
            focus = name in shared
            ax.add_patch(FancyBboxPatch((x-14, y-11), 28, 22, boxstyle="round,pad=0,rounding_size=4",
                                        fc=BLUE if focus else "white", ec=BLUE if focus else MID,
                                        lw=1.25 if focus else .8, zorder=2))
            label(ax, x, y, name, size=11.5 if focus else 9.8,
                  color="white" if focus else MID, weight="bold" if focus else "normal")


def boxes(ax):
    ax.plot([4, 500], [155, 155], color=MID, lw=.65)
    label(ax, 4, 167, "c", weight="bold", size=11.2, ha="left")
    for x, color, name in [(142, "#205A80", "Largest cluster"),
                           (229, "#6FA6D6", "Other clusters"), (310, "#D88C28", "Isolated")]:
        ax.plot(x, 167, marker="s", ms=6, mfc=color, mec="none")
        label(ax, x+7, 167, name, ha="left", size=8.6)
    for x, name in [(125, "Original (Q5/TC5)"), (379, "Adapted (Q4/SC4)")]:
        label(ax, x, 184, name, weight="bold", size=9.0)
        ax.plot([x-117, x+117], [192, 192], color=RULE, lw=.85)
    plate = Image.open(DATA / "fig1c_boxes_600dpi.png")
    assert plate.size == (4133, 959)
    place(ax, plate, W/2, 257, plate.width * 72 / DPI)
    for x, name in zip([64, 185, 319, 440], ["Retained", "Removed"]*2):
        label(ax, x, 328, name)


def main():
    for name, expected in HASHES.items():
        assert sha256((DATA / name).read_bytes()).hexdigest() == expected, name
    OUT.mkdir(exist_ok=True)
    fig = plt.figure(figsize=(W / 72, H / 72), dpi=144)
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, W), ylim=(H, 0))
    ax.set_axis_off()
    geometry(ax)
    contacts(ax)
    boxes(ax)
    fig.canvas.draw()
    bounds = []
    for t in ax.texts:
        box = t.get_window_extent()
        assert t.get_fontsize() >= 8.2 and all(fig.bbox.contains(*p) for p in box.get_points())
        assert not any(box.overlaps(b) for b in bounds), t.get_text()
        bounds.append(box)
    for ext, meta in [("pdf", {"CreationDate": None}), ("svg", {"Date": None}), ("png", {})]:
        fig.savefig(OUT / f"figure1.{ext}", dpi=DPI, metadata=meta)
    plt.close(fig)


if __name__ == "__main__":
    main()
