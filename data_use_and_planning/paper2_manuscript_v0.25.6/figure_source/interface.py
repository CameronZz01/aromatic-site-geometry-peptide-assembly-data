"""Figure S8. python3 -B figure_source/interface.py (NumPy, networkx and Matplotlib)."""
from pathlib import Path
import csv
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation
from audit_panel_alignment import require_matplotlib_panel_alignment
from interface_extract import DATA, verify, PAIR, sha

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "figures"
QA = HERE / "qa"
INK = "#203347"
COL = np.array([[39, 110, 169], [225, 130, 56]])
LOCAL = [416, 278, 36]
# Representative witnesses of the two-disjoint-pairs criterion; not all contacts.
WITNESS = [{36: [(0, 11), (6, 10)], 278: [(10, 2), (11, 0)]},
           {36: [], 278: [(0, 0), (2, 11)]}]
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Arial"],
                     "font.size": 8, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "svg.hashsalt": "interface", "text.color": INK})


def spheres(p, bounds, group, radius, width):
    """Orthographic point-sphere renderer. All sites submitted once; depth test per pixel."""
    x, y, depth = p.reshape(-1, 3).T
    left, right, bottom, top = bounds
    scale = width / (right - left)
    height = int(round((top-bottom)*scale))
    px = (x-left)*scale
    py = (top-y)*scale
    r = scale*radius
    assert min(px.min(), py.min(), width-px.max(), height-py.max()) > r
    rgb = np.full((height, width, 3), 255, np.uint8)
    z = np.full((height, width), -np.inf)
    for a, b, c, color in zip(px, py, depth, COL[np.repeat(group, 12)]):
        rect = np.s_[int(b-r):int(b+r)+1, int(a-r):int(a+r)+1]
        j, i = np.ogrid[rect]
        u, v = (i+.5-a)/r, (j+.5-b)/r
        q = 1-u*u-v*v
        h = np.sqrt(q.clip(0))
        level = c + radius*h
        visible = (q >= 0) & (level > z[rect])
        if not visible.any():
            continue
        z[rect][visible] = level[visible]
        light = np.clip(.8*h-.34*u-.49*v, 0, 1)[visible, None]
        shade = (.42+.65*light) * color + 80*light**14
        rgb[rect][visible] = shade.clip(0, 255)
    return np.dstack((rgb, np.isfinite(z).astype(np.uint8)*255))


def title(ax, code, label):
    for pos, text, size in [(0, code, 10), (13, label, 8)]:
        at = ax.transAxes + ScaledTranslation(pos/72, 4/72, ax.figure.dpi_scale_trans)
        ax.text(0, 1, text, fontweight="bold", fontsize=size, va="baseline", transform=at)


def distances(xyz, names):
    """All 12 x 12 distances for each candidate peptide pair; 1-based display identifiers."""
    rows = []
    for k, t in enumerate((515.5, 517.5)):
        for i, j in PAIR:
            chosen = WITNESS[k][i]
            d = np.linalg.norm(xyz[k, i, :, None] - xyz[k, j], axis=-1)
            assert all(d[u, v] <= .6 for u, v in chosen)
            assert len({u for u, v in chosen}) == len(chosen) == len({v for u, v in chosen})
            assert len(chosen) == (0 if k == 1 and i == 36 else 2)
            assert np.count_nonzero(d <= .6) == ({36: 3, 278: 5}, {36: 0, 278: 9})[k][i]
            for u, v in np.ndindex(d.shape):
                rows.append([t, i+1, u+1, names[u], j+1, v+1, names[v],
                             format(d[u, v], ".12f"), int(d[u, v] <= .6), int((u, v) in chosen)])
    with (DATA/"scene_contacts.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("time_ns peptide_i bead_i site_i peptide_j bead_j site_j distance_nm within_cutoff dashed".split())
        w.writerows(rows)


def main():
    with np.load(DATA / "scene.npz") as s:
        xyz, group = verify(s)
        assert np.array_equal(s["group"], group) and np.array_equal(s["unwrapped_nm"], xyz)
        assert list(s["time_ps"]) == [515500, 517500]
        bonds, names = s["links0"], s["bead_names"]
    distances(xyz, names)
    # One right-handed basis for both frames and both rows. Unit = nm.
    a, b = .035, -.14
    basis = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
    c, s = np.cos(a), np.sin(a)
    basis = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]) @ basis
    c, s = np.cos(b), np.sin(b)
    basis = np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) @ basis
    assert np.isclose(np.linalg.det(basis), 1)
    p = (xyz - [3, 0, 14.4]) @ basis.T
    fig, axes = plt.subplots(2, 2, figsize=(178/25.4, 134/25.4), dpi=300,
                             gridspec_kw={"height_ratios":[54, 59]})
    fig.subplots_adjust(left=.01, right=.99, top=1-12/134, bottom=3/134, hspace=12/113, wspace=.055)
    fig.text(.08, .98, "WFD   |   Orientation term removed      •      Fixed groups:", va="center", ha="left")
    for x, size, color in zip([.59, .76], [253, 347], COL):
        fig.text(x, .98, f"{size} peptides", color=color*.75/255, weight="bold", va="center")
    bounds = [[-9.5, 15, -8.6, 6.8], [-1.57, 1.57, -.97, 1.19]]
    for k, time in enumerate([515.5, 517.5]):
        for r in [0, 1]:
            ax = axes[r, k]
            ax.axis("off")
            extent = bounds[r]
            ids = LOCAL if r else np.arange(600)
            image = spheres(p[k, ids], extent, group[ids], .056 if r else .215, 2060)
            ax.imshow(image, extent=extent, origin="upper", interpolation="none", zorder=2)
            # Calibrated scale bars in data coordinates.
            x, y = extent[0]+.03*(extent[1]-extent[0]), extent[2]+.065*(extent[3]-extent[2])
            length = .5 if r else 5
            ax.plot([x, x+length], [y, y], color=INK, lw=1.7, solid_capstyle="butt", zorder=4)
            ax.text(x+length/2, y+.04*(extent[3]-extent[2]), f"{length} nm", va="bottom", ha="center", zorder=4)
            if r == 0:
                result = ["600", "253 + 347"][k]
                title(ax, "ab"[k], f"{time} ns | After deleting edge 279–417: {result}")
                a, b, c, d = bounds[1]
                for color, lw in [("white", 2.3), (INK, 1)]:
                    ax.add_patch(Rectangle((a, c), b-a, d-c, facecolor="none", lw=lw, ec=color, zorder=5))
                continue
            title(ax, "cd"[k], ["Two cross-group edges: 37–417 and 279–417", "One cross-group edge: 279–417"][k])
            for i in LOCAL:
                for u, v in bonds:
                    ax.plot(*p[k, i, [u, v], :2].T, color=COL[group[i]]*.74/255, lw=2.5, zorder=1)
            for i, pairs in WITNESS[k].items():
                for u, v in pairs:
                    xy = np.stack([p[k, i, u, :2], p[k, 416, v, :2]])
                    ax.plot(*xy.T, lw=1.4, dashes=(2, 1.4), color=INK, zorder=1)
            labels = [[(-.99,.02), (1.29,.85), (1.09,-.46)], [(-1.28,.31), (.94,.86), (1.26,-.46)]]
            for i, coord in zip(LOCAL, labels[k]):
                ax.text(*coord, str(i+1), ha="center", va="center", weight="bold", fontsize=9,
                        color=COL[group[i]]*.72/255, zorder=5)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, json_out=QA/"interface.alignment.json",
                                       tolerance_pt=1.5, gutter_tolerance_pt=1.5,
                                       require_panel_labels=True, strict=True)
    fig.savefig(OUT/"interface.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUT/"interface.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUT/"interface.png", dpi=300)
    fig.savefig(OUT/"interface.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    from PIL import Image
    with Image.open(OUT / "interface.png") as preview:
        preview.thumbnail((1122, 850))
        preview.save(QA / "interface_review.png")
    plt.close(fig)
    report = {"run": "WFD_r2_H", "scene_sha256": sha(DATA/"scene.npz"),
              "distances_sha256": sha(DATA/"scene_contacts.tsv"), "figure_sha256": sha(OUT/"interface.pdf"),
              "basis_rows": basis.tolist(), "origin_nm": [3, 0, 14.4], "bounds_nm": bounds,
              "beads_per_frame": [7200, 7200], "edge_count_verified": [2183, 2179],
              "component_sizes_after_test": [[600], [253, 347]], "group_253_ids": (np.where(group == 0)[0]+1).tolist(),
              "group_347_ids": (np.where(group == 1)[0]+1).tolist()}
    (QA/"interface.scene.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
