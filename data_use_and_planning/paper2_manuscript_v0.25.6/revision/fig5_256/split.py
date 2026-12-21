#!/usr/bin/env python3
"""Split the target-contact matrix from the all-peptide formation study.

Run with python3 -B in the original project tree. The saved ensemble data,
common-grid loader, plate geometry helpers and rendered scenes stay read-only.
All outputs are local to this directory.
"""
from pathlib import Path
from statistics import mean
import json
import sys

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("Run without -O so every input check is active.")
OUT = Path(__file__).resolve().parent
FIG_SOURCE = OUT.parents[1] / "figure_source"
sys.path.append(str(FIG_SOURCE))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
from matplotlib.transforms import ScaledTranslation
import numpy as np
from audit_panel_alignment import require_matplotlib_panel_alignment
from plates import (ARM, GRID, INK, MUTED, PANELS, PAPER, W_IN, Plate,
                    content_box, layout_icon, letter, picture, rows_axis)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Liberation Sans"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
})


def export(fig, stem, checks):
    fig.canvas.draw()
    assert abs(fig.get_figwidth() * 25.4 - 178) < 1e-6
    for suffix, labels, options in checks:
        require_matplotlib_panel_alignment(
            fig, json_out=OUT / f"{stem}{suffix}.alignment.json",
            overlay_svg=OUT / f"{stem}{suffix}.alignment.svg",
            tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True,
            require_panel_labels=labels, **options)
    fig.savefig(OUT / f"{stem}.pdf", dpi=600, metadata={"CreationDate": None})
    fig.savefig(OUT / f"{stem}.svg", dpi=600, metadata={"Date": None})
    fig.savefig(OUT / f"{stem}.png", dpi=600)
    plt.close(fig)


def figure5():
    import n200_and_transfer as n2
    root = next(path for path in PAPER.parents if (path / n2.REL).is_dir())
    rows = n2.data(root / n2.REL)
    # The two disjoint-edge layouts (SAME, CROSS) also use both sites on
    # both molecules. Keep the original three- or four-edge subset visible.
    archive = json.loads(n2.pinned(root / n2.REL / "RESULTS.json", n2.PINS["RESULTS.json"]))
    part, = [q for q in archive["parts"] if "earlier WFD term-operation four-cell design" in q["label"]]
    all_cells = {(r["cell"], r["batch"], r["metric"]): r["values"]
                 for r in part["corner_summaries"] if r["lag_ns"] == 1 and r["window"] == "primary"}
    cellmap = {"Neither":"X|X", "Neighbours only":"X|Y", "Target only":"Y|X", "Both":"Y|Y"}
    printed = {}
    for line in (PAPER / "tables" / "si_table_S4a_wfd_rows.md").read_text().splitlines():
        if not line.startswith("| WFD |"):
            continue
        fields = [f.strip() for f in line.strip("|").split("|")]
        if len(fields) != 6 or fields[1] not in cellmap:
            continue
        printed.setdefault(cellmap[fields[1]], []).append(fields[2:])
    # Table S4a prints every arm twice: the four exclusive multi-edge classes, then the totals M, X2, Y2.
    assert set(printed) == set(cellmap.values()) and all(len(v) == 2 for v in printed.values())
    for c, (classes, totals) in printed.items():
        for idx, b in enumerate(("A","B")):
            parts = {m: all_cells[c,b,"q."+m] for m in ("SAME","CROSS","E3","E4")}
            assert all(len(v) == 3 for v in parts.values())
            disjoint = 100 * mean(s + x for s, x in zip(parts["SAME"], parts["CROSS"]))
            m = 100 * mean(sum(s) for s in zip(*parts.values()))
            target, partner, e34 = rows[c,b]
            assert 0 <= e34 <= m <= 100 and abs(disjoint + e34 - m) < 1e-9
            shown = lambda col: float(col.split("/")[idx])
            assert all(abs(val - shown(col)) < .051 for val, col in zip((target, partner, disjoint, e34), classes))
            assert all(abs(val - shown(col)) < .051 for val, col in zip((m, target + m, partner + m), totals[:3]))
            rows[c,b] = (target, partner, e34, m)
    assert len(rows) == 8 and all(0 <= v <= 30 for row in rows.values() for v in row)
    labels = ("target_only_pct", "partner_only_pct", "three_four_edges_pct", "M_pct")
    source = [dict(arm=name, batch=b, **dict(zip(labels, rows[cell,b])))
              for name, cell in cellmap.items() for b in ("A", "B")]
    (OUT / "figure5.data.json").write_text(json.dumps(
        dict(inputs=n2.PINS, plotted_means=source), indent=2) + "\n")

    icon_dx, icon_dy, icon_pitch = 0.058, 0.047, 0.235
    icon_w = 2 * icon_pitch + 2 * icon_dx + 0.08
    f_left, f_gut, f_h = 1.42 + icon_w, 0.26, 1.12
    f_w = (W_IN - f_left - 0.10 - f_gut) / 2
    f_tops = (0.54, 0.54 + f_h + 0.31)
    p = Plate(f_tops[1] + f_h + 0.47)
    cells = [(cell, name) for name, cell in cellmap.items()]
    facets = []
    for k, (cell, title) in enumerate(cells):
        ax = p.axes(f_left + (k % 2) * (f_w + f_gut), f_tops[k // 2], f_w, f_h)
        facets.append(ax)
        rows_axis(ax)
        ax.set(xlim=(-0.8, 31), ylim=(-0.5, 3.5), xticks=[0, 10, 20, 30], yticks=[3, 2, 1, 0])
        ax.set_yticklabels(["2 : 1", "1 : 2", "2 : 2 (3–4 edges)",
                            "2 : 2 (all, M)"] if k % 2 == 0 else [])
        ax.tick_params(axis="y", pad=7 + (icon_w + 0.04) * 72)
        ax.axhspan(-0.5, 1.5, facecolor="#f0f5f9", zorder=0)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.text(0, 1, title, transform=ax.transAxes + ScaledTranslation(0, 3 / 72, p.fig.dpi_scale_trans), ha="left",
                va="bottom", fontsize=8, fontweight="bold")
        if k // 2 == 0:
            ax.set_xticklabels([])
        for batch, off, shape, fill in (("A", 0.155, "o", INK), ("B", -0.155, "^", "white")):
            ax.plot(rows[cell, batch], [3 + off, 2 + off, 1 + off, off], ls="none", marker=shape, ms=4.6, mfc=fill, mec=INK, mew=0.8,
                    zorder=4)
    # one layout of every class a row counts, drawn as in Figure 1g (circles: sites of the target; squares: sites of a
    # neighbour). The two joint rows share their first two icons: all joint use = three or four edges + two disjoint edges.
    row_masks = {3: (5,), 2: (3,), 1: (11, 15), 0: (11, 15, 9)}
    for top in f_tops:
        ov = p.axes(f_left - icon_w - 0.07, top, icon_w, f_h)
        ov.set(xlim=(0, icon_w), ylim=(0, f_h))
        ov.set_axis_off()
        for value, masks in row_masks.items():
            for c, mask in enumerate(masks):
                layout_icon(ov, 0.04 + icon_dx + c * icon_pitch, (value + 0.5) / 4 * f_h, mask, dx=icon_dx, dy=icon_dy, scale=0.87,
                            clip=False)
    p.text(0.06, 0.14, "WFD: one target and 199 neighbours", fontsize=9, fontweight="bold", va="center")
    p.text(0.06, f_tops[0] - 0.10, "Sites (target : partner)", fontsize=7.5, fontweight="bold", va="center")
    p.text(f_left + f_w + f_gut / 2, f_tops[1] + f_h + 0.35, "Target contacts (%)", ha="center", va="center",
           fontsize=8)
    p.fig.legend(handles=[Line2D([], [], marker=m, ms=4.6, ls="none", color=INK, mfc=fc, label=f"Batch {b}")
                          for m, b, fc in (("o", "A", INK), ("^", "B", "white"))],
                 loc="center right", bbox_to_anchor=(1 - 0.08 / W_IN, 1 - 0.14 / p.h), ncol=2, columnspacing=1.0,
                 handlelength=1.0, handletextpad=0.25, borderaxespad=0)
    grid = dict(axes=facets, panel_ids=["n", "y", "x", "xy"],
                row_groups=[["n", "y"], ["x", "xy"]],
                column_groups=[["n", "x"], ["y", "xy"]])
    export(p.fig, "figure5", [("", False, grid)])


def figureS13():
    import formation as fm
    time_ns, curves, pins, blocks = fm.load_curves()
    assert len(pins) == 18
    snaps = json.loads((PANELS / "figure6_snapshots.json").read_text())
    counts = {(s["seq"], s["arm"]): s["n"] for s in snaps["scenes"]}
    assert counts == {("KWW", "A"): 375, ("KWW", "H"): 142, ("KWW", "OFF"): 198,
                      ("WFD", "A"): 472, ("WFD", "H"): 203, ("WFD", "OFF"): 333}
    assert len(time_ns) == 350 and blocks == 126
    assert len(snaps["scenes"]) == 6 and (snaps["start_index"], snaps["time_ns"]) == (2, 150.5)
    for scene in snaps["scenes"]:
        assert scene["png"] == "cg_{seq}_{arm}.png".format(**scene)
        assert scene["run"] in pins
        assert fm.sha(PANELS / scene["png"]) == scene["png_sha256"]
        assert fm.sha(PANELS / scene["display_pdb"]) == scene["display_pdb_sha256"]
    crop = content_box([f"cg_{seq}_{arm}.png" for seq in ("KWW", "WFD") for arm in fm.ARMS], 18)
    provenance = dict(npz={r: q["sha256"] for r, q in pins.items()},
                      block_means_verified=blocks, points_per_trace=len(time_ns),
                      common_crop_px=list(map(int, crop)), frame_ns=snaps["time_ns"],
                      frame_sha256={s["run"]: s["png_sha256"] for s in snaps["scenes"]})
    (OUT / "figureS13.inputs.json").write_text(json.dumps(provenance, indent=2) + "\n")

    t_left, t_w = 0.56, 2.06
    s_left, s_gap = t_left + t_w + 0.28, 0.05
    tile_w = (W_IN - 0.03 - s_left - 2 * s_gap) / 3
    tile_h = tile_w * (crop[3] - crop[1]) / (crop[2] - crop[0])
    key_pt = 12.0                       # one line for the A / H / OFF key between the title of a and its axes
    r_top = 0.32 + key_pt / 72
    r_tops = (r_top, r_top + tile_h + 0.36)
    p = Plate(r_tops[1] + tile_h + 0.46)
    assert s_left + 3 * tile_w + 2 * s_gap < W_IN - 0.02
    # a, b: largest-component fraction; c: start 2 at 150.5 ns
    index = int(np.flatnonzero(time_ns == snaps["time_ns"]).item())
    traces, tiles = [], []
    for r, (seq, code) in enumerate((("KWW", "a"), ("WFD", "b"))):
        ax = p.axes(t_left, r_tops[r], t_w, tile_h)
        traces.append(ax)
        ax.axvline(snaps["time_ns"], color=MUTED, lw=0.7, ls=":", zorder=3)
        for arm in fm.ARMS:
            colour, dash = ARM[arm]
            for trace in curves[seq][arm]:
                ax.plot(time_ns, trace, color=colour, ls=dash, lw=0.6, alpha=0.40, zorder=2)
            ax.plot(time_ns, curves[seq][arm].mean(axis=0), color=colour, ls=dash, lw=1.7, zorder=4)
            value = curves[seq][arm][1, index]
            assert abs(600 * value - counts[seq, arm]) < 1e-9
            ax.plot(snaps["time_ns"], value, marker="o", ms=4.8, mfc="white", mec=colour, mew=1.0, ls="none", zorder=5)
        ax.set(xlim=(0, 350), ylim=(0, 1.02), xticks=[0, 100, 200, 300], yticks=[0, 0.5, 1])
        ax.set_yticklabels(["0", "0.5", "1"])
        ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
        letter(ax, code, f"{seq}, 600 peptides", dy=6.0 + (key_pt if r == 0 else 0.0))
        if r == 0:
            ax.set_xticklabels([])
            # line key directly under the title of a; it also serves b
            ax.legend(handles=[Line2D([], [], color=ARM[a][0], ls=ARM[a][1], lw=1.7, label=a) for a in fm.ARMS],
                      loc="lower left", bbox_to_anchor=(0, 1),
                      bbox_transform=ax.transAxes + ScaledTranslation(0, 1.5 / 72, p.fig.dpi_scale_trans),
                      ncol=3, handlelength=2.4, handletextpad=0.4, columnspacing=1.4, borderaxespad=0, borderpad=0,
                      labelcolor="linecolor", prop=dict(weight="bold", size=8))
        else:
            ax.set_xlabel("Time (ns)", labelpad=3)
        for c, arm in enumerate(fm.ARMS):
            im = p.axes(s_left + c * (tile_w + s_gap), r_tops[r], tile_w, tile_h)
            im.imshow(picture(f"cg_{seq}_{arm}.png", crop), interpolation="antialiased")
            im.set_axis_off()
            # each frame names its own arm (in the colour of its curve) and the size of its largest component
            tag = HPacker(children=[TextArea(arm, textprops=dict(color=ARM[arm][0], fontweight="bold", fontsize=7.5)),
                                    TextArea(f"{counts[seq, arm]}/600", textprops=dict(color=INK, fontsize=7.5))],
                          align="baseline", pad=0, sep=3)
            im.add_artist(AnnotationBbox(tag, (0.5, -0.03), xycoords=im.transAxes, box_alignment=(0.5, 1.0),
                                         frameon=False, pad=0, annotation_clip=False))
            tiles.append(im)
    letter(tiles[0], "c", "Start 2 at 150.5 ns", dy=6.0 + key_pt)
    p.text(0.13, (r_tops[0] + r_tops[1] + tile_h) / 2, "Largest-component fraction", rotation=90, rotation_mode="anchor",
           ha="center", va="center", fontsize=8)
    lettered = dict(axes=[*traces, tiles[0]], panel_ids=["a", "b", "c"],
                    column_groups=[["a", "b"]], row_groups=[["a", "c"]])
    grid = dict(axes=[*traces, *tiles], panel_ids=["a", "b", "c1", "c2", "c3", "c4", "c5", "c6"],
                row_groups=[["a", "c1", "c2", "c3"], ["b", "c4", "c5", "c6"]],
                column_groups=[["a", "b"], ["c1", "c4"], ["c2", "c5"], ["c3", "c6"]],
                exemptions=[dict(panels=["a", "b"], checks=["panel-width", "horizontal-gutter"],
                                 reason="Each trace plot is wider than the three identically sized "
                                        "snapshot tiles; only the tiles have equal spacing.")])
    export(p.fig, "figureS13", [("", True, lettered), (".grid", False, grid)])


if __name__ == "__main__":
    figure5()
    figureS13()
