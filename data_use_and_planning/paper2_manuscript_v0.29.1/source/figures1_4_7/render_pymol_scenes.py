#!/usr/bin/env python3
"""Render the molecules of Figures 1a and 7b, in this folder: pymol -cq -r render_pymol_scenes.py (PyMOL 3.1.8)."""
import json
from pathlib import Path
from pymol import cmd, cgo

ASSETS = Path("pymol_assets").resolve()

COLORS = {
    "steel_blue":   [0.125, 0.353, 0.502],
    "deep_navy":    [0.098, 0.220, 0.322],
    "tc4_teal":     [0.180, 0.490, 0.530],
    "burnt_orange": [0.718, 0.322, 0.145],
    "warm_amber":   [0.800, 0.510, 0.140],
    "asp_coral":    [0.835, 0.455, 0.345],
    "mid_gray":     [0.580, 0.635, 0.680],
    "light_gray":   [0.780, 0.815, 0.845],
    "pale_slate":   [0.720, 0.770, 0.810],
    "charcoal":     [0.160, 0.210, 0.260],
    "open_teal":    [0.095, 0.560, 0.425],
    "block_red":    [0.780, 0.280, 0.140],
    "border_purp":  [0.520, 0.230, 0.540],
    "nb_aro":       [0.520, 0.630, 0.720],
    "nb_polar":     [0.830, 0.820, 0.780],
}


def init_common():
    cmd.reinitialize()
    for k, rgb in COLORS.items():
        cmd.set_color(k, rgb)
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 0)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_gain", 0.08)
    cmd.set("ray_trace_color", "charcoal")
    cmd.set("ambient", 0.45)
    cmd.set("direct", 0.55)
    cmd.set("spec_reflect", 0.25)
    cmd.set("spec_power", 35)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("transparency_mode", 2)


def add_dashed_cgo(name, p1, p2, rgb, radius=0.09, dash=0.35, gap=0.22):
    import math
    dx, dy, dz = p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]
    L = math.sqrt(dx * dx + dy * dy + dz * dz)
    if L < 1e-6:
        return
    ux, uy, uz = dx / L, dy / L, dz / L
    obj = []
    pos = 0.0
    while pos < L:
        end = min(pos + dash, L)
        a = [p1[0] + ux * pos, p1[1] + uy * pos, p1[2] + uz * pos]
        b = [p1[0] + ux * end, p1[1] + uy * end, p1[2] + uz * end]
        obj.extend([cgo.CYLINDER, a[0], a[1], a[2], b[0], b[1], b[2],
                    radius, rgb[0], rgb[1], rgb[2], rgb[0], rgb[1], rgb[2]])
        pos += dash + gap
    cmd.load_cgo(obj, name)


def add_cylinder_cgo(name, p1, p2, rgb, radius=0.14):
    obj = [cgo.CYLINDER, p1[0], p1[1], p1[2], p2[0], p2[1], p2[2],
           radius, rgb[0], rgb[1], rgb[2], rgb[0], rgb[1], rgb[2]]
    cmd.load_cgo(obj, name)


def add_vsite_marker(name, center, r_ring=2.14, rgb=None):
    import math
    if rgb is None:
        rgb = COLORS["deep_navy"]
    cx, cy, cz = center
    obj = [cgo.COLOR, 0.98, 0.98, 0.98, cgo.SPHERE, cx, cy, cz, 0.38]
    n_seg = 36
    rad_tube = 0.048
    for plane in ("xy", "xz", "yz"):
        for k in range(n_seg):
            if k % 2 == 1:
                continue
            a0 = 2.0 * math.pi * k / n_seg
            a1 = 2.0 * math.pi * (k + 0.85) / n_seg
            if plane == "xy":
                p0 = (cx + r_ring * math.cos(a0), cy + r_ring * math.sin(a0), cz)
                p1 = (cx + r_ring * math.cos(a1), cy + r_ring * math.sin(a1), cz)
            elif plane == "xz":
                p0 = (cx + r_ring * math.cos(a0), cy, cz + r_ring * math.sin(a0))
                p1 = (cx + r_ring * math.cos(a1), cy, cz + r_ring * math.sin(a1))
            else:
                p0 = (cx, cy + r_ring * math.cos(a0), cz + r_ring * math.sin(a0))
                p1 = (cx, cy + r_ring * math.cos(a1), cz + r_ring * math.sin(a1))
            obj.extend([cgo.CYLINDER, p0[0], p0[1], p0[2], p1[0], p1[1], p1[2],
                        rad_tube, rgb[0], rgb[1], rgb[2], rgb[0], rgb[1], rgb[2]])
    cmd.load_cgo(obj, name)


def render_fig1a():
    meta = json.loads((ASSETS / "fig1a_meta.json").read_text())
    for tag in ("extended", "compact"):
        init_common()
        cmd.load(str(ASSETS / f"fig1a_{tag}_aa.pdb"), "aa")
        cmd.load(str(ASSETS / f"fig1a_{tag}_cg.pdb"), "cg")
        cmd.hide("everything")

        cmd.show("sticks", "aa")
        cmd.set("stick_radius", 0.16, "aa")
        cmd.set("stick_ball", 1, "aa")
        cmd.set("stick_ball_ratio", 1.35, "aa")
        cmd.color("charcoal", "aa and elem C")
        cmd.color("deep_navy", "aa and (resn TRP+PHE) and not name N+CA+C+O+OXT+OT1+OT2 and elem C")
        cmd.color("tv_blue", "aa and elem N")
        cmd.color("firebrick", "aa and elem O")

        cmd.show("spheres", "cg")
        cmd.set("sphere_transparency", 0.60, "cg")
        cmd.alter("cg and b < 15", "vdw=2.42")
        cmd.alter("cg and b > 15 and b < 25", "vdw=2.32")
        cmd.alter("cg and b > 25 and b < 35", "vdw=1.88")
        cmd.alter("cg and b > 35 and b < 45", "vdw=2.12")
        cmd.alter("cg and b > 45", "vdw=2.20")
        cmd.rebuild("cg")
        cmd.color("warm_amber", "cg and b < 15")
        cmd.color("light_gray", "cg and b > 15 and b < 25")
        cmd.color("tc4_teal", "cg and b > 25 and b < 35")
        cmd.color("steel_blue", "cg and b > 35 and b < 45")
        cmd.color("asp_coral", "cg and b > 45")

        m = meta[tag]
        add_vsite_marker("vsite4", m["vsite_sc3_A"], r_ring=2.14, rgb=COLORS["deep_navy"])

        for nm, a, b in [("t1", m["sc1_w_A"], m["bb_w_A"]),
                         ("t2", m["bb_w_A"], m["bb_f_A"]),
                         ("t3", m["bb_f_A"], m["sc1_f_A"])]:
            add_cylinder_cgo(nm, a, b, COLORS["burnt_orange"], radius=0.145)

        # Dashed line between Trp and Phe site centers
        add_dashed_cgo("site_sep", m["w_cent_A"], m["f_cent_A"], COLORS["charcoal"], radius=0.10, dash=0.45, gap=0.30)

        cmd.orient("all")
        cmd.turn("x", -15)
        cmd.turn("y", 10 if tag == "extended" else -10)
        cmd.zoom("all", buffer=2.3)
        out_png = ASSETS / f"fig1a_{tag}.png"
        cmd.ray(1500, 1150)
        cmd.png(str(out_png), dpi=600)
        print(f"[PyMOL] Rendered {out_png.name}")


def render_fig7b():
    meta = json.loads((ASSETS / "fig7b_edges.json").read_text())
    init_common()
    cmd.load(str(ASSETS / "fig7b_triad.pdb"), "triad")
    cmd.hide("everything")

    cmd.select("ringA", "chain A and b > 40")
    cmd.select("ringB", "chain B and b > 40")
    cmd.select("ringC", "chain C and b > 40")
    cmd.select("nonring", "triad and b < 20")

    cmd.show("sticks", "triad")
    cmd.set("stick_radius", 0.11, "nonring")
    cmd.set("stick_radius", 0.21, "ringA or ringB or ringC")
    cmd.set("stick_ball", 1, "ringA or ringB or ringC")
    cmd.set("stick_ball_ratio", 1.28, "ringA or ringB or ringC")

    cmd.color("pale_slate", "chain A and nonring")
    cmd.color("light_gray", "(chain B or chain C) and nonring")
    # Highlight indole ring carbons + heteroatom nitrogens
    cmd.color("steel_blue", "ringA and elem C")
    cmd.color("burnt_orange", "ringB and elem C")
    cmd.color("warm_amber", "ringC and elem C")
    cmd.color("tv_blue", "(ringA or ringB or ringC) and elem N")
    for i, e in enumerate(meta["edges"]):
        if not e["passes_040"]:
            col = COLORS["border_purp"]  # 0.445 nm borderline edge (drops at 0.40 nm)
            rad = 0.085
        elif e["pair"] == "KWW5_WKW29":
            col = COLORS["burnt_orange"]
            rad = 0.095
        else:
            col = COLORS["charcoal"]
            rad = 0.095
        add_dashed_cgo(f"edge_{i}", e["p1_A"], e["p2_A"], col, radius=rad, dash=0.25, gap=0.17)

    cmd.reset()
    cmd.turn("x", -18)
    cmd.turn("y", 8)
    cmd.zoom("triad", buffer=2.4)
    cmd.ray(2000, 1450)
    cmd.png(str(ASSETS / "fig7b_triad.png"), dpi=600)
    print("[PyMOL] Rendered fig7b_triad.png")

    view = cmd.get_view()
    def cam_proj(pt):
        import numpy as np
        R_v = np.array(view[:9]).reshape(3, 3)
        orig = np.array(view[12:15])
        # world -> camera = (pt - orig) @ R_v
        return ((np.array(pt) - orig) @ R_v).tolist()

    anchors = {}
    for ch, res_list in [("A", [2, 3]), ("B", [1, 3]), ("C", [1, 3])]:
        for r in res_list:
            coords = cmd.get_coords(f"chain {ch} and resi {r} and b > 40", 1)
            cent = coords.mean(axis=0).tolist()
            anchors[f"{ch}_W{r}"] = dict(xyz_A=cent, cam=cam_proj(cent))
    for i, e in enumerate(meta["edges"]):
        mid = [0.5 * (e["p1_A"][k] + e["p2_A"][k]) for k in range(3)]
        anchors[f"edge_{i}_{e['pair']}_s{e['s1']}s{e['s2']}"] = dict(
            d_atom_nm=e["d_atom_nm"], passes_040=e["passes_040"], xyz_A=mid, cam=cam_proj(mid)
        )
    (ASSETS / "fig7b_anchors.json").write_text(json.dumps(anchors, indent=2) + "\n")


if __name__ == "__main__":
    render_fig1a()
    render_fig7b()
    print("ALL PYMOL RENDERS COMPLETE!")
