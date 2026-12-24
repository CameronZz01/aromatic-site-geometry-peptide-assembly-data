#!/usr/bin/env python3
"""Stage 2.1: Headless PyMOL 3.1.8 ray-tracing of all verified 3D molecular panels:
  - fig1a_extended.png & fig1a_compact.png (AA sticks overlaid with exact production Martini 3 beads:
    ONLY 5 ring beads 4,5,6,9,10 substituted TC5->SC4; bead 4 marked as virtual site;
    beads 2,3,8 unchanged so torsion 2-1-7-8 is visibly disjoint from ring substitution)
  - fig4a_isolated.png, fig4a_assembled.png & fig4a_probe_inset.png (exact frozen 24-arm probe library,
    mol #134: 66/384 -> 3/384, plus real rigid WFD probe molecule inset)
  - fig7b_triad.png (exact 160 ns KWW #5 + WKW #29 + WKW #25 triad with 5 ring heavy-atom connectors)

Run via: /Applications/PyMOL.app/Contents/MacOS/PyMOL -c -q -r render_pymol_scenes.py
"""
import json
from pathlib import Path
from pymol import cmd, cgo

ASSETS = Path("<project>/data_use_and_planning/paper2_ring_atom_and_context_analyses_20261224/08_stage2_figures/pymol_assets")

# Palette aligned with manuscript figures (#205A80 steel blue, #B75225 burnt orange, #1B8A6B teal, #C87D20 amber)
COLORS = {
    "steel_blue":   [0.125, 0.353, 0.502],   # #205A80
    "deep_navy":    [0.098, 0.220, 0.322],   # #193852
    "tc4_teal":     [0.180, 0.490, 0.530],   # #2E7D87 (Trp SC1 retained TC4)
    "burnt_orange": [0.718, 0.322, 0.145],   # #B75225
    "warm_amber":   [0.800, 0.510, 0.140],   # #CC8224
    "asp_coral":    [0.835, 0.455, 0.345],   # #D57458 (Asp carboxylate SQ5n)
    "mid_gray":     [0.580, 0.635, 0.680],   # #94A2AD
    "light_gray":   [0.780, 0.815, 0.845],   # #C7D0D7
    "pale_slate":   [0.720, 0.770, 0.810],
    "charcoal":     [0.160, 0.210, 0.260],
    "open_teal":    [0.095, 0.560, 0.425],   # #188F6C (open probe path)
    "block_red":    [0.780, 0.280, 0.140],   # #C74724 (neighbor-blocked path)
    "border_purp":  [0.520, 0.230, 0.540],   # #853B8A (0.445 nm borderline edge)
    "nb_aro":       [0.520, 0.630, 0.720],   # muted neighbor aromatic
    "nb_polar":     [0.830, 0.820, 0.780],   # muted neighbor polar/backbone
}


def init_common():
    cmd.reinitialize()
    for k, rgb in COLORS.items():
        cmd.set_color(k, rgb)
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 0)  # transparent PNG background for seamless Matplotlib compositing!
    cmd.set("ray_trace_mode", 1)         # crisp subtle dark outlines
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
    """Crisp thin geodesic 2-ring halo + tiny white core sphere marking virtual site bead 4 (Trp SC3)."""
    import math
    if rgb is None:
        rgb = COLORS["deep_navy"]
    cx, cy, cz = center
    obj = [cgo.COLOR, 0.98, 0.98, 0.98, cgo.SPHERE, cx, cy, cz, 0.38]
    n_seg = 36
    rad_tube = 0.048
    for plane in ("xy", "xz", "yz"):
        for k in range(n_seg):
            if k % 2 == 1:  # crisp dashed geodesic ring so inner Trp ring sticks stay 100% visible!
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


# ---------------------------------------------------------------------------
# 1. Render Figure 1a: Extended (-167.6 deg, 1.10 nm) & Compact (+2.5 deg, 0.60 nm) WFD
#    AA sticks inside exact production Martini 3 CG bead spheres!
# ---------------------------------------------------------------------------
def render_fig1a():
    meta = json.loads((ASSETS / "fig1a_meta.json").read_text())
    for tag in ("extended", "compact"):
        init_common()
        cmd.load(str(ASSETS / f"fig1a_{tag}_aa.pdb"), "aa")
        cmd.load(str(ASSETS / f"fig1a_{tag}_cg.pdb"), "cg")
        cmd.hide("everything")

        # All-atom sticks: crisp CPK with deep-navy aromatic carbons so rings pop inside beads
        cmd.show("sticks", "aa")
        cmd.set("stick_radius", 0.16, "aa")
        cmd.set("stick_ball", 1, "aa")
        cmd.set("stick_ball_ratio", 1.35, "aa")
        cmd.color("charcoal", "aa and elem C")
        cmd.color("deep_navy", "aa and (resn TRP+PHE) and not name N+CA+C+O+OXT+OT1+OT2 and elem C")
        cmd.color("tv_blue", "aa and elem N")
        cmd.color("firebrick", "aa and elem O")

        # Martini 3 CG beads matching exact production WFD_A.itp vs PEP_0.itp:
        #   10 (1,11): TERM_Q (Q5 -> Q4)                   -> warm_amber
        #   20 (7):    MID_BB (P2, unchanged)              -> light_gray
        #   30 (2,3,8): ARO_FIXED (TC4, TN6d, SC4)         -> tc4_teal (unchanged! includes torsion ends 2 & 8)
        #   38 (4):    RING_SUB_VS (TC5 -> SC4, vsite)     -> steel_blue + dashed geodesic vsite cage
        #   42 (5,6,9,10): RING_SUB (TC5 -> SC4)           -> steel_blue
        #   50 (12):   ASP_SC (SQ5n, unchanged)            -> asp_coral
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
        # Mark virtual site bead 4 (Trp SC3) distinctly
        add_vsite_marker("vsite4", m["vsite_sc3_A"], r_ring=2.14, rgb=COLORS["deep_navy"])

        # Highlight the 4-bead scFix torsion path: 2(SC1 W, teal) - 1(BB W, amber) - 7(BB F, gray) - 8(SC1 F, teal)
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


# ---------------------------------------------------------------------------
# 2. Render Figure 4a: Same frozen WFD target alone vs surrounded by assembly
#    IDENTICAL camera view, coordinates, and probe rays!
# ---------------------------------------------------------------------------
def render_fig4a():
    meta = json.loads((ASSETS / "fig4a_rays.json").read_text())
    init_common()
    cmd.load(str(ASSETS / "fig4a_target.pdb"), "tgt")
    cmd.load(str(ASSETS / "fig4a_neighbors.pdb"), "nbr")
    cmd.hide("everything")

    # Target WFD beads: crisp spheres + backbone/side-chain bonds
    cmd.show("spheres", "tgt")
    cmd.alter("tgt", "vdw=2.15")
    cmd.alter("tgt and name BB", "vdw=2.35")
    cmd.rebuild("tgt")
    cmd.color("light_gray", "tgt and b < 25")     # backbone
    cmd.color("steel_blue", "tgt and b > 35 and b < 43")  # Trp aromatic
    cmd.color("deep_navy", "tgt and b > 43 and b < 48")   # Phe aromatic
    cmd.color("warm_amber", "tgt and b > 48")     # Asp carboxylate

    # Connect CG beads inside target WFD manually via distance-based bonds (<= 4.5 A within target)
    cmd.bond("tgt and resi 1 and name BB", "tgt and resi 2 and name BB")
    cmd.bond("tgt and resi 2 and name BB", "tgt and resi 3 and name BB")
    cmd.bond("tgt and resi 1 and name BB", "tgt and resi 1 and name SC1")
    cmd.bond("tgt and resi 2 and name BB", "tgt and resi 2 and name SC1")
    cmd.bond("tgt and resi 3 and name BB", "tgt and resi 3 and name SC1")
    cmd.show("sticks", "tgt")
    cmd.set("stick_radius", 0.35, "tgt")

    # Neighbor peptides: muted, translucent so central target & severed rays remain 100% legible!
    # Cut back neighbors strictly in front of z > +5.5 A (front slab cutaway) so they don't wall off the camera,
    # while keeping ALL lateral & rear packing neighbors around the target completely intact!
    cmd.alter("nbr", "vdw=2.15")
    cmd.alter("nbr and name BB", "vdw=2.35")
    cmd.rebuild("nbr")
    cmd.color("nb_aro", "nbr and b > 35 and b < 48")
    cmd.color("nb_polar", "nbr and (b < 25 or b > 48)")
    cmd.set("sphere_transparency", 0.56, "nbr")

    # Build two ray sets:
    #   rays_open_iso: ALL 61 self-open rays in emerald teal (for isolated left panel)
    #   rays_surv: ONLY the 3 surviving all-open rays in vivid emerald teal (thicker)
    #   rays_blocked: the 58 neighbor-blocked rays in burnt orange/red (slightly thinner)
    cgo_iso = []
    cgo_surv = []
    cgo_blk = []
    rt = COLORS["open_teal"]
    rb = COLORS["block_red"]
    for r in meta["rays"]:
        p0, p1 = r["p0_A"], r["p1_A"]
        cgo_iso.extend([cgo.CYLINDER, p0[0], p0[1], p0[2], p1[0], p1[1], p1[2],
                        0.15, rt[0], rt[1], rt[2], rt[0], rt[1], rt[2]])
        if r["survives_all"]:
            cgo_surv.extend([cgo.CYLINDER, p0[0], p0[1], p0[2], p1[0], p1[1], p1[2],
                             0.24, rt[0], rt[1], rt[2], rt[0], rt[1], rt[2]])
        else:
            cgo_blk.extend([cgo.CYLINDER, p0[0], p0[1], p0[2], p1[0], p1[1], p1[2],
                            0.12, rb[0], rb[1], rb[2], rb[0], rb[1], rb[2]])
    cmd.load_cgo(cgo_iso, "rays_iso")
    cmd.load_cgo(cgo_surv, "rays_surv")
    cmd.load_cgo(cgo_blk, "rays_blk")

    # Lock ONE IDENTICAL camera framed generously around target + neighbor cloud (zero edge clipping!)
    cmd.center("tgt", animate=0)
    cmd.turn("y", 22)
    cmd.turn("x", -14)
    cmd.zoom("tgt", buffer=14.8, complete=1)
    view_locked = cmd.get_view()

    # Scene 1: Isolated target + all 61 self-open rays (green/teal)
    cmd.hide("everything", "nbr")
    cmd.disable("rays_surv")
    cmd.disable("rays_blk")
    cmd.enable("rays_iso")
    cmd.set_view(view_locked)
    cmd.ray(1600, 1200)
    cmd.png(str(ASSETS / "fig4a_isolated.png"), dpi=600)
    print("[PyMOL] Rendered fig4a_isolated.png")

    # Scene 2: Identical target + surrounding assembly (cutaway front beads z > 7 A for visual clarity) + 58 blocked (orange) + 3 open (teal)
    cmd.disable("rays_iso")
    cmd.enable("rays_blk")
    cmd.enable("rays_surv")
    cmd.show("spheres", "nbr")
    # Hide only the few neighbor molecules strictly blocking the front camera cone (keep rear + all sides!)
    cmd.select("front_cap", "nbr and (z > 6.8)")
    cmd.hide("spheres", "byres front_cap")
    cmd.set_view(view_locked)
    cmd.ray(1600, 1200)
    cmd.png(str(ASSETS / "fig4a_assembled.png"), dpi=600)
    print("[PyMOL] Rendered fig4a_assembled.png")


def render_fig4a_inset():
    """Render one real rigid WFD probe molecule from the frozen 24-arm library,
    showing its highlighted anchor bead translating along a straight 5 A approach ray (1.05 -> 0.55 nm)."""
    init_common()
    cmd.load(str(ASSETS / "fig4a_probe_inset.pdb"), "prb")
    cmd.hide("everything")
    cmd.show("spheres", "prb")
    cmd.alter("prb", "vdw=1.85")
    cmd.alter("prb and name BB", "vdw=2.05")
    cmd.alter("prb and b > 90", "vdw=2.15")
    cmd.rebuild("prb")
    cmd.color("light_gray", "prb and b < 25")
    cmd.color("steel_blue", "prb and b > 35 and b < 43")
    cmd.color("deep_navy", "prb and b > 43 and b < 48")
    cmd.color("warm_amber", "prb and b > 48 and b < 60")
    cmd.color("open_teal", "prb and b > 90")  # Anchor bead (TRP SC5 at origin 0,0,0)

    cmd.bond("prb and resi 1 and name BB", "prb and resi 2 and name BB")
    cmd.bond("prb and resi 2 and name BB", "prb and resi 3 and name BB")
    cmd.bond("prb and resi 1 and name BB", "prb and resi 1 and name SC1")
    cmd.bond("prb and resi 2 and name BB", "prb and resi 2 and name SC1")
    cmd.bond("prb and resi 3 and name BB", "prb and resi 3 and name SC1")
    cmd.show("sticks", "prb")
    cmd.set("stick_radius", 0.30, "prb")

    # Straight approach arrow from anchor bead (0,0,0) sweeping along +z (5.0 A = 1.05 -> 0.55 nm!)
    rt = COLORS["open_teal"]
    arrow = [
        cgo.CYLINDER, 0.0, 0.0, 2.2, 0.0, 0.0, 6.4, 0.28, rt[0], rt[1], rt[2], rt[0], rt[1], rt[2],
        cgo.CONE, 0.0, 0.0, 6.4, 0.0, 0.0, 8.6, 0.72, 0.0, rt[0], rt[1], rt[2], rt[0], rt[1], rt[2], 1.0, 1.0,
    ]
    cmd.load_cgo(arrow, "sweep_arrow")
    # Small translucent target aromatic bead ahead of arrow tip to illustrate the approach destination
    sb = COLORS["steel_blue"]
    tgt_dot = [cgo.ALPHA, 0.45, cgo.COLOR, sb[0], sb[1], sb[2], cgo.SPHERE, 0.0, 0.0, 11.4, 2.05]
    cmd.load_cgo(tgt_dot, "tgt_site")

    # Rotate so -z (probe body) is on LEFT, +z (arrow -> target bead) points RIGHT,
    # and the amber Asp side chain tilts cleanly upward into plain view!
    cmd.reset()
    cmd.turn("y", 82)
    cmd.turn("x", -24)
    cmd.turn("z", -8)
    cmd.zoom("all", buffer=1.8)
    cmd.ray(1100, 620)
    cmd.png(str(ASSETS / "fig4a_probe_inset.png"), dpi=600)
    print("[PyMOL] Rendered fig4a_probe_inset.png")


# ---------------------------------------------------------------------------
# 3. Render Figure 7b: Exact verified Section S18 160 ns KWW/WKW triad
#    Chain A = KWW #5 (central, deep steel-blue Trp rings)
#    Chain B = WKW #29 (left, burnt-orange Trp rings, strict focal dual 0.357 / 0.349 nm)
#    Chain C = WKW #25 (right, golden-amber Trp rings, joint 3-edge 0.342 / 0.445* / 0.333 nm)
# ---------------------------------------------------------------------------
def render_fig7b():
    meta = json.loads((ASSETS / "fig7b_edges.json").read_text())
    init_common()
    cmd.load(str(ASSETS / "fig7b_triad.pdb"), "triad")
    cmd.hide("everything")

    # Backbone + Lys side chains: thin crisp neutral sticks so aromatic rings stand out unmistakably
    cmd.select("ringA", "chain A and b > 40")
    cmd.select("ringB", "chain B and b > 40")
    cmd.select("ringC", "chain C and b > 40")
    cmd.select("nonring", "triad and b < 20")

    cmd.show("sticks", "triad")
    cmd.set("stick_radius", 0.11, "nonring")
    cmd.set("stick_radius", 0.21, "ringA or ringB or ringC")
    cmd.set("stick_ball", 1, "ringA or ringB or ringC")
    cmd.set("stick_ball_ratio", 1.28, "ringA or ringB or ringC")

    # Color non-ring backbones subtly by molecule identity
    cmd.color("pale_slate", "chain A and nonring")
    cmd.color("light_gray", "(chain B or chain C) and nonring")
    # Highlight indole ring carbons + heteroatom nitrogens
    cmd.color("steel_blue", "ringA and elem C")
    cmd.color("burnt_orange", "ringB and elem C")
    cmd.color("warm_amber", "ringC and elem C")
    cmd.color("tv_blue", "(ringA or ringB or ringC) and elem N")
    # Subtle aromatic ring fill via translucent small spheres or clean sticks (sticks + slight ring transparency reads cleanest in print!)
    # Draw exact heavy-atom contact connectors (dashed cylinders)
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

    # Orient cleanly along our pre-aligned principal plane (X = WKW29 -> WKW25, Y = KWW5 offset)
    cmd.reset()
    cmd.turn("x", -18)
    cmd.turn("y", 8)
    cmd.zoom("triad", buffer=2.4)
    cmd.ray(2000, 1450)
    cmd.png(str(ASSETS / "fig7b_triad.png"), dpi=600)
    print("[PyMOL] Rendered fig7b_triad.png")

    # Save exact 2D screen-space projected coordinates of each residue & edge midpoint so Matplotlib can place
    # razor-sharp editable Arial vector annotations with ZERO collisions!
    view = cmd.get_view()
    # Record 3D centers of key rings and edges in camera coordinates (for optional exact label guidance)
    def cam_proj(pt):
        # PyMOL view matrix: view[0..8] is 3x3 rotation (row-major world->cam?), view[12..14] is origin
        import numpy as np
        R_v = np.array(view[:9]).reshape(3, 3)  # PyMOL stores column-major rotation!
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
    render_fig4a()
    render_fig4a_inset()
    render_fig7b()
    print("ALL PYMOL RENDERS COMPLETE!")
