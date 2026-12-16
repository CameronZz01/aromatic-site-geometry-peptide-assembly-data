"""Run via PyMOL -cq render.py in this directory. Input PDBs are already in the fixed camera basis."""
import json
import math
from pathlib import Path
from pymol import cmd

here=Path.cwd()
meta=json.loads((here/"SELECTION_RESULT.json").read_text())["panels"]
span=max(x["half_extent_angstrom"] for x in meta.values() if x)+1.
for key,rec in meta.items():
    if rec is None:continue
    cmd.reinitialize()
    cmd.set("max_threads",2);cmd.set("orthoscopic",1);cmd.set("ray_opaque_background",1);cmd.bg_color("white")
    cmd.set("auto_zoom",0);cmd.set("connect_mode",1)
    cmd.load(str(here/(key+".pdb")),"pair")
    cmd.hide("all");cmd.show("sticks","pair")
    cmd.set("stick_radius",.115,"pair")
    cmd.set_color("x",[.43,.23,.67]);cmd.set_color("y",[.08,.47,.38])
    cmd.set_color("xback",[.70,.63,.78]);cmd.set_color("yback",[.56,.73,.66])
    cmd.color("xback","pair and chain A");cmd.color("yback","pair and chain B")
    ring="resn TRP and name CG+CD1+CD2+NE1+CE2+CE3+CZ2+CZ3+CH2"
    for ch,col in (("A","x"),("B","y")):
        sel=f"pair and chain {ch} and {ring}";cmd.color(col,sel);cmd.set("stick_radius",.20,sel)
    cmd.color("red","pair and elem O");cmd.color("slate","pair and elem N and not (resn TRP and name NE1)")
    cmd.set("dash_gap",.22);cmd.set("dash_length",.35);cmd.set("dash_radius",.075);cmd.set("dash_round_ends",1)
    centers=rec["ring_centers_angstrom"]
    for i in range(2):
        for j in range(2):
            if rec["mask"] & (1<<(2*i+j)):
                a,b=f"pa{i}{j}",f"pb{i}{j}";cmd.pseudoatom(a,pos=centers[0][i]);cmd.pseudoatom(b,pos=centers[1][j])
                name=f"edge{i}{j}";cmd.distance(name,a,b);cmd.hide("labels",name);cmd.color("gray30",name)
                cmd.hide("everything",a);cmd.hide("everything",b)
    # Fixed XY orientation; camera distance computed from common orthographic 20° field.
    cmd.set("field_of_view",20);distance=span/math.tan(math.radians(10))
    cmd.set_view((1,0,0,0,1,0,0,0,1,0,0,-distance,0,0,0,distance-span-3,distance+span+3,-20))
    cmd.set("ray_shadows",0);cmd.set("antialias",2);cmd.set("specular",.2)
    cmd.png(str(here/(key+".png")),width=860,height=740,dpi=250,ray=1)
cmd.quit()
