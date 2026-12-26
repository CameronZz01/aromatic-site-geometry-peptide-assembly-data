"""Render the molecules of Figure 4a, in this folder: pymol -cq -r render4a.py"""
import sys, math, json
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
from pymol import cmd
from chempy import Atom, Bond
from chempy.models import Indexed
from scene4a import selected, W,H,SCALE,CENTER,ASSET
import numpy as np

LINKS = [(1,7),(7,11),(1,2),(7,8),(11,12)]
RINGS = [(2,3),(2,5),(3,5),(3,6),(5,6),(8,9),(8,10),(9,10)]
LABELS = ["BB","SC1","SC2","SC3","SC4","SC5","BB","SC1","SC2","SC3","BB","SC1"]
PALETTE = {"probe":[.07,.58,.52], "target":[.15,.39,.61], "wfd361":[.67,.72,.78]}
def load_wfd(name,coordinates):
    model=Indexed()
    for i,xyz in enumerate(coordinates):
        a=Atom()
        a.symbol="C"
        a.name=LABELS[i]
        a.resn, a.resi = ('TRP','1') if i<6 else ('PHE','2') if i<10 else ('ASP','3')
        a.chain=name[0].upper()
        a.id=i+1
        a.coord=list(map(float,10*xyz))
        a.hetatm=1
        model.atom.append(a)
    for left,right in LINKS+RINGS:
        b=Bond()
        b.index=[left-1,right-1]
        b.order=1
        model.bond.append(b)
    cmd.load_model(model,name,zoom=0)
    assert cmd.count_atoms(name)==12
    mol=cmd.get_model(name)
    assert len(mol.bond)==13
    def number(atom):
        return {"TRP":1,"PHE":7,"ASP":11}[atom.resn]+(0 if atom.name=="BB" else int(atom.name[2:]))
    assert set(tuple(sorted([number(mol.atom[i]) for i in b.index])) for b in mol.bond)==set(LINKS+RINGS)
    for atom in mol.atom:
        assert np.allclose(atom.coord,coordinates[number(atom)-1]*10,atol=2e-5)
    cmd.set_color(name+"_color", PALETTE[name])
    cmd.set_color(name+"_bond", [x*.8 for x in PALETTE[name]])
    cmd.color(name+"_color",name)
    cmd.set("stick_color",name+"_bond",name)
    cmd.set("stick_radius",.30,name)
    cmd.alter(name,"vdw=0.82")
    cmd.alter(name+" and name BB","vdw=0.94")
    cmd.alter(name+" and resn TRP and name SC3","vdw=0.57")
    cmd.show_as("sticks",name)
    cmd.show("spheres",name)
    for i,j in LINKS[:2]:
        cmd.set_bond("stick_radius",.43,name+" and name BB and resn "+("TRP" if i==1 else "PHE"),name+" and name BB and resn "+("PHE" if j==7 else "ASP"),quiet=1)
    cmd.rebuild()

def render():
    start,end,target,nb=selected()
    print("PyMOL",cmd.get_version()[0])
    cmd.reinitialize()
    for key,v in [
        ("auto_zoom",0),("orthoscopic",1),("field_of_view",20),("depth_cue",0),("fog",0),
        ("ray_opaque_background",0),("antialias",2),("ray_shadows",1),
        ("ray_shadow_decay_factor",.25),("ray_trace_mode",0),("ambient",.42),("direct",.56),
        ("spec_reflect",.42),("spec_power",33),("two_sided_lighting",1)]:
        cmd.set(key,v)
    cmd.bg_color("white")
    cmd.viewport(1296,832)
    origin=[(W/2-CENTER[0])*10/SCALE,(H/2-CENTER[1])*10/SCALE,0.]
    camera=(H/2)*10/SCALE/math.tan(math.radians(10))
    view=[1.,0.,0.,0.,1.,0.,0.,0.,1.,0.,0.,-camera]+origin+[camera-32.,camera+32.,20.]
    load_wfd("target",target)
    for id,probe in enumerate([start,end,end]):
        if id: cmd.delete("probe")
        load_wfd("probe",probe)
        if id==2: load_wfd("wfd361",nb)
        cmd.set_view(view)
        cmd.set("orthoscopic",1)
        cmd.ray(1944,1248,quiet=1)
        cmd.png(str(ASSET/("trial4a_%d.png"%id)),dpi=864,quiet=1)
        print("view",list(cmd.get_view())[9:])
    cmd.quit()
try:
    render()
except Exception:
    import traceback
    traceback.print_exc()
    cmd.quit(1)
