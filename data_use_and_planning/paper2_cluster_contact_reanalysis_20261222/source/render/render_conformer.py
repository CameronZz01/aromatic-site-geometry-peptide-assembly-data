"""PyMOL: one WFD conformer of Figure 1a.  PyMOL -cq render_conformer.py -- IN.pdb OUT.png SIZE"""
import sys
from pymol import cmd
pdb, png, size = [a for a in sys.argv[1:] if a != '--'][-3:]
cmd.set('connect_mode', 1); cmd.load(pdb, 'p'); cmd.hide('everything'); cmd.alter('p', 'vdw=q*0.62'); cmd.rebuild()
cmd.show('spheres', 'p'); cmd.show('sticks', 'p'); cmd.set('stick_radius', 0.42); cmd.bg_color('white')
cmd.set_color('site', [0x3F / 255, 0x54 / 255, 0x66 / 255]); cmd.set_color('rest', [0.80, 0.83, 0.86])
cmd.color('rest', 'p'); cmd.color('site', 'p and resn TRP+PHE and not name BB'); cmd.set('stick_color', 'grey60')
cmd.set_view((1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -120, 30, 30, 30, 90, 150, 0)); cmd.turn('y', -12)
for n, p in enumerate([(18, 18, 30), (42, 42, 30), (18, 42, 30), (42, 18, 30)]):
    cmd.pseudoatom('frame', pos=p, name='C%d' % n)
cmd.hide('everything', 'frame'); cmd.zoom('frame', complete=1); cmd.set('orthoscopic', 1); cmd.clip('slab', 200)
for k, v in dict(ray_trace_mode=1, ray_trace_gain=0.05, ray_trace_color='grey20', ray_shadow=0, ambient=0.45, direct=0.5, reflect=0.35,
                 specular=0.15, ray_opaque_background=1, antialias=2, depth_cue=0).items():
    cmd.set(k, v)
cmd.png(png, width=int(size), height=int(size), dpi=600, ray=1)
# same camera, two small markers only: gives the pixel positions of the two site centres for the drawn distance line
for name, sel, rgb in (('mt', 'resn TRP', [1, 0, 0]), ('mp', 'resn PHE', [0, 0, 1])):
    xyz = cmd.get_coords('p and %s and not name BB' % sel).mean(axis=0)
    cmd.pseudoatom(name, pos=[float(v) for v in xyz], vdw=0.7); cmd.show('spheres', name)
    cmd.set_color('c' + name, rgb); cmd.color('c' + name, name)
cmd.hide('everything', 'p'); cmd.set('ray_trace_mode', 0)
cmd.png(png.replace('.png', '_marks.png'), width=int(size), height=int(size), dpi=600, ray=1)
