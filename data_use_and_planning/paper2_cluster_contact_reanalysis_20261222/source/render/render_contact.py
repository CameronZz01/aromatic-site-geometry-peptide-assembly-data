"""PyMOL: one view of Figure 5a.  PyMOL -cq render_contact.py -- IN.pdb OUT.png PIXELS_PER_NM
Dark blue, larger cluster at contact; light blue, smaller one. Same camera direction, frame (20 x 14 nm) and scale for all views."""
import sys
from pymol import cmd
pdb, png, ppn = [a for a in sys.argv[1:] if a != '--'][-3:]
W, H = 200.0, 140.0                                          # angstrom
cmd.set('connect_mode', 1); cmd.load(pdb, 'sys'); cmd.hide('everything'); cmd.alter('sys', 'vdw=q*1.06'); cmd.rebuild()
cmd.show('spheres', 'sys'); cmd.bg_color('white')
for c, v in dict(A=(0x1B, 0x5A, 0x96), B=(0x7F, 0xB6, 0xE6)).items():
    cmd.set_color('c_' + c, [x / 255 for x in v]); cmd.color('c_' + c, 'sys and chain ' + c)
cmd.set('orthoscopic', 1); cmd.set('field_of_view', 20)
d = (H / 2) / __import__('math').tan(__import__('math').radians(10))   # orthoscopic half-height equals half the frame height
cmd.set_view((1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -d, 0, 0, 0, d - 150, d + 150, 1))
for k, v in dict(ray_trace_mode=1, ray_trace_gain=0.03, ray_trace_color='grey30', ray_shadow=0, ambient=0.44, direct=0.48, reflect=0.40,
                 specular=0.08, shininess=20, ambient_occlusion_mode=1, ambient_occlusion_scale=18, ambient_occlusion_smooth=10,
                 depth_cue=0, ray_opaque_background=0, antialias=2).items():
    cmd.set(k, v)
cmd.png(png, width=round(W / 10 * float(ppn)), height=round(H / 10 * float(ppn)), dpi=600, ray=1)
