"""PyMOL: one box of Figure 1c.  PyMOL -cq render_box.py -- IN.pdb OUT.png SIZE
Dark blue, largest cluster; two light blues alternate over the other clusters; ochre, isolated peptides. One camera, one scale."""
import sys
from pymol import cmd, cgo
pdb, png, size = [a for a in sys.argv[1:] if a != '--'][-3:]
RGB = {'A': (0x1B, 0x5A, 0x96), 'H': (0xC9, 0x82, 0x1A)}
for k, c in enumerate('BCDEFG'):
    RGB[c] = ((0x5B, 0x9B, 0xD5), (0x93, 0xBF, 0xE6))[k % 2]
cmd.set('connect_mode', 1); cmd.load(pdb, 'sys'); cmd.hide('everything'); cmd.alter('sys', 'vdw=q*1.06'); cmd.rebuild()
cmd.show('spheres', 'sys'); cmd.bg_color('white')
for c, v in RGB.items():
    cmd.set_color('c_' + c, [x / 255 for x in v]); cmd.color('c_' + c, 'sys and chain ' + c)
L = 190.0                                                    # one frame size for the four boxes (edges differ by < 0.5%)
a, b, c = cmd.get_symmetry('sys')[:3]
corner = [(x, y, z) for x in (0, a) for y in (0, b) for z in (0, c)]
obj = []
for i in range(8):
    for j in range(i + 1, 8):
        if sum(p != q for p, q in zip(corner[i], corner[j])) == 1:
            obj += [cgo.CYLINDER, *corner[i], *corner[j], 0.55, .45, .50, .55, .45, .50, .55]
cmd.load_cgo(obj, 'box')
for n in range(8):
    cmd.pseudoatom('frame', pos=[(n >> 2 & 1) * L, (n >> 1 & 1) * L, (n & 1) * L], name='C%d' % n)
cmd.hide('everything', 'frame')
cmd.set('field_of_view', 20)
cmd.set_view((1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -400, L / 2, L / 2, L / 2, 300, 500, 0))
cmd.turn('y', 30); cmd.turn('x', -20); cmd.zoom('frame', buffer=6.0, complete=1); cmd.set('orthoscopic', 1); cmd.clip('slab', 600)
for k, v in dict(ray_trace_mode=1, ray_trace_gain=0.03, ray_trace_color='grey30', ray_shadow=0, ambient=0.44, direct=0.48, reflect=0.40,
                 specular=0.08, shininess=20, ambient_occlusion_mode=1, ambient_occlusion_scale=18, ambient_occlusion_smooth=10,
                 depth_cue=1, fog=0.30, fog_start=0.45, ray_opaque_background=1, antialias=2).items():
    cmd.set(k, v)
cmd.png(png, width=int(size), height=int(size), dpi=600, ray=1)
