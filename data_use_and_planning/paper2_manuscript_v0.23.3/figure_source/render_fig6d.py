"""PyMOL script: the six snapshots of Figure 6d.

  PyMOL -cq render_fig6d.py -- JOBS.json
JOBS.json: list of {"pdb", "png", "rgb": [r, g, b] colour of the largest component, "size"}.
One camera and one scale for all frames (orthoscopic, zoomed on the box corners); ray traced.
Chain A is the largest component; every other peptide is grey, the shade alternating between components.
"""
import json
import sys

from pymol import cmd, cgo

GREYS = {'B': 0.60, 'C': 0.76, 'D': 0.68, 'E': 0.82, 'F': 0.64, 'G': 0.74, 'H': 0.86}


def render(pdb, png, rgb, size=1500, margin=1.5, outline=1):
    cmd.reinitialize()
    cmd.set('connect_mode', 1)
    cmd.load(pdb, 'sys')
    cmd.hide('everything')
    cmd.alter('sys', 'vdw=q')
    cmd.rebuild()
    cmd.show('spheres', 'sys')
    cmd.bg_color('white')
    cmd.set_color('largest', list(rgb))
    cmd.color('largest', 'sys and chain A')
    for chain, g in GREYS.items():
        cmd.set_color('other_' + chain, [g, g, g + 0.015])
        cmd.color('other_' + chain, 'sys and chain ' + chain)
    a, b, c = cmd.get_symmetry('sys')[:3]
    corners = [(x, y, z) for x in (0, a) for y in (0, b) for z in (0, c)]
    edges = [(i, j) for i in range(8) for j in range(i + 1, 8) if sum(1 for p, q in zip(corners[i], corners[j]) if p != q) == 1]
    obj = []
    for i, j in edges:
        obj += [cgo.CYLINDER, *corners[i], *corners[j], 0.45, 0.33, 0.37, 0.42, 0.33, 0.37, 0.42]
    cmd.load_cgo(obj, 'box')
    for n, (px, py, pz) in enumerate(corners):            # invisible atoms at the box corners: the frame every picture is zoomed on
        cmd.pseudoatom('frame', pos=[px, py, pz], name='C%d' % n)
    cmd.hide('everything', 'frame')
    cmd.set('field_of_view', 20)
    cmd.set_view((1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -400, a / 2, b / 2, c / 2, 300, 500, 0))
    cmd.turn('y', 30)
    cmd.turn('x', -20)
    cmd.zoom('frame', buffer=margin * 10.0, complete=1)       # same box, same buffer: one scale for the six frames
    cmd.set('orthoscopic', 1)                              # set after set_view, whose last entry switches it off
    cmd.clip('slab', 3.0 * max(a, b, c))
    cmd.set('ray_trace_mode', outline)
    cmd.set('ray_trace_gain', 0.02)
    cmd.set('ray_trace_color', 'grey20')
    cmd.set('ray_shadow', 0)
    cmd.set('ambient', 0.40)
    cmd.set('direct', 0.50)
    cmd.set('reflect', 0.45)
    cmd.set('specular', 0.10)
    cmd.set('shininess', 20)
    cmd.set('ambient_occlusion_mode', 1)
    cmd.set('ambient_occlusion_scale', 18)
    cmd.set('ambient_occlusion_smooth', 10)
    cmd.set('depth_cue', 1)
    cmd.set('fog', 0.35)
    cmd.set('fog_start', 0.45)
    cmd.set('ray_opaque_background', 1)
    cmd.set('antialias', 2)
    cmd.png(png, width=size, height=size, dpi=600, ray=1)


args = [x for x in sys.argv[1:] if x != '--']
for job in json.load(open(args[0])):
    render(job['pdb'], job['png'], job['rgb'], int(job.get('size', 1500)), float(job.get('margin', 1.5)), int(job.get('outline', 1)))
    print(json.dumps({'png': job['png']}), flush=True)
