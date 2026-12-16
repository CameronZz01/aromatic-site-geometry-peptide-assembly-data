# PyMOL script (run with: PyMOL -cq render_ci.py -- SCENES_DIR PNG_DIR). Illustration only; one frame per picture.
import json, sys
from pathlib import Path
from pymol import cmd
scenes, out = Path(sys.argv[-2]), Path(sys.argv[-1])
RING = {'TRP': 'CG+CD1+NE1+CE2+CD2+CE3+CZ3+CH2+CZ2', 'PHE': 'CG+CD1+CD2+CE1+CE2+CZ'}
ring_sel = '((resn TRP and name %s) or (resn PHE and name %s))' % (RING['TRP'], RING['PHE'])
COL = {'A': ('wfd_pale', [0.83, 0.76, 0.88], 'wfd_ring', [0.50, 0.28, 0.60]), 'B': ('wdf_pale', [0.72, 0.87, 0.82], 'wdf_ring', [0.00, 0.47, 0.39])}
def common():
    for pale, a, ring, b in COL.values():
        cmd.set_color(pale, a); cmd.set_color(ring, b)
    cmd.bg_color('white')
    for k, v in (('ray_opaque_background', 1), ('antialias', 2), ('orthoscopic', 1), ('ray_trace_mode', 1), ('ray_trace_gain', 0.08), ('specular', 0.15), ('ambient', 0.45),
                 ('stick_radius', 0.16), ('ray_shadows', 0), ('depth_cue', 0), ('valence', 0)):
        cmd.set(k, v)

def style(obj, element_colours):
    cmd.hide('everything', obj)
    cmd.show('sticks', obj + ' and polymer')
    for chain, (pale, _, ring, _) in COL.items():
        cmd.color(pale, '%s and chain %s' % (obj, chain))
        cmd.color(ring, '%s and chain %s and %s' % (obj, chain, ring_sel))
    if element_colours:
        cmd.color('red', obj + ' and polymer and elem O'); cmd.color('blue', obj + ' and polymer and elem N')
    cmd.set_bond('stick_radius', 0.30, '%s and %s' % (obj, ring_sel), '%s and %s' % (obj, ring_sel))

for pdb in sorted(scenes.glob('*.pdb')):
    cmd.reinitialize(); common()
    obj = 'scene'
    cmd.load(str(pdb), obj)
    info = json.loads(pdb.with_suffix('.json').read_text())
    if pdb.stem.endswith('_box'):
        cmd.color('grey70', obj)                       # the object colour is what the cell is drawn in
        style(obj, False)
        cmd.show('cell', obj); cmd.set('cgo_line_width', 1.2)
        cmd.set('stick_radius', 0.22)
        a, b, c = cmd.get_symmetry(obj)[:3]
        for k, (fx, fy, fz) in enumerate([(i, j, l) for i in (0, 1) for j in (0, 1) for l in (0, 1)]):
            cmd.pseudoatom('corners', pos=[fx * a, fy * b, fz * c], name='P%d' % k)
        cmd.hide('everything', 'corners')
        cmd.reset(); cmd.turn('x', -70); cmd.turn('y', 0); cmd.turn('z', 25); cmd.turn('x', 15)   # the same camera for every box
        cmd.zoom('corners', 6, complete=1)
        size = (1500, 1500)
    else:
        style(obj, True)
        cmd.hide('everything', 'resn RNG'); cmd.remove('resn RNG')
        centres = {}
        for mol, chain in enumerate('AB'):
            residues = sorted({a.resi_number for a in cmd.get_model('%s and chain %s and %s' % (obj, chain, ring_sel)).atom})
            for site, resi in enumerate(residues[:2]):
                name = 'c_%s%d' % (chain, site)
                cmd.pseudoatom(name, selection='%s and chain %s and resi %d and %s' % (obj, chain, resi, ring_sel))
                cmd.hide('everything', name)
                cmd.show('spheres', name); cmd.set('sphere_scale', 0.22, name); cmd.color(COL[chain][2], name)
                centres[(mol, site)] = name
        for k, (sx, sy) in enumerate(info['edges_WFDsite_WDFsite']):
            d = 'edge%d' % k
            cmd.distance(d, centres[(0, sx)], centres[(1, sy)])
            cmd.hide('labels', d); cmd.color('grey30', d)
        cmd.set('dash_radius', 0.07); cmd.set('dash_gap', 0.35); cmd.set('dash_length', 0.45)
        cmd.orient('%s and %s' % (obj, ring_sel)); cmd.zoom(obj, 3, complete=1)
        size = (1100, 1100)
    cmd.png(str(out / (pdb.stem + '.png')), width=size[0], height=size[1], dpi=300, ray=1)
    print('rendered', pdb.stem)
