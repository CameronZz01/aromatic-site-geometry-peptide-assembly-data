"""Replay a single archived, already-whole WFD/WDF pair (Fig. 1e).

Run with Python 3; no third-party dependencies. The coordinate fixture is
rounded for display, and is used here to check its layout, not to estimate
trajectory frequencies or to replace the original topological unwrapping.
"""
from math import dist
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITES = {
    "TRP": (
        {"CB":1, "CG":1}, {"CD1":1, "NE1":1},
        {"CE3":1, "CZ3":1}, {"CZ2":1, "CH2":1},
    ),
    "PHE": (
        {"CB":1, "CG":1, "CD1":1/3, "CD2":1/3},
        {"CD1":2/3, "CE1":1, "CZ":1/2},
        {"CD2":2/3, "CE2":1, "CZ":1/2},
    ),
}
RINGS = {
    "TRP": "CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2".split(),
    "PHE": "CG CD1 CD2 CE1 CE2 CZ".split(),
}

def centre(atoms, weights, mass_weighted):
    ws = {key:w*(14 if key[0] == "N" else 12) if mass_weighted else w
          for key,w in weights.items()}
    return tuple(sum(atoms[key][j]*w for key,w in ws.items())/sum(ws.values())
                 for j in range(3))

def sites(residue, xyz):
    beads = [centre(xyz, group, True) for group in SITES[residue]]
    if residue == "TRP":
        # SC3 is a mass-centre virtual site of SC1, SC2, SC4 and SC5;
        # their topology masses are all 36, so this is the equal mean.
        beads.append(tuple(sum(points[j] for points in beads)/4 for j in range(3)))
    return beads, centre(xyz, dict.fromkeys(RINGS[residue], 1), False)

def main():
    molecules = {"A":{}, "B":{}}
    for line in (HERE/"figure1e_pair_fixture.pdb").read_text().splitlines():
        if line.startswith("CRYST1"):
            box = tuple(float(line[a:a+9])/10 for a in (6,15,24))
            assert all(float(line[a:a+7]) == 90 for a in (33,40,47))
        if line.startswith("ATOM") and line[17:20] in SITES:
            mol, resid, name = line[21], int(line[22:26]), line[12:16].strip()
            res, coords = molecules[mol].setdefault(resid, (line[17:20], {}))
            assert res == line[17:20] and name not in coords
            coords[name] = tuple(float(line[a:a+8])/10 for a in (30,38,46))
    def mic_distance(a,b):
        delta = [x-y for x,y in zip(a,b)]
        return dist((0,0,0),[v-l*round(v/l) for v,l in zip(delta,box)])
    a,b = [[sites(*m[k]) for k in sorted(m)] for m in molecules.values()]
    assert len(a) == len(b) == 2
    mask = 0
    for i,(xa,ra) in enumerate(a):
        for j,(xb,rb) in enumerate(b):
            d = min(mic_distance(x,y) for x in xa for y in xb)
            w = 1 << (2*i+j)
            mask += w if d <= .60 else 0
            print(f"edge {w:2d}: mapped minimum {d:.3f} nm; ring centres {mic_distance(ra,rb):.3f} nm")
    assert mask == 12
    print(f"mask {mask}: only WDF uses both sites")

if __name__ == "__main__":
    main()
