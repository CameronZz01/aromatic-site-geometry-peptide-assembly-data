"""Count the same pairs with a separate cell-list search.

Usage: python3 -B verification.py
"""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE / "configurations"
FORCE_FIELD = HERE / "force_field"
FF = "martini_v3.0.0.itp"
RADIUS = 0.6
RT = 0.00831446261815324 * 303
NP, WIDTH = 600, 15
END = NP * WIDTH
SITES = (7, 8, 9, 13, 14, 15)


def records(path):
    section = ""
    for line in path.read_text().splitlines():
        text = line.partition(";")[0].strip()
        if text.startswith("["):
            section = text.strip("[] ")
        elif text and not text.startswith("#"):
            yield section, text.split()


def topology(folder, bead):
    mol = [(a, int(n)) for sec, (a, *rest) in records(folder / "topol.top")
           if sec == "molecules" for n in rest]
    assert mol[0] == ("PEP_0", NP) and [x[0] for x in mol[1:]] == ["W", "NA", "CL"]
    mask = np.eye(WIDTH, dtype=bool)
    atoms, virtual = [], []
    for sec, f in records(folder / "PEP_0.itp"):
        if sec == "moleculetype":
            assert f == ["PEP_0", "1"]
        elif sec == "atoms":
            assert int(f[0]) == len(atoms) + 1
            atoms.append((f[3], f[4], f[1]))
        elif sec == "virtual_sitesn":
            virtual.append(int(f[0]))
        elif sec in ("bonds", "constraints", "exclusions"):
            if sec != "exclusions":
                assert f[2] == "1"
                f = f[:2]
            a, *bs = [int(t) - 1 for t in f]
            mask[a, bs] = mask[bs, a] = True
    assert len(atoms) == WIDTH and virtual == [7, 13]
    assert tuple(i + 1 for i, a in enumerate(atoms) if a[2] == bead) == SITES
    spec = atoms * NP
    for name, n in mol[1:]:
        extra = "solvents" if name == "W" else "ions"
        definitions = FORCE_FIELD / f"martini_v3.0.0_{extra}_v1.itp"
        unit = []
        for sec, f in records(definitions):
            if sec == "moleculetype":
                current = f[0]
            elif sec == "atoms" and current == name:
                unit.append((f[3], f[4], f[1]))
        assert len(unit) == 1
        spec += unit * n
    return spec, mask


def read_gro(path, spec):
    lines = path.read_text().splitlines()
    assert len(lines) - 3 == int(lines[1]) == len(spec)
    box = np.array(lines[-1].split(), dtype=float)
    assert box.shape == (3,) and np.all(box > 3 * RADIUS)
    positions = np.empty((len(spec), 3))
    for i, (res, name, _) in enumerate(spec):
        line = lines[i + 2]
        assert (line[5:10].strip(), line[10:15].strip(), int(line[15:20])) == (res, name, i + 1)
        positions[i] = [float(line[k:k + 8]) for k in (20, 28, 36)]
    assert np.isfinite(positions).all()
    return positions, box


def candidates(x, box, exclude):
    dims = np.floor(box / RADIUS).astype(int)
    cell = np.floor((x % box) * dims / box).astype(int) % dims
    flat = np.ravel_multi_index(cell.T, dims)
    order = np.argsort(flat)
    ptr = np.r_[0, np.bincount(flat, minlength=np.prod(dims)).cumsum()]
    changed = np.zeros(len(x), bool)
    changed[:END] = np.tile(np.isin(np.arange(1, WIDTH + 1), SITES), NP)
    rings = np.flatnonzero(changed)
    rows = []
    for delta in product((-1, 0, 1), repeat=3):
        cell_id = np.ravel_multi_index(((cell[rings] + delta) % dims).T, dims)
        count = ptr[cell_id + 1] - ptr[cell_id]
        start = ptr[cell_id] - (np.cumsum(count) - count)
        a = np.repeat(rings, count)
        b = order[np.repeat(start, count) + np.arange(count.sum())]
        ok = (~changed[b]) | (a < b)
        ok &= ~((a // WIDTH == b // WIDTH) & exclude[a % WIDTH, b % WIDTH])
        d = x[a] - x[b]
        d -= box * np.rint(d / box)
        d2 = (d * d).sum(axis=1)
        ok &= d2 <= RADIUS**2
        rows.append((a[ok], b[ok], d2[ok]))
    i, j, r2 = (np.concatenate(parts) for parts in zip(*rows))
    assert np.all(r2 > 0) and len(np.unique(i * len(x) + j)) == len(i)
    return i, j, r2


def parameters(path):
    table = {}
    for sec, f in records(path):
        if sec == "defaults":
            assert f == ["1", "2"]
        if sec == "nonbond_params":
            for bead in ("SC4", "TC5"):
                if bead in f[:2]:
                    mate = f[1] if f[0] == bead else f[0]
                    assert f[2] == "1"
                    table[bead, mate] = float(f[3]), float(f[4])
    return table


def lj(spec, bead, table, j, r2):
    types, key = np.unique([a[2] for a in spec], return_inverse=True)
    params = np.array([table[bead, t] for t in types])
    assert params[:, 0].max() < RADIUS and np.all(params > 0)
    sigma, eps = params[key[j]].T
    y = (sigma**2 / r2)**3
    return 4 * eps * y * (y - 1) / RT


def counts(i, j, selected):
    endpoints = np.r_[i[selected], j[selected]]
    return {"pairs": int(selected.sum()),
            "peptides": int(np.unique(endpoints[endpoints < END] // WIDTH).size)}


def main():
    ff_digest, table = None, None
    results = []
    for rep, arm in product((1, 2, 3), "AH"):
        tc = RUNS / f"KWW_Q4_TC5_r{rep}_{arm}"
        sc = RUNS / f"KWW_slo{rep}_{arm}"
        st, mt = topology(tc, "TC5")
        ss, ms = topology(sc, "SC4")
        assert np.array_equal(mt, ms)
        assert [(r, a, "SC4" if t == "TC5" else t) for r, a, t in st] == ss
        for folder, bead in [(tc, "TC5"), (sc, "SC4")]:
            digest = sha256((FORCE_FIELD / FF).read_bytes()).hexdigest()
            if table is None:
                ff_digest, table = digest, parameters(FORCE_FIELD / FF)
            assert digest == ff_digest
            path = folder / "md.gro"
            xyz, box = read_gro(path, st)
            i, j, r2 = candidates(xyz, box, mt)
            u = lj(st, "TC5", table, j, r2)
            v = lj(ss, "SC4", table, j, r2)
            before, after = (u, v) if bead == "TC5" else (v, u)
            assert np.isfinite(before).all() and np.isfinite(after).all()
            row = {"source": folder.name, "rep": rep, "arm": arm, "from": bead,
                   "gro_sha256": sha256(path.read_bytes()).hexdigest(),
                   "candidates": len(i)}
            for cut in (10, 20, 40):
                new = (before <= cut) & (after > cut)
                row[str(cut)] = {"background": counts(i, j, before > cut),
                                 "new": counts(i, j, new)}
            results.append(row)
            print(row["source"], row["20"]["new"])
    summary = {"method": "periodic cell list, raw GRO, unshifted LJ, both peptide endpoints",
               "RT_kJ_mol": RT, "radius_nm": RADIUS, "ff_sha256": ff_digest,
               "rows": results}
    (HERE / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
