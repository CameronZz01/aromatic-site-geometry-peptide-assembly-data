"""Second calculation of the Section S55 estimates, exclusions and intervals."""
import csv
import math
from pathlib import Path
from statistics import fmean, stdev

import numpy as np


ROOT = Path(__file__).resolve().parent
PAIRS = {"RF": ("25_F", "5_F"), "RN": ("25_N", "5_N"),
         "D25": ("25_F", "25_N"), "D5": ("5_F", "5_N")}
MODES = ("time", "U", "size", "primary", "degree", "frame", "exact")
T975_DF5 = 2.570581835636305


def require(condition, context):
    if not condition:
        raise ValueError(context)


def encode(arm):
    require(arm.shape == (30, 600, 5) and arm.dtype.kind in "iu", "bad input")
    rows = arm.reshape(-1, 5).astype(np.int64)
    u, size, degree, s, a = rows.T
    require(np.all((u >= 0) & (u < 600) & (size >= 1) & (size <= 600)
                   & (degree >= 0) & (degree < size)), "invalid network counts")
    require(np.all((0 <= a) & (a <= s) & (s <= 384)) and s.sum() > 0, "path bounds")
    frame = np.repeat(np.arange(30), 600)
    block = frame // 5
    band = np.searchsorted([1, 5, 20, 100, 200, 400, 600], size, side="left")
    block_u = block * 600 + u
    main = block_u * 7 + band
    keys = {"time": block, "U": block_u, "size": block * 7 + band, "primary": main,
            "degree": main * 600 + degree, "frame": (frame * 600 + u) * 7 + band,
            "exact": block_u * 600 + (size - 1)}
    return rows, keys


def overlap(ids, eligible):
    _, inverse = np.unique(np.concatenate(ids), return_inverse=True)
    a, b = np.split(inverse, 2)
    n = int(inverse.max()) + 1
    obs = [np.bincount(ix, minlength=n) for ix in (a, b)]
    paths = [np.bincount(ix, weights=s, minlength=n) for ix, s in zip((a, b), eligible)]
    mass = np.minimum(*paths)
    mass[np.minimum(*obs) < 5] = 0
    # Zero eligible paths on either side automatically yield zero overlap.
    weights = []
    for ix, den in zip((a, b), paths):
        scale = np.divide(mass, den, out=np.zeros(n), where=mass > 0)
        weights.append(scale[ix])
    return int(np.count_nonzero(mass)), int(mass.sum()), weights


def packing(pair, mode):
    rows, codes = zip(*pair)
    cells, mass, weights = overlap([c[mode] for c in codes], [r[:, 3] for r in rows])
    result = dict(cells=cells, mass_count=mass)
    for k, (r, w) in enumerate(zip(rows, weights)):
        u, size, deg, s, a = r.T
        keep = w > 0
        total, kept = int(s.sum()), int(s[keep].sum())
        path_w = w * s
        require(abs(path_w.sum() - mass) < 1e-7 and mass <= kept <= total, "overlap conservation")
        values = dict(raw=100 * (1 - a.sum()/total), retained=kept/total,
                      mass=mass/total, eligible=total, kept=kept,
                      peptide_frames=int(keep.sum()))
        values.update(dict.fromkeys(("std", "selected", "size", "deg", "u")))
        if mass:
            values["selected"] = 100 * (1 - a[keep].sum()/kept)
            values["std"] = 100 * (1 - np.sum(w*a)/mass)
            for key, x in (("size", size), ("deg", deg), ("u", u)):
                values[key] = np.sum(path_w*x)/mass
        result.update({key + str(k): value for key, value in values.items()})
    for name in ("raw", "std", "selected", "size", "deg", "u"):
        left, right = result[name+"0"], result[name+"1"]
        result[name] = None if left is None else right - left
    return result


def summary(rows):
    n = sum(x["mass_count"] > 0 for x in rows)
    out = dict(n=n, raw=fmean(x["raw"] for x in rows))
    for name in ("retained", "mass"):
        fractions = [x[name+str(i)] for x in rows for i in (0, 1)]
        out[name+"_min"] = min(fractions)
        out[name+"_avg"] = fmean(fractions)
    out["support"] = "low" if out["mass_min"] < 0.5 else "ok"
    if n != 6:
        out.update(dict.fromkeys("estimate lo hi positive loo_min loo_max selected size_diff "
                                 "degree_diff u_diff min_size_diff max_size_diff".split()))
        return out
    d = [x["std"] for x in rows]
    avg = fmean(d)
    half = T975_DF5 * stdev(d)/math.sqrt(6)
    loo = [fmean(d[:j] + d[j+1:]) for j in range(6)]
    sizes = [x["size"] for x in rows]
    out.update(estimate=avg, lo=avg-half, hi=avg+half, positive=sum(v > 0 for v in d),
               loo_min=min(loo), loo_max=max(loo), selected=fmean(x["selected"] for x in rows),
               size_diff=fmean(sizes), degree_diff=fmean(x["deg"] for x in rows),
               u_diff=fmean(x["u"] for x in rows), min_size_diff=min(sizes), max_size_diff=max(sizes))
    return out


def boundary_checks():
    left = np.repeat([0, 1, 2], [5, 4, 6])
    right = np.repeat([0, 1, 2], 5)
    s0 = np.array([2] + [0]*4 + [1]*10)
    s1 = np.array([1]*10 + [0]*5)
    n, count, w = overlap((left, right), (s0, s1))
    require((n, count) == (1, 2) and np.all(w[0] == (left == 0))
            and np.all(w[1] == (right == 0)*0.4), "cell exclusion boundary")
    x = np.array([[0, 1, 0, 1, 1]] * 10)
    pair = [(x, {"time": np.repeat([0, j], 5)}) for j in (1, 2)]
    half = packing(pair, "time")
    require(summary([half]*6)["support"] == "ok" and half["mass0"] == 0.5, "50% support")
    empty = packing([(x, {"time": np.full(10, j)}) for j in (1, 2)], "time")
    require(empty["std"] is None and summary([half]*5 + [empty])["estimate"] is None,
            "no support must suppress the six-packing estimate")


def compare(filename, identifiers, expected):
    with (ROOT / filename).open() as f:
        table = csv.DictReader(f, delimiter="\t")
        fields = set(identifiers) | set(next(iter(expected.values())))
        require(len(table.fieldnames) == len(fields) and set(table.fieldnames) == fields, filename)
        seen = set()
        worst = 0.0
        for row in table:
            key = tuple(row[k] for k in identifiers)
            require(key in expected and key not in seen, (filename, key, "unexpected/duplicate"))
            seen.add(key)
            for field, val in expected[key].items():
                ref = row[field]
                if val is None:
                    ok = ref in ("", "NA", "NaN", "nan")
                elif isinstance(val, str):
                    ok = val == ref
                elif isinstance(val, (int, np.integer)):
                    ok = int(ref) == val
                else:
                    err = abs(float(ref) - val)
                    worst = max(worst, err)
                    ok = err < 1e-9
                require(ok, (filename, key, field, "expected", val, "file", ref))
        require(seen == set(expected), (filename, "missing rows", set(expected)-seen))
        print(f"{filename}: {len(seen)} rows, {len(fields)} columns, max absolute error {worst:.3g}")


def main():
    boundary_checks()
    with np.load(ROOT / "peptide_frames.npz", allow_pickle=False) as data:
        require(len(data.files) == 24, "expected 24 arms")
        arms = {name: encode(data[name]) for name in data.files}
    details, totals = {}, {}
    for contrast, suffixes in PAIRS.items():
        for mode in MODES:
            rows = []
            for i in range(1, 7):
                row = packing([arms[f"s{i}_k{suffix}"] for suffix in suffixes], mode)
                details[contrast, str(i), mode] = row
                rows.append(row)
            totals[contrast, mode] = summary(rows)
    compare("packings.tsv", ("contrast", "packing", "mode"), details)
    compare("summary.tsv", ("contrast", "mode"), totals)
    print("PASS: boundary checks; packings without overlap:", sum(r["cells"] == 0 for r in details.values()),
          "low-support summaries:", sum(r["support"] == "low" for r in totals.values()))


if __name__ == "__main__":
    main()
