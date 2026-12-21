#!/usr/bin/env python3
"""Post hoc WFD counts for Fig. 1. Run in place with the project's signed input arrays."""
import csv
import hashlib
import json
import os
from pathlib import Path
from statistics import fmean
import sys

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
BOOK = HERE.parents[1]
BASE = BOOK.parent
ORIGINAL = BASE / "paper2_P0P1_WFD_20261219/science/native"
ADAPTED = BASE.parent / ("peptide_martini/experiment_results/extension2/document_reading/paper2_derived/"
                         "ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all")
SOURCES = BASE / "paper2_P0_network_organization_and_P1_plan_20261217/results/sources.tsv"
SI = BOOK / "revision/new_si/data/assignments.tsv"
FIG = BOOK / "figure_source/v024"
MODELS = ("original", "adapted")
PACKINGS = (1, 2, 3)
ARMS = {"A":75, "H":0}
WINDOWS = [(50, 350)] + [(x, x+50) for x in range(50, 350, 50)]
N = 600
TIMES = np.arange(500, 350000, 1000)
CHECKS = {}


def require(ok, key):
    if not ok:
        raise ValueError(key)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(name, rows):
    with (HERE/name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def audit(section, record, ref, fields):
    for key in fields:
        err = abs(record[key] - float(ref[key]))
        require(err < 1e-10, (section, key, record[key], ref[key]))
        status = CHECKS.setdefault(section, dict(n=0, max_abs_error=0.0))
        status["n"] += 1
        status["max_abs_error"] = max(status["max_abs_error"], err)


def get_array(model, packing, arm, hashes):
    name = f"r{packing}_{arm}"
    path = (ORIGINAL / f"{name}.npz" if model == "original" else ADAPTED / f"WFD_{name}.npz")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    require(digest == hashes[path], path)
    with np.load(path, allow_pickle=False) as z:
        if model == "original":
            t = z["t_ps"]
            j, = np.flatnonzero(z["r_nm"] == 0.60)
            i, u = (z[k][:, j].astype(np.int64) for k in ("I", "U"))
            cols = dict(zip(z["graph_keys"].tolist(), z["graph"][:, j].T))
            g, second = cols["G"], cols["second"]
        else:
            t = z["time_ps"]
            n0, n1, i = (z[k].astype(np.int64) for k in ("n_site0", "n_site1", "n_shared"))
            require(np.all(i <= np.minimum(n0, n1)), name)
            u = n0 + n1 - i
            sizes, ptr = z["comp_size"], z["comp_ptr"]
            require(len(ptr) == 351 and ptr[0] == 0 and ptr[-1] == len(sizes), name)
            components = []
            for lo, hi in zip(ptr, ptr[1:]):
                v = sizes[lo:hi]
                require(v.sum() == N and np.all(v > 0), name)
                components.append(sorted(v.tolist()+[0], reverse=True)[:2])
            g, second = np.array(components).T / N
            np.testing.assert_allclose(g, z["lcc"], atol=1e-12, rtol=0)
        require(np.array_equal(t, TIMES), (path, "absolute time grid"))
        require(i.shape == u.shape == (350, N), (path, "population"))
        require(np.all((0 <= i) & (i <= u) & (u < N)), path)
        require(np.all((0 <= second) & (second <= g) & (g+second <= 1.000000000001)), path)
        denominator = (u > 0).sum(axis=1)
        require(np.all(denominator > 0), path)
        o = np.divide(i, u, out=np.zeros_like(u, dtype=float), where=(u > 0)).sum(1)/denominator
        if model == "original":
            np.testing.assert_allclose(o, cols["O"], atol=1e-12, rtol=0)
    return i, u, o, g, second


def measure(arrays, lo, hi):
    i, u, o, g, second = (array[lo:hi] for array in arrays)
    s = i >= 1
    v = u[s]
    require(v.size > 0 and np.all(v >= 1), (lo, hi))
    total, share = u.size, v.size
    extra = int(np.count_nonzero(v >= 2))
    other = int((v-1).sum())
    none = int(np.count_nonzero(u == 0))
    require(share == extra + np.count_nonzero((i == 1) & (u == 1)), "conditional count")
    require(other == int((u[s]-i[s]).sum() + (i[s]-1).sum()), "remaining partners")
    return dict(
        n_peptide_frames=total, n_U0=none, n_Upos=total-none, n_Ipos=share,
        n_Ipos_U1=share-extra, n_Ipos_Uge2=extra, sum_Uminus1_Ipos=other,
        sum_U=int(u.sum()), sum_I=int(i.sum()),
        p_Ipos=share/total, p_Uge2_given_Ipos=extra/share, mean_Uminus1_given_Ipos=other/share,
        noarom=none/total, U=float(u.mean()), I=float(i.mean()), one_site_only=float((u-i).mean()),
        O=float(o.mean()), G=float(g.mean()), second=float(second.mean()))


def main():
    hashes = {ORIGINAL/(r["name"]+".npz"):r["sha256"]
              for r in json.loads((ORIGINAL/"extraction.json").read_text())["rows"]}
    hashes.update({BASE.parent/r["source"]:r["sha256"] for r in read(SOURCES)
                   if (BASE.parent/r["source"]).parent == ADAPTED and r["source"].endswith(".npz")})
    si = {(r["model"], int(r["start"]), r["arm"], int(r["lo"]), int(r["hi"])):r
          for r in read(SI) if float(r["r_nm"]) == 0.60 and int(r["lo"]) >= 50}
    fig = {(r["model"].replace("native", "original"), int(r["start"]), r["arm"]):r
           for r in read(FIG/"levels.tsv")}
    diff = {(r["model"].replace("native", "original"), int(r["start"])):r
            for r in read(FIG/"differences.tsv")}
    comp = {(r["model"].replace("native", "original"),r["packing"]):r
            for r in read(FIG/"composition.tsv")}
    require((len(si), len(fig), len(diff), len(comp)) == (84, 12, 6, 8), "reference keys")
    refs = ["O","G","U","I","noarom"]
    cells, runs, deltas, levels, changes = {}, [], [], [], []
    for model in MODELS:
        for start in PACKINGS:
            for arm, k in ARMS.items():
                arrays = get_array(model, start, arm, hashes)
                for lo, hi in WINDOWS:
                    key = model, start, arm, lo, hi
                    data = cells[key] = measure(arrays, lo, hi)
                    rec = dict(model=model, start=start, arm=arm, k=k, r_nm=0.60,
                               lo=lo, hi=hi, frames=hi-lo, **data)
                    runs.append(rec)
                    audit("SI", rec, si[key], refs+["frames","second"])
                    if (lo, hi) == WINDOWS[0]:
                        audit("Fig1_levels", rec, fig[key[:3]], refs+["lo","hi","r_nm","frames"])
                counts = [x for x in data if x.startswith(("n_","sum_"))]
                metrics = [x for x in data if x not in counts]
                for x in counts:
                    require(sum(cells[model,start,arm,*w][x] for w in WINDOWS[1:]) ==
                            cells[model,start,arm,*WINDOWS[0]][x], (model,start,arm,x))

        for lo, hi in WINDOWS:
            info = dict(model=model, r_nm=0.60, lo=lo, hi=hi, frames=hi-lo)
            grouped = {}
            for arm, k in ARMS.items():
                g = [cells[model,start,arm,lo,hi] for start in PACKINGS]
                # Counts summed for audit only. All rates and means weight packings equally.
                agg = {"total_"+x:sum(r[x] for r in g) for x in counts}
                agg.update({x:fmean(r[x] for r in g) for x in metrics})
                levels.append(dict(**info, arm=arm, k=k, n_packings=3, **agg))
                grouped[arm] = agg
            pairs = []
            for start in PACKINGS:
                a, h = [cells[model,start,arm,lo,hi] for arm in ARMS]
                change = {x:h[x]-a[x] for x in counts+metrics}
                if (lo, hi) == WINDOWS[0]:
                    audit("Fig1_differences", change, diff[model,start], refs)
                    audit("Fig1_composition", change, comp[model,str(start)], refs+["one_site_only"])
                pairs.append(change)
                deltas.append(dict(**info, start=start, contrast="0-75", **change))
            avg = {x:fmean(p[x] for p in pairs) for x in metrics}
            for x in metrics:
                require(abs(grouped["H"][x] - grouped["A"][x] - avg[x]) < 1e-12, x)
            if (lo, hi) == WINDOWS[0]:
                audit("Fig1_composition", avg, comp[model,"mean"], refs+["one_site_only"])
            changes.append(dict(**info, contrast="0-75", n_packings=3, **avg))

    require((len(runs),len(deltas),len(levels),len(changes)) == (84,42,28,14), "row counts")
    for name, rows in (("by_packing",runs), ("by_packing_delta",deltas),
                       ("levels",levels), ("deltas",changes)):
        write(name+".tsv", rows)
    result = dict(status="PASS", python=sys.version.split()[0], numpy=np.__version__,
                  n_signed_arrays=12, grid_ps=[500,349500,1000], main_grid_ps=[50500,349500,1000],
                  input_hashes={str(p.relative_to(BASE.parent)):h for p,h in hashes.items()
                                if p.parent == ORIGINAL or p.name.startswith("WFD_r") and p.stem[-1] in ARMS},
                  checks=CHECKS)
    (HERE/"audit.json").write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    print(CHECKS)


if __name__ == "__main__":
    main()

