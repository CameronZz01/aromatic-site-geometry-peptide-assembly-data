"""Paired KWW results (Section S58) from frames.tsv and paths.tsv."""
from collections import defaultdict
import csv
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np
from scipy.stats import t

T95 = float(t.ppf(.975, 5))
RULERS = [(name, c) for name in ("WFD", "KWW", "bead") for c in (.40, .35, .45)]
ARMS = [f"s{i}_k{k}_{b}" for i in range(1, 7) for k in (5, 25) for b in "NF"]
CORE = "U U30 I L W2 W3 one O coverage G second components isolated ge60 degree d_nm d713_nm angle c_mM".split()
PATHS = list("SAEB")
UNITS = {k: "pp" for k in ("O", "coverage", "G", "second", "isolated", "ge60", "angle", *PATHS)}
UNITS.update(d_nm="nm", d713_nm="nm", c_mM="mM", components="count/box")
PREDICT = dict(U=1, S=1, A=-1)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def by(rows, *keys):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in keys)].append(r)
    return groups


def references(out, files):
    old = [r for r in read(files["starts.tsv"]) if r["seq"] == "KWW"]
    prior = [r for r in read(files["runs.tsv"]) if r["seq"] == "KWW" and r["mode"] in ("A", "H")]
    out["legacy_KWW"] = []
    require(len(old) == 3 and len(prior) == 54, "historical KWW")
    for r in old:
        for mode in ("A", "H"):
            for z in prior:
                if r["start"] == z["start"] and mode == z["mode"]:
                    a = {k: float(r[k+"_"+mode]) for k in ("U", "I", "d", "O", "G")}
                    out["legacy_KWW"].append(dict(
                        uid=r["run_"+mode], k=75 if mode == "A" else 0, d_nm=a["d"],
                        U=a["U"], I=a["I"], L=a["U"]+a["I"], O=100*a["O"], G=100*a["G"],
                        probe={"fixed_WFD": "WFD", "own": "KWW", "bead": "bead"}[z["probe"]],
                        cut_nm=z["cut_nm"], **{k: z[k] for k in ("s", "a", "trials", *PATHS)}))
    require(len(out["legacy_KWW"]) == 54, "old reference join")
    out["legacy_WFD_OG"] = [r for r in read(files["contrasts.tsv"]) if r["metric"] in ("O", "G")]


def levels(out):
    frames = by(out["frames"], "arm")
    counts = by(out["paths"], "arm", "probe", "cut_nm")
    require(len(frames) == 24 and len(counts) == 216, "cohort")
    out["arms"], out["probes"] = [], []
    for a in ARMS:
        part = frames[(a,)]
        tag = {k: part[0][k] for k in ("arm", "start", "k", "band")}
        require([r["ps"] for r in part] == list(range(50500, 350000, 1000)), "300 frame grid")
        level = {k: mean(float(r[k]) for r in part) for k in CORE if k != "U30"}
        level["U30"] = mean(float(r["U"]) for r in part[::10])
        require(abs(level["U"]+level["I"]-level["L"]) < 1e-9, "U+I=L")
        out["arms"].append(dict(**tag, **level))
        for probe, cut in RULERS:
            rows = counts[a, probe, cut]
            require([r["ps"] for r in rows] == [r["ps"] for r in part[::10]], "30 frame grid")
            n, s, y = [sum(r[k] for r in rows) for k in ("trials", "s", "a")]
            require(n == 8640000 and 0 <= y <= s <= n and s > 0, "probe denominators")
            out["probes"].append(dict(**tag, probe=probe, cut_nm=cut, trials=n, s=s, a=y,
                                      S=100*s/n, A=100*y/n, E=100*(s-y)/n, B=100*(s-y)/s))


def contrasts(vec):
    # 6 paired packings; tuple order k5N k5F k25N k25F.
    a, b, c, d = vec
    return dict(RN=a-c, RF=b-d, D5=a-b, D25=c-d,
                mean_D=((a-b)+(c-d))/2, interaction=(a-c)-(b-d))


def estimate(metric, name, dx, probe, cut):
    x = list(map(float, dx))
    require(len(x) == 6 and np.isfinite(x).all(), "invalid contrast")
    m, sd = mean(x), stdev(x)
    width = T95*sd/sqrt(6)
    return dict(metric=metric, contrast=name, probe=probe, cut_nm=cut, units=UNITS.get(metric, "count/peptide"),
                mean=m, sd=sd, lo=m-width if sd else "NA", hi=m+width if sd else "NA",
                n_pos=sum(v > 0 for v in x), n_neg=sum(v < 0 for v in x),
                **{f"s{j}": v for j, v in enumerate(x, 1)})


def supported(row, sign):
    return row["sd"] > 0 and (row["lo"] > 0 if sign == 1 else row["hi"] < 0)


def strict(row):
    sign = PREDICT[row["metric"]]
    all_six = row["n_pos" if sign == 1 else "n_neg"] == 6
    if all_six:
        return "PASS" if supported(row, sign) else "PRECISION_UNRESOLVED"
    return "NOT_ALL_SIX"


def summarize(out):
    stats = {}
    for (probe, cut), rows in [(("", ""), out["arms"]), *by(out["probes"], "probe", "cut_nm").items()]:
        raw = {r["arm"]: r for r in rows}
        require(set(raw) == set(ARMS) and len(rows) == 24, "missing arms")
        for metric in (PATHS if probe else CORE):
            v = np.array([[raw[f"s{i}_k{k}_{b}"][metric] for i in range(1, 7)]
                          for k in (5, 25) for b in "NF"])
            for name, delta in contrasts(v).items():
                stats[metric, name, probe, cut] = estimate(metric, name, delta, probe, cut)
    out["contrasts"] = list(stats.values())
    out["primary"], out["sensitivity"] = [], []
    for name in ("RN", "RF"):
        u, u30 = [stats[m, name, "", ""] for m in ("U", "U30")]
        primary = [u, stats["S", name, "WFD", .4], stats["A", name, "WFD", .4]]
        for row in primary:
            out["primary"].append(dict(**row, decision=strict(row)))
        for probe, cut in RULERS:
            s, a = [stats[m, name, probe, cut] for m in ("S", "A")]
            n = sum(u[k] > 0 and s[k] > 0 and a[k] < 0 for k in (f"s{i}" for i in range(1, 7)))
            out["sensitivity"].append(dict(contrast=name, probe=probe, cut_nm=cut, joint_direction=n,
                                          delta_U=u["mean"], delta_U30=u30["mean"],
                                          delta_S=s["mean"], delta_A=a["mean"],
                                          S_vs_primary=np.sign(s["mean"]) == np.sign(primary[1]["mean"]),
                                          A_vs_primary=np.sign(a["mean"]) == np.sign(primary[2]["mean"])))


def tabulate(out, files):
    levels(out)
    references(out, files)
    summarize(out)


def main():
    here = Path(__file__).resolve().parent
    data = here.parents[1]
    kinds = dict(start=int, k=int, ps=int, trials=int, s=int, a=int, cut_nm=float)
    out = {n: [{k: kinds.get(k, str)(v) for k, v in r.items()} for r in read(here/(n+".tsv"))] for n in ("frames", "paths")}
    tabulate(out, {"starts.tsv": data/"paper2_P0P1_WFD_20261219/science/family/starts.tsv",
                   "runs.tsv": here.parent/"figure_source/data/cross/runs.tsv",
                   "contrasts.tsv": data/"paper2_manuscript_v0.25.6/revision/new_si/data/contrasts.tsv"})
    for name in ("arms", "probes", "contrasts", "primary", "sensitivity", "legacy_KWW", "legacy_WFD_OG"):
        with (here/(name+".tsv")).open("w", newline="") as f:
            w = csv.DictWriter(f, list(out[name][0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(out[name])
        print(name, len(out[name]))


if __name__ == "__main__":
    main()
