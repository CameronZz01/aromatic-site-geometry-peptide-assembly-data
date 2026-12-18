#!/usr/bin/env python3
"""Worked example for SI Section S29: every pair-layout quantity of the article, computed by hand-sized steps
from the six integer counts of one matched start, then checked against the six-start values printed in the
article.

Input: figure3_arm_counts.tsv (per-start integer counts of the six layout classes in each biased arm,
10.0-299.0 ns) and figure3_effect_summary.tsv (the six-start means and intervals of Figure 3 / Table 3).
No trajectory is read and nothing is re-estimated.

  python3 -B metric_worked_example.py            # verify and print
  python3 -B metric_worked_example.py --write    # also write metric_worked_example.md
"""
from pathlib import Path
from statistics import mean
import argparse
import csv

HERE = Path(__file__).resolve().parent
T = 24 * 8 * 2891                     # possible unlike pair-times per run and window
STARTS = ("A1", "A2", "A3", "B1", "B2", "B3")
CLASSES = ("single", "strict_X", "strict_Y", "disjoint", "three", "four")
ARMS = {"WFD/WDF": ("near", "far"), "KWW/WKW": ("short", "mid")}      # (closer arm, farther arm)


def read_counts():
    with (HERE / "figure3_arm_counts.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {(r["pair"], r["config"], r["start"], r["arm"]): {k: int(r[k]) for k in CLASSES} for r in rows}


def quantities(c):
    """All quantities of one arm of one start, from its six class counts."""
    d = sum(c.values())                                   # contacting unlike pair-times
    joint = c["disjoint"] + c["three"] + c["four"]
    bridged = c["strict_X"] + c["three"] + c["four"]      # one partner ring touches both rings of X
    return {
        "D": d, "f": 100 * d / T,
        "X_only": 100 * c["strict_X"] / d, "Y_only": 100 * c["strict_Y"] / d, "M": 100 * joint / d,
        "X2": 100 * (c["strict_X"] + joint) / d, "Y2": 100 * (c["strict_Y"] + joint) / d,
        "dprime": (c["strict_Y"] - c["strict_X"]) / d,
        "bridged": bridged, "R": 100 * (c["three"] + c["four"]) / bridged,
        "p_joint": 100 * joint / T, "p_X2": 100 * (c["strict_X"] + joint) / T, "p_Y2": 100 * (c["strict_Y"] + joint) / T,
    }


def split(near, far, key):
    """Exact split of a change in p = f*q into a contact-frequency term and a composition term (points)."""
    fn, fs, qn, qs = near["f"] / 100, far["f"] / 100, near[key] / 100, far[key] / 100
    freq, comp = (fn - fs) * (qn + qs) / 2, (qn - qs) * (fn + fs) / 2
    assert abs(freq + comp - (fn * qn - fs * qs)) < 1e-15
    return 100 * freq, 100 * comp


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    counts = read_counts()
    assert len(counts) == 48
    q = {k: quantities(v) for k, v in counts.items()}

    # 1. the six-start means of the article, recomputed from the counts
    with (HERE / "figure3_effect_summary.tsv").open() as fh:
        printed = {(r["pair"], r["config"], r["metric"]): float(r["mean_pp"]) for r in csv.DictReader(fh, delimiter="\t")}
    names = {"X2": "X2", "Y2": "Y2", "M": "M", "strict_X": "X_only", "strict_Y": "Y_only", "R": "R"}
    means = {}
    for pair, (near, far) in ARMS.items():
        for cfg in ("AA-C", "AA-F"):
            diff = {k: [q[pair, cfg, s, near][k] - q[pair, cfg, s, far][k] for s in STARTS] for k in q[pair, cfg, "A1", near]}
            for metric, key in names.items():
                assert abs(mean(diff[key]) - printed[pair, cfg, metric]) < 5e-7, (pair, cfg, metric)
            assert abs(mean(a - b for a, b in zip(diff["X2"], diff["Y2"])) - printed[pair, cfg, "X_minus_Y"]) < 5e-7
            assert abs(-100 * mean(diff["dprime"]) - printed[pair, cfg, "X_minus_Y"]) < 5e-7
            terms = {k: [split(q[pair, cfg, s, near], q[pair, cfg, s, far], k) for s in STARTS] for k in ("M", "X2", "Y2")}
            means[pair, cfg] = {"d" + k: mean(diff[k]) for k in diff} | {
                k + "_freq": mean(t[0] for t in terms[k]) for k in terms} | {k + "_comp": mean(t[1] for t in terms[k]) for k in terms}
    # numbers quoted in the main text (per possible pair-time, percentage points)
    for (pair, cfg), biased, joint in ((("WFD/WDF", "AA-C"), 2.53, None), (("WFD/WDF", "AA-F"), 2.91, (0.65, 0.76)),
                                       (("KWW/WKW", "AA-C"), 2.01, (-0.052, 0.811)), (("KWW/WKW", "AA-F"), 2.55, (0.477, 1.007))):
        m = means[pair, cfg]
        assert round(m["dp_X2"], 2) == biased, (pair, cfg, m["dp_X2"])
        if joint:
            digits = 2 if pair == "WFD/WDF" else 3
            assert (round(m["M_freq"], digits), round(m["M_comp"], digits)) == joint, (pair, cfg, m["M_freq"], m["M_comp"])
    m = means["WFD/WDF", "AA-F"]
    assert (round(m["dp_Y2"], 2), round(m["Y2_freq"], 2), round(m["Y2_comp"], 2)) == (1.50, 1.34, 0.16)
    assert round(m["dp_joint"], 2) == 1.41

    # 2. one start written out: WFD/WDF, AA-F, start A1
    key = ("WFD/WDF", "AA-F", "A1")
    far, near = counts[*key, "far"], counts[*key, "near"]
    qf, qn = q[*key, "far"], q[*key, "near"]
    lines = ["| Step | Separated arm | Near arm | Near − separated |", "|---|---:|---:|---:|"]

    def row(label, a, b, c=""):
        lines.append(f"| {label} | {a} | {b} | {c} |")

    def pp(x, digits=2):
        return f"{x:+.{digits}f}".replace("-", "−")

    for name, label in zip(CLASSES, ("One edge", "Biased only: WFD uses both rings on one WDF ring",
                                     "Partner only: WDF uses both rings on one WFD ring",
                                     "Two disjoint edges", "Three edges", "Four edges")):
        row(label + " (count)", f"{far[name]:,}", f"{near[name]:,}")
    row("**D**, contacts (sum of the six counts)", f"{qf['D']:,}", f"{qn['D']:,}")
    row("**f** = D/T, with T = 555,072", f"{qf['f']:.2f}%", f"{qn['f']:.2f}%", pp(qn["f"] - qf["f"]))
    row("Biased-only share = biased only/D", f"{qf['X_only']:.2f}%", f"{qn['X_only']:.2f}%", pp(qn["X_only"] - qf["X_only"]))
    row("Partner-only share = partner only/D", f"{qf['Y_only']:.2f}%", f"{qn['Y_only']:.2f}%", pp(qn["Y_only"] - qf["Y_only"]))
    row("**M** = (disjoint + three + four)/D", f"{qf['M']:.2f}%", f"{qn['M']:.2f}%", pp(qn["M"] - qf["M"]))
    row("**X₂** = biased-only share + M", f"{qf['X2']:.2f}%", f"{qn['X2']:.2f}%", pp(qn["X2"] - qf["X2"]))
    row("**Y₂** = partner-only share + M", f"{qf['Y2']:.2f}%", f"{qn['Y2']:.2f}%", pp(qn["Y2"] - qf["Y2"]))
    row("**Δ′** = (partner only − biased only)/D, a fraction", pp(qf["dprime"], 4), pp(qn["dprime"], 4),
        pp(qn["dprime"] - qf["dprime"], 4))
    row("Bridged contacts = biased only + three + four (count)", f"{qf['bridged']:,}", f"{qn['bridged']:,}")
    row("**R** = (three + four)/bridged", f"{qf['R']:.2f}%", f"{qn['R']:.2f}%", pp(qn["R"] - qf["R"]))
    row("Joint occupancy per possible pair–time = f × M", f"{qf['p_joint']:.3f}%", f"{qn['p_joint']:.3f}%",
        pp(qn["p_joint"] - qf["p_joint"], 3))
    freq, comp = split(qn, qf, "M")
    row("– part from the change in contact frequency", "", "", pp(freq, 3))
    row("– part from the change in composition", "", "", pp(comp, 3))
    # numbers quoted in the prose of SI Section S29
    joint_far, joint_near = (c["disjoint"] + c["three"] + c["four"] for c in (far, near))
    assert (joint_far, joint_near) == (3487, 12098)
    assert (far["strict_X"] + joint_far, far["strict_Y"] + joint_far) == (5213, 9450)
    assert (far["three"] + far["four"], near["three"] + near["four"]) == (3063, 11670)
    assert (qf["bridged"], qn["bridged"]) == (4789, 20351)
    assert (round(20351 / 4789, 2), round(11670 / 3063, 2)) == (4.25, 3.81)
    assert (round(qn["X2"] - qf["X2"], 2), round(qn["Y2"] - qf["Y2"], 2)) == (23.24, 6.71)
    assert round(qn["X2"] - qf["X2"] - (qn["Y2"] - qf["Y2"]), 2) == 16.54
    assert (round(freq, 3), round(comp, 3), round(qn["p_joint"] - qf["p_joint"], 3)) == (0.737, 0.814, 1.551)
    assert abs(qn["X2"] - qf["X2"] - (qn["Y2"] - qf["Y2"]) + 100 * (qn["dprime"] - qf["dprime"])) < 1e-9
    six = means["WFD/WDF", "AA-F"]
    foot = ("Six-start means of the same differences (AA-F, WFD/WDF): X₂ {dX2}, Y₂ {dY2}, M {dM}, biased only {dX_only}, "
            "partner only {dY_only}, R {dR} points; Δ′ {dd}.").format(
        **{k: pp(v) for k, v in six.items() if k in ("dX2", "dY2", "dM", "dX_only", "dY_only", "dR")}, dd=pp(six["ddprime"], 4))
    text = "\n".join(lines) + "\n\n" + foot + "\n"
    print(text)
    if opt.write:
        (HERE / "metric_worked_example.md").write_text(text)
    print("Verified: 48 arm records; six-start means of X2, Y2, X2-Y2, M, one-sided classes and R equal figure3_effect_summary.tsv; "
          "per-opportunity values and both decompositions equal the numbers quoted in the article.")


if __name__ == "__main__":
    main()
