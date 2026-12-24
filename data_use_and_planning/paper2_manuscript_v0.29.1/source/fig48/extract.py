"""Rebuild data for the two figures from full-precision archived summaries.

Usage: python extract.py /path/to/summary_tables /path/to/supporting_information.md
No plotting or MD analysis. Output tables are retained for standalone redraws.
"""
from pathlib import Path
import csv
import json
import hashlib
from itertools import product
from math import isclose
from statistics import mean
import sys

OUT = Path(__file__).resolve().parent
TABLES, SI = map(Path, sys.argv[1:])
text = SI.read_text(encoding="utf-8")
inputs = {}


def source(name):
    data = (TABLES / name).read_bytes()
    inputs[name] = hashlib.sha256(data).hexdigest()
    if name.endswith("json"):
        return json.loads(data)
    return list(csv.DictReader(data.decode().splitlines(), delimiter="\t"))


def write(name, rows):
    with (OUT / (name + ".tsv")).open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def table(tag):
    body = text.split("**Table S" + tag + ".", 1)[1].split("\n\n", 2)[1]
    return [[x.strip() for x in s.strip("|").split("|")] for s in body.splitlines()[2:]]


def num(value):
    return float(value.split()[0].replace("−", "-"))


def verify(values, published, digits):
    assert len(values) == len(published)
    for v, p in zip(values, published):
        assert round(v, digits) == num(p), (v, p, digits)


def isomers():
    rows = source("chain_context_contrasts_unified.tsv")
    assert len(rows) == 68
    seen = set()
    for model, tag in (("M3", "23"), ("M2", "24")):
        si = table(tag)
        selected = [r for r in rows if r["model"] == model]
        assert len(si) == len(selected) == 34
        for r, t in zip(selected, si):
            n = {"low": 600, "high": 1200}[r["condition"]]
            key = r["one_three"], r["adjacent"], n, model
            assert key not in seen
            seen.add(key)
            assert f"{key[0]} − {key[1]}" == t[0].rstrip("‡†")
            assert len(key[0]) == len(key[1]) == int(t[1])
            assert n == int(t[2].replace(",", ""))
            verify([float(r[k]) for k in ("O_main", "O_late", "d_main", "d_late")],
                   t[3:7], 3)
            r["peptides"] = n
            r["length"] = len(key[0])
            for window, published in zip(("main", "late"), t[9].split("/")):
                d = float(r["d_" + window])
                o = float(r["O_" + window])
                assert o * d != 0
                r["closer_minus_farther_" + window + "_pp"] = o * (100 if d < 0 else -100)
                assert (d * o < 0) == (published.strip() == "yes")
    def order(r):
        return (r["model"], r["length"], ("KWW", "KFF", "WFD").index(r["family"]),
                r["one_three"], r["adjacent"], r["peptides"])
    rows.sort(key=order)
    exceptions = [r for r in rows if r["closer_minus_farther_main_pp"] < 0]
    assert len(exceptions) == 8
    assert all(r["model"] == "M2" and r["family"] == "KFF" and r["length"] in (5, 7)
               for r in exceptions)
    write("isomers", rows)


def springs():
    raw = source("spring0_pair_effects.json")["tables"]["primary"]
    sep = source("figure5_spring_distances.tsv")
    assert len(sep) == 6
    for r in sep:
        for axis in ("B", "d"):
            rec = raw[axis + "_nm"]["members"][r["sequence"]]
            a, b = [rec[arm]["values"][int(r["start"])-1] for arm in ("A", "SPRING0")]
            for name, value in (("retained", a), ("removed", b)):
                assert abs(float(r[f"{axis}_{name}_nm"]) - value) < 1e-12
            assert abs(float(r[f"delta_{axis}_nm"]) - (b - a)) < 1e-12
    write("spring_distance", sep)
    arms, means = [], []
    for key, published in zip(("O", "d_nm", "R100"), table("4c")):
        for arm, si in zip(("A", "SPRING0"), published[1:]):
            rec = raw[key]
            assert rec["cross_sequence_3x3_not_nine_independent_replicates"]
            x, y = [rec["members"][s][arm]["values"] for s in ("SWKWS", "SKWWS")]
            assert len(x) == len(y) == 3
            for seq, series in (("SWKWS", x), ("SKWWS", y)):
                for start, v in enumerate(series, 1):
                    arms.append(dict(metric=key, sequence=seq, arm=arm, start=start, value=v))
            values = summarize(x, y)
            verify([values["center"]], [si], 3)
            ref = rec["SWKWS_minus_SKWWS"][arm]
            for stat, name in zip(("center", "lo", "hi"), ("mean", "min", "max")):
                assert isclose(values[stat], ref[name], abs_tol=1e-12)
            means.append(dict(metric=key, arm=arm, **values))
    write("spring_runs", arms)
    write("spring_order", means)


def summarize(x, y):
    assert len(x) == len(y) == 3
    return dict(center=mean(x) - mean(y), lo=min(x) - max(y), hi=max(x) - min(y))


def reference():
    rows = source("figure5_kww_common_coordinates.tsv")
    assert len(rows) == 24 and len(set(r["packing_id"] for r in rows)) == 18
    ids, out = {}, []
    for model, published in zip(("AA-C", "AA-F", "M3-A", "M3-OFF"), table("31")):
        sel = [r for r in rows if r["model"] == model]
        assert len(sel) == 6 and all(int(r["peptide_frames"]) == 9280 for r in sel)
        ids[model] = [r["packing_id"] for r in sel]
        for k, j in (("reference_angle", 1), ("common_partner", 3), ("no_partner", 4)):
            values = [100 * int(r[k + "_count"]) / int(r["peptide_frames"]) for r in sel]
            verify([mean(values)], [published[j]], 2)
            out.append(dict(model=model, event=k, center=mean(values), lo=min(values), hi=max(values)))
    assert ids["M3-A"] == ids["M3-OFF"]
    assert len(set(ids["AA-C"] + ids["AA-F"] + ids["M3-A"])) == 18
    write("kww_runs", rows)
    write("kww_percent", out)


def recipes():
    all_runs = source("aa_pure_box_recipe_runs.tsv")
    rows = [r for r in all_runs if r["sequence"] in ("WFD", "WDF")]
    assert len(all_runs) == 96 and len(rows) == 48
    assert len({r["run_id"] for r in rows}) == 48
    assert all(r["frames"] == "29001" for r in rows)
    out = []
    for config, level, batch in product(("AA-C", "AA-F"), ("147", "300"), ("A", "B")):
        pub, = [t for t in table("38") if t[:3] == ["WFD−WDF", config, batch]]
        i = int(level == "300")
        for key, scale, cell, digits in (("mapped_site_spacing_nm", 1, pub[6].split("/")[i], 4),
                                         ("O_frame_weighted", 100, pub[3+i], 2)):
            x, y = [[float(r[key]) * scale for r in rows if r["sequence"] == s
                     and r["configuration"] == config and r["batch"] == batch
                     and r["nominal_peptide_mM"] == level] for s in ("WFD", "WDF")]
            values = summarize(x, y)
            verify([values["center"]], [cell], digits)
            out.append(dict(configuration=config, nominal_mM=level, batch=batch,
                            metric=key, units="pp" if scale == 100 else "nm", **values))
    write("wfd_runs", rows)
    write("wfd_contrasts", out)


isomers()
springs()
reference()
recipes()
inputs["SI"] = hashlib.sha256(SI.read_bytes()).hexdigest()
(OUT / "inputs.json").write_text(json.dumps(inputs, indent=2) + "\n", encoding="utf-8")
print("Matched SI values in S23, S24, S4c, S31 and S38.")
