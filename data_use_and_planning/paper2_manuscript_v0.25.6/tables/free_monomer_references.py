#!/usr/bin/env python3
"""Single-peptide references: intramolecular aromatic-site separations from accepted small files.

No trajectory is read.  Pentapeptide values are the per-start means stored in the accepted
diagnosis files; WFD/WDF values and the free coarse-grained contrasts are parsed from the
accepted integration and acceptance notes.  All atomistic units carry the sampling status
NOT_YET_SUFFICIENT; the table is a finite-duration description, not a model comparison.

Run:  python3 -I -B free_monomer_references.py
"""
import itertools
import json
import math
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DER = HERE.parents[2] / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
P = DER / "PARATERA_CLUSTER_20261023"
AAC = P / "RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5"
AAF = P / "E5_F3_RECOVERY_20261101/ROOT_ACCEPTANCE_20261103"
AAF_SWWKS = P / "SWWKS_F_S2_RECOVERY_20261109/SWWKS_SIX_START_CANDIDATE"
E2 = P / "SIX_GPU_20261025/handoffs/AA_E2/SCIENTIFIC_INTEGRATION.md"
FREE_CG = DER / "G4_FREE_PENTA36_20261022/ACCEPTANCE_20261024/README.md"
MINUS = "−"


def mean(v):
    return math.fsum(v) / len(v)


def s(x, digits=3):
    return ("+" if x >= 0 else MINUS) + f"{abs(x):.{digits}f}"


def unit(folder, seq, projection):
    data = json.loads((folder / f"{seq}__{projection}__DIAGNOSIS.json").read_text())
    values = data["empirical_d_run_means"]
    assert len(values) == 6
    return values, data["sampling_status"]


def main():
    out = {"pentapeptides": {}, "status": set()}
    lines = ["| Configuration | SKWWS | SWKWS | SWWKS | SWKWS minus SKWWS | Range of the 36 start-to-start differences |",
             "|---|---:|---:|---:|---:|---|"]
    for name, folders in (("AA-C", {q: AAC for q in ("SKWWS", "SWKWS", "SWWKS")}),
                          ("AA-F", {"SKWWS": AAF, "SWKWS": AAF, "SWWKS": AAF_SWWKS})):
        for projection, label in (("M3", "adapted Martini 3 mapping"), ("M2", "Martini 2.1 mapping")):
            cells, vals = [], {}
            for seq in ("SKWWS", "SWKWS", "SWWKS"):
                values, status = unit(folders[seq], seq, projection)
                out["status"].add(status)
                vals[seq] = values
                cells.append(f"{mean(values):.3f}\u00a0({min(values):.3f}–{max(values):.3f})")
            diffs = [a - b for a, b in itertools.product(vals["SWKWS"], vals["SKWWS"])]
            contrast = mean(vals["SWKWS"]) - mean(vals["SKWWS"])
            lines.append(f"| {name}, {label} | " + " | ".join(cells) + f" | {s(contrast)} | {s(min(diffs))} to {s(max(diffs))} |")
            out["pentapeptides"][f"{name}/{projection}"] = {"means": {k: mean(v) for k, v in vals.items()},
                                                            "runs": vals, "contrast": contrast,
                                                            "cross_range": [min(diffs), max(diffs)]}
    assert out["status"] == {"NOT_YET_SUFFICIENT"}, out["status"]
    out["status"] = "NOT_YET_SUFFICIENT"

    text = FREE_CG.read_text(encoding="utf-8")
    free_cg = {}
    for model, key in (("M2.1-E", "Martini 2.1"), ("adapted-M3-k75", "adapted Martini 3")):
        m = re.search(rf"\| {re.escape(model)} \| SKWWS \| ([{MINUS}\-0-9.]+) \| ([{MINUS}\-0-9.]+) to ([{MINUS}\-0-9.]+) \|", text)
        free_cg[key] = [float(g.replace(MINUS, "-")) for g in m.groups()]
    out["free_cg_SWKWS_minus_SKWWS_nm"] = free_cg
    for key, (c, lo, hi) in free_cg.items():
        lines.append(f"| Single-peptide CG, {key} | | | | {s(c)} | {s(lo)} to {s(hi)} |")

    text = E2.read_text(encoding="utf-8")
    m = re.search(r"The FULL mean atomistic ring-centroid distance for WDF in C/F is ([0-9.]+)/([0-9.]+) nm, and for WFD ([0-9.]+)/([0-9.]+) nm", text)
    wdf_c, wdf_f, wfd_c, wfd_f = map(float, m.groups())
    m = re.search(r"for WFD it is \+([0-9.]+) nm, cross range \[\+([0-9.]+),\+([0-9.]+)\] nm", text)
    cross = [float(g) for g in m.groups()]
    rows = {}
    for cfg, proj in (("AA-C", "M3"), ("AA-F", "M3")):
        m = re.search(rf"\|{cfg}/{proj}\|([{MINUS}\-0-9.]+)\|\[([{MINUS}\-0-9.]+),([+{MINUS}\-0-9.]+)\]\|", text)
        rows[cfg] = [float(g.replace(MINUS, "-")) for g in m.groups()]
    out["WFD_WDF"] = {"ring_centre_nm": {"WDF": {"AA-C": wdf_c, "AA-F": wdf_f}, "WFD": {"AA-C": wfd_c, "AA-F": wfd_f}},
                      "mapped_WFD_minus_WDF_nm": rows, "mapped_WFD_AAF_minus_AAC_nm": cross}
    wf = ["| Configuration | WFD ring-centre distance (nm) | WDF ring-centre distance (nm) | Mapped-site separation, WFD minus WDF (nm) | Range of the 36 start-to-start differences |",
          "|---|---:|---:|---:|---|"]
    for cfg, a, b in (("AA-C", wfd_c, wdf_c), ("AA-F", wfd_f, wdf_f)):
        c, lo, hi = rows[cfg]
        wf.append(f"| {cfg} | {a:.3f} | {b:.3f} | {s(c)} | {s(lo)} to {s(hi)} |")
    (HERE / "free_monomer_pentapeptides.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (HERE / "free_monomer_wfd_wdf.md").write_text("\n".join(wf) + "\n", encoding="utf-8")
    (HERE / "FREE_MONOMER_REFERENCES.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("\n".join(lines)); print(); print("\n".join(wf)); print(cross)


if __name__ == "__main__":
    main()
