#!/usr/bin/env python3
"""Reproduce the independent JSON-only geometry review; print JSON to stdout.

Reads three existing result JSON files next to this script and hashes the existing
ROOT_ACCEPTANCE checker without importing it. Does not open NPZ/trajectory files,
run scientific readers, or write files. Exit 0 means internal checks passed, not
that raw geometric statistics have been independently reconstructed.
"""
import hashlib
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXPECTED_GATE_SHA256 = "436d328898def6f740ef59e87fe52b2fb692201ebde411e21a7d5aaf6334b7f6"
POPS = ("all_WFD_molecule_frames", "hetero_contact_records")
CONFIGS = ("AA-C", "AA-F")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect():
    gate_path = HERE / "geometry/GEOMETRY_GATE.json"
    fixed_path = HERE / "geometry/GEOMETRY_FIXED.json"
    recount_path = HERE / "GEOMETRY_RECOUNT.json"
    checker_path = HERE.parent / "ROOT_ACCEPTANCE_20261124/verify_geometry_output.py"
    g = json.loads(gate_path.read_text())
    f = json.loads(fixed_path.read_text())
    r = json.loads(recount_path.read_text())
    checks = 0
    failures = []
    maxgap = {}

    def check(label, ok):
        nonlocal checks
        checks += 1
        if not ok:
            failures.append(label)

    def close(label, actual, expected, kind="numeric", tol=1e-12):
        gap = abs(actual - expected)
        maxgap[kind] = max(maxgap.get(kind, 0.0), gap)
        check(label, math.isfinite(actual) and math.isfinite(expected)
              and gap <= tol * max(1, abs(expected)))

    check("24 complete", len(g["runs"]) == 24 and not g["not_read"]
          and set(g["runs"]) == set(g["planned_runs"])
          and f["runs"] == 24 and f["not_read"] == [])
    check("geometry hash binding", digest(gate_path) == f["geometry_gate_sha256"]
          == r["sources"]["GEOMETRY_GATE.json"] == EXPECTED_GATE_SHA256)
    check("recount checker hash", digest(checker_path) == r["checker_sha256"])
    check("recount zero failures", r["status"] == "PASS_STORED_STATISTICS_TO_GATE"
          and r["checks"] == 5760 and r["failed"] == [])
    check("directions unread", g["direction_quantities_read"] is False)

    for rid, rec in g["runs"].items():
        windows = rec["windows"]
        main, first, second = (windows[w] for w in ("main", "main_h1", "main_h2"))
        check(rid + ".time partition", main["time_points"] == 2891
              and first["time_points"] == 1445 and second["time_points"] == 1446
              and windows["main_shift300"]["time_points"] == 2891)
        for key in ("hetero_contact_records", "possible_pairs_times"):
            check(rid + ".support additive." + key,
                  main["support"][key] == first["support"][key] + second["support"][key])
        check(rid + ".cells additive",
              main["support"]["records_by_WFD_distance_cell"] == [
                  x + y for x, y in zip(
                      first["support"]["records_by_WFD_distance_cell"],
                      second["support"]["records_by_WFD_distance_cell"])])
        for pop in POPS:
            p, x, y = (z[pop] for z in (main, first, second))
            n = p["n"]
            check(rid + "." + pop + ".n additive", n == x["n"] + y["n"])
            for key in ("mean_nm", "severe_share", "inside_share"):
                close(rid + "." + pop + "." + key, p[key],
                      (x["n"] * x[key] + y["n"] * y[key]) / n, key)
            for i in range(26):
                close(rid + "." + pop + ".hist " + str(i), p["histogram"][i],
                      (x["n"] * x["histogram"][i] + y["n"] * y["histogram"][i]) / n,
                      "histogram")
            variance = (
                x["n"] * (x["sd_nm"] ** 2 + (x["mean_nm"] - p["mean_nm"]) ** 2)
                + y["n"] * (y["sd_nm"] ** 2 + (y["mean_nm"] - p["mean_nm"]) ** 2)
            ) / n
            close(rid + "." + pop + ".pooled population variance",
                  p["sd_nm"] ** 2, variance, "pooled_variance")
            for win, z in windows.items():
                q = z[pop]
                check(rid + "." + win + "." + pop + ".inside severe disjoint",
                      q["inside_share"] + q["severe_share"] <= 1 + 1e-12)
                for key in ("severe_share", "inside_share"):
                    value = q[key] * q["n"]
                    close(rid + "." + win + "." + pop + ".integer " + key,
                          value, round(value), "integer_recovery", 1e-9)
                for i, share in enumerate(q["histogram"]):
                    value = share * q["n"]
                    close(rid + "." + win + "." + pop + ".integer hist " + str(i),
                          value, round(value), "integer_recovery", 1e-9)

    gate_summary = []
    for arm, blocks in g["arms"].items():
        for win, z in blocks.items():
            for pop in POPS:
                block = z[pop]
                groups = {c: [g["runs"][rid]["windows"][win][pop]
                              for rid in z["run_order"][c]] for c in CONFIGS}
                check(arm + "." + win + ".six per config",
                      all(len(rows) == 6 for rows in groups.values()))
                means = {c: math.fsum(q["mean_nm"] for q in rows) / 6
                         for c, rows in groups.items()}
                delta = means["AA-F"] - means["AA-C"]
                hist = {c: [math.fsum(q["histogram"][i] for q in rows) / 6
                            for i in range(26)] for c, rows in groups.items()}
                overlap = math.fsum(min(x, y) for x, y in zip(hist["AA-C"], hist["AA-F"]))
                severe = max(q["severe_share"] for rows in groups.values() for q in rows)
                close(arm + "." + win + "." + pop + ".mean difference",
                      block["mean_difference_nm"], delta, "gate_arithmetic")
                close(arm + "." + win + "." + pop + ".overlap",
                      block["overlap_coefficient"], overlap, "gate_arithmetic")
                close(arm + "." + win + "." + pop + ".severe",
                      block["largest_severe_share"], severe, "gate_arithmetic")
                check(arm + "." + win + "." + pop + ".criteria",
                      block["criteria"] == {"mean_difference": abs(delta) <= 0.02,
                                            "overlap": overlap >= 0.85,
                                            "severe_every_run": severe <= 0.01})
            check(arm + "." + win + ".verdict", z["verdict"] == (
                "COMPARABLE" if all(all(z[p]["criteria"].values()) for p in POPS)
                else "NOT_COMPARABLE"))
            gate_summary.append({
                "arm": arm, "window": win, "verdict": z["verdict"],
                "target_held_every_run": z["target_held_every_run"],
                "populations": {p: {k: z[p][k] for k in (
                    "mean_difference_nm", "overlap_coefficient", "largest_severe_share", "criteria")}
                    for p in POPS},
            })

    # Descriptive readback only: these summaries do not add checks to the count.
    support_summary = []
    for arm, blocks in g["distance_resolved"]["plan"].items():
        for win, z in blocks.items():
            reference_coverage = {}
            for c in CONFIGS:
                values = [g["distance_resolved"]["conditional_prediction"][rid][win]["coverage"]
                          for rid, q in g["runs"].items()
                          if q["configuration"] == c and q["arm"] == arm]
                reference_coverage[c] = [min(values), max(values)]
            support_summary.append({
                "arm": arm, "window": win, "shared_cells": z["cell_labels_nm"],
                "shared_weight_sum": math.fsum(z["weights"]),
                "shared_coverage_range": [min(z["coverage"].values()), max(z["coverage"].values())],
                "reference_coverage_by_config": reference_coverage,
            })
    return {
        "schema": "ci-geometry-json-internal-review-v1",
        "status": "PASS_JSON_INTERNAL_CONSISTENCY" if not failures else "FAIL",
        "scope": "Existing JSON only; no scientific code imported; no NPZ/trajectory opened; no file written by this script.",
        "sources_sha256": {
            "geometry/GEOMETRY_GATE.json": digest(gate_path),
            "geometry/GEOMETRY_FIXED.json": digest(fixed_path),
            "GEOMETRY_RECOUNT.json": digest(recount_path),
            "../ROOT_ACCEPTANCE_20261124/verify_geometry_output.py": digest(checker_path),
        },
        "review_script_sha256": digest(Path(__file__).resolve()),
        "checks": checks,
        "failures": failures,
        "maximum_absolute_difference_by_check": maxgap,
        "gate_summary": gate_summary,
        "descriptive_support_and_prediction_coverage": support_summary,
        "prediction_scope_readback": g["distance_resolved"]["prediction_scope"],
        "limitations": [
            "Per-run means, SDs, severe/inside shares and molecular histograms are not reconstructed from raw arrays.",
            "A saved direction_quantities_read=false flag is checked; access chronology is not independently reconstructed.",
            "The separate 5760-check recount is bound by its status and checker digest, not rerun here; its input receipt checks are not repeated.",
            "Support weights, conditional predictions and LOO values are not independently recomputed here; coverage summaries are descriptive readback.",
            "The 7245 assertions are software checks, not independent scientific observations.",
            "Geometry comparability is not conformational equivalence, direction acceptance or causal mediation.",
        ],
    }


if __name__ == "__main__":
    result = inspect()
    print(json.dumps(result, ensure_ascii=False, indent=2))
    raise SystemExit(0 if not result["failures"] else 1)
