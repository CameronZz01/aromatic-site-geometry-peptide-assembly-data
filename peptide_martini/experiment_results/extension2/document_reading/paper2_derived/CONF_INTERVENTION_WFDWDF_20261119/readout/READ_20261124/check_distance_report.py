#!/usr/bin/env python3
"""Independently audit saved distance-cell counts to the descriptive report.

Only existing JSON is read. No NPZ/trajectory is opened and no registered reader,
distance_resolved function, or other scientific code is imported. Fractions and
the standard library independently reconstruct arithmetic after binning. Output
is deterministic JSON on stdout; this script does not write files.
"""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
CI = HERE.parent.parent
CONFIGS = ("AA-C", "AA-F")
ARMS = ("near", "far")
WINDOWS = ("main", "main_shift300")
STARTS = tuple((b, p) for b in "AB" for p in (1, 2, 3))
N = 26
EPS = 1e-12
PINS = {
    "direction/DISTANCE_RESOLVED.json": "1aa0d6c73cc0e36839e8ea7ce3954fde3a8853d1a6f74abb3056e1eb5b0770c8",
    "direction/VALUES.json": "b746227efc6bbf296e8e0d49bce01bcb9ef9a67d393fa27c85db48c4f706f621",
    "direction/PER_RUN.json": "9ec834778ef241b5d919ecca9c7207dfacfa5f4ef53112a729a743795551d67c",
    "geometry/GEOMETRY_GATE.json": "436d328898def6f740ef59e87fe52b2fb692201ebde411e21a7d5aaf6334b7f6",
    "geometry/GEOMETRY_FIXED.json": "e183ff56a7301d28b4d65b1d0570f95d716ee802cf136cab5762a41496571440",
    "../reference/C_REFERENCE_CELLS.json": "7f5f3d33cfe8f7ee223a946d312563f6263da0a1dfee37752c2a3e486a7fd5c7",
    "../../production/package/contract/RUNS.json": "b19906540a3c3df33b25504fe6eb2224868ba2ac6a611b9fe434593e94cd2e41",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cell_label(i):
    if i == 0:
        return "below 0.30"
    if i == 25:
        return "1.50 and above"
    return "%.2f-%.2f" % ((25 + 5 * i) / 100, (30 + 5 * i) / 100)


def mean(values):
    return math.fsum(values) / len(values)


def summary(values):
    return {"values": values, "mean": mean(values), "min": min(values), "max": max(values)}


def ratio(numerator, denominator):
    return float(Fraction(numerator, denominator))


class Audit:
    def __init__(self):
        self.count = 0
        self.failed = []
        self.groups = {}
        self.maximum_gap = 0.0
        self.maximum_gap_by_group = {}

    def truth(self, actual, label, group):
        self.count += 1
        self.groups[group] = self.groups.get(group, 0) + 1
        if not actual:
            self.failed.append({"item": label, "group": group, "reason": "condition false"})

    def same(self, actual, expected, label, group):
        if isinstance(expected, dict):
            self.truth(isinstance(actual, dict) and set(actual) == set(expected), label + ".keys", group)
            if isinstance(actual, dict):
                for key, value in expected.items():
                    if key in actual:
                        self.same(actual[key], value, label + "." + str(key), group)
        elif isinstance(expected, list):
            self.truth(isinstance(actual, list) and len(actual) == len(expected), label + ".length", group)
            if isinstance(actual, list):
                for i, (x, y) in enumerate(zip(actual, expected)):
                    self.same(x, y, label + "[" + str(i) + "]", group)
        elif isinstance(expected, float):
            finite = isinstance(actual, (int, float)) and not isinstance(actual, bool) and math.isfinite(actual)
            gap = abs(actual - expected) if finite and math.isfinite(expected) else math.inf
            self.maximum_gap = max(self.maximum_gap, gap)
            self.maximum_gap_by_group[group] = max(self.maximum_gap_by_group.get(group, 0.0), gap)
            self.truth(gap <= EPS * max(1, abs(expected)), label, group)
        else:
            self.truth(type(actual) is type(expected) and actual == expected, label, group)


def inspect():
    audit = Audit()
    source_hashes = {name: sha(HERE / name) for name in PINS}
    loaded = {name: json.loads((HERE / name).read_text()) for name in PINS}
    for name, pin in PINS.items():
        audit.same(source_hashes[name], pin, "pin." + name, "source_binding")
    d = loaded["direction/DISTANCE_RESOLVED.json"]
    value_rows = loaded["direction/VALUES.json"]["runs"]
    values = {row["run_id"]: row for row in value_rows}
    per_run = loaded["direction/PER_RUN.json"]["runs"]
    g = loaded["geometry/GEOMETRY_GATE.json"]
    f = loaded["geometry/GEOMETRY_FIXED.json"]
    ref = loaded["../reference/C_REFERENCE_CELLS.json"]
    rows = loaded["../../production/package/contract/RUNS.json"]["runs"]
    contract = {row["run_id"]: row for row in rows}
    fixed = g["distance_resolved"]
    audit.same(f["geometry_gate_sha256"], source_hashes["geometry/GEOMETRY_GATE.json"],
               "fixed.geometry_digest", "source_binding")
    audit.same(f["program_sha256"], g["program_sha256"], "fixed.reader_binding", "source_binding")
    audit.same(f["locks"], g["locks"], "fixed.lock_binding", "source_binding")
    audit.same(d["reference_sha256"], source_hashes["../reference/C_REFERENCE_CELLS.json"],
               "direction.reference", "source_binding")
    audit.same(fixed["reference_sha256"], d["reference_sha256"], "geometry.reference", "source_binding")
    audit.same(d["schema"], "ci-distance-resolved-v1", "schema", "shape_and_identity")
    audit.same(d["role"], "report only: values, means and ranges; no label and no interval",
               "report_only", "shape_and_identity")
    audit.same(d["rule"], fixed["rule"], "geometry.rule", "shape_and_identity")
    audit.same(d["min_cell_records"], 200, "minimum_records", "shape_and_identity")
    audit.same(d["cells"], [cell_label(i) for i in range(N)], "cells", "shape_and_identity")
    audit.same(sorted(d), sorted(("schema", "role", "rule", "min_cell_records", "reference_sha256",
                                 "cells", "by_run", "three_steps", "conditional_prediction", "notes")),
               "top_level_fields", "shape_and_identity")
    audit.truth(len(rows) == len(contract) == len(value_rows) == len(values) == 24,
                "24_unique_contract_and_values", "shape_and_identity")
    audit.truth(not g["not_read"] and f["runs"] == 24, "complete_geometry", "shape_and_identity")
    for name, ids in (("geometry", g["runs"]), ("distance", d["by_run"]),
                      ("values", values), ("per_run", per_run)):
        audit.same(sorted(ids), sorted(contract), name + ".run_ids", "shape_and_identity")
    planned = {(c, a): sorted((row for row in rows if row["configuration"] == c
                               and row["intervention"] == a),
                              key=lambda row: (row["batch"], row["packing_replica"]))
               for c in CONFIGS for a in ARMS}
    for (c, arm), planned_rows in planned.items():
        audit.same([(q["batch"], q["packing_replica"]) for q in planned_rows], list(STARTS),
                   c + "." + arm + ".starts", "shape_and_identity")
    for c in CONFIGS:
        audit.same([q["parent_run_id"] for q in planned[c, "near"]],
                   [q["parent_run_id"] for q in planned[c, "far"]],
                   c + ".paired_parents", "shape_and_identity")

    full = {}
    integer_totals = {}
    for rid, row in contract.items():
        identity = {"configuration": row["configuration"], "arm": row["intervention"],
                    "parent_run_id": row["parent_run_id"], "batch": row["batch"],
                    "packing": row["packing_replica"]}
        for name, record in (("geometry", g["runs"][rid]), ("values", values[rid]),
                             ("per_run", per_run[rid])):
            audit.same({key: record[key] for key in identity}, identity,
                       rid + "." + name + ".identity", "shape_and_identity")
        audit.same(values[rid]["sites_sha256"], g["runs"][rid]["sites_sha256"],
                   rid + ".values_sites_digest_record", "source_binding")
        audit.same(per_run[rid]["sites_sha256"], g["runs"][rid]["sites_sha256"],
                   rid + ".per_run_sites_digest_record", "source_binding")
        audit.same(sorted(d["by_run"][rid]), sorted(WINDOWS), rid + ".windows", "shape_and_identity")
        full[rid], integer_totals[rid] = {}, {}
        for win in WINDOWS:
            cells = d["by_run"][rid][win]
            audit.same(sorted(cells), ["n", "x_dual", "y_dual"], rid + "." + win + ".cell_fields", "stored_count_binding")
            for key in ("n", "x_dual", "y_dual"):
                audit.truth(len(cells[key]) == N and all(type(x) is int and x >= 0 for x in cells[key]),
                            rid + "." + win + "." + key + ".integers", "stored_count_binding")
            n, x, y = (cells[key] for key in ("n", "x_dual", "y_dual"))
            audit.truth(all(a + b <= c for a, b, c in zip(x, y, n)),
                        rid + "." + win + ".disjoint_dual_counts", "stored_count_binding")
            audit.same(n, g["runs"][rid]["windows"][win]["support"]["records_by_WFD_distance_cell"],
                       rid + "." + win + ".fixed_geometry_counts", "stored_count_binding")
            den, sx, sy = sum(n), sum(x), sum(y)
            p = per_run[rid]["windows"][win]
            for pool in ("X>Y", "Y>X"):
                audit.same(den, p["D"][pool], rid + "." + win + ".denominator." + pool, "stored_count_binding")
            audit.same(den, g["runs"][rid]["windows"][win]["support"]["hetero_contact_records"],
                       rid + "." + win + ".geometry_denominator", "stored_count_binding")
            for pool, key, count in (("X>Y", "FOCAL2", sx), ("X>Y", "PARTNER2", sy),
                                     ("Y>X", "FOCAL2", sy), ("Y>X", "PARTNER2", sx)):
                audit.same(p["q"][pool][key], ratio(count, den),
                           rid + "." + win + ".dual_share." + pool + "." + key, "stored_count_binding")
            value = ratio(sy - sx, den)
            audit.same(values[rid]["windows"][win], {"delta_prime": value, "status": "REPORTABLE"},
                       rid + "." + win + ".VALUES", "stored_count_binding")
            audit.same(p["delta_prime"], value, rid + "." + win + ".PER_RUN_delta", "stored_count_binding")
            full[rid][win] = value
            integer_totals[rid][win] = {"n": den, "x_dual": sx, "y_dual": sy}

    expected_three = {}
    for arm in ARMS:
        expected_three[arm] = {}
        ids = [q["run_id"] for c in CONFIGS for q in planned[c, arm]]
        for win in WINDOWS:
            cell_counts = {rid: d["by_run"][rid][win]["n"] for rid in ids}
            keep = [i for i in range(N) if all(cell_counts[rid][i] >= 200 for rid in ids)]
            audit.truth(bool(keep), arm + "." + win + ".nonempty_support", "shared_support")
            den = {rid: sum(cell_counts[rid][i] for i in keep) for rid in ids}
            weights = [float(sum((Fraction(cell_counts[rid][i], den[rid]) for rid in ids), Fraction(0)) / 12)
                       for i in keep]
            coverage = {rid: ratio(den[rid], sum(cell_counts[rid])) for rid in ids}
            plan = {"status": "FIXED", "cells": keep, "cell_labels_nm": [cell_label(i) for i in keep],
                    "weights": weights, "coverage": coverage, "runs": 12}
            audit.same(fixed["plan"][arm][win], plan, arm + "." + win + ".geometry_plan", "shared_support")
            by_run = {}
            for rid in ids:
                counts = d["by_run"][rid][win]
                diff = [y - x for y, x in zip(counts["y_dual"], counts["x_dual"])]
                by_run[rid] = {
                    "all_records": full[rid][win],
                    "common_support": ratio(sum(diff[i] for i in keep), den[rid]),
                    "common_weights": math.fsum(w * ratio(diff[i], counts["n"][i]) for i, w in zip(keep, weights)),
                    "coverage": coverage[rid],
                }
            configurations = {c: {key: summary([by_run[q["run_id"]][key] for q in planned[c, arm]])
                                   for key in ("all_records", "common_support", "common_weights", "coverage")}
                              for c in CONFIGS}
            difference = {key: configurations["AA-F"][key]["mean"] - configurations["AA-C"][key]["mean"]
                          for key in ("all_records", "common_support", "common_weights")}
            difference.update(change_by_keeping_common_support=difference["common_support"] - difference["all_records"],
                              change_by_common_weights=difference["common_weights"] - difference["common_support"])
            expected_three[arm][win] = {"status": "REPORTED", "cells": plan["cell_labels_nm"], "weights": weights,
                                        "by_run": by_run, "configurations": configurations,
                                        "configuration_difference": difference}
    audit.same(d["three_steps"], expected_three, "three_steps", "three_step_arithmetic")

    expected_conditional = {}
    for win in WINDOWS:
        supports = {c: {"cells": ref["configurations"][c][win]["supported_cells"],
                         "cell_labels_nm": [cell_label(i) for i in ref["configurations"][c][win]["supported_cells"]]}
                    for c in CONFIGS}
        by_run = {}
        for rid, row in contract.items():
            counts = d["by_run"][rid][win]
            c = row["configuration"]
            keep = supports[c]["cells"]
            den = sum(counts["n"][i] for i in keep)
            audit.truth(den > 0, rid + "." + win + ".reference_support_nonempty", "prediction_binding")
            prediction = math.fsum(counts["n"][i] * ref["configurations"][c][win]["response"][i]
                                   for i in keep) / den
            coverage = ratio(den, sum(counts["n"]))
            audit.same(fixed["conditional_prediction"][rid][win],
                       {"predicted_delta": prediction, "coverage": coverage},
                       rid + "." + win + ".fixed_prediction", "prediction_binding")
            fixed_prediction = fixed["conditional_prediction"][rid][win]["predicted_delta"]
            observed = ratio(sum(counts["y_dual"][i] - counts["x_dual"][i] for i in keep), den)
            by_run[rid] = {
                "predicted": fixed_prediction, "observed_on_the_same_cells": observed,
                "observed_all_records": full[rid][win],
                "observed_minus_predicted": observed - fixed_prediction, "coverage": coverage,
                "reference_configuration": c, "reference_support_cells": list(keep),
            }
        summaries = {c: {arm: {key: summary([by_run[q["run_id"]][key] for q in planned[c, arm]])
                               for key in ("predicted", "observed_on_the_same_cells", "observed_minus_predicted", "coverage")}
                          for arm in ARMS} for c in CONFIGS}
        tau = {}
        for c in CONFIGS:
            near = [by_run[q["run_id"]] for q in planned[c, "near"]]
            far = [by_run[q["run_id"]] for q in planned[c, "far"]]
            tau[c] = {
                "start_order": ["%s p%d" % s for s in STARTS],
                "predicted": [a["predicted"] - b["predicted"] for a, b in zip(near, far)],
                "observed_on_the_same_cells": [a["observed_on_the_same_cells"] - b["observed_on_the_same_cells"]
                                                for a, b in zip(near, far)],
                "scope": "near minus far on this configuration's reference support, not full-pool tau",
                "reference_support": supports[c],
                "coverage_by_arm": {arm: [by_run[q["run_id"]]["coverage"] for q in planned[c, arm]] for arm in ARMS},
            }
        differences = {arm: {
            "predicted": summaries["AA-F"][arm]["predicted"]["mean"] - summaries["AA-C"][arm]["predicted"]["mean"],
            "observed_on_the_same_cells": summaries["AA-F"][arm]["observed_on_the_same_cells"]["mean"]
                                          - summaries["AA-C"][arm]["observed_on_the_same_cells"]["mean"],
            "scope": "AA-F minus AA-C on their respective reference supports, not a common-support comparison or full-pool G",
            "reference_support_by_configuration": supports,
            "coverage_by_configuration": {c: summaries[c][arm]["coverage"] for c in CONFIGS},
        } for arm in ARMS}
        expected_conditional[win] = {
            "by_run": by_run, "by_configuration_and_arm": summaries, "tau_by_start": tau,
            "configuration_difference": differences,
            "unrestrained_parents_leave_one_out": fixed["unrestrained_yardstick"][win],
            "leave_one_out_role": "descriptive historical residuals only; not a prediction interval, tolerance or decision rule",
            "reference_support_by_configuration": supports,
        }
    audit.same(d["conditional_prediction"], expected_conditional,
               "conditional_prediction", "new_observed_residuals_and_contrasts")
    scientific_readback = []
    for win in WINDOWS:
        for c in CONFIGS:
            for arm in ARMS:
                block = expected_conditional[win]["by_configuration_and_arm"][c][arm]
                scientific_readback.append({
                    "window": win, "configuration": c, "arm": arm,
                    "reference_support_cells": expected_conditional[win]["reference_support_by_configuration"][c],
                    "predicted": {k: v for k, v in block["predicted"].items() if k != "values"},
                    "observed_on_the_same_cells": {k: v for k, v in block["observed_on_the_same_cells"].items() if k != "values"},
                    "observed_minus_predicted": {k: v for k, v in block["observed_minus_predicted"].items() if k != "values"},
                    "coverage": {k: v for k, v in block["coverage"].items() if k != "values"},
                })
    return {
        "schema": "independent-distance-report-recount-v1",
        "status": "PASS_STORED_CELL_COUNTS_TO_DISTANCE_REPORT" if not audit.failed else "FAIL",
        "scope": "Independent arithmetic from saved n/x_dual/y_dual cell counts to three-step summaries, new reference-support observations, residuals, coverage, paired contrasts and configuration contrasts; bound to fixed geometry, VALUES, PER_RUN and the pinned contract/reference JSON.",
        "source_sha256": source_hashes,
        "checker_sha256": sha(Path(__file__).resolve()),
        "checks": audit.count, "checks_by_group": audit.groups, "failed": audit.failed,
        "maximum_numeric_difference": audit.maximum_gap,
        "maximum_numeric_difference_by_group": audit.maximum_gap_by_group,
        "coverage": {"runs": len(contract), "windows": list(WINDOWS), "run_window_cell_sets": 48,
                     "fixed_cells_per_run_window": 26, "three_step_arm_windows": 4,
                     "conditional_observations_and_residuals": 48,
                     "paired_conditional_contrasts": 24, "configuration_contrasts": 4},
        "integer_totals_by_run_window": integer_totals,
        "recomputed_configuration_differences_three_steps": {
            arm: {win: expected_three[arm][win]["configuration_difference"] for win in WINDOWS} for arm in ARMS},
        "recomputed_conditional_summaries": scientific_readback,
        "limitations": [
            "Only saved post-binning cell counts are audited; membership of records in cells and contact masks is not independently reconstructed from NPZ or trajectories.",
            "Array hashes are compared as recorded strings across saved outputs, not recomputed from NPZ content.",
            "PER_RUN is used only to bind heterotypic denominators, dual shares and full-pool delta; other PER_RUN observables are outside this audit.",
            "Parent leave-one-out values are bound to the already-fixed geometry output, not independently recomputed in this checker.",
            "The predicted/observed configuration contrasts use different reference supports and are not common-support contrasts or full-pool G; paired contrasts are not full-pool tau.",
            "No intervals, significance or compatibility/relationship-change decisions are inferred from reweighting or historical leave-one-out ranges.",
            "This PASS concerns saved-statistics arithmetic only, not original binning provenance, full scientific acceptance, conformational equivalence or causal mediation.",
        ],
    }


if __name__ == "__main__":
    result = inspect()
    print(json.dumps(result, ensure_ascii=False, indent=2))
    raise SystemExit(0 if not result["failed"] else 1)
