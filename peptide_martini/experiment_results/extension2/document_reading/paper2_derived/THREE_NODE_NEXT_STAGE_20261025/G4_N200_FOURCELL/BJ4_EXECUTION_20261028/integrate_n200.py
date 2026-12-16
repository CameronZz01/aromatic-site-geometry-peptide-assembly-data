#!/usr/bin/env python3
"""Integrate completed fixed N200 readouts, without trajectory access or new tests.

Each common box supplies paired four-cell responses. Main/late, A/B and all-six
summaries stay distinct. Missing O is preserved; finite frames/neighbours are not
independent replicate units. This automatic integration is not ROOT acceptance.
"""
from __future__ import annotations
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
READOUT_STATUS = "SINGLE_TARGET_FIXED_TERM_READOUT_NOT_GROUP_OR_SAMPLING_ACCEPTANCE"
DEFAULT_PREPARATION_PROTOCOL = "single_steep_emstep1e-3_v0"
FIELDS = ["d", "n1", "n2", "I_site", "U", "A", "O", "n1_only", "n2_only"]
WINDOWS = ("primary", "late")
KINDS = ("target_OFF_minus_A_given_partners_A", "target_OFF_minus_A_given_partners_OFF",
         "partners_OFF_minus_A_given_target_A", "partners_OFF_minus_A_given_target_OFF",
         "linear_difference_interaction")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def read_json(path):
    return json.loads(Path(path).read_text())


def queue_rows(path):
    rows = read_json(path)["runs"]
    require(len(rows) == 36 and len({r["run_id"] for r in rows}) == 36, "fixed_QUEUE36_required")
    require(all(r["N"] == 200 and r["target_id_0based"] == 0 and r["production_ns"] == 600 for r in rows), "registered_N_target_duration")
    for sequence, expected_states in (("KWW", {("A", "A"), ("OFF", "A"), ("A", "OFF"), ("OFF", "OFF")}),
                                      ("WKW", {("A", "A"), ("OFF", "OFF")})):
        selected = [r for r in rows if r["sequence"] == sequence]
        commons = sorted({r["common_id"] for r in selected})
        require(len(commons) == 6, "six_common_boxes_required_" + sequence)
        for common in commons:
            matching = [r for r in selected if r["common_id"] == common]
            require({(r["target_state"], r["partner_state"]) for r in matching} == expected_states and len(matching) == len(expected_states), "complete_fixed_common_cells_" + common)
        for batch in ("A", "B"):
            require(len({r["common_id"] for r in selected if r["batch"] == batch}) == 3, "three_common_boxes_per_batch")
    return rows


def load_run(science, row):
    run = Path(science) / row["run_id"]
    required = ["COMPLETE.json", "RUN_SUMMARY.json", "ARRAY_REPLAY.json", "TARGET_FRAMES.npz", "WHOLE_BOX_FRAMES.npz"]
    missing = [name for name in required if not (run / name).is_file()]
    if missing:
        return None, {"status": "INCOMPLETE", "missing": missing}
    try:
        complete = read_json(run / "COMPLETE.json")
        summary = read_json(run / "RUN_SUMMARY.json")
        replay = read_json(run / "ARRAY_REPLAY.json")
        require(complete["status"] == summary["status"] == READOUT_STATUS, "not_registered_production_readout")
        require(complete["run_id"] == row["run_id"] == replay["run_id"], "completion_run_id_mismatch")
        require(complete["summary_sha256"] == sha(run / "RUN_SUMMARY.json"), "summary_SHA_mismatch")
        require(complete["array_replay_sha256"] == sha(run / "ARRAY_REPLAY.json"), "array_replay_SHA_mismatch")
        require(replay["status"] == "PASS" and replay["science_frames"] == 600, "array_replay_not_complete")
        for name in ("TARGET_FRAMES.npz", "WHOLE_BOX_FRAMES.npz"):
            require(summary["arrays_sha256"][name] == sha(run / name), "array_SHA_mismatch_" + name)
        actual = summary["run_identity"]
        for key in ("run_id", "N", "sequence", "common_id", "batch", "replicate", "target_state", "partner_state", "target_id_0based", "seeds", "production_ns"):
            require(actual[key] == row[key], "queue_identity_mismatch_" + key)
        for window in WINDOWS:
            values = summary["windows"][window]["target_run_mean"]
            require(values["n_frames"] == 300, "window_not_300_science_frames")
            require(0 <= values["O_coverage_fraction"] <= 1, "O_coverage_out_of_range")
            for field in FIELDS:
                value = values[field]
                require(value is None or (isinstance(value, (int, float)) and math.isfinite(value)), "nonfinite_exported_value_" + field)
                require(value is not None or field == "O", "unexpected_null_" + field)
            require((values["O"] is None) == (values["O_coverage_fraction"] == 0), "O_coverage_null_inconsistent")
        evidence = {name: {"path": str(run / name), "sha256": sha(run / name), "bytes": (run / name).stat().st_size} for name in required}
        # Preparation provenance does not alter fixed queue identity, values or pairing.
        exported_row = dict(row, preparation_protocol=actual.get("preparation_protocol", DEFAULT_PREPARATION_PROTOCOL))
        return {"row": exported_row, "windows": summary["windows"], "evidence": evidence}, {"status": "COMPLETE_VALIDATED"}
    except (KeyError, ValueError, RuntimeError, OSError) as error:
        return None, {"status": "INVALID_OR_COLLECTION_IN_PROGRESS", "reason": str(error)}


def statistics(values):
    defined = [x for x in values if x is not None]
    complete = len(defined) == len(values)
    return {"n_expected": len(values), "n_defined": len(defined), "values": values,
            "mean": sum(defined) / len(values) if complete and values else None,
            "range": [min(defined), max(defined)] if complete and values else None,
            "missing_preserved": not complete}


def subtract(first, second):
    return None if first is None or second is None else first - second


def cell_values(run, window):
    return {field: run["windows"][window]["target_run_mean"][field] for field in FIELDS}


def paired_common(selected, runs, window):
    cells = {(r["target_state"], r["partner_state"]): runs[r["run_id"]] for r in selected}
    require(len({r["common_id"] for r in selected}) == 1, "one_common_box_required")
    out = {"common_id": selected[0]["common_id"], "batch": selected[0]["batch"],
           "member_run_ids": {t + "/" + p: value["row"]["run_id"] for (t, p), value in cells.items()},
           "member_preparation_protocols": {t + "/" + p: value["row"]["preparation_protocol"] for (t, p), value in cells.items()},
           "member_O_coverage": {t + "/" + p: value["windows"][window]["target_run_mean"]["O_coverage_fraction"] for (t, p), value in cells.items()},
           "responses": {}}
    for field in FIELDS:
        y = {cell: cell_values(run, window)[field] for cell, run in cells.items()}
        if len(cells) == 4:
            target_a = subtract(y[("OFF", "A")], y[("A", "A")])
            target_off = subtract(y[("OFF", "OFF")], y[("A", "OFF")])
            response = [target_a, target_off,
                        subtract(y[("A", "OFF")], y[("A", "A")]),
                        subtract(y[("OFF", "OFF")], y[("OFF", "A")]),
                        subtract(target_off, target_a)]
            for kind, value in zip(KINDS, response):
                out["responses"].setdefault(kind, {})[field] = value
        else:
            out["responses"].setdefault("homogeneous_OFF_minus_A", {})[field] = subtract(y[("OFF", "OFF")], y[("A", "A")])
    return out


def complete_group(sequence, label, selected, runs):
    missing = [row["run_id"] for row in selected if row["run_id"] not in runs]
    protocols = {row["run_id"]: runs[row["run_id"]]["row"]["preparation_protocol"] for row in selected if row["run_id"] in runs}
    preparation = {"preparation_protocols_by_run": protocols,
                   "mixed_preparation_protocols": len(set(protocols.values())) > 1,
                   "preparation_scope": "Validated runs only; mixed preparation is disclosed, not excluded or re-paired."}
    if missing:
        return {"status": "PARTIAL", "sequence": sequence, "batch": label, "expected_runs": len(selected),
                "validated_runs": len(selected) - len(missing), "missing_or_invalid_run_ids": missing, **preparation}
    commons = sorted({r["common_id"] for r in selected})
    result = {"status": "COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED", "sequence": sequence,
              "batch": label, "expected_runs": len(selected), "common_ids": commons, "windows": {}, **preparation}
    for window in WINDOWS:
        members = [{"run_id": row["run_id"], "common_id": row["common_id"], "target_state": row["target_state"], "partner_state": row["partner_state"],
                    "preparation_protocol": runs[row["run_id"]]["row"]["preparation_protocol"],
                    "values": cell_values(runs[row["run_id"]], window),
                    "O_coverage_fraction": runs[row["run_id"]]["windows"][window]["target_run_mean"]["O_coverage_fraction"]} for row in selected]
        pairs = [paired_common([r for r in selected if r["common_id"] == common], runs, window) for common in commons]
        kinds = list(pairs[0]["responses"])
        responses = {kind: {field: statistics([pair["responses"][kind][field] for pair in pairs]) for field in FIELDS} for kind in kinds}
        member_summary = {}
        for cell in sorted({(r["target_state"], r["partner_state"]) for r in selected}):
            cell_runs = [r for r in members if (r["target_state"], r["partner_state"]) == cell]
            member_summary["/".join(cell)] = {field: statistics([r["values"][field] for r in cell_runs]) for field in FIELDS}
            member_summary["/".join(cell)]["O_coverage_fraction"] = statistics([r["O_coverage_fraction"] for r in cell_runs])
        result["windows"][window] = {"member_runs": members, "member_cell_summary": member_summary,
                                      "paired_common_box_responses": pairs, "paired_response_summary": responses}
    return result


def unpaired_permutation(kww, wkw):
    if kww["status"] != "COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED" or wkw["status"] != "COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED":
        return {"status": "PARTIAL", "reason": "Both prespecified sequence groups must be complete"}
    result = {"status": "COMPLETE_DESCRIPTIVE_UNPAIRED_COMPARISON_NOT_ROOT_ACCEPTED",
              "contrast": "WKW_minus_KWW", "pairing": "UNPAIRED_different_initial_boxes_and_seeds", "windows": {}}
    for window in WINDOWS:
        states = {}
        for cell in ("A/A", "OFF/OFF"):
            first = wkw["windows"][window]["member_cell_summary"][cell]
            second = kww["windows"][window]["member_cell_summary"][cell]
            states[cell] = {field: {"WKW": first[field], "KWW": second[field],
                                    "unpaired_difference_of_run_means": subtract(first[field]["mean"], second[field]["mean"])} for field in FIELDS}
        result["windows"][window] = states
    return result


def tsv(path, header, rows):
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    temporary = Path(path).with_suffix(".tsv.tmp")
    temporary.write_text(buffer.getvalue())
    temporary.replace(path)


def integrate(science, queue, output):
    science, queue, output = Path(science).resolve(), Path(queue).resolve(), Path(output).resolve()
    rows = queue_rows(queue)
    valid, coverage = {}, {}
    for row in rows:
        result, status = load_run(science, row)
        coverage[row["run_id"]] = status
        if result is not None:
            valid[row["run_id"]] = result
    groups = {}
    for sequence in ("KWW", "WKW"):
        for batch in ("A", "B", "ALL6"):
            selected = [row for row in rows if row["sequence"] == sequence and (batch == "ALL6" or row["batch"] == batch)]
            groups[sequence + "_" + batch] = complete_group(sequence, batch, selected, valid)
    permutations = {batch: unpaired_permutation(groups["KWW_" + batch], groups["WKW_" + batch]) for batch in ("A", "B", "ALL6")}
    output.mkdir(parents=True, exist_ok=True)
    result = {
        "UTC": datetime.now(timezone.utc).isoformat(), "status": "COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED" if len(valid) == 36 else "PARTIAL_AUTOMATIC_INTEGRATION",
        "expected_runs": 36, "validated_complete_runs": len(valid), "complete_groups": [name for name, group in groups.items() if group["status"] != "PARTIAL"],
        "QUEUE": {"path": str(queue), "sha256": sha(queue)}, "integrator_sha256": sha(__file__),
        "readout_coverage": coverage, "source_evidence": {rid: run["evidence"] for rid, run in valid.items()},
        "groups": groups, "unpaired_permutation_contrasts": permutations,
        "rules": {
            "target": "Only preregistered target molecule 0; whole-box companions never substitute for target values.",
            "order": "First finite per-run means; then within-common-box paired differences; then three-common-box batch means and ranges; six only when all present.",
            "interaction": "[OFF/OFF - A/OFF] - [OFF/A - A/A] on the stated additive readout scale, not a claim of chemical synergy.",
            "O": "Mean of defined frame ratios in each run. Null O and coverage retained; no silent subset mean if any prespecified common-box contrast is null.",
            "replicate": "Independent common box; neither frames, neighbours, nor four arms count as independent replicates.",
            "permutation": "WKW-KWW is an unpaired difference of run means, because sequence initial boxes and seeds differ.",
            "uncertainty": "Descriptive run values, arithmetic means, and ranges only. No new CI, P value, equilibrium rule, or sampling PASS.",
        },
        "ROOT_independent_acceptance": {"status": "NOT_PERFORMED_BY_THIS_AUTOMATIC_INTEGRATOR", "sampling_pass": False},
    }
    write_json(output / "INTEGRATION.json", result)
    member_rows, pair_rows, summary_rows = [], [], []
    # Each member occurs once here, not repeated for ALL6 output.
    for row in rows:
        if row["run_id"] not in valid:
            continue
        for window in WINDOWS:
            value = valid[row["run_id"]]["windows"][window]["target_run_mean"]
            member_rows.append([row["run_id"], row["sequence"], row["batch"], row["common_id"], row["target_state"], row["partner_state"], window,
                                valid[row["run_id"]]["row"]["preparation_protocol"],
                                *[value[field] for field in FIELDS], value["O_coverage_fraction"], value["n_frames"]])
    for group_name, group in groups.items():
        if group["status"] == "PARTIAL":
            continue
        for window, content in group["windows"].items():
            for pair in content["paired_common_box_responses"]:
                for kind, values in pair["responses"].items():
                    pair_rows.append([group_name, window, pair["common_id"], kind, *[values[field] for field in FIELDS], json.dumps(pair["member_O_coverage"], sort_keys=True),
                                      *[pair["member_preparation_protocols"].get(cell) for cell in ("A/A", "OFF/A", "A/OFF", "OFF/OFF")]])
            for kind, fields in content["paired_response_summary"].items():
                for field, stats in fields.items():
                    summary_rows.append([group_name, window, kind, field, stats["n_expected"], stats["n_defined"], stats["mean"], json.dumps(stats["range"]), json.dumps(stats["values"])])
    tsv(output / "MEMBER_RUNS.tsv", ["run_id", "sequence", "batch", "common_id", "target_state", "partner_state", "window", "preparation_protocol", *FIELDS, "O_coverage_fraction", "n_frames"], member_rows)
    tsv(output / "PAIRED_COMMON_BOX_RESPONSES.tsv", ["group", "window", "common_id", "response", *FIELDS, "member_O_coverage", "protocol_A_A", "protocol_OFF_A", "protocol_A_OFF", "protocol_OFF_OFF"], pair_rows)
    tsv(output / "PAIRED_RESPONSE_SUMMARY.tsv", ["group", "window", "response", "field", "n_expected", "n_defined", "mean", "range", "values"], summary_rows)
    write_json(output / "INTEGRATION_RECEIPT.json", {"UTC": result["UTC"], "status": result["status"], "validated_complete_runs": len(valid),
               "complete_groups": result["complete_groups"], "output_sha256": {p.name: sha(p) for p in output.iterdir() if p.name in ("INTEGRATION.json", "MEMBER_RUNS.tsv", "PAIRED_COMMON_BOX_RESPONSES.tsv", "PAIRED_RESPONSE_SUMMARY.tsv")},
               "ROOT_accepted": False, "sampling_pass": False})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--science", type=Path, default=HERE / "COLLECTED/remote/work/science")
    parser.add_argument("--queue", type=Path, default=ROOT / "package/QUEUE.json")
    parser.add_argument("--output", type=Path, default=HERE / "COLLECTED/SCIENTIFIC_INTEGRATION")
    args = parser.parse_args()
    result = integrate(args.science, args.queue, args.output)
    print(json.dumps({"status": result["status"], "validated_complete_runs": result["validated_complete_runs"], "complete_groups": result["complete_groups"]}))


if __name__ == "__main__":
    main()
