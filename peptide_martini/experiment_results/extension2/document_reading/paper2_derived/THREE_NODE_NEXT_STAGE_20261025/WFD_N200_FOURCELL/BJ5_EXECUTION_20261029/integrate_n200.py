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
DEFAULT_PREPARATION_PROTOCOL = "double_steep_emstep1e-4_v1"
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
    require(len(rows) == 24 and len({r["run_id"] for r in rows}) == 24, "fixed_QUEUE24_required")
    require(all(r["N"] == 200 and r["target_id_0based"] == 0 and r["production_ns"] == 600 for r in rows), "registered_N_target_duration")
    for sequence, expected_states in (("WFD", {("A", "A"), ("OFF", "A"), ("A", "OFF"), ("OFF", "OFF")}),):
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
        require(actual.get("preparation_protocol") == DEFAULT_PREPARATION_PROTOCOL, "uniform_DP_preparation_protocol_required")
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
    for sequence in ("WFD",):
        for batch in ("A", "B", "ALL6"):
            selected = [row for row in rows if row["sequence"] == sequence and (batch == "ALL6" or row["batch"] == batch)]
            groups[sequence + "_" + batch] = complete_group(sequence, batch, selected, valid)
    output.mkdir(parents=True, exist_ok=True)
    result = {
        "UTC": datetime.now(timezone.utc).isoformat(), "status": "COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED" if len(valid) == 24 else "PARTIAL_AUTOMATIC_INTEGRATION",
        "expected_runs": 24, "validated_complete_runs": len(valid), "complete_groups": [name for name, group in groups.items() if group["status"] != "PARTIAL"],
        "QUEUE": {"path": str(queue), "sha256": sha(queue)}, "integrator_sha256": sha(__file__),
        "readout_coverage": coverage, "source_evidence": {rid: run["evidence"] for rid, run in valid.items()},
        "groups": groups, "permutation_reference": "No WDF N200 arm is registered; no sequence-permutation contrast.",
        "rules": {
            "target": "Only preregistered target molecule 0; whole-box companions never substitute for target values.",
            "order": "First finite per-run means; then within-common-box paired differences; then three-common-box batch means and ranges; six only when all present.",
            "interaction": "[OFF/OFF - A/OFF] - [OFF/A - A/A] on the stated additive readout scale, not a claim of chemical synergy.",
            "O": "Mean of defined frame ratios in each run. Null O and coverage retained; no silent subset mean if any prespecified common-box contrast is null.",
            "replicate": "Independent common box; neither frames, neighbours, nor four arms count as independent replicates.",
            "uncertainty": "Descriptive run values, arithmetic means, and ranges only. No new CI, P value, equilibrium rule, or sampling PASS.",
        },
        "ROOT_independent_acceptance": {"status": "NOT_PERFORMED_BY_THIS_AUTOMATIC_INTEGRATOR", "sampling_pass": False},
    }
    result["identity_event_integration"] = integrate_events(science, rows, valid, output)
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
               "complete_groups": result["complete_groups"], "validated_event_runs": result["identity_event_integration"]["validated_event_runs"],
               "output_sha256": {p.name: sha(p) for p in output.iterdir() if p.name in ("INTEGRATION.json", "MEMBER_RUNS.tsv", "PAIRED_COMMON_BOX_RESPONSES.tsv", "PAIRED_RESPONSE_SUMMARY.tsv", "IDENTITY_MEMBER_COVERAGE.tsv", "IDENTITY_PAIRED_COMMON_RESPONSES.tsv", "IDENTITY_PAIRED_RESPONSE_SUMMARY.tsv")},
               "ROOT_accepted": False, "sampling_pass": False})
    return result



EVENT_FIELDS = ("old", "new_total", "retained", "gained", "lost", "R", "LENS", "J")
EVENT_LAGS = ("tau1000ps", "tau10000ps")
EVENT_ROLES = ("site1", "site2", "union")


def load_events(science, row):
    """Read saved JSON/NPZ hashes only, never XTC or new contact statistics."""
    source = Path(science)/row["run_id"]
    path = source/"IDENTITY/RUN_EVENTS.json"
    if not path.is_file():
        return None, {"status": "INCOMPLETE", "missing": "IDENTITY/RUN_EVENTS.json"}
    try:
        event = read_json(path)
        require(event["status"] == "COMPUTED_CANDIDATE_NOT_ROOT_ACCEPTED"
                and event["checked_frames"] == 600 and event["lags_ps"] == [1000, 10000], "event_fixed_grid_status")
        require(event["event_fields"] == list(EVENT_FIELDS), "event_fields_changed")
        for key in ("run_id", "N", "sequence", "common_id", "batch", "replicate", "target_state", "partner_state", "target_id_0based", "seeds", "production_ns", "preparation_protocol"):
            require(event["run_identity"][key] == row[key], "event_row_identity_"+key)
        require(event["consumer_sha256"] == sha(HERE/"target_identity.py"), "event_consumer_SHA_changed")
        require(event["reading_note_sha256"] == sha(HERE/"READING_NOTE.md"), "event_reading_note_SHA_changed")
        require(event["target_events_sha256"] == sha(source/"IDENTITY/TARGET_EVENTS.npz"), "event_array_SHA_changed")
        for name in ("RUN_SUMMARY.json", "COMPLETE.json", "TARGET_FRAMES.npz"):
            require(event["source_files_sha256"][name] == sha(source/name), "event_source_SHA_changed_"+name)
        for lag in EVENT_LAGS:
            expected = 299 if lag == "tau1000ps" else 290
            for role in EVENT_ROLES:
                for window in WINDOWS:
                    entry = event["window_lag_reports"][lag][role][window]
                    require(entry["time_pairs"] == expected and entry["missing_expected_new_endpoints"] == 0, "event_pair_grid_incomplete")
                    for metric in EVENT_FIELDS:
                        item = entry["metrics"][metric]
                        value, defined = item["equal_time_pair_mean"], item["defined_time_pairs"]
                        require(item["all_time_pairs"] == expected and item["all_target_pairs"] == expected
                                and item["defined_target_pairs"] == defined and 0 <= defined <= expected, "event_coverage_invalid")
                        require((value is None) == (defined == 0), "event_null_coverage_mismatch")
                        require(value is None or (isinstance(value, (int, float)) and math.isfinite(value)), "event_nonfinite_mean")
                        if metric not in ("R", "LENS", "J"):
                            require(defined == expected, "event_count_pairs_cannot_be_undefined")
        return event, {"status": "COMPLETE_VALIDATED_NOT_ROOT_ACCEPTED",
                       "RUN_EVENTS_sha256": sha(path), "TARGET_EVENTS_sha256": event["target_events_sha256"]}
    except (KeyError, ValueError, RuntimeError, OSError) as error:
        return None, {"status": "INVALID_OR_COLLECTION_IN_PROGRESS", "reason": str(error)}


def five_responses(values):
    target_a = subtract(values["OFF/A"], values["A/A"])
    target_off = subtract(values["OFF/OFF"], values["A/OFF"])
    return dict(zip(KINDS, (target_a, target_off, subtract(values["A/OFF"], values["A/A"]),
                           subtract(values["OFF/OFF"], values["OFF/A"]), subtract(target_off, target_a))))


def integrate_events(science, rows, static_valid, output):
    valid, coverage, member_rows, pair_rows, summary_rows = {}, {}, [], [], []
    for row in rows:
        if row["run_id"] not in static_valid:
            coverage[row["run_id"]] = {"status": "STATIC_READOUT_NOT_VALIDATED"}
            continue
        event, status = load_events(science, row)
        coverage[row["run_id"]] = status
        if event is not None:
            valid[row["run_id"]] = event
    for row in rows:
        if row["run_id"] not in valid:
            continue
        for window in WINDOWS:
            for lag in EVENT_LAGS:
                for role in EVENT_ROLES:
                    entry = valid[row["run_id"]]["window_lag_reports"][lag][role][window]
                    for metric in EVENT_FIELDS:
                        item = entry["metrics"][metric]
                        member_rows.append([row["run_id"], row["common_id"], row["batch"], row["target_state"], row["partner_state"],
                                            window, lag, role, metric, item["equal_time_pair_mean"],
                                            item["defined_time_pairs"], item["all_time_pairs"],
                                            item["defined_time_pairs"]/item["all_time_pairs"]])
    groups = {}
    for batch in ("A", "B", "ALL6"):
        selected = [r for r in rows if batch == "ALL6" or r["batch"] == batch]
        commons = sorted({r["common_id"] for r in selected})
        complete_commons = [c for c in commons if all(r["run_id"] in valid for r in selected if r["common_id"] == c)]
        missing = [r["run_id"] for r in selected if r["run_id"] not in valid]
        group_name = "WFD_"+batch
        group = {"status": "PARTIAL" if missing else "COMPLETE_PAIRED_EVENT_INTEGRATION_NOT_ROOT_ACCEPTED",
                 "expected_common_boxes": len(commons), "complete_common_ids": complete_commons,
                 "missing_or_invalid_run_ids": missing, "comparisons": {}}
        for window in WINDOWS:
            for lag in EVENT_LAGS:
                for role in EVENT_ROLES:
                    pairs = []
                    for common in complete_commons:
                        members = [r for r in selected if r["common_id"] == common]
                        cells = {r["target_state"]+"/"+r["partner_state"]: r for r in members}
                        entries = {cell: valid[r["run_id"]]["window_lag_reports"][lag][role][window] for cell, r in cells.items()}
                        responses, corner_coverage = {}, {}
                        for metric in EVENT_FIELDS:
                            corner_coverage[metric] = {cell: {"defined_time_pairs": e["metrics"][metric]["defined_time_pairs"],
                                                             "all_time_pairs": e["metrics"][metric]["all_time_pairs"]}
                                                       for cell, e in entries.items()}
                            y = {cell: e["metrics"][metric]["equal_time_pair_mean"] for cell, e in entries.items()}
                            for kind, value in five_responses(y).items():
                                responses.setdefault(kind, {})[metric] = value
                                pair_rows.append([group_name, common, window, lag, role, metric, kind, value,
                                                  json.dumps(corner_coverage[metric], sort_keys=True)])
                        pairs.append({"common_id": common, "member_run_ids": {cell: r["run_id"] for cell, r in cells.items()},
                                      "corner_coverage": corner_coverage, "responses": responses})
                    summary = {}
                    if not missing:
                        summary = {kind: {metric: statistics([p["responses"][kind][metric] for p in pairs])
                                          for metric in EVENT_FIELDS} for kind in KINDS}
                        for kind, metrics in summary.items():
                            for metric, item in metrics.items():
                                summary_rows.append([group_name, window, lag, role, metric, kind, item["n_expected"], item["n_defined"],
                                                     item["mean"], json.dumps(item["range"]), json.dumps(item["values"])])
                    group["comparisons"][window+"/"+lag+"/"+role] = {
                        "paired_common_box_responses": pairs, "paired_response_summary": summary,
                        "summary_withheld_until_prespecified_group_complete": bool(missing)}
        groups[group_name] = group
    tsv(output/"IDENTITY_MEMBER_COVERAGE.tsv", ["run_id", "common_id", "batch", "target_state", "partner_state", "window", "lag", "role", "metric",
                                              "mean_over_defined_time_pairs", "defined_time_pairs", "all_time_pairs", "coverage_fraction"], member_rows)
    tsv(output/"IDENTITY_PAIRED_COMMON_RESPONSES.tsv", ["group", "common_id", "window", "lag", "role", "metric", "response", "value", "four_corner_coverage"], pair_rows)
    tsv(output/"IDENTITY_PAIRED_RESPONSE_SUMMARY.tsv", ["group", "window", "lag", "role", "metric", "response", "n_expected_boxes", "n_defined_boxes",
                                                      "mean", "range", "values"], summary_rows)
    return {"status": "COMPLETE_AUTOMATIC_EVENT_INTEGRATION_NOT_ROOT_ACCEPTED" if len(valid) == 24 else "PARTIAL_EVENT_INTEGRATION",
            "validated_event_runs": len(valid), "expected_event_runs": 24, "coverage": coverage, "groups": groups,
            "rule": "Stored per-run event means -> same-common-ID four-corner OFF-minus-A contrasts -> equal independent-box means; no frame/neighbour replication.",
            "missing": "Null ratio means and four-corner defined-pair coverage retained; no silent subset mean.",
            "scope": "site1/site2/union, primary/late, 1ns/10ns; endpoint retention/turnover, not continuous residence.",
            "no_new_trajectory_read": True, "production_admission_gate": False}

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
