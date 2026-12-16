#!/usr/bin/env python3
"""Finite N200 single-target trajectory reading; never sampling certification.

Uses the unchanged registered adapter and frozen contact/geometry kernel.  The
low-level XTC reader does not create MDAnalysis offsets beside immutable inputs.
Scientific grid: 0.5, 1.5, ..., 599.5 ns; main and late windows are 300 frames.
Only six independently prepared common boxes are independent replicates, not
these 600 frames or the 199 neighbours. Whole-box companions remain separate.
"""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT))
import target_read as original

FIELDS = list(original.FIELDS)
WHOLE_FIELDS = FIELDS + ["O_coverage"]
ENV_FIELDS = ["volume_nm3", "peptide_mM", "Na_mM", "Cl_mM", "added_salt_pair_mM", "counterion_Na_mM"]
AVOGADRO_NM3_PER_MOLAR = .602214076
STATUS = "SINGLE_TARGET_FIXED_TERM_READOUT_NOT_GROUP_OR_SAMPLING_ACCEPTANCE"
SMOKE_STATUS = "ENGINEERING_INITIAL_FRAME_SMOKE_NOT_MD_OR_SCIENTIFIC_RESULT"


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


def utc():
    return datetime.now(timezone.utc).isoformat()


def stamp(path):
    stat = Path(path).stat()
    return (stat.st_size, stat.st_mtime_ns)


def identity(row_json, run_dir):
    row = json.loads(Path(row_json).read_text())
    require(isinstance(row, dict) and "run_id" in row, "one_QUEUE_row_required")
    require(row["N"] == 200 and row["target_id_0based"] == 0, "registered_N200_target_required")
    require(row["sequence"] == "WFD" and row["production_ns"] == 600, "registered_sequence_and_duration")
    require(row["target_state"] in ("A", "OFF") and row["partner_state"] in ("A", "OFF"), "registered_four_cell_states")
    require(row.get("preparation_protocol") == "double_steep_emstep1e-4_v1", "registered_uniform_DP_protocol")
    require(row["run_id"] == f"wfdn200__WFD__T{row['target_state']}__P{row['partner_state']}__{row['batch']}{row['replicate']}"
            and row["common_id"] == f"WFD_{row['batch']}{row['replicate']}", "run_common_metadata_identity_mismatch")
    existing = Path(run_dir) / "RUN_IDENTITY.json"
    if existing.is_file():
        saved = json.loads(existing.read_text())
        for key in ("run_id", "sequence", "N", "target_id_0based", "common_id", "batch", "replicate", "target_state", "partner_state", "seeds", "production_ns"):
            require(saved[key] == row[key], "RUN_IDENTITY_disagrees_" + key)
    return row


def molecule_counts(path, row):
    section, pairs = "", []
    for raw in Path(path).read_text().splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("["):
            section = line.strip("[] ").strip()
        elif section == "molecules":
            name, count = line.split()
            pairs.append((name, int(count)))
    counts = dict(pairs)
    require(len(counts) == len(pairs), "duplicate_molecule_type")
    require(pairs[:2] == [(row["target_type"], 1), (row["partner_type"], 199)], "target_first_topology_order")
    require(counts.get("NA") == 441 and counts.get("CL") == 241, "registered_ion_stoichiometry")
    require(set(counts) == {row["target_type"], row["partner_type"], "W", "NA", "CL"}, "unexpected_molecule_type")
    require(counts.get("W", 0) > 0, "water_missing")
    return counts


def reduce_matrix(values, fields):
    require(values.ndim == 2 and values.shape[1] == len(fields), "reduce_matrix_shape")
    result = {}
    for i, name in enumerate(fields):
        column = values[:, i]
        valid = np.isfinite(column)
        result[name] = float(column[valid].mean()) if valid.any() else None
    if "O" in fields:
        result["O_coverage_fraction"] = float(np.isfinite(values[:, fields.index("O")]).mean())
    result["n_frames"] = len(values)
    return result


def summaries(target, whole, environment, windows):
    result = {}
    for name, begin, end in windows:
        result[name] = {
            "target_run_mean": reduce_matrix(target[begin:end], FIELDS),
            "target_blocks": [reduce_matrix(target[k:min(k + 50, end)], FIELDS) for k in range(begin, end, 50)],
            "whole_box_companion_run_mean": reduce_matrix(whole[begin:end], WHOLE_FIELDS),
            "environment_run_mean": reduce_matrix(environment[begin:end], ENV_FIELDS),
        }
    return result


def save_result(out, row, counts, sources, samples, times, boxes, keys, offsets, whole_rows, status):
    target = np.asarray(samples, dtype=float)
    whole = np.asarray([[item.get(k) if item.get(k) is not None else np.nan for k in WHOLE_FIELDS] for item in whole_rows], dtype=float)
    boxes = np.asarray(boxes, dtype=float)
    volume = np.prod(boxes, axis=1)
    factor = 1000 / (AVOGADRO_NM3_PER_MOLAR * volume)
    environment = np.column_stack([volume, factor * row["N"], factor * counts["NA"], factor * counts["CL"], factor * 241, factor * 200])
    windows = [("primary", 0, 300), ("late", 300, 600)] if status == STATUS else [("engineering_smoke", 0, len(target))]
    np.savez_compressed(out / "TARGET_FRAMES.npz", values=target, fields=np.asarray(FIELDS), time_ps=np.asarray(times),
                        box_nm=boxes, residue_keys=np.asarray(keys, dtype=np.int64), residue_key_offsets=np.asarray(offsets, dtype=np.int64),
                        target_id=np.asarray(row["target_id_0based"]), n_peptides=np.asarray(row["N"]))
    np.savez_compressed(out / "WHOLE_BOX_FRAMES.npz", values=whole, fields=np.asarray(WHOLE_FIELDS), time_ps=np.asarray(times),
                        environment=environment, environment_fields=np.asarray(ENV_FIELDS))
    arrays = {name: sha(out / name) for name in ("TARGET_FRAMES.npz", "WHOLE_BOX_FRAMES.npz")}
    output = {
        "status": status, "UTC": utc(), "run_identity": row, "molecule_counts": counts,
        "source_files": sources, "arrays_sha256": arrays, "windows": summaries(target, whole, environment, windows),
        "window_indices": windows,
        "definition": "Four-cell contrasts use the preselected target_id=0; whole-box means are separate companions, not substitutes.",
        "O_definition": "For each target/frame U>0: O=I_site/U; means are means of defined frame ratios, never mean(I_site)/mean(U).",
        "site_definition": "WFD slots are W residue 1 (five SC beads) and F residue 2 (three SC beads); every original aromatic SC bead retained.",
        "angle_mean_rule": "Arithmetic angle means are descriptive only; infer periodic populations from raw per-frame angles.",
        "contact_key_rule": "Sorted unique (2*mol+aromatic_slot) endpoints; key=low*(2*N)+high; offsets delimit science frames.",
        "random_expectation": "Exact hypergeometric E[I/U] given actual n1/n2 and N-1 uniform independent partner pool; diagnostic, not subtracted.",
        "environment_note": "241 added NaCl pairs (all 241 Cl) plus 200 neutralizing Na; box-derived concentrations, not fixed nominal 147/150 mM.",
        "replicate_unit": "One independently packed common box; time frames, 199 neighbours, and paired arms are not independent replicates.",
        "not_claimed": ["equilibrium population", "AA-CG compatibility", "qualified all-bead association graph", "continuous contact lifetime", "group acceptance", "sampling PASS"],
    }
    write_json(out / "RUN_SUMMARY.json", output)
    replay = replay_arrays(out, verify_sources=True)
    require(replay["status"] == "PASS", "array_replay_failed")
    write_json(out / "ARRAY_REPLAY.json", replay)
    write_json(out / "COMPLETE.json", {"UTC": utc(), "status": status, "run_id": row["run_id"],
                                       "summary_sha256": sha(out / "RUN_SUMMARY.json"), "array_replay_sha256": sha(out / "ARRAY_REPLAY.json"),
                                       "sampling_certified": False, "group_accepted": False})
    return output


def source_records(paths):
    return {name: {"path": str(Path(path).resolve()), "sha256": sha(path), "bytes": Path(path).stat().st_size} for name, path in paths.items()}


def read_production(run_dir, row_json, out):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    run_dir, out = Path(run_dir).resolve(), Path(out).resolve()
    row = identity(row_json, run_dir)
    paths = {name: run_dir / name for name in ("md.xtc", "md.tpr", "target.itp", "topol.top")}
    paths["row_json"] = Path(row_json)
    for name in ("partners.itp", "md.mdp", "RUN_IDENTITY.json"):
        if (run_dir / name).is_file():
            paths[name] = run_dir / name
    require(all(path.is_file() for path in paths.values()), "required_native_production_input_missing")
    initial = {name: stamp(path) for name, path in paths.items()}
    counts = molecule_counts(run_dir / "topol.top", row)
    spec = original.topology(run_dir / "target.itp", row["sequence"])
    require(not out.exists(), "new_output_directory_required")
    out.mkdir(parents=True)
    samples, times, boxes, keys, offsets, whole_rows = [], [], [], [], [0], []
    started = time.monotonic()
    with XTCFile(str(paths["md.xtc"]), "r") as stream:
        expected_atoms = row["N"] * len(spec["atoms"]) + counts["W"] + counts["NA"] + counts["CL"]
        for index in range(30001):
            try:
                fr = stream.read()
            except (EOFError, StopIteration) as error:
                raise RuntimeError("incomplete_600ns_production_at_frame_" + str(index)) from error
            require(len(fr.x) == expected_atoms, "trajectory_atom_count_topology_mismatch")
            require(abs(float(fr.time) - index * 20) < .05 and int(fr.step) == index * 1000, "production_20ps_step_grid_mismatch")
            if index % 50 != 25:
                continue
            box = np.asarray(fr.box, dtype=float)
            require(np.max(np.abs(box - np.diag(np.diag(box)))) < 1e-7, "orthorhombic_frame_required")
            lengths = np.diag(box)
            value = original.frame(fr.x, lengths, spec, row["N"], row["target_id_0based"])
            samples.append(value["values"][row["target_id_0based"]]); times.append(float(fr.time)); boxes.append(lengths)
            keys.extend(value["residue_keys"].tolist()); offsets.append(len(keys)); whole_rows.append(value["whole_box"])
            if len(samples) % 50 == 0:
                write_json(out / "LIVE.json", {"UTC": utc(), "run_id": row["run_id"], "science_frames": len(samples),
                                               "total_science_frames": 600, "elapsed_seconds": time.monotonic() - started})
        try:
            stream.read()
        except (EOFError, StopIteration):
            pass
        else:
            raise RuntimeError("extra_production_frames_beyond_registered600ns")
    require(times == [500 + 1000 * k for k in range(600)], "fixed600_science_time_grid")
    require(all(stamp(path) == initial[name] for name, path in paths.items()), "source_changed_during_trajectory_read")
    sources = source_records(paths)
    sources["reader"] = {"path": str(Path(__file__).resolve()), "sha256": sha(__file__), "bytes": Path(__file__).stat().st_size}
    for name, path in (("registered_adapter", ROOT / "target_read.py"), ("frozen_math", ROOT / "package/science/frozen_math.py")):
        sources[name] = {"path": str(path), "sha256": sha(path), "bytes": path.stat().st_size}
    require(all(stamp(path) == initial[name] for name, path in paths.items()), "source_changed_during_hashing")
    return save_result(out, row, counts, sources, samples, times, boxes, keys, offsets, whole_rows, STATUS)


def independent_counts(keys, n, target):
    """Independent sparse-key decoder, not the frozen producer/reduction code."""
    first = [set() for _ in range(n)]
    second = [set() for _ in range(n)]
    edge_degree = [0] * n
    require(list(keys) == sorted(set(int(x) for x in keys)), "replay_keys_order_unique")
    for raw in keys:
        a, b = divmod(int(raw), 2 * n)
        require(0 <= a < b < 2 * n and a // 2 != b // 2, "replay_bad_residue_key")
        for source, other in ((a, b), (b, a)):
            p, slot = divmod(source, 2)
            (first if slot == 0 else second)[p].add(other // 2)
            edge_degree[p] += 1
    rows = []
    for i in range(n):
        shared = len(first[i].intersection(second[i]))
        union = len(first[i].union(second[i]))
        rows.append([len(first[i]), len(second[i]), shared, union, edge_degree[i], shared / union if union else np.nan,
                     len(first[i].difference(second[i])), len(second[i].difference(first[i]))])
    return np.asarray(rows, dtype=float), sorted(first[target]), sorted(second[target])


def replay_arrays(out, verify_sources=True):
    out = Path(out)
    summary = json.loads((out / "RUN_SUMMARY.json").read_text())
    for name, expected in summary["arrays_sha256"].items():
        require(sha(out / name) == expected, "array_SHA_mismatch_" + name)
    if verify_sources:
        for name, source in summary["source_files"].items():
            require(sha(source["path"]) == source["sha256"], "source_SHA_mismatch_" + name)
    with np.load(out / "TARGET_FRAMES.npz", allow_pickle=False) as data:
        target, fields, times, boxes = data["values"], data["fields"].tolist(), data["time_ps"], data["box_nm"]
        keys, offsets = data["residue_keys"], data["residue_key_offsets"]
        n, target_id = int(data["n_peptides"]), int(data["target_id"])
    with np.load(out / "WHOLE_BOX_FRAMES.npz", allow_pickle=False) as data:
        whole, whole_fields, environment = data["values"], data["fields"].tolist(), data["environment"]
        require(np.array_equal(data["time_ps"], times), "companion_time_mismatch")
        require(data["environment_fields"].tolist() == ENV_FIELDS, "environment_field_mismatch")
    require(fields == FIELDS and whole_fields == WHOLE_FIELDS, "array_field_mismatch")
    require(target.shape == (len(times), len(FIELDS)) and whole.shape == (len(times), len(WHOLE_FIELDS)), "array_shape_mismatch")
    require(len(offsets) == len(times) + 1 and offsets[0] == 0 and offsets[-1] == len(keys) and np.all(np.diff(offsets) >= 0), "bad_sparse_offsets")
    if summary["status"] == STATUS:
        require(np.array_equal(times, np.arange(500, 600000, 1000)), "replay_science_time_grid")
    for frame_number in range(len(times)):
        counts, _, _ = independent_counts(keys[offsets[frame_number]:offsets[frame_number + 1]], n, target_id)
        require(np.allclose(target[frame_number, 4:12], counts[target_id], rtol=0, atol=0, equal_nan=True), "target_counts_replay_mismatch")
        for j, name in enumerate(FIELDS[4:12], 4):
            column = counts[:, j - 4]
            finite = np.isfinite(column)
            expected = column[finite].mean() if finite.any() else np.nan
            require(np.isclose(whole[frame_number, WHOLE_FIELDS.index(name)], expected, rtol=0, atol=1e-12, equal_nan=True), "whole_counts_replay_" + name)
        require(whole[frame_number, -1] == float(np.mean(counts[:, 3] > 0)), "whole_O_coverage_replay")
    volume = np.prod(boxes, axis=1)
    factor = 1000 / (AVOGADRO_NM3_PER_MOLAR * volume)
    expected_environment = np.column_stack([volume, n * factor, 441 * factor, 241 * factor, 241 * factor, 200 * factor])
    require(np.allclose(environment, expected_environment, rtol=0, atol=1e-10), "environment_replay_mismatch")
    # Independently recompute window means rather than invoke producer reduction.
    for name, begin, end in summary["window_indices"]:
        for label, matrix, names in (("target_run_mean", target, FIELDS), ("whole_box_companion_run_mean", whole, WHOLE_FIELDS), ("environment_run_mean", environment, ENV_FIELDS)):
            for j, field in enumerate(names):
                column = matrix[begin:end, j]
                finite = column[np.isfinite(column)]
                got = summary["windows"][name][label][field]
                require((not len(finite) and got is None) or (len(finite) and abs(got - float(np.mean(finite))) < 1e-12), "window_mean_replay_" + name + "_" + field)
        valid = np.isfinite(target[begin:end, 9])
        require(summary["windows"][name]["target_run_mean"]["O_coverage_fraction"] == float(valid.mean()), "target_O_coverage_replay")
        blocks = summary["windows"][name]["target_blocks"]
        require(len(blocks) == len(range(begin, end, 50)), "block_number_replay")
        for block_number, k in enumerate(range(begin, end, 50)):
            block = target[k:min(k + 50, end)]
            for j, field in enumerate(FIELDS):
                finite = block[:, j][np.isfinite(block[:, j])]
                got = blocks[block_number][field]
                require((not len(finite) and got is None) or (len(finite) and abs(got - float(np.mean(finite))) < 1e-12), "block_mean_replay_" + field)
            require(blocks[block_number]["O_coverage_fraction"] == float(np.isfinite(block[:, 9]).mean()), "block_O_coverage_replay")
    return {"UTC": utc(), "status": "PASS", "run_id": summary["run_identity"]["run_id"], "science_frames": len(times),
            "source_SHA_checked": bool(verify_sources), "target_count_and_O_arrays_replayed": True,
            "whole_box_count_arrays_replayed_separately": True, "window_means_replayed": True,
            "geometry_coordinate_independence_claimed": False, "sampling_certified": False}


def smoke_gro(run_dir, row_json, gro, out):
    """One real unbalanced initial frame through output/replay; no MD implied."""
    run_dir, out = Path(run_dir), Path(out)
    row = identity(row_json, run_dir)
    counts = molecule_counts(run_dir / "topol.top", row)
    xyz, box = original.read_gro(gro)
    spec = original.topology(run_dir / "target.itp", row["sequence"])
    result = original.frame(xyz, box, spec, row["N"], row["target_id_0based"])
    require(not out.exists(), "new_output_directory_required")
    out.mkdir(parents=True)
    sources = source_records({"initial_gro": gro, "row_json": row_json, "target.itp": run_dir / "target.itp", "topol.top": run_dir / "topol.top"})
    return save_result(out, row, counts, sources, [result["values"][row["target_id_0based"]]], [0.], [box],
                       result["residue_keys"].tolist(), [0, len(result["residue_keys"])], [result["whole_box"]], SMOKE_STATUS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument("--row-json", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--smoke-gro", type=Path, help="Engineering only: one real initial GRO, never scientific acceptance")
    args = parser.parse_args()
    if args.replay:
        print(json.dumps(replay_arrays(args.replay), ensure_ascii=False))
    else:
        require(all((args.run_dir, args.row_json, args.output)), "run_dir_row_json_output_required")
        operation = smoke_gro if args.smoke_gro else read_production
        positional = [args.run_dir, args.row_json] + ([args.smoke_gro] if args.smoke_gro else []) + [args.output]
        print(operation(*positional)["status"])


if __name__ == "__main__":
    main()
