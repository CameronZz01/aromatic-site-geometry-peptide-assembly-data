#!/usr/bin/env python3
"""Reduce 114 immutable morphology-mark shards into Gate 1 inputs.

The reducer is intentionally downstream-only.  It never reads XTC, rebuilds
an association graph, changes a morphology mark, or writes the canonical task
matrix.  Its production path:

1. verifies exactly 114 committed mark shards, 35,632 unique frames, the
   frozen morphology-contract SHA, and every advertised artifact digest;
2. streams component marks shard by shard and joins only the frame-selected
   largest component to all four frozen representations;
3. derives 50 ns block medians, medians of eligible block medians per run, and
   sequence summaries requiring at least two replicate trajectories;
4. evaluates the pre-registered mass-weighted versus equal-centroid direction
   sensitivity on their *common* sequence/run support;
5. passes that Boolean and the existing topology/first-passage tables to the
   pure :mod:`gate1_analysis` statistical core; and
6. commits Parquet/JSON outputs transactionally, refusing overwrite.

Frames are descriptive measurement rows.  Statistical replication remains
block -> run and exchangeable initialization replicate -> sequence.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import gate1_analysis as G


SCHEMA = "panel114-marks-reduced-v0.1"
EXPECTED_CONTRACT_SHA256 = (
    "14d64b5c09683870a258b6a75f6210723c1c662c49e94f09bf4c58a8e3b924b7"
)
EXPECTED_RAW_REDUCED_DIGEST = (
    "dff855e39ce34034b952b7ddffb550ee647c0c27a8d7fc93c5bb501669af8e99"
)
EXPECTED_RAW_PLAN_ID = (
    "805b68e7d8599dd13672edcd06180f3fb00ce3cf9eb2d25f7a4148d35ae02b30"
)
EXPECTED_RUNS = 114
EXPECTED_FRAMES = 35_632
EXPECTED_REPRESENTATIONS = (
    "molecular_center_topology_mass_weighted",
    "molecular_center_equal_bead_centroid",
    "backbone_bead_cloud",
    "all_bead_cloud",
)
PRIMARY_REPRESENTATION = EXPECTED_REPRESENTATIONS[0]
CENTROID_REPRESENTATION = EXPECTED_REPRESENTATIONS[1]
MARK_METRICS = (
    "relative_shape_anisotropy_kappa2",
    "relative_asphericity",
    "relative_acylindricity",
    "central_occupancy_3d_raw",
    "central_occupancy_perp_raw",
    "rg2_nm2",
    "asphericity_raw_nm2",
    "acylindricity_raw_nm2",
)
KAPPA2_METRIC = "relative_shape_anisotropy_kappa2"
METRIC_LEVEL_NULLABLE_WHEN_SHAPE_COMPUTABLE = frozenset(
    {"central_occupancy_3d_raw", "central_occupancy_perp_raw"}
)
PRIMARY_DWELL_PS = 5_000
SENSITIVITY_DWELL_PS = 10_000
BLOCK_WIDTH_PS = 50_000
FRAMES_PER_BLOCK = 50
MIN_ELIGIBLE_BLOCKS = 3
MIN_ELIGIBLE_REPLICATES = 2
DIRECTION_THRESHOLD = 0.80
PRODUCTION_N_BOOTSTRAP = 2_000
PRODUCTION_RANDOM_SEED = 20_260_726


class Panel114MarksReduceError(RuntimeError):
    """Marks-shard, reduction, or transactional contract violation."""


def _canonical_bytes(value: Any) -> bytes:
    return (
        json.dumps(
            _native(value),
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


def _native(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {str(key): _native(child) for key, child in value.items()}
    if isinstance(value, (list, tuple)):
        return [_native(child) for child in value]
    if isinstance(value, np.ndarray):
        return [_native(child) for child in value.tolist()]
    if isinstance(value, np.generic):
        return value.item()
    return value


def _canonical_digest(value: Any) -> str:
    payload = json.dumps(
        _native(value),
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _sha256_file(path: os.PathLike[str] | str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _is_hex64(value: Any) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdef" for character in value)
    )


def _load_json(path: os.PathLike[str] | str) -> dict[str, Any]:
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise Panel114MarksReduceError(f"json_unreadable:{path}") from exc
    if not isinstance(value, dict):
        raise Panel114MarksReduceError(f"json_not_object:{path}")
    return value


def _require_columns(table: pa.Table, required: Iterable[str], name: str) -> None:
    missing = sorted(set(required) - set(table.schema.names))
    if missing:
        raise Panel114MarksReduceError(
            f"{name}_missing_columns:{','.join(missing)}"
        )


def _read_parquet(path: os.PathLike[str] | str) -> pa.Table:
    try:
        return pq.read_table(path)
    except Exception as exc:
        raise Panel114MarksReduceError(f"parquet_unreadable:{path}") from exc


def _strict_int(value: Any, *, field: str) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, np.integer)
    ):
        raise Panel114MarksReduceError(f"{field}_not_strict_integer")
    return int(value)


def _finite_or_none(value: Any, *, field: str) -> float | None:
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        raise Panel114MarksReduceError(f"{field}_not_numeric")
    out = float(value)
    if not math.isfinite(out):
        raise Panel114MarksReduceError(f"{field}_not_finite")
    return out


def _artifact_digest_map(record: Mapping[str, Any]) -> dict[str, str]:
    """Normalize either frozen ``files`` or ``artifact_inventory`` evidence."""

    files = record.get("files")
    if isinstance(files, Mapping):
        out = {str(name): str(digest) for name, digest in files.items()}
    else:
        inventory = record.get("artifact_inventory")
        if not isinstance(inventory, list):
            raise Panel114MarksReduceError("marks_PASS_missing_artifact_digests")
        out = {}
        for item in inventory:
            if not isinstance(item, Mapping):
                raise Panel114MarksReduceError(
                    "marks_PASS_artifact_inventory_malformed"
                )
            name = item.get("name")
            digest = item.get("sha256")
            if not isinstance(name, str) or name in out:
                raise Panel114MarksReduceError(
                    "marks_PASS_artifact_inventory_duplicate"
                )
            out[name] = str(digest)
    if any(not _is_hex64(digest) for digest in out.values()):
        raise Panel114MarksReduceError("marks_PASS_artifact_digest_invalid")
    return out


def _find_mark_shards(root: Path) -> list[Path]:
    if not root.is_dir():
        raise Panel114MarksReduceError(f"marks_root_missing:{root}")
    shards = sorted(
        path
        for path in root.iterdir()
        if path.is_dir() and (path / "PASS.json").is_file()
    )
    if len(shards) != EXPECTED_RUNS:
        raise Panel114MarksReduceError(
            f"marks_shard_count:{len(shards)}!={EXPECTED_RUNS}"
        )
    if len({path.name for path in shards}) != EXPECTED_RUNS:
        raise Panel114MarksReduceError("marks_shard_directory_names_not_unique")
    return shards


def _verify_marks_shard_pass(
    directory: Path,
    *,
    contract_sha256: str,
) -> tuple[dict[str, Any], Path, Path]:
    record = _load_json(directory / "PASS.json")
    if (
        record.get("schema") != "panel114-component-marks-v0.1"
        or record.get("status") != "PASS"
        or record.get("passed") is not True
        or record.get("contract_sha256") != contract_sha256
        or record.get("run_shard_name") != directory.name
        or record.get("primary_representation") != PRIMARY_REPRESENTATION
        or record.get("source_plan_id") != EXPECTED_RAW_PLAN_ID
    ):
        raise Panel114MarksReduceError(
            f"marks_shard_PASS_identity_invalid:{directory.name}"
        )
    n_frames = _strict_int(record.get("n_frames"), field="PASS.n_frames")
    n_components = _strict_int(
        record.get("n_component_rows"),
        field="PASS.n_component_rows",
    )
    n_component_mark_rows = _strict_int(
        record.get("n_component_mark_rows"),
        field="PASS.n_component_mark_rows",
    )
    if n_frames not in {302, 603} or n_components <= 0:
        raise Panel114MarksReduceError(
            f"marks_shard_PASS_counts_invalid:{directory.name}"
        )
    digests = _artifact_digest_map(record)
    inventory = record.get("artifact_inventory")
    if (
        not isinstance(inventory, list)
        or record.get("artifact_digest") != _canonical_digest(inventory)
    ):
        raise Panel114MarksReduceError(
            f"marks_shard_artifact_digest_invalid:{directory.name}"
        )
    manifest_path = directory / "manifest.json"
    if (
        not manifest_path.is_file()
        or not _is_hex64(record.get("manifest_sha256"))
        or _sha256_file(manifest_path) != record["manifest_sha256"]
    ):
        raise Panel114MarksReduceError(
            f"marks_shard_manifest_drift:{directory.name}"
        )
    manifest = _load_json(manifest_path)
    if (
        any(record.get(key) != value for key, value in manifest.items())
        or record.get("result_digest") != _canonical_digest(manifest)
    ):
        raise Panel114MarksReduceError(
            f"marks_shard_PASS_manifest_mismatch:{directory.name}"
        )
    required = {
        "component_marks.parquet",
        "frame_mark_eligibility.parquet",
    }
    if not required.issubset(digests):
        raise Panel114MarksReduceError(
            f"marks_shard_required_files_missing:{directory.name}"
        )
    for name, expected in sorted(digests.items()):
        path = directory / name
        if not path.is_file() or _sha256_file(path) != expected:
            raise Panel114MarksReduceError(
                f"marks_shard_artifact_drift:{directory.name}:{name}"
            )
    component_path = directory / "component_marks.parquet"
    frame_path = directory / "frame_mark_eligibility.parquet"
    if (
        n_component_mark_rows != n_components * len(EXPECTED_REPRESENTATIONS)
        or pq.ParquetFile(component_path).metadata.num_rows
        != n_component_mark_rows
        or pq.ParquetFile(frame_path).metadata.num_rows != n_frames
    ):
        raise Panel114MarksReduceError(
            f"marks_shard_parquet_count_mismatch:{directory.name}"
        )
    return record, component_path, frame_path


def _normalize_selected_row(
    frame: Mapping[str, Any],
    component: Mapping[str, Any],
) -> dict[str, Any]:
    for field in (
        "run",
        "sequence",
        "replicate",
        "frame_idx",
        "planned_time_ps",
        "layer",
        "is_qc",
        "system_topology_state_raw",
        "persistent_F_5ns",
        "persistent_F_10ns",
        "selected_largest_finite_cluster_id",
        "primary_support_frame",
        "primary_mark_eligible",
    ):
        if field not in frame:
            raise Panel114MarksReduceError(
                f"frame_eligibility_missing_field:{field}"
            )
    for field in (
        "run",
        "frame_idx",
        "cluster_id",
        "is_selected_largest_finite",
        "is_finite",
        "representation",
        "measurement_computable",
        "measurement_analysis_eligible",
        "measurement_reason_code",
        "primary_support_frame",
        "gate1_frame_eligible",
    ):
        if field not in component:
            raise Panel114MarksReduceError(
                f"component_marks_missing_field:{field}"
            )
    if (
        str(component["run"]) != str(frame["run"])
        or _strict_int(component["frame_idx"], field="component.frame_idx")
        != _strict_int(frame["frame_idx"], field="frame.frame_idx")
        or _strict_int(component["cluster_id"], field="component.cluster_id")
        != _strict_int(
            frame["selected_largest_finite_cluster_id"],
            field="frame.selected_largest_finite_cluster_id",
        )
        or bool(component["is_selected_largest_finite"]) is not True
        or bool(component["is_finite"]) is not True
    ):
        raise Panel114MarksReduceError("selected_component_join_identity_mismatch")
    representation = str(component["representation"])
    if representation not in EXPECTED_REPRESENTATIONS:
        raise Panel114MarksReduceError(
            f"unexpected_representation:{representation}"
        )
    measurement_computable = bool(component["measurement_computable"])
    measurement_analysis_eligible = bool(
        component["measurement_analysis_eligible"]
    )
    if measurement_analysis_eligible and not measurement_computable:
        raise Panel114MarksReduceError(
            "measurement_analysis_eligible_without_computable_mark"
        )
    if bool(component["primary_support_frame"]) != bool(
        frame["primary_support_frame"]
    ):
        raise Panel114MarksReduceError("primary_support_frame_join_mismatch")
    component_gate1 = bool(component["gate1_frame_eligible"])
    if (
        representation == PRIMARY_REPRESENTATION
        and component_gate1 != bool(frame["primary_mark_eligible"])
    ):
        raise Panel114MarksReduceError("gate1_frame_eligibility_join_mismatch")
    values: dict[str, float | None] = {}
    for metric in MARK_METRICS:
        if metric not in component:
            raise Panel114MarksReduceError(
                f"component_marks_missing_metric:{metric}"
            )
        value = _finite_or_none(component[metric], field=metric)
        if (
            measurement_computable
            and value is None
            and metric not in METRIC_LEVEL_NULLABLE_WHEN_SHAPE_COMPUTABLE
        ):
            raise Panel114MarksReduceError(
                f"computable_component_missing_metric:{metric}"
            )
        if not measurement_computable and value is not None:
            raise Panel114MarksReduceError(
                f"noncomputable_component_carries_metric:{metric}"
            )
        values[metric] = value
    return {
        "run": str(frame["run"]),
        "sequence": str(frame["sequence"]),
        "replicate": str(frame["replicate"]),
        "frame_index": _strict_int(frame["frame_idx"], field="frame_idx"),
        "planned_time_ps": _strict_int(
            frame["planned_time_ps"], field="planned_time_ps"
        ),
        "layer": str(frame["layer"]),
        "is_qc": bool(frame["is_qc"]),
        "system_topology_state_raw": str(
            frame["system_topology_state_raw"]
        ),
        "persistent_F_5ns": bool(frame["persistent_F_5ns"]),
        "persistent_F_10ns": bool(frame["persistent_F_10ns"]),
        "largest_cluster_id": _strict_int(
            frame["selected_largest_finite_cluster_id"],
            field="selected_largest_finite_cluster_id",
        ),
        "largest_component_is_finite": True,
        "representation": representation,
        "measurement_computable": measurement_computable,
        "measurement_analysis_eligible": measurement_analysis_eligible,
        "computable": measurement_analysis_eligible,
        "reason_code": (
            str(component.get("measurement_reason_code") or "")
            if not measurement_computable
            else (
                ""
                if measurement_analysis_eligible
                else "fewer_than_4_molecules"
            )
        ),
        "primary_support_frame": bool(frame["primary_support_frame"]),
        "gate1_frame_eligible": component_gate1,
        "n_molecules": _strict_int(
            component.get("n_molecules"), field="n_molecules"
        ),
        **values,
    }


def _stream_selected_shard(
    component_path: Path,
    frame_path: Path,
) -> tuple[list[dict[str, Any]], str]:
    frame_table = _read_parquet(frame_path)
    _require_columns(
        frame_table,
        (
            "run",
            "sequence",
            "replicate",
            "frame_idx",
            "planned_time_ps",
            "layer",
            "is_qc",
            "system_topology_state_raw",
            "persistent_F_5ns",
            "persistent_F_10ns",
            "selected_largest_finite_cluster_id",
            "primary_support_frame",
            "primary_mark_eligible",
        ),
        "frame_mark_eligibility",
    )
    frame_map: dict[tuple[str, int], dict[str, Any]] = {}
    for raw in frame_table.to_pylist():
        row = dict(raw)
        key = (str(row["run"]), _strict_int(row["frame_idx"], field="frame_idx"))
        if key in frame_map:
            raise Panel114MarksReduceError(
                f"frame_eligibility_duplicate_key:{key}"
            )
        frame_map[key] = row
    runs = {key[0] for key in frame_map}
    if len(runs) != 1:
        raise Panel114MarksReduceError("marks_shard_frame_run_not_unique")
    selected: dict[tuple[str, int, str], dict[str, Any]] = {}
    parquet = pq.ParquetFile(component_path)
    for batch in parquet.iter_batches(batch_size=16_384):
        for raw in pa.Table.from_batches([batch]).to_pylist():
            if not bool(raw.get("is_selected_largest_finite")):
                continue
            key = (
                str(raw.get("run")),
                _strict_int(raw.get("frame_idx"), field="component.frame_idx"),
            )
            frame = frame_map.get(key)
            if frame is None:
                raise Panel114MarksReduceError(
                    f"selected_component_without_frame:{key}"
                )
            selected_cluster = frame["selected_largest_finite_cluster_id"]
            if selected_cluster is None:
                raise Panel114MarksReduceError(
                    f"selected_component_row_but_frame_has_none:{key}"
                )
            if _strict_int(
                raw.get("cluster_id"), field="component.cluster_id"
            ) != _strict_int(
                selected_cluster, field="selected_largest_finite_cluster_id"
            ):
                continue
            row = _normalize_selected_row(frame, raw)
            selected_key = (key[0], key[1], row["representation"])
            if selected_key in selected:
                raise Panel114MarksReduceError(
                    f"selected_component_representation_duplicate:{selected_key}"
                )
            selected[selected_key] = row
    for key in frame_map:
        frame = frame_map[key]
        representations = {
            selected_key[2]
            for selected_key in selected
            if selected_key[:2] == key
        }
        selected_cluster = frame["selected_largest_finite_cluster_id"]
        if selected_cluster is None:
            if representations:
                raise Panel114MarksReduceError(
                    f"no_finite_component_has_selected_rows:{key}"
                )
            for representation in EXPECTED_REPRESENTATIONS:
                selected[(key[0], key[1], representation)] = {
                    "run": str(frame["run"]),
                    "sequence": str(frame["sequence"]),
                    "replicate": str(frame["replicate"]),
                    "frame_index": _strict_int(
                        frame["frame_idx"], field="frame_idx"
                    ),
                    "planned_time_ps": _strict_int(
                        frame["planned_time_ps"], field="planned_time_ps"
                    ),
                    "layer": str(frame["layer"]),
                    "is_qc": bool(frame["is_qc"]),
                    "system_topology_state_raw": str(
                        frame["system_topology_state_raw"]
                    ),
                    "persistent_F_5ns": bool(frame["persistent_F_5ns"]),
                    "persistent_F_10ns": bool(frame["persistent_F_10ns"]),
                    "largest_cluster_id": None,
                    "largest_component_is_finite": False,
                    "representation": representation,
                    "measurement_computable": False,
                    "measurement_analysis_eligible": False,
                    "computable": False,
                    "reason_code": "no_finite_component",
                    "primary_support_frame": bool(
                        frame["primary_support_frame"]
                    ),
                    "gate1_frame_eligible": False,
                    "n_molecules": 0,
                    **{metric: None for metric in MARK_METRICS},
                }
        elif representations != set(EXPECTED_REPRESENTATIONS):
            raise Panel114MarksReduceError(
                f"selected_representation_set_mismatch:{key}:"
                f"{sorted(representations)}"
            )
    return [selected[key] for key in sorted(selected)], next(iter(runs))


def load_selected_frame_marks(
    *,
    marks_root: os.PathLike[str] | str,
    contract_path: os.PathLike[str] | str,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Verify 114 mark shards and stream their selected-frame rows."""

    contract = Path(contract_path).resolve()
    if not contract.is_file():
        raise Panel114MarksReduceError(f"marks_contract_missing:{contract}")
    contract_sha = _sha256_file(contract)
    if contract_sha != EXPECTED_CONTRACT_SHA256:
        raise Panel114MarksReduceError(
            f"marks_contract_sha_not_frozen:{contract_sha}"
        )
    shards = _find_mark_shards(Path(marks_root).resolve())
    all_selected: list[dict[str, Any]] = []
    run_names: set[str] = set()
    n_frames = 0
    n_component_rows = 0
    shard_evidence: list[dict[str, Any]] = []
    for directory in shards:
        record, component_path, frame_path = _verify_marks_shard_pass(
            directory,
            contract_sha256=contract_sha,
        )
        rows, run = _stream_selected_shard(component_path, frame_path)
        if str(record.get("run")) != run:
            raise Panel114MarksReduceError(
                f"marks_shard_PASS_run_mismatch:{directory.name}"
            )
        if run in run_names:
            raise Panel114MarksReduceError(f"duplicate_run_across_shards:{run}")
        run_names.add(run)
        expected_selected = int(record["n_frames"]) * len(
            EXPECTED_REPRESENTATIONS
        )
        if len(rows) != expected_selected:
            raise Panel114MarksReduceError(
                f"selected_row_count:{directory.name}:"
                f"{len(rows)}!={expected_selected}"
            )
        all_selected.extend(rows)
        n_frames += int(record["n_frames"])
        n_component_rows += int(record["n_component_rows"])
        shard_evidence.append(
            {
                "run_shard_name": directory.name,
                "run": run,
                "PASS_sha256": _sha256_file(directory / "PASS.json"),
                "result_digest": str(record.get("result_digest") or ""),
                "n_frames": int(record["n_frames"]),
                "n_component_rows": int(record["n_component_rows"]),
            }
        )
    frame_keys = {
        (row["run"], row["frame_index"]) for row in all_selected
    }
    layer_counts = Counter(
        str(row["layer"])
        for row in all_selected
        if row["representation"] == PRIMARY_REPRESENTATION
    )
    if (
        len(run_names) != EXPECTED_RUNS
        or n_frames != EXPECTED_FRAMES
        or len(frame_keys) != EXPECTED_FRAMES
        or len(all_selected)
        != EXPECTED_FRAMES * len(EXPECTED_REPRESENTATIONS)
        or layer_counts
        != {"main": 34_200, "extension": 1_200, "qc": 232}
    ):
        raise Panel114MarksReduceError(
            "global_marks_contract_failed:"
            f"runs={len(run_names)}:frames={n_frames}:"
            f"keys={len(frame_keys)}:selected={len(all_selected)}:"
            f"layers={dict(layer_counts)}"
        )
    return all_selected, {
        "contract_sha256": contract_sha,
        "n_runs": len(run_names),
        "n_frames": n_frames,
        "n_component_rows": n_component_rows,
        "n_selected_frame_representation_rows": len(all_selected),
        "layer_counts": dict(sorted(layer_counts.items())),
        "shard_evidence_digest": _canonical_digest(shard_evidence),
        "shards": shard_evidence,
    }


def _block_index(row: Mapping[str, Any]) -> int | None:
    if bool(row["is_qc"]) or row["layer"] == "qc":
        return None
    layer = str(row["layer"])
    origin = 500 if layer == "main" else 300_500 if layer == "extension" else None
    if origin is None:
        raise Panel114MarksReduceError(f"unknown_analysis_layer:{layer}")
    delta = int(row["planned_time_ps"]) - origin
    if delta < 0 or delta % 1000 != 0:
        raise Panel114MarksReduceError(
            f"frame_time_off_frozen_grid:{row['run']}:{row['frame_index']}"
        )
    block = delta // BLOCK_WIDTH_PS
    if block not in range(6):
        raise Panel114MarksReduceError(
            f"frame_block_out_of_range:{row['run']}:{row['frame_index']}"
        )
    return int(block)


def derive_mark_summaries(
    selected_rows: Sequence[Mapping[str, Any]],
    *,
    expected_frames_per_block: int = FRAMES_PER_BLOCK,
) -> tuple[
    list[dict[str, Any]],
    list[dict[str, Any]],
    list[dict[str, Any]],
    dict[str, Any],
]:
    """Derive long-format block, run, sequence, and support summaries."""

    if expected_frames_per_block <= 0:
        raise Panel114MarksReduceError("expected_frames_per_block_not_positive")
    frame_rep_keys: set[tuple[str, int, str]] = set()
    block_frame_sets: dict[
        tuple[str, str, str, str, int, int], set[int]
    ] = defaultdict(set)
    accumulator: dict[
        tuple[str, str, str, str, int, int, str], dict[str, Any]
    ] = {}
    for raw in selected_rows:
        row = dict(raw)
        key = (str(row["run"]), int(row["frame_index"]), str(row["representation"]))
        if key in frame_rep_keys:
            raise Panel114MarksReduceError(f"selected_frame_duplicate:{key}")
        frame_rep_keys.add(key)
        representation = str(row["representation"])
        if representation not in EXPECTED_REPRESENTATIONS:
            raise Panel114MarksReduceError(
                f"selected_representation_unexpected:{representation}"
            )
        block = _block_index(row)
        if block is None:
            continue
        for dwell_ps, persistent_field in (
            (PRIMARY_DWELL_PS, "persistent_F_5ns"),
            (SENSITIVITY_DWELL_PS, "persistent_F_10ns"),
        ):
            base_key = (
                str(row["run"]),
                str(row["sequence"]),
                str(row["replicate"]),
                str(row["layer"]),
                block,
                dwell_ps,
            )
            block_frame_sets[
                (*base_key[:4], block, dwell_ps)
            ].add(int(row["frame_index"]))
            persistent_support = bool(
                str(row["system_topology_state_raw"]) == "F"
                and bool(row[persistent_field])
            )
            finite_support = bool(
                persistent_support and row["largest_component_is_finite"]
            )
            for metric in MARK_METRICS:
                group_key = (*base_key, representation, metric)
                group = accumulator.setdefault(
                    group_key,
                    {
                        "n_frame_rows": 0,
                        "n_raw_F_frames": 0,
                        "n_persistent_F_frames": 0,
                        "n_finite_support_frames": 0,
                        "n_computable_frames": 0,
                        "values": [],
                        "ineligible_reasons": Counter(),
                    },
                )
                group["n_frame_rows"] += 1
                group["n_raw_F_frames"] += int(
                    str(row["system_topology_state_raw"]) == "F"
                )
                group["n_persistent_F_frames"] += int(persistent_support)
                group["n_finite_support_frames"] += int(finite_support)
                value = _finite_or_none(row.get(metric), field=metric)
                eligible = bool(finite_support and row["computable"] and value is not None)
                if eligible:
                    group["n_computable_frames"] += 1
                    group["values"].append(value)
                elif finite_support:
                    group["ineligible_reasons"][
                        (
                            f"{metric}_not_computable"
                            if row["computable"] and value is None
                            else str(row.get("reason_code") or "unspecified")
                        )
                    ] += 1

    # Frame counts are checked once per run/layer/block/dwell and are
    # representation-independent by construction.
    collapsed_counts: dict[tuple[str, str, int], set[int]] = {}
    for key, frames in block_frame_sets.items():
        run, _, _, layer, block, dwell = key
        collapsed_key = (run, layer, block)
        previous = collapsed_counts.get(collapsed_key)
        if previous is not None and previous != frames:
            raise Panel114MarksReduceError(
                f"block_frame_set_representation_drift:{collapsed_key}:{dwell}"
            )
        collapsed_counts[collapsed_key] = frames
    bad_counts = {
        key: len(frames)
        for key, frames in collapsed_counts.items()
        if len(frames) != expected_frames_per_block
    }
    if bad_counts:
        raise Panel114MarksReduceError(
            f"block_frame_count_mismatch:{sorted(bad_counts.items())[:5]}"
        )

    block_rows: list[dict[str, Any]] = []
    for key in sorted(accumulator):
        run, sequence, replicate, layer, block, dwell, representation, metric = key
        group = accumulator[key]
        values = group.pop("values")
        reason_counts = group.pop("ineligible_reasons")
        block_rows.append(
            {
                "run": run,
                "sequence": sequence,
                "replicate": replicate,
                "layer": layer,
                "block_index": block,
                "dwell_ps": dwell,
                "representation": representation,
                "metric": metric,
                **group,
                "measurement_ineligible_reason_counts_json": json.dumps(
                    dict(sorted(reason_counts.items())),
                    sort_keys=True,
                    separators=(",", ":"),
                ),
                "block_measurement_eligible": bool(values),
                "block_median": float(np.median(values)) if values else None,
            }
        )

    blocks_by_run: dict[
        tuple[str, str, str, str, int, str, str], list[dict[str, Any]]
    ] = defaultdict(list)
    for row in block_rows:
        blocks_by_run[
            (
                row["run"],
                row["sequence"],
                row["replicate"],
                row["layer"],
                row["dwell_ps"],
                row["representation"],
                row["metric"],
            )
        ].append(row)
    run_rows: list[dict[str, Any]] = []
    for key in sorted(blocks_by_run):
        values = blocks_by_run[key]
        if len(values) != 6 or {row["block_index"] for row in values} != set(
            range(6)
        ):
            raise Panel114MarksReduceError(f"run_block_partition_invalid:{key}")
        eligible = [
            float(row["block_median"])
            for row in values
            if row["block_measurement_eligible"]
        ]
        run_eligible = len(eligible) >= MIN_ELIGIBLE_BLOCKS
        run_rows.append(
            {
                "run": key[0],
                "sequence": key[1],
                "replicate": key[2],
                "layer": key[3],
                "dwell_ps": key[4],
                "representation": key[5],
                "metric": key[6],
                "n_blocks": len(values),
                "n_eligible_blocks": len(eligible),
                "run_measurement_eligible": run_eligible,
                "run_median_of_block_medians": (
                    float(np.median(eligible)) if run_eligible else None
                ),
            }
        )

    runs_by_sequence: dict[
        tuple[str, str, int, str, str], list[dict[str, Any]]
    ] = defaultdict(list)
    for row in run_rows:
        if row["layer"] == "main" and row["run_measurement_eligible"]:
            runs_by_sequence[
                (
                    row["sequence"],
                    row["layer"],
                    row["dwell_ps"],
                    row["representation"],
                    row["metric"],
                )
            ].append(row)
    sequence_rows: list[dict[str, Any]] = []
    sequence_keys = {
        (
            row["sequence"],
            "main",
            row["dwell_ps"],
            row["representation"],
            row["metric"],
        )
        for row in run_rows
        if row["layer"] == "main"
    }
    for key in sorted(sequence_keys):
        values = runs_by_sequence.get(key, [])
        replicate_count = len({row["replicate"] for row in values})
        eligible = replicate_count >= MIN_ELIGIBLE_REPLICATES
        sequence_rows.append(
            {
                "sequence": key[0],
                "layer": key[1],
                "dwell_ps": key[2],
                "representation": key[3],
                "metric": key[4],
                "n_eligible_runs": len(values),
                "n_eligible_replicates": replicate_count,
                "sequence_measurement_eligible": eligible,
                "sequence_median": (
                    float(
                        np.median(
                            [
                                row["run_median_of_block_medians"]
                                for row in values
                            ]
                        )
                    )
                    if eligible
                    else None
                ),
            }
        )

    support_groups: dict[
        tuple[str, int, str, str], dict[str, int]
    ] = defaultdict(
        lambda: {
            "n_blocks": 0,
            "n_eligible_blocks": 0,
            "n_runs": 0,
            "n_eligible_runs": 0,
            "n_sequences": 0,
            "n_eligible_sequences": 0,
        }
    )
    for row in block_rows:
        key = (
            row["layer"],
            row["dwell_ps"],
            row["representation"],
            row["metric"],
        )
        support_groups[key]["n_blocks"] += 1
        support_groups[key]["n_eligible_blocks"] += int(
            row["block_measurement_eligible"]
        )
    for row in run_rows:
        key = (
            row["layer"],
            row["dwell_ps"],
            row["representation"],
            row["metric"],
        )
        support_groups[key]["n_runs"] += 1
        support_groups[key]["n_eligible_runs"] += int(
            row["run_measurement_eligible"]
        )
    for row in sequence_rows:
        key = (
            row["layer"],
            row["dwell_ps"],
            row["representation"],
            row["metric"],
        )
        support_groups[key]["n_sequences"] += 1
        support_groups[key]["n_eligible_sequences"] += int(
            row["sequence_measurement_eligible"]
        )
    support = {
        "schema": SCHEMA,
        "structural_absence_not_imputed": True,
        "minimum_eligible_blocks_per_run": MIN_ELIGIBLE_BLOCKS,
        "minimum_eligible_replicates_per_sequence": MIN_ELIGIBLE_REPLICATES,
        "groups": [
            {
                "layer": key[0],
                "dwell_ps": key[1],
                "representation": key[2],
                "metric": key[3],
                **support_groups[key],
            }
            for key in sorted(support_groups)
        ],
    }
    return block_rows, run_rows, sequence_rows, support


def _rankdata(values: Sequence[float]) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(arr.size, dtype=float)
    start = 0
    while start < arr.size:
        end = start + 1
        while end < arr.size and arr[order[end]] == arr[order[start]]:
            end += 1
        rank = (start + end - 1) / 2.0 + 1.0
        ranks[order[start:end]] = rank
        start = end
    return ranks


def _spearman(values_a: Sequence[float], values_b: Sequence[float]) -> float | None:
    if len(values_a) != len(values_b) or len(values_a) < 3:
        return None
    rank_a = _rankdata(values_a)
    rank_b = _rankdata(values_b)
    if np.ptp(rank_a) == 0.0 or np.ptp(rank_b) == 0.0:
        return None
    return float(np.corrcoef(rank_a, rank_b)[0, 1])


def assess_representation_direction(
    run_rows: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    """Compare primary/centroid kappa2 on exactly common run support."""

    selected: dict[tuple[str, str], dict[str, Mapping[str, Any]]] = defaultdict(
        dict
    )
    for row in run_rows:
        if (
            row["layer"] == "main"
            and int(row["dwell_ps"]) == PRIMARY_DWELL_PS
            and row["metric"] == KAPPA2_METRIC
            and row["representation"]
            in {PRIMARY_REPRESENTATION, CENTROID_REPRESENTATION}
            and row["run_measurement_eligible"]
        ):
            selected[(str(row["sequence"]), str(row["run"]))][
                str(row["representation"])
            ] = row
    common_by_sequence: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for (sequence, _), reps in selected.items():
        if set(reps) != {PRIMARY_REPRESENTATION, CENTROID_REPRESENTATION}:
            continue
        mass = float(
            reps[PRIMARY_REPRESENTATION]["run_median_of_block_medians"]
        )
        centroid = float(
            reps[CENTROID_REPRESENTATION]["run_median_of_block_medians"]
        )
        common_by_sequence[sequence].append((mass, centroid))
    sequence_values: list[dict[str, Any]] = []
    for sequence, pairs in sorted(common_by_sequence.items()):
        if len(pairs) < MIN_ELIGIBLE_REPLICATES:
            continue
        sequence_values.append(
            {
                "sequence": sequence,
                "n_common_runs": len(pairs),
                "mass_weighted_kappa2": float(
                    np.median([pair[0] for pair in pairs])
                ),
                "equal_centroid_kappa2": float(
                    np.median([pair[1] for pair in pairs])
                ),
            }
        )
    mass_values = [row["mass_weighted_kappa2"] for row in sequence_values]
    centroid_values = [row["equal_centroid_kappa2"] for row in sequence_values]
    rho = _spearman(mass_values, centroid_values)
    if sequence_values:
        mass_center = float(np.median(mass_values))
        centroid_center = float(np.median(centroid_values))
        signs_mass = np.sign(np.asarray(mass_values) - mass_center)
        signs_centroid = np.sign(np.asarray(centroid_values) - centroid_center)
        sign_mask = (signs_mass != 0) & (signs_centroid != 0)
        n_sign_evaluable = int(np.count_nonzero(sign_mask))
        n_sign_ties_excluded = int(len(sequence_values) - n_sign_evaluable)
        sign_fraction = (
            float(
                np.mean(
                    signs_mass[sign_mask] == signs_centroid[sign_mask]
                )
            )
            if n_sign_evaluable
            else None
        )
    else:
        mass_center = None
        centroid_center = None
        sign_fraction = None
        n_sign_evaluable = 0
        n_sign_ties_excluded = 0
    estimable = rho is not None and sign_fraction is not None
    direction_consistent = bool(
        estimable
        and rho >= DIRECTION_THRESHOLD
        and sign_fraction >= DIRECTION_THRESHOLD
    )
    return {
        "comparison": (
            "mass_weighted_vs_equal_bead_centroid_kappa2_common_support"
        ),
        "support_unit": "sequence_with_at_least_2_common_eligible_runs",
        "centering": "within_representation_sequence_median",
        "n_common_sequences": len(sequence_values),
        "spearman_rho": rho,
        "centered_sign_consistency_fraction": sign_fraction,
        "centered_sign_ties_excluded": True,
        "n_centered_sign_evaluable_sequences": n_sign_evaluable,
        "n_centered_sign_ties_excluded": n_sign_ties_excluded,
        "mass_weighted_center": mass_center,
        "equal_centroid_center": centroid_center,
        "threshold_each": DIRECTION_THRESHOLD,
        "estimable": estimable,
        "direction_consistent": direction_consistent,
        "sequence_values": sequence_values,
    }


def _load_raw_reduced(
    directory: os.PathLike[str] | str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    root = Path(directory).resolve()
    record = _load_json(root / "PASS.json")
    if (
        record.get("schema") != "panel114-raw-reduced-v0.1"
        or record.get("status") != "PASS"
        or record.get("passed") is not True
        or record.get("plan_id") != EXPECTED_RAW_PLAN_ID
        or record.get("n_runs") != EXPECTED_RUNS
        or record.get("n_frames") != EXPECTED_FRAMES
        or record.get("n_block50_rows") != 708
        or record.get("n_first_passage_rows") != 472
        or record.get("result_digest") != EXPECTED_RAW_REDUCED_DIGEST
    ):
        raise Panel114MarksReduceError("raw_reduced_PASS_invalid")
    inventory = record.get("artifact_inventory")
    if not isinstance(inventory, list):
        raise Panel114MarksReduceError("raw_reduced_inventory_missing")
    digest_map = {
        str(row["name"]): str(row["sha256"])
        for row in inventory
        if isinstance(row, Mapping)
    }
    for name in ("block50_summary.parquet", "first_passage_events.parquet"):
        path = root / name
        if (
            not path.is_file()
            or not _is_hex64(digest_map.get(name))
            or _sha256_file(path) != digest_map[name]
        ):
            raise Panel114MarksReduceError(
                f"raw_reduced_artifact_drift:{name}"
            )
    block_table = _read_parquet(root / "block50_summary.parquet")
    event_table = _read_parquet(root / "first_passage_events.parquet")
    if block_table.num_rows != 708 or event_table.num_rows != 472:
        raise Panel114MarksReduceError("raw_reduced_table_count_mismatch")
    return (
        [dict(row) for row in block_table.to_pylist()],
        [dict(row) for row in event_table.to_pylist()],
        record,
    )


def _crosscheck_dataset_identity(
    selected_rows: Sequence[Mapping[str, Any]],
    topology_block_rows: Sequence[Mapping[str, Any]],
    first_passage_rows: Sequence[Mapping[str, Any]],
    *,
    expected_main_runs: int = EXPECTED_RUNS,
    expected_extension_runs: int = 4,
) -> None:
    """Require exact run -> (sequence, replicate) identity across assets."""

    def collect(
        rows: Sequence[Mapping[str, Any]],
        *,
        source: str,
        primary_only: bool = False,
    ) -> dict[str, dict[str, tuple[str, str]]]:
        result: dict[str, dict[str, tuple[str, str]]] = defaultdict(dict)
        for row in rows:
            if primary_only and row.get("representation") != PRIMARY_REPRESENTATION:
                continue
            layer = str(row["layer"])
            if layer == "qc" or bool(row.get("is_qc", False)):
                continue
            if layer not in {"main", "extension"}:
                raise Panel114MarksReduceError(
                    f"{source}_identity_unknown_layer:{layer}"
                )
            run = str(row["run"])
            identity = (str(row["sequence"]), str(row["replicate"]))
            previous = result[layer].get(run)
            if previous is not None and previous != identity:
                raise Panel114MarksReduceError(
                    f"{source}_identity_inconsistent:{layer}:{run}"
                )
            result[layer][run] = identity
        return result

    marks = collect(selected_rows, source="marks", primary_only=True)
    topology = collect(topology_block_rows, source="topology")
    events = collect(first_passage_rows, source="first_passage")
    expected_counts = {
        "main": int(expected_main_runs),
        "extension": int(expected_extension_runs),
    }
    for layer, expected in expected_counts.items():
        if (
            len(marks.get(layer, {})) != expected
            or marks.get(layer, {}) != topology.get(layer, {})
            or marks.get(layer, {}) != events.get(layer, {})
        ):
            raise Panel114MarksReduceError(
                f"cross_asset_identity_mismatch:{layer}:"
                f"marks={len(marks.get(layer, {}))}:"
                f"topology={len(topology.get(layer, {}))}:"
                f"events={len(events.get(layer, {}))}:"
                f"expected={expected}"
            )


def _gate1_frame_rows(
    selected_rows: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    output: list[dict[str, Any]] = []
    for row in selected_rows:
        if row["representation"] != PRIMARY_REPRESENTATION:
            continue
        persistent_f = bool(
            row["system_topology_state_raw"] == "F"
            and row["persistent_F_5ns"]
        )
        persistent_state = (
            "F"
            if persistent_f
            else "P"
            if row["system_topology_state_raw"] == "P"
            else "D"
        )
        candidate = bool(
            persistent_f and row["largest_component_is_finite"]
        )
        measurement_eligible = bool(candidate and row["computable"])
        output.append(
            {
                "run": row["run"],
                "sequence": row["sequence"],
                "replicate": row["replicate"],
                "layer": row["layer"],
                "frame_index": row["frame_index"],
                "block_index": (
                    _block_index(row) if _block_index(row) is not None else 0
                ),
                "persistent_state": persistent_state,
                "component_is_finite": bool(
                    row["largest_component_is_finite"]
                ),
                "is_largest_finite_component": bool(
                    row["largest_component_is_finite"]
                ),
                "measurement_eligible": measurement_eligible,
                "measurement_reason": (
                    None
                    if measurement_eligible
                    else str(row.get("reason_code") or "structural_no_support")
                ),
                "kappa2_raw": (
                    float(row[KAPPA2_METRIC])
                    if measurement_eligible
                    else None
                ),
            }
        )
    return output


def _topology_gate_rows(
    block_rows: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    return [
        {
            **dict(row),
            "block_width_ns": 50.0,
            "computable": True,
        }
        for row in block_rows
    ]


def _crosscheck_gate1_primary(
    gate1: Mapping[str, Any],
    run_rows: Sequence[Mapping[str, Any]],
) -> None:
    expected = {
        str(row["run"]): row["run_median_of_block_medians"]
        for row in run_rows
        if (
            row["layer"] == "main"
            and int(row["dwell_ps"]) == PRIMARY_DWELL_PS
            and row["representation"] == PRIMARY_REPRESENTATION
            and row["metric"] == KAPPA2_METRIC
        )
    }
    observed = {
        str(row["run"]): row["kappa2_raw_run_median"]
        for row in gate1["morphology_marks"]["run_summaries"]
    }
    if set(expected) != set(observed):
        raise Panel114MarksReduceError("gate1_primary_run_key_mismatch")
    for run in expected:
        left, right = expected[run], observed[run]
        if left is None or right is None:
            if left is not None or right is not None:
                raise Panel114MarksReduceError(
                    f"gate1_primary_run_eligibility_mismatch:{run}"
                )
        elif not math.isclose(
            float(left), float(right), rel_tol=0.0, abs_tol=1e-15
        ):
            raise Panel114MarksReduceError(
                f"gate1_primary_run_value_mismatch:{run}"
            )


def _inventory(directory: Path) -> list[dict[str, Any]]:
    return [
        {
            "name": path.name,
            "size_bytes": path.stat().st_size,
            "sha256": _sha256_file(path),
        }
        for path in sorted(directory.iterdir())
        if path.is_file() and path.name != "PASS.json"
    ]


def _write_json_new(path: Path, value: Any) -> None:
    with open(path, "xb") as handle:
        handle.write(_canonical_bytes(value))
        handle.flush()
        os.fsync(handle.fileno())


def reduce_panel_marks(
    *,
    marks_root: os.PathLike[str] | str,
    raw_reduced_dir: os.PathLike[str] | str,
    contract_path: os.PathLike[str] | str,
    output_dir: os.PathLike[str] | str,
    n_bootstrap: int = PRODUCTION_N_BOOTSTRAP,
    random_seed: int = PRODUCTION_RANDOM_SEED,
) -> dict[str, Any]:
    """Run the production 114-shard reduction and atomically commit outputs."""

    final = Path(output_dir).resolve()
    if final.exists():
        raise FileExistsError(f"marks_reduced_output_exists:{final}")
    if (
        isinstance(n_bootstrap, bool)
        or not isinstance(n_bootstrap, (int, np.integer))
        or int(n_bootstrap) != PRODUCTION_N_BOOTSTRAP
        or isinstance(random_seed, bool)
        or not isinstance(random_seed, (int, np.integer))
        or int(random_seed) != PRODUCTION_RANDOM_SEED
    ):
        raise Panel114MarksReduceError(
            "gate1_statistical_parameters_not_frozen:"
            f"n_bootstrap={n_bootstrap}:random_seed={random_seed}"
        )
    final.parent.mkdir(parents=True, exist_ok=True)
    selected, marks_evidence = load_selected_frame_marks(
        marks_root=marks_root,
        contract_path=contract_path,
    )
    topology_blocks, first_passage, raw_record = _load_raw_reduced(
        raw_reduced_dir
    )
    _crosscheck_dataset_identity(
        selected,
        topology_blocks,
        first_passage,
    )
    block_rows, run_rows, sequence_rows, measurement_support = (
        derive_mark_summaries(selected)
    )
    direction = assess_representation_direction(run_rows)
    gate1 = G.analyze_gate1(
        topology_block_rows=_topology_gate_rows(topology_blocks),
        first_passage_rows=first_passage,
        kappa2_frame_rows=_gate1_frame_rows(selected),
        n_bootstrap=n_bootstrap,
        random_seed=random_seed,
        representation_direction_consistent=direction[
            "direction_consistent"
        ],
    )
    _crosscheck_gate1_primary(gate1, run_rows)
    gate1["representation_direction_sensitivity"] = direction
    gate1["canonical_task_eligible_untouched"] = True
    gate1["statistical_plan"] = {
        "n_bootstrap": PRODUCTION_N_BOOTSTRAP,
        "random_seed": PRODUCTION_RANDOM_SEED,
        "bootstrap_unit": "sequence",
    }

    staging = Path(
        tempfile.mkdtemp(prefix=f".{final.name}.building.", dir=final.parent)
    )
    committed = False
    try:
        tables = {
            "selected_frame_marks.parquet": selected,
            "mark_block50_summary.parquet": block_rows,
            "mark_run_summary.parquet": run_rows,
            "mark_sequence_summary.parquet": sequence_rows,
        }
        for name, rows in tables.items():
            pq.write_table(
                pa.Table.from_pylist(rows),
                staging / name,
                compression="zstd",
            )
            if pq.ParquetFile(staging / name).metadata.num_rows != len(rows):
                raise Panel114MarksReduceError(
                    f"write_readback_count_mismatch:{name}"
                )
        _write_json_new(
            staging / "measurement_support.json", measurement_support
        )
        _write_json_new(
            staging / "representation_direction.json", direction
        )
        _write_json_new(staging / "gate1_analysis.json", gate1)
        manifest = {
            "schema": SCHEMA,
            "status": "PASS",
            "passed": True,
            "contract_sha256": marks_evidence["contract_sha256"],
            "raw_reduced_result_digest": raw_record["result_digest"],
            "n_runs": EXPECTED_RUNS,
            "n_frames": EXPECTED_FRAMES,
            "n_selected_frame_representation_rows": len(selected),
            "n_block_summary_rows": len(block_rows),
            "n_run_summary_rows": len(run_rows),
            "n_sequence_summary_rows": len(sequence_rows),
            "marks_shard_evidence_digest": marks_evidence[
                "shard_evidence_digest"
            ],
            "representation_direction_consistent": direction[
                "direction_consistent"
            ],
            "gate1_n_bootstrap": PRODUCTION_N_BOOTSTRAP,
            "gate1_random_seed": PRODUCTION_RANDOM_SEED,
            "simulation_label_eligible": gate1[
                "simulation_label_eligible"
            ],
            "canonical_task_eligible_untouched": True,
        }
        _write_json_new(staging / "dataset_manifest.json", manifest)
        inventory = _inventory(staging)
        pass_record = {
            **manifest,
            "artifact_inventory": inventory,
            "result_digest": _canonical_digest(
                {
                    "manifest": manifest,
                    "inventory": inventory,
                    "gate1_simulation_label_eligible": gate1[
                        "simulation_label_eligible"
                    ],
                }
            ),
        }
        _write_json_new(staging / "PASS.json", pass_record)
        if _load_json(staging / "PASS.json") != pass_record:
            raise Panel114MarksReduceError("PASS_write_readback_mismatch")
        if final.exists():
            raise FileExistsError(f"marks_reduced_output_race:{final}")
        os.rename(staging, final)
        committed = True
        return pass_record
    finally:
        if not committed and staging.exists():
            shutil.rmtree(staging)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--marks-root", required=True)
    parser.add_argument("--raw-reduced-dir", required=True)
    parser.add_argument("--contract", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--n-bootstrap", type=int, default=PRODUCTION_N_BOOTSTRAP
    )
    parser.add_argument(
        "--random-seed", type=int, default=PRODUCTION_RANDOM_SEED
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    result = reduce_panel_marks(
        marks_root=args.marks_root,
        raw_reduced_dir=args.raw_reduced_dir,
        contract_path=args.contract,
        output_dir=args.output_dir,
        n_bootstrap=args.n_bootstrap,
        random_seed=args.random_seed,
    )
    print(
        json.dumps(
            {
                "status": result["status"],
                "n_runs": result["n_runs"],
                "n_frames": result["n_frames"],
                "simulation_label_eligible": result[
                    "simulation_label_eligible"
                ],
                "result_digest": result["result_digest"],
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
