#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Deterministically derive morphology marks from the frozen panel114 exact-PC shards.

Boundaries:

* does not read XTC, does not rebuild the association graph, does not change raw D/F/P;
* component/membership/``(u,v,s)`` come entirely from the frozen ``G_assoc`` assets;
* a finite component takes its smallest molecule id as anchor and is unwrapped by ``U[v]=U[u]+s``;
* shape formulas call only :mod:`morphology_marks`;
* each run is committed atomically, ``PASS.json`` is written last, overwriting is refused.
"""
from __future__ import annotations

import argparse
from collections import defaultdict, deque
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import tempfile
import time
from typing import Any, Mapping, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import association_contract as A
import martini21_mass_map as MASS
import morphology_marks as MM


SCHEMA = "panel114-component-marks-v0.1"
FRAME_SCHEMA = "panel114-frame-mark-eligibility-v0.1"
SHARD_STATUS = "PASS"
EXPECTED_PLAN_ID = (
    "805b68e7d8599dd13672edcd06180f3fb00ce3cf9eb2d25f7a4148d35ae02b30"
)
EXPECTED_REDUCER_DIGEST = (
    "dff855e39ce34034b952b7ddffb550ee647c0c27a8d7fc93c5bb501669af8e99"
)
PRIMARY_DWELL_PS = 5000.0
SENSITIVITY_DWELL_PS = 10000.0
EXPECTED_STEP_PS = 1000.0
TIME_TOLERANCE_PS = 0.5

REPRESENTATION_MAP = {
    "martini_mass_center": "molecular_center_topology_mass_weighted",
    "equal_bead_centroid": "molecular_center_equal_bead_centroid",
    "bb_only": "backbone_bead_cloud",
    "all_bead": "all_bead_cloud",
}
PRIMARY_REPRESENTATION = REPRESENTATION_MAP["martini_mass_center"]


class Panel114MarksError(RuntimeError):
    pass


def _native(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Mapping):
        return {str(k): _native(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_native(v) for v in value]
    return value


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


def _canonical_digest(value: Any) -> str:
    return hashlib.sha256(_canonical_bytes(value).rstrip(b"\n")).hexdigest()


def _sha256_file(path: os.PathLike[str] | str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _load_json(path: os.PathLike[str] | str) -> dict[str, Any]:
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:
        raise Panel114MarksError(f"json_unreadable:{path}") from exc
    if not isinstance(value, dict):
        raise Panel114MarksError(f"json_not_object:{path}")
    return value


def _single_file(directory: Path, suffix: str) -> Path:
    matches = sorted(directory.glob(f"*{suffix}"))
    if len(matches) != 1:
        raise Panel114MarksError(
            f"expected_one_file:{directory}:{suffix}:found={len(matches)}"
        )
    return matches[0]


def _read(path: Path, columns: Sequence[str] | None = None) -> pa.Table:
    try:
        return pq.ParquetFile(path).read(columns=columns, use_threads=False)
    except Exception as exc:
        raise Panel114MarksError(f"parquet_read_failed:{path}:{exc}") from exc


def _require_columns(table: pa.Table, required: Sequence[str], name: str) -> None:
    missing = sorted(set(required) - set(table.schema.names))
    if missing:
        raise Panel114MarksError(f"{name}_missing_columns:{missing}")


def _col_numpy(table: pa.Table, name: str, dtype: Any | None = None) -> np.ndarray:
    values = table[name].combine_chunks().to_numpy(zero_copy_only=False)
    if dtype is not None:
        values = np.asarray(values, dtype=dtype)
    return np.asarray(values)


def _source_inventory(directory: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for path in sorted(directory.iterdir()):
        if path.is_file() and path.name != "PASS.json":
            rows.append(
                {
                    "name": path.name,
                    "size_bytes": path.stat().st_size,
                    "sha256": _sha256_file(path),
                }
            )
    return rows


def _validate_contract(path: Path) -> tuple[dict[str, Any], str]:
    contract = _load_json(path)
    identity = contract.get("input_identity") or {}
    shape = contract.get("shape") or {}
    time_support = contract.get("time_support") or {}
    reproduction = contract.get("cross_environment_reproduction") or {}
    if (
        contract.get("schema") != "morphology-marks-contract-v0.1"
        or contract.get("status") != "FROZEN_BEFORE_MARK_DERIVATION"
        or identity.get("raw_plan_id") != EXPECTED_PLAN_ID
        or identity.get("reducer_result_digest") != EXPECTED_REDUCER_DIGEST
        or identity.get("martini21_forcefield_sha256")
        != MASS.BOUND_FORCEFIELD_SHA256
        or identity.get("no_particle_mass_overrides") is not True
        or float(shape.get("trace_floor_nm2", math.nan)) != MM.TRACE_TOL_NM2
        or int(shape.get("analysis_min_molecules", -1))
        != MM.ANALYSIS_MIN_MOLECULES
        or float(time_support.get("primary_dwell_ps", math.nan))
        != PRIMARY_DWELL_PS
        or float(time_support.get("sensitivity_dwell_ps", math.nan))
        != SENSITIVITY_DWELL_PS
        or reproduction.get("discrete_fields") != "exact"
        or float(reproduction.get("continuous_atol", math.nan)) != 1e-12
        or float(reproduction.get("continuous_rtol", math.nan)) != 1e-12
        or reproduction.get("parquet_bytes_required_identical") is not False
        or reproduction.get("exact_float_digest_is_environment_bound")
        is not True
    ):
        raise Panel114MarksError("marks_contract_invalid_or_drifted")
    MASS.load_bound_panel_mass_map()
    return contract, _sha256_file(path)


def _validate_source_pass(directory: Path) -> dict[str, Any]:
    path = directory / "PASS.json"
    record = _load_json(path)
    if (
        record.get("schema") != "panel114-raw-shard-v0.1"
        or record.get("status") != "PASS"
        or record.get("passed") is not True
        or record.get("plan_id") != EXPECTED_PLAN_ID
        or int(record.get("n_frames", -1)) not in {302, 603}
        or int(record.get("n_membership_rows", -1))
        != int(record.get("n_frames", -1)) * 1200
    ):
        raise Panel114MarksError("raw_shard_PASS_invalid")
    inventory = _source_inventory(directory)
    if (
        inventory != record.get("artifact_inventory")
        or A.canonical_digest(inventory) != record.get("artifact_digest")
    ):
        raise Panel114MarksError("raw_shard_artifact_inventory_drift")
    return record


def component_lattice_offsets(
    members: Sequence[int],
    edges: Sequence[tuple[int, int, Sequence[int]]],
    *,
    expected_rank: int,
) -> dict[int, np.ndarray]:
    member_list = sorted({int(value) for value in members})
    if not member_list:
        raise Panel114MarksError("component_members_empty")
    if int(expected_rank) != 0:
        raise Panel114MarksError("unwrap_requested_for_nonfinite_component")
    member_set = set(member_list)
    adjacency: dict[int, list[tuple[int, np.ndarray]]] = {
        member: [] for member in member_list
    }
    for raw_u, raw_v, raw_shift in edges:
        u, v = int(raw_u), int(raw_v)
        shift_raw = np.asarray(raw_shift)
        if (
            shift_raw.shape != (3,)
            or not np.issubdtype(shift_raw.dtype, np.integer)
        ):
            if (
                shift_raw.shape != (3,)
                or not np.all(np.isfinite(shift_raw))
                or not np.all(shift_raw == np.round(shift_raw))
            ):
                raise Panel114MarksError("component_edge_shift_not_integer3")
        shift = np.asarray(np.round(shift_raw), dtype=np.int64)
        if u == v or u not in member_set or v not in member_set:
            raise Panel114MarksError("component_edge_membership_invalid")
        adjacency[u].append((v, shift))
        adjacency[v].append((u, -shift))
    if len(member_list) > 1 and not edges:
        raise Panel114MarksError("finite_component_disconnected_no_edges")
    anchor = member_list[0]
    offsets = {anchor: np.zeros(3, dtype=np.int64)}
    queue: deque[int] = deque([anchor])
    while queue:
        u = queue.popleft()
        for v, shift in adjacency[u]:
            candidate = offsets[u] + shift
            if v not in offsets:
                offsets[v] = candidate
                queue.append(v)
            elif not np.array_equal(offsets[v], candidate):
                residual = tuple(int(x) for x in candidate - offsets[v])
                raise Panel114MarksError(
                    f"finite_component_cycle_residual_nonzero:{residual}"
                )
    if set(offsets) != member_set:
        raise Panel114MarksError("finite_component_disconnected")
    return offsets


def _persistent_f_flags(
    frame_rows: Sequence[Mapping[str, Any]],
) -> dict[int, dict[str, bool]]:
    flags = {
        int(row["frame_idx"]): {"F5": False, "F10": False}
        for row in frame_rows
    }
    grouped: dict[str, list[Mapping[str, Any]]] = defaultdict(list)
    for row in frame_rows:
        if not bool(row["is_qc"]):
            grouped[str(row["layer"])].append(row)
    for layer, rows in grouped.items():
        if layer not in {"main", "extension"}:
            raise Panel114MarksError(f"unexpected_analysis_layer:{layer}")
        ordered = sorted(rows, key=lambda row: int(row["planned_time_ps"]))
        times = [float(row["planned_time_ps"]) for row in ordered]
        states = [str(row["system_topology_state_raw"]) for row in ordered]
        for dwell, key in ((PRIMARY_DWELL_PS, "F5"), (SENSITIVITY_DWELL_PS, "F10")):
            episodes = A.qualifying_state_episodes(
                times,
                states,
                target_state="F",
                dwell_ps=dwell,
                expected_step_ps=EXPECTED_STEP_PS,
                time_tolerance_ps=TIME_TOLERANCE_PS,
            )
            for episode in episodes:
                for index in range(
                    int(episode["start_index"]),
                    int(episode["end_index"]) + 1,
                ):
                    flags[int(ordered[index]["frame_idx"])][key] = True
    return flags


def _validate_grid(rows: Sequence[Mapping[str, Any]]) -> None:
    analysis: dict[str, list[int]] = defaultdict(list)
    for row in rows:
        if not bool(row["is_qc"]):
            analysis[str(row["layer"])].append(int(row["planned_time_ps"]))
    if sorted(analysis.get("main", [])) != [500 + 1000 * i for i in range(300)]:
        raise Panel114MarksError("main_grid_not_frozen")
    extension = sorted(analysis.get("extension", []))
    if extension and extension != [300500 + 1000 * i for i in range(300)]:
        raise Panel114MarksError("extension_grid_not_frozen")
    if set(analysis) - {"main", "extension"}:
        raise Panel114MarksError("unexpected_grid_layer")


def _null_metrics(reason: str) -> dict[str, Any]:
    return {
        "point_count": 0,
        "measurement_computable": False,
        "measurement_reason_code": reason,
        "rg2_nm2": None,
        "asphericity_raw_nm2": None,
        "acylindricity_raw_nm2": None,
        "relative_asphericity": None,
        "relative_acylindricity": None,
        "relative_shape_anisotropy_kappa2": None,
        "central_occupancy_3d_raw": None,
        "central_occupancy_perp_raw": None,
    }


def _flatten_shape(record: Mapping[str, Any]) -> dict[str, Any]:
    computable = bool(record["computable"])
    reason = record.get("reason")
    if computable and reason is not None:
        raise Panel114MarksError("computable_shape_has_reason")
    if not computable and not isinstance(reason, str):
        raise Panel114MarksError("noncomputable_shape_missing_reason")
    result = {
        "point_count": int(record["n_points"]),
        "measurement_computable": computable,
        "measurement_reason_code": "" if computable else str(reason),
        "rg2_nm2": record.get("rg2_nm2"),
        "asphericity_raw_nm2": record.get("b_nm2"),
        "acylindricity_raw_nm2": record.get("c_nm2"),
        "relative_asphericity": record.get("A"),
        "relative_acylindricity": record.get("C"),
        "relative_shape_anisotropy_kappa2": record.get("kappa2"),
        "central_occupancy_3d_raw": record.get("central_occupancy_3d"),
        "central_occupancy_perp_raw": record.get("central_occupancy_perp"),
    }
    for key, value in result.items():
        if key in {"measurement_computable", "measurement_reason_code", "point_count"}:
            continue
        if value is not None and not math.isfinite(float(value)):
            raise Panel114MarksError(f"nonfinite_mark:{key}")
    return result


def _load_tables(source: Path) -> dict[str, pa.Table]:
    paths = {
        "frame": source / "frame_state.parquet",
        "component": source / "assoc_components.parquet",
        "membership": source / "assoc_membership.parquet",
        "edge": source / "assoc_edges.parquet",
        "coords": _single_file(source, ".coords.parquet"),
        "asset_frame": _single_file(source, ".frames.parquet"),
        "registry": _single_file(source, ".registry.parquet"),
    }
    required = {
        "frame": (
            "run", "sequence", "replicate", "frame_idx", "planned_time_ps",
            "layer", "is_qc", "system_topology_state_raw",
        ),
        "component": (
            "run", "frame_idx", "cluster_id", "n_molecules", "is_largest",
            "winding_rank",
        ),
        "membership": ("run", "frame_idx", "molecule_id", "cluster_id"),
        "edge": (
            "run", "frame_idx", "molecule_u", "molecule_v", "shift_x",
            "shift_y", "shift_z",
        ),
        "coords": (
            "run", "frame_idx", "bead_global_idx", "x", "y", "z", "ox",
            "oy", "oz",
        ),
        "asset_frame": ("run", "frame_idx", "box_json", "pc_payload_digest"),
        "registry": (
            "run", "bead_global_idx", "molecule_id", "bead_name",
            "martini_type",
        ),
    }
    result = {}
    for name, path in paths.items():
        if not path.is_file():
            raise Panel114MarksError(f"required_raw_file_missing:{path}")
        table = _read(path)
        _require_columns(table, required[name], name)
        result[name] = table
    return result


def derive_tables(
    tables: Mapping[str, pa.Table],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    frame_rows = [dict(row) for row in tables["frame"].to_pylist()]
    _validate_grid(frame_rows)
    frame_rows.sort(key=lambda row: int(row["frame_idx"]))
    frame_ids = np.asarray([int(row["frame_idx"]) for row in frame_rows], dtype=np.int64)
    if len(set(frame_ids.tolist())) != len(frame_ids):
        raise Panel114MarksError("duplicate_frame_idx")
    frame_pos = {int(value): index for index, value in enumerate(frame_ids)}
    n_frames = len(frame_rows)
    persistent = _persistent_f_flags(frame_rows)

    asset_rows = {
        int(row["frame_idx"]): row for row in tables["asset_frame"].to_pylist()
    }
    if set(asset_rows) != set(frame_pos):
        raise Panel114MarksError("asset_frame_key_mismatch")
    boxes = []
    for frame_idx in frame_ids:
        try:
            box = np.asarray(
                json.loads(str(asset_rows[int(frame_idx)]["box_json"])),
                dtype=np.float64,
            )
        except Exception as exc:
            raise Panel114MarksError(f"invalid_box_json:{frame_idx}") from exc
        if (
            box.shape != (3, 3)
            or not np.all(np.isfinite(box))
            or np.any(np.diag(box) <= 0)
            or not np.allclose(box, np.diag(np.diag(box)), atol=0, rtol=0)
        ):
            raise Panel114MarksError(f"box_outside_frozen_support:{frame_idx}")
        boxes.append(box)

    registry = tables["registry"].sort_by([("bead_global_idx", "ascending")])
    bead_ids = _col_numpy(registry, "bead_global_idx", np.int64)
    if not np.array_equal(bead_ids, np.arange(len(bead_ids), dtype=np.int64)):
        raise Panel114MarksError("registry_bead_ids_not_dense")
    molecule_ids = _col_numpy(registry, "molecule_id", np.int64)
    bead_names = np.asarray(registry["bead_name"].to_pylist(), dtype=object)
    martini_types = np.asarray(registry["martini_type"].to_pylist(), dtype=object)
    masses = np.asarray(
        MASS.map_registry_types_to_resolved_mass_amu(
            martini_types.tolist(),
            no_particle_mass_overrides=True,
        ),
        dtype=np.float64,
    )
    unique_molecules = np.unique(molecule_ids)
    if not np.array_equal(unique_molecules, np.arange(1200, dtype=np.int64)):
        raise Panel114MarksError("registry_molecule_ids_not_0_to_1199")
    n_beads = len(bead_ids)

    coords = tables["coords"]
    if coords.num_rows != n_frames * n_beads:
        raise Panel114MarksError("coords_row_count_mismatch")
    coord_frame = _col_numpy(coords, "frame_idx", np.int64).reshape(n_frames, n_beads)
    coord_bead = _col_numpy(coords, "bead_global_idx", np.int64).reshape(
        n_frames, n_beads
    )
    if (
        not np.array_equal(coord_frame[:, 0], frame_ids)
        or not np.all(coord_frame == frame_ids[:, None])
        or not np.all(coord_bead == bead_ids[None, :])
    ):
        raise Panel114MarksError("coords_not_frame_bead_dense_order")
    wrapped = np.stack(
        [_col_numpy(coords, key, np.float64) for key in ("x", "y", "z")],
        axis=1,
    ).reshape(n_frames, n_beads, 3)
    image = np.stack(
        [_col_numpy(coords, key, np.int64) for key in ("ox", "oy", "oz")],
        axis=1,
    ).reshape(n_frames, n_beads, 3)
    if not np.all(np.isfinite(wrapped)):
        raise Panel114MarksError("coords_nonfinite")

    membership = tables["membership"]
    if membership.num_rows != n_frames * 1200:
        raise Panel114MarksError("membership_row_count_mismatch")
    mf = _col_numpy(membership, "frame_idx", np.int64).reshape(n_frames, 1200)
    mm = _col_numpy(membership, "molecule_id", np.int64).reshape(n_frames, 1200)
    mc_raw = _col_numpy(membership, "cluster_id", np.int64).reshape(
        n_frames, 1200
    )
    if (
        not np.array_equal(mf[:, 0], frame_ids)
        or not np.all(mf == frame_ids[:, None])
        or np.any(mm < 0)
        or np.any(mm >= 1200)
        or np.any(mc_raw < 0)
    ):
        raise Panel114MarksError("membership_frame_or_value_invalid")
    # the written assets are grouped by cluster, so molecule_id cannot be assumed sorted; explicitly scatter into a
    # frame×molecule dense partition, and require each frame to cover 0..1199 exactly once.
    mc = np.empty((n_frames, 1200), dtype=np.int64)
    expected_molecules = np.arange(1200, dtype=np.int64)
    for index in range(n_frames):
        if not np.array_equal(np.sort(mm[index]), expected_molecules):
            raise Panel114MarksError("membership_not_one_row_per_molecule")
        mc[index, mm[index]] = mc_raw[index]

    components_by_frame: dict[int, list[dict[str, Any]]] = defaultdict(list)
    seen_components: set[tuple[int, int]] = set()
    for row in tables["component"].to_pylist():
        key = (int(row["frame_idx"]), int(row["cluster_id"]))
        if key in seen_components or key[0] not in frame_pos:
            raise Panel114MarksError("component_key_invalid_or_duplicate")
        seen_components.add(key)
        components_by_frame[key[0]].append(dict(row))
    if set(components_by_frame) != set(frame_pos):
        raise Panel114MarksError("component_frame_set_mismatch")

    edge = tables["edge"]
    ef = _col_numpy(edge, "frame_idx", np.int64)
    eu = _col_numpy(edge, "molecule_u", np.int64)
    ev = _col_numpy(edge, "molecule_v", np.int64)
    es = np.stack(
        [_col_numpy(edge, key, np.int64) for key in ("shift_x", "shift_y", "shift_z")],
        axis=1,
    )
    if (
        np.any(eu < 0)
        or np.any(eu >= 1200)
        or np.any(ev < 0)
        or np.any(ev >= 1200)
        or np.any(eu >= ev)
    ):
        raise Panel114MarksError("association_edge_endpoints_invalid")
    edge_indices: dict[int, np.ndarray] = {}
    if len(ef):
        order = np.argsort(ef, kind="mergesort")
        ef, eu, ev, es = ef[order], eu[order], ev[order], es[order]
        values, starts = np.unique(ef, return_index=True)
        stops = np.r_[starts[1:], len(ef)]
        edge_indices = {
            int(value): np.arange(start, stop, dtype=np.int64)
            for value, start, stop in zip(values, starts, stops)
        }

    component_marks: list[dict[str, Any]] = []
    frame_marks: list[dict[str, Any]] = []
    for frame_idx in frame_ids:
        fi = frame_pos[int(frame_idx)]
        frame = frame_rows[fi]
        components = sorted(
            components_by_frame[int(frame_idx)],
            key=lambda row: int(row["cluster_id"]),
        )
        cluster_assign = mc[fi]
        component_ids = {int(row["cluster_id"]) for row in components}
        if set(np.unique(cluster_assign).tolist()) != component_ids:
            raise Panel114MarksError(f"component_membership_partition_drift:{frame_idx}")
        finite_components = [
            row for row in components if int(row["winding_rank"]) == 0
        ]
        selected = (
            sorted(
                finite_components,
                key=lambda row: (-int(row["n_molecules"]), int(row["cluster_id"])),
            )[0]
            if finite_components
            else None
        )
        selected_id = None if selected is None else int(selected["cluster_id"])
        primary_support = bool(
            frame["layer"] == "main"
            and not bool(frame["is_qc"])
            and str(frame["system_topology_state_raw"]) == "F"
            and persistent[int(frame_idx)]["F5"]
        )

        frame_edge_idx = edge_indices.get(int(frame_idx), np.empty(0, dtype=np.int64))
        edge_clusters = (
            cluster_assign[eu[frame_edge_idx]]
            if len(frame_edge_idx)
            else np.empty(0, dtype=np.int64)
        )
        selected_primary_computable = False
        selected_primary_measurement_eligible = False
        for component in components:
            cluster_id = int(component["cluster_id"])
            rank = int(component["winding_rank"])
            members = np.flatnonzero(cluster_assign == cluster_id).astype(np.int64)
            if len(members) != int(component["n_molecules"]):
                raise Panel114MarksError("component_member_count_mismatch")
            common = {
                "run": str(frame["run"]),
                "sequence": str(frame["sequence"]),
                "replicate": str(frame["replicate"]),
                "frame_idx": int(frame_idx),
                "planned_time_ps": int(frame["planned_time_ps"]),
                "layer": str(frame["layer"]),
                "is_qc": bool(frame["is_qc"]),
                "system_topology_state_raw": str(frame["system_topology_state_raw"]),
                "cluster_id": cluster_id,
                "n_molecules": int(len(members)),
                "is_largest_overall": bool(component["is_largest"]),
                "is_selected_largest_finite": bool(cluster_id == selected_id),
                "winding_rank": rank,
                "is_finite": bool(rank == 0),
                "persistent_F_5ns": bool(persistent[int(frame_idx)]["F5"]),
                "persistent_F_10ns": bool(persistent[int(frame_idx)]["F10"]),
                "primary_support_frame": primary_support,
            }
            if rank != 0:
                for representation in REPRESENTATION_MAP.values():
                    component_marks.append(
                        {
                            **common,
                            "representation": representation,
                            "unwrap_status": "not_applicable_nonfinite_topology",
                            "measurement_analysis_eligible": False,
                            "gate1_frame_eligible": False,
                            **_null_metrics(
                                "NA_topology_for_finite_object_metric"
                            ),
                        }
                    )
                continue

            select_edges = frame_edge_idx[edge_clusters == cluster_id]
            component_edges = [
                (int(eu[index]), int(ev[index]), es[index])
                for index in select_edges
            ]
            lattice = component_lattice_offsets(
                members.tolist(), component_edges, expected_rank=0
            )
            bead_mask = np.isin(molecule_ids, members)
            bead_index = np.flatnonzero(bead_mask)
            lattice_bead = np.vstack(
                [lattice[int(mid)] for mid in molecule_ids[bead_index]]
            )
            positions = (
                wrapped[fi, bead_index]
                + (image[fi, bead_index] + lattice_bead) @ boxes[fi]
            )
            if not np.all(np.isfinite(positions)):
                raise Panel114MarksError("unwrapped_component_nonfinite")
            cluster_result = MM.compute_cluster_marks(
                positions,
                molecule_ids[bead_index],
                bead_names[bead_index].tolist(),
                masses[bead_index],
            )
            if int(cluster_result["n_molecules"]) != len(members):
                raise Panel114MarksError("marks_n_molecules_mismatch")
            for core_name, representation in REPRESENTATION_MAP.items():
                flattened = _flatten_shape(
                    cluster_result["representations"][core_name]
                )
                measurement_eligible = bool(
                    cluster_result["analysis_eligible"]
                    and flattened["measurement_computable"]
                )
                gate1_eligible = bool(
                    primary_support
                    and cluster_id == selected_id
                    and measurement_eligible
                )
                component_marks.append(
                    {
                        **common,
                        "representation": representation,
                        "unwrap_status": "ok",
                        "measurement_analysis_eligible": measurement_eligible,
                        "gate1_frame_eligible": gate1_eligible,
                        **flattened,
                    }
                )
                if (
                    cluster_id == selected_id
                    and representation == PRIMARY_REPRESENTATION
                ):
                    selected_primary_computable = bool(
                        flattened["measurement_computable"]
                    )
                    selected_primary_measurement_eligible = measurement_eligible

        reason = ""
        if bool(frame["is_qc"]):
            reason = "qc_not_analysis"
        elif str(frame["layer"]) != "main":
            reason = "extension_sensitivity_only"
        elif str(frame["system_topology_state_raw"]) == "P":
            reason = "P_topology_outside_finite_primary"
        elif str(frame["system_topology_state_raw"]) != "F":
            reason = "not_in_F_support"
        elif not persistent[int(frame_idx)]["F5"]:
            reason = "F_not_persistent_5ns"
        elif selected_id is None:
            reason = "no_finite_component"
        elif not selected_primary_computable:
            reason = "selected_primary_not_computable"
        elif not selected_primary_measurement_eligible:
            reason = "selected_component_fewer_than_4_molecules"
        frame_marks.append(
            {
                "schema": FRAME_SCHEMA,
                "run": str(frame["run"]),
                "sequence": str(frame["sequence"]),
                "replicate": str(frame["replicate"]),
                "frame_idx": int(frame_idx),
                "planned_time_ps": int(frame["planned_time_ps"]),
                "layer": str(frame["layer"]),
                "is_qc": bool(frame["is_qc"]),
                "system_topology_state_raw": str(frame["system_topology_state_raw"]),
                "persistent_F_5ns": bool(persistent[int(frame_idx)]["F5"]),
                "persistent_F_10ns": bool(persistent[int(frame_idx)]["F10"]),
                "selected_largest_finite_cluster_id": selected_id,
                "primary_support_frame": primary_support,
                "primary_measurement_computable": selected_primary_computable,
                "primary_measurement_analysis_eligible": (
                    selected_primary_measurement_eligible
                ),
                "primary_mark_eligible": bool(
                    primary_support and selected_primary_measurement_eligible
                ),
                "primary_ineligibility_reason": reason,
            }
        )
    return component_marks, frame_marks


def _environment() -> dict[str, str]:
    import scipy
    import pyarrow

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pyarrow": pyarrow.__version__,
    }


def derive_run_marks(
    *,
    raw_shard_dir: str,
    out_root: str,
    contract_path: str,
) -> dict[str, Any]:
    started = time.monotonic()
    source = Path(raw_shard_dir).resolve()
    out = Path(out_root).resolve()
    contract_file = Path(contract_path).resolve()
    if not source.is_dir() or not contract_file.is_file():
        raise Panel114MarksError("source_or_contract_missing")
    source_pass = _validate_source_pass(source)
    contract, contract_sha = _validate_contract(contract_file)
    run_shard_name = source.name
    final = out / run_shard_name
    if final.exists():
        raise FileExistsError(f"marks_output_exists:{final}")
    out.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{run_shard_name}.building.", dir=out)
    )
    committed = False
    try:
        tables = _load_tables(source)
        component_marks, frame_marks = derive_tables(tables)
        expected_components = int(source_pass["n_component_rows"])
        if (
            len(component_marks) != expected_components * len(REPRESENTATION_MAP)
            or len(frame_marks) != int(source_pass["n_frames"])
        ):
            raise Panel114MarksError("derived_row_count_mismatch")

        component_path = staging / "component_marks.parquet"
        frame_path = staging / "frame_mark_eligibility.parquet"
        pq.write_table(
            pa.Table.from_pylist(component_marks),
            component_path,
            compression="zstd",
        )
        pq.write_table(
            pa.Table.from_pylist(frame_marks),
            frame_path,
            compression="zstd",
        )
        if (
            pq.ParquetFile(component_path).metadata.num_rows
            != len(component_marks)
            or pq.ParquetFile(frame_path).metadata.num_rows != len(frame_marks)
        ):
            raise Panel114MarksError("write_readback_row_count_mismatch")

        source_shas = {
            "panel114_marks": _sha256_file(__file__),
            "morphology_marks": _sha256_file(MM.__file__),
            "martini21_mass_map": _sha256_file(MASS.__file__),
            "association_contract": _sha256_file(A.__file__),
        }
        artifact_inventory = [
            {
                "name": path.name,
                "size_bytes": path.stat().st_size,
                "sha256": _sha256_file(path),
            }
            for path in sorted((component_path, frame_path))
        ]
        # across PyArrow versions identical Parquet bytes are not required; numerical reproduction is checked with a very small,
        # fixed-order digest of the selected component science rows. The full component assets are still bound by file SHA.
        selected_science_rows = [
            {
                key: row.get(key)
                for key in (
                    "run",
                    "frame_idx",
                    "planned_time_ps",
                    "layer",
                    "system_topology_state_raw",
                    "cluster_id",
                    "n_molecules",
                    "representation",
                    "persistent_F_5ns",
                    "persistent_F_10ns",
                    "measurement_analysis_eligible",
                    "gate1_frame_eligible",
                    "rg2_nm2",
                    "relative_asphericity",
                    "relative_acylindricity",
                    "relative_shape_anisotropy_kappa2",
                    "central_occupancy_3d_raw",
                    "central_occupancy_perp_raw",
                )
            }
            for row in component_marks
            if bool(row["is_selected_largest_finite"])
        ]
        manifest = {
            "schema": SCHEMA,
            "status": SHARD_STATUS,
            "passed": True,
            "contract_sha256": contract_sha,
            "contract_status": contract["status"],
            "run_shard_name": run_shard_name,
            "run": str(source_pass["run"]),
            "sequence": str(source_pass["sequence"]),
            "replicate": str(source_pass["replicate"]),
            "source_plan_id": str(source_pass["plan_id"]),
            "source_PASS_sha256": _sha256_file(source / "PASS.json"),
            "source_artifact_digest": str(source_pass["artifact_digest"]),
            "n_frames": len(frame_marks),
            "n_component_rows": expected_components,
            "n_component_mark_rows": len(component_marks),
            "n_primary_mark_eligible_frames": sum(
                int(row["primary_mark_eligible"]) for row in frame_marks
            ),
            "n_primary_measurement_computable_frames": sum(
                int(row["primary_measurement_computable"]) for row in frame_marks
            ),
            "primary_representation": PRIMARY_REPRESENTATION,
            "selected_science_row_count": len(selected_science_rows),
            "selected_science_exact_float_digest_environment_bound": A.canonical_digest(
                selected_science_rows
            ),
            "cross_environment_reproduction": contract[
                "cross_environment_reproduction"
            ],
            "source_shas": source_shas,
            "environment": _environment(),
            "artifact_inventory": artifact_inventory,
            "artifact_digest": A.canonical_digest(artifact_inventory),
            "wall_seconds": time.monotonic() - started,
        }
        manifest_path = staging / "manifest.json"
        with open(manifest_path, "xb") as handle:
            handle.write(_canonical_bytes(manifest))
            handle.flush()
            os.fsync(handle.fileno())
        pass_record = {
            **manifest,
            "manifest_sha256": _sha256_file(manifest_path),
            "result_digest": A.canonical_digest(manifest),
        }
        with open(staging / "PASS.json", "xb") as handle:
            handle.write(_canonical_bytes(pass_record))
            handle.flush()
            os.fsync(handle.fileno())
        os.rename(staging, final)
        committed = True
        return pass_record
    finally:
        if not committed and staging.exists():
            shutil.rmtree(staging)


def derive_shard(
    *,
    shard_dir: str,
    output_dir: str,
    contract_path: str,
) -> dict[str, Any]:
    """Compatibility wrapper for an explicit final output directory."""
    final = Path(output_dir).resolve()
    if final.name != Path(shard_dir).resolve().name:
        raise Panel114MarksError("output_dir_name_must_match_raw_shard_name")
    return derive_run_marks(
        raw_shard_dir=shard_dir,
        out_root=str(final.parent),
        contract_path=contract_path,
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw-shard-dir", required=True)
    parser.add_argument("--out-root", required=True)
    parser.add_argument("--contract", required=True)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    result = derive_run_marks(
        raw_shard_dir=args.raw_shard_dir,
        out_root=args.out_root,
        contract_path=args.contract,
    )
    print(
        json.dumps(
            {
                "status": result["status"],
                "run": result["run"],
                "n_frames": result["n_frames"],
                "n_component_mark_rows": result["n_component_mark_rows"],
                "n_primary_mark_eligible_frames": result[
                    "n_primary_mark_eligible_frames"
                ],
                "result_digest": result["result_digest"],
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
