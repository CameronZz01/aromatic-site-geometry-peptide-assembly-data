#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Minimal association, D/F/P and dwell contract kernel for Gate 0c / Gate 1.

This module deliberately does not modify the already frozen ``morphology_engine_v21``. It reuses
``PeriodicCoordinates`` and fixed-s winding, and only adds one layer of result-blind semantics:

* ``G_prox``: any bead contact within 0.600 nm, permanently used only for ⑦A compatibility/QC;
* ``G_assoc`` primary rule: maximum matching number of the intermolecular contact bipartite graph within 0.600 nm >= 2;
* sole fallback: maximum matching number >= 2 after projecting the bead contacts onto residue pairs.

Here association is an [operational geometric definition] at the Martini contact scale, not free-energy
binding, gelation or mature morphology. Martini types and the force-field SHA belong to provenance; v0.1 does not
filter edges post hoc by epsilon/type.

The static matched null only calibrates per-frame geometric rarity:

* whether the P-null is degenerate;
* whether the largest associated component of non-P frames exceeds the sequence-null.

It cannot calibrate the time-correlated run-level false persistent-event rate. dwell is a separately preregistered operational definition,
applied only once after the raw state sequence, without overwriting the raw states.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import hashlib
import json
import math
import os
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import beta

import morphology_engine_v21 as _E


SCHEMA = "association-dfp-contract-v0.1"
VERSION = "2026-07-26"
PROX_CUTOFF_NM = 0.600
PRIMARY_RULE = "bead_disjoint_matching_ge_2"
BACKUP_RULE = "residue_disjoint_matching_ge_2"
RULES = (PRIMARY_RULE, BACKUP_RULE)


class AssociationContractError(RuntimeError):
    """fail-hard when the contract, the inputs or the support domain are not satisfied."""


def sha256_file(path: os.PathLike[str] | str, chunk_size: int = 8 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            block = handle.read(chunk_size)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def canonical_digest(value: Any) -> str:
    payload = json.dumps(
        value, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _section_name(line: str) -> str | None:
    stripped = line.strip()
    if stripped.startswith("[") and stripped.endswith("]"):
        return stripped[1:-1].strip().lower()
    return None


def parse_martini_nonbond_params(
    path: os.PathLike[str] | str,
) -> dict[tuple[str, str], dict[str, float]]:
    """Parse C6/C12, sigma and epsilon of GROMACS ``[ nonbond_params ]``.

    GROMACS Martini 2.1 uses ``C12/r^12 - C6/r^6``, so
    ``sigma=(C12/C6)^(1/6)``, ``epsilon=C6^2/(4*C12)``. The parsed result is used for
    provenance/support-domain audits; v0.1 does not automatically turn epsilon into an edge-selection degree of freedom.
    """
    section = None
    params: dict[tuple[str, str], dict[str, float]] = {}
    with open(path, "r", encoding="utf-8") as handle:
        for lineno, raw in enumerate(handle, 1):
            body = raw.split(";", 1)[0].strip()
            if not body:
                continue
            maybe = _section_name(body)
            if maybe is not None:
                section = maybe
                continue
            if section != "nonbond_params" or body.startswith("#"):
                continue
            fields = body.split()
            if len(fields) < 5:
                raise AssociationContractError(
                    f"nonbond_row_too_short:line={lineno}"
                )
            left, right = fields[0], fields[1]
            try:
                function = int(fields[2])
                c6 = float(fields[3])
                c12 = float(fields[4])
            except ValueError as exc:
                raise AssociationContractError(
                    f"nonbond_row_invalid:line={lineno}"
                ) from exc
            if function != 1 or not (math.isfinite(c6) and math.isfinite(c12)):
                raise AssociationContractError(
                    f"nonbond_row_unsupported:line={lineno}"
                )
            if c6 <= 0.0 or c12 <= 0.0:
                raise AssociationContractError(
                    f"nonbond_nonpositive_c6_c12:line={lineno}"
                )
            sigma = (c12 / c6) ** (1.0 / 6.0)
            epsilon = c6 * c6 / (4.0 * c12)
            key = tuple(sorted((left, right)))
            row = {
                "c6": c6,
                "c12": c12,
                "sigma_nm": sigma,
                "epsilon_kj_mol": epsilon,
            }
            previous = params.get(key)
            if previous is not None and any(
                not math.isclose(previous[name], row[name], rel_tol=1e-12)
                for name in row
            ):
                raise AssociationContractError(
                    f"nonbond_duplicate_conflict:{key}:line={lineno}"
                )
            params[key] = row
    if not params:
        raise AssociationContractError("nonbond_params_empty")
    return params


def validate_type_coverage(
    martini_types: Sequence[str],
    params: Mapping[tuple[str, str], Mapping[str, float]],
) -> None:
    types = sorted(set(str(value) for value in martini_types))
    if any(not value for value in types):
        raise AssociationContractError("empty_martini_type")
    missing = [
        (left, right)
        for i, left in enumerate(types)
        for right in types[i:]
        if tuple(sorted((left, right))) not in params
    ]
    if missing:
        raise AssociationContractError(
            f"nonbond_type_pairs_missing:{missing[:8]}:n={len(missing)}"
        )


def load_contract(path: os.PathLike[str] | str) -> dict[str, Any]:
    with open(path, "r", encoding="utf-8") as handle:
        contract = json.load(handle)
    if contract.get("schema") != SCHEMA:
        raise AssociationContractError("contract_schema_mismatch")
    if contract.get("status") not in {
        "DRAFT_PENDING_GATE0C",
        "FROZEN_GATE0C_PASS",
    }:
        raise AssociationContractError("contract_status_invalid")
    graphs = contract.get("graphs") or {}
    if float(graphs.get("G_prox", {}).get("cutoff_nm", -1)) != PROX_CUTOFF_NM:
        raise AssociationContractError("G_prox_cutoff_mismatch")
    assoc = graphs.get("G_assoc") or {}
    if assoc.get("primary_rule") != PRIMARY_RULE:
        raise AssociationContractError("primary_rule_mismatch")
    if assoc.get("backup_rule") != BACKUP_RULE:
        raise AssociationContractError("backup_rule_mismatch")
    if assoc.get("physical_binding") is not False:
        raise AssociationContractError("physical_binding_must_be_false")
    if float(assoc.get("candidate_contact_cutoff_nm", -1)) != PROX_CUTOFF_NM:
        raise AssociationContractError("association_cutoff_mismatch")
    null = contract.get("matched_static_null") or {}
    if int(null.get("samples_per_sequence", -1)) < 1000:
        raise AssociationContractError("null_samples_below_1000")
    if not isinstance(null.get("null_seed_namespace"), str) or not null[
        "null_seed_namespace"
    ]:
        raise AssociationContractError("null_seed_namespace_missing")
    if null.get("calibrates_temporal_false_event_rate") is not False:
        raise AssociationContractError("static_null_temporal_claim_forbidden")
    if not isinstance(null.get("generator_version_exact"), str) or not null[
        "generator_version_exact"
    ]:
        raise AssociationContractError("null_generator_version_missing")
    if not (
        math.isfinite(float(null.get("box_roundtrip_tolerance_nm", math.nan)))
        and 0.0 < float(null["box_roundtrip_tolerance_nm"]) <= 0.001
    ):
        raise AssociationContractError("null_box_roundtrip_tolerance_invalid")
    persistence = contract.get("state_persistence") or {}
    if persistence.get("edge_persistence") is not False:
        raise AssociationContractError("edge_persistence_forbidden")
    if persistence.get("gap_bridge") is not False:
        raise AssociationContractError("gap_bridge_forbidden")
    if persistence.get("majority_vote") is not False:
        raise AssociationContractError("majority_vote_forbidden")
    return contract


def _max_bipartite_matching_size(edges: Iterable[tuple[int, int]]) -> int:
    adjacency: dict[int, set[int]] = defaultdict(set)
    for left, right in set((int(a), int(b)) for a, b in edges):
        adjacency[left].add(right)
    matched_right: dict[int, int] = {}

    def augment(left: int, seen: set[int]) -> bool:
        for right in sorted(adjacency[left]):
            if right in seen:
                continue
            seen.add(right)
            owner = matched_right.get(right)
            if owner is None or augment(owner, seen):
                matched_right[right] = left
                return True
        return False

    count = 0
    for left in sorted(adjacency):
        if augment(left, set()):
            count += 1
    return count


@dataclass(frozen=True)
class ContactEvidence:
    bead_left: int
    bead_right: int
    residue_left: int
    residue_right: int
    type_left: str
    type_right: str
    distance_nm: float
    shift: tuple[int, int, int]


def _rule_matching_size(
    contacts: Sequence[ContactEvidence], rule: str
) -> int:
    if rule == PRIMARY_RULE:
        return _max_bipartite_matching_size(
            (row.bead_left, row.bead_right) for row in contacts
        )
    if rule == BACKUP_RULE:
        return _max_bipartite_matching_size(
            (row.residue_left, row.residue_right) for row in contacts
        )
    raise AssociationContractError(f"association_rule_unknown:{rule}")


def build_association_frame(
    pc: _E.PeriodicCoordinates,
    martini_types: Sequence[str],
    residue_indices: Sequence[int],
    *,
    rule: str = PRIMARY_RULE,
    cutoff_nm: float = PROX_CUTOFF_NM,
) -> dict[str, Any]:
    """Build ``G_assoc`` from the same frame and compute the fixed-s winding.

    An edge between molecule nodes is built only when the contact bipartite graph satisfies the frozen matching rule. All
    qualifying bead contacts of one molecule pair must give the same corrected shift; otherwise the unique-image support domain is violated,
    fail-hard; never pick one edge and continue.
    """
    if rule not in RULES:
        raise AssociationContractError(f"association_rule_unknown:{rule}")
    if not (math.isfinite(cutoff_nm) and 0.0 < cutoff_nm <= PROX_CUTOFF_NM):
        raise AssociationContractError("association_cutoff_outside_frozen_support")
    if not isinstance(pc, _E.PeriodicCoordinates) or not pc.is_usable():
        reason = getattr(pc, "reason_code", "unusable_periodic_coordinates")
        return {
            "status": "NA_technical",
            "frame_reason_code": reason or "unusable_periodic_coordinates",
        }

    wrapped = np.asarray(pc.wrapped_nm, dtype=float)
    offsets = np.asarray(pc.image_offsets_int, dtype=int)
    molecule_ids = np.asarray(pc.molecule_ids)
    bead_types = np.asarray(martini_types, dtype=object)
    residues = np.asarray(residue_indices)
    nbeads = len(wrapped)
    if not (
        len(offsets)
        == len(molecule_ids)
        == len(bead_types)
        == len(residues)
        == nbeads
    ):
        raise AssociationContractError("association_registry_length_mismatch")
    if any(not isinstance(value, str) or not value for value in bead_types.tolist()):
        raise AssociationContractError("association_empty_martini_type")
    if not np.issubdtype(residues.dtype, np.integer):
        if not np.allclose(residues, np.round(residues)):
            raise AssociationContractError("association_noninteger_residue_index")
        residues = np.round(residues).astype(int)
    if np.any(residues <= 0):
        raise AssociationContractError("association_nonpositive_residue_index")

    molecule_index, molecule_labels = _E._bead_mol_index(molecule_ids)
    nmol = int(len(molecule_labels))
    box = np.asarray(pc.box_lengths_nm, dtype=float)
    pairs = cKDTree(wrapped, boxsize=box).query_pairs(
        r=float(cutoff_nm), output_type="ndarray"
    )
    contacts_by_pair: dict[tuple[int, int], list[ContactEvidence]] = defaultdict(list)
    if len(pairs):
        left = pairs[:, 0]
        right = pairs[:, 1]
        cross = molecule_index[left] != molecule_index[right]
        for bead_a, bead_b in zip(left[cross].tolist(), right[cross].tolist()):
            delta = wrapped[bead_b] - wrapped[bead_a]
            q = np.round(delta / box).astype(int)
            mic = delta - box * q
            distance = float(np.linalg.norm(mic))
            # cKDTree's boundary contract is uniformly <=; points beyond the ULP must not be admitted a second time.
            if distance > float(cutoff_nm):
                continue
            shift = offsets[bead_a] - offsets[bead_b] - q
            mol_a = int(molecule_index[bead_a])
            mol_b = int(molecule_index[bead_b])
            if mol_a < mol_b:
                key = (mol_a, mol_b)
                evidence = ContactEvidence(
                    int(bead_a), int(bead_b),
                    int(residues[bead_a]), int(residues[bead_b]),
                    str(bead_types[bead_a]), str(bead_types[bead_b]),
                    distance, tuple(int(x) for x in shift),
                )
            else:
                key = (mol_b, mol_a)
                evidence = ContactEvidence(
                    int(bead_b), int(bead_a),
                    int(residues[bead_b]), int(residues[bead_a]),
                    str(bead_types[bead_b]), str(bead_types[bead_a]),
                    distance, tuple(int(-x) for x in shift),
                )
            contacts_by_pair[key].append(evidence)

    association_edges: list[tuple[int, int, tuple[int, int, int]]] = []
    qualifying_contact_count = 0
    max_matching_by_pair: dict[tuple[int, int], int] = {}
    for key in sorted(contacts_by_pair):
        rows = contacts_by_pair[key]
        shifts = {row.shift for row in rows}
        if len(shifts) != 1:
            raise AssociationContractError(
                f"association_pair_shift_inconsistent:{key}:{sorted(shifts)}"
            )
        matching_size = _rule_matching_size(rows, rule)
        max_matching_by_pair[key] = matching_size
        if matching_size >= 2:
            association_edges.append((key[0], key[1], next(iter(shifts))))
            qualifying_contact_count += len(rows)

    if association_edges:
        eu = np.asarray([edge[0] for edge in association_edges], dtype=int)
        ev = np.asarray([edge[1] for edge in association_edges], dtype=int)
        adjacency = csr_matrix(
            (np.ones(len(eu) * 2), (np.r_[eu, ev], np.r_[ev, eu])),
            shape=(nmol, nmol),
        )
        n_components, labels = connected_components(adjacency, directed=False)
    else:
        n_components = nmol
        labels = np.arange(nmol, dtype=int)

    edges_by_component: dict[int, list[tuple[int, int, tuple[int, int, int]]]] = (
        defaultdict(list)
    )
    for edge in association_edges:
        edges_by_component[int(labels[edge[0]])].append(edge)

    components = []
    for component_id in range(int(n_components)):
        members = sorted(int(x) for x in np.where(labels == component_id)[0])
        rank, generators, axis = _E._winding(
            edges_by_component.get(component_id, [])
        )
        components.append(
            {
                "component_id": component_id,
                "members": members,
                "n_molecules": len(members),
                "rank": int(rank),
                "axis": sorted(int(value) for value in axis),
                "generators": [list(value) for value in generators],
                "edge_multiset": sorted(
                    edges_by_component.get(component_id, [])
                ),
            }
        )
    sizes = np.bincount(labels, minlength=max(nmol, 1))
    largest_n = int(sizes.max()) if nmol else 0
    max_rank = max((row["rank"] for row in components), default=0)
    return {
        "status": "ok",
        "frame_reason_code": "",
        "association_rule": rule,
        "candidate_contact_cutoff_nm": float(cutoff_nm),
        "n_molecules": int(nmol),
        "n_candidate_molecule_pairs": len(contacts_by_pair),
        "n_association_edges": len(association_edges),
        "n_qualifying_raw_contacts": int(qualifying_contact_count),
        "n_clusters": int(n_components),
        "largest_n": largest_n,
        "largest_frac": largest_n / nmol if nmol else math.nan,
        "max_winding_rank": int(max_rank),
        "P_assoc_raw": int(max_rank > 0),
        "components": components,
        "association_edges": sorted(association_edges),
        "matching_size_digest": canonical_digest(
            [
                [list(key), max_matching_by_pair[key]]
                for key in sorted(max_matching_by_pair)
            ]
        ),
    }


def clopper_pearson_upper(
    positives: int, total: int, confidence: float = 0.95
) -> float:
    positives = int(positives)
    total = int(total)
    if not (0 <= positives <= total and total > 0):
        raise AssociationContractError("clopper_pearson_counts_invalid")
    if not 0.0 < confidence < 1.0:
        raise AssociationContractError("clopper_pearson_confidence_invalid")
    if positives == total:
        return 1.0
    return float(beta.ppf(confidence, positives + 1, total - positives))


def geometric_exceedance_p(
    observed_largest_n: int, null_largest_n: Sequence[int]
) -> float:
    """Conservative Monte-Carlo exceedance: ties are counted in the tail, avoiding quantile interpolation drift."""
    observed = int(observed_largest_n)
    null = np.asarray(null_largest_n)
    if null.ndim != 1 or len(null) == 0:
        raise AssociationContractError("null_largest_n_empty")
    if not np.issubdtype(null.dtype, np.integer):
        if not np.allclose(null, np.round(null)):
            raise AssociationContractError("null_largest_n_noninteger")
        null = np.round(null).astype(int)
    if observed <= 0 or np.any(null <= 0):
        raise AssociationContractError("largest_n_nonpositive")
    return float((1 + np.count_nonzero(null >= observed)) / (len(null) + 1))


def derive_raw_state(
    frame: Mapping[str, Any],
    null_largest_n: Sequence[int],
    *,
    null_rule: str,
    p_assoc_enabled: bool,
    f_alpha: float = 0.01,
) -> dict[str, Any]:
    if frame.get("status") != "ok":
        return {
            "state_raw": "NA_technical",
            "state_reason": frame.get("frame_reason_code", "frame_not_ok"),
            "p_geom": None,
        }
    if null_rule not in RULES:
        raise AssociationContractError(f"null_rule_unknown:{null_rule}")
    if frame.get("association_rule") != null_rule:
        raise AssociationContractError(
            "frame_null_rule_mismatch:"
            f"{frame.get('association_rule')}!={null_rule}"
        )
    p_geom = geometric_exceedance_p(
        int(frame["largest_n"]), null_largest_n
    )
    if p_assoc_enabled and int(frame["P_assoc_raw"]) == 1:
        state = "P"
    elif p_geom <= float(f_alpha):
        state = "F"
    else:
        state = "D"
    return {"state_raw": state, "state_reason": "", "p_geom": p_geom}


def select_global_rule(
    primary_counts: Mapping[str, tuple[int, int]],
    backup_counts: Mapping[str, tuple[int, int]],
    *,
    max_upper: float = 0.01,
    confidence: float = 0.95,
) -> dict[str, Any]:
    """Only [uniform across all 38] primary→fallback is allowed; per-sequence choice is forbidden."""
    if set(primary_counts) != set(backup_counts) or not primary_counts:
        raise AssociationContractError("rule_selection_sequence_set_mismatch")

    def evaluate(counts: Mapping[str, tuple[int, int]]) -> dict[str, float]:
        return {
            sequence: clopper_pearson_upper(
                positives, total, confidence=confidence
            )
            for sequence, (positives, total) in sorted(counts.items())
        }

    primary_upper = evaluate(primary_counts)
    backup_upper = evaluate(backup_counts)
    if all(value <= max_upper for value in primary_upper.values()):
        selected = PRIMARY_RULE
        p_enabled = True
        reason = "primary_pass"
    elif all(value <= max_upper for value in backup_upper.values()):
        selected = BACKUP_RULE
        p_enabled = True
        reason = "primary_failed_global_backup_pass"
    else:
        selected = PRIMARY_RULE
        p_enabled = False
        reason = "primary_and_backup_failed_P_assoc_NO_GO"
    return {
        "selected_rule": selected,
        "P_assoc_enabled": p_enabled,
        "selection_reason": reason,
        "primary_cp_upper_by_sequence": primary_upper,
        "backup_cp_upper_by_sequence": backup_upper,
    }


def qualifying_state_episodes(
    times_ps: Sequence[float],
    states: Sequence[str],
    *,
    target_state: str,
    dwell_ps: float,
    expected_step_ps: float,
    time_tolerance_ps: float = 0.5,
) -> list[dict[str, Any]]:
    """Find consecutive raw-state episodes; no gap filling, no voting, no overwriting of raw.

    ``duration_ps=end_time-start_time``, so a 5 ns dwell on the 1 ns grid needs at least 6
    consecutive observation points. An NA or a time gap breaks the episode directly.
    """
    times = np.asarray(times_ps, dtype=float)
    states = list(states)
    if len(times) != len(states) or len(times) == 0:
        raise AssociationContractError("state_series_length_invalid")
    if not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise AssociationContractError("state_series_time_invalid")
    if target_state not in {"F", "P"}:
        raise AssociationContractError("target_state_invalid")
    if not (
        math.isfinite(dwell_ps)
        and math.isfinite(expected_step_ps)
        and dwell_ps > 0
        and expected_step_ps > 0
    ):
        raise AssociationContractError("dwell_or_step_invalid")

    if not math.isfinite(time_tolerance_ps) or time_tolerance_ps < 0:
        raise AssociationContractError("time_tolerance_invalid")

    episodes: list[dict[str, Any]] = []

    def finalize(start: int | None, end: int) -> None:
        if start is None or end < start:
            return
        duration = float(times[end] - times[start])
        if duration + time_tolerance_ps >= dwell_ps:
            detection = start
            while (
                detection <= end
                and times[detection] - times[start] + time_tolerance_ps
                < dwell_ps
            ):
                detection += 1
            episodes.append(
                {
                    "state": target_state,
                    "start_index": start,
                    "end_index": end,
                    "onset_time_ps": float(times[start]),
                    "detection_time_ps": float(times[detection]),
                    "duration_ps": duration,
                    "starts_at_first_observation": bool(start == 0),
                }
            )

    start: int | None = None
    for index, state in enumerate(states):
        if index > 0:
            contiguous = (
                abs(
                    (times[index] - times[index - 1]) - expected_step_ps
                )
                <= time_tolerance_ps
            )
            if not contiguous:
                # a gap must first seal the left episode before starting the right one; the old implementation silently dropped
                # a valid episode that reached dwell exactly before the gap.
                finalize(start, index - 1)
                start = None
        if state == target_state:
            if start is None:
                start = index
        else:
            finalize(start, index - 1)
            start = None
    finalize(start, len(states) - 1)
    return episodes


def summarize_first_passage(
    times_ps: Sequence[float],
    states: Sequence[str],
    *,
    target_state: str,
    dwell_ps: float,
    expected_step_ps: float,
    time_tolerance_ps: float = 0.5,
) -> dict[str, Any]:
    """Explicit censoring classification of the first arrival of a persistent state.

    This is not a survival model, only an event ledger that Gate 1 downstream can safely consume:

    * ``observed``: the time grid before detection is complete and has no technical NA;
    * ``left_censored``: the first observation point is already in the final qualifying episode; the true onset is unknown;
    * ``right_censored``: no qualifying episode observed in the complete window; never written as ``absent``;
    * ``not_estimable_gap``: a time gap/technical NA before detection (or anywhere in a window without events),
      the event occurring in the gap cannot be excluded; it must not be disguised as an exact first-passage or ordinary right censoring.
    """
    times = np.asarray(times_ps, dtype=float)
    state_list = list(states)
    episodes = qualifying_state_episodes(
        times,
        state_list,
        target_state=target_state,
        dwell_ps=dwell_ps,
        expected_step_ps=expected_step_ps,
        time_tolerance_ps=time_tolerance_ps,
    )
    valid_states = {"D", "F", "P"}
    invalid_state = np.asarray(
        [state not in valid_states for state in state_list], dtype=bool
    )
    discontinuity = np.zeros(len(times), dtype=bool)
    if len(times) > 1:
        discontinuity[1:] = (
            np.abs(np.diff(times) - expected_step_ps) > time_tolerance_ps
        )

    base = {
        "target_state": target_state,
        "dwell_ps": float(dwell_ps),
        "expected_step_ps": float(expected_step_ps),
        "onset_time_ps": None,
        "detection_time_ps": None,
        "censor_time_ps": None,
        "observed_episode_start_time_ps": None,
        "onset_is_left_censored": False,
        "has_gap_or_NA_before_resolution": False,
    }
    if episodes:
        first = episodes[0]
        start = int(first["start_index"])
        gap_before = bool(
            np.any(discontinuity[: start + 1])
            or np.any(invalid_state[:start])
        )
        if gap_before:
            return {
                **base,
                "event_status": "not_estimable_gap",
                "has_gap_or_NA_before_resolution": True,
                "candidate_episode": first,
            }
        if start == 0:
            return {
                **base,
                "event_status": "left_censored",
                "detection_time_ps": float(first["detection_time_ps"]),
                "observed_episode_start_time_ps": float(
                    first["onset_time_ps"]
                ),
                "onset_is_left_censored": True,
            }
        return {
            **base,
            "event_status": "observed",
            "onset_time_ps": float(first["onset_time_ps"]),
            "detection_time_ps": float(first["detection_time_ps"]),
            "observed_episode_start_time_ps": float(first["onset_time_ps"]),
        }

    gap_any = bool(np.any(discontinuity) or np.any(invalid_state))
    if gap_any:
        return {
            **base,
            "event_status": "not_estimable_gap",
            "has_gap_or_NA_before_resolution": True,
        }
    return {
        **base,
        "event_status": "right_censored",
        "censor_time_ps": float(times[-1]),
    }
