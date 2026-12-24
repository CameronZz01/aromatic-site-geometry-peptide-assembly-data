#!/usr/bin/env python3
"""Shape marks per frame in the late window (300-600 ns)."""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import morphology_engine_v21 as E
import box_dmol_audit as BD
import association_contract as A
import morphology_marks as MM
from panel114_marks import (
    component_lattice_offsets, REPRESENTATION_MAP, _flatten_shape, _null_metrics,
)

TIME_TOL_PS = 0.5
F_ALPHA = 0.01
LATE_ORIGIN_PS = 300_500
SLOT_DT_PS = 20.0
BLOCK_PS = 50_000
_REASON = {0: None, 1: 'non_orthorhombic_box', 2: 'half_box_tie_intramolecular',
           3: 'molecule_exceeds_chem_bound'}


class Gate1bLateMarksError(Exception):
    pass


def _null_representations(reason, unwrap_status):
    return {rep: {**_null_metrics(str(reason)),
                  'measurement_analysis_eligible': False,
                  'unwrap_status': str(unwrap_status)}
            for rep in REPRESENTATION_MAP.values()}


def _select_largest_finite(components):
    finite = [c for c in components if int(c['rank']) == 0]
    if not finite:
        return None
    return sorted(finite, key=lambda c: (-int(c['n_molecules']), int(c['component_id'])))[0]


def _selected_component_marks(pc, selected, molecule_ids_compact, bead_names, masses_amu,
                              box_matrix_nm):
    members = [int(m) for m in selected['members']]
    edges = selected['edge_multiset']  # compact (u, v, (sx, sy, sz)) within component
    try:
        lattice = component_lattice_offsets(members, edges, expected_rank=0)
    except Exception as exc:
        raise Gate1bLateMarksError(f'component_lattice_offsets:{exc}') from exc

    member_set = set(members)
    bead_index = np.flatnonzero(
        np.array([int(m) in member_set for m in molecule_ids_compact]))
    if bead_index.size == 0:
        raise Gate1bLateMarksError('selected_component_no_beads')
    lattice_bead = np.vstack([lattice[int(molecule_ids_compact[i])] for i in bead_index])
    positions = (
        np.asarray(pc.wrapped_nm)[bead_index]
        + (np.asarray(pc.image_offsets_int)[bead_index] + lattice_bead)
        @ np.asarray(box_matrix_nm)
    )
    if not np.all(np.isfinite(positions)):
        raise Gate1bLateMarksError('unwrapped_component_nonfinite')

    try:
        cluster = MM.compute_cluster_marks(
            positions,
            np.asarray(molecule_ids_compact)[bead_index],
            [str(bead_names[i]) for i in bead_index],
            np.asarray(masses_amu, dtype=float)[bead_index],
        )
    except MM.MorphologyMarksError as exc:
        raise Gate1bLateMarksError(f'compute_cluster_marks:{exc}') from exc

    if int(cluster['n_molecules']) != len(members):
        raise Gate1bLateMarksError('marks_n_molecules_mismatch')
    return cluster


def _representation_rows(cluster, analysis_eligible):
    rows = {}
    for core_name, rep_label in REPRESENTATION_MAP.items():
        try:
            flat = _flatten_shape(cluster['representations'][core_name])
        except Exception as exc:
            raise Gate1bLateMarksError(f'flatten_shape:{core_name}:{exc}') from exc
        rows[rep_label] = {
            **flat,
            'measurement_analysis_eligible': bool(analysis_eligible
                                                  and flat['measurement_computable']),
            'unwrap_status': 'ok',
        }
    return rows


def _validate_inputs(sp, molecule_ids, martini_types, residue_indices, bead_names,
                     masses_amu, ncopies, bpm):
    n = int(ncopies) * int(bpm)
    if sp.ndim != 2 or tuple(sp.shape) != (n, 3):
        raise Gate1bLateMarksError(f'positions_shape:{tuple(sp.shape)}!=({n},3)')
    for name, arr in (('molecule_ids', molecule_ids), ('martini_types', martini_types),
                      ('residue_indices', residue_indices), ('bead_names', bead_names),
                      ('masses_amu', masses_amu)):
        a = np.asarray(arr)
        if a.ndim != 1 or a.shape[0] != n:
            raise Gate1bLateMarksError(f'registry_shape:{name}:{tuple(a.shape)}!=({n},)')
    compact = E._bead_mol_index(np.asarray(molecule_ids))[0]
    n_mol = (int(compact.max()) + 1) if compact.size else 0
    if n_mol != int(ncopies):
        raise Gate1bLateMarksError(f'molecule_count:{n_mol}!=ncopies={ncopies}')
    counts = np.bincount(compact, minlength=n_mol)
    if not np.all(counts == int(bpm)):
        raise Gate1bLateMarksError(
            f'beads_per_molecule_not_uniform:{sorted(set(int(c) for c in counts))}!=bpm={bpm}')
    m = np.asarray(masses_amu, dtype=float)
    if not (np.all(np.isfinite(m)) and np.all(m > 0.0)):
        raise Gate1bLateMarksError('nonpositive_or_nonfinite_mass')
    if any(not str(b).strip() for b in bead_names):
        raise Gate1bLateMarksError('empty_bead_name')


def classify_late_marks_frame(
    planned_time_ps,
    ts_time_ps,
    box_matrix_nm,
    solute_positions_nm,
    molecule_ids,
    martini_types,
    residue_indices,
    bead_names,
    masses_amu,
    ncopies,
    bpm,
    *,
    selected_rule,
    p_assoc_enabled,
    null_largest_n,
    f_alpha=F_ALPHA,
):
    """One late analysis frame -> a mark row (frame fields + 4 representation sub-rows)."""
    if not (np.isfinite(float(planned_time_ps)) and np.isfinite(float(ts_time_ps))):
        raise Gate1bLateMarksError(
            f'nonfinite_time: planned={planned_time_ps} measured={ts_time_ps}')
    if abs(float(ts_time_ps) - float(planned_time_ps)) > TIME_TOL_PS:
        raise Gate1bLateMarksError(
            f'measured_time_mismatch: planned={planned_time_ps} measured={ts_time_ps}'
        )
    box_matrix_nm = np.asarray(box_matrix_nm, dtype=float)
    sp = np.asarray(solute_positions_nm, dtype=float)
    try:
        offdiag, lengths = BD.check_box_frame(box_matrix_nm)
    except ValueError as e:
        raise Gate1bLateMarksError(f'box_corruption: {e}') from e
    if not np.all(np.isfinite(sp)):
        raise Gate1bLateMarksError('non_finite_coordinate')
    _validate_inputs(sp, molecule_ids, martini_types, residue_indices,
                     bead_names, masses_amu, ncopies, bpm)
    wrapped, _ = BD.canonical_wrap(sp, lengths)
    contour = E.contour_support_bound(int(bpm), lengths)
    if not (contour['cond1_intramolecular'] and contour['cond2_multiimage']):
        raise Gate1bLateMarksError(f'contour_support_domain_violated: {contour}')
    ext = BD.vectorized_extent(wrapped, ncopies, bpm, lengths)
    tie = BD.frame_half_box_tie(wrapped, ncopies, bpm, lengths)
    reason = BD.classify_frame_support(offdiag, tie, float(ext.max()))
    if reason != 0:
        return _na_marks_row(planned_time_ps, ts_time_ps, lengths, _REASON[reason])

    pc = E.from_anchor_mic(wrapped, molecule_ids, box_matrix_nm)
    if not pc.is_usable():
        return _na_marks_row(planned_time_ps, ts_time_ps, lengths,
                             f'pc_{getattr(pc, "reason_code", "NA")}')
    try:
        assoc = A.build_association_frame(pc, martini_types, residue_indices, rule=selected_rule)
    except A.AssociationContractError as exc:
        raise Gate1bLateMarksError(f'association_malformed:{exc}') from exc
    if assoc.get('status') != 'ok':
        return _na_marks_row(planned_time_ps, ts_time_ps, lengths,
                             f'assoc_{assoc.get("frame_reason_code")}')
    try:
        raw = A.derive_raw_state(
            assoc, null_largest_n, null_rule=selected_rule,
            p_assoc_enabled=bool(p_assoc_enabled), f_alpha=float(f_alpha),
        )
    except A.AssociationContractError as exc:
        raise Gate1bLateMarksError(f'derive_raw_state_malformed:{exc}') from exc

    selected = _select_largest_finite(assoc['components'])
    if selected is None:
        selected_id, n_mol, size_eligible = None, 0, False
        reps = _null_representations('no_finite_component', 'not_applicable_no_finite_component')
    else:
        mol_index = E._bead_mol_index(np.asarray(pc.molecule_ids))[0]
        cluster = _selected_component_marks(
            pc, selected, mol_index, bead_names, masses_amu, box_matrix_nm)
        selected_id = int(selected['component_id'])
        n_mol = int(cluster['n_molecules'])
        size_eligible = bool(cluster['analysis_eligible'])  # n_molecules >= 4
        reps = _representation_rows(cluster, size_eligible)

    return {
        'planned_time_ps': int(planned_time_ps), 'measured_time_ps': float(ts_time_ps),
        'box_x_nm': float(lengths[0]), 'box_y_nm': float(lengths[1]), 'box_z_nm': float(lengths[2]),
        'frame_reason_code': '', 'state_raw': str(raw['state_raw']),
        'P_assoc_raw': int(assoc['P_assoc_raw']),
        'G_assoc_largest_fraction': float(assoc['largest_frac']),
        'p_geom': (None if raw.get('p_geom') is None else float(raw['p_geom'])),
        'selected_component_id': selected_id,
        'component_is_finite': bool(selected is not None),
        'selected_n_molecules': int(n_mol),
        'component_size_eligible': bool(size_eligible),
        'representations': reps,
    }


def _na_marks_row(planned_time_ps, ts_time_ps, lengths, reason):
    return {
        'planned_time_ps': int(planned_time_ps), 'measured_time_ps': float(ts_time_ps),
        'box_x_nm': float(lengths[0]), 'box_y_nm': float(lengths[1]), 'box_z_nm': float(lengths[2]),
        'frame_reason_code': str(reason), 'state_raw': 'NA_technical',
        'P_assoc_raw': None, 'G_assoc_largest_fraction': None, 'p_geom': None,
        'selected_component_id': None, 'component_is_finite': False,
        'selected_n_molecules': 0, 'component_size_eligible': False,
        'representations': _null_representations(reason, 'not_applicable_out_of_support'),
    }


def extract_late_marks_run(
    run, sequence, replicate, manifest, frame_reader,
    molecule_ids, martini_types, residue_indices, bead_names, masses_amu,
    ncopies, bpm,
    *, selected_rule, p_assoc_enabled, null_largest_n,
):
    rows = []
    seen_keys = set()
    for a in manifest['analysis_map']:
        ts_time, box_m, sp = frame_reader(a['part_label'], a['source_local_frame_idx'])
        row = classify_late_marks_frame(
            a['planned_time_ps'], ts_time, box_m, sp,
            molecule_ids, martini_types, residue_indices, bead_names, masses_amu, ncopies, bpm,
            selected_rule=selected_rule, p_assoc_enabled=p_assoc_enabled,
            null_largest_n=null_largest_n,
        )
        planned_raw = a['planned_time_ps']
        if float(planned_raw) != int(planned_raw):
            raise Gate1bLateMarksError(f'noninteger_planned_time:{run}:{planned_raw}')
        planned = int(planned_raw)
        if (planned < LATE_ORIGIN_PS or planned > 599_500
                or (planned - LATE_ORIGIN_PS) % 1000 != 0):
            raise Gate1bLateMarksError(f'off_grid_planned_time:{run}:{planned}')
        frame_index = int(planned // SLOT_DT_PS)
        if frame_index in seen_keys:
            raise Gate1bLateMarksError(f'duplicate_frame_index:{run}:{frame_index}')
        seen_keys.add(frame_index)
        row.update(run=run, sequence=sequence, replicate=replicate, layer='extension',
                   part_label=a['part_label'], source_local_frame_idx=a['source_local_frame_idx'],
                   gen=a['gen'], frame_index=frame_index,
                   block_index=int((planned - LATE_ORIGIN_PS) // BLOCK_PS))
        rows.append(row)
    if len(rows) != 300:
        raise Gate1bLateMarksError(f'late_frame_count:{run}:{len(rows)}!=300')
    return rows
