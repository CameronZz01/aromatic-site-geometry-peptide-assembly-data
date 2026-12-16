#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
⑦A C asset layer (2026-07-25) — all 4828 frames as a [compact solute association-coordinate asset] (Parquet, bit-level float64).

Each frame stores wrapped float64 + image offsets int32; the frames Parquet only stores box, time, L4 control quantities and the canonical
count/digest, not the full edges/components/certificate. The complete bundle/certificate of the preregistered guards is a separate external
asset, replayed exactly as a complete object by verify_frame(expected_guard_bundle=...).

Static registry (once per run): molecule_id / bead ordinal / atom index + bead_name + [the true Martini FF type]
  + topology/type-registry source SHA. GRO atom name ≠ Martini type; without a verifiable type registry
  martini_type=None, and production authorization should HOLD.

Capability boundary (hard): sufficient only for solute association geometry at the preregistered time points; no water/ion bridges/velocities/forces/energies, and does not recover contact lifetimes
between trajectory sampling points. A larger cutoff still requires re-verifying the periodic-image support domain; a more complete asset does not authorize post hoc cherry-picking.
"""
import hashlib
import json
import os
import struct

import numpy as np
import pyarrow as pa
import pyarrow.compute as pac
import pyarrow.parquet as pq

import morphology_engine_v21 as E     # noqa: E402
import morphology_pairing as P        # noqa: E402

CUTOFF_NM = E.DEFAULT_CUTOFF_NM
_COMPRESSION = 'zstd'
PC_PAYLOAD_VERSION = 'pc-payload-v1'
SUMMARY_VERSION = 'asset-summary-v1'
_GUARD_STATUSES = frozenset(('ok', 'not_scheduled'))
_CERTIFICATE_STATUSES = frozenset(('ok', 'not_issued'))
_I32 = np.iinfo(np.int32)
_I64 = np.iinfo(np.int64)


def _fail(code):
    raise P.PairingContractError(code)


def _require_columns(tbl, required, table_name):
    missing = sorted(set(required) - set(tbl.column_names))
    if missing:
        _fail(f'asset_{table_name}_missing_columns: {missing}')


def _int64_scalar(value, name):
    if not isinstance(value, (int, np.integer)) or isinstance(value, (bool, np.bool_)):
        _fail(f'{name}_not_integer')
    value = int(value)
    if value < _I64.min or value > _I64.max:
        _fail(f'{name}_int64_overflow')
    return value


def _integer_array(values, name, shape=None):
    arr = np.asarray(values)
    if arr.dtype.kind not in 'iu':
        _fail(f'{name}_not_integer')
    if arr.dtype.kind == 'u' and arr.size and int(arr.max()) > _I64.max:
        _fail(f'{name}_int64_overflow')
    out = np.asarray(arr, dtype=np.int64)
    if shape is not None and out.shape != shape:
        _fail(f'{name}_shape_mismatch: {out.shape} != {shape}')
    return out


def _float64_array(values, name, shape=None):
    arr = np.asarray(values, dtype=np.float64)
    if shape is not None and arr.shape != shape:
        _fail(f'{name}_shape_mismatch: {arr.shape} != {shape}')
    if not np.isfinite(arr).all():
        _fail(f'{name}_nonfinite')
    return arr


def _validate_pc_arrays(wrapped_nm, image_offsets_int, box_matrix_nm, molecule_ids):
    w = _float64_array(wrapped_nm, 'wrapped_nm')
    if w.ndim != 2 or w.shape[1] != 3 or w.shape[0] == 0:
        _fail(f'wrapped_nm_shape_mismatch: {w.shape}')
    n = w.shape[0]
    off = _integer_array(image_offsets_int, 'image_offsets_int', shape=(n, 3))
    if off.size and (int(off.min()) < _I32.min or int(off.max()) > _I32.max):
        _fail('image_offsets_int32_overflow')
    box = _float64_array(box_matrix_nm, 'box_matrix_nm', shape=(3, 3))
    mid = _integer_array(molecule_ids, 'molecule_ids', shape=(n,))
    return w, off, box, mid


def _frame_times(fr):
    if fr.get('planned_time_ps') is None:
        if fr.get('time_ns') is None:
            _fail('asset_missing_planned_time_ps')
        planned = float(fr['time_ns']) * 1000.0
    else:
        planned = float(fr['planned_time_ps'])
    measured = float(fr.get('measured_time_ps', planned))
    residual = float(fr.get('time_residual_ps', measured - planned))
    if not np.isfinite([planned, measured, residual]).all():
        _fail('asset_time_nonfinite')
    expected_residual = measured - planned
    tol = 1e-10 * max(1.0, abs(measured), abs(planned))
    if abs(residual - expected_residual) > tol:
        _fail('asset_time_residual_inconsistent')
    if fr.get('time_ns') is not None and abs(float(fr['time_ns']) * 1000.0 - planned) > tol:
        _fail('asset_time_ns_inconsistent_with_planned_time_ps')
    return planned, measured, residual


def _canonical_array_update(hasher, name, values, dtype):
    arr = np.ascontiguousarray(np.asarray(values, dtype=np.dtype(dtype).newbyteorder('<')))
    label = name.encode('ascii')
    dtype_label = arr.dtype.str.encode('ascii')
    hasher.update(struct.pack('<I', len(label)))
    hasher.update(label)
    hasher.update(struct.pack('<I', len(dtype_label)))
    hasher.update(dtype_label)
    hasher.update(struct.pack('<I', arr.ndim))
    hasher.update(struct.pack('<' + 'Q' * arr.ndim, *arr.shape))
    hasher.update(arr.tobytes(order='C'))


def _canonical_string_update(hasher, name, value):
    label = name.encode('ascii')
    payload = str(value).encode('utf-8')
    hasher.update(struct.pack('<I', len(label)))
    hasher.update(label)
    hasher.update(struct.pack('<Q', len(payload)))
    hasher.update(payload)


def compute_pc_payload_digest(wrapped_nm, image_offsets_int, box_matrix_nm, molecule_ids,
                              run, frame_idx, planned_time_ps, measured_time_ps,
                              time_residual_ps=None):
    """Canonical SHA-256 of the complete PC payload.

    Binds run/frame, planned/measured/residual time, wrapped float64, offsets, box float64 and
    molecule ids; all arrays include dtype/shape and are encoded as little-endian C-order.
    """
    if not isinstance(run, str) or not run:
        _fail('asset_run_invalid')
    fidx = _int64_scalar(frame_idx, 'frame_idx')
    w, off, box, mid = _validate_pc_arrays(
        wrapped_nm, image_offsets_int, box_matrix_nm, molecule_ids)
    planned = float(planned_time_ps)
    measured = float(measured_time_ps)
    residual = measured - planned if time_residual_ps is None else float(time_residual_ps)
    if not np.isfinite([planned, measured, residual]).all():
        _fail('asset_time_nonfinite')
    tol = 1e-10 * max(1.0, abs(measured), abs(planned))
    if abs(residual - (measured - planned)) > tol:
        _fail('asset_time_residual_inconsistent')
    h = hashlib.sha256((PC_PAYLOAD_VERSION + '\0').encode('ascii'))
    _canonical_string_update(h, 'run', run)
    _canonical_array_update(h, 'frame_idx', [fidx], '<i8')
    _canonical_array_update(h, 'planned_time_ps', [planned], '<f8')
    _canonical_array_update(h, 'measured_time_ps', [measured], '<f8')
    _canonical_array_update(h, 'time_residual_ps', [residual], '<f8')
    _canonical_array_update(h, 'wrapped_nm', w, '<f8')
    _canonical_array_update(h, 'image_offsets_int', off, '<i8')
    _canonical_array_update(h, 'box_matrix_nm', box, '<f8')
    _canonical_array_update(h, 'molecule_ids', mid, '<i8')
    return h.hexdigest()


def frame_pc_payload_digest(fr):
    planned, measured, residual = _frame_times(fr)
    return compute_pc_payload_digest(
        fr['wrapped_nm'], fr['image_offsets_int'], fr['box_matrix_nm'], fr['molecule_ids'],
        fr['run'], fr['frame_idx'], planned, measured, residual)


def _canonical_json_digest(domain, value):
    body = json.dumps(P.to_native(value), sort_keys=True, separators=(',', ':'),
                      ensure_ascii=False, allow_nan=False)
    return hashlib.sha256(
        (SUMMARY_VERSION + '\0' + domain + '\0').encode('utf-8') + body.encode('utf-8')
    ).hexdigest()


def _summary_from_value(fr, value_key, count_key, digest_key):
    if value_key in fr and fr[value_key] is not None:
        value = P.to_native(fr[value_key])
        count = len(value)
        digest = _canonical_json_digest(value_key, value)
        if fr.get(count_key) is not None and int(fr[count_key]) != count:
            _fail(f'asset_{count_key}_mismatch')
        if fr.get(digest_key) is not None and fr[digest_key] != digest:
            _fail(f'asset_{digest_key}_mismatch')
        return count, digest
    if fr.get(count_key) is None or fr.get(digest_key) is None:
        _fail(f'asset_missing_{value_key}_summary')
    count = _int64_scalar(fr[count_key], count_key)
    digest = str(fr[digest_key])
    if count < 0 or len(digest) != 64:
        _fail(f'asset_bad_{value_key}_summary')
    return count, digest


def _certificate_status(fr):
    cert = fr.get('certificate')
    inferred_guard = 'ok' if cert is not None else 'not_scheduled'
    inferred_certificate = 'ok' if cert is not None else 'not_issued'
    certificate_status = fr.get('certificate_status')
    guard_status = fr.get('guard_status')
    if certificate_status is None:
        certificate_status = inferred_certificate
    if guard_status is None:
        guard_status = inferred_guard
    certificate_status, guard_status = str(certificate_status), str(guard_status)
    if certificate_status not in _CERTIFICATE_STATUSES:
        _fail(f'asset_bad_certificate_status: {certificate_status}')
    if guard_status not in _GUARD_STATUSES:
        _fail(f'asset_bad_guard_status: {guard_status}')
    if cert is not None:
        if not isinstance(cert, dict) or cert.get('status') != 'ok':
            _fail('asset_external_certificate_not_ok')
        if certificate_status != 'ok' or guard_status != 'ok':
            _fail('asset_certificate_present_but_not_ok')
    elif ((guard_status, certificate_status)
          not in (('not_scheduled', 'not_issued'), ('ok', 'ok'))):
        _fail('asset_external_or_unscheduled_status_pair_mismatch')
    return guard_status, certificate_status


def _l4_values(fr, mid):
    components = fr.get('components')
    n_clusters = fr.get('n_clusters', fr.get('L4_n_clusters'))
    largest_frac = fr.get('largest_frac', fr.get('L4_largest_frac'))
    if n_clusters is None and components is not None:
        n_clusters = len(components)
    if largest_frac is None and components is not None:
        sizes = []
        for comp in components:
            if comp.get('n_molecules') is not None:
                sizes.append(int(comp['n_molecules']))
            else:
                sizes.append(len(comp.get('members', ())))
        nmol = len(np.unique(mid))
        largest_frac = (max(sizes) / nmol) if sizes and nmol else 0.0
    if n_clusters is None or largest_frac is None:
        _fail('asset_missing_L4_control')
    n_clusters = _int64_scalar(n_clusters, 'n_clusters')
    largest_frac = float(largest_frac)
    nmol = len(np.unique(mid))
    if n_clusters < 1 or n_clusters > nmol:
        _fail('asset_n_clusters_out_of_range')
    if not np.isfinite(largest_frac) or not (0.0 < largest_frac <= 1.0):
        _fail('asset_largest_frac_out_of_range')
    if components is not None and len(components) != n_clusters:
        _fail('asset_n_clusters_components_mismatch')
    return n_clusters, largest_frac


def _prepare_frame(fr):
    """Validate and normalize one frame; when an old guard bundle lacks raw evidence, only a single compatibility rebuild is done."""
    if not isinstance(fr, dict):
        _fail('asset_frame_not_mapping')
    out = dict(fr)
    if not isinstance(out.get('run'), str) or not out['run']:
        _fail('asset_run_invalid')
    out['frame_idx'] = _int64_scalar(out.get('frame_idx'), 'frame_idx')
    planned, measured, residual = _frame_times(out)
    out.update(time_ns=planned / 1000.0, planned_time_ps=planned,
               measured_time_ps=measured, time_residual_ps=residual)
    w, off, box, mid = _validate_pc_arrays(
        out.get('wrapped_nm'), out.get('image_offsets_int'),
        out.get('box_matrix_nm'), out.get('molecule_ids'))
    out.update(wrapped_nm=w, image_offsets_int=off, box_matrix_nm=box, molecule_ids=mid)
    cutoff = float(out.get('cutoff_nm', CUTOFF_NM))
    if not np.isfinite(cutoff) or cutoff <= 0.0:
        _fail('asset_bad_cutoff_nm')
    out['cutoff_nm'] = cutoff
    out['guard_status'], out['certificate_status'] = _certificate_status(out)
    out['n_clusters'], out['largest_frac'] = _l4_values(out, mid)

    sig = str(out.get('signature_digest', ''))
    if len(sig) != 64:
        _fail('asset_bad_signature_digest')
    out['signature_digest'] = sig

    # in normal production these are passed in with the frame directly by crosscheck_frame.shared, with no second neighbour search. Only when an old 33-frame
    # guard bundle lacks these two fields are they computed once for compatibility before writing the C asset.
    if out.get('raw_contact_count') is None or out.get('raw_contact_digest') is None:
        pc = reconstruct_pc(w, mid, box, off)
        shared = P.build_shared_frame(pc, cutoff)
        out['raw_contact_count'] = shared['raw_contact_count']
        out['raw_contact_digest'] = shared['raw_contact_digest']
        if shared['n_clusters'] != out['n_clusters']:
            _fail('asset_n_clusters_mismatch_during_contact_summary')
        if abs(shared['largest_frac'] - out['largest_frac']) > 1e-12:
            _fail('asset_largest_frac_mismatch_during_contact_summary')
    out['raw_contact_count'] = _int64_scalar(out['raw_contact_count'], 'raw_contact_count')
    out['raw_contact_digest'] = str(out['raw_contact_digest'])
    if out['raw_contact_count'] < 0 or len(out['raw_contact_digest']) != 64:
        _fail('asset_bad_raw_contact_summary')

    for value_key in ('edges_s', 'edges_q', 'components'):
        count_key, digest_key = value_key + '_count', value_key + '_digest'
        out[count_key], out[digest_key] = _summary_from_value(
            out, value_key, count_key, digest_key)
    if out['components_count'] != out['n_clusters']:
        _fail('asset_components_count_n_clusters_mismatch')
    if (out['edges_s_count'] > out['raw_contact_count']
            or out['edges_q_count'] > out['raw_contact_count']):
        _fail('asset_deduplicated_edge_count_exceeds_raw_contacts')

    payload_digest = frame_pc_payload_digest(out)
    if out.get('pc_payload_digest') is not None and out['pc_payload_digest'] != payload_digest:
        _fail('asset_pc_payload_digest_mismatch_before_write')
    out['pc_payload_digest'] = payload_digest
    return out


# ───────────────────────── bit-level reconstruction + measurement recheck ─────────────────────────
def reconstruct_pc(wrapped_nm, molecule_ids, box_matrix_nm, offsets_check=None):
    """Reconstruct PeriodicCoordinates bit for bit from the compact asset and check the image offsets."""
    w = np.asarray(wrapped_nm, dtype=np.float64)
    mid = np.asarray(molecule_ids)
    box = np.asarray(box_matrix_nm, dtype=np.float64)
    pc = E.from_anchor_mic(w, mid, box)
    if not pc.is_usable():
        _fail(f'asset_pc_not_usable: {pc.reason_code}')
    if offsets_check is not None and not np.array_equal(
            np.asarray(pc.image_offsets_int), np.asarray(offsets_check)):
        _fail('asset_image_offsets_mismatch(not a bit-level reconstruction)')
    return pc


def _compare_summary(rec, key, value):
    count, digest = _summary_from_value({key: value}, key, key + '_count', key + '_digest')
    if count != int(rec[key + '_count']):
        _fail(f'asset_{key}_count_mismatch')
    if digest != rec[key + '_digest']:
        _fail(f'asset_{key}_digest_mismatch')


def _bundle_array_exact(bundle, rec, key, dtype):
    a = np.ascontiguousarray(np.asarray(bundle[key], dtype=dtype))
    b = np.ascontiguousarray(np.asarray(rec[key], dtype=dtype))
    return a.shape == b.shape and a.tobytes(order='C') == b.tobytes(order='C')


def _verify_expected_guard_bundle(bundle, rec, cc, cutoff):
    """Exact comparison of the full evidence/certificate of the external guard bundle; the complete objects are not copied into the Parquet."""
    if not isinstance(bundle, dict):
        _fail('asset_expected_guard_bundle_not_mapping')
    if bundle.get('run') != rec['run'] or int(bundle.get('frame_idx', -1)) != rec['frame_idx']:
        _fail('asset_guard_bundle_frame_identity_mismatch')
    if abs(float(bundle.get('time_ns', np.nan)) * 1000.0 - rec['planned_time_ps']) > 1e-9:
        _fail('asset_guard_bundle_time_mismatch')
    if abs(float(bundle.get('cutoff_nm', cutoff)) - float(cutoff)) > 1e-12:
        _fail('asset_guard_bundle_cutoff_mismatch')
    for key, dtype in (('wrapped_nm', np.float64), ('box_matrix_nm', np.float64),
                       ('image_offsets_int', np.int64), ('molecule_ids', np.int64)):
        if key not in bundle or not _bundle_array_exact(bundle, rec, key, dtype):
            _fail(f'asset_guard_bundle_{key}_mismatch')
    if bundle.get('signature_digest') != cc['signature_digest']:
        _fail('asset_guard_bundle_signature_mismatch')
    if P.to_native(bundle.get('edges_s')) != P.to_native(cc['shared']['edges_s']):
        _fail('asset_guard_bundle_edges_s_mismatch')
    if P.to_native(bundle.get('edges_q')) != P.to_native(cc['shared']['edges_q']):
        _fail('asset_guard_bundle_edges_q_mismatch')
    if P.to_native(bundle.get('components')) != P.to_native(cc['pair']['components']):
        _fail('asset_guard_bundle_components_mismatch')
    if int(bundle.get('n_clusters', -1)) != int(cc['shared']['n_clusters']):
        _fail('asset_guard_bundle_n_clusters_mismatch')
    expected_certificate = P.to_native(bundle.get('certificate'))
    replayed_certificate = P.to_native(cc.get('certificate'))
    if expected_certificate != replayed_certificate:
        _fail('asset_guard_bundle_full_certificate_mismatch')


def verify_frame(rec, cutoff=None, run_guard=False, seed_material=None,
                 expected_guard_bundle=None):
    """Replay one frame without XTC and verify item by item PC, raw contacts, digests, L4, time and guard state.

    guard frames should also pass expected_guard_bundle; it is the separately stored complete evidence, and the certificate is compared exactly as a whole object.
    """
    rec = _prepare_frame(rec)
    cutoff = rec['cutoff_nm'] if cutoff is None else float(cutoff)
    if abs(cutoff - rec['cutoff_nm']) > 1e-12:
        _fail('asset_cutoff_mismatch')
    digest = frame_pc_payload_digest(rec)
    if digest != rec['pc_payload_digest']:
        _fail('asset_pc_payload_digest_mismatch')
    expected_guard = 'ok' if run_guard else 'not_scheduled'
    expected_certificate = 'ok' if run_guard else 'not_issued'
    if (rec['guard_status'] != expected_guard
            or rec['certificate_status'] != expected_certificate):
        _fail(
            'asset_guard_status_mismatch: '
            f'expected {expected_guard}/{expected_certificate}')
    if expected_guard_bundle is not None and not run_guard:
        _fail('asset_guard_bundle_requires_run_guard')
    if run_guard and expected_guard_bundle is None:
        _fail('asset_guard_replay_requires_external_bundle')
    if run_guard and expected_guard_bundle is not None:
        cert = expected_guard_bundle.get('certificate') or {}
        bundle_seed = str(cert.get('seed_material', ''))
        if seed_material is None:
            seed_material = bundle_seed
        elif str(seed_material) != bundle_seed:
            _fail('asset_guard_seed_mismatch')
    seed_material = '' if seed_material is None else str(seed_material)

    pc = reconstruct_pc(rec['wrapped_nm'], rec['molecule_ids'],
                        rec['box_matrix_nm'], rec['image_offsets_int'])
    cc = P.crosscheck_frame(pc, cutoff, seed_material=seed_material, run_guard=run_guard)
    replay_certificate_status = 'ok' if cc['certificate_status'] == 'ok' else 'not_issued'
    if replay_certificate_status != rec['certificate_status']:
        _fail('asset_certificate_status_mismatch')
    if cc['signature_digest'] != rec['signature_digest']:
        _fail('asset_signature_mismatch')
    _compare_summary(rec, 'edges_s', cc['shared']['edges_s'])
    _compare_summary(rec, 'edges_q', cc['shared']['edges_q'])
    _compare_summary(rec, 'components', cc['pair']['components'])
    if int(cc['shared']['raw_contact_count']) != rec['raw_contact_count']:
        _fail('asset_raw_contact_count_mismatch')
    if cc['shared']['raw_contact_digest'] != rec['raw_contact_digest']:
        _fail('asset_raw_contact_digest_mismatch')
    if int(cc['shared']['n_clusters']) != rec['n_clusters']:
        _fail('asset_n_clusters_mismatch')
    if abs(float(cc['shared']['largest_frac']) - rec['largest_frac']) > 1e-12:
        _fail('asset_largest_frac_mismatch')
    if expected_guard_bundle is not None:
        _verify_expected_guard_bundle(expected_guard_bundle, rec, cc, cutoff)
    return cc


# ───────────────────────── Parquet asset write/read ─────────────────────────
def _run_tag(run):
    return run.replace('/', '__')


def _strict_optional_sequence(values, n, name):
    if values is None:
        return [None] * n
    if isinstance(values, (str, bytes)):
        _fail(f'registry_{name}_not_sequence')
    vals = list(values)
    if len(vals) != n:
        _fail(f'registry_{name}_length_mismatch: {len(vals)} != {n}')
    return vals


def build_registry_table(run, molecule_ids, bead_names=None, martini_types=None,
                         atom_index=None, topology_source_sha=None):
    """Build the static registry of one run; all columns strictly of equal length, any int32/int64 narrowing overflow fails hard."""
    if not isinstance(run, str) or not run:
        _fail('registry_run_invalid')
    mid = _integer_array(molecule_ids, 'registry_molecule_ids')
    if mid.ndim != 1 or len(mid) == 0:
        _fail('registry_molecule_ids_shape')
    n = len(mid)
    if n - 1 > _I32.max:
        _fail('registry_bead_ordinal_int32_overflow')
    names = _strict_optional_sequence(bead_names, n, 'bead_names')
    types = _strict_optional_sequence(martini_types, n, 'martini_types')
    if atom_index is None:
        atom = np.arange(n, dtype=np.int64)
    else:
        atom = _integer_array(atom_index, 'registry_atom_index', shape=(n,))
    if np.any(atom < 0) or len(np.unique(atom)) != n:
        _fail('registry_atom_index_not_unique_nonnegative')

    ordinal64 = np.empty(n, dtype=np.int64)
    seen = {}
    for i, m in enumerate(mid.tolist()):
        ordinal64[i] = seen.get(m, 0)
        seen[m] = int(ordinal64[i]) + 1
    if int(ordinal64.max(initial=0)) > _I32.max:
        _fail('registry_bead_ordinal_int32_overflow')
    cols = {
        'run': pa.array([run] * n, type=pa.string()),
        'bead_global_idx': pa.array(np.arange(n, dtype=np.int64), type=pa.int64()),
        'molecule_id': pa.array(mid, type=pa.int64()),
        'bead_ordinal': pa.array(ordinal64.astype(np.int32), type=pa.int32()),
        'atom_index': pa.array(atom, type=pa.int64()),
        'bead_name': pa.array(names, type=pa.string()),
        'martini_type': pa.array(types, type=pa.string()),
    }
    tbl = pa.table(cols)
    meta = {b'topology_source_sha': str(topology_source_sha or '').encode('utf-8')}
    return tbl.replace_schema_metadata(meta)


def build_coords_table(frames):
    """Long table: (run, frame_idx, bead_global_idx, xyz:float64, offsets:int32), bounds checked before narrowing."""
    frames = list(frames)
    if not frames:
        _fail('asset_no_frames')
    runs, fidx, bidx = [], [], []
    xs, ys, zs, oxs, oys, ozs = [], [], [], [], [], []
    nbeads = None
    for fr in frames:
        w, off, _box, _mid = _validate_pc_arrays(
            fr['wrapped_nm'], fr['image_offsets_int'], fr['box_matrix_nm'], fr['molecule_ids'])
        n = w.shape[0]
        if nbeads is None:
            nbeads = n
        elif n != nbeads:
            _fail('asset_frame_bead_count_not_static')
        run = fr.get('run')
        if not isinstance(run, str) or not run:
            _fail('asset_run_invalid')
        fi = _int64_scalar(fr.get('frame_idx'), 'frame_idx')
        runs.append(np.full(n, run, dtype=object))
        fidx.append(np.full(n, fi, dtype=np.int64))
        bidx.append(np.arange(n, dtype=np.int64))
        xs.append(w[:, 0]); ys.append(w[:, 1]); zs.append(w[:, 2])
        oxs.append(off[:, 0]); oys.append(off[:, 1]); ozs.append(off[:, 2])
    return pa.table({
        'run': pa.array(np.concatenate(runs), type=pa.string()),
        'frame_idx': pa.array(np.concatenate(fidx), type=pa.int64()),
        'bead_global_idx': pa.array(np.concatenate(bidx), type=pa.int64()),
        'x': pa.array(np.concatenate(xs), type=pa.float64()),
        'y': pa.array(np.concatenate(ys), type=pa.float64()),
        'z': pa.array(np.concatenate(zs), type=pa.float64()),
        'ox': pa.array(np.concatenate(oxs).astype(np.int32), type=pa.int32()),
        'oy': pa.array(np.concatenate(oys).astype(np.int32), type=pa.int32()),
        'oz': pa.array(np.concatenate(ozs).astype(np.int32), type=pa.int32()),
    })


def build_frames_table(frames):
    """Per-frame typed metadata; the complete edges/components/certificate are explicitly kept out of the Parquet."""
    prepared = [_prepare_frame(fr) for fr in frames]
    if not prepared:
        _fail('asset_no_frames')
    rows = {k: [] for k in (
        'run', 'frame_idx', 'time_ns', 'planned_time_ps', 'measured_time_ps',
        'time_residual_ps', 'layer', 'guard_status', 'certificate_status',
        'signature_digest', 'n_clusters', 'largest_frac', 'cutoff_nm', 'box_json',
        'pc_payload_digest', 'raw_contact_count', 'raw_contact_digest',
        'edges_s_count', 'edges_s_digest', 'edges_q_count', 'edges_q_digest',
        'components_count', 'components_digest')}
    for fr in prepared:
        for key in rows:
            if key == 'box_json':
                rows[key].append(json.dumps(P.to_native(fr['box_matrix_nm']),
                                            separators=(',', ':'), allow_nan=False))
            elif key == 'layer':
                rows[key].append(str(fr.get('layer', '')))
            else:
                rows[key].append(fr[key])
    return pa.table({
        'run': pa.array(rows['run'], type=pa.string()),
        'frame_idx': pa.array(rows['frame_idx'], type=pa.int64()),
        'time_ns': pa.array(rows['time_ns'], type=pa.float64()),
        'planned_time_ps': pa.array(rows['planned_time_ps'], type=pa.float64()),
        'measured_time_ps': pa.array(rows['measured_time_ps'], type=pa.float64()),
        'time_residual_ps': pa.array(rows['time_residual_ps'], type=pa.float64()),
        'layer': pa.array(rows['layer'], type=pa.string()),
        'guard_status': pa.array(rows['guard_status'], type=pa.string()),
        'certificate_status': pa.array(rows['certificate_status'], type=pa.string()),
        'signature_digest': pa.array(rows['signature_digest'], type=pa.string()),
        'n_clusters': pa.array(rows['n_clusters'], type=pa.int64()),
        'largest_frac': pa.array(rows['largest_frac'], type=pa.float64()),
        'cutoff_nm': pa.array(rows['cutoff_nm'], type=pa.float64()),
        'box_json': pa.array(rows['box_json'], type=pa.string()),
        'pc_payload_digest': pa.array(rows['pc_payload_digest'], type=pa.string()),
        'raw_contact_count': pa.array(rows['raw_contact_count'], type=pa.int64()),
        'raw_contact_digest': pa.array(rows['raw_contact_digest'], type=pa.string()),
        'edges_s_count': pa.array(rows['edges_s_count'], type=pa.int64()),
        'edges_s_digest': pa.array(rows['edges_s_digest'], type=pa.string()),
        'edges_q_count': pa.array(rows['edges_q_count'], type=pa.int64()),
        'edges_q_digest': pa.array(rows['edges_q_digest'], type=pa.string()),
        'components_count': pa.array(rows['components_count'], type=pa.int64()),
        'components_digest': pa.array(rows['components_digest'], type=pa.string()),
    })


def _column_numpy(tbl, name):
    return tbl.column(name).combine_chunks().to_numpy(zero_copy_only=False)


def _single_string_value(tbl, column, table_name):
    col = tbl.column(column)
    if col.null_count:
        _fail(f'asset_{table_name}_{column}_has_null')
    unique = pac.unique(col).to_pylist()
    if len(unique) != 1 or not isinstance(unique[0], str) or not unique[0]:
        _fail(f'asset_{table_name}_{column}_not_single_value')
    return unique[0]


def _validate_registry_table(tbl):
    required = ('run', 'bead_global_idx', 'molecule_id', 'bead_ordinal',
                'atom_index', 'bead_name', 'martini_type')
    _require_columns(tbl, required, 'registry')
    if tbl.num_rows == 0:
        _fail('asset_registry_empty')
    expected_types = {
        'bead_global_idx': pa.int64(), 'molecule_id': pa.int64(),
        'bead_ordinal': pa.int32(), 'atom_index': pa.int64()}
    for name, typ in expected_types.items():
        if tbl.schema.field(name).type != typ:
            _fail(f'asset_registry_{name}_wrong_type')
        if tbl.column(name).null_count:
            _fail(f'asset_registry_{name}_has_null')
    run = _single_string_value(tbl, 'run', 'registry')
    bidx = np.asarray(_column_numpy(tbl, 'bead_global_idx'), dtype=np.int64)
    if not np.array_equal(np.sort(bidx), np.arange(tbl.num_rows, dtype=np.int64)):
        _fail('asset_registry_bead_global_idx_not_complete_unique')
    order = np.argsort(bidx)
    mid = np.asarray(_column_numpy(tbl, 'molecule_id'), dtype=np.int64)[order]
    ordinal = np.asarray(_column_numpy(tbl, 'bead_ordinal'), dtype=np.int64)[order]
    expected_ordinal = np.empty(len(mid), dtype=np.int64)
    seen = {}
    for i, m in enumerate(mid.tolist()):
        expected_ordinal[i] = seen.get(m, 0)
        seen[m] = int(expected_ordinal[i]) + 1
    if not np.array_equal(ordinal, expected_ordinal):
        _fail('asset_registry_bead_ordinal_inconsistent')
    atom = np.asarray(_column_numpy(tbl, 'atom_index'), dtype=np.int64)
    if np.any(atom < 0) or len(np.unique(atom)) != len(atom):
        _fail('asset_registry_atom_index_not_unique_nonnegative')
    return run, mid, len(mid)


_FRAME_COLUMNS = (
    'run', 'frame_idx', 'time_ns', 'planned_time_ps', 'measured_time_ps',
    'time_residual_ps', 'layer', 'guard_status', 'certificate_status',
    'signature_digest', 'n_clusters', 'largest_frac', 'cutoff_nm', 'box_json',
    'pc_payload_digest', 'raw_contact_count', 'raw_contact_digest',
    'edges_s_count', 'edges_s_digest', 'edges_q_count', 'edges_q_digest',
    'components_count', 'components_digest')


def _validate_frames_table(tbl, run, nbeads):
    _require_columns(tbl, _FRAME_COLUMNS, 'frames')
    if tbl.num_rows == 0:
        _fail('asset_frames_empty')
    if _single_string_value(tbl, 'run', 'frames') != run:
        _fail('asset_frames_registry_run_mismatch')
    f = tbl.to_pydict()
    keys = [(f['run'][i], int(f['frame_idx'][i])) for i in range(tbl.num_rows)]
    if len(set(keys)) != len(keys):
        _fail('asset_frames_run_frame_not_unique')
    for i in range(tbl.num_rows):
        rec = {k: f[k][i] for k in _FRAME_COLUMNS}
        _frame_times(rec)
        if rec['guard_status'] not in _GUARD_STATUSES:
            _fail('asset_frames_bad_guard_status')
        if rec['certificate_status'] not in _CERTIFICATE_STATUSES:
            _fail('asset_frames_bad_certificate_status')
        if ((rec['guard_status'], rec['certificate_status'])
                not in (('ok', 'ok'), ('not_scheduled', 'not_issued'))):
            _fail('asset_frames_guard_certificate_status_mismatch')
        for key in ('signature_digest', 'pc_payload_digest', 'raw_contact_digest',
                    'edges_s_digest', 'edges_q_digest', 'components_digest'):
            if not isinstance(rec[key], str) or len(rec[key]) != 64:
                _fail(f'asset_frames_bad_{key}')
        for key in ('raw_contact_count', 'edges_s_count', 'edges_q_count', 'components_count'):
            if int(rec[key]) < 0:
                _fail(f'asset_frames_bad_{key}')
        nc = int(rec['n_clusters'])
        lf = float(rec['largest_frac'])
        if not (1 <= nc <= nbeads) or not np.isfinite(lf) or not (0.0 < lf <= 1.0):
            _fail('asset_frames_bad_L4')
        if int(rec['components_count']) != nc:
            _fail('asset_frames_components_count_n_clusters_mismatch')
        if (int(rec['edges_s_count']) > int(rec['raw_contact_count'])
                or int(rec['edges_q_count']) > int(rec['raw_contact_count'])):
            _fail('asset_frames_edge_count_exceeds_raw')
        box = _float64_array(json.loads(rec['box_json']), 'box_matrix_nm', shape=(3, 3))
        if not np.isfinite(float(rec['cutoff_nm'])) or float(rec['cutoff_nm']) <= 0:
            _fail('asset_frames_bad_cutoff')
        rec['box_matrix_nm'] = box
    return f


def _validated_coordinate_cube(coords_tbl, frames_dict, run, mid):
    required = ('run', 'frame_idx', 'bead_global_idx', 'x', 'y', 'z', 'ox', 'oy', 'oz')
    _require_columns(coords_tbl, required, 'coords')
    expected_types = {
        'frame_idx': pa.int64(), 'bead_global_idx': pa.int64(),
        'x': pa.float64(), 'y': pa.float64(), 'z': pa.float64(),
        'ox': pa.int32(), 'oy': pa.int32(), 'oz': pa.int32()}
    for name, typ in expected_types.items():
        if coords_tbl.schema.field(name).type != typ:
            _fail(f'asset_coords_{name}_wrong_type')
        if coords_tbl.column(name).null_count:
            _fail(f'asset_coords_{name}_has_null')
    if _single_string_value(coords_tbl, 'run', 'coords') != run:
        _fail('asset_coords_registry_run_mismatch')

    frame_ids = np.asarray(frames_dict['frame_idx'], dtype=np.int64)
    sorted_frame_ids = np.sort(frame_ids)
    nframes, nbeads = len(frame_ids), len(mid)
    expected_rows = nframes * nbeads
    if coords_tbl.num_rows != expected_rows:
        _fail(f'asset_coords_incomplete: {coords_tbl.num_rows} != {expected_rows}')
    cfidx = np.asarray(_column_numpy(coords_tbl, 'frame_idx'), dtype=np.int64)
    bidx = np.asarray(_column_numpy(coords_tbl, 'bead_global_idx'), dtype=np.int64)
    pos = np.searchsorted(sorted_frame_ids, cfidx)
    valid_pos = pos < nframes
    if not valid_pos.all():
        _fail('asset_coords_contains_unregistered_frame')
    if not np.array_equal(sorted_frame_ids[pos], cfidx):
        _fail('asset_coords_contains_unregistered_frame')
    if np.any(bidx < 0) or np.any(bidx >= nbeads):
        _fail('asset_coords_bead_global_idx_out_of_range')
    codes = pos.astype(np.int64) * np.int64(nbeads) + bidx
    order = np.argsort(codes, kind='stable')
    if not np.array_equal(codes[order], np.arange(expected_rows, dtype=np.int64)):
        _fail('asset_coords_run_frame_bead_not_complete_unique')

    xyz = np.column_stack([_column_numpy(coords_tbl, k) for k in ('x', 'y', 'z')])
    offsets = np.column_stack([_column_numpy(coords_tbl, k) for k in ('ox', 'oy', 'oz')])
    xyz = np.asarray(xyz[order], dtype=np.float64).reshape(nframes, nbeads, 3)
    offsets = np.asarray(offsets[order], dtype=np.int64).reshape(nframes, nbeads, 3)
    if not np.isfinite(xyz).all():
        _fail('asset_coords_nonfinite')

    frame_row = {int(fi): i for i, fi in enumerate(frame_ids.tolist())}
    for sorted_i, fi in enumerate(sorted_frame_ids.tolist()):
        j = frame_row[int(fi)]
        digest = compute_pc_payload_digest(
            xyz[sorted_i], offsets[sorted_i],
            json.loads(frames_dict['box_json'][j]), mid, run, int(fi),
            frames_dict['planned_time_ps'][j], frames_dict['measured_time_ps'][j],
            frames_dict['time_residual_ps'][j])
        if digest != frames_dict['pc_payload_digest'][j]:
            _fail(f'asset_pc_payload_digest_readback_mismatch: frame={fi}')
    return sorted_frame_ids, xyz, offsets


def validate_asset_tables(coords_tbl, frames_tbl, registry_tbl):
    """Complete readback contract: schema, registry, unique frame key, complete Cartesian run-frame-bead and payload digest."""
    run, mid, nbeads = _validate_registry_table(registry_tbl)
    frames_dict = _validate_frames_table(frames_tbl, run, nbeads)
    sorted_frame_ids, xyz, offsets = _validated_coordinate_cube(
        coords_tbl, frames_dict, run, mid)
    return dict(run=run, molecule_ids=mid, frames=frames_dict,
                sorted_frame_ids=sorted_frame_ids, wrapped_nm=xyz,
                image_offsets_int=offsets)


def write_run_asset(run, frames, registry_tbl, out_dir):
    """Write the coords/frames/registry Parquet of one run and immediately re-read it to verify completeness and uniqueness."""
    registry_run, mid, nbeads = _validate_registry_table(registry_tbl)
    if registry_run != run:
        _fail('asset_write_run_registry_mismatch')
    prepared = []
    seen_frames = set()
    for source in frames:
        fr = dict(source)
        if fr.get('run') != run:
            _fail('asset_write_frame_run_mismatch')
        if 'molecule_ids' not in fr:
            fr['molecule_ids'] = mid
        elif not np.array_equal(_integer_array(fr['molecule_ids'], 'molecule_ids'), mid):
            _fail('asset_write_frame_registry_molecule_ids_mismatch')
        rec = _prepare_frame(fr)
        if len(rec['molecule_ids']) != nbeads:
            _fail('asset_write_frame_registry_bead_count_mismatch')
        key = (rec['run'], rec['frame_idx'])
        if key in seen_frames:
            _fail('asset_write_duplicate_run_frame')
        seen_frames.add(key)
        prepared.append(rec)
    if not prepared:
        _fail('asset_no_frames')

    os.makedirs(out_dir, exist_ok=True)
    tag = _run_tag(run)
    paths = {}
    for name, tbl in (('coords', build_coords_table(prepared)),
                      ('frames', build_frames_table(prepared)),
                      ('registry', registry_tbl)):
        path = os.path.join(out_dir, f'{tag}.{name}.parquet')
        pq.write_table(tbl, path, compression=_COMPRESSION)
        paths[name] = path
    read_run_asset(paths)  # mandatory schema/completeness/unique/payload readback after writing
    return paths


def read_run_asset(paths):
    missing = sorted({'coords', 'frames', 'registry'} - set(paths))
    if missing:
        _fail(f'asset_paths_missing: {missing}')
    tables = {name: pq.read_table(paths[name]) for name in ('coords', 'frames', 'registry')}
    validate_asset_tables(tables['coords'], tables['frames'], tables['registry'])
    return tables


def frames_from_asset(coords_tbl, frames_tbl, registry_tbl=None):
    """Rebuild the per-frame record from the three Parquet tables; the registry is a required part of the complete payload/readback verification."""
    if registry_tbl is None:
        _fail('asset_registry_required_for_full_readback')
    checked = validate_asset_tables(coords_tbl, frames_tbl, registry_tbl)
    f = checked['frames']
    sorted_ids = checked['sorted_frame_ids']
    cube_row = {int(fi): i for i, fi in enumerate(sorted_ids.tolist())}
    out = []
    for j, fi in enumerate(f['frame_idx']):
        i = cube_row[int(fi)]
        out.append(dict(
            run=f['run'][j], frame_idx=int(fi), time_ns=float(f['time_ns'][j]),
            planned_time_ps=float(f['planned_time_ps'][j]),
            measured_time_ps=float(f['measured_time_ps'][j]),
            time_residual_ps=float(f['time_residual_ps'][j]),
            layer=f['layer'][j], guard_status=f['guard_status'][j],
            certificate_status=f['certificate_status'][j],
            cutoff_nm=float(f['cutoff_nm'][j]),
            wrapped_nm=checked['wrapped_nm'][i],
            image_offsets_int=checked['image_offsets_int'][i],
            molecule_ids=checked['molecule_ids'],
            box_matrix_nm=json.loads(f['box_json'][j]),
            signature_digest=f['signature_digest'][j],
            n_clusters=int(f['n_clusters'][j]), largest_frac=float(f['largest_frac'][j]),
            pc_payload_digest=f['pc_payload_digest'][j],
            raw_contact_count=int(f['raw_contact_count'][j]),
            raw_contact_digest=f['raw_contact_digest'][j],
            edges_s_count=int(f['edges_s_count'][j]), edges_s_digest=f['edges_s_digest'][j],
            edges_q_count=int(f['edges_q_count'][j]), edges_q_digest=f['edges_q_digest'][j],
            components_count=int(f['components_count'][j]),
            components_digest=f['components_digest'][j],
        ))
    return out
