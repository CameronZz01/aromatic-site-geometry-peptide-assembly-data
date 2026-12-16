"""M3 mass-consistency correction: read-only, subset-reconstruction, TPR-mass centres (CANDIDATE, 2026-09-14).

Target (author ruling 2026-09-14): the M3 primary shape representation is the mass-weighted molecular centre with
per-bead masses taken from the ACTUAL production TPR (virtual sites zero).  The recorded M3 results used the
coordinator's native-type reference masses (TC5=36 where the TPR has SC4=54 on Phe/Tyr ring beads).

Scope of this pass (nothing else changes):
  * per frame and lane, the selected finite component's member list is taken from the sealed completed stream;
  * ONLY those member peptides are reconstructed (sealed producer) and run through the sealed public pipeline
    (sealed graph ruler at the lane cutoff + sealed component ruler) -> finite_lattice_offsets for the same members;
  * the existing representation adapter is called unchanged on that subset -> it must REPRODUCE the stream's
    recorded marks (kappa2 / b / c for all four representations) within fixed tolerances, and the coordinator's
    native-mass molecule centres must equal a local re-computation to 1e-12;
  * on the SAME unwrapped coordinates the centres are recomputed with TPR masses (gmx dump of the bound TPR,
    cross-checked against the registry model_mass) and kappa2 is taken from the same morphology_marks primitive.
Any reproduction failure STOPs the run (worker JOB_STOP, no retry, no frame deletion).  Whole-box D/F/P state,
"largest finite" selection and support are INHERITED from the sealed stream, never re-derived here.
No MD, no null regeneration, no sealed-module edits; the cutoff worker/template/deploy mechanics are reused.
"""
import argparse
import ast
import base64
import gzip
import hashlib
import io
import json
import shlex
import subprocess
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import first_paper_batch_inputs as INPUTS
import first_paper_m3_source_manifest as MANIFEST
import first_paper_m3_run_reader as READER
import first_paper_m3_run_transport as TRANSPORT
import first_paper_m3_cutoff_sensitivity as M3C
import first_paper_m3_detached_recovery as R1
import first_paper_m3_detached_worker as W

HERE = Path(__file__).resolve().parent
DERIV = HERE / 'paper1_batch_derived'
SCHEMA = 'M3_mass_correction_candidate_v0.1'
LANES = ('0.60', '0.55', '0.50')
CUTOFFS = (0.6, 0.55, 0.5)
LANE_CUTOFF = dict(zip(LANES, CUTOFFS))
EIGEN_KEYS = ('lambda1_nm2', 'lambda2_nm2', 'lambda3_nm2')
REPS = ('molecular_center_topology_mass_weighted', 'molecular_center_equal_bead_centroid', 'backbone_bead_cloud', 'all_bead_cloud')
TOLERANCES = {'kappa2_abs': 1e-9, 'eigen_abs_nm2': 1e-9, 'eigen_rel': 1e-9, 'centers_abs_nm': 1e-12}
LIMITS = {'cpu_workers_per_run': 48, 'deadline_seconds_per_run': 10800, 'max_simultaneous_runs': 1, 'max_executions': 1,
          'MD': False, 'automatic_retry': False, 'remote_file_writes_outside_root': False, 'sealed_files_edited': False,
          'null_regenerated': False, 'state_rederived': False, 'frames_deleted_on_failure': False}
GMX_RECEIPT = HERE.parent / 'M3_STABLE_CUDA_PHYSICAL_JIT_RECEIPT_v0.1.json'
BASELINE_JOBS = DERIV / 'M3_detached_v0_2' / 'completed_jobs.json'
PILOT_RULE = ('AMF_s1 (large finite object, timing), KTS_s1 (small churning object, timing), and the W-containing sequence in '
              'M3 main-window common support with the largest B1 main-window median team fraction (panel38 record) -> WQF_s1. '
              'Fixed before any corrected value is seen; the pilot judges reproduction and cost only, never the panel effect.')
EXPECTATION = ('Pre-declared expectation, recorded before execution and NOT a gate: corrected minus reference kappa2 endpoints '
               'are expected to be small relative to batch disagreement (the equal-weight representation comparison gave run '
               'medians ~0.006, max 0.026), support states are expected unchanged except through numerical computability, '
               'and repeatability classes are expected unchanged. Results exceeding this are adopted and explained as found.')
TRAILER = M3C.TRAILER

PROLOGUE_LINES = [
    "xtc = Path(ctx['files']['xtc']['path'])",
    "require(stable(xtc.stat()) == ctx['xtc_stat'], 'reader_xtc_changed_before_decode')",
    "with XTCFile(str(xtc), 'r') as xdr:",
    "xdr._bytes_seek(fr['byte_offset'])",
    "original = np.asarray(data.x[:1200 * ctx['nb']], dtype=float)",
    "wrapped = original % lengths",
    "'decoded_peptide_xyz_f32le_sha256': sha(np.asarray(original, dtype='<f4').tobytes())}",
    "peptides = [{'peptide_id': f'p{mol+1:04d}', 'sequence': ctx['spec']['sequence'],",
]

OVERRIDE = r'''
import base64
import gzip
CORRECTION = __CORRECTION_LITERAL__
_ORIGINAL_runtime_setup = runtime_setup
_ORIGINAL_runtime_compute_frame = runtime_compute_frame


def _correction_masses_from_dump(text, nb, moltype_name):
    import re
    anchor = text.find('name="' + moltype_name + '"')
    require(anchor >= 0, 'correction_dump_moltype_absent:' + moltype_name)
    block = text[anchor:]
    head = re.search(r'atom \((\d+)\):', block)
    require(head is not None and int(head.group(1)) == nb, 'correction_dump_atom_count_ne')
    rows = re.findall(r'atom\[\s*(\d+)\]=\{type=\s*(\d+), typeB=\s*(\d+), ptype=\s*([A-Za-z]+), m=\s*([-+0-9.eE]+), q=\s*([-+0-9.eE]+)',
                      block[head.end():])
    rows = rows[:nb]
    require([int(r[0]) for r in rows] == list(range(nb)), 'correction_dump_atom_index_ne')
    return [float(r[4]) for r in rows], [r[3] for r in rows]


def _correction_bitset_members(hexstring):
    raw = bytes.fromhex(hexstring)
    return ['p%04d' % (i + 1) for i in range(1200) if raw[i >> 3] & (1 << (i & 7))]


def runtime_setup(spec, bindings, sources):
    import os
    import subprocess
    ctx = _ORIGINAL_runtime_setup(spec, bindings, sources)
    plan = json.loads(Path(CORRECTION['remote_root'], 'batch.json').read_bytes())
    jobs = [j for j in plan['jobs'] if j['spec']['run_id'] == spec['run_id']]
    require(len(jobs) == 1, 'correction_job_not_unique_in_plan')
    blob = base64.b64decode(jobs[0]['correction_b64'])
    require(sha(blob) == jobs[0]['correction_sha256'], 'correction_payload_sha_ne')
    payload = json.loads(gzip.decompress(blob))
    require(payload['run_id'] == spec['run_id'] and payload['physical_run_id'] == spec['physical_run_id'], 'correction_payload_run_ne')
    lanes = {}
    require(set(payload['lanes']) == set(CORRECTION['lanes']), 'correction_lane_set_ne_adopted:' + json.dumps([sorted(payload['lanes']), CORRECTION['lanes']]))
    for lane, entry in payload['lanes'].items():
        require(len(entry['members_bitset_hex']) == 600 and len(entry['xyz_sha256']) == 600, 'correction_lane_shape_ne')
        lanes[lane] = {'members': [_correction_bitset_members(h) for h in entry['members_bitset_hex']],
                       'xyz_sha256': entry['xyz_sha256'], 'reference': entry['reference'], 'source': entry['source']}
    gmx = Path(CORRECTION['gmx']['path'])
    require(sha(gmx.read_bytes()) == CORRECTION['gmx']['sha256'], 'correction_gmx_sha_ne')
    env = dict(os.environ)
    env.update(CORRECTION['execution_env'])
    tpr = ctx['files']['tpr']
    require(sha(Path(tpr['path']).read_bytes()) == tpr['sha256'], 'correction_tpr_sha_ne')
    argv = [str(gmx), 'dump', '-s', tpr['path']]
    dump = subprocess.run(argv, cwd='/root', env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=600)
    require(dump.returncode == 0, 'correction_gmx_dump_rc:' + str(dump.returncode))
    masses, ptypes = _correction_masses_from_dump(dump.stdout.decode('utf-8', errors='replace'), ctx['nb'], CORRECTION['moltype'])
    template = ctx['template']
    expected = [float(b['model_mass']) for b in template]
    require(masses == expected, 'correction_tpr_masses_ne_registry_model_mass:' + json.dumps([masses, expected]))
    require(all((pt == 'VSite') == (b['particle_role'] == 'virtual_site') and (b['particle_role'] != 'virtual_site' or m == 0.0)
                for pt, b, m in zip(ptypes, template, masses)), 'correction_tpr_ptype_or_vsite_mass_ne_registry')
    native = [float(r['resolved_mass']) for r in ctx['mass']['resolved_registry'][spec['sequence']]]
    require(len(native) == ctx['nb'], 'correction_native_mass_length_ne')
    ctx['correction'] = {'lanes': lanes, 'tpr_masses': masses, 'native_masses': native,
                         'binding': {'gmx': {'path': str(gmx), 'sha256': CORRECTION['gmx']['sha256']}, 'argv': argv,
                                     'dump_stdout_sha256': sha(dump.stdout), 'dump_stdout_size': len(dump.stdout), 'tpr': tpr,
                                     'tpr_mass_vector': masses, 'native_mass_vector': native,
                                     'mass_policy': 'per-bead mass = bound production TPR (gmx dump), cross-checked == registry model_mass; virtual sites 0',
                                     'beads_with_mass_change': [i for i, (a, b) in enumerate(zip(native, masses)) if a != b]}}
    return ctx


def _correction_centres(rec, component_receipt, members, weights, box):
    import math
    import numpy as np
    selected = next(c for c in component_receipt['components'] if c['members'] == members and c['finite'] is True)
    peptides = {p['peptide_id']: p for p in rec['peptides']}
    box = np.asarray(box, dtype=float)
    centres = []
    for pid in members:
        peptide = peptides[pid]
        xyz = np.asarray([np.asarray(b['wrapped_coord'], dtype=float) + np.asarray(b['image_offset']) * box for b in peptide['beads']], dtype=float)
        require(xyz.shape == (len(weights), 3), 'correction_bead_count_ne_weights')
        shift = np.asarray(selected['finite_lattice_offsets'][pid]) * box
        total = math.fsum(weights)
        centres.append([math.fsum(weights[i] * xyz[i, k] for i in range(len(weights))) / total + shift[k] for k in range(3)])
    return np.asarray(centres, dtype=float).reshape(-1, 3)


def _correction_marks_row(marks):
    return {'kappa2': marks.get('kappa2'), 'b_nm2': marks.get('b_nm2'), 'c_nm2': marks.get('c_nm2'),
            'lambda1_nm2': marks.get('lambda1_nm2'), 'lambda2_nm2': marks.get('lambda2_nm2'), 'lambda3_nm2': marks.get('lambda3_nm2'),
            'computable': bool(marks.get('computable')), 'n_points': marks.get('n_points'), 'reason': marks.get('reason')}


def _correction_compare(ours, ref, tol):
    import math
    out = {'computable_equal': bool(ours['computable']) == bool(ref['computable'])}
    if ours['computable'] and ref['computable']:
        out['kappa2_abs_diff'] = abs(ours['kappa2'] - ref['kappa2'])
        ok = out['computable_equal'] and out['kappa2_abs_diff'] <= tol['kappa2_abs']
        # b and c are eigenvalue combinations; the three eigenvalues themselves are compared so that a uniform
        # scale change (which leaves kappa2, b and c unchanged) cannot pass unnoticed.
        for key in ('b_nm2', 'c_nm2', 'lambda1_nm2', 'lambda2_nm2', 'lambda3_nm2'):
            d = abs(ours[key] - ref[key])
            out[key + '_abs_diff'] = d
            ok = ok and d <= tol['eigen_abs_nm2'] + tol['eigen_rel'] * abs(ref[key])
        out['pass'] = ok
    else:
        out['pass'] = out['computable_equal']
    return out


def runtime_compute_frame(task):
    import time
    import numpy as np
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    ctx = RUNTIME_CONTEXT
    corr = ctx['correction']
    slot, fr = task
    identity = ctx['canonical'][slot]
    row = {'event': 'FRAME_RESULT', 'identity': identity, 'formal_science_admitted': False}
    started = time.monotonic()
    graph_module, component_module = ctx['modules']['graph'], ctx['modules']['component']
    mass_mod, marks_mod = sys.modules['wp2_m3_effective_topology_mass_coordinator_v0_1'], sys.modules['morphology_marks']
    try:
        xtc = Path(ctx['files']['xtc']['path'])
        require(stable(xtc.stat()) == ctx['xtc_stat'], 'reader_xtc_changed_before_decode')
        require(fr['frame_index'] == identity['physical_frame_index'] and fr['time_ps'] == identity['logical_time_ps'],
                'reader_frame_grid_ne')
        with XTCFile(str(xtc), 'r') as xdr:
            xdr._bytes_seek(fr['byte_offset'])
            data = xdr.read()
        require(data.time == fr['time_ps'] and data.step == fr['step']
                and data.x.shape == (ctx['natoms'], 3), 'reader_decoded_frame_ne')
        box = np.asarray(data.box, dtype=float)
        lengths = np.diag(box)
        require(np.array_equal(box, np.asarray(fr['box']).reshape(3, 3))
                and np.all(box == np.diag(lengths)), 'reader_box_ne')
        original = np.asarray(data.x[:1200 * ctx['nb']], dtype=float)
        require(np.isfinite(original).all(), 'reader_coordinates_nonfinite')
        wrapped = original % lengths
        binding = {'frame': identity, 'physical_run_id': ctx['spec']['physical_run_id'],
                   **{k: ctx['files'][k] for k in ('xtc', 'tpr', 'pass', 'grid')}, 'raw_frame': fr,
                   'decoded_peptide_xyz_f32le_sha256': sha(np.asarray(original, dtype='<f4').tobytes())}
        topo = ctx['topology']
        peptides = [{'peptide_id': f'p{mol+1:04d}', 'sequence': ctx['spec']['sequence'],
                     'identity_rows': ctx['template'], 'wrapped_coords': wrapped[mol*ctx['nb']:(mol+1)*ctx['nb']].tolist(),
                     **{k: topo[k] for k in ('bonded_edges', 'bonded_graph', 'row_ordinals', 'virtual_sites')}}
                    for mol in range(1200)]
        lanes = {}
        for lane, cutoff in zip(CORRECTION['lanes'], CORRECTION['cutoffs_nm']):
            ref_lane = corr['lanes'][lane]   # every adopted lane is present (asserted at setup); no silent skipping
            lane_started = time.monotonic()
            require(binding['decoded_peptide_xyz_f32le_sha256'] == ref_lane['xyz_sha256'][slot], 'correction_decoded_xyz_ne_stream:' + lane)
            members = ref_lane['members'][slot]
            out = {'n_members': len(members), 'reference_source': ref_lane['source']}
            if not members:
                out.update(status='NO_FINITE_OBJECT_IN_STREAM', seconds=time.monotonic() - lane_started)
                lanes[lane] = out
                continue
            subset = [peptides[int(pid[1:]) - 1] for pid in members]
            rec = ctx['modules']['producer'].build_reconstruction_receipt(lengths.tolist(), subset, ctx['closure'])
            graph_module.CUTOFF_NM = cutoff
            component_module.EXPECTED_CUTOFF_NM = cutoff
            try:
                result = ctx['modules']['coordinator'].run_reconstruction_pipeline_final(
                    rec, ctx['contracts']['reconstruction'], ctx['contracts']['association'], ctx['roots']['control'])
            finally:
                graph_module.CUTOFF_NM = CORRECTION['cutoffs_nm'][0]
                component_module.EXPECTED_CUTOFF_NM = CORRECTION['cutoffs_nm'][0]
            component = result['component']
            largest = component['largest_finite_component']
            require(component['n_components'] == 1 and largest is not None and largest['members'] == members,
                    'correction_subset_not_single_finite_component_of_same_members:' + lane)
            fid = digest(binding)
            geometry = ctx['represent'].compute_representations(ctx['mass'], rec, result, fid)
            native_rows = {rep: _correction_marks_row(geometry['representations'][rep]) for rep in CORRECTION['representations']}
            regression = {rep: _correction_compare(native_rows[rep], ref_lane['reference'][rep][slot], CORRECTION['tolerances'])
                          for rep in CORRECTION['representations']}
            require(all(r['pass'] for r in regression.values()), 'correction_reference_representation_not_reproduced:' + lane + ':' + json.dumps(regression))
            centres_native = _correction_centres(rec, component, members, corr['native_masses'], lengths.tolist())
            centres_check = None
            if len(members) >= 2:
                try:
                    reference = mass_mod.compute_largest_finite_component_kappa2(ctx['mass'], rec, result, fid)
                except mass_mod.EffectiveTopologyMassError as exc:
                    require(str(exc) == mass_mod.old_ruler.RC_ZERO_TRACE, 'correction_coordinator_error:' + str(exc))
                    reference = None
                if reference is not None and reference['status'] == 'PASS':
                    diff = float(np.max(np.abs(centres_native - np.asarray(reference['molecule_centers'], dtype=float))))
                    require(diff <= CORRECTION['tolerances']['centers_abs_nm'], 'correction_native_centres_ne_coordinator:' + repr(diff))
                    centres_check = diff
            centres_tpr = _correction_centres(rec, component, members, corr['tpr_masses'], lengths.tolist())
            tpr_marks = _correction_marks_row(marks_mod.compute_shape_marks(centres_tpr))
            native_mass_marks = native_rows['molecular_center_topology_mass_weighted']
            delta = (tpr_marks['kappa2'] - native_mass_marks['kappa2']) if (tpr_marks['computable'] and native_mass_marks['computable']) else None
            centre_shift = float(np.max(np.linalg.norm(centres_tpr - centres_native, axis=1))) if len(members) else 0.0
            out.update(status='LANE_PASS', n_components=component['n_components'], regression=regression,
                       native_centres_max_abs_diff_vs_coordinator=centres_check, reference_mass_marks=native_mass_marks,
                       tpr_mass_marks=tpr_marks, delta_kappa2_tpr_minus_reference=delta, max_molecular_centre_shift_nm=centre_shift,
                       component_receipt_digest=component['receipt_digest'], graph_receipt_digest=result['graph']['receipt_digest'],
                       seconds=time.monotonic() - lane_started)
            lanes[lane] = out
        row.update(status='TECHNICAL_FRAME_PASS', frame_binding=binding, lanes=lanes, cutoff_lanes_nm=list(CORRECTION['cutoffs_nm']),
                   correction=corr['binding'], coordinate_policy='box wrapping only; no vsite normalization',
                   inherited_from_stream=['whole-box D/F/P state', 'largest finite component selection', 'support'])
    except Exception as exc:
        row.update(status='TECHNICAL_FRAME_STOP', exception_type=type(exc).__name__, reason=str(exc))
    row['seconds'] = time.monotonic() - started
    return row
'''


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def gmx_binding():
    tool = json.loads(GMX_RECEIPT.read_bytes())['toolchain']
    return {'path': tool['binding']['gmx_realpath'], 'sha256': tool['binding']['gmx_binary_sha256'],
            'receipt': TRANSPORT._file_identity(GMX_RECEIPT)}, dict(tool['execution_env'])


def correction_literal(remote_root, lanes=LANES):
    gmx, env = gmx_binding()
    return {'remote_root': remote_root, 'lanes': list(lanes), 'cutoffs_nm': [LANE_CUTOFF[l] for l in lanes], 'representations': list(REPS),
            'tolerances': dict(TOLERANCES), 'gmx': {'path': gmx['path'], 'sha256': gmx['sha256']}, 'execution_env': env,
            'moltype': 'PEP_0', 'policy': 'subset reconstruction of the stream-selected finite component; reference reproduced then masses swapped'}


def render_program(spec, bindings, literal):
    bundle = READER.build_program(spec, bindings)
    program = bundle['program']
    for line in PROLOGUE_LINES:
        require(line in program, 'M3_decode_prologue_drifted:' + line)
    require(program.count(TRAILER) == 1, 'M3_reader_trailer_not_unique')
    program = program.replace(TRAILER, OVERRIDE.replace('__CORRECTION_LITERAL__', repr(literal)) + TRAILER)
    ast.parse(program)
    digest = sha(program.encode())
    return {'program': program, 'program_sha256': digest, 'base_program_sha256': bundle['program_sha256'],
            'input_binding_digest': bundle['input_binding_digest'],
            'local_start': {'event': 'LOCAL_READER_START', 'program_sha256': digest, 'base_program_sha256': bundle['program_sha256'],
                            'source_sha256': bindings['local_code_sha256']['reader'], 'planned_slots': 600, 'mass_correction_lanes': list(LANES)}}


def _stream_records(path, expected_sha=None):
    raw = Path(path).read_bytes()
    if expected_sha:
        require(sha(raw) == expected_sha, 'M3_stream_sha_ne:' + str(path))
    return [json.loads(line) for line in raw.splitlines()], sha(raw)


def _bitset(members):
    raw = bytearray(150)
    for pid in members:
        i = int(pid[1:]) - 1
        raw[i >> 3] |= 1 << (i & 7)
    return bytes(raw).hex()


def _lane_entry(frames, lane_key, source):
    """600 frame rows -> per-slot member bitsets, decode digests and reference marks for one lane."""
    bits, xyz, ref = [None] * 600, [None] * 600, {rep: [None] * 600 for rep in REPS}
    for fr in frames:
        require(fr['status'] == 'TECHNICAL_FRAME_PASS', 'M3_reference_frame_not_pass')
        lane_row = fr['lanes'][lane_key] if lane_key else fr
        require(lane_row['status'] == 'TECHNICAL_FRAME_PASS', 'M3_reference_lane_not_pass')
        slot = lane_row['identity']['logical_time_slot']
        geometry = lane_row['geometry']
        bits[slot] = _bitset(geometry['component_members'])
        xyz[slot] = lane_row['frame_binding']['decoded_peptide_xyz_f32le_sha256']
        for rep in REPS:
            m = geometry['representations'][rep]
            ref[rep][slot] = {'kappa2': m.get('kappa2'), 'b_nm2': m.get('b_nm2'), 'c_nm2': m.get('c_nm2'),
                              **{k: m.get(k) for k in EIGEN_KEYS}, 'computable': bool(m.get('computable'))}
    require(all(b is not None for b in bits) and all(x is not None for x in xyz), 'M3_reference_slots_incomplete')
    return {'members_bitset_hex': bits, 'xyz_sha256': xyz, 'reference': ref, 'source': source}


def build_payload(spec, baseline_rows, cutoff_dirs, lanes):
    """One run -> gzip/base64 payload holding, for EVERY adopted lane, 600 member bitsets, decode digests and reference marks.
    Fail-closed: a run whose sources cannot supply an adopted lane is refused here, never silently rendered with fewer lanes."""
    stem = spec['arm'] + '__' + spec['physical_run_id']
    base = [r for r in baseline_rows if r['spec']['run_id'] == spec['run_id']]
    require(len(base) == 1, 'M3_baseline_job_not_unique:' + spec['run_id'])
    records, digest = _stream_records(base[0]['path'], base[0]['expected_sources']['stream_identity']['sha256'])
    frames = [r for r in records if r.get('event') == 'FRAME_RESULT']
    require(len(frames) == 600, 'M3_baseline_frames_ne_600')
    found = {'0.60': _lane_entry(frames, None, {'kind': 'baseline_stream', 'path': base[0]['path'], 'sha256': digest})}
    for directory in cutoff_dirs:
        candidate = Path(directory) / (stem + '.jsonl')
        if candidate.is_file():
            recs, cdigest = _stream_records(candidate)
            cframes = [r for r in recs if r.get('event') == 'FRAME_RESULT']
            require(len(cframes) == 600 and all('lanes' in f for f in cframes), 'M3_cutoff_stream_shape_ne:' + str(candidate))
            for lane in ('0.55', '0.50'):
                found[lane] = _lane_entry(cframes, lane, {'kind': 'cutoff_combined_stream', 'path': str(candidate), 'sha256': cdigest})
            break
    missing = [lane for lane in lanes if lane not in found]
    require(not missing, 'M3_adopted_lane_missing_for_run:' + spec['physical_run_id'] + ':' + json.dumps(missing))
    payload = {'schema': SCHEMA + '.payload', 'run_id': spec['run_id'], 'physical_run_id': spec['physical_run_id'],
               'lanes': {lane: found[lane] for lane in lanes}}
    blob = gzip.compress(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode(), 9)
    return {'correction_b64': base64.b64encode(blob).decode(), 'correction_sha256': sha(blob), 'lanes_available': list(lanes)}


def prepare_candidate(*, roster, output_root, remote_root, cutoff_dirs, lanes=LANES):
    require(all(l in LANE_CUTOFF for l in lanes) and len(set(lanes)) == len(lanes) and lanes, 'M3_adopted_lanes_invalid')
    manifest_path = json.loads((DERIV / 'M3_cutoff_candidate_all_w48.json').read_bytes())['source_manifest']['path']
    raw = Path(manifest_path).read_bytes()
    manifest = json.loads(raw)
    baseline_rows = json.loads(BASELINE_JOBS.read_bytes())
    specs = [r for r in INPUTS.canonical_runs() if r['arm'].startswith('M3_') and (roster == 'all' or r['physical_run_id'] in roster)]
    require(len(specs) == (228 if roster == 'all' else len(roster)), 'M3_roster_not_resolved')
    literal = correction_literal(remote_root, lanes)
    jobs = []
    for spec in specs:
        spec2, binding = MANIFEST.reader_bindings(manifest, spec['run_id'], cpu_workers=LIMITS['cpu_workers_per_run'], deadline_seconds=LIMITS['deadline_seconds_per_run'])
        require(spec2 == spec, 'M3_spec_ne_manifest')
        rendered = render_program(spec, binding, literal)
        payload = build_payload(spec, baseline_rows, cutoff_dirs, lanes)
        jobs.append({'spec': spec, 'bindings': binding, 'program_sha256': rendered['program_sha256'], 'base_program_sha256': rendered['base_program_sha256'],
                     'input_binding_digest': rendered['input_binding_digest'], **payload})
    root = Path(output_root)
    root.mkdir(parents=True, exist_ok=True)
    candidate = {'schema': SCHEMA, 'status': 'RENDERED_NOT_EXECUTED_WAITS_FOR_USER_ADOPTION_AND_CUTOFF_BATCH_END',
                 'source_manifest': {'path': manifest_path, 'size': len(raw), 'sha256': sha(raw)}, 'source_manifest_digest': manifest['manifest_digest'],
                 'roster': 'all' if roster == 'all' else list(roster), 'pilot_rule': PILOT_RULE, 'remote_root': remote_root,
                 'connection': json.loads((DERIV / 'M3_cutoff_candidate_all_w48.json').read_bytes())['connection'],
                 'limits': dict(LIMITS), 'lanes': list(lanes), 'cutoffs_nm': [LANE_CUTOFF[l] for l in lanes], 'tolerances': dict(TOLERANCES),
                 'regression_fields': ['kappa2', 'b_nm2', 'c_nm2', *EIGEN_KEYS, 'computable'], 'correction_literal': literal,
                 'lane_completeness': 'every run carries exactly the adopted lane set; asserted at render time and again at runtime setup',
                 'cutoff_stream_dirs': [str(d) for d in cutoff_dirs], 'baseline_jobs': TRANSPORT._file_identity(BASELINE_JOBS),
                 'jobs': jobs, 'local_reader_source_sha256': READER.code_manifest(),
                 'code': {Path(m.__file__).name: TRANSPORT._file_identity(Path(m.__file__).resolve()) for m in (sys.modules[__name__], M3C, READER, TRANSPORT, MANIFEST, INPUTS, W, R1)},
                 'pre_declared_expectation': EXPECTATION,
                 'exits': {'reproduction_failure': 'worker JOB_STOP on the first non-reproduced frame; locate the implementation problem; no corrected statistics published',
                           'reproduction_pass': 'report wall time and per-case differences; full-panel completion or explicit narrowing of the paper claim is a separate author decision'},
                 'not_an_exit': 'small differences in pilot runs never end the full correction; the primary representation target is fixed',
                 'tpr_parser_validation': 'nine KFF/FKF/FFK real TPR dump excerpts (2026-09-07) parse to 3x72 + 8x54 = 648 per peptide; VSite path awaits a W-containing run'}
    candidate['candidate_digest'] = READER.digest(candidate)
    tag = ('all' if roster == 'all' else '_'.join(roster)) + '_lanes' + ''.join(l.replace('.', '') for l in lanes)
    path = root / ('M3_mass_correction_candidate_%s.json' % tag)
    require(not path.exists(), 'M3_candidate_exists:' + str(path))
    path.write_bytes((json.dumps(candidate, ensure_ascii=False, sort_keys=True, indent=1) + '\n').encode())
    print(json.dumps({'status': candidate['status'], 'candidate': str(path), 'file_sha256': sha(path.read_bytes()), 'runs': len(jobs), 'lanes': list(lanes),
                      'payload_bytes': sum(len(j['correction_b64']) for j in jobs)}, ensure_ascii=False))
    return path


def _template_and_jobs(candidate):
    manifest = json.loads(Path(candidate['source_manifest']['path']).read_bytes())
    # JSON round-trips sort dict keys and the program embeds repr(literal): rebuild the live literal and require equality.
    literal = correction_literal(candidate['remote_root'], tuple(candidate['lanes']))
    require(literal == candidate['correction_literal'], 'M3_correction_literal_ne_candidate')
    template, jobs = None, []
    for job in candidate['jobs']:
        spec, bindings = MANIFEST.reader_bindings(manifest, job['spec']['run_id'], cpu_workers=candidate['limits']['cpu_workers_per_run'],
                                                  deadline_seconds=candidate['limits']['deadline_seconds_per_run'])
        require(spec == job['spec'] and bindings == job['bindings'], 'M3_live_bindings_ne_candidate')
        rendered = render_program(spec, bindings, literal)
        require(rendered['program_sha256'] == job['program_sha256'], 'M3_program_changed_since_candidate')
        spec_line, binding_line = 'SPEC=' + repr(spec), 'BINDINGS=' + repr(bindings)
        source = rendered['program']
        require(source.count(spec_line + '\n') == source.count(binding_line + '\n') == 1, 'M3_template_variable_not_unique')
        current = source.replace(spec_line + '\n', 'SPEC=__SPEC_LITERAL__\n').replace(binding_line + '\n', 'BINDINGS=__BINDINGS_LITERAL__\n')
        template = current if template is None else template
        require(template == current, 'M3_template_varies_across_runs')
        wjob = {'spec': spec, 'spec_literal': repr(spec), 'bindings_literal': repr(bindings), 'program_sha256': rendered['program_sha256'],
                'input_binding_digest': rendered['input_binding_digest'], 'local_start': rendered['local_start'],
                'correction_b64': job['correction_b64'], 'correction_sha256': job['correction_sha256'], 'lanes_available': job['lanes_available']}
        require(W.materialize(template, wjob) == source, 'M3_template_not_exact')
        jobs.append(wjob)
    return template, jobs


def prepare_detached(candidate_path, *, adopted_file_sha256, local_root, scope=''):
    require(READER._is_sha(adopted_file_sha256), 'M3_explicit_user_adoption_required')
    raw = Path(candidate_path).read_bytes()
    candidate = json.loads(raw)
    require(sha(raw) == adopted_file_sha256, 'M3_candidate_sha_ne_user_adoption')
    root = Path(local_root)
    require(not root.exists(), 'M3_detached_local_root_exists')
    manifest_raw = Path(candidate['source_manifest']['path']).read_bytes()
    require(sha(manifest_raw) == candidate['source_manifest']['sha256'], 'M3_source_manifest_changed')
    manifest = json.loads(manifest_raw)
    template, jobs = _template_and_jobs(candidate)
    worker = M3C._worker_bytes()
    root.mkdir(mode=0o700)
    plan = {'host': manifest['host'], 'boot_id': manifest['boot_id'], 'remote_root': candidate['remote_root'], 'resource_claim_path': manifest['anchors']['resource_claim_path'],
            'reused_completed_runs': 0, 'remaining_runs': len(jobs), 'canonical_total': len(jobs), 'jobs': jobs,
            'worker_sha256': sha(worker), 'template_sha256': sha(template.encode()), 'reader_source_sha256': READER.code_manifest()['reader'],
            'CPU_workers': candidate['limits']['cpu_workers_per_run'],
            'authorization': (scope + ' | ' if scope else '') + 'candidate sha ' + adopted_file_sha256 + '; M3 mass-consistency correction (TPR masses), lanes '
                             + json.dumps(candidate['lanes']) + ', roster ' + json.dumps(candidate['roster']) + '; read-only; no MD',
            'max_simultaneous_runs': 1, 'automatic_analysis_retry': False, 'new_writes_only_under': candidate['remote_root'],
            'lanes': candidate['lanes'], 'cutoffs_nm': candidate['cutoffs_nm'], 'candidate_file_sha256': adopted_file_sha256,
            'worker_generalisation': 'canonical_total read from plan (round-2 worker otherwise byte-identical)'}
    plan['plan_digest'] = W.digest(plan)
    files = {'batch.json': (json.dumps(plan, ensure_ascii=False, sort_keys=True) + '\n').encode(), 'runtime_template.py': template.encode(), 'worker.py': worker}
    require(all(len(v) < 12000000 for v in files.values()) and sum(len(v) for v in files.values()) < 15500000, 'M3_deployment_archive_too_large_for_bootstrap')
    with tarfile.open(root / 'deployment.tar', 'x') as tar:
        for name, data in files.items():
            info = tarfile.TarInfo(name)
            info.size, info.mode = len(data), 0o444
            tar.addfile(info, io.BytesIO(data))
    record = {'schema': 'm3-mass-correction-detached-plan-v0.1', 'remote_plan': plan,
              'candidate': {'path': str(Path(candidate_path).resolve()), 'size': len(raw), 'sha256': adopted_file_sha256}, 'candidate_digest': candidate['candidate_digest'],
              'local_root': str(root), 'deployment_tar': TRANSPORT._file_identity(root / 'deployment.tar'), 'pre_declared_expectation': candidate['pre_declared_expectation'],
              'pilot_rule': candidate['pilot_rule'], 'exits': candidate['exits'], 'script_sha256': sha(Path(__file__).read_bytes()), 'MD': 0}
    record['record_digest'] = W.digest(record)
    (root / 'detached_plan.json').write_bytes((json.dumps(record, sort_keys=True, ensure_ascii=False, indent=1, allow_nan=False) + '\n').encode())
    print(json.dumps({'status': 'M3_MASS_CORRECTION_DETACHED_PREPARED', 'runs': len(jobs), 'CPU_workers': plan['CPU_workers'], 'plan_digest': plan['plan_digest'][:16],
                      'local_root': str(root), 'archive_bytes': (root / 'deployment.tar').stat().st_size}))


def deploy_detached(local_root):
    """Same bootstrap as the cutoff batch (three-file archive, fresh remote root, claim absent, worker sha pinned)."""
    M3C.deploy_detached(local_root)


def collect_detached(local_root):
    """Read-only: fetch events and completed streams from the remote root into <local_root>/streams; verify identities."""
    root = Path(local_root)
    record = json.loads((root / 'detached_plan.json').read_bytes())
    plan = record['remote_plan']
    launch = json.loads((root / 'deployment.json').read_bytes())
    require(launch['plan_digest'] == plan['plan_digest'], 'M3_launch_plan_ne')
    fetch = R1.ssh_command() + [shlex.join(['bash', '-c', 'cat ' + shlex.quote(plan['remote_root'] + '/events.jsonl')])]
    ev_raw = subprocess.run(fetch, stdin=subprocess.DEVNULL, capture_output=True, timeout=120)
    require(ev_raw.returncode == 0, 'M3_events_fetch_rc:' + str(ev_raw.returncode))
    stamp = hashlib.sha256(ev_raw.stdout).hexdigest()[:8]
    (root / ('events_snapshot_%s.jsonl' % stamp)).write_bytes(ev_raw.stdout)
    events = [json.loads(line) for line in ev_raw.stdout.splitlines()]
    done = [e for e in events if e['event'] == 'JOB_COMPLETE']
    stops = [e for e in events if e['event'] == 'JOB_STOP']
    files = {'streams/' + Path(e['completed_job']['output']['path']).name: e['completed_job']['output'] for e in done}
    for e in stops:
        stem = [j for j in plan['jobs'] if j['spec']['run_id'] == e['failure']['run_id']][0]['spec']
        files['streams/' + stem['arm'] + '__' + stem['physical_run_id'] + '.jsonl'] = None
    program = M3C._collect_reusable.__code__.co_consts[[i for i, c in enumerate(M3C._collect_reusable.__code__.co_consts) if isinstance(c, str) and c.startswith('import pathlib,socket,sys,tarfile')][0]]
    cfg = {'host': plan['host'], 'files': {name: plan['remote_root'] + '/' + name for name in sorted(files)}}
    program = program.replace('CONFIG', repr(cfg), 1)
    out_dir = root / 'streams'
    out_dir.mkdir(exist_ok=True)
    result = subprocess.run(R1.ssh_command() + [shlex.join(['<node-conda>/bin/python', '-B', '-c', program])], stdin=subprocess.DEVNULL, capture_output=True, timeout=1800)
    require(result.returncode == 0, 'M3_collect_rc:' + str(result.returncode) + ':' + result.stderr.decode(errors='replace')[:400])
    with tarfile.open(fileobj=io.BytesIO(result.stdout)) as tar:
        for member in tar.getmembers():
            data = tar.extractfile(member).read()
            expected = files.get(member.name)
            if expected:
                require(sha(data) == expected['sha256'] and len(data) == expected['size'], 'M3_collected_stream_identity_ne:' + member.name)
            target = out_dir / Path(member.name).name
            if not target.exists():
                target.write_bytes(data)
    summary = {'completed': [e['run_id'] for e in done], 'stopped': [e['failure'] for e in stops], 'events': len(events),
               'durations_s': {e['run_id']: None for e in done}}
    starts = {e['run_id']: e['utc'] for e in events if e['event'] == 'JOB_START'}
    import datetime
    for e in done:
        t0, t1 = datetime.datetime.fromisoformat(starts[e['run_id']]), datetime.datetime.fromisoformat(e['utc'])
        summary['durations_s'][e['run_id']] = (t1 - t0).total_seconds()
    (root / ('collection_%s.json' % stamp)).write_bytes((json.dumps(summary, ensure_ascii=False, indent=1) + '\n').encode())
    print(json.dumps(summary, ensure_ascii=False))


def summarize(local_root):
    """Per run and lane: reproduction status, timing, descriptive TPR-minus-reference kappa2 differences (no gate).
    A run is COMPLETE only with 600 passing frames covering every adopted lane; anything else is marked
    INCOMPLETE_DIAGNOSTIC_ONLY and excluded from the scientific summary list."""
    import statistics as st
    root = Path(local_root)
    record = json.loads((root / 'detached_plan.json').read_bytes())
    adopted = record['remote_plan']['lanes']
    out = {'adopted_lanes': adopted, 'complete_runs': [], 'incomplete_runs': [], 'runs': {}}
    for path in sorted((root / 'streams').glob('*.jsonl')):
        records = [json.loads(line) for line in path.read_bytes().splitlines()]
        frames = [r for r in records if r.get('event') == 'FRAME_RESULT']
        stops = [r for r in frames if r['status'] != 'TECHNICAL_FRAME_PASS']
        lane_ok = all(set(r.get('lanes', {})) == set(adopted) and all(v.get('status') in ('LANE_PASS', 'NO_FINITE_OBJECT_IN_STREAM') for v in r['lanes'].values())
                      for r in frames if r['status'] == 'TECHNICAL_FRAME_PASS')
        complete = len(frames) == 600 and not stops and lane_ok
        entry = {'status': 'COMPLETE' if complete else 'INCOMPLETE_DIAGNOSTIC_ONLY_NOT_FOR_SCIENTIFIC_SUMMARY',
                 'frames': len(frames), 'stops': [r.get('reason') for r in stops][:3], 'lanes': {}}
        for lane in adopted:
            rows = [r['lanes'][lane] for r in frames if r['status'] == 'TECHNICAL_FRAME_PASS' and lane in r.get('lanes', {})]
            passed = [r for r in rows if r.get('status') == 'LANE_PASS']
            deltas = [r['delta_kappa2_tpr_minus_reference'] for r in passed if r.get('delta_kappa2_tpr_minus_reference') is not None]
            shifts = [r['max_molecular_centre_shift_nm'] for r in passed]
            if rows:
                entry['lanes'][lane] = {'frames_with_object': len(passed), 'frames_without_object': sum(1 for r in rows if r.get('status') == 'NO_FINITE_OBJECT_IN_STREAM'),
                                       'seconds_per_frame_median': st.median(r['seconds'] for r in rows),
                                       'delta_kappa2_abs_median': st.median(abs(d) for d in deltas) if deltas else None,
                                       'delta_kappa2_abs_max': max(abs(d) for d in deltas) if deltas else None,
                                       'delta_kappa2_signed_median': st.median(deltas) if deltas else None,
                                       'centre_shift_nm_median': st.median(shifts) if shifts else None, 'centre_shift_nm_max': max(shifts) if shifts else None}
        if frames:
            entry['beads_with_mass_change'] = frames[0].get('correction', {}).get('beads_with_mass_change')
            entry['seconds_per_frame_total_median'] = st.median(r['seconds'] for r in frames)
        out['runs'][path.stem] = entry
        (out['complete_runs'] if complete else out['incomplete_runs']).append(path.stem)
    (root / 'summary.json').write_bytes((json.dumps(out, ensure_ascii=False, indent=1) + '\n').encode())
    print(json.dumps(out, ensure_ascii=False, indent=1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--prepare', action='store_true')
    ap.add_argument('--roster', default='AMF_s1,KTS_s1,WQF_s1', help="comma-separated physical run ids or 'all'")
    ap.add_argument('--output-root', default=str(DERIV / 'M3_mass_correction'))
    ap.add_argument('--remote-root', default='<node>/m3_first_paper_mass_correction_pilot_v0_1')
    ap.add_argument('--cutoff-stream-dirs', default=str(DERIV / 'M3_cutoff_detached_v0_3' / 'reused_streams'))
    ap.add_argument('--lanes', default='0.60,0.55,0.50', help='adopted lane set; every run must carry exactly these lanes')
    ap.add_argument('--prepare-detached')
    ap.add_argument('--adopted-sha')
    ap.add_argument('--local-root')
    ap.add_argument('--scope', default='')
    ap.add_argument('--deploy-detached')
    ap.add_argument('--collect')
    ap.add_argument('--summarize')
    args = ap.parse_args(argv)
    if args.prepare:
        roster = 'all' if args.roster == 'all' else tuple(args.roster.split(','))
        dirs = [Path(d) for d in args.cutoff_stream_dirs.split(',') if d]
        prepare_candidate(roster=roster, output_root=args.output_root, remote_root=args.remote_root, cutoff_dirs=dirs, lanes=tuple(args.lanes.split(',')))
    elif args.prepare_detached:
        prepare_detached(args.prepare_detached, adopted_file_sha256=args.adopted_sha, local_root=args.local_root, scope=args.scope)
    elif args.deploy_detached:
        deploy_detached(args.deploy_detached)
    elif args.collect:
        collect_detached(args.collect)
    elif args.summarize:
        summarize(args.summarize)
    else:
        ap.print_help()
    return 0


if __name__ == '__main__':
    sys.exit(main())
