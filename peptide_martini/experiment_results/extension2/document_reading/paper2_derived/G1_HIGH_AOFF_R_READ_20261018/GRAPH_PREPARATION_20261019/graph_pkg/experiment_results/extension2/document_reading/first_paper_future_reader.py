"""Future arms: byte-bound sparse XTC reader, actual TPR masses, matched null.

Runs as the program of first_paper_future_batch; reads one request on stdin.
No MD, legacy production authentication, trajectory writes or rule tuning.
Physical run receipt, explicit segment layout, actual TPR and new null are
required. Geometry/statistics primitives are reused; old modules stay intact.
"""
from __future__ import annotations
import hashlib
import json
import math
from pathlib import Path
import sys


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(',', ':'),
                      allow_nan=False).encode()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def read_bound(identity):
    path = Path(identity['path'])
    require(path.is_absolute() and not path.is_symlink() and path.is_file(), 'input_not_regular')
    before = path.stat()
    raw = path.read_bytes()
    after = path.stat()
    require((before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns, before.st_ctime_ns) ==
            (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns),
            'input_changed_during_read')
    require(len(raw) == identity['size'] and sha(raw) == identity['sha256'], 'input_bytes_ne')
    return raw


def bootstrap(request):
    # The batch copies this entry point into .partial. Imports therefore use
    # the explicitly bound code list, not this copied program's directory.
    files = request['code']
    require(files, 'bound_code_empty')
    for row in files:
        read_bound(row)
    for directory in sorted({str(Path(row['path']).parent) for row in files}):
        sys.path.insert(0, directory)
    import first_paper_future_identity as identity
    import first_paper_future_mass as mass
    import first_paper_future_null as null
    import first_paper_future_contacts as contacts
    import morphology_marks as marks
    import association_contract as assoc
    import gate1b_late_marks_extract as m2
    import wp2_m3_reconstruction_gates_v0_1 as gates
    import wp2_m3_exact38_itp_closure_adapter_v0_1 as topology
    return dict(identity=identity, mass=mass, null=null, contacts=contacts,
                marks=marks, assoc=assoc, m2=m2, gates=gates, topology=topology)


def validate_input_references(value, permitted):
    if isinstance(value, dict):
        if {'path', 'size', 'sha256'} <= set(value):
            key = tuple(value[k] for k in ('path', 'size', 'sha256'))
            require(key in permitted, 'binding_file_not_in_batch_inputs:' + str(value['path']))
        for child in value.values():
            validate_input_references(child, permitted)
    elif isinstance(value, list):
        for child in value:
            validate_input_references(child, permitted)


def validate_run_binding(spec, binding, receipt):
    require(binding.get('schema') == 'future-reader-bindings-v1', 'reader_binding_schema')
    require(binding['run_id'] == spec['run_id'], 'reader_run_id_ne')
    require(receipt.get('status') == 'B3_RUN_TECHNICAL_PASS', 'physical_run_not_complete')
    for key in ('sequence', 'replicate', 'arm'):
        require(receipt.get(key) == spec[key], 'physical_run_identity_ne:' + key)
    require(receipt['packing']['n_molecules_actual'] == spec['n_molecules'], 'physical_run_N_ne')
    require(receipt['trajectory']['md_tpr_sha256'] == binding['tpr']['sha256'], 'physical_TPR_ne')
    require(receipt['trajectory']['md_gro_sha256'] == binding['gro']['sha256'], 'physical_GRO_ne')
    require(receipt.get('pipeline') == spec['pipeline'], 'physical_pipeline_ne')
    require(not receipt.get('incomplete_reasons'), 'physical_receipt_incomplete_reasons')
    # The explicit manifest is allowed to describe legacy -noappend or append.
    # Each selected physical file must already be represented by the run receipt.
    trajectory = receipt['trajectory']
    described = []
    if isinstance(trajectory.get('md_xtc'), dict):
        described.append(trajectory['md_xtc'])
    described.extend(trajectory.get('segments', []))
    sha_set = {r.get('sha256') for r in described if isinstance(r, dict)}
    require(all(row['file']['sha256'] in sha_set for row in binding['segments']),
            'physical_segment_not_in_run_receipt')
    require(trajectory.get('last_ps', -1) >= spec['duration_ps'], 'physical_run_too_short')
    require(receipt['packing']['peptide_itp_sha256'] == binding['adapted_itp']['sha256'],
            'physical_adapted_ITP_ne')
    native = receipt['packing'].get('native_itp_sha256')
    require(native in (None, binding['native_itp']['sha256']) and
            (spec['pipeline'] == 'M2' or native is not None), 'physical_native_ITP_ne')


def validate_gro(raw, registry, total_atoms):
    lines = raw.decode('ascii').splitlines()
    n = registry['n_molecules']; beads = registry['beads']; count = n * len(beads)
    require(int(lines[1]) == total_atoms and len(lines) == total_atoms + 3, 'GRO_total_atoms_ne_TPR')
    for i, line in enumerate(lines[2:count + 2]):
        bead = beads[i % len(beads)]
        require(line[5:10].strip() == bead['residue'] and line[10:15].strip() == bead['bead_name']
                and int(line[15:20]) == (i + 1) % 100000, 'GRO_particle_order_ne_TPR_registry')
    return True


def validate_null_binding(context, spec, binding, receipt, registry):
    import numpy as np
    require(context['physical_files_verified'] and context['cohort'] == spec['cohort_id'],
            'null_not_physical_or_cohort_ne')
    asset = context['assets'][spec['sequence']]
    require(asset['registry_beads'] == registry['beads'], 'null_registry_ne_actual_TPR_registry')
    require(all(asset['itp'][key] == binding['native_itp'][key] for key in ('size', 'sha256')),
            'null_native_topology_ne_reader')
    boxes = [row for row in context['boxes'][spec['sequence']]
             if row['replicate'] == spec['replicate']]
    require(len(boxes) == 1, 'null_current_replicate_box_missing')
    actual = np.asarray(receipt['equilibration']['npt_end_box_nm'], dtype=float)
    if actual.shape == (3, 3):
        require(np.allclose(actual, np.diag(np.diag(actual)), rtol=0, atol=1e-7),
                'NPT_box_not_orthorhombic')
        actual = np.diag(actual)
    require(actual.shape == (3,) and np.allclose(actual, boxes[0]['box_nm'], rtol=0, atol=1e-4),
            'null_box_ne_current_run_NPT')


def scan_selected(segment, wanted, scanner_source):
    """Reuse frozen header/byte scanner with explicit segment time origins.

    Only its two zero-origin expressions are generalized. All atom/grid/hash/
    compressed-payload checks remain byte-for-byte the same source.
    """
    from second_paper_m3_xtc_grid_readonly_20260907 import scanner_namespace
    replacements = {
        'expected_step = frame_index * expected_step_delta':
            'expected_step = _future_first_step + frame_index * expected_step_delta',
        'expected_time = frame_index * cadence':
            'expected_time = _future_first_time + frame_index * cadence'}
    for old, new in replacements.items():
        require(scanner_source.count(old) == 1, 'scanner_source_shape_changed')
        scanner_source = scanner_source.replace(old, new)
    ns, captured = scanner_namespace(scanner_source, set(wanted))
    ns['_future_first_step'] = segment['first_step']
    ns['_future_first_time'] = segment['first_time_ps']
    identity = segment['file']
    path = Path(identity['path']); before = path.stat()
    require(not path.is_symlink() and before.st_size == identity['size'], 'XTC_source_size_ne')
    with path.open('rb') as handle:
        result = ns['_scan_stream'](handle, identity['size'], expected_size=identity['size'],
            expected_sha256=identity['sha256'], expected_frames=segment['frames'],
            expected_step_delta=segment['step_stride'],
            expected_time_delta_ps=segment['stride_ps'])
    after = path.stat()
    require((before.st_ino, before.st_size, before.st_mtime_ns, before.st_ctime_ns) ==
            (after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns), 'XTC_changed')
    require({r['frame_index'] for r in captured} == set(wanted), 'sparse_selection_incomplete')
    return captured, result


def iter_frames(spec, binding, identity_module, scanner_source):
    import numpy as np
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    planned = identity_module.build_frame_rows(spec)
    by_name = {r['name']: r for r in binding['segments']}
    require(len(by_name) == len(binding['segments']), 'duplicate_segment_binding')
    require(set(by_name) == {s['name'] for s in spec['segments']}, 'segment_names_ne_spec')
    total = 0
    for segment_spec in spec['segments']:
        segment = by_name[segment_spec['name']]
        require(segment['stride_ps'] == segment_spec['xtc_stride_ps'] == 20,
                'future_XTC_stride_ne_20ps')
        require(segment['first_time_ps'] == segment_spec['start_ps'] - segment_spec['time_offset_ps']
                and segment['step_stride'] == 1000
                and segment['first_step'] * .02 == segment['first_time_ps'],
                'segment_time_origin_or_dt_ne_spec')
        require(segment['frames'] ==
                (segment_spec['end_ps'] - segment_spec['start_ps']) // 20 + 1,
                'segment_physical_duration_ne_spec')
        rows = [r for r in planned if r['physical_segment'] == segment_spec['name']]
        chosen = {}
        for row in rows:
            source_time = row['logical_time_ps'] - segment_spec['time_offset_ps']
            index = (source_time - segment['first_time_ps']) / segment['stride_ps']
            require(index == int(index) and 0 <= index < segment['frames'], 'slot_not_on_physical_grid')
            require(int(index) not in chosen, 'duplicate_source_frame')
            chosen[int(index)] = row
        captured, scan = scan_selected(segment, chosen, scanner_source)
        with XTCFile(segment['file']['path'], 'r') as handle:
            for source in captured:
                handle._bytes_seek(source['byte_offset'])
                frame = handle.read()
                require(int(frame.step) == source['step'] and float(frame.time) == source['time_ps'],
                        'decoded_frame_identity_ne_scan')
                xyz = np.asarray(frame.x, dtype=float)
                box = np.asarray(frame.box, dtype=float)
                require(xyz.shape == (scan['natoms'], 3) and np.isfinite(xyz).all()
                        and np.allclose(box.ravel(), source['box'], rtol=0, atol=1e-6),
                        'decoded_frame_shape_or_box_ne_scan')
                total += 1
                yield chosen[source['frame_index']], xyz, box, source
    require(total == spec['expected_frames'], 'decoded_frame_total_ne_spec')


def representations(graph_frame, association, masses, beads, marks_module):
    import numpy as np
    selected = association['largest_finite_component']
    members = selected['members'] if selected else []
    centers, centroids, points, ids, names = [], [], [], [], []
    box = np.asarray(graph_frame['box'])
    for ordinal, pid in enumerate(members):
        peptide = graph_frame['peptides'][pid]
        # Exactly the reconstruction representation used by the frozen ruler,
        # not the virtual-site constructor's higher-precision surrogate.
        xyz = np.asarray(peptide['coords']) + np.asarray(peptide['image_offsets']) * box
        shift = np.asarray(selected['finite_lattice_offsets'][pid]) * box
        molecule_index = int(pid[1:]) - 1 if pid.startswith('p') else int(pid)
        weights = masses[molecule_index]
        require(len(weights) == len(beads) and min(weights) >= 0 and sum(weights) > 0,
                'TPR_mass_shape_invalid')
        centers.append([math.fsum(weights[i] * xyz[i, k] for i in range(len(beads))) /
                        math.fsum(weights) + shift[k] for k in range(3)])
        centroids.append(xyz.mean(axis=0) + shift)
        points.extend(xyz + shift)
        ids.extend([ordinal] * len(beads))
        names.extend(b['bead_name'] for b in beads)
    xyz = np.asarray(points).reshape(-1, 3)
    ids = np.asarray(ids, dtype=int); bb = np.asarray([n == 'BB' for n in names], dtype=bool)
    clouds = {'molecular_center_topology_mass_weighted': (np.asarray(centers).reshape(-1, 3), None),
              'molecular_center_equal_bead_centroid': (np.asarray(centroids).reshape(-1, 3), None),
              'backbone_bead_cloud': (xyz[bb], ids[bb]), 'all_bead_cloud': (xyz, ids)}
    out = {}
    for name, (cloud, molecule_ids) in clouds.items():
        kwargs = {} if molecule_ids is None else {
            'point_weights': marks_module._equal_molecule_point_weights(molecule_ids)}
        mark = marks_module.compute_shape_marks(cloud, **kwargs)
        out[name] = {**mark, 'measurement_computable': mark['computable'],
                     'measurement_analysis_eligible': len(members) >= 4 and mark['computable']}
    return {'component_members': members, 'n_molecules': len(members),
            'component_is_finite': bool(selected), 'representations': out}


def reconstruct_m3(xyz, box_matrix, registry, topology, modules):
    import numpy as np
    require(np.allclose(box_matrix, np.diag(np.diag(box_matrix)), rtol=0, atol=1e-7),
            'triclinic_box_unsupported')
    box = np.diag(box_matrix).tolist()
    require(all(math.isfinite(v) and v > 0 for v in box), 'invalid_box')
    beads = registry['beads']; nb = len(beads)
    require(len(xyz) >= registry['n_molecules'] * nb, 'solute_prefix_short')
    gates = modules['gates']
    gates.compute_support_from_itp(topology['bonded_edges'], box, nb,
                                   virtual_sites=topology['virtual_sites'])
    wrapped = np.mod(xyz[:registry['n_molecules'] * nb], box)
    peptides = {}
    for i in range(registry['n_molecules']):
        coords = wrapped[i*nb:(i+1)*nb].tolist()
        reconstruction = gates.mic_reconstruct(coords, topology['bonded_graph'], box,
            topology['row_ordinals'], virtual_sites=topology['virtual_sites'])
        peptides['p%04d' % (i + 1)] = {'coords': coords, 'image_offsets': reconstruction['image_offsets']}
    return {'box': box, 'peptides': peptides,
            'reconstruction_source_sha256': sha(canonical({'registry': registry['registry_digest'],
                'positions': wrapped.tolist(), 'box': box}))}


def measure_frame(identity, xyz, box, registry, mass_context, nulls, modules, topology=None):
    import numpy as np
    observations = {}
    n = registry['n_molecules']; beads = registry['beads']; nb = len(beads)
    if registry['model_variant'] == 'M3':
        graph_frame = reconstruct_m3(xyz, box, registry, topology, modules)
        prepared = modules['null'].prepare_graph_frame(graph_frame, max(nulls))
    for cutoff, null in sorted(nulls.items()):
        require(null['p_assoc_enabled'] and null['status'] == 'ESTIMABLE', 'null_NOT_ESTIMABLE')
        if registry['model_variant'] == 'M2':
            original = modules['m2']
            association = modules['null'].clone_module(original.A, {})
            build = original.A.build_association_frame
            association.build_association_frame = lambda *a, **kw: build(*a, **dict(kw, cutoff_nm=cutoff))
            kernel = modules['null'].clone_module(original, {'A': association})
            raw = kernel.classify_late_marks_frame(
                identity['logical_time_ps'], identity['logical_time_ps'], box, xyz[:n*nb],
                np.repeat(np.arange(n), nb), [b['adapted_type'] for b in beads]*n,
                [b['residue_index'] for b in beads]*n, [b['bead_name'] for b in beads]*n,
                mass_context['flat_masses_amu'], n, nb, selected_rule=null['selected_rule'],
                p_assoc_enabled=True, null_largest_n=null['null_largest_n'])
            reps = {key: {**value, 'kappa2': value['relative_shape_anisotropy_kappa2']}
                    for key, value in raw['representations'].items()}
            row = {**raw, 'representations': reps, 'n_molecules': raw['selected_n_molecules'],
                   'technical_reason': raw['frame_reason_code'] or None}
        else:
            association = modules['null'].evaluate_graph_frame(
                graph_frame, beads, null['selected_rule'], cutoff, prepared=prepared)
            pgeom = None if association['p_assoc'] else modules['assoc'].geometric_exceedance_p(
                association['largest_n'], null['null_largest_n'])
            state = 'P' if association['p_assoc'] else ('F' if pgeom <= .01 else 'D')
            row = {**representations(graph_frame, association,
                                      mass_context['molecule_masses_amu'], beads, modules['marks']),
                   'state_raw': state, 'P_assoc_raw': association['p_assoc'],
                   'G_assoc_largest_fraction': association['largest_n']/n, 'p_geom': pgeom}
        observations[format(cutoff, '.2f')] = {**row, 'identity': identity,
            'null_context_digest': null['context_digest']}
    return observations


def execute(request):
    modules = bootstrap(request)
    spec = modules['identity'].validate_spec(request['spec'])
    permitted = {tuple(r[k] for k in ('path', 'size', 'sha256')) for r in request['inputs']}
    binding = json.loads(read_bound(request['inputs'][0]))
    validate_input_references(binding, permitted)
    receipt = json.loads(read_bound(binding['run_receipt']))
    validate_run_binding(spec, binding, receipt)
    require(binding['seed_manifest']['sha256'] == spec['seed_manifest_sha256'], 'seed_manifest_SHA_ne_spec')
    seeds = json.loads(read_bound(binding['seed_manifest']))
    require(seeds.get('manifest_digest') == receipt['program']['seed_manifest_digest'],
            'seed_manifest_ne_run_receipt')
    seed_rows = [row for row in seeds['rows'] if row['run_id'] == receipt['run_id']]
    require(len(seed_rows) == 1 and seed_rows[0]['seeds'] == receipt['seeds']
            and all(seed_rows[0][key] == receipt[key]
                    for key in ('arm', 'pipeline', 'sequence', 'replicate')),
            'physical_run_seed_identity_ne_manifest')
    if spec['cohort_kind'] == 'continuation8':
        parent = json.loads(read_bound(binding['parent_identity']))
        modules['identity'].validate_parent_binding(spec, parent)
    mass = modules['mass']
    registry = mass.build_registry_from_itp(binding['native_itp'], binding['adapted_itp'], binding['ff'],
        sequence=spec['sequence'], model=spec['pipeline'], n_molecules=spec['n_molecules'],
        molecule_name=binding['molecule_name'])
    context = mass.load_tpr_mass_context(binding['tpr'], registry,
        gmx_identity=binding['gmx'], execution_env=binding.get('gmx_env'))
    validate_gro(read_bound(binding['gro']), registry, context['system_natoms'])
    nulls = {}
    for branch in binding['null_branches']:
        cutoff = branch['cutoff_nm']
        require(cutoff not in nulls and cutoff in (.5, .55, .6), 'duplicate_or_unsupported_cutoff')
        nc = json.loads(read_bound(branch['context']))
        nr = json.loads(read_bound(branch['result']))
        outcomes = json.loads(read_bound(branch['outcomes']))
        require(modules['null'].evaluate_outcomes(nc, outcomes) == nr,
                'null_result_ne_recomputed_frozen_evaluation')
        validate_null_binding(nc, spec, binding, receipt, registry)
        nulls[cutoff] = modules['null'].sequence_context(nc, nr, spec['sequence'],
            expected_pipeline=spec['pipeline'], expected_n_molecules=spec['n_molecules'],
            expected_cutoff_nm=cutoff)
    require(.6 in nulls, 'primary_cutoff_missing')
    topology = None
    if spec['pipeline'] == 'M3':
        topology = modules['topology'].derive_itp_topology(
            read_bound(binding['native_itp']), registry['beads'])
    scanner = next(r for r in request['code'] if
                   Path(r['path']).name == 'wp2_m3_xtc_physical_grid_v0_1.py')
    source = read_bound(scanner).decode()
    records = []
    for identity, xyz, box, physical in iter_frames(spec, binding, modules['identity'], source):
        require(len(xyz) == context['system_natoms'], 'XTC_atoms_ne_TPR')
        branches = measure_frame(identity, xyz, box, registry, context, nulls, modules, topology)
        row = {'event': 'FRAME_RESULT', 'status': 'TECHNICAL_FRAME_PASS',
               'identity': identity, 'branches': branches, 'box_nm': box.tolist(),
               'mass_context_digest': context['context_digest'], 'mass_authority': 'ACTUAL_TPR',
               'physical_frame': physical, 'historical_production_authority': False}
        records.append(row)
        print(canonical(row).decode(), flush=True)
    print(canonical({'event': 'FUTURE_ANALYSIS_COMPLETE', 'run_id': spec['run_id'],
        'input_digest': request['input_digest'], 'frames': len(records), 'cpu_workers': 1,
        'frame_records_sha256': sha(canonical(records))}).decode(), flush=True)


def summarize_stream(path, spec, identity_module):
    rows = [json.loads(line) for line in Path(path).read_text().splitlines()]
    require(rows and rows[-1].get('event') == 'FUTURE_ANALYSIS_COMPLETE', 'stream_not_completed')
    frames = rows[:-1]
    require(len(frames) == spec['expected_frames'] and
            sha(canonical(frames)) == rows[-1]['frame_records_sha256'], 'stream_frame_digest_ne')
    cutoffs = set(frames[0]['branches'])
    require(all(set(row['branches']) == cutoffs for row in frames), 'branch_coverage_ne')
    keys = ('identity', 'state_raw', 'component_is_finite', 'n_molecules', 'representations')
    return {cutoff: identity_module.summarize_observations(
        [{**{k: row['branches'][cutoff][k] for k in keys},
          'technical_reason': row['branches'][cutoff].get('technical_reason')}
         for row in frames], spec=spec) for cutoff in sorted(cutoffs)}


if __name__ == '__main__':
    try:
        execute(json.load(sys.stdin))
    except Exception as exc:
        print(json.dumps({'status': 'TECHNICAL_STOP', 'reason': str(exc)}, ensure_ascii=False),
              file=sys.stderr, flush=True)
        raise
