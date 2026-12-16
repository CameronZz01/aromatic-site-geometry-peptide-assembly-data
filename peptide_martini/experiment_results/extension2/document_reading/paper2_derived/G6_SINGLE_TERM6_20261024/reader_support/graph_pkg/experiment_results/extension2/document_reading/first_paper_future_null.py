"""Future-arm matched null: explicit physical context, old statistics/mechanics.

No MD, SSH, scheduler, or automatic execution. build_context reports missing
physical inputs; it never substitutes nominal boxes or a legacy null. A READY
context can execute gmx insert-molecules through execute_sequence in a fresh
work directory. Six boxes cycle by ordinal; every sequence has 1000 samples.
Model-specific coordinate/reconstruction kernels are reused, not simulated by
a geometric random-number substitute. Evaluator functions are cloned with only
N and the explicitly declared sequence domain changed; old modules stay intact.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from types import FunctionType, ModuleType

import numpy as np

HERE = Path(__file__).resolve().parent
MORPH = HERE.parents[2] / 'analysis' / 'morphology'
for directory in (MORPH / 'wp2', MORPH / 'scripts'):
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))
import wp2_m3_association_null_verifier_v0_1 as VERIFIER
import wp2_m3_actual_null_final_evaluator_v0_1 as EVALUATOR
import wp2_m3_actual_null_cluster_generator_v0_2 as GENERATOR
import wp2_m3_actual_null_stream_runner_v0_1 as STREAM
import association_null_v0_2 as M2_NULL
import first_paper_future_contacts as CONTACTS

SCHEMA = 'first-paper-future-matched-null-context-v0.1'
SAMPLES = 1000
NBOX = 6
AA3 = dict(zip(('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL').split(),
               'ARNDCQEGHILKMFPSTWYV'))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def canonical_bytes(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'),
                      ensure_ascii=False, allow_nan=False).encode()


def digest(value):
    return hashlib.sha256(canonical_bytes(value)).hexdigest()


def _is_sha(value):
    return isinstance(value, str) and len(value) == 64 and all(c in '0123456789abcdef' for c in value)


def _file_bytes(identity):
    require(isinstance(identity, dict) and set(identity) == {'path', 'size', 'sha256'},
            'null_file_identity_keys_ne')
    path = Path(identity['path'])
    require(path.is_absolute() and str(path.resolve()) == str(path) and not path.is_symlink(),
            'null_file_not_canonical_regular')
    before = path.stat()
    require(path.is_file() and type(identity['size']) is int and _is_sha(identity['sha256']),
            'null_file_identity_invalid')
    raw = path.read_bytes()
    after = path.stat()
    require((before.st_size, before.st_mtime_ns, before.st_ctime_ns) ==
            (after.st_size, after.st_mtime_ns, after.st_ctime_ns), 'null_file_changed_while_reading')
    require(len(raw) == identity['size'] and hashlib.sha256(raw).hexdigest() == identity['sha256'],
            'null_file_bytes_ne:' + str(path))
    return raw


def clone_module(module, overrides):
    clone = ModuleType(module.__name__ + '_future_null')
    namespace = vars(clone)
    namespace.update(vars(module))
    namespace.update(overrides)
    for name, value in vars(module).items():
        if isinstance(value, FunctionType) and value.__globals__ is vars(module):
            copied = FunctionType(value.__code__, namespace, value.__name__,
                                  value.__defaults__, value.__closure__)
            copied.__kwdefaults__ = value.__kwdefaults__
            namespace[name] = copied
    return clone


def _validate_request(request):
    required = {'pipeline', 'model_variant', 'cohort', 'n_molecules', 'sequences',
                'replicate_labels', 'seed_namespace', 'cutoff_nm', 'boxes', 'assets',
                'radii', 'packing', 'gromacs'}
    require(isinstance(request, dict) and set(request) == required, 'null_request_keys_ne')
    require(request['pipeline'] in ('M2', 'M3'), 'null_pipeline_invalid')
    require(all(isinstance(request[k], str) and request[k] for k in
                ('model_variant', 'cohort', 'seed_namespace')), 'null_identity_empty')
    n = request['n_molecules']
    require(type(n) is int and n > 0, 'null_n_molecules_invalid')
    seqs = request['sequences']
    require(isinstance(seqs, list) and seqs == sorted(set(seqs)) and seqs,
            'null_sequence_domain_not_sorted_unique')
    require(all(isinstance(s, str) and len(s) >= 2 and set(s) <= set('ACDEFGHIKLMNPQRSTVWY')
                for s in seqs), 'null_sequence_invalid')
    reps = request['replicate_labels']
    require(isinstance(reps, list) and len(reps) == NBOX and len(set(reps)) == NBOX
            and all(isinstance(r, str) and r for r in reps), 'null_requires_six_replicates')
    require(type(request['cutoff_nm']) in (int, float) and
            request['cutoff_nm'] in (.5, .55, .6), 'null_cutoff_not_predeclared_branch')
    packing = request['packing']
    require(isinstance(packing, dict) and set(packing) == {'radius_nm', 'scale', 'rotation', 'tries'},
            'null_packing_keys_ne')
    require(packing['radius_nm'] == .21 and packing['rotation'] == 'xyz'
            and packing['tries'] == 10 and packing['scale'] in (.57, 1.),
            'null_packing_not_explicit_supported_policy')
    # This is explicit, not an implicit GROMACS default; the selected policy is
    # part of the context digest and may differ between historical/new cohorts.
    require(isinstance(request['assets'], dict) and isinstance(request['boxes'], dict),
            'null_assets_or_boxes_not_dict')
    require(set(request['assets']) <= set(seqs) and set(request['boxes']) <= set(seqs),
            'null_extra_sequence_asset_or_box')


def build_context(request, *, verify_files=True):
    """Return READY or MISSING_INPUTS, with exact request-bound context.

    assets[seq]: template/itp/raw_template file identities, registry_beads ordered
    rows, topology_digest, normalization_digest and (M3 only) the original
    template_normalization receipt. Each box row is {replicate, box_nm, source}
    where source identifies a real NPT GRO or production-first-frame GRO.
    radii is the exact vdwradii file identity. gromacs is {file, version, env}.
    verify_files=False is for synthetic tests/preview ONLY; it cannot execute.
    """
    _validate_request(request)
    missing = []
    identities = []
    for seq in request['sequences']:
        asset = request['assets'].get(seq)
        if not isinstance(asset, dict):
            missing.append('assets:' + seq)
            continue
        for key in ('template', 'itp', 'raw_template'):
            if not isinstance(asset.get(key), dict):
                missing.append('assets:' + seq + ':' + key)
            else:
                identities.append(asset[key])
        require(isinstance(asset.get('registry_beads'), list) and asset['registry_beads'],
                'null_registry_beads_missing:' + seq)
        for key in ('topology_digest', 'normalization_digest'):
            require(_is_sha(asset.get(key)), 'null_asset_digest_missing:' + seq + ':' + key)
        if request['pipeline'] == 'M3':
            require(isinstance(asset.get('template_normalization'), dict),
                    'null_m3_template_normalization_missing:' + seq)
        rows = request['boxes'].get(seq, [])
        require(isinstance(rows, list), 'null_box_rows_not_list:' + seq)
        require(len({r['replicate'] for r in rows}) == len(rows), 'null_duplicate_box:' + seq)
        by_rep = {r['replicate']: r for r in rows}
        require(set(by_rep) <= set(request['replicate_labels']), 'null_extra_box_replicate:' + seq)
        for rep in request['replicate_labels']:
            row = by_rep.get(rep)
            if row is None:
                missing.append('box:' + seq + ':' + rep)
                continue
            require(set(row) == {'replicate', 'box_nm', 'source'}, 'null_box_row_keys_ne')
            box = row['box_nm']
            require(isinstance(box, list) and len(box) == 3 and all(type(x) in (int, float)
                    and math.isfinite(x) and x > 2*request['cutoff_nm'] for x in box),
                    'null_box_not_real_orthorhombic')
            if not isinstance(row['source'], dict):
                missing.append('box_source:' + seq + ':' + rep)
            else:
                identities.append(row['source'])
                if verify_files and Path(row['source']['path']).is_file():
                    raw = _file_bytes(row['source'])
                    actual = GENERATOR.physical.parse_gro(raw)['box_matrix_nm']
                    require(np.allclose(np.asarray(actual), np.diag(box), rtol=0, atol=1e-4),
                            'null_box_ne_physical_source:' + seq + ':' + rep)
        sources = [r['source']['path'] for r in rows if isinstance(r.get('source'), dict)]
        require(len(sources) == len(set(sources)), 'null_six_boxes_reuse_same_file:' + seq)
    if not isinstance(request['radii'], dict):
        missing.append('radii')
    else:
        identities.append(request['radii'])
    gmx = request['gromacs']
    if not isinstance(gmx, dict) or set(gmx) != {'file', 'version', 'env'}:
        missing.append('gromacs:file/version/env')
    else:
        identities.append(gmx['file'])
        require(isinstance(gmx['version'], str) and gmx['version'] and
                isinstance(gmx['env'], dict) and gmx['env'].get('GMX_MAXBACKUP') == '-1',
                'null_gromacs_binding_invalid')
    if verify_files:
        for identity in identities:
            if not Path(identity['path']).is_file():
                missing.append('file:' + identity['path'])
            else:
                _file_bytes(identity)
        if isinstance(request['radii'], dict) and Path(request['radii']['path']).is_file():
            _check_radii_coverage(_file_bytes(request['radii']), request['assets'])
    context = {'schema': SCHEMA, **json.loads(canonical_bytes(request)),
               'samples_per_sequence': SAMPLES,
               'primary_rule': VERIFIER.PRIMARY_RULE, 'backup_rule': VERIFIER.BACKUP_RULE,
               'box_schedule': 'replicate_labels[ordinal % 6]',
               'physical_files_verified': bool(verify_files and not missing),
               'statistics_source_sha256': hashlib.sha256(Path(VERIFIER.__file__).read_bytes()).hexdigest(),
               'evaluator_source_sha256': hashlib.sha256(Path(EVALUATOR.__file__).read_bytes()).hexdigest()}
    context['context_digest'] = digest(context)
    return {'status': 'MISSING_INPUTS' if missing else 'READY',
            'missing_inputs': sorted(set(missing)), 'context': context,
            'context_digest': context['context_digest']}


def _check_radii_coverage(raw, assets):
    table = {}
    for line in raw.decode().splitlines():
        fields = line.split(';', 1)[0].split('#', 1)[0].split()
        if not fields:
            continue
        require(len(fields) == 3, 'null_radii_row_shape_invalid')
        key = tuple(fields[:2])
        require(key not in table, 'null_radii_duplicate_key')
        table[key] = float(fields[2])
    required = {(r['residue'], r['bead_name']) for a in assets.values() if isinstance(a, dict)
                for r in a.get('registry_beads', [])}
    require(all(k in table and math.isfinite(table[k]) and table[k] == .21 for k in required),
            'null_radii_exact_coverage_missing_or_radius_ne_0_21')


def prepare_template(pipeline, sequence, *, raw_template, itp, registry_beads,
                     output_path=None, materialize=False):
    """Preview/materialize the existing normalization for a new sequence.

    Returned value is directly assets[sequence] in build_context. M2 retains
    its byte-identical preproduction monomer. M3 reuses the old virtual-site
    normalization and serializer; output is O_EXCL only on explicit request.
    The registry is caller's already authenticated ordered topology table;
    here it is cross-checked against the real native ITP and monomer identity.
    """
    require(pipeline in ('M2', 'M3'), 'null_template_pipeline_invalid')
    raw, itp_bytes = _file_bytes(raw_template), _file_bytes(itp)
    cg = GENERATOR.assets.parse_cg_mono_pdb(raw)
    require([(r['resname'], r['beadname']) for r in cg] ==
            [(b['residue'], b['bead_name']) for b in registry_beads], 'null_monomer_ne_registry')
    asset = {'raw_template': raw_template, 'itp': itp, 'registry_beads': registry_beads}
    if pipeline == 'M2':
        parsed = M2_NULL.R.parse_itp_text(itp_bytes.decode())
        asset.update(template=raw_template, topology_digest=digest(parsed['template']),
                     normalization_digest=hashlib.sha256(raw).hexdigest())
        return asset
    require(isinstance(output_path, str) and Path(output_path).is_absolute()
            and str(Path(output_path).resolve()) == output_path,
            'null_normalized_template_output_path_required')
    topology = GENERATOR.adapter.derive_itp_topology(itp_bytes, registry_beads)
    stream = clone_module(STREAM, {'_CANON': (sequence,)})
    binding = {'registry_json_sha256': digest({'sequence': sequence, 'beads': registry_beads}),
               'native_itp_sha256': itp['sha256'], 'cg_mono_sha256': raw_template['sha256'],
               'normalizer_source_sha256': stream._normalizer_source_sha256()}
    normalized = stream._prepare_normalized_insert_template(
        sequence, [row['xyz_nm'] for row in cg], topology, binding)
    pdb_raw = GENERATOR.serialize_normalized_template_pdb(sequence, registry_beads,
                                                         normalized['normalized_template_coords'])
    identity = {'path': output_path, 'size': len(pdb_raw), 'sha256': hashlib.sha256(pdb_raw).hexdigest()}
    if materialize:
        require(GENERATOR._persist_o_excl(output_path, pdb_raw, mode=0o400) == identity,
                'null_materialized_template_readback_ne')
    asset.update(template=identity, topology_digest=digest(topology),
                 normalization_digest=normalized['normalization']['template_normalization_digest'],
                 template_normalization=normalized['normalization'])
    return asset


def validate_context(context):
    require(isinstance(context, dict) and context.get('schema') == SCHEMA,
            'null_context_schema_ne')
    require(context.get('context_digest') == digest({k: v for k, v in context.items()
                                                    if k != 'context_digest'}), 'null_context_digest_ne')
    require(context['samples_per_sequence'] == SAMPLES and context['box_schedule'] ==
            'replicate_labels[ordinal % 6]', 'null_context_sampling_changed')
    return context


def plan_items(context, sequence):
    validate_context(context)
    require(sequence in context['sequences'], 'null_sequence_not_in_cohort')
    boxes = {r['replicate']: r for r in context['boxes'].get(sequence, [])}
    require(set(boxes) == set(context['replicate_labels']), 'null_six_physical_boxes_missing:' + sequence)
    namespace = (context['seed_namespace'] + '/' + context['pipeline'] + '/' +
                 context['model_variant'] + '/' + context['cohort'] + '/N' +
                 str(context['n_molecules']))
    for ordinal in range(SAMPLES):
        index = 1 + ordinal % NBOX
        rep = context['replicate_labels'][index - 1]
        row = boxes[rep]
        yield {'sequence': sequence, 'ordinal': ordinal,
               'seed': VERIFIER.derive_seed(sequence, ordinal, namespace),
               'box_replicate': index, 'replicate_label': rep, 'box_nm': row['box_nm'],
               'box_source_sha256': row['source']['sha256'],
               'context_digest': context['context_digest']}


def evaluate_outcomes(context, outcomes):
    """Strict real-result consumer; N/cohort/seed/box cannot be spliced."""
    validate_context(context)
    require(isinstance(outcomes, list), 'null_outcomes_not_list')
    require(len(outcomes) == len(context['sequences'])*SAMPLES, 'null_outcome_count_ne')
    expected = {(s, row['ordinal']): row for s in context['sequences'] for row in plan_items(context, s)}
    per = {s: {'samples': []} for s in context['sequences']}
    seen = set()
    for row in outcomes:
        key = (row.get('sequence'), row.get('ordinal'))
        require(key in expected and key not in seen, 'null_outcome_duplicate_or_unknown')
        seen.add(key)
        require(all(row.get(k) == v and type(row.get(k)) is type(v) for k, v in expected[key].items()),
                'null_outcome_plan_binding_ne')
        require(row.get('placed') == context['n_molecules'] and type(row.get('placed')) is int,
                'null_outcome_n_molecules_ne')
        require(row.get('outcome_digest') == digest({k: v for k, v in row.items()
                                                   if k != 'outcome_digest'}), 'null_outcome_digest_ne')
        per[key[0]]['samples'].append({k: row[k] for k in
                                     ('ordinal', 'box_replicate', 'placed', 'primary', 'backup')})
    for value in per.values():
        value['samples'].sort(key=lambda r: r['ordinal'])
    verifier = clone_module(VERIFIER, {'N_MOLECULES': context['n_molecules']})
    evaluator = clone_module(EVALUATOR, {'V': verifier, '_NMOL': context['n_molecules'],
                                       '_CANON': tuple(context['sequences'])})
    manifest = {s: {i + 1: row['source']['sha256'] for i, rep in enumerate(context['replicate_labels'])
                   for row in context['boxes'][s] if row['replicate'] == rep}
                for s in context['sequences']}
    raw = evaluator.run_actual_null_final_evaluation(per, manifest)
    selected = 'primary' if raw['analysis_graph_rule'] == VERIFIER.PRIMARY_RULE else 'backup'
    result = {'schema': 'first-paper-future-matched-null-evaluation-v0.1',
              'context_digest': context['context_digest'], 'n_molecules': context['n_molecules'],
              'pipeline': context['pipeline'], 'cohort': context['cohort'],
              'status': raw['lifecycle_topology'], 'production': raw['production'],
              'rule_selection': raw['rule_selection'], 'primary': raw['p_null_primary'],
              'backup': raw['p_null_backup'],
              'minimum_p_geom_at_N': raw['fe2_nondegeneracy_p_geom_L1200'],
              'null_largest_n': {s: [r[selected]['largest_n'] for r in per[s]['samples']]
                                 for s in context['sequences']},
              'outcomes_digest': digest(outcomes), 'frozen_evaluator_result_digest': raw['evaluation_digest']}
    result['evaluation_digest'] = digest(result)
    return result


def sequence_context(context, result, sequence, *, expected_pipeline,
                     expected_n_molecules, expected_cutoff_nm):
    validate_context(context)
    require((context['pipeline'], context['n_molecules'], context['cutoff_nm']) ==
            (expected_pipeline, expected_n_molecules, expected_cutoff_nm),
            'null_reader_model_N_or_cutoff_ne')
    require(context['physical_files_verified'] is True, 'null_reader_requires_physical_context')
    require(result.get('context_digest') == context['context_digest'] and
            result.get('evaluation_digest') == digest({k: v for k, v in result.items()
                                                       if k != 'evaluation_digest'}),
            'null_reader_result_binding_ne')
    require(sequence in context['sequences'] and sequence in result['null_largest_n'],
            'null_reader_sequence_absent')
    return {'selected_rule': result['rule_selection']['analysis_graph_rule'],
            'p_assoc_enabled': result['rule_selection']['P_assoc_enabled'],
            'null_largest_n': result['null_largest_n'][sequence],
            'status': result['status'], 'context_digest': context['context_digest'],
            'evaluation_digest': result['evaluation_digest']}


def prepare_graph_frame(graph_frame, maximum_cutoff_nm=.6):
    return CONTACTS.prepare_contact_frame(graph_frame, GENERATOR.graph,
                                          maximum_cutoff_nm=maximum_cutoff_nm)


def evaluate_graph_frame(graph_frame, registry_beads, rule, cutoff=.6, *, prepared=None):
    """Future M3 real/null frame association with original rule/component math.

    Returns components with string member IDs and finite_lattice_offsets, the
    deterministic largest finite component, and complete edge evidence. Primary
    uses the exact accelerated graph backend. Backup uses the original actual-
    null residue-disjoint reducer, NOT the M2 anchor reconstruction. Neither
    path creates historical exact38 source authentication for a future cohort.
    """
    require(rule in (VERIFIER.PRIMARY_RULE, VERIFIER.BACKUP_RULE), 'null_graph_rule_unknown')
    require(cutoff in (.5, .55, .6), 'null_graph_cutoff_not_predeclared')
    require(isinstance(registry_beads, list) and registry_beads, 'null_graph_registry_empty')
    graph = clone_module(GENERATOR.graph, {'CUTOFF_NM': cutoff})
    graph._validate_frame(graph_frame)
    require(all(len(p['coords']) == len(registry_beads) for p in graph_frame['peptides'].values()),
            'null_graph_registry_site_count_ne')
    if rule == VERIFIER.PRIMARY_RULE:
        receipt = CONTACTS.make_graph_backend(graph).build_aggregation_graph(graph_frame,
                                                                             prepared=prepared)
        pids, evidence = sorted(graph_frame['peptides']), receipt['edges']
        edges = {(e['u'], e['v']): e['corrected_shift'] for e in evidence}
    else:
        generator = clone_module(GENERATOR, {'graph': graph})
        _, pids, contacts = generator._complete_contact_map(
            graph_frame, [b['residue_index'] for b in registry_beads])
        edges, evidence = generator._rule_edges(contacts, rule)
    members = GENERATOR.component._components_from_edges(pids, edges)
    components = [GENERATOR.component._analyze_component(row, edges) for row in members]
    finite = sorted((row for row in components if row['finite']),
                    key=lambda r: (-r['size'], r['members']))
    selected = finite[0] if finite else None
    return {'schema': 'future-M3-association-frame-v0.1', 'rule': rule,
            'cutoff_nm': float(cutoff), 'n_molecules': len(pids), 'components': components,
            'largest_finite_component': selected,
            'largest_n': max((len(row) for row in members), default=0),
            'p_assoc': int(any(row['winding_rank'] > 0 for row in components)),
            'edges': evidence, 'source_authenticated': False,
            'authority_scope': 'future_reader_must_bind_physical_inputs_not_historical_exact38'}


def _model_runtime(context, sequence):
    """Bind physical ITP/template rows, reuse original per-model reducers."""
    asset = context['assets'][sequence]
    itp = _file_bytes(asset['itp'])
    template_raw = _file_bytes(asset['template'])
    raw_monomer = _file_bytes(asset['raw_template'])
    beads = asset['registry_beads']
    template_rows = GENERATOR.assets.parse_cg_mono_pdb(template_raw)
    require([(r['resname'], r['beadname']) for r in template_rows] ==
            [(b['residue'], b['bead_name']) for b in beads], 'null_template_ne_registry')
    residues = {}
    for bead in beads:
        index, residue = bead['residue_index'], bead['residue']
        require(type(index) is int and index > 0 and residue in AA3, 'null_residue_identity_invalid')
        require(residues.get(index, residue) == residue, 'null_residue_name_inconsistent')
        residues[index] = residue
    require(sorted(residues) == list(range(1, len(sequence) + 1)) and
            ''.join(AA3[residues[i]] for i in sorted(residues)) == sequence,
            'null_sequence_ne_registry_residues')
    if context['pipeline'] == 'M2':
        parsed = M2_NULL.R.parse_itp_text(itp.decode())
        require([(r['residue_index'], r['residue_name'], r['atom_name'], r['martini_type'])
                 for r in parsed['template']] ==
                [(r['residue_index'], r['residue'], r['bead_name'], r['native_type']) for r in beads],
                'null_m2_registry_ne_itp')
        require(asset['template']['sha256'] == asset['raw_template']['sha256'],
                'null_m2_template_not_original_geometry')
        require(asset['topology_digest'] == digest(parsed['template']) and
                asset['normalization_digest'] == hashlib.sha256(raw_monomer).hexdigest(),
                'null_m2_topology_or_noop_template_digest_ne')
        return {'beads': beads, 'types': [r['native_type'] for r in beads],
                'residues': [r['residue_index'] for r in beads]}
    stream = clone_module(STREAM, {'_CANON': tuple(context['sequences']),
                                    '_N_MOLECULES': context['n_molecules']})
    # Existing reducer calls the normalizer without N; the cloned function's
    # default must change alongside its checked N, not remain 1200 silently.
    stream._normalize_inserted_configuration.__defaults__ = (context['n_molecules'],)
    topology = GENERATOR.adapter.derive_itp_topology(itp, beads)
    require(digest(topology) == asset['topology_digest'], 'null_m3_topology_digest_ne')
    binding = asset['template_normalization']['binding']
    asset_binding = {k: binding[k] for k in STREAM._NORMALIZATION_ASSET_KEYS}
    require(asset_binding['native_itp_sha256'] == asset['itp']['sha256'] and
            asset_binding['cg_mono_sha256'] == asset['raw_template']['sha256'],
            'null_m3_normalization_asset_ne')
    stream._validate_template_normalization(sequence, topology, asset_binding,
                                              asset['template_normalization'])
    require(asset['normalization_digest'] ==
            asset['template_normalization']['template_normalization_digest'],
            'null_m3_normalization_digest_ne')
    cg_rows = GENERATOR.assets.parse_cg_mono_pdb(raw_monomer)
    prepared = stream._prepare_normalized_insert_template(
        sequence, [r['xyz_nm'] for r in cg_rows], topology, asset_binding)
    require(prepared['normalization'] == asset['template_normalization'],
            'null_m3_template_normalization_ne_rederived')
    expected_template = GENERATOR.serialize_normalized_template_pdb(
        sequence, beads, prepared['normalized_template_coords'])
    require(template_raw == expected_template, 'null_m3_serialized_template_ne_normalized_geometry')
    graph = clone_module(GENERATOR.graph, {'CUTOFF_NM': context['cutoff_nm']})
    generator = clone_module(GENERATOR, {'stream': stream, 'graph': graph})
    return {'beads': beads, 'stream': stream, 'topology': topology,
            'asset_binding': asset_binding, 'generator': generator}


def execute_sequence(context, sequence, *, work_root, association_contract_bytes, outcome_sink,
                     command_runner=None, branch_contexts=None):
    """Explicit sequential no-retry physical generator; never MD.

    work_root must be a caller-created fresh directory containing only the
    byte-bound vdwradii.dat. Files/streams use O_EXCL; a failure leaves evidence.
    Successful transient GRO is removed only after the outcome sink accepts its
    evidence. For production supply no command_runner: subprocess executes the
    declared insert-molecules command. An injected runner is for bounded tests.
    branch_contexts can supply the three cutoff contexts: one actual insertion,
    one decoding and one normalization are then shared, with a distinct outcome
    row for each context. Other context fields must be identical.
    """
    validate_context(context)
    require(context['physical_files_verified'] is True, 'null_execute_requires_physical_context')
    require(callable(outcome_sink), 'null_outcome_sink_missing')
    root = Path(work_root).resolve(strict=True)
    require(root.is_dir() and not root.is_symlink(), 'null_work_root_invalid')
    expected_radii = _file_bytes(context['radii'])
    require((root / 'vdwradii.dat').read_bytes() == expected_radii,
            'null_work_radii_ne_bound')
    require(set(p.name for p in root.iterdir()) == {'vdwradii.dat'}, 'null_work_root_not_fresh')
    _file_bytes(context['gromacs']['file'])
    GENERATOR.graph.verify_association_contract(association_contract_bytes)
    runtime = _model_runtime(context, sequence)
    n, packing = context['n_molecules'], context['packing']
    branches = [context] if branch_contexts is None else list(branch_contexts)
    require(branches and any(b['context_digest'] == context['context_digest'] for b in branches)
            and len({b['cutoff_nm'] for b in branches}) == len(branches),
            'null_branch_contexts_missing_base_or_duplicate')
    ignored = {'cutoff_nm', 'context_digest'}
    common = {k: v for k, v in context.items() if k not in ignored}
    plans = {}
    for branch in branches:
        validate_context(branch)
        require({k: v for k, v in branch.items() if k not in ignored} == common,
                'null_branch_context_changes_more_than_cutoff')
        plans[branch['context_digest']] = list(plan_items(branch, sequence))
    runner = command_runner or subprocess.run
    for item in plan_items(context, sequence):
        ordinal = item['ordinal']
        output = root / ('null_%04d.gro' % ordinal)
        argv = [context['gromacs']['file']['path'], 'insert-molecules', '-ci',
                context['assets'][sequence]['template']['path'], '-nmol', str(n), '-box',
                *GENERATOR._box_tokens(item['box_nm']), '-seed', str(item['seed']),
                '-scale', str(packing['scale']), '-radius', str(packing['radius_nm']),
                '-rot', packing['rotation'], '-try', str(packing['tries']), '-o', str(output)]
        stream_rows = {}
        with (root / ('%04d.stdout' % ordinal)).open('xb') as stdout, \
                (root / ('%04d.stderr' % ordinal)).open('xb') as stderr:
            proc = runner(argv, cwd=str(root), env=context['gromacs']['env'],
                          stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr, check=False)
            for name, handle in (('stdout', stdout), ('stderr', stderr)):
                handle.flush()
                os.fsync(handle.fileno())
                raw = Path(handle.name).read_bytes()
                stream_rows[name] = {'path': handle.name, 'size': len(raw),
                                     'sha256': hashlib.sha256(raw).hexdigest()}
        require(proc.returncode == 0, 'null_insert_nonzero_rc:' + str(proc.returncode))
        raw = output.read_bytes()
        parsed = GENERATOR._validate_inserted_gro(raw, item['box_nm'], runtime['beads'], n_molecules=n)
        if context['pipeline'] == 'M3':
            normal = runtime['stream']._normalize_inserted_configuration(
                sequence, parsed['wrapped_coordinates'], item['box_nm'], runtime['topology'],
                runtime['asset_binding'], context['assets'][sequence]['normalization_digest'])
            normalization_digest = normal['normalization']['normalization_digest']
        else:
            pc = M2_NULL.E.from_anchor_mic(np.asarray(parsed['wrapped_coordinates']),
                                           np.repeat(np.arange(n), len(runtime['beads'])),
                                           np.diag(item['box_nm']))
            require(pc.is_usable(), 'null_m2_periodic_frame_out_of_support')
            normalization_digest = digest(parsed['wrapped_coordinates'])
        for branch in branches:
            branch_item = plans[branch['context_digest']][ordinal]
            require((branch_item['seed'], branch_item['box_nm']) == (item['seed'], item['box_nm']),
                    'null_shared_insertion_seed_or_box_ne')
            if context['pipeline'] == 'M3':
                graph = clone_module(GENERATOR.graph, {'CUTOFF_NM': branch['cutoff_nm']})
                generator = clone_module(GENERATOR, {'graph': graph})
                dual = generator.reduce_same_frame_dual_rule(
                    normal['frame'], runtime['beads'], association_contract_bytes)
                result = {key: {k: dual[key][k] for k in ('p_assoc', 'largest_n')}
                          for key in ('primary', 'backup')}
            else:
                result = {}
                for key, rule in (('primary', VERIFIER.PRIMARY_RULE), ('backup', VERIFIER.BACKUP_RULE)):
                    row = M2_NULL.A.build_association_frame(pc, runtime['types']*n,
                                                           runtime['residues']*n, rule=rule,
                                                           cutoff_nm=branch['cutoff_nm'])
                    require(row['status'] == 'ok', 'null_m2_association_out_of_support')
                    result[key] = {'p_assoc': int(row['P_assoc_raw']), 'largest_n': int(row['largest_n'])}
            row = {**branch_item, 'placed': n, **result, 'generation': {'argv': argv,
                   'stdout': stream_rows['stdout'], 'stderr': stream_rows['stderr'],
                   'inserted_gro_sha256': hashlib.sha256(raw).hexdigest(),
                   'normalization_digest': normalization_digest}}
            row['outcome_digest'] = digest(row)
            outcome_sink(row)
        output.unlink()  # only this validated, newly created transient item
