"""Local future-null tests. No real GROMACS, MD, SSH, or long null batch."""
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

import first_paper_future_null as F
from test_first_paper_future_contacts import random_frame


def file_identity(path):
    raw = Path(path).read_bytes()
    return {'path': str(Path(path).resolve()), 'size': len(raw),
            'sha256': hashlib.sha256(raw).hexdigest()}


def request(pipeline='M3', n=600, sequences=('EAF', 'EASF')):
    dummy = {'path': '/missing/template', 'size': 1, 'sha256': 'a'*64}
    reps = ['s7', 's8', 's9', 's10', 's11', 's12']
    return {'pipeline': pipeline, 'model_variant': 'adapted-M3' if pipeline == 'M3' else 'Martini2.1',
            'cohort': 'future-low-base-and-extension', 'n_molecules': n,
            'sequences': sorted(sequences), 'replicate_labels': reps,
            'seed_namespace': 'future-null-test-v1', 'cutoff_nm': .6,
            'assets': {s: {'template': dummy, 'itp': dummy, 'raw_template': dummy,
                           'registry_beads': [{'residue_index': 1}],
                           'topology_digest': 'b'*64, 'normalization_digest': 'c'*64,
                           'template_normalization': {}} for s in sequences},
            'boxes': {s: [{'replicate': rep, 'box_nm': [20., 20., 20.],
                           'source': {**dummy, 'path': '/missing/' + s + '/' + rep}}
                          for rep in reps] for s in sequences},
            'radii': dummy, 'packing': {'radius_nm': .21, 'scale': 1., 'rotation': 'xyz', 'tries': 10},
            'gromacs': {'file': dummy, 'version': '2026.0-conda_forge', 'env': {'GMX_MAXBACKUP': '-1'}}}


def outcomes(context, primary=0, backup=0):
    rows = []
    for seq in context['sequences']:
        for item in F.plan_items(context, seq):
            row = {**item, 'placed': context['n_molecules'],
                   'primary': {'p_assoc': int(item['ordinal'] < primary), 'largest_n': 2},
                   'backup': {'p_assoc': int(item['ordinal'] < backup), 'largest_n': 1}}
            row['outcome_digest'] = F.digest(row)
            rows.append(row)
    return rows


def gro_bytes(rows, positions, box):
    atom_rows = []
    for i, (residx, residue, name) in enumerate(rows):
        x, y, z = positions[i]
        atom_rows.append(f'{residx:5d}{residue:<5}{name:>5}{(i+1)%100000:5d}'
                         f'{x:8.3f}{y:8.3f}{z:8.3f}')
    return ('future null test\n%d\n' % len(rows) + '\n'.join(atom_rows) + '\n' +
            ' '.join('%.5f' % x for x in box) + '\n').encode()


class StopAfterOne(Exception):
    pass


class FutureNullTests(unittest.TestCase):
    def test_missing_six_boxes_reported_no_nominal_substitute(self):
        req = request()
        req['boxes']['EAF'] = req['boxes']['EAF'][:3]
        result = F.build_context(req, verify_files=False)
        self.assertEqual(result['status'], 'MISSING_INPUTS')
        self.assertIn('box:EAF:s10', result['missing_inputs'])
        with self.assertRaisesRegex(ValueError, 'six_physical_boxes_missing'):
            list(F.plan_items(result['context'], 'EAF'))

    def test_variable_domain_and_six_box_seed_schedule(self):
        req = request(sequences=('EASF', 'QASF', 'EAF'))
        context = F.build_context(req, verify_files=False)['context']
        items = list(F.plan_items(context, 'EASF'))
        self.assertEqual(len(items), 1000)
        self.assertEqual([i['replicate_label'] for i in items[:7]],
                         req['replicate_labels'] + ['s7'])
        self.assertEqual(len({i['seed'] for i in items}), 1000)
        other = F.build_context(request('M2', sequences=('EASF', 'QASF', 'EAF')),
                                verify_files=False)['context']
        self.assertNotEqual(items[0]['seed'], next(F.plan_items(other, 'EASF'))['seed'])

    def test_old_CP_boundary_and_global_backup_preserved(self):
        context = F.build_context(request(), verify_files=False)['context']
        primary = F.evaluate_outcomes(context, outcomes(context, primary=4, backup=0))
        self.assertEqual(primary['rule_selection']['analysis_graph_rule'], F.VERIFIER.PRIMARY_RULE)
        self.assertEqual(primary['primary']['EASF']['upper'], F.VERIFIER.clopper_pearson_upper(4, 1000))
        backup = F.evaluate_outcomes(context, outcomes(context, primary=5, backup=4))
        self.assertEqual(backup['rule_selection']['analysis_graph_rule'], F.VERIFIER.BACKUP_RULE)
        no = F.evaluate_outcomes(context, outcomes(context, primary=5, backup=5))
        self.assertEqual(no['status'], 'NOT_ESTIMABLE')
        self.assertEqual(no['production'], 'STOP')
        self.assertEqual(no['rule_selection']['analysis_graph_rule'], F.VERIFIER.PRIMARY_RULE)

    def test_N_model_cutoff_splice_and_missing_sample_rejected(self):
        context = F.build_context(request(), verify_files=False)['context']
        rows = outcomes(context)
        for key, value in (('placed', 1200), ('seed', rows[0]['seed'] + 1), ('box_replicate', 6)):
            changed = copy.deepcopy(rows)
            changed[0][key] = value
            changed[0]['outcome_digest'] = F.digest({k: v for k, v in changed[0].items()
                                                    if k != 'outcome_digest'})
            with self.assertRaises(ValueError):
                F.evaluate_outcomes(context, changed)
        with self.assertRaisesRegex(ValueError, 'count_ne'):
            F.evaluate_outcomes(context, rows[:-1])
        result = F.evaluate_outcomes(context, rows)
        for pipeline, n, cutoff in (('M2', 600, .6), ('M3', 1200, .6), ('M3', 600, .55)):
            with self.assertRaisesRegex(ValueError, 'model_N_or_cutoff_ne'):
                F.sequence_context(context, result, 'EAF', expected_pipeline=pipeline,
                                   expected_n_molecules=n, expected_cutoff_nm=cutoff)

    def test_F_tail_ties_and_nondegeneracy_still_original_math(self):
        verifier = F.clone_module(F.VERIFIER, {'N_MOLECULES': 600})
        values = [80]*3 + [79]*997
        self.assertEqual(verifier.f_tail_p_geom(80, values), 4/1001)
        with self.assertRaises(F.VERIFIER.NullVerifierError):
            verifier.f_tail_p_geom(601, values)
        context = F.build_context(request(), verify_files=False)['context']
        rows = outcomes(context)
        for row in rows:
            row['primary']['largest_n'] = 600
            row['outcome_digest'] = F.digest({k: v for k, v in row.items() if k != 'outcome_digest'})
        with self.assertRaisesRegex(F.EVALUATOR.FinalEvaluatorError, 'degenerate_nondegeneracy'):
            F.evaluate_outcomes(context, rows)

    def test_real_graph_primary_and_backup_equal_old_dual_reducer(self):
        value = random_frame(18, 5)
        beads = [{'residue_index': i//2 + 1} for i in range(5)]
        contract = (F.MORPH / 'association_dfp_contract_v0.1.json').read_bytes()
        old = F.GENERATOR.reduce_same_frame_dual_rule(value, beads, contract)
        prepared = F.prepare_graph_frame(value)
        for key, rule in (('primary', F.VERIFIER.PRIMARY_RULE), ('backup', F.VERIFIER.BACKUP_RULE)):
            new = F.evaluate_graph_frame(value, beads, rule, prepared=prepared)
            self.assertEqual(new['edges'], old[key]['edges'])
            self.assertEqual(new['largest_n'], old[key]['largest_n'])
            self.assertEqual(new['p_assoc'], old[key]['p_assoc'])
        for cutoff in (.5, .55, .6):
            self.assertEqual(F.evaluate_graph_frame(value, beads, F.VERIFIER.PRIMARY_RULE, cutoff,
                                                   prepared=prepared),
                             F.evaluate_graph_frame(value, beads, F.VERIFIER.PRIMARY_RULE, cutoff))

    def test_preview_context_cannot_execute(self):
        context = F.build_context(request(), verify_files=False)['context']
        with self.assertRaisesRegex(ValueError, 'requires_physical_context'):
            F.execute_sequence(context, 'EAF', work_root='/does/not/exist',
                               association_contract_bytes=b'', outcome_sink=lambda r: None)

    def test_M3_new_four_residue_template_and_600_molecule_normalization(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td).resolve()
            names = ('GLY', 'GLY', 'GLY', 'SER')
            beads = [{'row_ordinal': i+1, 'atom_nr': i+1, 'residue_index': i+1,
                      'residue': res, 'bead_name': 'BB', 'cgnr': i+1,
                      'native_type': 'P2', 'adapted_type': 'P2', 'charge': 0.,
                      'model_mass': 72., 'mass_source': 'adapted_atomtype_ff_default',
                      'particle_role': 'physical'} for i, res in enumerate(names)]
            itp = ('[ moleculetype ]\nPEP_0 1\n[ atoms ]\n' +
                   ''.join(f'{i+1} P2 {i+1} {res} BB {i+1} 0\n' for i, res in enumerate(names)) +
                   '[ bonds ]\n1 2 1 0.35 1250\n2 3 1 0.35 1250\n3 4 1 0.35 1250\n')
            (root/'molecule.itp').write_text(itp)
            coords = [[1.+i*.35, 1., 1.] for i in range(4)]
            (root/'raw.pdb').write_bytes(F.GENERATOR.serialize_normalized_template_pdb('GGGS', beads, coords))
            asset = F.prepare_template('M3', 'GGGS', raw_template=file_identity(root/'raw.pdb'),
                                       itp=file_identity(root/'molecule.itp'), registry_beads=beads,
                                       output_path=str(root/'normalized.pdb'), materialize=True)
            req = request('M3', 600, ('GGGS',))
            req['assets']['GGGS'] = asset
            context = F.build_context(req, verify_files=False)['context']
            runtime = F._model_runtime(context, 'GGGS')
            # 600 is accepted by the cloned old normalization, not a fake
            # placed count. Every molecule is reconstructed by the old gates.
            wrapped = [row for _ in range(600) for row in coords]
            result = runtime['stream']._normalize_inserted_configuration(
                'GGGS', wrapped, [20., 20., 20.], runtime['topology'], runtime['asset_binding'],
                asset['normalization_digest'])
            self.assertEqual(result['normalization']['n_molecules'], 600)
            self.assertEqual(len(result['frame']['peptides']), 600)
            self.assertEqual(result['normalization']['normalized_virtual_sites'], 0)
            self.assertEqual(F.STREAM._N_MOLECULES, 1200)  # original unmodified
            with self.assertRaises(F.STREAM.ActualNullStreamError):
                runtime['stream']._normalize_inserted_configuration(
                    'GGGS', wrapped*2, [20., 20., 20.], runtime['topology'], runtime['asset_binding'],
                    asset['normalization_digest'])

    def test_radii_missing_new_residue_does_not_fallback(self):
        assets = {'QASF': {'registry_beads': [{'residue': 'GLN', 'bead_name': 'SC1'}]}}
        with self.assertRaisesRegex(ValueError, 'radii_exact_coverage_missing'):
            F._check_radii_coverage(b'GLY BB 0.210\n', assets)

    def test_M2_four_residue_physical_generator_seam_without_Gromacs(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td).resolve()
            req = request('M2', n=2, sequences=('GGGS',))
            names = ('GLY', 'GLY', 'GLY', 'SER')
            itp = ('[ moleculetype ]\nPEP_A 1\n[ atoms ]\n' +
                   ''.join(f'{i+1} P5 {i+1} {res} BB {i+1} 0\n' for i, res in enumerate(names)))
            (root/'molecule.itp').write_text(itp)
            (root/'gmx').write_bytes(b'not an executable; injected runner only')
            (root/'vdwradii.dat').write_bytes(b'GLY BB 0.210\nSER BB 0.210\n')
            parsed = F.M2_NULL.R.parse_itp_text(itp)
            beads = [{'residue_index': i+1, 'residue': res, 'bead_name': 'BB', 'native_type': 'P5'}
                     for i, res in enumerate(names)]
            (root/'mono.pdb').write_bytes(F.GENERATOR.serialize_normalized_template_pdb(
                'GGGS', beads, [[1.+i*.35, 1., 1.] for i in range(4)]))
            req['assets']['GGGS'] = {'template': file_identity(root/'mono.pdb'),
                                      'raw_template': file_identity(root/'mono.pdb'),
                                      'itp': file_identity(root/'molecule.itp'),
                                      'registry_beads': beads, 'topology_digest': F.digest(parsed['template']),
                                      'normalization_digest': hashlib.sha256((root/'mono.pdb').read_bytes()).hexdigest()}
            req['radii'] = file_identity(root/'vdwradii.dat')
            req['gromacs']['file'] = file_identity(root/'gmx')
            box_rows = []
            for rep in req['replicate_labels']:
                p = root/(rep+'.gro')
                p.write_bytes(gro_bytes([(1, 'GLY', 'BB')], [[1., 1., 1.]], [20., 20., 20.]))
                box_rows.append({'replicate': rep, 'box_nm': [20., 20., 20.], 'source': file_identity(p)})
            req['boxes']['GGGS'] = box_rows
            context = F.build_context(req)['context']
            branches = []
            for cutoff in (.5, .55, .6):
                branch_request = copy.deepcopy(req)
                branch_request['cutoff_nm'] = cutoff
                branches.append(F.build_context(branch_request)['context'])
            work = root/'work'
            work.mkdir()
            (work/'vdwradii.dat').write_bytes((root/'vdwradii.dat').read_bytes())
            seen = []
            calls = []
            def fake_runner(argv, **kwargs):
                calls.append(argv)
                rows = [(i+1, res, 'BB') for molecule in range(2) for i, res in enumerate(names)]
                positions = [[1.+i*.35, 1.+m*.3, 1.] for m in range(2) for i in range(4)]
                Path(argv[argv.index('-o')+1]).write_bytes(gro_bytes(rows, positions, [20., 20., 20.]))
                kwargs['stdout'].write(b'fake insertion physical-output fixture\n')
                return subprocess.CompletedProcess(argv, 0)
            def sink(row):
                seen.append(row)
                if len(seen) == 3:
                    raise StopAfterOne()
            with self.assertRaises(StopAfterOne):
                F.execute_sequence(context, 'GGGS', work_root=str(work),
                                   association_contract_bytes=(F.MORPH/'association_dfp_contract_v0.1.json').read_bytes(),
                                   outcome_sink=sink, command_runner=fake_runner, branch_contexts=branches)
            self.assertEqual(len(calls), 1)
            self.assertEqual(len(seen), 3)
            self.assertEqual(len({r['seed'] for r in seen}), 1)
            self.assertEqual(len({r['generation']['inserted_gro_sha256'] for r in seen}), 1)
            self.assertEqual(seen[0]['placed'], 2)
            self.assertEqual(seen[0]['primary']['largest_n'], 2)
            self.assertTrue((work/'0000.stdout').is_file())
            self.assertTrue((work/'null_0000.gro').is_file())  # sink failure preserves evidence


if __name__ == '__main__':
    unittest.main()
