"""Bounded exact-equivalence tests and an optional local synthetic benchmark.

python3 -m unittest -v test_first_paper_future_contacts
python3 test_first_paper_future_contacts.py --benchmark
python3 test_first_paper_future_contacts.py --real-shard /absolute/shard --frame-index 25

The benchmark is NOT real-trajectory throughput or an end-to-end speed claim.
"""
import copy
import importlib.util
import json
from pathlib import Path
import sys
import time
import unittest

import numpy as np

import first_paper_future_contacts as FAST

HERE = Path(__file__).resolve().parent
MORPH = HERE.parents[2] / 'analysis' / 'morphology'
sys.path.insert(0, str(MORPH / 'wp2'))
sys.path.insert(0, str(MORPH / 'scripts'))
import wp2_m3_graph_ruler_v0_2 as GRAPH
import wp2_m3_component_ruler_v0_1 as COMPONENT
import morphology_marks as MARKS

CONTRACT = (MORPH / 'association_dfp_contract_v0.1.json').read_bytes()


def frame(peptides, box=(20., 20., 20.)):
    return {'box': list(box), 'reconstruction_source_sha256': 'a' * 64,
            'peptides': {pid: {'coords': points, 'image_offsets': offsets}
                         for pid, points, offsets in peptides}}


def random_frame(n=30, beads=8, seed=2811):
    rng = np.random.default_rng(seed)
    centers = rng.uniform(0, 20, size=(n, 3))
    # Concentrated groups create both real neighbours and plenty of rejected
    # distant pairs, without assuming all molecules are dispersed.
    centers[:n // 3] = rng.uniform(8, 12, size=(n // 3, 3))
    whole = centers[:, None, :] + rng.uniform(-0.22, 0.22, size=(n, beads, 3))
    wrapped = np.mod(whole, 20.)
    offsets = np.rint((whole - wrapped) / 20.).astype(int)
    return frame([(f'p{i:05d}', wrapped[i].tolist(), offsets[i].tolist()) for i in range(n)])


def load_fixture(name):
    with np.load(MORPH / 'tests' / 'fixtures' / f'{name}.npz') as z:
        return frame([(f'p{int(mid):05d}', z['wrapped_nm'][z['mol_ids'] == mid].tolist(),
                       z['image_offsets_int'][z['mol_ids'] == mid].tolist())
                      for mid in sorted(set(z['mol_ids']))], box=z['box_nm'].tolist())


def branch_ruler(cutoff):
    spec = importlib.util.spec_from_file_location('future_test_branch', GRAPH.__file__)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    result.CUTOFF_NM = cutoff
    return result


class ExactContactTests(unittest.TestCase):
    def assert_graph_equal(self, value):
        slow = GRAPH.build_final_aggregation_graph(value, CONTRACT)
        fast = FAST.make_graph_backend(GRAPH).build_final_aggregation_graph(value, CONTRACT)
        self.assertEqual(slow, fast)  # Includes edges/witnesses/shift + both digests.
        self.assertEqual(COMPONENT.build_component_summary(slow),
                         COMPONENT.build_component_summary(fast))
        return slow, fast

    def test_random_and_varying_bead_count(self):
        for seed in range(4):
            value = random_frame(24, beads=7, seed=seed)
            value['peptides']['p00000']['coords'].pop()
            value['peptides']['p00000']['image_offsets'].pop()
            self.assert_graph_equal(value)

    def test_exact_cutoff_and_next_float(self):
        for distance in (np.nextafter(.6, 0), .6, np.nextafter(.6, 1), .60000000005):
            value = frame([('a', [[0., 0., 0.], [0., .1, 0.]], [[0, 0, 0]] * 2),
                           ('b', [[float(distance), 0., 0.], [float(distance), .1, 0.]],
                            [[0, 0, 0]] * 2)])
            slow, _ = self.assert_graph_equal(value)
            self.assertEqual(slow['n_edges'], int(distance <= .6))

    def test_boundary_corrected_shifts_and_virtual_site_contact(self):
        # Each final site is a virtual interaction site: candidate generation
        # has no mass filter and retains the second independent contact witness.
        value = frame([('a', [[19.9, 1., 1.], [.1, 1., 1.]], [[0, 0, 0], [1, 0, 0]]),
                       ('b', [[.2, 1., 1.], [.4, 1., 1.]], [[0, 0, 0], [0, 0, 0]])])
        slow, _ = self.assert_graph_equal(value)
        self.assertEqual(slow['edges'][0]['matching_size'], 2)
        self.assertEqual(slow['edges'][0]['corrected_shift'], [1, 0, 0])
        no_virtual = copy.deepcopy(value)
        for p in no_virtual['peptides'].values():
            p['coords'].pop()
            p['image_offsets'].pop()
        self.assertEqual(self.assert_graph_equal(no_virtual)[0]['n_edges'], 0)

    def test_ambiguity_stops_before_matching_gate(self):
        value = frame([('a', [[0., 0., 0.]], [[0, 0, 0]]),
                       ('b', [[.1, 0., 0.], [.2, 0., 0.]], [[0, 0, 0], [1, 0, 0]])])
        for fn in (GRAPH.build_aggregation_graph,
                   FAST.make_graph_backend(GRAPH).build_aggregation_graph):
            with self.assertRaisesRegex(GRAPH.GraphRulerError, 'molecule_pair_shift_inconsistent'):
                fn(value)

    def test_finite_and_winding_components_from_repository_fixtures(self):
        for name in ('min_dimer_compact', 'finite_chain_8rod', 'finite_necklace_12rod',
                     'true_ring_x_40mol', 'true_ring_diag_40mol', 'true_network3d_118mol'):
            self.assert_graph_equal(load_fixture(name))

    def test_one_candidate_search_for_three_cutoffs(self):
        value = random_frame(30, 8)
        prepared = FAST.prepare_contact_frame(value, GRAPH, maximum_cutoff_nm=.6)
        for cutoff in (.5, .55, .6):
            ruler = branch_ruler(cutoff)
            # Synthetic unbound branch: do not pretend the .600 contract binds
            # new values. Real callers supply their own predeclared branches.
            self.assertEqual(ruler.build_aggregation_graph(value),
                             FAST.build_aggregation_graph(value, ruler, prepared=prepared))

    def test_reused_frame_cache_and_cutoff_are_checked(self):
        value = random_frame(8, 3)
        prepared = FAST.prepare_contact_frame(value, GRAPH)
        changed = copy.deepcopy(value)
        changed['peptides']['p00000']['coords'][0][0] += .01
        with self.assertRaisesRegex(ValueError, 'future_candidate_frame_changed'):
            FAST.build_aggregation_graph(changed, GRAPH, prepared=prepared)
        too_small = FAST.prepare_contact_frame(value, GRAPH, maximum_cutoff_nm=.5)
        with self.assertRaisesRegex(ValueError, 'future_candidate_cutoff_not_covered'):
            FAST.build_aggregation_graph(value, GRAPH, prepared=too_small)

    def test_original_module_not_changed(self):
        before = dict(vars(GRAPH))
        FAST.make_graph_backend(GRAPH).build_final_aggregation_graph(random_frame(8, 3), CONTRACT)
        self.assertEqual(before, vars(GRAPH))
        with self.assertRaisesRegex(GRAPH.GraphRulerError, 'final_graph_requires_contract_bytes'):
            FAST.make_graph_backend(GRAPH).build_final_aggregation_graph(random_frame(8, 3), None)

    def test_empty_frame_and_wrapped_upper_boundary_stop(self):
        for value in (frame([]), frame([('a', [[20., 0., 0.]], [[0, 0, 0]])])):
            with self.assertRaises(GRAPH.GraphRulerError):
                GRAPH.build_aggregation_graph(value)
            with self.assertRaises(GRAPH.GraphRulerError):
                FAST.build_aggregation_graph(value, GRAPH)

    def test_coordinator_clone_full_mechanics_and_failure_gate(self):
        import test_wp2_m3_reconstruction_pipeline_v0_1 as FIXTURE
        coordinator = FIXTURE.C
        before = dict(vars(coordinator))
        future = FAST.clone_future_coordinator(coordinator, FAST.make_graph_backend(coordinator.graph))
        # Existing fixture is explicitly private mechanics, not physical proof.
        receipt = FIXTURE._receipt()
        expected = FIXTURE._run(receipt)
        actual = future._run_pipeline_core(receipt, FIXTURE._CONTRACT, FIXTURE._ASSOC,
                                           FIXTURE._bound, FIXTURE._itp_graph, FIXTURE._SCC)
        self.assertEqual(expected, actual)
        self.assertIs(future.run_reconstruction_pipeline_final.__globals__['graph'], future.graph)
        self.assertIs(future.run_reconstruction_pipeline_final.__globals__['_run_pipeline_core'],
                      future._run_pipeline_core)
        with self.assertRaisesRegex(coordinator.ReconstructionCoordinatorError,
                                    'reconstruction_contract_sha_ne_frozen'):
            future._run_pipeline_core(receipt, FIXTURE._CONTRACT + b'\n', FIXTURE._ASSOC,
                                       FIXTURE._bound, FIXTURE._itp_graph, FIXTURE._SCC)
        self.assertEqual(before, vars(coordinator))

    def test_four_shape_clouds_identical_including_zero_mass_site(self):
        value = frame([(f'p{i}', [[1. + .35*i, 1., 1.], [1. + .35*i, 1.1, 1.],
                                 [1. + .35*i, 1.2, 1.1]], [[0, 0, 0]] * 3)
                       for i in range(6)])
        results = []
        for graph in self.assert_graph_equal(value):
            component = COMPONENT.build_component_summary(graph)
            selected = component['largest_finite_component']
            detail = next(c for c in component['components'] if c['members'] == selected['members'])
            sites = np.array([np.asarray(value['peptides'][pid]['coords'])
                              + np.asarray(detail['finite_lattice_offsets'][pid]) * value['box']
                              for pid in selected['members']])
            weights = np.array([72., 36., 0.])
            clouds = [np.average(sites, weights=weights, axis=1), sites.mean(axis=1),
                      sites[:, 0, :], sites.reshape(-1, 3)]
            results.append([MARKS.compute_shape_marks(p) for p in clouds])
        self.assertEqual(results[0], results[1])


def benchmark():
    rows = []
    for n in (600, 1200):
        value = random_frame(n, beads=8)
        start = time.perf_counter()
        slow = GRAPH.build_aggregation_graph(value)
        old_time = time.perf_counter() - start
        start = time.perf_counter()
        prepared = FAST.prepare_contact_frame(value, GRAPH)
        new = FAST.build_aggregation_graph(value, GRAPH, prepared=prepared)
        new_time = time.perf_counter() - start
        if slow != new:
            raise AssertionError('benchmark_graph_ne')
        row = {'n_molecules': n, 'sites_per_molecule': 8, 'slow_seconds': old_time,
               'fast_seconds': new_time, 'speedup': old_time/new_time,
               'all_molecule_pairs': n*(n-1)//2,
               'candidate_molecule_pairs': len(prepared.molecule_pairs),
               'graph_receipt_exact_equal': True, 'basis': 'SYNTHETIC_LOCAL_GRAPH_ONLY'}
        rows.append(row)
        print(json.dumps(row), flush=True)
    return rows


def benchmark_real_shard(directory, frame_index):
    """Read exactly one cached coordinate frame, never an XTC or remote node.

    This verifies the graph implementation on real coordinates, not the mass
    authority or a complete model pipeline. The expected cache layout is the
    existing panel114 .coords/.registry/.frames.parquet shard.
    """
    import hashlib
    import pyarrow.parquet as pq
    directory = Path(directory).resolve(strict=True)
    stem = directory.name
    coords_path = directory / (stem + '.coords.parquet')
    table = pq.read_table(coords_path, filters=[('frame_idx', '=', frame_index)],
                          use_threads=False).sort_by([('bead_global_idx', 'ascending')])
    registry = pq.read_table(directory / (stem + '.registry.parquet'),
                             use_threads=False).sort_by([('bead_global_idx', 'ascending')])
    meta = pq.read_table(directory / (stem + '.frames.parquet'),
                         filters=[('frame_idx', '=', frame_index)], use_threads=False).to_pylist()
    if len(meta) != 1 or table.num_rows != registry.num_rows or table.num_rows == 0:
        raise ValueError('real_shard_frame_or_registry_incomplete')
    if table['bead_global_idx'].to_pylist() != registry['bead_global_idx'].to_pylist():
        raise ValueError('real_shard_bead_order_ne')
    xyz = np.stack([table[axis].to_numpy() for axis in ('x', 'y', 'z')], axis=1)
    offsets = np.stack([table[axis].to_numpy() for axis in ('ox', 'oy', 'oz')], axis=1)
    mids = registry['molecule_id'].to_numpy()
    box = np.diag(np.asarray(json.loads(meta[0]['box_json']))).tolist()
    value = frame([(f'p{int(mid):05d}', xyz[mids == mid].tolist(), offsets[mids == mid].tolist())
                   for mid in sorted(set(mids))], box=box)
    start = time.perf_counter()
    slow = GRAPH.build_final_aggregation_graph(value, CONTRACT)
    old_time = time.perf_counter() - start
    start = time.perf_counter()
    prepared = FAST.prepare_contact_frame(value, GRAPH)
    new = FAST.build_aggregation_graph(value, GRAPH, CONTRACT, prepared=prepared)
    new_time = time.perf_counter() - start
    if slow != new or COMPONENT.build_component_summary(slow) != COMPONENT.build_component_summary(new):
        raise AssertionError('real_frame_graph_or_component_ne')
    row = {'basis': 'ONE_REAL_M2_COORDINATE_FRAME_GRAPH_ONLY_NOT_M3_AUTHENTICATION',
           'source_coordinates_path': str(coords_path), 'frame_index': frame_index,
           'n_molecules': len(value['peptides']), 'n_beads': len(xyz),
           'decoded_xyz_sha256': hashlib.sha256(xyz.astype('<f8').tobytes()).hexdigest(),
           'slow_seconds': old_time, 'fast_seconds': new_time, 'speedup': old_time/new_time,
           'candidate_molecule_pairs': len(prepared.molecule_pairs),
           'graph_receipt_exact_equal': True, 'component_receipt_exact_equal': True}
    print(json.dumps(row), flush=True)
    return row


if __name__ == '__main__':
    if '--benchmark' in sys.argv:
        benchmark()
    elif '--real-shard' in sys.argv:
        import argparse
        parser = argparse.ArgumentParser()
        parser.add_argument('--real-shard', required=True)
        parser.add_argument('--frame-index', required=True, type=int)
        args = parser.parse_args()
        benchmark_real_shard(args.real_shard, args.frame_index)
    else:
        unittest.main()
