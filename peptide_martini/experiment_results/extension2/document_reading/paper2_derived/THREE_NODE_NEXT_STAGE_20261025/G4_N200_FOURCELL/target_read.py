#!/usr/bin/env python3
"""N-variable target/partner adapter, reusing the established site/geometry math.

Production reading preserves the existing 0.5, 1.5, ..., 599.5 ns CG grid.
One target is read in all four cells; whole-box companions remain distinct.
The sparse residue keys preserve identities for later, explicitly scoped event
analysis. They are aromatic contacts, not the all-bead qualified association graph.
"""
from __future__ import annotations
import argparse
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'package/science'))
from frozen_math import require, local_observables, site_center_distances
from frozen_math import site_partner_sets_with_residue_keys, partner_counts_from_residue_keys

FIELDS = ['d', 'phi_a', 'phi_b', 'theta_BBB', 'n1', 'n2', 'I_site', 'U', 'A', 'O', 'n1_only', 'n2_only', 'random_E_Jaccard']
RESIDUES = {'K': 'LYS', 'W': 'TRP', 'F': 'PHE', 'D': 'ASP'}


@lru_cache(maxsize=None)
def random_jaccard(a, b, pool):
    require(0 <= a <= pool and 0 <= b <= pool, 'finite_partner_pool')
    if a+b == 0:
        return np.nan
    denominator = math.comb(pool, b)
    return sum(math.comb(a, k)*math.comb(pool-a, b-k)/denominator*k/(a+b-k)
               for k in range(max(0, a+b-pool), min(a, b)+1))


def topology(path, sequence):
    """Parse unchanged molecular geometry. Conditional bonds are graph edges only."""
    section, atoms, edges, virtual = '', [], [], []
    for line in Path(path).read_text().splitlines():
        line = line.split(';', 1)[0].strip()
        if not line or line.startswith('#'):
            continue
        if line.startswith('['):
            section = line.strip('[] ').strip(); continue
        t = line.split()
        if section == 'atoms':
            atoms.append({'resid': int(t[2]), 'resname': t[3], 'name': t[4], 'mass': float(t[7]) if len(t) > 7 else None})
        elif section in ('bonds', 'constraints'):
            edges.append((int(t[0]) - 1, int(t[1]) - 1))
        elif section == 'virtual_sitesn':
            require(t[1] == '2', 'virtual_type_unsupported')
            v, parents = int(t[0]) - 1, [int(k) - 1 for k in t[2:]]
            virtual.append((v, parents)); edges.extend((v, p) for p in parents)
    residues = [next(a['resname'] for a in atoms if a['resid'] == k) for k in (1, 2, 3)]
    require(residues == [RESIDUES[c] for c in sequence], 'sequence_topology_identity')
    selected, counts = [], []
    for rid, letter in enumerate(sequence, 1):
        if letter in ('F', 'W'):
            ids = [i for i, a in enumerate(atoms) if a['resid'] == rid and a['name'].startswith('SC')]
            require(len(ids) == (5 if letter == 'W' else 3), 'adapted_M3_aromatic_mapping')
            selected.extend(ids); counts.append(len(ids))
    require(len(counts) == 2, 'two_aromatic_residues_required')
    return {'atoms': atoms, 'edges': edges, 'virtual': virtual, 'selected': selected, 'counts': counts, 'sequence': sequence}


def whole(xyz, box, edges):
    out = np.empty_like(xyz); out[0] = xyz[0]
    graph = [set() for _ in xyz]
    for i, j in edges:
        graph[i].add(j); graph[j].add(i)
    seen, queue = {0}, [0]
    for i in queue:
        for j in sorted(graph[i]):
            if j not in seen:
                delta = xyz[j] - xyz[i]; delta -= box * np.round(delta / box)
                out[j] = out[i] + delta; seen.add(j); queue.append(j)
    require(len(seen) == len(xyz), 'disconnected_molecule')
    return out


def frame(xyz, box, spec, n, target):
    require(0 <= target < n and n >= 2, 'target_domain')
    box = np.asarray(box, dtype=float)
    require(box.shape == (3,) and np.all(box > 2.2), 'orthorhombic_box_required')
    bpp = len(spec['atoms'])
    coords = np.asarray(xyz[:n*bpp], dtype=float).reshape(n, bpp, 3)
    sites = coords[:, spec['selected']].reshape(-1, 3)
    _, edges, partners, keys = site_partner_sets_with_residue_keys(sites, box, n, spec['counts'], .60)
    totals, replay, _, _ = partner_counts_from_residue_keys(n, keys.tolist())
    require(replay == partners, 'partner_key_replay')
    distances = site_center_distances(sites, box, n, spec['counts'])
    A = np.zeros(n, dtype=int)
    for key in keys:
        a, b = divmod(int(key), 2*n); A[a//2] += 1; A[b//2] += 1
    values = []
    for i in range(n):
        x = whole(coords[i], box, spec['edges'])
        for v, parents in spec['virtual']:
            masses = [spec['atoms'][j]['mass'] for j in parents]
            require(all(m is not None and m > 0 for m in masses), 'virtual_parent_masses')
            predicted = np.average(x[parents], axis=0, weights=masses)
            require(np.linalg.norm(predicted-x[v]) < .004, 'native_virtual_coordinate')
        geo = local_observables({'beads': [dict(a, evaluated_position_nm=p.tolist()) for a, p in zip(spec['atoms'], x)]})
        require(abs(geo['d']-distances[i]) < 1e-10, 'distance_kernel_regression')
        first, second = partners[i]
        n1, n2, shared, union = len(first), len(second), len(first & second), len(first | second)
        require(union == n1+n2-shared, 'union_identity')
        values.append([geo[k] for k in FIELDS[:4]] + [n1, n2, shared, union, int(A[i]),
                      shared/union if union else np.nan, n1-shared, n2-shared, random_jaccard(n1, n2, n-1)])
    values = np.asarray(values, dtype=float)
    covered = values[:, 7] > 0
    means = {key: float(values[:, i].mean()) for i, key in enumerate(FIELDS) if key not in ('O', 'random_E_Jaccard')}
    means['O'] = float(values[covered, 9].mean()) if covered.any() else None
    means['random_E_Jaccard'] = float(values[covered, 12].mean()) if covered.any() else None
    means['O_coverage'] = float(covered.mean())
    means['actual_peptide_mM'] = n / (.602214076*np.prod(box))*1000
    first, second = partners[target]
    target_fields = {key: (float(v) if np.isfinite(v) else None) for key, v in zip(FIELDS, values[target])}
    target_fields['O_defined'] = bool(values[target, 7] > 0)
    target_fields['site1_partner_ids'] = sorted(first)
    target_fields['site2_partner_ids'] = sorted(second)
    target_fields['shared_partner_ids'] = sorted(first & second)
    target_fields['site1_only_partner_ids'] = sorted(first - second)
    target_fields['site2_only_partner_ids'] = sorted(second - first)
    return {'target': target_fields, 'whole_box': means, 'values': values,
            'residue_keys': keys, 'aromatic_edges': edges, 'count_identity': totals}


def read_gro(path):
    lines = Path(path).read_text().splitlines(); n = int(lines[1])
    require(len(lines) == n+3, 'gro_frame_length')
    coords = np.asarray([[float(line[a:b]) for a, b in ((20, 28), (28, 36), (36, 44))] for line in lines[2:-1]])
    box = np.asarray(list(map(float, lines[-1].split())))
    return coords, box


def reduce_values(values):
    result = {}
    for i, key in enumerate(FIELDS):
        x = values[:, i]; valid = np.isfinite(x)
        result[key] = float(x[valid].mean()) if valid.any() else None
    result['O_coverage_fraction'] = float(np.isfinite(values[:, 9]).mean())
    result['n_frames'] = len(values)
    return result


def read_run(run, xtc, out):
    """Finite read only; no restart of production and no sequence-group claim."""
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    rid = json.loads((run/'RUN_IDENTITY.json').read_text())
    require((run/'md.tpr').is_file(), 'destination_production_TPR_required_not_engineering_EM_TPR')
    source_stat = xtc.stat()
    spec = topology(run/'target.itp', rid['sequence'])
    require(not out.exists(), 'new_scientific_output_required')
    samples, keys, offsets, times, boxes, whole_rows = [], [], [0], [], [], []
    with XTCFile(str(xtc), 'r') as stream:
        for index in range(30001):
            fr = stream.read()
            require(abs(float(fr.time)-index*20) < .05 and int(fr.step) == index*1000, 'fixed_production_time_grid')
            if index % 50 != 25:
                continue
            box = np.asarray(fr.box, dtype=float)
            require(np.max(np.abs(box - np.diag(np.diag(box)))) < 1e-7, 'orthorhombic_frame')
            result = frame(fr.x, np.diag(box), spec, rid['N'], rid['target_id_0based'])
            samples.append(result['values'][rid['target_id_0based']])
            keys.extend(result['residue_keys'].tolist()); offsets.append(len(keys))
            times.append(float(fr.time)); boxes.append(np.diag(box)); whole_rows.append(result['whole_box'])
        try:
            stream.read(); raise ValueError('extra_production_frames')
        except (EOFError, StopIteration):
            pass
    require(times == [500+1000*k for k in range(600)], '600_science_frames')
    require((xtc.stat().st_size, xtc.stat().st_mtime_ns) == (source_stat.st_size, source_stat.st_mtime_ns), 'trajectory_changed_during_read')
    out.mkdir(parents=True)
    values = np.asarray(samples)
    np.savez_compressed(out/'TARGET_FRAMES.npz', values=values, fields=np.asarray(FIELDS), time_ps=np.asarray(times),
                        box_nm=np.asarray(boxes), residue_keys=np.asarray(keys, dtype=np.int64),
                        residue_key_offsets=np.asarray(offsets, dtype=np.int64),
                        target_id=np.asarray(rid['target_id_0based']), n_peptides=np.asarray(rid['N']))
    windows = {}
    for name, begin in [('primary', 0), ('late', 300)]:
        windows[name] = {'target_run_mean': reduce_values(values[begin:begin+300]),
                         'target_blocks': [reduce_values(values[begin+i:begin+i+50]) for i in range(0, 300, 50)]}
    output = {'status': 'SINGLE_TARGET_FIXED_TERM_READOUT_NOT_GROUP_OR_SAMPLING_ACCEPTANCE',
              'run_identity': rid, 'windows': windows, 'whole_box_frames': whole_rows,
              'target_npz_sha256': hashlib.sha256((out/'TARGET_FRAMES.npz').read_bytes()).hexdigest(),
              'production_tpr_sha256': hashlib.sha256((run/'md.tpr').read_bytes()).hexdigest(),
              'trajectory_sha256': hashlib.file_digest(open(xtc, 'rb'), 'sha256').hexdigest(),
              'definition': 'Main four-cell comparisons always use target_run_mean; whole_box is separately reported.',
              'angle_mean_rule': 'Arithmetic angle means are descriptive only; use raw periodic target distributions for interpretation.',
              'random_expectation': 'Exact hypergeometric E[I/U] conditional on actual n1,n2 and N-1 uniform independent partner pool; diagnostic, never subtracted.',
              'not_implemented_here': ['qualified all-bead graph', 'LENS aggregation', 'TimeSOAP', 'sampling certification']}
    (out/'RUN_SUMMARY.json').write_text(json.dumps(output, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)+'\n')
    return output


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', required=True, type=Path)
    p.add_argument('--xtc', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    a = p.parse_args(); print(read_run(a.run, a.xtc, a.out)['status'])
