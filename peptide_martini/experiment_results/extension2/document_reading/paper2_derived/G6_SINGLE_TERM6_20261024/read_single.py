#!/usr/bin/env python3
"""G6 single-term per-run successor; source adapter to unchanged accepted mathematics."""
import argparse
import ast
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import statistics
import struct
import sys
import types
from numbers import Integral

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
N = 600
SITE_COUNTS = (5, 3)
PINS = {
    'frozen_counts_source.py': '6db9257402723cf74b67cdab37625322b97432f15f4a1d6fb2ef31c3ec5c4939',
    'legacy_g6_retention.py': '9cf4b9f85e7dfccffc0c5607277c06a024572dbfa9e6e54791332a651fcef0ea',
    'legacy_g6_graph.py': 'aa0adc5f681ac9b4238ad5ea1b543e38c56132c9cc39cc0d8e971178e19e81b4',
}
BASE = ('require site_layout site_center_distances compute_sites_frame aggregate scanner_namespace '
        'concentration_mM parse_itp_atoms aromatic_selection parse_gro_prefix gro_peptide_atoms '
        'summarize window_layer check partner_counts_from_residue_keys validate_count_frame '
        'summarize_counts count_window_layers site_partner_sets_with_residue_keys count_frame').split()
GRAPH = ('is_sha256 read_small read_bound stable canonical load_frozen_graph_code graph_frame_edges '
         'site_partner_sets crosslayer_frame xsummarize').split()
RETENTION = ('partner_keys_frame isin_sorted grid_runs retention_invariant retention_start '
             'acc_new acc_add acc_out retention_window').split()


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def pin(path):
    path = Path(path).resolve()
    return dict(path=str(path), size=path.stat().st_size, sha256=sha(path))


def atomic(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + '\n')
    temporary.replace(path)


def parts(name):
    path = HERE / 'reader_support' / name
    need(sha(path) == PINS[name], 'unchanged_kernel_source:' + name)
    text = path.read_text()
    tree = ast.parse(text)
    fs = {q.name: ast.get_source_segment(text, q) for q in tree.body if isinstance(q, ast.FunctionDef)}
    values = {}
    for q in tree.body:
        if isinstance(q, ast.Assign) and len(q.targets) == 1 and isinstance(q.targets[0], ast.Name):
            try:
                values[q.targets[0].id] = ast.literal_eval(q.value)
            except (ValueError, TypeError):
                pass
    return fs, values


def load_math():
    k = types.ModuleType('g6_accepted_math')
    k.__dict__.update(Path=Path, np=np, cKDTree=cKDTree, Integral=Integral, hashlib=hashlib,
                      json=json, os=os, sys=sys, struct=struct, statistics=statistics)
    sources = [('frozen_counts_source.py', BASE), ('legacy_g6_graph.py', GRAPH),
               ('legacy_g6_retention.py', RETENTION)]
    for source, functions in sources:
        fs, values = parts(source)
        k.__dict__.update(values)
        exec(compile('\n\n'.join(fs[f] for f in functions), '<unchanged:' + source + '>', 'exec'), k.__dict__)
    # Time selection is this intervention's fixed 350 ns contract, not the old 600 ns runs.
    _, base = parts('frozen_counts_source.py')
    for name in ('SCAN_SOURCE', 'COUNT_FIELDS', 'SITE_TABLE', 'AA3'):
        k.__dict__[name] = base[name]
    k.N = N
    return k


def bind_graph(k, sequence, run_itp):
    """Reuse G6-specific N600 registry/null assets, never G4's 15-bead identity."""
    _, old = parts('legacy_g6_graph.py')
    original = next(b for b in old['BINDINGS'] if b['sequence'] == sequence)
    bound = original['xlayer']['binding']
    support = HERE / 'reader_support'
    path = support / 'bindings' / (sequence + '.json')
    need(sha(path) == bound['sha256'] and path.stat().st_size == bound['size'], 'old_G6_binding_changed')
    binding = json.loads(path.read_text())
    # The original code bytes remain pinned. Prefer a portable checked copy if supplied.
    code = []
    for item in old['CODE']:
        relative = Path(item['path']).relative_to(old['PKG_ROOT'])
        portable = support / 'graph_pkg' / relative
        code.append(dict(item, path=str(portable)) if portable.is_file() else item)
    G = k.load_frozen_graph_code(code)
    def local_pin(original, filename):
        local = support / filename
        need(local.is_file() and sha(local) == original['sha256'] and local.stat().st_size == original['size'],
             'G6_graph_asset_changed:' + filename)
        return dict(original, path=str(local))
    original_binding = binding
    binding = dict(binding)
    for key, suffix in [('native_itp', 'native.itp'), ('adapted_itp', 'adapted.itp')]:
        binding[key] = local_pin(binding[key], sequence + '_' + suffix)
    binding['ff'] = local_pin(binding['ff'], 'martini_v3.0.0.itp')
    registry = G['mass'].build_registry_from_itp(binding['native_itp'], binding['adapted_itp'], binding['ff'],
                    sequence=sequence, model='M3', n_molecules=N, molecule_name=binding['molecule_name'])
    branch = next(b for b in original_binding['null_branches'] if b['cutoff_nm'] == .6)
    need({q: branch[q] for q in ('context', 'result')} == original['xlayer']['null_0_60'], 'G6_null_identity')
    branch = {q: local_pin(branch[q], q + '_0_60.json') for q in ('context', 'result')}
    nc = json.loads(G['null']._file_bytes(branch['context']))
    nr = json.loads(G['null']._file_bytes(branch['result']))
    asset = nc['assets'][sequence]
    need(nc['physical_files_verified'] is True and asset['registry_beads'] == registry['beads'], 'G6_null_registry')
    context = G['null'].sequence_context(nc, nr, sequence, expected_pipeline='M3', expected_n_molecules=N, expected_cutoff_nm=.6)
    need(context['selected_rule'] == old['RULE'] and context['p_assoc_enabled'] is True and context['status'] == 'ESTIMABLE', 'G6_graph_rule')
    actual = k.parse_itp_atoms(Path(run_itp).read_text())
    reference = k.parse_itp_atoms(registry['source_texts']['adapted_itp'])
    need(actual == reference and len(actual) == 12, 'current_G6_atom_rows_differ_from_graph_registry')
    # Proper torsion k changes do not alter the reconstruction bond/virtual-site topology.
    topology = G['topology'].derive_itp_topology(G['reader'].read_bound(binding['native_itp']), registry['beads'])
    graph = dict(registry={q: registry[q] for q in ('beads', 'n_molecules', 'registry_digest', 'model_variant')},
                 rule=context['selected_rule'], nb=12, topology=topology)
    return G, graph, dict(sequence=sequence, n_molecules=N, bead_count=12, rule=context['selected_rule'],
                         registry_digest=registry['registry_digest'], context_digest=context['context_digest'],
                         evaluation_digest=context['evaluation_digest'], original_binding=bound)


def topology_selection(k, sequence, text):
    template = k.parse_itp_atoms(text)
    need(sequence in ('WDF', 'WFD') and len(template) == 12, 'G6_12_beads_required')
    local, counts, residues = k.aromatic_selection(sequence, template)
    need(counts == [5, 3], 'G6_TRP_then_PHE_required')
    return template, np.array([12 * m + i for m in range(N) for i in local]), residues


def input_identity(run, sequence, arm):
    need(sequence == 'WFD' and arm in ('H', 'HPRIME'), 'single_term_scope')
    needed = ['md.xtc', 'md.tpr', 'md.gro', 'md.log', 'PEP_0.itp', 'TECHNICAL_COMPLETE.json']
    files = {name: pin(run / name) for name in needed}
    need(files['PEP_0.itp']['sha256'] == sha(HERE / 'itp' / (sequence + '_' + arm + '.itp')), 'sequence_arm_ITP_identity')
    technical = json.loads((run / 'TECHNICAL_COMPLETE.json').read_text())
    need(isinstance(technical, dict) and technical.get('status') == 'TECHNICAL_COMPLETE'
         and technical.get('run_id') == run.name and technical.get('production_ns') == 350,
         'technical_receipt_identity_and_terminal')
    for name in ('md.xtc', 'md.tpr', 'md.gro', 'md.log', 'PEP_0.itp'):
        recorded = technical.get('files', {}).get(name, {})
        need(isinstance(recorded, dict) and recorded.get('sha256') == files[name]['sha256'],
             'technical_receipt_file_SHA:' + name)
    log = (run / 'md.log').read_text(errors='replace')
    need('Finished mdrun' in log, 'production_not_finished')
    for name in ('SOURCE_MANIFEST.json', 'PREPARE_RECEIPT.json'):
        if (run / name).is_file():
            files[name] = pin(run / name)
    # Native full time-grid/terminal checks below independently enforce 350 ns.
    return dict(run_id=run.name, run_directory=str(run), sequence=sequence, arm=arm,
                N=N, expected_ns=350, files=files, reader_sha256=sha(__file__), kernels=PINS)


def frame_cache(path, values=None):
    if values is not None:
        temporary = path.with_name(path.name + '.tmp')
        with temporary.open('wb') as stream:
            np.savez_compressed(stream, **values)
        temporary.replace(path)
    with np.load(path, allow_pickle=False) as saved:
        return {key: saved[key] for key in saved.files}


def decode(k, run, out, identity, select, gro_xyz):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    xtc = run / 'md.xtc'
    before = xtc.stat()
    wanted = list(range(25, 17500, 50)) + [17500]
    scanner, headers = k.scanner_namespace(k.SCAN_SOURCE, set(wanted))
    with xtc.open('rb', buffering=8 << 20) as stream:
        scan = scanner['_scan_stream'](stream, before.st_size, expected_size=before.st_size,
                   expected_sha256=identity['files']['md.xtc']['sha256'], expected_frames=17501,
                   expected_step_delta=1000, expected_time_delta_ps=20.)
    need(scan['last_time_ps'] == 350000. and scan['last_step'] == 17500000 and [h['frame_index'] for h in headers] == wanted,
         '350ns_complete_XTC_grid')
    arrays = out / 'arrays'; arrays.mkdir(exist_ok=True)
    index_path = out / 'FRAME_INDEX.json'
    index = json.loads(index_path.read_text()) if index_path.exists() else {'source_identity': identity, 'frames': []}
    need(index['source_identity'] == identity, 'resume_source_changed')
    with XTCFile(str(xtc), 'r') as stream:
        for j, header in enumerate(headers):
            target = arrays / ('frame_%03d.npz' % j)
            if j < len(index['frames']) and target.is_file():
                need(sha(target) == index['frames'][j]['sha256'], 'committed_frame_changed')
                continue
            need(j <= len(index['frames']), 'frame_index_gap')
            stream._bytes_seek(header['byte_offset']); frame = stream.read()
            need(frame.time == header['time_ps'] and frame.step == header['step'] and np.isfinite(frame.x).all(), 'decoded_frame_identity')
            box = np.asarray(frame.box, dtype=float); lengths = np.diag(box)
            need(np.max(np.abs(box - np.diag(lengths))) < 1e-12 and min(lengths) > 1.2, 'orthorhombic_box')
            coords = np.asarray(frame.x[select], dtype=float)
            result = k.compute_sites_frame(coords, lengths, N, SITE_COUNTS)
            if j == 350:
                delta = np.asarray(frame.x[:N * 12], dtype=float) - gro_xyz
                delta -= lengths * np.round(delta / lengths)
                error = float(np.linalg.norm(delta, axis=1).max())
                payload = dict(qc=json.dumps(dict(max_peptide_MIC_difference_nm=error, within_0_002nm=error <= .002)))
            else:
                row = dict(result, logical_time_ps=header['time_ps'], concentration_mM=k.concentration_mM(N, lengths))
                counts = dict(k.count_frame(coords, lengths, SITE_COUNTS, result), logical_time_ps=header['time_ps'])
                ku, ks, _ = k.partner_keys_frame(coords, lengths, SITE_COUNTS, result)
                payload = dict(xyz=np.asarray(frame.x[:N * 12], dtype=np.float32), box=box,
                               row=json.dumps(row), counts=json.dumps(counts), ku=ku, ks=ks)
            frame_cache(target, payload)
            record = dict(path='arrays/' + target.name, sha256=sha(target), time_ps=header['time_ps'])
            if j < len(index['frames']): index['frames'][j] = record
            else: index['frames'].append(record)
            atomic(index_path, index)
    need(k.stable(before) == k.stable(xtc.stat()), 'XTC_changed_during_read')
    return scan, index


def run_read(run, sequence, arm, out):
    run, out = Path(run).resolve(), Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    with (out / '.reader.lock').open('a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        identity = input_identity(run, sequence, arm)
        complete = out / 'READ_COMPLETE.json'
        if complete.exists():
            old = json.loads(complete.read_text())
            need(old['source_identity'] == identity, 'complete_source_changed')
            for relative, digest in old['output_sha256'].items(): need(sha(out / relative) == digest, 'complete_output_changed')
            cached = json.loads((out / 'FRAME_INDEX.json').read_text())
            need(cached['source_identity'] == identity and len(cached['frames']) == 351, 'complete_cache_identity')
            if all((out / r['path']).is_file() for r in cached['frames']):
                for r in cached['frames']: need(sha(out / r['path']) == r['sha256'], 'complete_cache_changed')
                return old
            # Missing cache can be rebuilt; accepted small-result bytes must remain identical.
        k = load_math()
        template, select, residues = topology_selection(k, sequence, (run / 'PEP_0.itp').read_text())
        gro = (run / 'md.gro').read_bytes()
        natoms, gro_xyz = k.parse_gro_prefix(gro, N * 12, lambda i: (template[i % 12]['residue_name'], template[i % 12]['bead_name']))
        need(k.gro_peptide_atoms(gro) == N * 12, 'actual_N600_G6_GRO')
        scan, index = decode(k, run, out, identity, select, gro_xyz)
        need(scan['natoms'] == natoms, 'GRO_XTC_atom_count')
        if complete.exists():
            return old
        saved = [frame_cache(out / q['path']) for q in index['frames']]
        rows = [json.loads(str(q['row'])) for q in saved[:350]]
        counts = [json.loads(str(q['counts'])) for q in saved[:350]]
        ku, ks = [q['ku'] for q in saved[:350]], [q['ks'] for q in saved[:350]]
        windows = {'primary': (50, 350), 'companion': (0, 300)}
        small = out / 'SMALL_RESULTS'; small.mkdir(exist_ok=True)
        basic = {'source_identity': identity, 'site_roles': residues, 'base_layers': {n: k.window_layer(rows, a, z) for n, (a, z) in windows.items()},
                 'partner_count_layers': k.count_window_layers(counts, N), 'terminal_qc': json.loads(str(saved[350]['qc'])), 'XTC_scan': scan}
        atomic(small / 'BASIC_SITE.json', basic)
        retention = {n: k.retention_window(ku[a:z], ks[a:z], [q['logical_time_ps'] for q in rows[a:z]]) for n, (a, z) in windows.items()}
        atomic(small / 'RETENTION.json', retention)
        graph_rows, graph_status = [], 'COMPLETE'
        try:
            G, graph, graph_identity = bind_graph(k, sequence, run / 'PEP_0.itp')
            graph_index_path = out / 'GRAPH_INDEX.json'
            graph_index = json.loads(graph_index_path.read_text()) if graph_index_path.exists() else dict(source_identity=identity, graph_identity=graph_identity, frames={})
            need(graph_index['source_identity'] == identity and graph_index['graph_identity'] == graph_identity, 'graph_cache_identity_changed')
            for j, q in enumerate(saved[:350]):
                target = out / 'arrays' / ('graph_%03d.json' % j)
                if target.exists() and str(j) in graph_index['frames']:
                    need(sha(target) == graph_index['frames'][str(j)], 'graph_cache_bytes_changed')
                    row = json.loads(target.read_text()); need(row['graph_identity'] == graph_identity, 'graph_resume_source_changed')
                else:
                    P, lcc, edges = k.graph_frame_edges(G, graph, np.asarray(q['xyz'], dtype=float), q['box'])
                    coords = np.asarray(q['xyz'][select], dtype=float)
                    cross, groups = k.crosslayer_frame(coords, np.diag(q['box']), SITE_COUNTS, rows[j], edges)
                    row = dict(graph_identity=graph_identity, P=P, lcc=lcc, cross=cross, groups={n: sorted(v) for n, v in groups.items()})
                    atomic(target, row)
                    graph_index['frames'][str(j)] = sha(target)
                    atomic(graph_index_path, graph_index)
                graph_rows.append(row)
            def summary(items):
                return dict(n_frames=len(items), P_fraction=sum(q['P'] for q in items)/len(items),
                            largest_component_fraction_mean=float(np.mean([q['lcc'] for q in items])),
                            crosslayer=k.xsummarize([q['cross'] for q in items], [{n: frozenset(v) for n,v in q['groups'].items()} for q in items]))
            output = {n: dict(run_mean=summary(graph_rows[a:z]), blocks=[summary(graph_rows[a+i*50:a+(i+1)*50]) for i in range(6)]) for n,(a,z) in windows.items()}
            atomic(small / 'GRAPH.json', dict(status='COMPLETE', source=graph_identity, windows=output))
        except (FileNotFoundError, ValueError, RuntimeError) as error:
            graph_status = 'NOT_COMPLETE:' + str(error)
            atomic(small / 'GRAPH.json', dict(status='NOT_COMPLETE', error=str(error), completed_frames=len(graph_rows)))
        okay = graph_status == 'COMPLETE' and basic['terminal_qc']['within_0_002nm']
        result = dict(status='COMPLETE' if okay else 'PARTIAL_NOT_COMPLETE', source_identity=identity,
                      components=dict(basic_sites='COMPLETE', retention='COMPLETE', graph=graph_status),
                      selected_frames=350, sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN',
                      scientific_admission=False, UTC=datetime.now(timezone.utc).isoformat(),
                      output_sha256={str(p.relative_to(out)): sha(p) for p in small.glob('*.json')})
        atomic(complete if okay else out / 'READ_PARTIAL.json', result)
        return result


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--run-dir', required=True); p.add_argument('--sequence', choices=['WFD'], required=True)
    p.add_argument('--arm', choices=['H', 'HPRIME'], required=True); p.add_argument('--out', required=True)
    a = p.parse_args()
    result = run_read(a.run_dir, a.sequence, a.arm, a.out)
    print(json.dumps({q: result[q] for q in ('status', 'components', 'selected_frames', 'sampling_status')}))
    sys.exit(0 if result['status'] == 'COMPLETE' else 2)
