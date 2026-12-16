#!/usr/bin/env python3
"""Frozen tables, independent block arithmetic, immutable 534+18 union.

Reads only completed small JSONL output and prior accepted local records.
"""
import argparse, ast, collections, math, sys
sys.dont_write_bytecode = True
from read_candidate import *

OLD = DER / 'M3_SCIENCE_CLOSE_20261017/SIX_NODE_MERGED348'
HELPERS = DER / 'XB1N_SCIENCE_CLOSE_20261017/accept_existing60.py'
MERGER = DER / 'M3_SCIENCE_CLOSE_20261017/merge_global534.py'
LOW = DER / 'PENTA5X_READOUT_20261007_FULL36_FINAL/tables_full36_final'
JUDGE = DOC / 'second_paper_penta8h_tables_v2_20261004_final.py'
Q = {'O': 'O_mean_covered_peptides', 'd_nm': 'distance_mean_nm',
     'A': 'residue_contact_degree_all_peptides', 'U': 'aromatic_partner_degree_all_peptides'}

def frozen():
    f = json.loads((HERE / 'CODE_FREEZE.json').read_text())
    assert all(sha(p) == h for p, h in f['pins'].items())

def old_rows():
    m = json.loads((OLD / 'MANIFEST.json').read_text())
    assert m['n_run_ids'] == 348 and len(set(m['run_ids'])) == 348
    assert all(sha(OLD / name) == h for name, h in m['outputs'].items())
    rows = json.loads((OLD / 'run_windows348.json').read_text())
    assert len(rows) == 696
    return rows

def raw_prior(cohort):
    rows = [r for r in old_rows() if r['cohort'] == cohort and r['window'] == 'main']
    merge = load('m21_prior_union_functions', MERGER)
    sources = {}
    out = []
    for row in rows:
        path = row['accepted_stream_path']
        if path not in sources:
            assert sha(path) == row['stream_sha256']
            sources[path] = merge.source_results(path)
        r = sources[path][row['arm'], row['native_run_id']]
        assert r['source_identity']['xtc']['sha256'] == row['physical_source_identity']['xtc']['sha256']
        out.append(r)
    assert len(out) == (87 if cohort == 'penta8h' else 27)
    return out

def parser():
    # Original parser with its previously accepted source-locator/gate discovery
    # adaptation, selecting only this directory and the actual node label.
    m = load('m21_prior_transport_parser', HELPERS)
    return m.parser(HERE, 'm2.1')

def tables(parsed):
    pj = load('m21_original_penta96_judge', JUDGE)
    pj.check_final(); pj.check_pins()
    pr = raw_prior('penta8h') + parsed['pentaG4A'][1]
    runs = {(r['arm'][:2], r['sequence'], r['replicate']): r for r in pr}
    assert len(runs) == len(pr) == 96
    ctx = pj.context(runs, {}, {},
        str(LOW / 'penta5x_judge.json') + '=' + sha(LOW / 'penta5x_judge.json'),
        str(LOW / 'penta5x_runs.tsv') + '=' + sha(LOW / 'penta5x_runs.tsv'))
    penta = pj.judge(ctx)
    assert not penta['release_hold']
    helper = load('m21_original_low_hepta_table_helpers', HELPERS)
    old = helper.oldref.load_old()
    hr = raw_prior('hepta4') + parsed['heptaG4A'][1]
    assert len(hr) == 36
    cells = []
    for model in ('M2', 'M3'):
        for fam in (r for r in helper.fixed.family_rows() if r['cohort'] == 'hepta4'):
            rr, mm, hh = helper.run_context(hr, model, (fam['focus'], fam['reference']))
            assert len(rr) == 12 and not mm and not hh
            for q in helper.QUANT:
                refs = helper.oldref.layers(old, fam['id'], model, q)
                for w in helper.WINDOWS:
                    c = helper.fixed.cell(rr, mm, hh, model, fam['id'], w, q, refs)
                    c['primary_migration'] = c['old_references'][fam['main_old_layer']]['migration']
                    c['old_reference_availability_note'] = 'Original pinned reference loader; missing companion is not substituted. Accepted WWK is not silently inserted into this older loader.'
                    cells.append(c)
    assert len(cells) == 48
    out = HERE / 'TABLES_COMPLETE_MODULES'
    assert not out.exists()
    out.mkdir()
    save(out / 'penta_high96_judge.json', penta)
    save(out / 'G4_hepta_low36_cells.json', cells)
    endpoints = parsed['pentaG4A'][2] + parsed['heptaG4A'][2]
    blocks = parsed['pentaG4A'][3] + parsed['heptaG4A'][3]
    b = helper.fixed.base()
    save(out / 'new18_run_windows.tsv', b.tsv(endpoints, list(dict.fromkeys(k for r in endpoints for k in r))).encode())
    save(out / 'new18_blocks.tsv', b.tsv(blocks, list(dict.fromkeys(k for r in blocks for k in r))).encode())
    save(out / 'ACCEPTANCE.json', {'status': 'ORIGINAL_FROZEN_TABLES_COMPLETE_PENDING_INDEPENDENT_AUDIT',
        'new_runs': 18, 'new_windows': 36, 'complete_high_penta_runs': 96,
        'complete_low_G4_hepta_runs': 36, 'reused_penta_runs': 87, 'reused_hepta_runs': 27,
        'release_hold': [], 'new_MD': False, 'scientific_sampling_PASS': False,
        'original_penta_judge_sha256': sha(JUDGE), 'original_hepta_helpers_sha256': helper.fixed.BASE_SHA})
    save(out / 'OUTPUT_SHA256.json', {p.name: sha(p) for p in out.iterdir() if p.is_file()})
    return out

def independent_new(parsed, tabledir):
    # Independent route uses native means and six blocks directly, not parser
    # endpoint values. Prior helper is used only for the old union's audit.
    rows, seen, checks, proof = [], set(), 0, {}
    for key in SPECS:
        out = outpath(key)
        c = json.loads((out / 'candidate.json').read_text())
        es = [json.loads(s) for s in (out / ('readout_' + key + '.jsonl')).read_text().splitlines()]
        assert es[-1]['event'] == 'SSH_CLOSED' and es[-1]['returncode'] == 0
        assert es[-1]['remote_read_returncode'] == 0 and es[-1]['transport'] == 'persistent_remote_finite_parent_collected_once'
        st = [e for e in es if e['event'] == 'READOUT_START']
        assert len(st) == 1 and st[0]['host'] == HOST and st[0]['boot_id'] == BOOT and st[0]['node'] == 'm2.1'
        assert st[0]['candidate_sha256'] == sha(out / 'candidate.json')
        assert st[0]['declaration_sha256'] == c['metadata']['note_sha256']
        res = [e['result'] for e in es if e['event'] == 'RUN_READOUT_COMPLETE']
        assert len(res) == 9 and [e['n_runs'] for e in es if e['event'] == 'ALL_COMPLETE'] == [9]
        bound = {r['run']: r for r in c['runs']}
        for r in res:
            b = bound[r['run']]
            assert all(r[k] == b[k] for k in ('run_id', 'sequence', 'replicate', 'arm', 'half', 'site_counts'))
            rid = b['analysis_run_id']
            assert rid not in seen
            seen.add(rid)
            assert r['n_molecules_actual_gro'] == r['n_molecules_actual_receipt'] == c['metadata']['N']
            assert r['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']
            for w, first in (('main', .5), ('late', 300.5)):
                layer = r['layers'][w]
                m, bs = layer['run_mean'], layer['blocks']
                assert m['n_frames'] == 300 and len(bs) == 6
                for i, z in enumerate(bs):
                    assert z['n_frames'] == 50 and z['block_index'] == i
                    assert z['start_ns'] == first + 50*i and z['end_ns'] == first + 50*i + 49
                    checks += 1
                for q, field in Q.items():
                    wk = 'O_frames_with_coverage' if q == 'O' else 'n_frames'
                    den = sum(z[wk] for z in bs)
                    v = math.fsum(z[field]*z[wk] for z in bs if z[wk])/den if den else None
                    assert (v is None and m[field] is None) or math.isclose(v, m[field], abs_tol=1e-10, rel_tol=0)
                    checks += 1
                ep = next(x for x in parsed[key][2] if x['run_id'] == rid and x['window'] == w)
                for q in Q:
                    label = 'd' if q == 'd_nm' else q
                    assert ep[label] == m[Q[q]]
                    checks += 1
                identity = {name: {k: v for k, v in r['source_identity'][name].items() if k in ('sha256', 'size', 'path')}
                            for name in ('xtc', 'tpr', 'gro', 'itp', 'receipt')}
                rows.append({'analysis_run_id': rid, 'native_run_id': r['run_id'], 'cohort': c['metadata']['cohort'],
                    'scope': 'original420', 'condition': 'high' if ep['N'] == 1200 else 'low',
                    'model': 'M2', 'arm': r['arm'], 'sequence': r['sequence'], 'replicate': r['replicate'],
                    'window': w, 'N': ep['N'], **{q: m[field] for q, field in Q.items()},
                    **{x: ep[x] for x in ('O_coverage_fraction', 'c_mM', 'volume_harmonic_nm3', 'aromatic_mM',
                         'residue_mM', 'bead_mM', 'model_mass_g_mol', 'mass_g_L', 'final_QC', 'xtc_sha256')},
                    'candidate_sha256': sha(out / 'candidate.json'),
                    'stream_sha256': sha(out / ('readout_' + key + '.jsonl')),
                    'accepted_stream_path': str(out / ('readout_' + key + '.jsonl')),
                    'physical_source_identity': identity})
        proof[key] = {'candidate_sha256': sha(out / 'candidate.json'),
            'stream_sha256': sha(out / ('readout_' + key + '.jsonl'))}
    assert len(seen) == 18 and len(rows) == 36
    source = (DER / 'M3_SCIENCE_CLOSE_20261017/penta24/close24.py').read_text()
    fn = next(n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef) and n.name == 'arithmetic')
    ns = {'math': math}
    exec(compile(ast.get_source_segment(source, fn), '<original independent cell arithmetic>', 'exec'), ns)
    def field_aliases(obj):
        if isinstance(obj, list):
            return [field_aliases(x) for x in obj]
        if not isinstance(obj, dict):
            return obj
        return {('C' if k in ('C_new', 'C_hepta') else k): field_aliases(v) for k, v in obj.items()}
    for name in ('penta_high96_judge.json', 'G4_hepta_low36_cells.json'):
        checks += ns['arithmetic'](field_aliases(json.loads((tabledir / name).read_text())))
    acc = {'status': 'INDEPENDENT_RAW_BLOCK_SOURCE_TABLE_ACCEPTANCE_PASS',
        'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'new_runs': 18, 'windows': 36,
        'hold': [], 'checks': checks, 'per_key': proof, 'new_MD': False, 'scientific_sampling_PASS': False,
        'script_sha256': sha(__file__)}
    save(HERE / 'NEW18_INDEPENDENT_ACCEPTANCE.json', acc)
    for r in rows:
        r['acceptance_sha256'] = sha(HERE / 'NEW18_INDEPENDENT_ACCEPTANCE.json')
    return rows

def merge(rows):
    out = HERE / 'SEVEN_NODE_MERGED366'
    assert not out.exists(), 'Never overwrite old534 or new union'
    prior = json.loads((OLD / 'GLOBAL534_TEN_MODULE_LEDGER.json').read_text())
    old = old_rows()
    assert not {r['analysis_run_id'] for r in old} & {r['analysis_run_id'] for r in rows}
    rows = old + rows
    assert len(rows) == len({(r['analysis_run_id'], r['window']) for r in rows}) == 732
    raw = load('m21_original_union_audit', MERGER)
    checks = raw.audit_all_rows(rows)
    keys = {(raw.MODULE[r['cohort']], r['condition'], r['model'], r['sequence'], r['replicate']) for r in rows}
    baseline = {tuple(x) for x in prior['baseline186_identity_keys']}
    assert len(keys) == 366 and len(baseline) == 186 and not keys & baseline
    counts = collections.Counter(x[0] for x in keys | baseline)
    modules = [{'module': r['module'], 'authorized_runs': r['authorized_runs'],
        'scientific_total': counts[r['module']], 'scientific_remaining': r['authorized_runs']-counts[r['module']]}
        for r in prior['mutually_exclusive_modules']]
    assert sum(r['scientific_total'] for r in modules) == 552 and all(r['scientific_remaining'] == 0 for r in modules)
    physical = {r['analysis_run_id']: r['physical_source_identity'] for r in rows}
    assert len(physical) == len({r['xtc']['sha256'] for r in physical.values()}) == 366
    out.mkdir()
    save(out / 'run_windows366.json', rows)
    save(out / 'physical_identity366.json', physical)
    save(out / 'GLOBAL552_TEN_MODULE_LEDGER.json', {'status': 'CANDIDATE_LOCAL_SCIENTIFIC_COVERAGE_AND_PHYSICAL_IDENTITY_VERIFIED',
        'ROOT_acceptance_of_new18_pending': True, 'scientific_readout_accepted': 552, 'scientific_remaining': 0,
        'authorized_assembly': 552, 'original420_accepted': 420, 'high132_accepted': 132,
        'baseline186_sources': prior['baseline186_sources'], 'baseline186_identity_keys': prior['baseline186_identity_keys'],
        'mutually_exclusive_modules': modules, 'unique_physical_XTC366': True,
        'raw_six_block_window_arithmetic_checks': checks, 'new_MD': False, 'current_pointer_changed': False})
    save(out / 'INDEPENDENT_UNION_ACCEPTANCE.json', {'status': 'INDEPENDENT_UNION_SOURCE_WINDOW_ARITHMETIC_PASS',
        'runs': 366, 'windows': 732, 'new_M21_runs': 18, 'disjoint_old348_new18': True, 'checks': checks,
        'no_new_trajectory_read': True, 'new_MD': False, 'scientific_sampling_PASS': False, 'script_sha256': sha(__file__)})
    save(out / 'MANIFEST.json', {'status': 'CANDIDATE_SEVEN_NODE366_NO_CURRENT_POINTER_CHANGE',
        'n_run_ids': 366, 'n_run_windows': 732, 'run_ids': sorted(physical),
        'inputs': {str(OLD / 'MANIFEST.json'): sha(OLD / 'MANIFEST.json'),
                   str(HERE / 'NEW18_INDEPENDENT_ACCEPTANCE.json'): sha(HERE / 'NEW18_INDEPENDENT_ACCEPTANCE.json')},
        'outputs': {p.name: sha(p) for p in out.iterdir() if p.is_file()}, 'new_MD': False})

def main():
    frozen()
    parsed = {key: parser()(key) for key in SPECS}
    assert not any(x[4] for x in parsed.values()), 'Release hold; preserve streams, no silent acceptance'
    out = tables(parsed)
    rows = independent_new(parsed, out)
    merge(rows)
    save(HERE / 'SCIENCE18_FINAL_EXIT.json', {'status': 'COMPLETE_MODULE_TABLES_INDEPENDENT18_AND_CANDIDATE552_UNION_READY',
        'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'new_MD': False,
        'ROOT_acceptance_pending': True, 'scientific_sampling_PASS': False})

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--preflight', action='store_true')
    a = p.parse_args()
    if a.preflight:
        assert len(raw_prior('penta8h')) == 87 and len(raw_prior('hepta4')) == 27
        print('OLD_ACCEPTED_SOURCE_REUSE_PREFLIGHT_PASS_PENTA87_HEPTA27')
    else:
        main()
