#!/usr/bin/env python3
"""Independent immutable 291+24+33 union; no SSH/XTC/GO/current-pointer writes."""
import collections, datetime, hashlib, json, math, pathlib, sys
sys.dont_write_bytecode = True
P = pathlib.Path
HERE = P(__file__).resolve().parent
DER = HERE.parent
OLD = DER / 'BJ1_SCIENCE_CLOSE_20261017/FIVE_NODE_MERGED291'
P24 = HERE / 'penta24'
O33 = HERE / 'other33'
OUT = HERE / 'SIX_NODE_MERGED348'
Q = {'O': 'O_mean_covered_peptides', 'd_nm': 'distance_mean_nm',
     'A': 'residue_contact_degree_all_peptides', 'U': 'aromatic_partner_degree_all_peptides'}
MODULE = {'penta8h': 'penta_high', 'hepta4': 'G4_hepta_low', 'hepta6': 'G6_hepta_low',
          'tetra6': 'tetra_low', 'hepta4h': 'G4_hepta_high', 'hepta6h': 'G6_hepta_high',
          'tetra6h': 'tetra_high', 'wwk': 'WWK_tri_both'}

def sha(path): return hashlib.sha256(P(path).read_bytes()).hexdigest()
def read(path): return json.loads(P(path).read_text())
def save(path, obj):
    with P(path).open('xb') as f:
        f.write((json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True) + '\n').encode())

def check_manifest(folder, count, field):
    m = read(folder / 'MANIFEST.json')
    assert m.get('n_run_ids', m.get('n_runs')) == count
    assert len(m['run_ids']) == len(set(m['run_ids'])) == count
    assert all(sha(folder / name) == digest for name, digest in m[field].items())
    return m

def source_results(path):
    out, last = {}, None
    with P(path).open() as f:
        for line in f:
            e = json.loads(line)
            last = e
            if e['event'] == 'RUN_READOUT_COMPLETE':
                r = e['result']
                k = (r['arm'], r['run_id'])
                assert k not in out
                out[k] = r
    assert last and last['event'] == 'SSH_CLOSED' and last['returncode'] == 0
    return out

def new_rows(root, merged, count):
    a = read(merged / 'INDEPENDENT_ACCEPTANCE.json')
    assert a['status'] == 'INDEPENDENT_RAW_BLOCK_SOURCE_TABLE_ACCEPTANCE_PASS' and not a['hold']
    records = read(merged / ('run_windows' + str(count) + '.json'))
    rows = []
    for key, group in __import__('itertools').groupby(sorted(records, key=lambda r: r['key']), key=lambda r: r['key']):
        c = read(root / key / 'candidate.json')
        proof = a['per_key'][key]
        stream = root / key / ('readout_' + key + '.jsonl')
        assert sha(stream) == proof['stream_sha256'] and sha(root / key / 'candidate.json') == proof['candidate_sha256']
        raw = source_results(stream)
        for r in group:
            native = raw[r['arm'], r['production_run_id']]
            identity = {name: {k: v for k, v in native['source_identity'][name].items() if k in ('sha256', 'size', 'path')}
                        for name in ('xtc', 'tpr', 'gro', 'itp', 'receipt')}
            z = {k: r[k] for k in ('model', 'arm', 'sequence', 'replicate', 'window', 'N', 'O', 'A', 'U',
                                  'O_coverage_fraction', 'c_mM', 'final_QC', 'xtc_sha256')}
            cohort = c['metadata']['cohort']
            z.update(analysis_run_id=r['run_id'], native_run_id=r['production_run_id'], d_nm=r['d'], cohort=cohort,
                     scope='new_high132' if cohort in ('hepta4h', 'hepta6h', 'tetra6h') else 'original420',
                     condition='high' if r['N'] == 1200 else 'low',
                     acceptance_sha256=sha(merged / 'INDEPENDENT_ACCEPTANCE.json'),
                     candidate_sha256=proof['candidate_sha256'], stream_sha256=proof['stream_sha256'],
                     physical_source_identity=identity, accepted_stream_path=str(stream))
            rows.append(z)
    assert len(rows) == 2 * count
    return rows

def audit_all_rows(rows):
    """Recompute all 696 window means from native six-block records, not merged summaries."""
    streams = collections.defaultdict(list)
    for r in rows: streams[r['accepted_stream_path']].append(r)
    checks = 0
    for path, group in streams.items():
        digests = {r['stream_sha256'] for r in group}
        assert len(digests) == 1 and sha(path) == next(iter(digests))
        native = source_results(path)
        for r in group:
            x = native[r['arm'], r['native_run_id']]
            assert (x['sequence'], x['replicate']) == (r['sequence'], r['replicate'])
            assert x['n_molecules_actual_gro'] == x['n_molecules_actual_receipt'] == r['N']
            assert x['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']
            if 'final_QC' in r: assert r['final_QC']
            for name in ('xtc', 'tpr', 'gro', 'itp', 'receipt'):
                assert x['source_identity'][name]['sha256'] == r['physical_source_identity'][name]['sha256']
                checks += 1
            if 'xtc_sha256' in r: assert r['xtc_sha256'] == x['source_identity']['xtc']['sha256']
            w = x['layers'][r['window']]
            first = .5 if r['window'] == 'main' else 300.5
            assert w['start_ns'] == first and w['end_ns'] == first + 299
            m, bs = w['run_mean'], w['blocks']
            assert m['n_frames'] == 300 and len(bs) == 6
            for i, b in enumerate(bs):
                assert b['n_frames'] == 50 and b['block_index'] == i and b['start_ns'] == first + 50 * i and b['end_ns'] == first + 50 * i + 49
                checks += 1
            for q, field in Q.items():
                wk = 'O_frames_with_coverage' if q == 'O' else 'n_frames'
                den = sum(b[wk] for b in bs)
                v = math.fsum(b[field] * b[wk] for b in bs if b[wk]) / den if den else None
                assert (v is None and m[field] is None and r[q] is None) or (
                    v is not None and math.isclose(v, m[field], abs_tol=1e-10, rel_tol=0)
                    and math.isclose(v, r[q], abs_tol=1e-10, rel_tol=0))
                checks += 2
            assert math.isclose(r['c_mM'], m['concentration_frame_mean_mM'], abs_tol=1e-10, rel_tol=0)
            assert math.isclose(r['O_coverage_fraction'], m['O_coverage_fraction'], abs_tol=1e-12, rel_tol=0)
            checks += 5
    return checks

def main():
    assert not OUT.exists(), 'Existing union must not be overwritten'
    oldm = check_manifest(OLD, 291, 'outputs')
    p24m = check_manifest(P24 / 'MERGED24', 24, 'outputs')
    o33m = check_manifest(O33 / 'MERGED33', 33, 'outputs')
    parts = [set(m['run_ids']) for m in (oldm, p24m, o33m)]
    assert all(not a & b for i, a in enumerate(parts) for b in parts[i + 1:])
    prior = read(OLD / 'GLOBAL477_TEN_MODULE_LEDGER.json')
    rows = read(OLD / 'run_windows291.json') + new_rows(P24, P24 / 'MERGED24', 24) + new_rows(O33, O33 / 'MERGED33', 33)
    assert len(rows) == len({(r['analysis_run_id'], r['window']) for r in rows}) == 696
    by_id = collections.defaultdict(list)
    for r in rows: by_id[r['analysis_run_id']].append(r)
    assert len(by_id) == 348 and set(by_id) == set.union(*parts)
    physical = {}
    for rid, rr in by_id.items():
        assert len(rr) == 2 and {r['window'] for r in rr} == {'main', 'late'}
        assert rr[0]['physical_source_identity'] == rr[1]['physical_source_identity']
        physical[rid] = rr[0]['physical_source_identity']
    assert len({x['xtc']['sha256'] for x in physical.values()}) == 348
    checks = audit_all_rows(rows)
    keys = {(MODULE[r['cohort']], r['condition'], r['model'], r['sequence'], r['replicate']) for r in rows}
    baseline = {tuple(x) for x in prior['baseline186_identity_keys']}
    assert len(keys) == 348 and len(baseline) == 186 and not keys & baseline
    count = collections.Counter(x[0] for x in keys | baseline)
    modules = [{'module': r['module'], 'authorized_runs': r['authorized_runs'],
                'scientific_total': count[r['module']],
                'scientific_remaining': r['authorized_runs'] - count[r['module']]}
               for r in prior['mutually_exclusive_modules']]
    assert sum(r['scientific_total'] for r in modules) == 534
    assert sum(r['scientific_remaining'] for r in modules) == 18
    high = sum(count[k] for k in ('G4_hepta_high', 'G6_hepta_high', 'tetra_high'))
    assert high == 132
    assert [(r['module'], r['scientific_remaining']) for r in modules if r['scientific_remaining']] == [('penta_high', 9), ('G4_hepta_low', 9)]
    OUT.mkdir()
    save(OUT / 'run_windows348.json', rows)
    save(OUT / 'physical_identity348.json', physical)
    save(OUT / 'GLOBAL534_TEN_MODULE_LEDGER.json', {
         'status': 'CANDIDATE_LOCAL_SCIENTIFIC_COVERAGE_AND_PHYSICAL_IDENTITY_VERIFIED',
         'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'authorized_assembly': 552,
         'scientific_readout_accepted': 534, 'scientific_remaining': 18, 'original420_accepted': 402,
         'high132_accepted': 132, 'baseline186_sources': prior['baseline186_sources'],
         'baseline186_identity_keys': prior['baseline186_identity_keys'], 'mutually_exclusive_modules': modules,
         'unique_physical_XTC348': True, 'raw_six_block_window_arithmetic_checks': checks,
         'new_MD': False, 'new_trajectory_read': False, 'SSH': False, 'current_pointer_changed': False})
    save(OUT / 'INDEPENDENT_UNION_ACCEPTANCE.json', {
         'status': 'INDEPENDENT_UNION_SOURCE_WINDOW_ARITHMETIC_PASS', 'runs': 348, 'windows': 696,
         'new_m3_runs': 57, 'disjoint_old291_new24_new33': True, 'checks': checks,
         'no_new_trajectory_read': True, 'new_MD': False, 'science_sampling_PASS': False,
         'script_sha256': sha(__file__)})
    save(OUT / 'MANIFEST.json', {'status': 'CANDIDATE_SIX_NODE348_NO_CURRENT_POINTER_CHANGE',
         'n_run_ids': 348, 'n_run_windows': 696, 'run_ids': sorted(by_id),
         'inputs': {str(f / 'MANIFEST.json'): sha(f / 'MANIFEST.json') for f in (OLD, P24 / 'MERGED24', O33 / 'MERGED33')},
         'outputs': {p.name: sha(p) for p in OUT.iterdir() if p.is_file()}, 'new_MD': False})
    print('MERGED348_GLOBAL534_REMAIN18', checks)

if __name__ == '__main__': main()
