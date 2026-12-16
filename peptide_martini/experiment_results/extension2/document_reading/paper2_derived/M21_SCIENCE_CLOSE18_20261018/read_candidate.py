#!/usr/bin/env python3
"""Last original 18 assembly sources: frozen math, two single-CPU arms.

prepare and capture do not open target XTC; dry/execute need separate ROOT GO.
"""
import argparse, ast, base64, datetime, hashlib, importlib.util, json, pathlib, subprocess, sys
sys.dont_write_bytecode = True
P = pathlib.Path
HERE = P(__file__).resolve().parent
DER = HERE.parent
DOC = DER.parent
HOST = '<node-host>'
BOOT = 'a06e9ac3-4885-45d1-82b9-122ba525d5dc'
ALIAS = 'Gromacs-m2.1'
PY = '<node>/envs/wp2-analysis-20260919-v1/bin/python'
SPECS = {'pentaG4A': ('penta8h', 'M2_PENTA8H_G4_HIGH_A', 1200, 9),
         'heptaG4A': ('hepta4', 'M2_HEPTA4_LOW_A', 600, 9)}

def sha(p):
    return hashlib.sha256(P(p).read_bytes()).hexdigest()

def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m

def save(path, obj):
    p = P(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    raw = obj if isinstance(obj, bytes) else (json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True) + '\n').encode()
    if p.exists():
        assert p.read_bytes() == raw, 'Do not overwrite previous evidence: ' + str(p)
        return
    with p.open('xb') as f:
        f.write(raw)

def definition(key):
    cohort, arm, n, count = SPECS[key]
    b = load('m21_frozen_' + key, DOC / 'second_paper_penta8h_readout_payload_20261004_final.py')
    b.check_pins()
    assert b.HOSTS['m2.1'] == HOST
    if cohort == 'penta8h':
        mapping = dict(b.ARM_NODE_DEFAULT)
        mapping[arm] = 'm2.1'
        b.set_arm_node(mapping)
        binds = b.bindings(arm)
        note, source, mf = b.NOTE, b.PKG, b.M2_SIDECAR
        digest, gates = b.DIGEST['M2'], 12
    else:
        source = DER / 'TETRA_EXTRA_HEPTA_EXEC/native_production_draft_v0_2/hepta4'
        mf = source / 'seed/hepta4_m2_low_seed_manifest.json'
        seed = json.loads(mf.read_text())
        rows = [r for r in seed['rows'] if r['arm'] == arm]
        note = DER / 'TETRA_EXTRA_HEPTA_EXEC/MAIN_READER_READ_BEFORE_FROZEN_20261007.md'
        digest, gates = seed['manifest_digest'], 11
        b.N = n
        b.DIGEST['M2'] = digest
        b.ARM_NODE[arm] = 'm2.1'
        b.ARM_INFO[arm] = {'model': 'M2'}
        binds = []
        for r in rows:
            seq, rep = r['sequence'], r['replicate']
            physical = r.get('physical_dir', f'cg_{seq}_martini21_path_s' + str(r['seeds']['insert_seed']))
            root = '<node>/second_paper_hepta4_m2_runs_low_v0_1'
            binds.append({'run': seq + '_' + rep, 'run_id': r['run_id'],
                'analysis_run_id': r.get('analysis_run_id', r['run_id']), 'sequence': seq,
                'replicate': rep, 'arm': arm, 'half': 'A', 'physical_dir': physical,
                'dir': root + '/' + arm + '/' + physical, 'seeds': r['seeds'],
                'site_counts': b.expected_site_counts(seq, 'M2')})
    assert len(binds) == count
    defs = b.definitions()
    defs.update(kind='Existing authorized M2.1 original assembly remaining18 locator only',
        reading='Frozen O/d/A/U only; primary and late 300-frame windows, six blocks; no new MD/graph/R/geometry algorithms')
    b.definitions = lambda: defs
    extra = {'DECLARATION_SHA': sha(note), 'SCOPE': 'M21_REMAINING18_' + arm}
    raw, dry = b.build(arm, binds, extra), b.build(arm, binds, extra, True)
    meta = {'cohort': cohort, 'arm': arm, 'N': n, 'model': 'M2', 'note': str(note),
        'note_sha256': sha(note), 'source_dir': str(source), 'seed_file': str(mf),
        'seed_sha256': sha(mf), 'seed_manifest_digest': digest,
        'scope_count': count, 'expected_TPR_gate_count': gates}
    return b, binds, raw, dry, meta

def outpath(key):
    return HERE / key

def prepare():
    globalpath = DER / 'M3_SCIENCE_CLOSE_20261017/SIX_NODE_MERGED348/GLOBAL534_TEN_MODULE_LEDGER.json'
    priorpath = globalpath.parent / 'MANIFEST.json'
    global534, prior = json.loads(globalpath.read_text()), json.loads(priorpath.read_text())
    assert global534['scientific_readout_accepted'] == 534 and global534['scientific_remaining'] == 18
    known = set(prior['run_ids'])
    identities = {tuple(v) for v in global534['baseline186_identity_keys']}
    all_rows = []
    for key in SPECS:
        b, binds, raw, dry, meta = definition(key)
        out = outpath(key)
        fs = lambda s: {x.name: ast.dump(x, include_attributes=False) for x in ast.parse(s).body if isinstance(x, ast.FunctionDef)}
        assert fs(raw) == fs(b.build('M2_PENTA8H_G1_HIGH_B', [], {}))
        assert raw.endswith(b.LOW['REMOTE_DECODE'] + b.LOW['REMOTE_MAIN'])
        assert dry.endswith(b.LOW['REMOTE_DRY'])
        for r in binds:
            assert r['analysis_run_id'] not in known
            module = 'penta_high' if meta['N'] == 1200 else 'G4_hepta_low'
            cond = 'high' if meta['N'] == 1200 else 'low'
            assert (module, cond, 'M2', r['sequence'], r['replicate']) not in identities
        save(out / 'program.py', raw.encode())
        save(out / 'dry.py', dry.encode())
        candidate = {'schema': 'second-paper-existing-run-actual-locator-v1', 'metadata': meta,
            'runs': binds, 'programs': {key: {'path': str(out / 'program.py'), 'sha256': sha(out / 'program.py'),
            'host': HOST, 'alias': ALIAS, 'n_runs': len(binds)}}, 'numerical_body_unchanged': True,
            'MD_authorized': False, 'science_READ_authorized_by_this_file': False}
        save(out / 'candidate.json', candidate)
        save(out / 'CODE_CHECK.json', {'status': 'PASS', 'all_original_function_AST_equal': True,
            'remote_main_decode_dry_byte_equal': True, 'n': len(binds), 'candidate_sha256': sha(out / 'candidate.json')})
        save(out / 'ROOT_READ_GO_UNSIGNED.json', {'status': 'REQUIRES_ROOT_SIGNATURE',
            'candidate_sha256': sha(out / 'candidate.json'), 'contract_sha256': meta['note_sha256'],
            'runs': [r['analysis_run_id'] for r in binds], 'MD_authorized': False,
            'maximum_executions': 1, 'automatic_scientific_reread': False,
            'resource_exception': 'at_most_two_nice19_single_CPU_readers_coexisting_with_healthy_AAC400_3MDx6OMP'})
        all_rows.extend(binds)
    assert len(all_rows) == len({r['analysis_run_id'] for r in all_rows}) == 18
    save(HERE / 'PLAN.json', {'status': 'PREPARED_NOT_READ_GO', 'node': 'm2.1', 'host': HOST, 'boot_id': BOOT,
        'new_science_runs': 18, 'existing_accepted_reused': 534, 'runs': all_rows,
        'no_intersection_with_scientific534': True, 'previous_ledger': str(globalpath),
        'previous_ledger_sha256': sha(globalpath), 'keys': list(SPECS), 'max_CPU1_readers': 2,
        'niceness': 19, 'BLAS_OMP_threads_per_reader': 1, 'MD_unchanged': True,
        'AAC_parent_PID_observed': 115867, 'no_new_MD': True, 'no_target_XTC_opened': True})
    print('PREPARED18_NO_TARGET_XTC_OPEN')

def capture(key):
    _, binds, _, _, meta = definition(key)
    out = outpath(key)
    src = (DER / 'XB3N_SCIENCE_CLOSE_20261017/collect_sources.py').read_text()
    code = next(ast.literal_eval(n.value) for n in ast.parse(src).body if isinstance(n, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == 'REMOTE' for t in n.targets))
    cp = subprocess.run(['ssh', '-T', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=12', ALIAS,
        'nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ' + PY + ' -B -'],
        input=code.replace('__BINDS__', repr(binds)).encode(), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    assert cp.returncode == 0, cp.stderr.decode()
    cap = json.loads(cp.stdout)
    assert cap['host'] == HOST and cap['boot_id'] == BOOT and cap['trajectory_content_read'] is False
    save(out / 'SOURCE_CAPTURE.json', cp.stdout)
    files = {}
    for name, item in cap['files'].items():
        dest = out / 'source_files' / name.removeprefix('<node>/')
        save(dest, base64.b64decode(item['raw']))
        assert sha(dest) == item['sha256']
        files[name] = dest
    facts = {r['dir']: r for r in cap['facts']}
    for r in binds:
        rc = json.loads(files[r['dir'] + '/run_receipt.json'].read_text())
        digest = hashlib.sha256(json.dumps({k:v for k,v in rc.items() if k != 'receipt_digest'},
            sort_keys=True, ensure_ascii=False, separators=(',', ':'), allow_nan=False).encode()).hexdigest()
        assert rc['receipt_digest'] == digest
        assert all(rc[k] == r[k] for k in ('arm', 'sequence', 'replicate', 'run_id', 'seeds'))
        assert rc['status'] == 'B3_RUN_TECHNICAL_PASS'
        assert rc['trajectory']['frames'] == 30001 and rc['trajectory']['last_ps'] == 600000
        assert rc['trajectory']['md_tpr_sha256'] == facts[r['dir']]['md_tpr_sha256_actual']
        assert rc['trajectory']['md_gro_sha256'] == facts[r['dir']]['md_gro_sha256_actual']
        assert sha(files[r['dir'] + '/PEP_A.itp']) == rc['packing']['peptide_itp_sha256']
    save(out / 'SOURCE_ACCEPTANCE.json', {'status': 'PASS', 'n': len(binds),
        'capture_sha256': sha(out / 'SOURCE_CAPTURE.json'), 'identity_and_native_technical_only': True,
        'effective_TPR_physics_acceptance_separate': True, 'target_XTC_opened': False, 'remote_files_written': False})
    print('SOURCE_IDENTITY_NATIVE_TERMINAL_PASS', key, len(binds))

def physics(key):
    src = (DER / 'XB1N_SCIENCE_CLOSE_20261017/source_check.py').read_text()
    function = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'physics')
    ns = dict(globals())
    exec(compile(ast.get_source_segment(src, function), '<unchanged effective TPR checker>', 'exec'), ns)
    ns['physics'](key)

def fresh_tpr(key):
    """Reuse original checker with RAM-only output; reads TPR, never XTC."""
    assert key == 'pentaG4A'
    _, binds, _, _, meta = definition(key)
    checker = P(meta['source_dir']) / 'bin/penta8h_tpr_check.py'
    src = (DER / 'XB1N_SCIENCE_CLOSE_20261017/source_check.py').read_text()
    tree = ast.parse(src)
    old = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'fresh_tpr')
    # Extract the literal base of the original two chained .replace calls.
    assignment = next(n for n in old.body if isinstance(n, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == 'code' for t in n.targets))
    literal = assignment.value
    while isinstance(literal, ast.Call):
        literal = literal.func.value
    remote = ast.literal_eval(literal)
    remote = remote.replace("['--pipeline','M3'", "['--pipeline','M2'")
    remote = remote.replace('__SHA__', sha(checker)).replace('__BINDS__', repr(binds))
    cp = subprocess.run(['ssh', '-T', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=12', ALIAS,
        'nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ' + PY + ' -B -'],
        input=remote.encode(), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    assert cp.returncode == 0, cp.stderr.decode()
    j = json.loads(cp.stdout)
    assert j['host'] == HOST and j['remote_files_written'] is False
    raw = base64.b64decode(j.pop('raw'))
    dest = outpath(key) / 'source_files/READ_ONLY_TPR_PENTA_G4_M2_A9.json'
    save(dest, raw)
    assert sha(dest) == j['sha256']
    save(outpath(key) / 'FRESH_TPR_TRANSPORT.json', j)
    physics(key)

def dry(key):
    """Prepared, not invoked by this source-only work; opens frame-0 header."""
    b, binds, _, _, _ = definition(key)
    out = outpath(key)
    cp = subprocess.run(['ssh', '-T', '-o', 'BatchMode=yes', ALIAS, b.REMOTE_PY],
        input=(out / 'dry.py').read_bytes(), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    save(out / 'dry.jsonl', cp.stdout)
    save(out / 'dry.stderr', cp.stderr)
    j = [json.loads(v) for v in cp.stdout.splitlines()]
    assert cp.returncode == 0 and j[-1]['event'] == 'DRY_CHECK_ALL_PASS' and j[-1]['n_runs'] == len(binds), j[-1]
    save(out / 'DRY_PASS.json', {'status': 'PASS', 'n': len(binds), 'sha256': sha(out / 'dry.jsonl')})

def execute(key):
    """Original once-claim read transport, only after exact ROOT approval."""
    b, binds, _, _, meta = definition(key)
    out = outpath(key)
    go = json.loads((out / 'ROOT_READ_GO.json').read_text())
    assert go['status'] == 'GO' and go['authorized_by'] == 'CODEX_ROOT'
    assert go['candidate_sha256'] == sha(out / 'candidate.json')
    assert go['contract_sha256'] == meta['note_sha256'] and go['MD_authorized'] is False
    assert set(go['runs']) == {r['analysis_run_id'] for r in binds}
    assert go['runner_sha256'] == sha(__file__)
    for name in ('SOURCE_ACCEPTANCE.json', 'SOURCE_PHYSICS_ACCEPTANCE.json', 'DRY_PASS.json'):
        assert json.loads((out / name).read_text())['status'] == 'PASS'
    for name in ('readout_' + key + '.jsonl', 'executed_' + key + '.claim', 'READ_COMPLETE.json'):
        assert not (out / name).exists(), 'Keep partial output; no automatic reread: ' + name
    b.execute(key, sha(out / 'candidate.json'), outdir=out)
    save(out / 'READ_COMPLETE.json', {'status': 'READ_COMPLETE_PENDING_INDEPENDENT_SCIENCE_ACCEPTANCE',
        'n': len(binds), 'new_MD': False})

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('action', choices=['prepare', 'capture', 'physics', 'fresh_tpr', 'dry', 'execute'])
    p.add_argument('keys', nargs='*', choices=list(SPECS))
    a = p.parse_args()
    if a.action == 'prepare':
        prepare()
    else:
        for key in a.keys:
            globals()[a.action](key)
