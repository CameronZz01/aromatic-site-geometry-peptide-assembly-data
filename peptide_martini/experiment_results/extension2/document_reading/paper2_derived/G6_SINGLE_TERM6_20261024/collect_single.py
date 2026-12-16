#!/usr/bin/env python3
"""Finite G6 small-result collector; remote read-only, standard library only."""
import argparse
import base64
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
REMOTE_ROOT = '<node>/second_paper_G6_singleterm6_20261024'
REMOTE_PYTHON = '<node>/envs/wp2-analysis-20260919-v1/bin/python'
RUNS = tuple(f'WFD_r{r}_{a}' for r in (1, 2, 3) for a in ('H', 'HPRIME'))
SMALL = ('BASIC_SITE.json', 'RETENTION.json', 'GRAPH.json')
GLOBALS = ('STATUS.json', 'BUDGET.json', 'SHORT_PERFORMANCE.json')
PATHS = GLOBALS + tuple(f'runs/{rid}/{name}' for rid in RUNS for name in
    ('TECHNICAL_COMPLETE.json', 'SCIENCE/READ_COMPLETE.json',
     *(f'SCIENCE/SMALL_RESULTS/{n}' for n in SMALL)))


def utc():
    return datetime.now(timezone.utc).isoformat()


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def atomic(path, raw):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_bytes(raw)
    tmp.replace(path)


def json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False) + '\n').encode()


def candidate_identity():
    path = HERE / 'package' / 'candidate.json'
    raw = path.read_bytes()
    candidate = json.loads(raw)
    rows = candidate.get('runs', candidate.get('arms', []))
    if len(rows) != 6 or {r['run_id'] for r in rows} != set(RUNS):
        raise ValueError('candidate_not_exact_G6_6')
    for row in rows:
        sequence, replica, arm = row['run_id'].split('_')
        if row['sequence'] != sequence or row['arm'] != arm:
            raise ValueError('candidate_sequence_arm_mismatch')
    return digest(raw)


def fetch():
    # All names are fixed here. Never inspect trajectories, arrays, arbitrary globs, or other nodes.
    script = r'''
import base64, datetime, hashlib, json, pathlib
root=pathlib.Path(ROOT).resolve()
files={}
for relative in PATHS:
    p=root/relative
    if not p.exists():
        files[relative]={'present':False};continue
    if not p.resolve().is_relative_to(root) or not p.is_file():
        raise RuntimeError('outside_root_or_not_file:'+relative)
    if p.stat().st_size > 8*1024*1024:
        raise RuntimeError('small_file_too_large:'+relative)
    raw=p.read_bytes()
    files[relative]={'present':True,'sha256':hashlib.sha256(raw).hexdigest(),
        'bytes':len(raw),'data_b64':base64.b64encode(raw).decode()}
print(json.dumps({'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'remote_root':str(root),'remote_writes':False,'raw_trajectories_or_arrays_read':False,'files':files}))
'''.replace('ROOT', repr(REMOTE_ROOT)).replace('PATHS', repr(PATHS))
    result = subprocess.run(['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=12',
        '-o', 'ServerAliveInterval=10', '-o', 'ServerAliveCountMax=2', 'Gromacs-bj1',
        REMOTE_PYTHON + ' -'], input=script, text=True, capture_output=True, timeout=90)
    if result.returncode:
        raise RuntimeError('SSH read failed: ' + result.stderr[-1200:])
    return json.loads(result.stdout)


def decode_payload(payload):
    if set(payload['files']) != set(PATHS):
        raise ValueError('remote_file_scope_mismatch')
    decoded, records = {}, {}
    for relative, item in payload['files'].items():
        if not item['present']:
            continue
        raw = base64.b64decode(item['data_b64'], validate=True)
        if len(raw) != item['bytes'] or digest(raw) != item['sha256']:
            raise ValueError('transport_hash_mismatch:' + relative)
        decoded[relative] = raw
        records[relative] = json.loads(raw)
    return decoded, records


def validate_run(rid, records, raw):
    seq, replica, arm = rid.split('_')
    prefix = 'runs/' + rid + '/'
    techpath = prefix + 'TECHNICAL_COMPLETE.json'
    completepath = prefix + 'SCIENCE/READ_COMPLETE.json'
    tech, complete = records.get(techpath), records.get(completepath)
    row = dict(run_id=rid, sequence=seq, arm=arm, common_id=seq+'_'+replica,
               technical_complete=False, science_complete=False,
               scientific_admission=False, issues=[], windows=None)
    if tech is not None:
        row['technical_complete'] = (tech.get('status') == 'TECHNICAL_COMPLETE' and
            tech.get('run_id') == rid and tech.get('production_ns') == 350)
        if not row['technical_complete']:
            row['issues'].append('technical_receipt_identity_or_terminal')
    if complete is None:
        row['state'] = 'WAITING_READ_COMPLETE' if row['technical_complete'] else 'WAITING_TECHNICAL_COMPLETE'
        return row
    identity = complete.get('source_identity', {})
    if complete.get('status') != 'COMPLETE':
        row['issues'].append('reader_not_complete')
    if complete.get('selected_frames') != 350:
        row['issues'].append('reader_frame_count')
    if any(identity.get(k) != v for k, v in dict(run_id=rid, sequence=seq, arm=arm, N=600, expected_ns=350).items()):
        row['issues'].append('reader_source_identity')
    if not row['technical_complete']:
        row['issues'].append('missing_matching_technical_receipt')
    elif identity.get('files', {}).get('TECHNICAL_COMPLETE.json', {}).get('sha256') != digest(raw[techpath]):
        row['issues'].append('technical_source_hash')
    expected = {'SMALL_RESULTS/' + name for name in SMALL}
    outputs = complete.get('output_sha256', {})
    if set(outputs) != expected:
        row['issues'].append('reader_output_scope')
    for name in SMALL:
        rel = 'SMALL_RESULTS/' + name
        path = prefix + 'SCIENCE/' + rel
        if path not in raw:
            row['issues'].append('missing:' + rel)
        elif outputs.get(rel) != digest(raw[path]):
            row['issues'].append('small_hash:' + rel)
    components = complete.get('components', {})
    if any(components.get(k) != 'COMPLETE' for k in ('basic_sites', 'retention', 'graph')):
        row['issues'].append('reader_components_incomplete')
    if row['issues']:
        row['state'] = 'NOT_ACCEPTED_SNAPSHOT'
        return row
    basic = records[prefix+'SCIENCE/SMALL_RESULTS/BASIC_SITE.json']
    retention = records[prefix+'SCIENCE/SMALL_RESULTS/RETENTION.json']
    graph = records[prefix+'SCIENCE/SMALL_RESULTS/GRAPH.json']
    if basic.get('source_identity') != identity or graph.get('status') != 'COMPLETE':
        row['issues'].append('small_source_or_graph_status')
        row['state'] = 'NOT_ACCEPTED_SNAPSHOT'
        return row
    # Preserve run-level values as emitted. Do not derive ratios, paired effects, or scientific PASS.
    try:
        row['windows'] = {w: dict(basic=basic['base_layers'][w]['run_mean'],
            partner_counts=basic['partner_count_layers'][w]['run_mean'],
            graph=graph['windows'][w]['run_mean'], retention=retention[w])
            for w in ('primary', 'companion')}
    except KeyError as error:
        row['issues'].append('missing_window_field:' + str(error))
        row['state'] = 'NOT_ACCEPTED_SNAPSHOT'
        return row
    row.update(science_complete=True, state='SMALL_RESULTS_COLLECTED',
        sampling_status=complete.get('sampling_status', 'NOT_ASSESSED'),
        AA_CG_compatibility=complete.get('AA_CG_compatibility', 'UNKNOWN'),
        small_sha256=outputs)
    return row


def integrate(payload, output, expected_candidate_sha):
    raw, records = decode_payload(payload)
    status = records.get('STATUS.json', {})
    candidate_matches = status.get('candidate_sha256') == expected_candidate_sha
    runs = [validate_run(rid, records, raw) for rid in RUNS]
    for row in runs:
        if not candidate_matches:
            row['science_complete'] = False
            row['issues'].append('candidate_status_missing_or_mismatch')
    result = dict(schema='g6-small-collector-v1', UTC=utc(), remote_UTC=payload['UTC'],
        remote_root=REMOTE_ROOT, remote_writes=False, raw_trajectories_or_arrays_read=False,
        candidate_sha256=expected_candidate_sha, candidate_status_matches=candidate_matches,
        status=status, budget=records.get('BUDGET.json'), short_performance=records.get('SHORT_PERFORMANCE.json'),
        technical_complete=sum(r['technical_complete'] for r in runs),
        science_complete=sum(r['science_complete'] for r in runs), expected_runs=6,
        scientific_admission=False, runs=runs,
        source_sha256={p:digest(b) for p,b in raw.items()})
    for relative, data in raw.items():
        atomic(output/'remote'/relative, data)
    atomic(output/'RESULTS.json', json_bytes(result))
    text = ['# G6 H/HPRIME small-result collection', '', f"UTC: {result['UTC']}; remote snapshot {result['remote_UTC']}", '',
        f"Technically complete {result['technical_complete']}/6; read complete with small-file identities checked {result['science_complete']}/6.",
        'This only collects the raw readouts of the fixed 6 runs; it does not produce a sampling PASS, AA–CG compatibility or ROOT scientific acceptance.', '',
        '| Run | technically complete | science small files complete | status |', '|---|---|---|---|']
    text += [f"| {r['run_id']} | {r['technical_complete']} | {r['science_complete']} | {r['state']} {'; '.join(r['issues'])} |" for r in runs]
    text += ['', 'The raw primary/companion values of O, d, A, U, site counts, graph and R are in RESULTS.json; the paired interpretation will be integrated later by ROOT.',
             'On the remote side only STATUS/BUDGET/SHORT_PERFORMANCE, technical receipts, READ_COMPLETE and three SMALL_RESULTS JSON were read; no trajectories or arrays were read.', '']
    atomic(output/'LOCAL_STATUS.md', '\n'.join(text).encode())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--once', action='store_true')
    mode.add_argument('--loop', action='store_true')
    parser.add_argument('--interval', type=float, default=600)
    parser.add_argument('--out', type=Path, default=HERE/'COLLECTED')
    args = parser.parse_args()
    if args.interval <= 0:
        parser.error('interval must be positive')
    args.out.mkdir(parents=True, exist_ok=True)
    candidate_sha = candidate_identity()
    with (args.out/'.collector.lock').open('a+') as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        while True:
            try:
                result = integrate(fetch(), args.out, candidate_sha)
                print(json.dumps({k:result[k] for k in ('UTC','technical_complete','science_complete') }), flush=True)
                if result['science_complete'] == 6:
                    import integrate_four_arm
                    integrate_four_arm.build(args.out)
                    return
            except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
                message = dict(UTC=utc(), status='COLLECTION_ERROR', error=str(error),
                    remote_writes=False, previous_results_not_updated=True)
                atomic(args.out/'LAST_ERROR.json', json_bytes(message))
                print(json.dumps(message), flush=True)
                if not args.loop:
                    raise
            if not args.loop:
                return
            time.sleep(args.interval)


if __name__ == '__main__':
    main()
