#!/usr/bin/env python3
"""Run the raw reader on the 24 restrained runs."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True
RAW_READER = {'read_hetaa.py': '5311ce970a9f3deda0c8b61eec4db3142d5f5bf78c66fedcedcf572f8b35009d',
              'hetero_adapter.py': '9384e86e231adba69dadcb4edf231f8ed26eb47361ac5e5216da9677acd1468a',
              'SOURCE_LOCK.json': '9ac958181071001093d3b501e977752d8fdb67fe4f9794b4a44a2955e3a324ed'}
MD_FILES = ('md.tpr', 'md.cpt', 'md.gro', 'md.xtc', 'md.log')
NSTEPS = 300000000


class Refused(Exception):
    pass


def req(ok, why):
    if not ok:
        raise Refused(why)


def utc():
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def load(path, what):
    try:
        value = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        raise Refused(what + ' is missing or is not JSON') from None
    return value


def check_package(pkg):
    manifest = pkg / 'MANIFEST.sha256'
    req(manifest.is_file(), 'package/MANIFEST.sha256 is missing')
    n = 0
    for line in manifest.read_text().splitlines():
        if line.strip():
            digest, rel = line.split('  ', 1)
            req((pkg / rel).is_file() and sha(pkg / rel) == digest, 'package file differs from the manifest: ' + rel)
            n += 1
    req(n > 0, 'package manifest is empty')
    return sha(manifest)


def check_locks(locks, pkg, msha, reader):
    science, registration = locks / 'SCIENCE_LOCK.json', locks / 'READER_REGISTRATION.json'
    lock, reg = load(science, 'SCIENCE_LOCK.json'), load(registration, 'READER_REGISTRATION.json')
    req(lock.get('status') == 'FROZEN' and lock.get('package_manifest_sha256') == msha and isinstance(lock.get('design_sha256'), str),
        'SCIENCE_LOCK.json does not freeze a design for this package manifest')
    req(reg.get('status') == 'FINAL' and reg.get('science_lock_sha256') == sha(science) and reg.get('package_manifest_sha256') == msha
        and reg.get('contract_sha256') == sha(pkg / 'contract/RUNS.json') and reg.get('design_sha256') == lock['design_sha256'],
        'READER_REGISTRATION.json is not a final registration of this lock, package and contract')
    pins = reg.get('reader_sha256') or {}
    for name, pin in RAW_READER.items():
        req(pins.get(name) == pin, 'READER_REGISTRATION.json does not carry the registered raw reader: ' + name)
        req((reader / name).is_file() and sha(reader / name) == pin, 'raw reader file differs from the registered one: ' + name)
    frozen = load(reader / 'SOURCE_LOCK.json', 'SOURCE_LOCK.json').get('files') or {}
    req(bool(frozen), 'the reader source lock lists no file')
    for name, pin in frozen.items():
        path = (reader / name).resolve()
        req(str(path).startswith(str(reader.resolve())) and path.is_file() and sha(path) == pin.get('sha256'), 'frozen reader source differs: ' + name)
    return {'SCIENCE_LOCK.json': sha(science), 'READER_REGISTRATION.json': sha(registration), 'design_sha256': lock['design_sha256']}


def check_run(work, row, bound):
    rid = row['run_id']
    d = work / 'runs' / rid
    tech, status = load(d / 'TECHNICAL_COMPLETE.json', rid + '/TECHNICAL_COMPLETE.json'), load(d / 'STATUS.json', rid + '/STATUS.json')
    req(tech.get('run') == row and (tech.get('terminal') or {}).get('step') == NSTEPS and status.get('state') == 'MD_COMPLETE', 'run is not MD_COMPLETE for its queue row: ' + rid)
    req(not (d / 'FAILED.json').exists(), 'FAILED.json present: ' + rid)
    state = load(d / 'PRODUCTION_TPR_STATE.json', rid + '/PRODUCTION_TPR_STATE.json')
    req(state.get('status') == 'PASS' and (state.get('files') or {}).get('tpr') == (tech.get('files') or {}).get('md.tpr'), 'production TPR state check missing or of another TPR: ' + rid)
    seed = load(d / 'SEED_RECEIPT.json', rid + '/SEED_RECEIPT.json')
    parent = row['parent_run_id']
    req(seed.get('parent_run_id') == parent and (seed.get('files') or {}).get('npt.gro') == bound[parent]['npt.gro'], 'seed receipt is not of the bound parent: ' + rid)
    files = {}
    for name in MD_FILES:
        req((d / name).is_file(), 'production file missing: %s/%s' % (rid, name))
        files[name] = sha(d / name)
        req(files[name] == tech['files'].get(name), 'production file changed since completion: %s/%s' % (rid, name))
    req(sha(d / 'npt.gro') == bound[parent]['npt.gro'], 'label file npt.gro is not the bound parent file: ' + rid)
    return dict(production_files_sha256=files, md_tpr_sha256=files['md.tpr'], label_gro_sha256=bound[parent]['npt.gro'])


def read_one(a, pkg, work, out, row, proof, stop):
    rid = row['run_id']
    if stop.is_set():
        return dict(run_id=rid, status='NOT_STARTED_AFTER_A_FAILURE')
    target = out / rid
    target.mkdir()
    argv = [a.python, '-I', '-B', str(Path(a.reader) / 'read_hetaa.py'), '--run-dir', str(work / 'runs' / rid), '--run-id', rid,
            '--runs-json', str(pkg / 'contract/RUNS.json'), '--mode', 'full', '--out', str(target)]
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    started = utc()
    try:
        with (target / 'reader.stdout').open('wb') as o, (target / 'reader.stderr').open('wb') as e:
            rc = subprocess.run(argv, stdout=o, stderr=e, stdin=subprocess.DEVNULL, env=env, timeout=a.timeout_seconds).returncode
    except subprocess.TimeoutExpired:
        rc = 'TIMEOUT'
    result = dict(run_id=rid, returncode=rc, UTC_start=started, UTC_end=utc(), status='FAIL')
    receipt = target / 'READ_TECHNICAL.json'
    try:
        rec = json.loads(receipt.read_text())
        files = (rec.get('validate') or {}).get('files') or {}
        outs = rec.get('outputs_sha256') or {}
        good = (rc == 0 and rec.get('status') == 'PASS' and rec.get('mode') == 'full' and rec.get('run_id') == rid
                and (files.get('label_gro') or {}).get('sha256') == proof['label_gro_sha256']
                and [x.get('sha256') for x in files.get('xtc') or []] == [proof['production_files_sha256']['md.xtc']]
                and all((target / name).is_file() and sha(target / name) == digest for name, digest in outs.items()) and 'SCIENCE/SITE_FRAMES_100PS.npz' in outs)
        result.update(status='PASS' if good else 'FAIL', outputs_sha256=outs, receipt_sha256=sha(receipt))
    except (OSError, ValueError):
        pass
    if result['status'] != 'PASS':
        stop.set()
    return result


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', required=True, type=Path)
    ap.add_argument('--reader', required=True, type=Path)
    ap.add_argument('--locks', required=True, type=Path)
    ap.add_argument('--attempt', required=True)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--timeout-seconds', type=int, default=3600)
    ap.add_argument('--python', default=sys.executable)
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)
    if not (1 <= a.workers <= 4 and a.timeout_seconds > 0 and a.attempt.replace('_', '').replace('-', '').replace('.', '').isalnum()):
        ap.error('workers 1 to 4, a positive timeout and a plain attempt name are required')
    root = a.root.resolve()
    pkg, work = root / 'package', root / 'work'
    out = work / 'postread' / a.attempt
    try:
        msha = check_package(pkg)
        locks = check_locks(a.locks, pkg, msha, a.reader)
        queue = json.loads((pkg / 'aa/QUEUE.json').read_text())['runs']
        bound = json.loads((pkg / 'contract/PARENTS.json').read_text())['parents']
        req(len(queue) == 24, 'the package queue does not list 24 runs')
        proofs = {row['run_id']: check_run(work, row, bound) for row in queue}
        req(not out.exists(), 'the attempt folder exists; an attempt name is used once: ' + str(out))
    except Refused as r:
        print(json.dumps(dict(status='REFUSED', reason=str(r)), ensure_ascii=False))
        return 3
    if a.dry_run:
        print(json.dumps(dict(status='DRY_RUN_PASS', runs=len(queue), package_manifest_sha256=msha, nothing_created=True)))
        return 0
    out.mkdir(parents=True)
    head = dict(schema='ci-postread-v1', attempt=a.attempt, UTC_start=utc(), package_manifest_sha256=msha, locks=locks, raw_reader_sha256=RAW_READER,
                wrapper_sha256=sha(__file__), job_id=os.environ.get('SLURM_JOB_ID'), workers=a.workers, timeout_seconds=a.timeout_seconds,
                planned_runs=[row['run_id'] for row in queue], md_preflight=proofs, downstream_science_read=False, no_aggregation=True)
    (out / 'PREFLIGHT.json').write_text(json.dumps(head, indent=1) + '\n')
    stop = threading.Event()
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        results = list(pool.map(lambda row: read_one(a, pkg, work, out, row, proofs[row['run_id']], stop), queue))
    complete = all(r['status'] == 'PASS' for r in results)
    head.update(UTC_end=utc(), results=results, status='RAW_READ_COMPLETE' if complete else 'RAW_READ_INCOMPLETE')
    (out / ('POSTREAD_COMPLETE.json' if complete else 'POSTREAD_INCOMPLETE.json')).write_text(json.dumps(head, indent=1) + '\n')
    print(json.dumps(dict(status=head['status'], passed=sum(r['status'] == 'PASS' for r in results), runs=len(results))))
    return 0 if complete else 1


if __name__ == '__main__':
    sys.exit(main())
