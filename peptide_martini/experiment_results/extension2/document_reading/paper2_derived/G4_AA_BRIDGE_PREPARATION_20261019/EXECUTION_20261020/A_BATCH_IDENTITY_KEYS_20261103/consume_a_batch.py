#!/usr/bin/env python3
"""Batch A original low-condition AA bridge: locally re-fetched integer keys -> identity events from the accepted kernel -> independent recomputation (run by run).

Processes only the runs under KEYS/ that passed checking. The kernel neighbor_events.py and the recomputer audit_m21.py are not changed by a single byte.
Reads no trajectories, connects to no remote host, starts no MD; existing results are not overwritten; no group comparison of incomplete units (see READING_NOTE.md).
Usage: python3 -B consume_a_batch.py (the script sets the numerical-library threads to 1).
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_name] = '1'
import datetime
import hashlib
import importlib.util
import json
import pathlib
import shutil
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
EXE = HERE.parent
DER = HERE.parents[2]
P = next(p for p in DER.parents if (p / 'peptide_martini').is_dir())
LOW = DER / 'PARATERA_CLUSTER_20261023/SIX_GPU_20261025/G4_LOW_NEIGHBOR_EVENTS_20261029'
KERNEL = DER / 'PARATERA_CLUSTER_20261023/SIX_GPU_20261025/G4_NEIGHBOR_EVENTS_20261028/neighbor_events.py'
AUDITOR = LOW / 'audit_m21.py'
AVAIL = LOW / 'SOURCE_AVAILABILITY.json'
NOTE = HERE / 'READING_NOTE.md'
SMALL = ('RUN_SUMMARY.json', 'ARRAY_CHECK.json', 'SOURCE_IDENTITY.json', 'BIN_CONTRACT.json', 'DISTRIBUTIONS.npz')


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def need(good, why):
    if not bool(good):
        raise ValueError(why)


def sha(p):
    with open(p, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def canonical_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode()).hexdigest()


def read(p):
    return json.loads(pathlib.Path(p).read_text())


def save_new(p, value):
    with open(p, 'x') as fh:
        json.dump(value, fh, ensure_ascii=False, indent=2, allow_nan=False)
        fh.write('\n')


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def prepare(receipt_path, avail):
    rc = read(receipt_path)
    node, rid, keys = rc['node'], rc['run'], receipt_path.parent
    need(rc['status'] == 'VERIFIED', 'fetch_not_verified:' + rid)
    row = next(r for r in avail['runs'] if r['run_id'] == rid)
    need(row['batch'] == 'A' and row['source_node'] == node and row['local_small_complete'], 'inventory_row:' + rid)
    index_path = keys / 'READ_RESULT.json'
    need(sha(index_path) == rc['READ_RESULT_sha256'], 'index_changed_after_fetch:' + rid)
    idx = read(index_path)
    small = EXE / 'COLLECTED' / node / 'runs' / rid / 'SCIENCE/SMALL_RESULTS'
    need(small.resolve() == (P / row['local_small_directory']).resolve(), 'small_directory:' + rid)
    collected = {f['relative_path']: f['sha256'] for f in read(EXE / 'COLLECTED' / node / 'COLLECTION_MANIFEST.json')['files']}
    for name in SMALL:
        s = sha(small / name)
        need(s == row['small_sha256'][name] and s == collected[f'runs/{rid}/SCIENCE/SMALL_RESULTS/{name}'], 'small_pin:' + name)
    identity = read(small / 'SOURCE_IDENTITY.json')
    need(idx['source_identity'] == identity and canonical_sha(identity) == row['source_identity_canonical_sha256'], 'source_identity:' + rid)
    need(identity['run_id'] == rid and identity['run_directory'] == row['remote_run_directory'], 'identity_run:' + rid)
    need(idx['transport_complete'] and idx['selected_frames'] == 29001
         and idx['first_selected_time_ps'] == 10000 and idx['last_selected_time_ps'] == 300000, 'index_extent:' + rid)
    times, total = [], 0
    for ch in idx['chunks']:
        p = keys / ch['path']
        need(p.parent == keys and sha(p) == ch['sha256'], 'chunk_sha:' + ch['path'])
        total += p.stat().st_size
        with np.load(p, allow_pickle=False) as z:
            t = z['time_ps']
            need(len(t) == ch['frames'] and t[0] == ch['first_time_ps'] and t[-1] == ch['last_time_ps'], 'chunk_times')
            need(z['M3_r0p60_residue_keys'].dtype.kind in 'iu' and z['M3_r0p60_residue_key_offsets'].dtype.kind in 'iu', 'key_dtype')
            times.extend(t.tolist())
    need(len(idx['chunks']) == 227 and np.array_equal(times, np.arange(10000, 300001, 10)), 'full_10ps_grid:' + rid)
    need(sha(KERNEL) == avail['kernel']['sha256'], 'accepted_kernel_changed')
    # give the byte-unchanged kernel a local source root: arrays point to the fetched keys, SMALL_RESULTS copied from the files received on 11-01.
    science = HERE / 'source' / rid / 'SCIENCE'
    science.mkdir(parents=True, exist_ok=True)
    link = science / 'arrays'
    if not link.exists():
        link.symlink_to(os.path.relpath(keys, science))
    need(link.resolve() == keys.resolve(), 'arrays_view:' + rid)
    (science / 'SMALL_RESULTS').mkdir(exist_ok=True)
    for name in SMALL:
        dest = science / 'SMALL_RESULTS' / name
        if not dest.exists():
            shutil.copy2(small / name, dest)
        need(sha(dest) == row['small_sha256'][name], 'small_copy:' + name)
    out = HERE / 'runs' / rid
    out.mkdir(parents=True, exist_ok=True)
    run_row = dict(run_id=rid, sequence=row['sequence'], aa_model=row['aa_model'], batch='A', packing_id=row['packing_id'],
                   condition='LOW', N=32, source_node=node, remote_run_directory=str(science.parent),
                   original_remote_directory=identity['run_directory'], arrays_subdir='SCIENCE/arrays',
                   small_sha256=row['small_sha256'], source_identity=idx['source_identity'])
    save_new(out / 'SOURCE_CONTRACT.json', dict(
        schema='G4_LOW_A_BATCH_LOCAL_IDENTITY_CONTRACT_v1', runs=[run_row], analysis=avail['analysis'],
        source_availability_sha256=sha(AVAIL),
        source_mapping='remote_run_directory is a local view: SCIENCE/arrays -> KEYS/<node>/<run> (fetched 2026-11-03, '
                       'FETCH_RECEIPT); SMALL_RESULTS copied from the 2026-11-01 collection; source_identity keeps original node paths'))
    lock = dict(UTC_before_new_result=now(), post_hoc=True, contract_sha256=sha(out / 'SOURCE_CONTRACT.json'),
                source_index_sha256={rid: rc['READ_RESULT_sha256']}, reading_note_sha256=sha(NOTE),
                kernel_sha256=sha(KERNEL), independent_auditor_sha256=sha(AUDITOR), adapter_sha256=sha(__file__),
                fetch_receipt_sha256=sha(receipt_path), mapping='M3', cutoff_nm=0.60, sample_interval_ps=100, lags_ps=[1000, 10000])
    save_new(out / 'INPUT_LOCK.json', lock)
    save_new(out / 'SOURCE_VERIFICATION.json', dict(
        UTC=now(), status='SOURCE_COMPLETE_VERIFIED', run_id=rid, node=node, chunks=227, frames=29001,
        index_sha256=rc['READ_RESULT_sha256'], compressed_chunk_bytes=total, chunk_SHA_all_pass=True,
        native_index_source_identity_exact=True, small_pins_inventory_1029_and_collection_1101=True,
        raw_trajectory_read=False, remote_mutation=False, new_MD=False))
    return run_row, lock


def replay(rid, auditmod):
    out = HERE / 'runs' / rid
    resultp, payloadp, lock = out / 'RUN_EVENTS.json', out / 'SAMPLED_EVENTS.npz', read(out / 'INPUT_LOCK.json')
    need(sha(AUDITOR) == lock['independent_auditor_sha256'] and sha(out / 'SOURCE_CONTRACT.json') == lock['contract_sha256'], 'replay_inputs')
    result = read(resultp)
    need(result['sampled_payload_sha256'] == sha(payloadp) and result['source_index_sha256'] == lock['source_index_sha256'][rid]
         and result['sample_count_regression_exact'], 'reported_run:' + rid)
    need(result['sampling_status'] == 'NOT_ASSESSED' and result['AA_CG_compatibility'] == 'UNKNOWN' and result['ROOT_acceptance'] is False
         and result['XTC_read'] is False and result['MD_started'] is False, 'science_state:' + rid)
    audit = auditmod.Audit()
    with np.load(payloadp, allow_pickle=False) as z:
        rows = auditmod.replay_payload(z, result, audit)
    save_new(out / 'INDEPENDENT_REPLAY.json', dict(
        UTC=now(), status='PASS' if not audit.errors else 'FAIL', run_id=rid, checks=sum(audit.checks.values()),
        checks_by_category=dict(audit.checks), errors=audit.errors, max_error=audit.max_error, rows=rows,
        RUN_EVENTS_sha256=sha(resultp), SAMPLED_EVENTS_sha256=sha(payloadp), INPUT_LOCK_sha256=sha(out / 'INPUT_LOCK.json'),
        independent_auditor_sha256=sha(AUDITOR), sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN', ROOT_acceptance=False))
    need(not audit.errors, 'independent_replay_failed:' + rid)
    return sum(audit.checks.values())


def main():
    avail = read(AVAIL)
    kernel = module('unchanged_events_for_A_batch', KERNEL)
    kernel.HERE = HERE
    auditmod = module('accepted_independent_identity_replay', AUDITOR)
    done = []
    for receipt in sorted(HERE.glob('KEYS/*/*/FETCH_RECEIPT.json')):
        rid = read(receipt)['run']
        out = HERE / 'runs' / rid
        if not (out / 'RUN_EVENTS.json').exists():
            need(not (out / 'INPUT_LOCK.json').exists(), 'partial_previous_attempt_check_manually:' + rid)
            run_row, lock = prepare(receipt, avail)
            kernel.one_run(run_row, lock)
        checks = replay(rid, auditmod) if not (out / 'INDEPENDENT_REPLAY.json').exists() else read(out / 'INDEPENDENT_REPLAY.json')['checks']
        done.append(dict(run_id=rid, node=read(receipt)['node'], replay_checks=checks))
    print(json.dumps(dict(UTC=now(), runs=done, ROOT_acceptance=False, new_MD=False), ensure_ascii=False, indent=1))


if __name__ == '__main__':
    main()
