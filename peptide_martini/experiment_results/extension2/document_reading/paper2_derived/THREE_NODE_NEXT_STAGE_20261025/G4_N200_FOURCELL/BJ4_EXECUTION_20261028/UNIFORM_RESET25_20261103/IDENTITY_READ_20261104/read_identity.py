#!/usr/bin/env python3
"""G4 N200 uniform reset25, 36 runs: identity-layer read (definitions in READING_NOTE.md, fixed before computation).

- Per run: check the binding chain (ROOT d9e0c523 -> science receipt -> identity files -> science source), then call the accepted independent auditor
  audit_replay.audit_one for a full replay (bytes unchanged, production core not imported);
- KWW four cells, WKW homogeneous: five_responses / statistics of the original WFD integration core (bytes unchanged, functions only called), event quantities and 4x4 transitions;
- WFD side by side: event quantities taken from the signed-off B12 candidate (and checked by recomputation with the same formula); 4x4 transitions additionally computed with the same formula from the signed-off RUN_EVENTS.
Reads only small local files; no trajectories read, no MD run. Usage: python3 -B read_identity.py
"""
import csv
import datetime
import hashlib
import importlib.util
import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
U = HERE.parent
EXE = U.parent
G4 = EXE.parent
TN = G4.parent
D = TN.parent
QUEUE = G4 / 'package/QUEUE.json'
G4CORE = EXE / 'integrate_n200.py'
WFDCORE = TN / 'WFD_N200_FOURCELL/BJ5_EXECUTION_20261029/integrate_n200.py'
AUDITOR = G4 / 'PARTNER_IDENTITY_20261029/audit_replay.py'
CONSUMER = G4 / 'PARTNER_IDENTITY_20261029/target_identity.py'
CONSUMER_NOTE = G4 / 'PARTNER_IDENTITY_20261029/READING_NOTE.md'
STATIC_ROOT = U / 'READ_20261104/ROOT_ACCEPTANCE.json'
B12 = D / 'BJ5_ORIGINAL_AAF4_20261029/WFD_EXECUTION_20261101/NUMERICAL_RECHECK_20261101/ATOMCOUNT_RECOVERY_20261101/SCIENCE_B12_20261103'
WFD_QUEUE = TN / 'WFD_N200_FOURCELL/package/QUEUE.json'
WFD_NEW, WFD_OLD = B12.parent / 'COLLECTED/wfd24/remote/work', B12.parents[1] / 'SEGMENTED_COLLECTED/wfd24/remote/work'
PIN = dict(G4CORE='292aa60e4313bdf415a49f7b01ea2ff91d5ef93d8d122826be756a9f427a6e7c',
           WFDCORE='67af167ca9d1919376d18a3b5bdc789d1145e8455a512322a1adb6db948efaaa',
           AUDITOR='4a861d19e4347d2b56b61d40c729a1cfde5372c65ad1c72e1567d82af0c84c17',
           CONSUMER='c08b1b4114226fd9a38e270395e050a9d0db54fa878f5d71e959239a7cb521af',
           CONSUMER_NOTE='30b5e987470e3a9987bc9ed7623a3e813c9194f2e024080917c90ac0d76951c6',
           STATIC_ROOT='d9e0c523c10ebe00297129c2d53a4e04273cf6570df42ad65facb01eb7a60d1d',
           B12_ROOT='142d7a9d487eaf5fa4a7bf08ab01bdf7ffe45ebc149ac4fdfb4d12ff81311a69')
PROTOCOL = 'double_steep_reset25_emstep1e-4_total30000_v1'
STATES = ('none', 'site1_only', 'shared', 'site2_only')
CELLS = ('A/A', 'OFF/A', 'A/OFF', 'OFF/OFF')
PAIRS = {'tau1000ps': 299, 'tau10000ps': 290}
QUEUE_KEYS = ('run_id', 'N', 'sequence', 'common_id', 'batch', 'replicate', 'target_state', 'partner_state', 'target_id_0based', 'seeds', 'production_ns')
checks = 0


def sha(p):
    with open(p, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def need(ok, why):
    global checks
    checks += 1
    if not bool(ok):
        raise AssertionError(why)


def read(p):
    return json.loads(pathlib.Path(p).read_text())


def mod(name, p):
    s = importlib.util.spec_from_file_location(name, p)
    v = importlib.util.module_from_spec(s)
    sys.modules[name] = v
    s.loader.exec_module(v)
    return v


def rel(p):
    return pathlib.Path(p).resolve().relative_to(D.resolve()).as_posix()


for key, path in (('G4CORE', G4CORE), ('WFDCORE', WFDCORE), ('AUDITOR', AUDITOR), ('CONSUMER', CONSUMER),
                  ('CONSUMER_NOTE', CONSUMER_NOTE), ('STATIC_ROOT', STATIC_ROOT), ('B12_ROOT', B12 / 'ROOT_ACCEPTANCE.json')):
    need(sha(path) == PIN[key], 'pinned_input_changed:' + key)
g4 = mod('original_g4_n200_integrator', G4CORE)
wfd = mod('original_wfd_n200_integrator_functions', WFDCORE)
auditor = mod('accepted_independent_identity_auditor', AUDITOR)
EF, LAGS, ROLES, WINDOWS, KINDS = wfd.EVENT_FIELDS, wfd.EVENT_LAGS, wfd.EVENT_ROLES, wfd.WINDOWS, wfd.KINDS


def readouts(ev):
    """Readouts of one run: event quantities (equal-time-pair means and coverage) + union 4x4 counts per time pair and their row and column sums."""
    vals, cov = {}, {}
    for lag in LAGS:
        for win in WINDOWS:
            for role in ROLES:
                ent = ev['window_lag_reports'][lag][role][win]
                need(ent['time_pairs'] == PAIRS[lag] and ent['missing_expected_new_endpoints'] == 0, 'pair_grid')
                for m in EF:
                    it = ent['metrics'][m]
                    k = f'{win}/{lag}/{role}/{m}'
                    vals[k], cov[k] = it['equal_time_pair_mean'], [it['defined_time_pairs'], it['all_time_pairs']]
                    need(it['all_time_pairs'] == it['all_target_pairs'] == PAIRS[lag] and it['defined_target_pairs'] == it['defined_time_pairs'], 'coverage')
                    need((vals[k] is None) == (it['defined_time_pairs'] == 0), 'null_coverage')
                    if m not in ('R', 'LENS', 'J'):
                        need(it['defined_time_pairs'] == PAIRS[lag], 'count_metric_always_defined')
            ent = ev['window_lag_reports'][lag]['union'][win]
            c = np.asarray(ent['state_transition_counts'], dtype=np.int64)
            p = np.asarray(ent['state_transition_counts_per_target_time_pair'], dtype=float)
            need(c.shape == p.shape == (4, 4) and int(c.sum()) == 199 * PAIRS[lag] and np.allclose(p, c / PAIRS[lag], rtol=0, atol=1e-15), 'transition_report')
            for i in range(4):
                vals[f'{win}/{lag}/transition/start:{STATES[i]}'] = float(p[i].sum())
                vals[f'{win}/{lag}/transition/end:{STATES[i]}'] = float(p[:, i].sum())
                for j in range(4):
                    vals[f'{win}/{lag}/transition/{STATES[i]}->{STATES[j]}'] = float(p[i, j])
    return vals, cov


def load_uniform(rows):
    acc = read(STATIC_ROOT)
    need(acc['status'] == 'ROOT_ACCEPTED_G4_N200_UNIFORM_RESET25_36_RUNS_AND_READ' and len(acc['runs']) == 36, 'static_root')
    out = {}
    for row in rows:
        rid = row['run_id']
        node = acc['runs'][rid]['node']
        work = U / 'COLLECTED' / node / 'work'
        run, sci, ide = work / 'runs' / rid, work / 'science' / rid, work / 'identity' / rid
        need(sha(run / 'SCIENTIFIC_RECEIPT.json') == acc['runs'][rid]['sha256']['SCIENTIFIC_RECEIPT.json'], 'receipt_root_pin:' + rid)
        rc = read(run / 'SCIENTIFIC_RECEIPT.json')
        need(rc['identity_command']['returncode'] == 0 and rc['actual_preparation_protocol'] == PROTOCOL, 'identity_command:' + rid)
        for name in ('RUN_EVENTS.json', 'TARGET_EVENTS.npz'):
            need(sha(ide / name) == rc['identity_outputs'][name], 'identity_output_pin:' + rid + ':' + name)
        ev = read(ide / 'RUN_EVENTS.json')
        need(ev['status'] == 'COMPUTED_CANDIDATE_NOT_ROOT_ACCEPTED' and ev['checked_frames'] == 600 and ev['lags_ps'] == [1000, 10000]
             and ev['event_fields'] == list(EF) and ev['state_order'] == list(STATES) and ev['potential_partners'] == 199, 'event_schema:' + rid)
        need(all(ev['run_identity'][k] == row[k] for k in QUEUE_KEYS), 'queue_identity:' + rid)
        need(ev['run_identity']['preparation_protocol'] == ev['run_identity']['actual_preparation_protocol'] == PROTOCOL, 'protocol:' + rid)
        need(ev['consumer_sha256'] == PIN['CONSUMER'] and ev['reading_note_sha256'] == PIN['CONSUMER_NOTE'], 'consumer:' + rid)
        need(ev['target_events_sha256'] == sha(ide / 'TARGET_EVENTS.npz') and ev['static_counts_exact'] is True and ev['static_O_max_error'] == 0.0, 'payload:' + rid)
        for name in ('RUN_SUMMARY.json', 'COMPLETE.json', 'TARGET_FRAMES.npz'):
            need(ev['source_files_sha256'][name] == sha(sci / name) == rc['outputs'][name], 'source_pin:' + rid + ':' + name)
        replay = auditor.audit_one(sci, ide)
        need(replay['status'] == 'PASS' and replay['frames_checked'] == 600 and replay['endpoint_pairs_checked'] == 1189, 'independent_replay:' + rid)
        vals, cov = readouts(ev)
        out[rid] = dict(row=row, node=node, vals=vals, cov=cov, replay=replay,
                        sha256={'SCIENTIFIC_RECEIPT.json': acc['runs'][rid]['sha256']['SCIENTIFIC_RECEIPT.json'],
                                'RUN_EVENTS.json': sha(ide / 'RUN_EVENTS.json'), 'TARGET_EVENTS.npz': ev['target_events_sha256'],
                                'TARGET_FRAMES.npz': ev['source_files_sha256']['TARGET_FRAMES.npz']},
                        paths={'science': rel(sci), 'identity': rel(ide)})
    return out


def load_wfd():
    acc = read(B12 / 'ROOT_ACCEPTANCE.json')
    cand_path = B12 / 'B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json'
    need(sha(cand_path) == acc['files_sha256']['B12_ALL24_COMPLETE_SCIENTIFIC_CANDIDATE.json'], 'b12_candidate_signed')
    cand = read(cand_path)
    rows = wfd.queue_rows(WFD_QUEUE)
    out = {}
    for row in rows:
        work = WFD_OLD if row['common_id'] == 'WFD_A1' else WFD_NEW
        p = work / 'science' / row['run_id'] / 'IDENTITY/RUN_EVENTS.json'
        need(cand['source_SHA256'][rel(p)] == sha(p), 'wfd_events_pinned:' + row['run_id'])
        ev, status = wfd.load_events(work / 'science', row)
        need(ev is not None, 'wfd_original_loader:' + row['run_id'] + ':' + json.dumps(status))
        vals, cov = readouts(ev)
        out[row['run_id']] = dict(row=row, vals=vals, cov=cov, sha256={'RUN_EVENTS.json': sha(p)}, path=rel(p))
    return rows, out, cand


def fourcell(rows, runs, label):
    keys = sorted(next(iter(runs.values()))['vals'])
    groups = {}
    for batch in ('A', 'B', 'ALL6'):
        sel = [r for r in rows if batch == 'ALL6' or r['batch'] == batch]
        commons = sorted({r['common_id'] for r in sel})
        need(len(commons) == (6 if batch == 'ALL6' else 3), 'box_count')
        boxes = []
        for common in commons:
            corner = {r['target_state'] + '/' + r['partner_state']: r['run_id'] for r in sel if r['common_id'] == common}
            need(sorted(corner) == sorted(CELLS), 'four_corners:' + common)
            boxes.append(dict(common_id=common, member_run_ids=corner,
                              responses={k: wfd.five_responses({c: runs[corner[c]]['vals'][k] for c in CELLS}) for k in keys}))
        groups[f'{label}_{batch}'] = dict(common_ids=commons, paired_common_box_responses=boxes,
                                          summary={k: {kind: wfd.statistics([b['responses'][k][kind] for b in boxes]) for kind in KINDS} for k in keys})
    return groups


def homogeneous(rows, runs, label):
    keys = sorted(next(iter(runs.values()))['vals'])
    groups = {}
    for batch in ('A', 'B', 'ALL6'):
        sel = [r for r in rows if batch == 'ALL6' or r['batch'] == batch]
        commons = sorted({r['common_id'] for r in sel})
        boxes = []
        for common in commons:
            corner = {r['target_state'] + '/' + r['partner_state']: r['run_id'] for r in sel if r['common_id'] == common}
            need(sorted(corner) == ['A/A', 'OFF/OFF'], 'two_corners:' + common)
            boxes.append(dict(common_id=common, member_run_ids=corner,
                              homogeneous_OFF_minus_A={k: wfd.subtract(runs[corner['OFF/OFF']]['vals'][k], runs[corner['A/A']]['vals'][k]) for k in keys}))
        groups[f'{label}_{batch}'] = dict(common_ids=commons, boxes=boxes,
                                          summary={k: wfd.statistics([b['homogeneous_OFF_minus_A'][k] for b in boxes]) for k in keys})
    return groups


def wfd_signed_events(cand, recomputed):
    """Paired responses of the event quantities of the signed-off B12, arranged by this script's readout keys; also checked item by item to equal the recomputation with the same formula."""
    out = {}
    for batch in ('A', 'B', 'ALL6'):
        g = cand['identity_event_integration']['groups']['WFD_' + batch]
        need(g['status'] == 'COMPLETE_PAIRED_EVENT_INTEGRATION_NOT_ROOT_ACCEPTED', 'wfd_group_complete:' + batch)
        mine = recomputed['WFD_' + batch]
        summary, boxes = {}, {}
        for comp, data in g['comparisons'].items():
            win, lag, role = comp.split('/')
            for pair in data['paired_common_box_responses']:
                rb = next(b for b in mine['paired_common_box_responses'] if b['common_id'] == pair['common_id'])
                for kind in KINDS:
                    for m in EF:
                        a, b = pair['responses'][kind][m], rb['responses'][f'{win}/{lag}/{role}/{m}'][kind]
                        need((a is None and b is None) or abs(a - b) <= 1e-12, 'wfd_signed_equals_recomputed_box')
                        boxes.setdefault(pair['common_id'], {}).setdefault(f'{win}/{lag}/{role}/{m}', {})[kind] = a
            for kind, metrics in data['paired_response_summary'].items():
                for m, st in metrics.items():
                    k = f'{win}/{lag}/{role}/{m}'
                    mm = mine['summary'][k][kind]['mean']
                    need((st['mean'] is None and mm is None) or abs(st['mean'] - mm) <= 1e-12, 'wfd_signed_equals_recomputed_mean')
                    summary.setdefault(k, {})[kind] = st
        out['WFD_' + batch] = dict(source='B12 signed candidate (ROOT 142d7a9d), unchanged values', summary=summary, boxes=boxes)
    return out


def tsv(path, head, rows):
    with open(path, 'x', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(head)
        w.writerows(rows)


def main():
    rows = g4.queue_rows(QUEUE)
    need(sha(QUEUE) == read(U / 'READ_20261104/RESULTS.json')['queue_sha256'], 'queue_same_as_static_read')
    runs = load_uniform(rows)
    kww = [r for r in rows if r['sequence'] == 'KWW']
    wkw = [r for r in rows if r['sequence'] == 'WKW']
    kww_groups = fourcell(kww, {r['run_id']: runs[r['run_id']] for r in kww}, 'KWW')
    wkw_groups = homogeneous(wkw, {r['run_id']: runs[r['run_id']] for r in wkw}, 'WKW')
    wfd_rows, wfd_runs, cand = load_wfd()
    wfd_all = fourcell(wfd_rows, wfd_runs, 'WFD')
    wfd_events = wfd_signed_events(cand, wfd_all)
    wfd_transitions = {g: dict(common_ids=v['common_ids'],
                               summary={k: s for k, s in v['summary'].items() if '/transition/' in k},
                               boxes={b['common_id']: {k: r for k, r in b['responses'].items() if '/transition/' in k} for b in v['paired_common_box_responses']})
                       for g, v in wfd_all.items()}
    member = []
    for rid, r in sorted(runs.items()) + sorted(wfd_runs.items()):
        row = r['row']
        for k, v in sorted(r['vals'].items()):
            cv = r['cov'].get(k, [None, None])
            member.append([rid, row['sequence'], row['common_id'], row['batch'], row['target_state'], row['partner_state'], k, v, cv[0], cv[1]])
    tsv(HERE / 'MEMBER_READOUTS.tsv', ['run_id', 'sequence', 'common_id', 'batch', 'target_state', 'partner_state', 'readout', 'value', 'defined_time_pairs', 'all_time_pairs'], member)
    paired = [[g, b['common_id'], k, kind, v] for g, grp in sorted(kww_groups.items()) if g != 'KWW_ALL6' for b in grp['paired_common_box_responses']
              for k, kinds in sorted(b['responses'].items()) for kind, v in kinds.items()]
    paired += [[g, b['common_id'], k, 'homogeneous_OFF_minus_A', v] for g, grp in sorted(wkw_groups.items()) if g != 'WKW_ALL6' for b in grp['boxes']
               for k, v in sorted(b['homogeneous_OFF_minus_A'].items())]
    tsv(HERE / 'PAIRED_BOX_RESPONSES.tsv', ['group', 'common_id', 'readout', 'response', 'value'], paired)
    summ = [[g, k, kind, st['n_expected'], st['n_defined'], st['mean'], json.dumps(st['range']), json.dumps(st['values'])]
            for g, grp in sorted(kww_groups.items()) for k, kinds in sorted(grp['summary'].items()) for kind, st in kinds.items()]
    summ += [[g, k, 'homogeneous_OFF_minus_A', st['n_expected'], st['n_defined'], st['mean'], json.dumps(st['range']), json.dumps(st['values'])]
             for g, grp in sorted(wkw_groups.items()) for k, st in sorted(grp['summary'].items())]
    summ += [[g, k, kind, st['n_expected'], st['n_defined'], st['mean'], json.dumps(st['range']), json.dumps(st['values'])]
             for g, grp in sorted(wfd_transitions.items()) for k, kinds in sorted(grp['summary'].items()) for kind, st in kinds.items()]
    tsv(HERE / 'SUMMARY.tsv', ['group', 'readout', 'response', 'n_expected_boxes', 'n_defined_boxes', 'mean', 'range', 'values'], summ)
    out = dict(
        UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        status='G4_N200_UNIFORM36_IDENTITY_READ_COMPUTED_PENDING_ROOT',
        reading_note_sha256=sha(HERE / 'READING_NOTE.md'), code_sha256=sha(__file__),
        pinned_inputs={k: dict(path=rel(p), sha256=PIN[k]) for k, p in (('G4CORE', G4CORE), ('WFDCORE', WFDCORE), ('AUDITOR', AUDITOR), ('CONSUMER', CONSUMER),
                                                                        ('CONSUMER_NOTE', CONSUMER_NOTE), ('STATIC_ROOT', STATIC_ROOT), ('B12_ROOT', B12 / 'ROOT_ACCEPTANCE.json'))},
        functions_reused=dict(g4_integrator=['queue_rows'], wfd_integrator=['five_responses', 'statistics', 'subtract', 'queue_rows', 'load_events'],
                              independent_auditor=['audit_one']),
        runs={rid: {k: r[k] for k in ('node', 'replay', 'sha256', 'paths')} for rid, r in sorted(runs.items())},
        independent_replay=dict(runs=len(runs), frames=sum(r['replay']['frames_checked'] for r in runs.values()),
                                endpoint_pairs=sum(r['replay']['endpoint_pairs_checked'] for r in runs.values())),
        wfd_sources={rid: dict(path=r['path'], **r['sha256']) for rid, r in sorted(wfd_runs.items())},
        state_order=list(STATES), transition_unit='union 4x4 counts per target-time pair (rows=start state, columns=end state; matrix sums to 199); not normalised by start-category opportunity',
        KWW_fourcell=kww_groups, WKW_homogeneous=wkw_groups, WFD_events_signed=wfd_events, WFD_transitions=wfd_transitions,
        tables_sha256={n: sha(HERE / n) for n in ('MEMBER_READOUTS.tsv', 'PAIRED_BOX_RESPONSES.tsv', 'SUMMARY.tsv')},
        checks=checks, mapping='M3', cutoff_nm='0.60', target_id_0based=0, preparation_protocol=PROTOCOL,
        post_hoc=True, new_MD=False, trajectory_read=False, sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN',
        continuous_lifetime=False, transition_probability=False)
    with open(HERE / 'RESULTS.json', 'x') as fh:
        json.dump(out, fh, ensure_ascii=False, allow_nan=False)
    print(json.dumps(dict(runs=len(runs), wfd_runs=len(wfd_runs), replay=out['independent_replay'], checks=checks, sha256=sha(HERE / 'RESULTS.json'))))


if __name__ == '__main__':
    main()
