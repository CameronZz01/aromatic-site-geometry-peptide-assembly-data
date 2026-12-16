#!/usr/bin/env python3
"""G4 N200 uniform reset25, 36 runs: per-run ROOT technical check + sign-off of the read results.

ROOT checks for itself and does not trust the executor's conclusions:
- each run: EM converged (Fmax<10, ≤30000 nominal steps, DP engine), NVT/NPT/MD technically complete, MD 600 ns with 30001 frames in total and the native check returning 0,
  science receipt (reader sha, protocol), no FAILED; per-run status in the TERMINAL files of the two machines agrees;
- read: the pre-read note and code sha in RESULTS.json, the integration-core output sha, independent spot check PASS;
writes ROOT_ACCEPTANCE.json ('x' mode). Usage: python3 -B root_accept_uniform36.py
"""
import datetime
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
U = HERE.parent
PROTOCOL = 'double_steep_reset25_emstep1e-4_total30000_v1'
DP_ENGINE = '8b166f8037318be88db3865d59086d0886494de392ee054c4c417dcda9e83b84'
READER_SHA = '25f71cfb0301ad1785231a530d0f787ec53bcd1a802934f72416f506f83ebd8d'
FINDINGS = HERE / 'FINDINGS.json'


def sha(p):
    with open(p, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def read(p):
    return json.loads(pathlib.Path(p).read_text())


def need(ok, why):
    if not bool(ok):
        raise AssertionError(why)


def main():
    R = read(HERE / 'RESULTS.json')
    spot = read(HERE / 'SPOT_CHECK.json')
    need(R['reading_note_sha256'] == sha(HERE / 'READING_NOTE.md') and R['code_sha256'] == sha(HERE / 'read_uniform.py'), 'note_or_code_changed')
    need(spot['status'] == 'PASS' and spot['results_sha256'] == sha(HERE / 'RESULTS.json') and spot['max_abs_difference'] < 1e-11, 'spot')
    for n, h in R['integration_outputs_sha256'].items():
        need(sha(HERE / 'INTEGRATION' / n) == h, 'integration_output:' + n)
    rec = read(HERE / 'INTEGRATION/INTEGRATION_RECEIPT.json')
    need(rec['validated_complete_runs'] == 36 and rec['status'] == 'COMPLETE_AUTOMATIC_INTEGRATION_NOT_ROOT_ACCEPTED', 'integration_receipt')
    term = {n: read(U / 'COLLECTED' / n / 'work/TERMINAL.json') for n in ('bj4', 'bj5')}
    per_run, em_steps, em_force, checks = {}, [], [], 0
    for rid, r in sorted(R['receipts'].items()):
        node = r['node']
        run = U / 'COLLECTED' / node / 'work/runs' / rid
        need(term[node]['runs'][rid]['status'] == 'STATIC_AND_IDENTITY_COMPLETE_PENDING_ROOT_ACCEPTANCE' and not (run / 'FAILED.json').exists(), 'terminal:' + rid)
        em = read(run / 'EM_RECEIPT.json')
        need(em['status'] == 'TECHNICALLY_COMPLETE' and em['converged_to_original_emtol'] is True and em['maximum_force'] < 10
             and em['nominal_steps_used'] <= 30000 and em['engine_sha256'] == DP_ENGINE and em['actual_preparation_protocol'] == PROTOCOL, 'em:' + rid)
        for stage in ('NVT', 'NPT'):
            need(read(run / f'{stage}_RECEIPT.json')['status'] == 'TECHNICALLY_COMPLETE', stage + ':' + rid)
        md = read(run / 'MD_RECEIPT.json')
        need(md['status'] == 'TECHNICALLY_COMPLETE' and md['mdrun']['returncode'] == 0 and md['native_xtc_check']['returncode'] == 0
             and md['trajectory']['n_frames'] == 30001 and md['trajectory']['last_time_ps'] == 600000.0, 'md:' + rid)
        sr = read(run / 'SCIENTIFIC_RECEIPT.json')
        need(sha(run / 'SCIENTIFIC_RECEIPT.json') == r['receipt_sha256'] and sr['reader_sha256'] == READER_SHA and sr['actual_preparation_protocol'] == PROTOCOL, 'sci:' + rid)
        checks += 4
        em_steps.append(em['nominal_steps_used'])
        em_force.append(em['maximum_force'])
        per_run[rid] = dict(node=node, em_nominal_steps=em['nominal_steps_used'], em_max_force=em['maximum_force'],
                            md_ns_per_day=md.get('performance_ns_per_day'),
                            sha256={n: sha(run / n) for n in ('EM_RECEIPT.json', 'NVT_RECEIPT.json', 'NPT_RECEIPT.json', 'MD_RECEIPT.json', 'SCIENTIFIC_RECEIPT.json')})
    need(len(per_run) == 36, 'thirty_six')
    findings = read(FINDINGS)
    doc = dict(
        UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        status='ROOT_ACCEPTED_G4_N200_UNIFORM_RESET25_36_RUNS_AND_READ',
        accepted_by='Claude (ROOT; author ruling 2026-11-03: KWW main comparison on the uniform reset25 36 runs, two batches x six boxes, d overlap first; old SP/DP as protocol sensitivity)',
        scope='G4 N200 KWW 6 common boxes x 4 corners + WKW 6 boxes x 2 corners, uniform reset25 preparation, 600 ns each; same initial boxes and seeds as the original queue, protocol re-check, not new independent packings',
        root_checks=dict(runs=36, per_run_receipt_groups_checked=checks, EM_nominal_steps_range=[min(em_steps), max(em_steps)],
                         EM_max_force_range=[min(em_force), max(em_force)], terminal_nodes=dict((n, t['finished_utc']) for n, t in term.items()),
                         integration_validated_runs=36, spot_check=dict(run_window_values=spot['run_window_values_recomputed'],
                                                                         paired_responses=spot['paired_responses_recomputed'], max_abs_difference=spot['max_abs_difference'])),
        files_sha256={n: sha(HERE / n) for n in ('READING_NOTE.md', 'read_uniform.py', 'RESULTS.json', 'render_and_spot_check.py', 'RESULTS.md',
                                                 'SPOT_CHECK.json', 'INTERPRETATION.md', 'FINDINGS.json', 'root_accept_uniform36.py')}
                     | {'INTEGRATION/' + n: h for n, h in R['integration_outputs_sha256'].items()},
        runs=per_run, findings=findings,
        sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN', new_MD=False, trajectory_read=False,
        original_outputs_modified=False)
    with open(HERE / 'ROOT_ACCEPTANCE.json', 'x') as fh:
        json.dump(doc, fh, ensure_ascii=False, indent=1)
    print(json.dumps(dict(status=doc['status'], runs=36, em_steps=[min(em_steps), max(em_steps)], sha256=sha(HERE / 'ROOT_ACCEPTANCE.json'))))


if __name__ == '__main__':
    main()
