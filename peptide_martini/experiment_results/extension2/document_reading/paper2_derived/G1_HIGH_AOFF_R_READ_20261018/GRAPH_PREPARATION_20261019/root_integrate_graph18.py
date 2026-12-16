#!/usr/bin/env python3
"""Admit the verified graph18 and publish a result-bound, same-run integration."""
import copy
import datetime
import hashlib
import json
import math
from pathlib import Path
import integration_candidate as I

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def equal(x, y):
    return x is None and y is None or x is not None and y is not None and math.isclose(x, y, rel_tol=1e-14, abs_tol=1e-14)


def main():
    root_check = I.load(HERE / 'ROOT_RESULT_AUDIT.json')
    assert root_check['status'] == 'ROOT_RESULT_AUDIT_PASS'
    assert root_check['runs'] == 18 and root_check['unique_graph_frames'] == 6300
    for item in root_check['inputs']:
        assert I.pin(item['path']) == item
    assert I.pin(root_check['checker']['path']) == root_check['checker']
    graph, r, h, basic_h, sources = I.verify_inputs()
    candidate = I.load(HERE / 'G1_LAYER_INTEGRATION_CANDIDATE.json')
    regenerated = I.build(graph, r, h, basic_h)
    for key, value in regenerated.items():
        assert candidate[key] == value, key
    assert candidate['source_pins'] == sources
    tests = I.load(HERE / 'INTEGRATION_CANDIDATE_TEST_RESULT.json')
    assert tests['status'] == 'PASS' and tests['failures'] == 0 and tests['errors'] == 0
    assert tests['integration_script'] == I.pin(HERE / 'integration_candidate.py')
    checks = 0

    def check_summary(actual, values):
        nonlocal checks
        assert actual['three_values'] == values
        valid = [v for v in values if v is not None]
        assert actual['valid_starts'] == len(valid)
        assert actual['all_three_available'] == (len(valid) == 3)
        assert equal(actual['mean'], math.fsum(valid) / 3 if len(valid) == 3 else None)
        assert equal(actual['mean_of_valid_values'], math.fsum(valid) / len(valid) if valid else None)
        assert actual['min'] == (min(valid) if valid else None)
        assert actual['max'] == (max(valid) if valid else None)
        checks += 7

    def diff(left, right):
        return [a-b if a is not None and b is not None else None for a,b in zip(left,right)]

    for window, table in candidate['tables'].items():
        for metric, entry in table.items():
            def values(sequence, arm):
                return [candidate['cells'][f'{sequence}_saz{i}_{arm}']['windows'][window]['metrics'][metric] for i in (1,2,3)]
            for name, summary in entry['members'].items():
                seq, arm = name.split('_');check_summary(summary, values(seq, arm))
            for seq, responses in entry['member_conditions'].items():
                for name, summary in responses.items():
                    left, right = name.split('_minus_');check_summary(summary, diff(values(seq,left),values(seq,right)))
            for seq in ('KFF','FFK'):
                original = entry['original_same_arm_permutation_contrasts']['FKF_minus_'+seq]
                contrasts = {arm:diff(values('FKF',arm),values(seq,arm)) for arm in ('A','OFF')}
                for arm in ('A','OFF'):check_summary(original[arm],contrasts[arm])
                check_summary(original['contrast_OFF_minus_A'],diff(contrasts['OFF'],contrasts['A']))
                for arm, summary in entry['fixed_FKF_A_reference']['FKF_A_minus_'+seq].items():
                    check_summary(summary,diff(values('FKF','A'),values(seq,arm)))

    now = datetime.datetime.now(datetime.timezone.utc).isoformat()
    result = copy.deepcopy(candidate)
    result.update(status='ROOT_ACCEPTED_G1_LAYER_INTEGRATION', ROOT_admission=True,
                  accepted_utc=now, acceptance_record='ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json')
    for row in result['cells'].values():
        if row['arm'] != 'H':row['graph_status']='ROOT_SCIENTIFICALLY_ACCEPTED_GRAPH18'
    I.C.atomic(HERE / 'G1_LAYER_INTEGRATION_RESULTS.json', result)
    text = I.render(candidate)
    text = text.replace('# G1 integration candidate across existing levels', '# G1: integration results for local presentation, aromatic partners, qualifying association and identity retention', 1)
    old = '**This page and the JSON are only an integration candidate; Graph 18 awaits formal ROOT acceptance and has not yet been merged into a unified table; the acceptance status of the existing R18 and H6 follows the original documents, and their exits are not re-judged.**'
    new = '**Status: G1 graph18 has been formally accepted by ROOT and integrated over the two windows with the same-source O/d/A/U and the existing static/R results of the original R18 and H6.** '
    new += '[ROOT receipt](ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json). The original R and OFF decisions are unchanged; the H6 graph was not read and is outside the scope of this acceptance.'
    assert old in text;text=text.replace(old,new,1)
    text=text.replace('G1_LAYER_INTEGRATION_CANDIDATE.json','G1_LAYER_INTEGRATION_RESULTS.json')
    text=text.replace('This candidate uses only saved JSON; no XTC or NPZ was read and no new job was started.',
                      'The integration uses only saved JSON; ROOT separately replayed the integer edges of 6300 frames in a new process on bj1, without re-reading XTC or adding MD.')
    (HERE / 'G1_LAYER_INTEGRATION_RESULTS.md').write_text(text)
    receipt = {'status':'ROOT_ACCEPTED_G1_GRAPH18_AND_SAME_RUN_LAYER_INTEGRATION',
               'authorized_by':'Codex (/root)','utc':now,'new_graph_runs':18,
               'graph_frames':6300,'graph_windows':36,'graph_blocks':216,
               'reused_R18_runs':18,'reused_H6_static_and_R_runs':6,'H_graph_runs':0,
               'fresh_native_integer_replay':'18/18 PASS; checks identical to original saved-edge audit',
               'window_block_arithmetic_checks':792,'integration_arithmetic_checks':checks,
               'same_source_run_checks':24,'new_MD':False,'new_XTC_decode_this_acceptance':False,
               'scope_note':'Frozen graph18 source/support only. Integration preserves missing H graph, readout-specific denominators, original same-arm and fixed FKF-A references. No mediation, physical validation or new sampling PASS.',
               'original_552_denominator_changed':False,'R_exit_rejudged':False,
               'inputs':[I.pin(HERE / name) for name in ('ROOT_READ_GO.json','ROOT_RESULT_AUDIT.json',
                         'G1_LAYER_INTEGRATION_CANDIDATE.json','INTEGRATION_CANDIDATE_TEST_RESULT.json',
                         'integration_candidate.py','root_integrate_graph18.py')],
               'outputs':[I.pin(HERE / 'G1_LAYER_INTEGRATION_RESULTS.json'),I.pin(HERE / 'G1_LAYER_INTEGRATION_RESULTS.md')]}
    I.C.atomic(HERE / 'ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json',receipt)
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('inputs','outputs','scope_note')},sort_keys=True))


if __name__ == '__main__':
    main()
