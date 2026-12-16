#!/usr/bin/env python3
"""ROOT result-bound checks; no coordinate/NPZ transport and no new MD."""
from pathlib import Path
import datetime
import hashlib
import json
import math
import collect_graph18 as C

HERE = Path(__file__).resolve().parent


def identity(path):
    path = Path(path)
    raw = path.read_bytes()
    return {'path': str(path), 'size': len(raw), 'sha256': hashlib.sha256(raw).hexdigest()}


def main():
    root = HERE / 'local_results'
    go = json.loads((HERE / 'ROOT_READ_GO.json').read_bytes())
    for field, name in [('reader_sha256', 'g1_graph_read.py'), ('auditor_sha256', 'g1_graph_audit.py'),
                        ('assets_sha256', 'ASSETS.json'), ('read_before_sha256', 'README.md')]:
        assert identity(HERE / name)['sha256'] == go[field], field
    files, records = C.verify_capture((root / 'SOURCE_CAPTURE.json.gz').read_bytes())
    assert all((root / name).read_bytes() == raw for name, raw in files.items())
    replay = json.loads((root / 'INDEPENDENT_ACCEPTANCE_REPLAY.json').read_bytes())
    native = json.loads(files['INDEPENDENT_ACCEPTANCE.json'])
    assert replay['status'] == 'PASS' and replay['runs'] == 18
    assert replay['checks'] == native['checks'], 'fresh native integer replay must reproduce all checks'
    checks = 0
    for row in records.values():
        for window, (a, b) in {'primary': (50, 350), 'companion': (0, 300)}.items():
            frames = row['graph_frames'][a:b]
            unit = row['graph_layers'][window]
            assert unit['association_graph']['n'] == 300
            assert unit['association_graph']['P_frames'] == sum(r['P'] for r in frames)
            assert math.isclose(unit['association_graph']['lcc_mean'],
                                math.fsum(r['lcc'] for r in frames) / 300, abs_tol=1e-14)
            checks += 3
            for field in ('E_A', 'E_G', 'I', 'E_A_minus_E_G', 'E_G_minus_E_A',
                          'association_partner_degree_2EG_over_N', 'aromatic_partner_degree_2EA_over_N'):
                actual = math.fsum(r['crosslayer'][field] for r in frames) / 300
                assert math.isclose(actual, unit['crosslayer'][field + '_frame_mean'],
                                    rel_tol=1e-14, abs_tol=1e-14)
                checks += 1
            for index in range(6):
                part = frames[index * 50:(index + 1) * 50]
                block = unit['blocks'][index]['association_graph']
                assert block['P_frames'] == sum(r['P'] for r in part)
                assert math.isclose(block['lcc_mean'], math.fsum(r['lcc'] for r in part) / 50,
                                    abs_tol=1e-14)
                checks += 2
    assert C.build_tables(records) == json.loads((root / 'TABLES.json').read_bytes())
    report = {'status': 'ROOT_RESULT_AUDIT_PASS',
              'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'runs': 18, 'unique_graph_frames': 6300, 'windows': 36, 'blocks': 216,
              'independent_window_block_arithmetic_checks': checks,
              'fresh_native_saved_integer_replay_matches': True,
              'native_checks': 18, 'exact_basic_BS_source_regression': True,
              'graph_H6_included': False, 'new_MD': False, 'new_XTC_decode': False,
              'physical_validation_or_sampling_PASS': False,
              'inputs': [identity(HERE / 'ROOT_READ_GO.json'), identity(HERE / 'ASSETS.json'),
                         identity(root / 'SOURCE_CAPTURE.json.gz'), identity(root / 'readout.jsonl'),
                         identity(root / 'INDEPENDENT_ACCEPTANCE.json'),
                         identity(root / 'INDEPENDENT_ACCEPTANCE_REPLAY.json'),
                         identity(root / 'TABLES.json')], 'checker': identity(__file__)}
    C.atomic(HERE / 'ROOT_RESULT_AUDIT.json', report)
    print(json.dumps({k: v for k, v in report.items() if k not in ('inputs', 'checker')}, sort_keys=True))


if __name__ == '__main__':
    main()
