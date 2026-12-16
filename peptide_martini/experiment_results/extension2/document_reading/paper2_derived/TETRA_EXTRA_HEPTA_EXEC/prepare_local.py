#!/usr/bin/env python3
"""Prepare the 132-run low/E plan locally; never deploy, create GO, or run MD."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
WORK = Path(__file__).resolve().parent
D = WORK.parents[1]
PROJECT = D.parents[3]
BASE = D / 'paper2_derived/HEPTA3_source_20261004/render/second_paper_hepta3_seed_manifest.py'
BASE_SHA = '11cb1e374e8a5257930bc09e2a56de26a8e0aa0a9fc566b42b0eebe211bb0315'
from scope import AA3, COHORTS


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pinned_module(path, expected, name):
    require(sha(path) == expected, 'pinned_source_drift:' + str(path))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sequence_rows():
    out = []
    for cohort, cfg in COHORTS.items():
        for seq, core, emb in zip(cfg['sequences'], cfg['cores'], cfg['embedding']):
            require(len(seq) == cfg['length'] and set(seq) <= set(AA3), 'sequence_shape:' + seq)
            require((seq == 'S' + core if emb == 'N' else seq == core + 'S' if emb == 'C'
                     else seq == 'SS' + core + 'SS'), 'embedding_shape:' + seq)
            positions = [i + 1 for i, aa in enumerate(seq) if aa in 'FW']
            require(len(positions) == 2, 'aromatic_site_count:' + seq)
            out.append({'cohort': cohort, 'kind': cfg['kind'], 'family': cfg['family'],
                        'sequence': seq, 'core': core, 'embedding': emb, 'length': len(seq),
                        'aromatic_residues_1based': positions,
                        'site_names_by_pipeline': {
                            pipe: [['SC1', 'SC2', 'SC3'] if seq[p-1] == 'F'
                                   else ['SC%d' % n for n in range(1, 5 if pipe == 'M2' else 6)]
                                   for p in positions] for pipe in ('M2', 'M3')},
                        'local_bead_indices': 'FROM_REAL_ITP_NOT_HAND_WRITTEN',
                        'encoding': 'E', 'condition': 'low', 'n_molecules': 600,
                        'box_edge_nm': 20.0, 'salt_molar': 0.15, 'production_ns': 600})
    return out


def recursive_seed_ids(value, path=()):
    seeds, ids = set(), set()
    if isinstance(value, dict):
        for k, v in value.items():
            s, r = recursive_seed_ids(v, path + (str(k),))
            seeds.update(s); ids.update(r)
    elif isinstance(value, list):
        for v in value:
            s, r = recursive_seed_ids(v, path)
            seeds.update(s); ids.update(r)
    elif type(value) is int and any('seed' in k.lower() for k in path) and 4 <= value < 2**31:
        seeds.add(value)
    elif isinstance(value, str) and (any('run_id' in k for k in path) or value.startswith(('future/', 'runs_'))):
        ids.add(value)
    return seeds, ids


def exclusion(base):
    # Frozen universe enumeration, called rather than reimplemented.
    base.C600.verify()
    base.B2P.verify()
    universes = dict(base._wide_universes())
    # Supplement it with the present project's later seed/manifest JSON artifacts.
    cmd = ['rg', '--files', str(PROJECT), '-g', '*seed*.json', '-g', '*manifest*.json',
           '-g', '*pre_registration*.json', '-g', '*prereg*.json']
    scan = subprocess.run(cmd, check=True, capture_output=True, text=True)
    inputs = []
    for name in sorted(set(scan.stdout.splitlines())):
        p = Path(name)
        if p.is_relative_to(WORK):
            continue
        require(not p.is_symlink(), 'seed_input_symlink:' + name)
        raw = p.read_bytes()
        require(len(raw) <= 32 * 1024 * 1024, 'seed_input_too_large:' + name)
        obj = json.loads(raw)
        seeds, ids = recursive_seed_ids(obj)
        rel = str(p.relative_to(PROJECT))
        inputs.append({'path': rel, 'sha256': hashlib.sha256(raw).hexdigest(),
                       'n_seed_integers_conservative': len(seeds), 'n_identity_strings': len(ids)})
        if seeds or ids:
            universes['json:' + rel] = (seeds, ids)
    return universes, inputs


def build():
    base = pinned_module(BASE, BASE_SHA, 'tetra_extra_hepta_seed_base')
    universe, inputs = exclusion(base)
    sr = sequence_rows()
    rows = []
    for item in sr:
        cohort = item['cohort']
        for pipeline in ('M2', 'M3'):
            for index in range(1, 7):
                rep = 'r%d' % index
                arm = '%s_%s_LOW_%s' % (pipeline, cohort.upper(), 'A' if index <= 3 else 'B')
                rid = 'future/%s/%s/%s/low/%s/%s' % (item['kind'], cohort, arm, item['sequence'], rep)
                seeds = {role: base.C600.signed31('\0'.join((
                    base.C600.ROOT[(pipeline, base.C600.DOMAIN_OF_ROLE[role])], rid, role)))
                    for role in base.C600.SEED_FIELDS}
                row = dict(item, arm=arm, pipeline=pipeline, replicate=rep, run_id=rid,
                           seed_namespace='%s-%s-low' % (cohort, pipeline), seeds=seeds,
                           physical_dir=('cg_%s_martini21_path_s%d' % (item['sequence'], seeds['insert_seed'])
                                         if pipeline == 'M2' else '%s_%s' % (item['sequence'], rep)))
                if pipeline == 'M2':
                    row['prep_run_id'] = 'runs_%s/cg_%s_martini21_path_%s' % (cohort, item['sequence'], rep)
                rows.append(row)
    all_seeds = [v for r in rows for v in r['seeds'].values()]
    identities = {r['run_id'] for r in rows} | {r['prep_run_id'] for r in rows if r['pipeline'] == 'M2'}
    require(len(rows) == 132 and len(all_seeds) == 792, 'planned_size_ne')
    require(len(set(all_seeds)) == 792 and len(identities) == 198, 'internal_collision')
    report = {}
    for name, (s, ids) in universe.items():
        require(not (set(all_seeds) & s), 'external_seed_collision:' + name)
        require(not (identities & ids), 'external_identity_collision:' + name)
        report[name] = {'seeds': len(s), 'identities': len(ids), 'seed_intersection': 0, 'identity_intersection': 0}
    payload = {'schema': 'second-paper-tetra-extra-hepta-local-plan-v0.1',
               'status': 'LOCAL_PLAN_NO_REMOTE_NO_PREP_NO_MD_NO_GO',
               'n_runs': 132, 'n_seeds': 792, 'n_m2_prep_identities': 66,
               'total_production_us': 79.2, 'condition': 'low', 'encoding': 'E',
               'roots': {p + '/' + domain: base.C600.ROOT[(p, domain)] for p in ('M2', 'M3')
                         for domain in ('packing', 'dynamics')},
               'derivation': base.C600.DERIVATION, 'root_source': 'REUSED_C600_NO_NEW_ENTROPY',
               'source_pins': {str(BASE.relative_to(PROJECT)): BASE_SHA},
               'exclusion': {'universes': report, 'json_inputs': inputs,
                             'existing_seed_union': len(set().union(*(s for s, _ in universe.values()))),
                             'n_json_inputs': len(inputs),
                             'scope': 'frozen wide universes plus current seed/manifest/prereg JSON; not all arbitrary text'},
               'sequence_rows': sr, 'rows': rows}
    payload['manifest_digest'] = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(',', ':'),
                                                          ensure_ascii=False).encode()).hexdigest()
    return payload


def products(payload):
    out = {'seed_ledger.json': json.dumps(payload, ensure_ascii=False, indent=1, sort_keys=True) + '\n'}
    headers = ['cohort', 'family', 'sequence', 'core', 'embedding', 'length', 'aromatic_residues_1based', 'encoding', 'condition', 'production_ns']
    out['sequences.tsv'] = '\t'.join(headers) + '\n' + ''.join('\t'.join(
        ','.join(map(str, r[k])) if isinstance(r[k], list) else str(r[k]) for k in headers) + '\n' for r in payload['sequence_rows'])
    for cohort in COHORTS:
        rr = [r for r in payload['rows'] if r['cohort'] == cohort and r['pipeline'] == 'M2']
        side = {'schema': 'second-paper-' + cohort + '-m2-prep-seed-ledger-v0.1',
                'status': 'PREP_INPUT_ONLY_NO_GO', 'source_manifest_digest': payload['manifest_digest'],
                'run_id_namespace': 'runs_' + cohort,
                'purpose': 'Bounded low/E M2 preparation input; seeds are the main ledger values unchanged.',
                'condition': 'low', 'n_molecules': 600, 'box_edge_nm': 20.0, 'salt_molar': 0.15,
                'cohort_id': cohort, 'cohort_kind': COHORTS[cohort]['kind'],
                'sequences': list(COHORTS[cohort]['sequences']),
                'arms': {arm: sorted({r['replicate'] for r in rr if r['arm'] == arm})
                         for arm in sorted({r['arm'] for r in rr})},
                'seed_fields': list(rr[0]['seeds']),
                'rows': [dict({k: r[k] for k in ('arm', 'pipeline', 'sequence', 'replicate', 'n_molecules', 'seeds')},
                              analysis_run_id=r['run_id'], run_id=r['prep_run_id']) for r in rr]}
        side['manifest_digest'] = hashlib.sha256(json.dumps(side, sort_keys=True, ensure_ascii=False,
                                                          separators=(',', ':')).encode()).hexdigest()
        out['seed/%s_m2_low_seed_manifest.json' % cohort] = json.dumps(side, sort_keys=True, ensure_ascii=False, indent=1) + '\n'
    for arm in sorted({r['arm'] for r in payload['rows']}):
        rr = [r for r in payload['rows'] if r['arm'] == arm]
        wave_rep = 'r1' if arm.endswith('_A') else 'r4'
        # At most three concurrent MD: tetra6 first wave is split into subwaves of 3, not 6 at once.
        wave1 = [r for r in rr if r['replicate'] == wave_rep]
        rest = [r for r in rr if r['replicate'] != wave_rep]
        for tag, selected in [('wave1', wave1), ('rest', rest)]:
            out['waves/%s.%s.txt' % (arm, tag)] = ''.join(r['physical_dir'] + '\n' for r in selected)
    return out


def write_exclusive(outputs):
    targets = [WORK / name for name in outputs]
    require(not any(p.exists() for p in targets), 'refuse_overwrite_existing_product')
    for name, content in outputs.items():
        p = WORK / name
        p.parent.mkdir(parents=True, exist_ok=True)
        fd = os.open(p, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o444)
        with os.fdopen(fd, 'w', encoding='utf-8') as fh:
            fh.write(content); fh.flush(); os.fsync(fh.fileno())
        require(p.read_text() == content, 'readback_ne:' + name)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--write', action='store_true')
    ap.add_argument('--check-existing', action='store_true')
    ap.add_argument('--refresh-local-sidecars', action='store_true',
                    help='Refresh only the three local candidate M2 schema adapters; never the seed ledger.')
    args = ap.parse_args()
    p = build()
    outputs = products(p)
    if args.write:
        write_exclusive(outputs)
    if args.refresh_local_sidecars:
        require((WORK / 'seed_ledger.json').read_text() == outputs['seed_ledger.json'], 'main_seed_ledger_changed_refuse_sidecar_refresh')
        for name, content in outputs.items():
            if not name.startswith('seed/'):
                continue
            target = WORK / name
            require(target.is_file() and not target.is_symlink(), 'local_sidecar_target_not_existing_file')
            temp = target.with_name(target.name + '.local_schema.tmp')
            fd = os.open(temp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o444)
            with os.fdopen(fd, 'w', encoding='utf-8') as fh:
                fh.write(content); fh.flush(); os.fsync(fh.fileno())
            os.replace(temp, target)
    if args.check_existing:
        for name, content in outputs.items():
            require((WORK / name).read_text() == content, 'existing_product_drift:' + name)
    print(json.dumps({'status': p['status'], 'runs': p['n_runs'], 'seeds': p['n_seeds'],
                      'existing_seed_union': p['exclusion']['existing_seed_union'],
                      'json_inputs': p['exclusion']['n_json_inputs'], 'products': len(outputs),
                      'manifest_digest': p['manifest_digest'], 'written': args.write,
                      'existing_checked': args.check_existing}, ensure_ascii=False))


if __name__ == '__main__':
    main()
