#!/usr/bin/env python3
"""Build the production package of the conformational intervention (24 restrained runs). Local only: nothing is uploaded or submitted.

  /opt/anaconda3/bin/python3 -I -B build_package.py

What a restrained run is made of (design v0.4 sections 2 to 4):
  * the parent's input folder of the C pack, unchanged (topology, peptide files, EM / NVT / NPT mdp, coordinates);
  * production.mdp = the parent's production.mdp with a new ld-seed, followed by the pull block of the r2 rehearsal at
    k = 50000 kJ mol-1 nm-2, taken verbatim from the rehearsed mdp of the same configuration and arm;
  * index.ndx = the parent's index.ndx followed by the pull groups of the rehearsal (ring heavy atoms of the 24 WFD);
  * runner and runtime worker of the C pack, byte-identical; a lane driver that seeds each run with the parent's finished
    preparation and refuses to start production unless the new TPR starts from the parent's state.
The script checks every equality it relies on and writes package/MANIFEST.sha256 and the upload archive.
"""
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
E = HERE.parent
D2 = E.parent
C_PKG = D2 / 'PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/package'
R2 = E / 'pilot_r2'
PKG = HERE / 'package'
K = 50000
NAMESPACE = 'CONF-INTERVENTION-WFD-RCC-20261120/'
PINS = {'aa/run_hetaa.py': '6f9696c3ada6b2da157bb5ba7234b36c3759fa53e254a1fe48849d342c7de166',
        'aa/runtime_worker.py': 'b1928ba5f03cb0c19161398671ec0a4d5885d749eed6ddfadd3b713106461a01'}
BINDING_SHA = 'f1b004486ff82b44227dacd5f9964ea8c9208e0c4f21025f2259326c8d479717'
INPUT_FILES = ('bound_water.gro', 'em.mdp', 'ions.gro', 'npt.mdp', 'nvt.mdp', 'peptide_WDF.gro', 'peptide_WDF.itp', 'peptide_WFD.gro', 'peptide_WFD.itp',
               'posre_WDF.itp', 'posre_WFD.itp', 'topol.top')                 # copied unchanged; production.mdp and index.ndx are new
FORBIDDEN_TEXT = re.compile(r'PARA_PW|PAPP_PW|password is|password\s*=', re.I)
CONFIGS, ARMS = ('AA_C', 'AA_F'), ('near', 'far')
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def need(ok, why):
    if not ok:
        sys.exit('BUILD REFUSED: ' + why)


def seed_of(run_id):
    return int.from_bytes(hashlib.sha256((NAMESPACE + run_id + '/production').encode()).digest()[:8], 'big') % 2147483646 + 1


def main():
    need(not PKG.exists(), 'package/ already exists; move it away before building again')
    binding_path = E / 'parents/PARENT_BINDING.json'
    need(sha(binding_path) == BINDING_SHA, 'parent binding is not the pinned file')
    binding = json.loads(binding_path.read_text())
    c_queue = {r['run_id']: r for r in json.loads((C_PKG / 'aa/QUEUE.json').read_text())['runs']}
    pilot = json.loads((R2 / 'PILOT_R2_INPUTS.json').read_text())
    need(pilot['parameters']['k_values'] == [5000, K] and (pilot['parameters']['NEAR_HI'], pilot['parameters']['FAR_LO'], pilot['parameters']['FAR_HI']) == (0.60, 0.70, 0.95)
         and (pilot['parameters']['R_START'], pilot['parameters']['RAMP_PS']) == (1.25, 1000), 'rehearsal parameters differ from the design')
    # the rehearsed pull block and pull groups, per configuration (and arm)
    block, groups = {}, {}
    for cfg in CONFIGS:
        box = R2 / 'box' / cfg
        for name, digest in pilot['cases'][cfg]['files'].items():
            need(sha(box / name) == digest, 'rehearsal input changed since the rehearsal: %s/%s' % (cfg, name))
        first = C_PKG / 'aa/inputs' / pilot['cases'][cfg]['parent']
        parent_index, pull_index = (first / 'index.ndx').read_text(), (box / 'index_pull.ndx').read_text()
        need(pull_index.startswith(parent_index), 'rehearsal index does not extend the parent index: ' + cfg)
        groups[cfg] = pull_index[len(parent_index):]
        need(groups[cfg].count('[ WFD') == 48 and groups[cfg].lstrip().startswith('[ WFD01_T ]'), 'unexpected pull groups: ' + cfg)
        base = (first / 'production.mdp').read_text()
        for arm in ARMS:
            text = (box / ('md_%s_k%d.mdp' % (arm, K))).read_text()
            head, sep, tail = text.partition('pull = yes\n')
            need(sep and [a for a, b in zip(head.splitlines(), base.splitlines()) if a != b and not a.startswith(('nsteps = ', 'ld-seed = '))] == []
                 and len(head.splitlines()) == len(base.splitlines()), 'rehearsed mdp is not the parent mdp plus a pull block: %s %s' % (cfg, arm))
            block[(cfg, arm)] = sep + tail
            need(('pull-ncoords = %d\n' % (48 if arm == 'near' else 72)) in block[(cfg, arm)] and block[(cfg, arm)].count('-k = %.1f\n' % K) == (24 if arm == 'near' else 48),
                 'pull block does not carry the chosen force constant on every wall: %s %s' % (cfg, arm))
    # package skeleton: byte-identical runner, worker and force fields
    (PKG / 'aa').mkdir(parents=True)
    for rel, pin in PINS.items():
        shutil.copy2(C_PKG / rel, PKG / rel)
        need(sha(PKG / rel) == pin, 'runner file is not the pinned C file: ' + rel)
    shutil.copytree(C_PKG / 'aa/forcefields', PKG / 'aa/forcefields')
    c_manifest = json.loads((C_PKG / 'aa/MANIFEST.json').read_text())['files']
    for p in sorted((PKG / 'aa/forcefields').rglob('*')):
        if p.is_file():
            need(c_manifest.get(p.relative_to(PKG / 'aa').as_posix()) == sha(p), 'force-field file differs from the C manifest: ' + p.name)
    # the 24 runs
    queue, contract, parents, seeds = [], [], {}, set()
    for cfg in CONFIGS:
        for batch in 'AB':
            for pk in (1, 2, 3):
                parent_id = 'hetaa__X24Y08__%s__N32__HIGH__%s__p%d' % (cfg, batch, pk)
                need(parent_id in binding['runs'] and parent_id in c_queue, 'parent not bound: ' + parent_id)
                src = C_PKG / 'aa/inputs' / parent_id
                built = json.loads((src / 'BUILD.json').read_text())
                for name, digest in built['files'].items():
                    need(sha(src / name) == digest, 'parent input changed: %s/%s' % (parent_id, name))
                need(sorted(built['files']) == sorted(INPUT_FILES + ('production.mdp', 'index.ndx')), 'unexpected parent input list: ' + parent_id)
                parents[parent_id] = {name: binding['runs'][parent_id]['cluster'][name]['sha256'] for name in ('npt.gro', 'npt.cpt', 'md.tpr')}
                base = (src / 'production.mdp').read_text()
                need(base.count('\nld-seed = %d\n' % c_queue[parent_id]['seeds']['production']) == 1 and 'nsteps = 300000000\n' in base and 'continuation = yes\n' in base
                     and 'dt = 0.002\n' in base and 'pull' not in base, 'unexpected parent production.mdp: ' + parent_id)
                for arm in ARMS:
                    rid = 'ciaa__X24Y08__%s__%s__%s__p%d' % (cfg, arm.upper(), batch, pk)
                    seed = seed_of(rid)
                    need(seed not in seeds and seed != c_queue[parent_id]['seeds']['production'], 'seed collision: ' + rid)
                    seeds.add(seed)
                    d = PKG / 'aa/inputs' / rid
                    d.mkdir(parents=True)
                    for name in INPUT_FILES:
                        shutil.copy2(src / name, d / name)
                    (d / 'production.mdp').write_text(base.replace('\nld-seed = %d\n' % c_queue[parent_id]['seeds']['production'], '\nld-seed = %d\n' % seed) + block[(cfg, arm)])
                    (d / 'index.ndx').write_text((src / 'index.ndx').read_text() + groups[cfg])
                    files = {name: sha(d / name) for name in sorted(INPUT_FILES + ('production.mdp', 'index.ndx'))}
                    need(all(files[name] == built['files'][name] for name in INPUT_FILES), 'copied input differs from the parent: ' + rid)
                    (d / 'BUILD.json').write_text(json.dumps(dict(
                        run_id=rid, expected_atoms=built['expected_atoms'], molecule_counts=built['molecule_counts'], species=built['species'],
                        net_formal_charge=built['net_formal_charge'], box_nm=built['box_nm'], files=files,
                        derived_from_parent=dict(run_id=parent_id, BUILD_sha256=sha(src / 'BUILD.json'), unchanged_files=sorted(INPUT_FILES), new_files=['index.ndx', 'production.mdp']),
                        intervention=arm, wall_force_constant_kJ_mol_nm2=K, production_ld_seed=seed, no_mdrun_called=True, production_tpr_not_built=True), indent=1) + '\n')
                    p = c_queue[parent_id]
                    row = dict(run_id=rid, arm='AA', role='production', configuration=p['configuration'], composition='X24Y08', n_WFD=24, n_WDF=8, batch=batch,
                               packing_replica=pk, N=32, Na=51, Cl=19, nominal_peptide_mM=p['nominal_peptide_mM'], expected_ns=600, species=p['species'],
                               species_order=p['species_order'], intervention=arm, parent_run_id=parent_id)
                    contract.append(row)
                    queue.append(dict(row, nsteps=300000000, temperature_K=p['temperature_K'], pressure_bar=p['pressure_bar'], peptide_atoms=p['peptide_atoms'],
                                      atoms_per_peptide=p['atoms_per_peptide'], seeds=dict(production=seed), parent_seeds=p['seeds'], input_dir='inputs/' + rid,
                                      preparation='taken from the parent run (EM, NVT, NPT); this run performs none', production_output_interval_ps=10, own_checkpoint_only=True))
    need(len(queue) == 24 and len(parents) == 12, 'scope')
    (PKG / 'contract').mkdir()
    (PKG / 'contract/RUNS.json').write_text(json.dumps(dict(
        schema='conf-intervention-AA24-runs-v1', design='CONF_INTERVENTION_WFDWDF_20261119/DESIGN_v0.4_2026-11-20.md (a label only; not frozen when this list was built)',
        compositions={'X24Y08': dict(n_WFD=24, n_WDF=8)}, site_residues={'WFD': [1, 2], 'WDF': [1, 3]}, runs=contract), indent=1) + '\n')
    (PKG / 'aa/QUEUE.json').write_text(json.dumps(dict(
        schema='conf-intervention-AA24-queue-v1', scope='RESTRAINED_HETERO_AA_WFD_WDF', namespace=NAMESPACE,
        seed_rule='int.from_bytes(sha256(namespace + run_id + "/production")[:8], "big") % 2147483646 + 1', runs_json_sha256=sha(PKG / 'contract/RUNS.json'),
        runtime_worker_sha256=PINS['aa/runtime_worker.py'], runner_sha256=PINS['aa/run_hetaa.py'], production_authorized=False, runs=queue), indent=1) + '\n')
    lanes = {}
    for cfg in CONFIGS:                                            # both arms in every lane; the two arms of one parent run at the same lane position
        for batch, pair in (('A', ('L1', 'L2')), ('B', ('L3', 'L4'))):
            for pk in (1, 2, 3):
                first, second = ('near', 'far') if pk % 2 else ('far', 'near')
                lanes.setdefault('%s-%s' % (cfg, pair[0]), []).append('ciaa__X24Y08__%s__%s__%s__p%d' % (cfg, first.upper(), batch, pk))
                lanes.setdefault('%s-%s' % (cfg, pair[1]), []).append('ciaa__X24Y08__%s__%s__%s__p%d' % (cfg, second.upper(), batch, pk))
    need(sorted(r for v in lanes.values() for r in v) == sorted(r['run_id'] for r in queue) and all(len(v) == 3 for v in lanes.values()) and len(lanes) == 8, 'lane layout')
    (PKG / 'contract/LANES.json').write_text(json.dumps(dict(schema='conf-intervention-lanes-v1', lanes=lanes), indent=1) + '\n')
    (PKG / 'contract/PARENTS.json').write_text(json.dumps(dict(schema='conf-intervention-parents-v1', parent_binding_sha256=BINDING_SHA, parents=parents), indent=1) + '\n')
    (PKG / 'contract/INTERVENTION.json').write_text(json.dumps(dict(
        schema='conf-intervention-operation-v1', coordinate='distance between the geometric centres of the ring heavy atoms of Trp (9) and Phe (6) of every WFD molecule',
        near=dict(upper_wall_nm=0.60), far=dict(lower_wall_nm=0.70, upper_wall_nm=0.95), wall='flat-bottom, harmonic outside', force_constant_kJ_mol_nm2=K,
        schedule=dict(upper_wall_on_r='target + (1.25 - target) * max(0, 1 - t/1000 ps)', ramp_ps=1000, start_nm=1.25, adaptation_until_ps=10000,
                      primary_window_ps=[10000, 300000], horizon_window_ps=[310000, 600000], far_lower_wall='0.70 nm from t = 0'),
        pull_block_source={'%s %s' % k: dict(file='pilot_r2/box/%s/md_%s_k%d.mdp' % (k[0], k[1], K), sha256=sha(R2 / 'box' / k[0] / ('md_%s_k%d.mdp' % (k[1], K))),
                                             pull_block_sha256=hashlib.sha256(v.encode()).hexdigest()) for k, v in sorted(block.items())},
        rehearsal=dict(inputs='pilot_r2/PILOT_R2_INPUTS.json', inputs_sha256=sha(R2 / 'PILOT_R2_INPUTS.json'),
                       review='ROOT_REVIEW/ROOT_DESIGN_REVIEW.md', review_sha256=sha(E / 'ROOT_REVIEW/ROOT_DESIGN_REVIEW.md')),
        choice_basis='severe out-of-bound share, pull energy and numerical health of the r2 rehearsal; no contact direction was read'), indent=1) + '\n')
    (PKG / 'driver').mkdir()
    for name in ('lane_driver.py', 'tpr_state.py', 'lane.sbatch', 'submit_lanes.sh'):
        shutil.copy2(HERE / 'driver_src' / name, PKG / 'driver' / name)
    (PKG / 'aa/MANIFEST.json').write_text(json.dumps(dict(files={p.relative_to(PKG / 'aa').as_posix(): sha(p) for p in sorted((PKG / 'aa').rglob('*'))
                                                                 if p.is_file() and p.name != 'MANIFEST.json'}), indent=1) + '\n')
    # whole-package checks and manifest (rules of the C assembly script)
    files, problems = [], []
    for p in sorted(PKG.rglob('*')):
        rel = p.relative_to(PKG).as_posix()
        if p.is_symlink():
            problems.append('symlink:' + rel)
        elif p.is_dir():
            if p.name == '__pycache__':
                problems.append('pycache:' + rel)
        elif p.name == '.DS_Store' or p.name.startswith('._') or p.suffix == '.pyc':
            problems.append('junk:' + rel)
        else:
            if p.suffix in ('.py', '.sh', '.sbatch', '.json'):
                text = p.read_text(errors='replace')
                if FORBIDDEN_TEXT.search(text):
                    problems.append('credential_marker:' + rel)
                if p.suffix == '.py':
                    compile(text, rel, 'exec')
                if p.suffix in ('.sh', '.sbatch') and subprocess.run(['bash', '-n', str(p)], capture_output=True).returncode:
                    problems.append('bash_syntax:' + rel)
                if p.suffix == '.json':
                    json.loads(text)
            files.append(rel)
    need(not problems, '; '.join(problems))
    (PKG / 'MANIFEST.sha256').write_text(''.join('%s  %s\n' % (sha(PKG / rel), rel) for rel in files))
    msha = sha(PKG / 'MANIFEST.sha256')
    out = HERE / ('CONF_INTERVENTION_package_%s.tgz' % msha[:8])
    with tarfile.open(out, 'w:gz') as tar:
        for rel in ['MANIFEST.sha256'] + files:
            tar.add(PKG / rel, arcname='package/' + rel, recursive=False)
    record = dict(manifest_sha256=msha, files=len(files), runs=len(queue), parents=len(parents), archive=out.name, archive_sha256=sha(out), archive_bytes=out.stat().st_size,
                  contract_sha256=sha(PKG / 'contract/RUNS.json'), builder_sha256=sha(__file__), force_constant=K,
                  note='local assembly only; nothing uploaded, nothing submitted; production needs the ROOT science lock and the author\'s authorisation')
    (HERE / 'PACKAGE_BUILD.json').write_text(json.dumps(record, indent=1, ensure_ascii=False) + '\n')
    print(json.dumps(record, ensure_ascii=False))


if __name__ == '__main__':
    main()
