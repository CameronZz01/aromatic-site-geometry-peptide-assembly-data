#!/usr/bin/env python3
"""Render the unchanged formal low readout for 132 planned runs. No SSH or reads."""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path

from prepare_local import D, WORK, pinned_module, require
from scope import COHORTS
from native_production_draft import OUT as SOURCE_DRAFT
from production_draft import LEDGER_SHA, FACTS_SHA, read_json_pin

BASE=D/'second_paper_penta5x_readout_payload_20261004_final.py'
BASE_SHA='7b05fedcf65b87e4f17dcb0bd09e4228d17e8f2aed2c8c40d8147b8bc1ea15ef'
OUT=WORK/'main_readout_draft_v0_3'
READ_BEFORE=WORK/'MAIN_READER_READ_BEFORE_FROZEN_20261007.md'
READ_BEFORE_SHA='9a503d2cf06795f0f239fe21b4a3f91b9721c55c687e4aa3d11c6fe07fb4cf3b'
ROUTES={'M2A':'m2.1','M2B':'xb2','M3A':'xb1n','M3B':'bj1'}
XB2_HOST='<node-host>'  # root live snapshot 2026-10-07 00:36Z; refresh before use


def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build():
    ledger=read_json_pin(WORK/'seed_ledger.json',LEDGER_SHA)
    real=read_json_pin(WORK/'real_topology_facts.json',FACTS_SHA)
    source_manifest=json.loads((SOURCE_DRAFT/'production_draft_manifest.json').read_bytes())
    for rel,pin in source_manifest['products'].items():
        require(sha(SOURCE_DRAFT/rel)==pin,'main_reader_production_source_drift:'+rel)
    products,programs,gateplans={},[],[]
    note_sha=sha(READ_BEFORE); require(note_sha==READ_BEFORE_SHA,'frozen_scientific_contract_drift')
    for cohort,cfg in COHORTS.items():
        mod=pinned_module(BASE,BASE_SHA,'native_'+cohort+'_formal_readout_base')
        main=json.loads((SOURCE_DRAFT/cohort/'seed'/(cohort+'_seed_manifest.json')).read_bytes())
        side=json.loads((SOURCE_DRAFT/cohort/'seed'/(cohort+'_m2_low_seed_manifest.json')).read_bytes())
        mod.DIGEST={'M2':side['manifest_digest'],'M3':main['manifest_digest']}
        mod.SEQS=cfg['sequences']; mod.ARMS=tuple(sorted(main['arms']))
        mod.HOSTS['xb2']=XB2_HOST
        arm_node={a:ROUTES[a[:2]+a[-1]] for a in mod.ARMS}; mod.set_arm_node(arm_node)
        rows={r['sequence']:r for r in real['rows'] if r['cohort']==cohort}
        mod.BEADS={m:{s:len(r['M2' if m=='M2' else 'M3_adapted']['atoms']) for s,r in rows.items()} for m in ('M2','M3')}
        mod.MASS_EXPECTED={m:{s:r['M2' if m=='M2' else 'M3_adapted']['model_mass'] for s,r in rows.items()} for m in ('M2','M3')}
        mod.CHARGE={s:r['M2']['summary']['net_charge'] for s,r in rows.items()}
        definitions=mod.definitions()
        definitions.update(kind='Second-paper '+cohort+' low E planned readout; real ITP sites regressed; no adopted reader or science result',
                           sites='Exact residue->site indices and W virtual-site masses are bound in reader_site_draft.json; slot0=N-side aromatic residue',
                           concentration='Per-frame molecular c uses actual N=600 and volume; derived factors 2, len(sequence), actual ITP/TPR bead count; mass c*M/1000 from actual production TPR',
                           reading='MAIN_READER_READ_BEFORE_FROZEN_20261007.md fixed contrasts and unpaired migration; families/windows/models separate; no R, network, causal or lifetime output from this main payload',
                           contract_sha256=note_sha)
        mod.definitions=lambda d=definitions:d
        for arm in mod.ARMS:
            model,node,half=arm[:2],arm_node[arm],arm[-1]
            binds=[]
            selected=[r for r in ledger['rows'] if r['arm']==arm]
            for row in selected:
                seq,rep=row['sequence'],row['replicate']
                run_id=row['run_id']; rel=row['physical_dir']
                if model=='M2':
                    prep=[r for r in side['rows'] if (r['arm'],r['sequence'],r['replicate'])==(arm,seq,rep)]
                    require(len(prep)==1 and prep[0]['analysis_run_id']==run_id and prep[0]['seeds']==row['seeds'],'readout_sidecar_identity_ne')
                    run_id=prep[0]['run_id']; rel=arm+'/'+rel
                rr='<node>/second_paper_'+cohort+'_'+model.lower()+'_runs_low_v0_1'
                binds.append({'run':seq+'_'+rep,'run_id':run_id,'analysis_run_id':row['run_id'],'sequence':seq,
                              'replicate':rep,'arm':arm,'half':half,'physical_dir':row['physical_dir'],'dir':rr+'/'+rel,
                              'seeds':row['seeds'],'site_counts':mod.expected_site_counts(seq,model)})
            require(len(binds)==len(cfg['sequences'])*3,'readout_arm_count_ne')
            extra={'DECLARATION_SHA':note_sha,'SCOPE':cohort.upper()+'_'+arm+'_'+node.upper()+'_LOW_E_DRAFT'}
            full=mod.build(node,binds,extra); dry=mod.build(node,binds,extra,dry=True)
            compile(full,cohort+'/'+node+'/full','exec'); compile(dry,cohort+'/'+node+'/dry','exec')
            # The body after the constants is the original low kernel/scanner/remote code.
            # All adapted content is constants, the existing length guard or definitions.
            require(full.endswith(mod.LOW['REMOTE_DECODE']+mod.LOW['REMOTE_MAIN']),'main_readout_remote_tail_changed')
            require(dry.endswith(mod.LOW['REMOTE_DRY']),'main_readout_dry_tail_changed')
            stem=cohort+'/'+node
            products[stem+'/remote_program_DRAFT.py']=full.encode()
            products[stem+'/remote_dry_DRAFT.py']=dry.encode()
            programs.append({'cohort':cohort,'node':node,'host':mod.NODES[node]['host'],'arm':arm,'model':model,
                             'n_runs':len(binds),'bindings':binds,'concentration_facts':[mod.concentration_facts(b,model) for b in binds],
                             'full_program_sha256':hashlib.sha256(full.encode()).hexdigest(),'dry_program_sha256':hashlib.sha256(dry.encode()).hexdigest(),
                             'requires_fresh_node_host_binding':True,'actual_runtime_TPR_GRO_XTC_receipts_bound':False})
            first=[b for b in binds if b['replicate']==('r1' if half=='A' else 'r4')]
            require(len(first)==len(cfg['sequences']),'first_wave_not_each_sequence')
            listpath='<node>/second_paper_'+cohort+'_launch_v0_1/'+arm+'.wave1.txt'
            src='<node>/second_paper_'+cohort+'_source_v0_2'
            receipt='<node>/second_paper_'+cohort+'_launch_v0_1/'+arm+'.wave1.actual_md_TPR.json'
            gateplans.append({'cohort':cohort,'node':node,'arm':arm,'sequences':list(cfg['sequences']),
                              'required_actual_md_tprs':[b['dir']+'/md.tpr' for b in first],
                              'argv':['<node>/envs/wp2-analysis-20260919-v1/bin/python','-B',src+'/bin/'+cohort+'_tpr_check.py',
                                      '--pipeline',model,'--runs-list',listpath,'--tpr-name','md.tpr','--sequences',','.join(cfg['sequences']),'--out',receipt],
                              'all_sequences_own_full_TPR_required':True,'qualification_does_not_replace_wave_gate':True})
    require(sum(p['n_runs'] for p in programs)==132 and len(programs)==len(gateplans)==12,'readout_scope_total_ne')
    candidate={'schema':'second-paper-tetra-extra-hepta-main-readout-draft-v0.1',
               'status':'LOCAL_132_RUN_FORMAL_LOW_READER_DRAFT_NOT_ADOPTABLE_NOT_EXECUTED',
               'formal_payload_sha256':BASE_SHA,'main_ledger_sha256':LEDGER_SHA,'real_topology_facts_sha256':FACTS_SHA,
               'source_draft_manifest_sha256':sha(SOURCE_DRAFT/'production_draft_manifest.json'),'read_before_sha256':note_sha,
               'scientific_read_before_frozen':True,'real_ITP_site_regression_sha256':sha(WORK/'reader_site_draft.json'),
               'programs':programs,'first_wave_full_TPR_gates':gateplans,'science_values_read':False,'reader_frozen':False,
               'production_authorized':False,'pending':['actual production TPR/GRO/XTC/receipt identity binding',
                'full fixed new-contrast and old-reference judge','real trajectory dry before adoption','named reader authorization'],
               'products':{k:hashlib.sha256(v).hexdigest() for k,v in sorted(products.items())}}
    products['candidate_DRAFT.json']=json.dumps(candidate,ensure_ascii=False,sort_keys=True,indent=1).encode()+b'\n'
    return products,candidate


def main():
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--write',action='store_true'); a=ap.parse_args()
    products,candidate=build()
    if a.write:
        require(not OUT.exists(),'main_reader_draft_existing_root_refuse'); OUT.mkdir()
        for rel,raw in products.items():
            p=OUT/rel; p.parent.mkdir(parents=True,exist_ok=True)
            fd=os.open(p,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o444)
            with os.fdopen(fd,'wb') as fh: fh.write(raw)
    print(json.dumps({'status':candidate['status'],'n_bindings':sum(p['n_runs'] for p in candidate['programs']),
                      'n_full_programs':len(candidate['programs']),'n_first_wave_TPR_gates':len(candidate['first_wave_full_TPR_gates']),'written':a.write}))


if __name__=='__main__': main()
