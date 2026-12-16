#!/usr/bin/env python3
"""Portable source-only adapter to the original N600 G4 graph/R mathematics.

All six source/graph/null bindings close before decoding. No MD, retries,
new thresholds, edited legacy code or old trajectory reads.
"""
import argparse
import ast
import concurrent.futures
import datetime
import hashlib
import importlib.util
import json
import multiprocessing
import os
from pathlib import Path
import socket
import statistics
import struct
import sys
import time
import types

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
OLD_SHA = '792d0aebfaaaed016f7c1b11fbe94eecc8dc6b6ea5163e4869d183ac44704e67'
FUNCTIONS = ('require','site_layout','site_center_distances','compute_sites_frame','aggregate','scanner_namespace','emit','is_sha256','read_small','read_bound','stable','canonical','receipt_digest','boot_id','concentration_mM','parse_itp_atoms','aromatic_selection','parse_gro_prefix','gro_peptide_atoms','check_xtc_header','current_niceness','gro_composition','load_frozen_graph_code','sequence_graph','bind_graph','graph_frame_edges','site_partner_sets','crosslayer_frame','xsummarize','partner_keys_frame','isin_sorted','grid_runs','retention_invariant','retention_start','acc_new','acc_add','acc_out','retention_window','summarize','window_layer','lsummarize','decode_g4')
CONSTANTS = ('N','MODEL','MODEL_LABEL','SITE_TABLE','AA3','PKG_ROOT','CODE','CODE_LIST_SHA','RULE','GRAPH_INPUTS','NULL_0_60','NULL_CONTEXT_DIGEST','NULL_EVALUATION_DIGEST','LAGS_NS','N_STARTS','STRATA','MISSING','XTC_FRAMES','STEP_DELTA','TIME_DELTA_PS','LAST_STEP','LAST_PS','WANTED','QC_FRAME','WINDOW_SLICES','WINDOW_NS','SCAN_SOURCE','SCANNER_SHA','KERNEL_SHA')
ORDER = tuple(f'KWW_slo{i}_{a}' for i in (1,2,3) for a in ('H','HPRIME'))


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def identity(path):
    p = Path(path)
    need(p.is_absolute() and p.is_file() and not p.is_symlink(), 'regular_absolute_file:'+str(p))
    data = p.read_bytes()
    return {'path':str(p),'size':len(data),'sha256':sha(data)}


def load_pin(pin):
    p = Path(pin['path']); actual = identity(p)
    need(all(actual[k] == pin[k] for k in ('size','sha256')), 'source_SHA_or_size:'+str(p))
    return p


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def original_parts():
    raw = (HERE/'old_remote_program_m3.py').read_bytes()
    manifest = json.loads((HERE/'GRAPH_PACKAGE.json').read_bytes())
    for relative,pin in manifest['files'].items():
        r=Path(relative)
        need(not r.is_absolute() and '..'not in r.parts,'package_relative_member')
        load_pin(dict(path=str(HERE/r),**pin))
    need(sha(raw) == manifest['original_reader_sha256'] == OLD_SHA, 'original_reader_changed')
    source = raw.decode(); tree = ast.parse(source)
    fs = {n.name:ast.get_source_segment(source,n) for n in tree.body if isinstance(n,ast.FunctionDef)}
    values = {}
    for n in tree.body:
        if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id in CONSTANTS:
            values[n.targets[0].id] = ast.literal_eval(n.value)
    need(set(values)==set(CONSTANTS), 'exact_original_constants')
    need(all(sha(fs[n].encode())==manifest['original_function_sha256'][n] for n in FUNCTIONS), 'function_text_SHA_changed')
    need(all(sha(json.dumps(values[n],sort_keys=True,separators=(',',':'),ensure_ascii=False).encode())==manifest['original_constant_sha256'][n] for n in CONSTANTS), 'constant_value_SHA_changed')
    return fs, values, manifest


def load_math(*, xdr=False):
    import numpy as np
    from scipy.spatial import cKDTree
    fs, values, manifest = original_parts()
    inventory = json.loads((HERE/'ASSET_INVENTORY.json').read_bytes())
    mapping = {r['path']:dict(path=str(HERE/r['package_relpath']),size=r['size'],sha256=r['sha256']) for r in inventory['rows']}
    for r in mapping.values():
        load_pin(r)
    # Only file locators change. Their old SHA/size and original paths remain
    # in ASSET_INVENTORY; no null/context content or module byte is edited.
    values['CODE'] = [mapping[r['path']] for r in values['CODE']]
    values['PKG_ROOT'] = str(HERE/'graph_pkg')
    values['NULL_0_60'] = {k:mapping[r['path']] for k,r in values['NULL_0_60'].items()}
    values['GRAPH_INPUTS'] = {s:{k:mapping[r['path']] for k,r in d.items()} for s,d in values['GRAPH_INPUTS'].items()}
    ns = types.ModuleType('frozen_G4_N600_graph_R')
    ns.__dict__.update(Path=Path,np=np,cKDTree=cKDTree,hashlib=hashlib,json=json,os=os,sys=sys,datetime=datetime,time=time,struct=struct,socket=socket,statistics=statistics,**values)
    exec(compile('\n\n'.join(fs[n] for n in FUNCTIONS),'<unchanged-original-G4-graph-R-functions>','exec'),ns.__dict__)
    if xdr:
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        ns.XTCFile = XTCFile
    return ns


def basic_adapter(plan):
    p = load_pin(plan['basic_reader'])
    candidate = load_pin(plan['basic_candidate'])
    frozen = load_pin(plan['basic_frozen_source'])
    need(p.parent==candidate.parent==frozen.parent, 'one_bound_basic_package')
    return module(p,'bound_g4hh_basic_source_adapter')


def bind_all(plan):
    need(plan.get('schema')=='g4hh-graph-R-source-plan-v1' and plan.get('run_ids')==list(ORDER), 'exact_six_source_plan')
    need(socket.gethostname()==plan['host'] and Path('/proc/sys/kernel/random/boot_id').read_text().strip()==plan['boot_id'], 'actual_host_boot')
    load_pin(plan['technical_acceptance'])
    tech = json.loads(Path(plan['technical_acceptance']['path']).read_bytes())
    need(tech.get('status')=='INDEPENDENT_G4HH_TECHNICAL_6_ACCEPTED_SCIENCE_PENDING' and tech.get('n_runs')==6, 'independent_technical_acceptance_required')
    control = load_pin(plan['old_graph_positive_control'])
    need(identity(control)['sha256']=='c111ae8d8c155e8d3f509c978043763ce2feb14d7298cb8df7984ee0c919d9df', 'accepted_old_graph_positive_control_SHA')
    source = load_pin(plan['source_manifest'])
    base_readout = load_pin(plan['base_readout'])
    base = {}
    for line in base_readout.read_text().splitlines():
        r = json.loads(line)
        if r.get('event')=='RUN_READOUT_COMPLETE':
            q=r['result']; need(q['run'] not in base, 'duplicate_base_run'); base[q['run']]=q
    need(set(base)==set(ORDER), 'complete_basic_six_before_graph_layer')
    admission=load_pin(plan['base_acceptance'])
    accepted=json.loads(admission.read_bytes())
    need(accepted.get('status')=='INDEPENDENT_G4HH_BASE_SITE_SCIENCE_ACCEPTED' and accepted.get('n_new_runs')==6
         and accepted.get('readout_sha256')==identity(base_readout)['sha256'] and accepted.get('all_release_holds')==0,
         'independent_basic_six_admission')
    R = basic_adapter(plan)
    _, bound, _ = R.bind_sources(source)
    k = load_math()
    G = k.load_frozen_graph_code(k.CODE)
    prepared=[]
    for row, ident, info, select, gro in bound:
        rid=row['run']
        need(base[rid]['source_identity']==ident, 'same_current_basic_source:'+rid)
        b = dict(row,sequence='KWW',dir=str(Path(ident['itp']['path']).parent),itp=ident['itp'])
        graph,gident = k.bind_graph(b,G,info,ident)
        prepared.append((row,ident,info,select,gro,graph,gident,base[rid]))
    need(len(prepared)==6, 'all_graph_bindings_before_first_decode')
    return prepared


def assert_base_regression(record, layers, qc, hid, rid):
    need(record['base_layers']==layers, 'graph_layer_O_d_A_U_or_windows_ne_basic')
    need(record['frame_identity_digest']==hid and record['frame_result_digest']==rid, 'same_decoded_frames_and_basic_math_digest')
    need(record['final_xtc_vs_GRO_qc']==qc, 'same_terminal_frame_QC')


def one(item):
    need(os.nice(0)>=19, 'child_nice19')
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        need(os.environ.get(key)=='1', 'one_thread:'+key)
    row,ident,info,select,gro,graph,gident,base = item
    k=load_math(xdr=True); G=k.load_frozen_graph_code(k.CODE)
    scan,layers,qc,hid,rid,x=k.decode_g4(ident['xtc']['path'],ident['xtc'],info['natoms'],select,(5,5),gro,info['n_solute'],15,graph,G)
    assert_base_regression(base,layers,qc,hid,rid)
    return {'run':row['run'],'sequence':'KWW','arm':row['arm'],'common_id':row['common_id'],'replicate':row['common_id'].split('_')[1],
            'source_identity':ident,'layers':layers,'base_layers':layers,'xtc_scan':scan,'frame_identity_digest':hid,'frame_result_digest':rid,
            'final_xtc_vs_GRO_qc':qc,'read_release_hold':qc['agreement_within_0_002nm'] is not True,
            'crosslayer':x['crosslayer'],'largest_component':x['largest_component'],'partner_retention':x['retention'],
            'aromatic_partner_degree_2EA_over_N':x['EA_degree'],'crosslayer_frame_digest':x['frame_digest'],'first_paper_graph':gident,
            'timing':x['timing'],'basic_same_frame_O_d_A_U_exact_regression':True,'formal_science_admitted':False}


def main():
    p=argparse.ArgumentParser();p.add_argument('--plan',required=True);p.add_argument('--dry-output');p.add_argument('--GO');p.add_argument('--output');a=p.parse_args()
    plan=json.loads(Path(a.plan).read_bytes());prepared=bind_all(plan)
    if a.dry_output:
        result={'status':'ALL_SIX_GRAPH_R_SOURCE_DRY_PASS_NO_DECODE','n_runs':6,'source_plan':identity(a.plan),'package':identity(HERE/'GRAPH_PACKAGE.json'),'function_count':len(FUNCTIONS),'N':600,'lags_ns':[1,3,10,30,100],'no_trajectory_decode':True,'graph_bindings':[r[6] for r in prepared]}
        with Path(a.dry_output).open('x') as f:json.dump(result,f,sort_keys=True,indent=2);f.write('\n')
        print(json.dumps(result,sort_keys=True));return
    need(a.GO and a.output, 'READ_GO_and_fresh_output_required')
    go_path=Path(a.GO);go=json.loads(go_path.read_bytes())
    need(go_path.stat().st_mode&0o222==0, 'READ_GO_readonly')
    expected={'schema':'g4hh-graph-R-six-read-go-v1','authorized_by':'Codex (/root)','source_plan_sha256':identity(a.plan)['sha256'],
              'package_manifest_sha256':identity(HERE/'GRAPH_PACKAGE.json')['sha256'],'reader_sha256':identity(__file__)['sha256'],
              'read_before_sha256':identity(HERE/'READ_BEFORE_GRAPH_R.md')['sha256'],
              'run_ids':list(ORDER),'parallel_processes':6,'threads_per_process':1,'new_MD_authorized':False,'automatic_retry':False}
    need(all(go.get(k)==v for k,v in expected.items()), 'exact_ROOT_graph_R_READ_GO')
    dry=load_pin(go['source_DRY']);need(json.loads(dry.read_bytes()).get('status')=='ALL_SIX_GRAPH_R_SOURCE_DRY_PASS_NO_DECODE', 'successful_no_decode_DRY')
    need(os.nice(0)>=19, 'nice19_required')
    out=Path(a.output);out.mkdir(exist_ok=False);print(json.dumps({'event':'READOUT_START','n_runs':6,'layer':'qualified_graph_and_identity_R','parallel_processes':6}),flush=True)
    results=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=6,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(one,r):r[0]['run'] for r in prepared}
        for f in concurrent.futures.as_completed(futures):
            r=f.result();results.append(r)
            with(out/(r['run']+'.json')).open('x')as stream:json.dump(r,stream,sort_keys=True);stream.write('\n')
            print(json.dumps({'event':'RUN_READOUT_COMPLETE','run':r['run'],'completed':len(results)}),flush=True)
    results.sort(key=lambda r:ORDER.index(r['run']))
    with(out/'readout.jsonl').open('x')as stream:
        for r in results:stream.write(json.dumps({'event':'RUN_READOUT_COMPLETE','result':r},sort_keys=True)+'\n')
    import graph_R_tables as T
    tables=T.build_tables({r['run']:r for r in results},T.old_records(load_pin(plan['old_reference_readout'])))
    with(out/'FOUR_ARM_GRAPH_R_TABLES.json').open('x')as stream:json.dump(tables,stream,sort_keys=True,indent=2);stream.write('\n')
    final={'status':'G4HH_GRAPH_R_SIX_READ_COMPLETE_NOT_INDEPENDENT_ADMISSION','n_runs':6,'release_holds':[r['run']for r in results if r['read_release_hold']],
           'readout':identity(out/'readout.jsonl'),'tables':identity(out/'FOUR_ARM_GRAPH_R_TABLES.json'),'source_plan':identity(a.plan),'READ_GO':identity(a.GO),
           'original_graph_R_functions_byte_identical':True,'same_frame_basic_regression_six':True,'new_MD':False,'formal_science_admitted':False}
    with(out/'FINAL.json').open('x')as stream:json.dump(final,stream,sort_keys=True,indent=2);stream.write('\n')
    print(json.dumps(final,sort_keys=True),flush=True)


if __name__=='__main__':
    main()
