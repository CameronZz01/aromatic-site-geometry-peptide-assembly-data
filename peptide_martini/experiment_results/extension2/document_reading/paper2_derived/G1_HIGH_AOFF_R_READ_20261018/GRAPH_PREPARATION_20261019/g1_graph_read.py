#!/usr/bin/env python3
"""G1 original A/OFF18 graph supplement; frozen coordinate/graph math, no MD."""
import argparse
import ast
import concurrent.futures
import datetime
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import resource
import socket
import statistics
import struct
import sys
import time
import types

HERE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(HERE/'base'))
import g1_r_read as BASE

N=1200
RULE='bead_disjoint_matching_ge_2'
SEQUENCES=('KFF','FKF','FFK')
ORDER=BASE.ORDER
FUNCTIONS=('is_sha256','read_bound','load_frozen_graph_code','graph_frame_edges','crosslayer_frame','xsummarize','lsummarize')
need=BASE.need
identity=BASE.identity
sha=BASE.sha
atomic_json=BASE.atomic_json
emit=BASE.emit


def canonical(value):
    return json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()


def pin_file(pin):
    path=HERE/pin['relpath'];raw=path.read_bytes()
    need(not path.is_symlink()and len(raw)==pin['size']and sha(raw)==pin['sha256'],'asset_drift:'+pin['relpath'])
    return raw


def load_graph_math(*,xdr=False):
    import numpy as np
    from scipy.spatial import cKDTree
    manifest=json.loads((HERE/'ASSETS.json').read_bytes())
    need(manifest['N']==1200 and manifest['H6_included']is False,'N1200_AOFF18_only')
    for pin in manifest['files'].values():pin_file(pin)
    k,r=BASE.load_math(xdr)
    old=(HERE/'base/old_g4_reader.py').read_text()
    functions={n.name:ast.get_source_segment(old,n)for n in ast.parse(old).body if isinstance(n,ast.FunctionDef)}
    for name in FUNCTIONS:
        need(sha(functions[name].encode())==manifest['old_G4_function_sha256'][name],'original_graph_function:'+name)
    code=[dict(path=str(HERE/p['relpath']),size=p['size'],sha256=p['sha256'])for p in manifest['code']]
    q=types.ModuleType('original_graph_functions_N1200')
    q.__dict__.update(vars(k))
    q.__dict__.update(N=N,MODEL='M3',RULE=RULE,sys=sys,datetime=datetime,socket=socket,statistics=statistics,
                      site_partner_sets=r.site_partner_sets,PKG_ROOT=str(HERE/'graph_pkg'),CODE=code)
    exec(compile('\n\n'.join(functions[n]for n in FUNCTIONS),'<unchanged_G4_graph_functions_N1200>','exec'),q.__dict__)
    G=q.load_frozen_graph_code(code)
    return k,q,G,manifest


def replay_original_null(G,manifest):
    receipt=json.loads(pin_file(manifest['files']['inputs/common_null_formal_receipt.json']))
    need(receipt['status']=='M3_COMMON_NULL_PASS'and receipt['formal_common_null_pass']is True
         and receipt['source_authenticated']is True and receipt['P_assoc_enabled']is True
         and receipt['analysis_graph_rule']==RULE and receipt['samples_per_sequence']==1000
         and receipt['sequences']==38,'original_common_null_not_formal_PASS')
    rows=[json.loads(line)for line in pin_file(manifest['files']['inputs/actual_null_outcome_manifest.jsonl']).splitlines()]
    need(len(rows)==38000 and receipt['outcome_manifest_rows']==38000,'original_null_rows38000')
    grouped={s:{'samples':[]}for s in receipt['virtual_site_normalization']['binding_by_sequence']}
    boxes={s:{}for s in grouped}
    for row in rows:
        need(sha(canonical({k:v for k,v in row.items()if k!='item_digest'}))==row['item_digest'],'null_item_digest')
        s=row['sequence'];need(s in grouped,'null_sequence')
        rep=row['box_replicate'];old=boxes[s].setdefault(rep,row['box_row_digest'])
        need(old==row['box_row_digest'],'null_own_box_digest_changed')
        grouped[s]['samples'].append(row)
    evaluated=G['null'].EVALUATOR.run_actual_null_final_evaluation(grouped,boxes)
    need(evaluated['evaluation_digest']==receipt['evaluation_digest'],'original_evaluation_digest_exact')
    return receipt,{'rows_replayed':len(rows),'evaluation_digest':evaluated['evaluation_digest'],
                    'rule':evaluated['analysis_graph_rule'],'existing_null_only':True,
                    'generation_authority_chain_revalidated':False}


def graph_registry(G,manifest,receipt,seq):
    files=manifest['files'];pin=lambda key:dict(path=str(HERE/files[key]['relpath']),size=files[key]['size'],sha256=files[key]['sha256'])
    native=pin(f'inputs/{seq}_native.itp');adapted=pin(f'inputs/{seq}_A.itp');ff=pin('inputs/martini_v3.0.0.itp')
    reg=G['mass'].build_registry_from_itp(native,adapted,ff,sequence=seq,model='M3',n_molecules=N,molecule_name='PEP_0')
    original=json.loads(pin_file(files['inputs/registry.json']))[seq]
    need(reg['beads']==original['beads'],'original_N1200_registry_beads_exact:'+seq)
    binding=receipt['virtual_site_normalization']['binding_by_sequence'][seq]
    need(binding['sequence']==seq and binding['n_molecules']==N and binding['beads_per_molecule']==11
         and binding['native_itp_sha256']==native['sha256']and binding['registry_json_sha256']==files['inputs/registry.json']['sha256']
         and binding['virtual_sites_per_molecule']==0,'original_null_sequence_binding:'+seq)
    topology=G['topology'].derive_itp_topology(pin_file(files[f'inputs/{seq}_native.itp']),reg['beads'])
    # The original normalizer binds the exact derived topology object; the support
    # receipt separately hashes its physical edges and virtual-site recipes.
    support=G['gates'].compute_support_from_itp(topology['bonded_edges'],[20.,20.,20.],11,virtual_sites=topology['virtual_sites'])
    need(sha(canonical(topology))==binding['topology_digest'],'original_null_topology_digest:'+seq)
    return {'registry':{k:reg[k]for k in ('beads','n_molecules','registry_digest','model_variant')},
            'nb':11,'topology':topology,'rule':RULE},dict(sequence=seq,registry_digest=reg['registry_digest'],
            native_itp=native,adapted_itp=adapted,topology_digest=binding['topology_digest'],
            support_topology_digest=support['topology_digest'],
            support_kind=support['support_kind'],null_binding=binding)


def compare_actual_topology(G,graph,old):
    raw=Path(old['source_identity']['itp']['path']).read_bytes()
    # All identities, bonded edges and virtual-site recipes stay exact across A/OFF.
    template=G['mass'].PAIR.parse_itp_text(raw.decode(),molecule_name='PEP_0')
    need(template['bpm']==11,'actual_ITP11')
    rows=G['mass'].OLD_REGISTRY._native_itp_atom_rows(raw.decode())
    reference=G['mass'].OLD_REGISTRY._native_itp_atom_rows((HERE/f"inputs/{old['sequence']}_A.itp").read_text())
    need(rows==reference,'actual_A_OFF_atom_rows_exact')
    # Derive against native names: adapted Q4/SC4 types are projected back to native columns only.
    native_raw=(HERE/f"inputs/{old['sequence']}_native.itp").read_bytes()
    sections=G['topology'].parse_native_itp(raw)
    expected=G['topology'].parse_native_itp((HERE/f"inputs/{old['sequence']}_A.itp").read_bytes())
    need(set(sections)==set(expected),'actual_A_OFF_ITP_sections')
    for name in sections:
        if name!='dihedrals':need(sections[name]==expected[name],'actual_non_dihedral_section:'+name)
    need(G['topology'].derive_itp_topology(native_raw,graph['registry']['beads'])==graph['topology'],'actual_reconstruction_topology_exact')
    # Frozen zeroing is checked against the already byte-bound baseline: no ad-hoc H arm enters here.
    need(old['arm']in ('A','OFF')and old['run']in ORDER,'original_AOFF_scope')


def local_dry():
    k,q,G,m=load_graph_math();receipt,null=replay_original_null(G,m)
    graphs={s:graph_registry(G,m,receipt,s)[1]for s in SEQUENCES}
    return {'status':'LOCAL_SMALL_ASSETS_AND_ORIGINAL_N1200_NULL_PASS_NO_TARGET_DECODE',
            'N':N,'run_ids':list(ORDER),'null':null,'graph_registry':graphs,'H6_included':False,
            'target_trajectory_decode':False,'remote_source_DRY':False,
            'assets':identity(HERE/'ASSETS.json')}


def prepare_remote(plan):
    k,q,G,m=load_graph_math();receipt,null=replay_original_null(G,m)
    graphs={s:graph_registry(G,m,receipt,s)for s in SEQUENCES}
    prepared=BASE.bind_sources(plan)
    for old,select,gro,mapping in prepared:compare_actual_topology(G,graphs[old['sequence']][0],old)
    return prepared,{'status':'G1_GRAPH18_ALL_NATIVE_SOURCES_DRY_PASS_NO_DECODE','N':N,'run_ids':list(ORDER),
                     'source_plan':identity(plan['_path'])if '_path'in plan else None,
                     'null':null,'registry':{s:v[1]for s,v in graphs.items()},'target_trajectory_decode':False}


def summarize(k,q,rows,groups):
    out={}
    for window,(a,z)in k.WINDOW_SLICES.items():
        def unit(a,z):
            return {'crosslayer':q.xsummarize([r['crosslayer']for r in rows[a:z]],groups[a:z]),
                    'association_graph':q.lsummarize(rows[a:z])}
        out[window]=unit(a,z)
        out[window]['blocks']=[unit(j,j+50)for j in range(a,z,50)]
    return out


def one(item,output):
    need(os.nice(0)>=19,'nice19')
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        need(os.environ.get(name)=='1','one_CPU_thread:'+name)
    start=time.monotonic();cpu=time.process_time();old,select,gro,mapping=item;rid=old['run']
    k,q,G,m=load_graph_math(xdr=True);receipt,_=replay_original_null(G,m)
    graph,graph_id=graph_registry(G,m,receipt,old['sequence']);compare_actual_topology(G,graph,old)
    current={};original_xdr=k.XTCFile;original_sites=k.compute_sites_frame;original_evaluate=G['null'].evaluate_graph_frame
    rows=[];groups=[];arrays={}
    class CaptureXTC:
        def __init__(self,*a,**kw):self.xdr=original_xdr(*a,**kw)
        def __enter__(self):self.xdr.__enter__();return self
        def __exit__(self,*a):return self.xdr.__exit__(*a)
        def _bytes_seek(self,*a):return self.xdr._bytes_seek(*a)
        def read(self):
            value=self.xdr.read();current['frame']=value;return value
    def captured_evaluate(*a,**kw):
        value=original_evaluate(*a,**kw);current['graph']=value;return value
    def capture(coords,box,n,counts,cutoff):
        value=original_sites(coords,box,n,counts,cutoff)
        frame=current['frame']
        if float(frame.time)<350000.:
            need(float(frame.time)==500.+1000.*len(rows),'graph_grid_exact')
            P,lcc,edges=q.graph_frame_edges(G,graph,k.np.asarray(frame.x,dtype=float),k.np.asarray(frame.box,dtype=float))
            cross,group=q.crosslayer_frame(coords,box,counts,value,edges)
            evidence=current['graph']['edges'];i=len(rows)
            edge_rows=[(int(e['u'][1:])-1,int(e['v'][1:])-1,*e['corrected_shift'])for e in evidence]
            arrays[f'g_{i}']=k.np.asarray(edge_rows,dtype=k.np.int64).reshape(-1,5)
            _,ea,_=q.site_partner_sets(coords,box,N,counts)
            arrays[f'a_{i}']=k.np.asarray(sorted(ea),dtype=k.np.int64).reshape(-1,2)
            arrays[f'unpartnered_{i}']=k.np.asarray(sorted(group['unpartnered']),dtype=k.np.int64)
            arrays[f'partnered_{i}']=k.np.asarray(sorted(group['partnered']),dtype=k.np.int64)
            rows.append({'logical_time_ps':float(frame.time),'P':P,'lcc':lcc,'crosslayer':cross});groups.append(group)
        return value
    k.XTCFile=CaptureXTC;k.compute_sites_frame=capture;G['null'].evaluate_graph_frame=captured_evaluate
    ident=old['source_identity']
    try:
        scan,layers,qc,hid,digest,bs=k.decode_az(ident['xtc']['path'],ident['xtc'],old['natoms'],select,(3,3),gro,13200,11,mapping)
    finally:
        G['null'].evaluate_graph_frame=original_evaluate
    BASE.regression(old,layers,qc,hid,digest,bs);need(len(rows)==350,'graph350_frames')
    out=Path(output);edgefile=out/(rid+'.graph_edges.npz');attempt=0
    while edgefile.exists():
        attempt+=1;edgefile=out/(rid+f'.graph_edges.retry{attempt:02}.npz')
    with edgefile.open('xb')as handle:k.np.savez_compressed(handle,**arrays)
    result={key:old[key]for key in ('run','sequence','arm','replicate','common_id','model','source_identity')}
    result.update(status='G1_GRAPH18_COMPLETE_PENDING_INDEPENDENT_ADMISSION',N=N,graph_source=graph_id,
                  exact_original_basic_and_BS_regression=True,base_layers=layers,xtc_scan=scan,
                  frame_identity_digest=hid,frame_result_digest=digest,final_xtc_vs_GRO_qc=qc,
                  graph_frames=rows,graph_layers=summarize(k,q,rows,groups),integer_edges=identity(edgefile),
                  new_MD=False,H6_included=False,runtime={'wall_seconds':time.monotonic()-start,
                  'cpu_seconds':time.process_time()-cpu,'maxrss_native':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    atomic_json(out/(rid+'.json'),result);return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--local-dry');p.add_argument('--plan');p.add_argument('--dry-output')
    p.add_argument('--GO');p.add_argument('--output');a=p.parse_args()
    if a.local_dry:
        value=local_dry();atomic_json(a.local_dry,value);emit(value);return
    need(a.plan,'source_plan_required');plan=json.loads(Path(a.plan).read_bytes());plan['_path']=a.plan
    prepared,dry=prepare_remote(plan)
    if a.dry_output:atomic_json(a.dry_output,dry);emit(dry);return
    need(a.GO and a.output,'independent_graph_READ_GO_required')
    go=json.loads(Path(a.GO).read_bytes());need(Path(a.GO).stat().st_mode&0o222==0,'readonly_ROOT_graph_GO')
    expected={'schema':'G1-N1200-graph18-read-go-v1','authorized_by':'Codex (/root)',
              'run_ids':list(ORDER),'N':1200,'H6_included':False,'new_MD':False,
              'source_plan_sha256':identity(a.plan)['sha256'],'assets_sha256':identity(HERE/'ASSETS.json')['sha256'],
              'reader_sha256':identity(__file__)['sha256'],'auditor_sha256':identity(HERE/'g1_graph_audit.py')['sha256'],
              'read_before_sha256':identity(HERE/'README.md')['sha256'],
              'inherit_original_N1200_null':True,'calibration_not_regenerated':True,'workers':4,'threads_per_process':1}
    need(all(go.get(k)==v for k,v in expected.items()),'exact_ROOT_graph18_GO')
    need(identity(go['source_DRY']['path'])==go['source_DRY'],'source_DRY_pin')
    prior=json.loads(Path(go['source_DRY']['path']).read_bytes())
    need(prior==dry,'all18_native_DRY_exact')
    need(os.nice(0)>=19,'parent_nice19');out=Path(a.output);out.mkdir(exist_ok=True)
    context={'GO':identity(a.GO),'source_plan':identity(a.plan),'run_ids':list(ORDER)}
    if(out/'RUN_CONTEXT.json').exists():need(json.loads((out/'RUN_CONTEXT.json').read_bytes())==context,'resume_context_exact')
    else:atomic_json(out/'RUN_CONTEXT.json',context)
    emit({'event':'G1_GRAPH18_START_OR_RESUME','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'pid':os.getpid(),'N':N,'workers':4})
    import g1_graph_audit as audit
    results=[];pending=[];failures=[]
    for item in prepared:
        rid=item[0]['run'];completed=out/(rid+'.json')
        if completed.exists():
            audit.audit_run(completed);results.append(json.loads(completed.read_bytes()))
            emit({'event':'ALREADY_COMPLETE_AUDITED_NO_REREAD','run':rid})
        else:pending.append(item)
    with concurrent.futures.ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('spawn'))as pool:
        futures={pool.submit(one,item,str(out)):item[0]['run']for item in pending}
        for future in concurrent.futures.as_completed(futures):
            try:
                result=future.result();results.append(result)
                emit({'event':'GRAPH_RUN_COMPLETE','run':result['run'],'completed':len(results),'runtime':result['runtime']})
            except Exception as error:
                failure={'run':futures[future],'error_type':type(error).__name__,'error':str(error)}
                failures.append(failure);emit({'event':'GRAPH_RUN_FAILED_RETAINED',**failure})
    if failures:
        final={'status':'G1_GRAPH18_PARTIAL_FAILURE_RESULTS_RETAINED','complete':len(results),'failures':failures,'new_MD':False}
        atomic_json(out/'PARTIAL_FAILURE.json',final);emit(final);raise SystemExit(1)
    results.sort(key=lambda row:ORDER.index(row['run']))
    with(out/'readout.jsonl.tmp').open('w')as f:
        for row in results:f.write(json.dumps({'event':'GRAPH_RUN_COMPLETE','result':row},sort_keys=True,allow_nan=False)+'\n')
    os.replace(out/'readout.jsonl.tmp',out/'readout.jsonl')
    checks=[audit.audit_run(out/(rid+'.json'))for rid in ORDER]
    atomic_json(out/'INDEPENDENT_ACCEPTANCE.json',{'status':'G1_GRAPH18_INTEGER_REPLAY_PASS_PENDING_ROOT','runs':18,
                'checks':checks,'readout':identity(out/'readout.jsonl'),'no_new_MD':True})
    final={'status':'G1_GRAPH18_COMPLETE_PENDING_ROOT_ADMISSION','runs':18,'readout':identity(out/'readout.jsonl'),
           'acceptance':identity(out/'INDEPENDENT_ACCEPTANCE.json'),'N':N,'H6_included':False,'new_MD':False}
    atomic_json(out/'FINAL.json',final);emit(final)


if __name__=='__main__':main()
