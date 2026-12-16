#!/usr/bin/env python3
"""Original FF6 decoder plus accepted G1 R mathematics; six native H sources only."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import socket
import sys
import time

HERE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True

def need(ok,reason):
    if not ok: raise ValueError(reason)

def identity(path):
    p=Path(path);raw=p.read_bytes()
    return {'path':str(p),'size':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}

def atom(path,value):
    p=Path(path);tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(value,sort_keys=True,allow_nan=False)+'\n');os.replace(tmp,p)

def module(path,name):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def regression(old,new):
    for key in ('run','sequence','common_id','replicate','arm','n_molecules','source_identity','xtc_scan',
                'layers','count_layers','frame_rows','count_frames','final_xtc_vs_GRO_qc','frame_result_digest',
                'association_and_R_read','scientific_sampling_PASS'):
        need(old[key]==new[key],'exact_original_H_regression:'+key)

def audit_keys(result,r_audit,np):
    pin=result['retention_partner_keys'];need(identity(pin['path'])==pin,'archive_bytes')
    with np.load(pin['path'],allow_pickle=False)as f:
        need(len(f.files)==700,'350_u_s_arrays');ku=[f[f'u_{i}']for i in range(350)];ks=[f[f's_{i}']for i in range(350)]
    for u,s in zip(ku,ks):
        for v in (u,s):need(v.dtype==np.int64 and np.all(v[1:]>v[:-1])and np.all((v>=0)&(v<1200**2))and np.all(v//1200!=v%1200),'integer_keys')
        need(np.array_equal(np.intersect1d(s,u,assume_unique=True),s),'shared_subset_union')
        need(np.array_equal(np.sort((u%1200)*1200+u//1200),u),'symmetric_union')
    times=np.arange(500,350000,1000,dtype=float)
    for w,(a,z)in {'primary':(50,350),'companion':(0,300)}.items():
        need(r_audit.endpoint_window(ku[a:z],ks[a:z],times[a:z])==result['partner_retention'][w],'independent_integer_R_replay:'+w)
    return {'run':result['run'],'status':'H6_R_INTEGER_REPLAY_AND_OLD_H_REGRESSION_PASS','all_R_fields_exact':True}

def load(package):
    for rel,pin in package['bundle_files'].items():
        actual=identity(HERE/rel);need(actual['sha256']==pin['sha256']and actual['size']==pin['size'],'bundle:'+rel)
    ffroot=Path(package['native_FF6_package'])
    need(identity(ffroot/'ff6_science_read.py')['sha256']==package['original_FF6_reader_sha256'],'original_FF6_reader')
    ff=module(ffroot/'ff6_science_read.py','original_H6_decoder')
    sys.path.insert(0,str(HERE/'r_math'))
    import g1_r_read as g1
    import g1_r_audit as independent
    ns,r=g1.load_math()
    raw=Path(package['native_old_H_readout']).read_bytes();need(hashlib.sha256(raw).hexdigest()==package['old_H_readout_sha256'],'old_H_readout')
    baseline={row['result']['run']:row['result']for line in raw.splitlines()if (row:=json.loads(line)).get('event')=='RUN_READOUT_COMPLETE'}
    need(set(baseline)==set(package['run_ids']),'six_original_H_baselines')
    return ff,ns,r,independent,baseline

def main():
    p=argparse.ArgumentParser();p.add_argument('--GO');p.add_argument('--output');p.add_argument('--dry',action='store_true');a=p.parse_args()
    package=json.loads((HERE/'RUN_PACKAGE.json').read_bytes());candidate=json.loads((HERE/'SOURCE_CANDIDATE_H6.json').read_bytes())
    need(socket.gethostname()==candidate['host']and Path('/proc/sys/kernel/random/boot_id').read_text().strip()==candidate['boot_id'],'native_host_boot')
    ff,k,r,independent,baseline=load(package)
    rawplan=Path(package['native_source_plan']).read_bytes();need(hashlib.sha256(rawplan).hexdigest()==candidate['old_H_source_plan']['sha256'],'native_original_source_plan')
    plan=json.loads(rawplan);plan['_actual_sha256']=hashlib.sha256(rawplan).hexdigest()
    ff.validate_plan(plan)
    need([x['run_id']for x in plan['runs']]==package['run_ids'],'fixed_order')
    if a.dry:
        print(json.dumps({'status':'H6_R_ALL_SOURCE_DRY_PASS_NO_COORDINATE_DECODE','n_runs':6,'source_plan_SHA':plan['_actual_sha256']}),flush=True);return
    need(a.GO and a.output,'ROOT_GO_before_target_coordinates')
    go=json.loads(Path(a.GO).read_bytes());need(Path(a.GO).stat().st_mode&0o222==0,'readonly_ROOT_GO')
    expected={'schema':'G1-H6-R-read-go-v1','authorized_by':'Codex (/root)','run_ids':package['run_ids'],
              'package_sha256':identity(HERE/'RUN_PACKAGE.json')['sha256'],'reader_sha256':identity(__file__)['sha256'],
              'read_before_sha256':identity(HERE/'READ_BEFORE_H6_R_DRAFT.md')['sha256'],'source_candidate_sha256':identity(HERE/'SOURCE_CANDIDATE_H6.json')['sha256'],
              'threads_per_process':1,'parallel':1,'new_MD':False}
    need(all(go.get(key)==value for key,value in expected.items()),'exact_ROOT_GO')
    need(os.nice(0)>=19,'nice19')
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):need(os.environ.get(name)=='1','single_thread:'+name)
    # Bind all six actual templates/GROs after GO, before the first XTC decode.
    for row in plan['runs']:
        _,ns,_,_=ff.frozen();ff.bind_run(row,ns)
    out=Path(a.output);out.mkdir(exist_ok=False);audits=[];completed=[]
    for row in plan['runs']:
        start=time.monotonic();_,ns,scanner,counter=ff.frozen();ku=[];ks=[];original=ff.count_frame
        def capture(xyz,box,namespace,counts):
            old,side=original(xyz,box,namespace,counts)
            if len(ku)<350:
                u,s,_=r.partner_keys_frame(xyz,box,(3,3),old);ku.append(u);ks.append(s)
            return old,side
        ff.count_frame=capture
        try: basic=ff.decode(row,ns,scanner,counter)
        finally: ff.count_frame=original
        regression(baseline[row['run_id']],basic);need(len(ku)==len(ks)==350,'350_analysis_not_QC')
        times=k.np.arange(500,350000,1000,dtype=float)
        retention={w:r.retention_window(ku[x:z],ks[x:z],times[x:z])for w,(x,z)in {'primary':(50,350),'companion':(0,300)}.items()}
        archive=out/(row['run_id']+'.partner_keys.npz');k.np.savez_compressed(archive,**{f'{kind}_{i}':v for kind,seq in (('u',ku),('s',ks))for i,v in enumerate(seq)})
        value={'status':'H6_R_COMPLETE_PENDING_ROOT_ADMISSION','run':row['run_id'],'sequence':row['sequence'],'common_id':row['common_id'],'replicate':row['replicate'],
               'N':1200,'arm':'H','source_identity':row,'partner_retention':retention,'retention_partner_keys':identity(archive),
               'old_basic_and_site_counts_exact':True,'old_frame_result_digest':basic['frame_result_digest'],'qualified_graph_included':False,
               'basic_regression_fields':list(basic),'wall_seconds':time.monotonic()-start}
        atom(out/(row['run_id']+'.json'),value);audits.append(audit_keys(value,independent,k.np));completed.append(value)
        print(json.dumps({'event':'H6_R_READ_AND_INTEGER_AUDIT_COMPLETE','run':row['run_id'],'n_complete':len(completed),'wall_seconds':value['wall_seconds']}),flush=True)
    atom(out/'RESULTS6.json',completed);atom(out/'INDEPENDENT_ACCEPTANCE.json',{'status':'H6_R_INTEGER_REPLAY_PASS_PENDING_ROOT_ADMISSION','n_runs':6,'rows':audits})
    atom(out/'FINAL.json',{'status':'H6_R_ALL_SIX_COMPLETE_PENDING_ROOT_ADMISSION','n_runs':6,'results':identity(out/'RESULTS6.json'),'audit':identity(out/'INDEPENDENT_ACCEPTANCE.json'),'new_MD':False})
    print(json.dumps({'event':'H6_R_ALL_SIX_COMPLETE','n_runs':6}),flush=True)

if __name__=='__main__':main()
