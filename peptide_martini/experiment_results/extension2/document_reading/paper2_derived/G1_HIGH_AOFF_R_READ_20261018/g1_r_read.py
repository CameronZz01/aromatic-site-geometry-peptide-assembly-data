#!/usr/bin/env python3
"""N1200 G1 R-only adapter; original G1 decoding and G4 R math stay unchanged."""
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

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
BASE_FUNCTIONS = ('require','site_layout','site_center_distances','compute_sites_frame','aggregate','scanner_namespace','read_small','read_bound','stable','canonical','concentration_mM','parse_itp_atoms','aromatic_selection','parse_gro_prefix','gro_peptide_atoms','check_xtc_header','gro_composition','summarize','window_layer','decode_az')
BASE_CONSTANTS = ('N','SITE_TABLE','AA3','BS_KERNEL_SOURCE','XTC_FRAMES','STEP_DELTA','TIME_DELTA_PS','LAST_STEP','LAST_PS','WANTED','QC_FRAME','WINDOW_SLICES','WINDOW_NS','SCAN_SOURCE','SCANNER_SHA','KERNEL_SHA','BS_KERNEL_SHA')
R_FUNCTIONS = ('site_partner_sets','partner_keys_frame','isin_sorted','grid_runs','retention_invariant','retention_start','acc_new','acc_add','acc_out','retention_window')
R_CONSTANTS = ('LAGS_NS','N_STARTS','STRATA','MISSING')
ORDER = tuple(f'{s}_saz{i}_{a}' for i in (1,2,3) for s in ('KFF','FKF','FFK') for a in ('A','OFF'))


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def identity(path):
    p=Path(path); need(p.is_file() and not p.is_symlink(), 'regular_file:'+str(p))
    raw=p.read_bytes(); return {'path':str(p),'size':len(raw),'sha256':sha(raw)}


def emit(value):
    print(json.dumps(value,sort_keys=True,allow_nan=False),flush=True)


def atomic_json(path, value):
    p=Path(path); q=p.with_suffix(p.suffix+'.tmp')
    with q.open('w') as f: json.dump(value,f,sort_keys=True,allow_nan=False);f.write('\n')
    os.replace(q,p)


def parts(name, functions, constants):
    manifest=json.loads((HERE/'PACKAGE.json').read_bytes()); pin=manifest['files'][name]
    raw=(HERE/name).read_bytes(); need(len(raw)==pin['size'] and sha(raw)==pin['sha256'],'frozen_source:'+name)
    text=raw.decode();tree=ast.parse(text)
    fs={n.name:ast.get_source_segment(text,n) for n in tree.body if isinstance(n,ast.FunctionDef)}
    values={}
    for n in tree.body:
        if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id in constants:
            values[n.targets[0].id]=ast.literal_eval(n.value)
    need(set(values)==set(constants),'original_constants:'+name)
    for n in functions: need(sha(fs[n].encode())==manifest['functions'][name][n],'function_SHA:'+n)
    return fs,values


def load_math(xdr=False):
    import numpy as np
    from scipy.spatial import cKDTree
    fs,values=parts('old_g1_reader.py',BASE_FUNCTIONS,BASE_CONSTANTS)
    rf,rv=parts('old_g4_reader.py',R_FUNCTIONS,R_CONSTANTS)
    need(values['N']==1200,'fixed_N1200')
    ns=types.ModuleType('unchanged_G1_N1200_math')
    ns.__dict__.update(Path=Path,np=np,cKDTree=cKDTree,hashlib=hashlib,json=json,os=os,time=time,struct=struct,**values)
    exec(compile('\n\n'.join(fs[n] for n in BASE_FUNCTIONS),'<unchanged_G1_functions>','exec'),ns.__dict__)
    ns._bs={'__name__':'_unchanged_geometry_decomposition_kernel'}
    exec(compile(values['BS_KERNEL_SOURCE'],'<unchanged_G1_BS_kernel>','exec'),ns._bs)
    r=types.ModuleType('unchanged_G4_retention_math_N1200')
    r.__dict__.update(np=np,cKDTree=cKDTree,N=1200,require=ns.require,site_layout=ns.site_layout,**rv)
    exec(compile('\n\n'.join(rf[n] for n in R_FUNCTIONS),'<unchanged_G4_R_functions>','exec'),r.__dict__)
    if xdr:
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        ns.XTCFile=XTCFile
    return ns,r


def baseline():
    pin=json.loads((HERE/'PACKAGE.json').read_bytes())['files']['BASELINE18.json']
    raw=(HERE/'BASELINE18.json').read_bytes(); need(sha(raw)==pin['sha256'] and len(raw)==pin['size'],'baseline18_SHA')
    records=json.loads(raw);need(tuple(records)==ORDER,'fixed18_scope_and_order');return records


def bind_sources(plan):
    need(plan['schema']=='G1-high-A-OFF-R18-source-v1' and plan['run_ids']==list(ORDER),'source_plan_scope')
    need(socket.gethostname()==plan['host'] and Path('/proc/sys/kernel/random/boot_id').read_text().strip()==plan['boot_id'],'host_boot')
    k,_=load_math();records=baseline();out=[]
    # All eighteen inexpensive source bindings close before the first decode.
    for rid,old in records.items():
        ident=old['source_identity'];content={}
        for key in ('pass_record','itp','tpr','gro'):
            pin=ident[key];p=Path(pin['path']);raw,pid=k.read_small(p)
            need(pid==pin,'source_identity:'+rid+':'+key);content[key]=raw
        pas=json.loads(content['pass_record']);need(pas['run_id']==rid and pas['returncode']==0 and pas['log_finished_mdrun'] is True,'native_completion:'+rid)
        for name in ('md.xtc','md.gro'):
            pin=ident['xtc' if name=='md.xtc' else 'gro']
            need(pas['artefacts'][name]=={q:pin[q] for q in ('size','sha256')},'native_artifact:'+rid+':'+name)
        template=k.parse_itp_atoms(content['itp'].decode());local,counts,_=k.aromatic_selection(old['sequence'],template)
        need(len(template)==11 and counts==[3,3],'actual_PHE_N1200_template')
        mapping=k._bs['template_indices']([t['residue_index'] for t in template],[t['residue_name'] for t in template],[t['bead_name'] for t in template],old['sequence'])
        need(mapping==old['bs_mapping'],'same_BS_mapping')
        natoms,gro=k.parse_gro_prefix(content['gro'],1200*11,lambda i:(template[i%11]['residue_name'],template[i%11]['bead_name']))
        need(k.gro_peptide_atoms(content['gro'])==13200 and natoms==old['natoms'],'actual_N1200_and_natoms')
        p=Path(ident['xtc']['path']);st=p.lstat()
        need(p.is_file() and not p.is_symlink() and st.st_size==ident['xtc']['size'],'xtc_native_stat:'+rid)
        k.check_xtc_header(p,st,natoms)
        select=k.np.array([11*m+i for m in range(1200) for i in local],dtype=int)
        out.append((old,select,gro,mapping))
    return out


def regression(old,layers,qc,hid,rid,bs):
    need(old['layers']==layers,'old_O_d_A_U_BS_windows_blocks_exact')
    need(old['frame_identity_digest']==hid and old['frame_result_digest']==rid,'old_frame_digests_exact')
    need(old['final_xtc_vs_GRO_qc']==qc,'old_terminal_QC_exact')
    need(old['bs_mean_R_vs_site_d_max_abs_nm']==bs,'old_BS_residual_exact')


def one(item,output):
    need(os.nice(0)>=19,'nice19')
    for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): need(os.environ.get(n)=='1','single_CPU:'+n)
    start=time.monotonic();cpu=time.process_time();old,select,gro,mapping=item;rid=old['run']
    k,r=load_math(True);original=k.compute_sites_frame;ku=[];ks=[];ea=[]
    def capture(coords,box,n,counts,cutoff):
        result=original(coords,box,n,counts,cutoff)
        if len(ku)<350:
            u,s,e=r.partner_keys_frame(coords,box,counts,result);ku.append(u);ks.append(s);ea.append(e)
        return result
    k.compute_sites_frame=capture
    ident=old['source_identity']
    scan,layers,qc,hid,digest,bs=k.decode_az(ident['xtc']['path'],ident['xtc'],old['natoms'],select,(3,3),gro,13200,11,mapping)
    regression(old,layers,qc,hid,digest,bs);need(len(ku)==len(ks)==350,'partner_grid350')
    times=k.np.arange(500,350000,1000,dtype=float)
    ret={w:r.retention_window(ku[a:z],ks[a:z],times[a:z]) for w,(a,z) in k.WINDOW_SLICES.items()}
    arrays={f'{kind}_{i}':v for kind,values in (('u',ku),('s',ks)) for i,v in enumerate(values)}
    keyfile=Path(output)/(rid+'.partner_keys.npz')
    k.np.savez_compressed(keyfile,**arrays)
    result={q:old[q] for q in ('run','sequence','arm','replicate','common_id','model','source_identity')}
    result.update(status='G1_R18_READ_COMPLETE_PENDING_INDEPENDENT_ADMISSION',N=1200,partner_retention=ret,base_layers=layers,
                  xtc_scan=scan,frame_identity_digest=hid,frame_result_digest=digest,final_xtc_vs_GRO_qc=qc,
                  exact_old_basic_regression=True,qualified_graph_included=False,retention_partner_keys=identity(keyfile),
                  runtime={'cpu_seconds':time.process_time()-cpu,'wall_seconds':time.monotonic()-start,'maxrss_native':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    atomic_json(Path(output)/(rid+'.json'),result);return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--plan',required=True);p.add_argument('--dry-output');p.add_argument('--GO');p.add_argument('--output');a=p.parse_args()
    plan=json.loads(Path(a.plan).read_bytes());prepared=bind_sources(plan)
    if a.dry_output:
        out={'status':'G1_R18_ALL_NATIVE_SOURCES_DRY_PASS_NO_DECODE','N':1200,'n_runs':18,'source_plan':identity(a.plan),'all_small_source_and_first_header_bound':True,'trajectory_decode':False}
        atomic_json(a.dry_output,out);emit(out);return
    need(a.GO and a.output,'READ_GO_output')
    go=json.loads(Path(a.GO).read_bytes());need(Path(a.GO).stat().st_mode&0o222==0,'readonly_ROOT_GO')
    expected={'schema':'G1-high-R18-read-go-v1','authorized_by':'Codex (/root)','run_ids':list(ORDER),'source_plan_sha256':identity(a.plan)['sha256'],
              'package_sha256':identity(HERE/'PACKAGE.json')['sha256'],'reader_sha256':identity(__file__)['sha256'],
              'auditor_sha256':identity(HERE/'g1_r_audit.py')['sha256'],
              'read_before_sha256':identity(HERE/'READ_BEFORE.md')['sha256'],'initial_parallel':3,'subsequent_parallel':6,'threads_per_process':1,'new_MD':False}
    need(all(go.get(q)==v for q,v in expected.items()),'exact_ROOT_READ_GO')
    dry=identity(go['source_DRY']['path']);need(dry==go['source_DRY'] and json.loads(Path(dry['path']).read_bytes())['status']=='G1_R18_ALL_NATIVE_SOURCES_DRY_PASS_NO_DECODE','all18_DRY')
    out=Path(a.output);out.mkdir(exist_ok=False)
    need(os.nice(0)>=19,'parent_nice19')
    emit({'event':'G1_R18_READ_START','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'pid':os.getpid(),'N':1200,'initial_parallel':3,'subsequent_parallel':6})
    results=[]
    # No adaptive science, no wall deadline. A measured first wave precedes the fixed six-worker continuation.
    for wave,items in enumerate((prepared[:3],prepared[3:])):
        slots=3 if wave==0 else 6
        if wave:
            quota=Path('/sys/fs/cgroup/cpu.max').read_text().split();available=float(quota[0])/float(quota[1]) if quota[0]!='max' else (os.cpu_count() or 1)
            mem=next(int(l.split()[1])*1024 for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:'))
            evidence={'event':'INITIAL_THREE_RESOURCE_MEASUREMENT','cpu_quota':available,'mem_available_bytes':mem,'first_three_runtime':[r['runtime'] for r in results],'next_parallel':6}
            need(available>=12 and mem>8*1024**3,'six_worker_resource_floor');atomic_json(out/'INITIAL_THREE_RESOURCE_MEASUREMENT.json',evidence);emit(evidence)
        with concurrent.futures.ProcessPoolExecutor(max_workers=slots,mp_context=multiprocessing.get_context('spawn')) as pool:
            pending={pool.submit(one,item,str(out)):item[0]['run'] for item in items}
            for future in concurrent.futures.as_completed(pending):
                result=future.result();results.append(result);emit({'event':'RUN_READOUT_COMPLETE','run':result['run'],'completed':len(results),'runtime':result['runtime']})
    results.sort(key=lambda v:ORDER.index(v['run']))
    with(out/'readout.jsonl').open('x')as f:
        for row in results:f.write(json.dumps({'event':'RUN_READOUT_COMPLETE','result':row},sort_keys=True,allow_nan=False)+'\n')
    final={'status':'G1_R18_COMPLETE_PENDING_INDEPENDENT_ADMISSION','n_runs':18,'readout':identity(out/'readout.jsonl'),'new_MD':False,'qualified_graph_included':False,'all_old_basic_regressions_exact':True}
    atomic_json(out/'FINAL.json',final);emit(final)
    import g1_r_audit as A
    with concurrent.futures.ProcessPoolExecutor(max_workers=6,mp_context=multiprocessing.get_context('spawn')) as pool:
        audits=list(pool.map(A.audit_run,[out/(rid+'.json') for rid in ORDER]))
    acceptance={'status':'INDEPENDENT_G1_R18_INTEGER_REPLAY_PASS_PENDING_ROOT_ADMISSION','n_runs':18,'qualified_graph_included':False,
                'rows':audits,'readout':identity(out/'readout.jsonl'),'auditor':identity(HERE/'g1_r_audit.py')}
    atomic_json(out/'INDEPENDENT_ACCEPTANCE.json',acceptance)
    tables=A.build_tables({r['run']:r for r in results});atomic_json(out/'TABLES.json',tables)
    emit({'event':'G1_R18_INDEPENDENT_REPLAY_AND_TABLES_COMPLETE','acceptance':identity(out/'INDEPENDENT_ACCEPTANCE.json'),'tables':identity(out/'TABLES.json')})


if __name__=='__main__':
    main()
