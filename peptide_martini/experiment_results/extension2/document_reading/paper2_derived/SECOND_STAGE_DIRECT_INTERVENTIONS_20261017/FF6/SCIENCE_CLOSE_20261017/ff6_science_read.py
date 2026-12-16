#!/usr/bin/env python3
"""FF6 H-only science adapter. No MD; target decode requires exact ROOT READ GO."""
from __future__ import annotations
import argparse
import ast
import datetime
import hashlib
import json
import os
from pathlib import Path
import socket
import stat
import sys
import time
import types
from concurrent.futures import ProcessPoolExecutor, as_completed

for _thread_env in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_thread_env] = '1'

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
N = 1200
RUNS = {f'{s}_saz{i}_H' for s in ('KFF', 'FFK') for i in (1, 2, 3)}
PRIMARY = ('residue_contact_degree_all_peptides', 'aromatic_partner_degree_all_peptides',
           'O_coverage_fraction', 'O_mean_covered_peptides', 'no_aromatic_partner_fraction',
           'distance_mean_nm', 'distance_median_nm')

def need(value, reason):
    if not value:
        raise ValueError(reason)

def canonical(value):
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(',', ':'), allow_nan=False)+'\n').encode()

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def read_pin(item, *, small=True):
    path = Path(item['path'])
    st = path.lstat()
    need(path.is_absolute() and stat.S_ISREG(st.st_mode) and st.st_size == item['size'], 'source_path_size:'+str(path))
    need(not small or st.st_size < 20_000_000, 'small_source_limit')
    raw = path.read_bytes()
    need(sha(raw) == item['sha256'], 'source_SHA:'+str(path))
    return raw

def frozen():
    """Only function definitions and literal scanner source are loaded; no old main."""
    manifest = json.loads((HERE/'READER_PACKAGE.json').read_bytes())
    for name, pin in manifest['files'].items():
        need(sha((HERE/name).read_bytes()) == pin['sha256'], 'reader_package_drift:'+name)
    raw = (HERE/'reuse/old_OFF_remote.py').read_text()
    tree = ast.parse(raw)
    functions = {'require', 'site_layout', 'site_center_distances', 'compute_sites_frame',
                 'aggregate', 'scanner_namespace', 'parse_itp_atoms', 'aromatic_selection',
                 'parse_gro_prefix', 'gro_peptide_atoms', 'gro_composition'}
    selected = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name in functions]
    need({x.name for x in selected} == functions, 'old_kernel_functions_complete')
    ns = {'np':np, 'cKDTree':cKDTree, 'hashlib':hashlib, 'json':json, 'Path':Path,
          'os':os, 'struct':__import__('struct')}
    for node in tree.body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) and node.targets[0].id in ('AA3','SITE_TABLE'):
            ns[node.targets[0].id] = ast.literal_eval(node.value)
    exec(compile(ast.Module(body=selected, type_ignores=[]), '<unchanged-old-OFF-functions>', 'exec'), ns)
    scanner = next(ast.literal_eval(x.value) for x in tree.body if isinstance(x, ast.Assign)
                   and any(isinstance(t, ast.Name) and t.id == 'SCAN_SOURCE' for t in x.targets))
    counts = types.ModuleType('unchanged_G4_set_counts_only')
    exec(compile((HERE/'reuse/partner_counts_helper.py').read_bytes(), '<unchanged-site-set-counts>', 'exec'), counts.__dict__)
    return manifest, ns, scanner, counts

def count_frame(xyz, box, ns, counts):
    """Same distance pairs as old O; unchanged integer set-counter as sidecar."""
    n = len(xyz)//6
    mol, slot, _ = ns['site_layout'](n, (3,3))
    wrapped = np.mod(np.asarray(xyz, dtype=float), box)
    pairs = cKDTree(wrapped, boxsize=box).query_pairs(r=.600, output_type='ndarray')
    keys = []
    if len(pairs):
        left, right = pairs.T
        cross = mol[left] != mol[right]
        left, right = left[cross], right[cross]
        delta = wrapped[right]-wrapped[left]
        delta -= box*np.round(delta/box)
        inside = np.linalg.norm(delta, axis=1) <= .600
        a, b = 2*mol[left[inside]]+slot[left[inside]], 2*mol[right[inside]]+slot[right[inside]]
        keys = np.unique(np.minimum(a,b)*(2*n)+np.maximum(a,b)).tolist()
    side, partners, residue_pairs, edges = counts.partner_counts_from_residue_keys(n, keys)
    old = ns['compute_sites_frame'](xyz, box, n, (3,3), .600)
    covered = [len(a & b)/len(a | b) for a,b in partners if a | b]
    need(side['aromatic_partner_count_sum']/n == old['aromatic_partner_degree_all_peptides']
         and side['aromatic_residue_contact_count_sum']/n == old['residue_contact_degree_all_peptides']
         and side['peptides_with_aromatic_partner'] == old['O_covered_peptides'], 'sidecar_old_A_U_coverage_regression')
    overlap = float(np.mean(covered)) if covered else None
    need(overlap == old['O_mean_covered_peptides'], 'sidecar_old_O_arithmetic_regression')
    return old, side

def validate_plan(plan, go=None):
    need(plan['schema'] == 'paper2-ff6-science-source-plan-v1' and len(plan['runs']) == 6
         and {r['run_id'] for r in plan['runs']} == RUNS, 'literal_FF6_only')
    need(plan['host'] == socket.gethostname() and plan['boot_id'] == Path('/proc/sys/kernel/random/boot_id').read_text().strip(), 'actual_host_boot')
    accept = json.loads(read_pin(plan['technical_acceptance']))
    need(accept.get('status') == 'PASS', 'ROOT_technical_acceptance_required')
    for row in plan['runs']:
        need(row['sequence'] in ('KFF','FFK') and row['run_id'] == row['common_id']+'_H'
             and row['common_id'] == row['sequence']+'_'+row['replicate'], 'run_identity')
        passed = json.loads(read_pin(row['pass_record']))
        need(passed['run_id'] == row['run_id'] and passed['status'] == 'FF6_RUN_TECHNICAL_PASS_350NS_NOT_FORMAL_600NS'
             and passed['returncode'] == 0 and passed['log_finished_mdrun'] is True, 'native_350ns_PASS')
        for name in ('md.xtc','md.gro'):
            need({k:row[name][k] for k in ('size','sha256')} == passed['artefacts'][name], 'native_source_binding:'+name)
        for name in ('PEP_0.itp','md.tpr','md.gro'):
            read_pin(row[name])
        p = Path(row['md.xtc']['path']); st = p.lstat()
        need(stat.S_ISREG(st.st_mode) and st.st_size == row['md.xtc']['size'], 'XTC_stat_only_dry')
    if go is not None:
        need(go['schema'] == 'paper2-ff6-science-read-go-v1' and go['authorized_by'].strip()
             and go['run_ids'] == [r['run_id'] for r in plan['runs']]
             and go['source_plan_sha256'] == plan['_actual_sha256']
             and go['reader_package_sha256'] == sha((HERE/'READER_PACKAGE.json').read_bytes())
             and go['read_before_sha256'] == sha((HERE/'READ_BEFORE_FF6_FINAL_20261017.md').read_bytes()), 'exact_ROOT_READ_GO')

def bind_run(row, ns):
    itp = read_pin(row['PEP_0.itp']); template = ns['parse_itp_atoms'](itp.decode())
    local, sizes, residues = ns['aromatic_selection'](row['sequence'], template)
    need(sizes == [3,3] and len(template) == 11, 'actual_PHE_two_three_bead_sites')
    gro = read_pin(row['md.gro']); bpp = len(template)
    natoms, xyz = ns['parse_gro_prefix'](gro, bpp*N, lambda i:(template[i%bpp]['residue_name'],template[i%bpp]['bead_name']))
    need(ns['gro_peptide_atoms'](gro) == bpp*N, 'actual1200_peptides')
    return np.array([bpp*m+i for m in range(N) for i in local]), natoms, xyz, residues

def summarize(rows, ns):
    out = ns['aggregate'](rows)
    out['concentration_frame_mean_mM'] = float(np.mean([r['concentration_mM'] for r in rows]))
    return out

def decode(row, ns, scanner, counter):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    select, natoms, gro, residues = bind_run(row, ns)
    path = Path(row['md.xtc']['path']); before = path.stat()
    # Frozen scanner scans and hashes physical XTC once; sparse decode is read-only.
    wanted = list(range(25,17500,50))+[17500]
    scan_ns, frames = ns['scanner_namespace'](scanner, set(wanted))
    with path.open('rb', buffering=8<<20) as stream:
        scan = scan_ns['_scan_stream'](stream, before.st_size, expected_size=row['md.xtc']['size'],
                expected_sha256=row['md.xtc']['sha256'], expected_frames=17501,
                expected_step_delta=1000, expected_time_delta_ps=20.)
    need(scan['natoms'] == natoms and [f['frame_index'] for f in frames] == wanted
         and scan['first_step'] == 0 and scan['first_time_ps'] == 0.
         and scan['last_step'] == 17500000 and scan['last_time_ps'] == 350000., 'full_grid_and_sparse_indices')
    rows=[]; count_rows=[]; h=hashlib.sha256(); qc=None
    with XTCFile(str(path),'r') as stream:
        for frame in frames:
            stream._bytes_seek(frame['byte_offset']); data=stream.read()
            need(data.step == frame['step'] and data.time == frame['time_ps'] and data.x.shape == (natoms,3)
                 and np.isfinite(data.x).all(), 'decoded_native_identity')
            box=np.asarray(data.box,dtype=float); lengths=np.diag(box)
            need(np.array_equal(box,np.asarray(frame['box']).reshape(3,3)) and np.max(np.abs(box-np.diag(lengths))) < 1e-12, 'actual_orthorhombic_box')
            old, side=count_frame(np.asarray(data.x[select],dtype=float),lengths,ns,counter)
            if frame['frame_index'] == 17500:
                delta=np.asarray(data.x[:N*11],dtype=float)-gro;delta-=lengths*np.round(delta/lengths)
                distance=float(np.linalg.norm(delta,axis=1).max())
                qc={'max_peptide_MIC_difference_nm':distance,'agreement_within_0_002nm':distance<=.002,'gating':False}
            else:
                base={'logical_time_ps':frame['time_ps'],'frame_index':frame['frame_index']}
                record={**base,'concentration_mM':float(N*1000/(.602214076*np.prod(lengths))),**old}
                side={**base,**side}; rows.append(record);count_rows.append(side)
                h.update(canonical(record)+canonical(side))
    after=path.stat()
    need((before.st_dev,before.st_ino,before.st_size,before.st_mtime_ns,before.st_ctime_ns) ==
         (after.st_dev,after.st_ino,after.st_size,after.st_mtime_ns,after.st_ctime_ns), 'XTC_changed_during_read')
    need(len(rows)==350 and [x['logical_time_ps'] for x in rows] == list(range(500,350000,1000)), 'union350_grid')
    layers={}
    for name,a,z in (('primary',50,350),('companion',0,300)):
        values=rows[a:z]
        layers[name]={'start_ns':values[0]['logical_time_ps']/1000,'end_ns':values[-1]['logical_time_ps']/1000,
                      'run_mean':summarize(values,ns),'blocks':[{'block_index':k,**summarize(values[k*50:(k+1)*50],ns)} for k in range(6)]}
    return {'run':row['run_id'],'sequence':row['sequence'],'common_id':row['common_id'],'replicate':row['replicate'],'arm':'H',
            'status':'FF6_BASIC_AND_SITE_COUNTS_READ_COMPLETE_NOT_SAMPLING_CERTIFICATE', 'n_molecules':N,
            'source_identity':row,'xtc_scan':scan,'layers':layers,'count_layers':counter.count_window_layers(count_rows,N),
            'frame_rows':rows,'count_frames':count_rows,'final_xtc_vs_GRO_qc':qc,'frame_result_digest':h.hexdigest(),
            'association_and_R_read':False,'scientific_sampling_PASS':False}

def read_worker(row):
    # Every process owns one run and private frozen namespaces; only parent emits.
    _,ns,scanner,counter=frozen()
    begin=time.monotonic();result=decode(row,ns,scanner,counter)
    need(result['run']==row['run_id'],'worker_result_identity')
    result['wall_seconds']=time.monotonic()-begin
    result['worker_pid']=os.getpid()
    result['worker_threads']={k:os.environ[k] for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS')}
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('--source-plan',required=True);p.add_argument('--read-go');p.add_argument('--execute',action='store_true');a=p.parse_args()
    manifest,ns,scanner,counter=frozen();raw=Path(a.source_plan).read_bytes();plan=json.loads(raw);plan['_actual_sha256']=sha(raw)
    go=json.loads(Path(a.read_go).read_bytes()) if a.read_go else None
    need(not a.execute or go is not None,'READ_GO_required_before_target_decode');validate_plan(plan,go if a.execute else None)
    for row in plan['runs']:bind_run(row,ns)
    emit=lambda value:print(canonical(value).decode(),end='',flush=True)
    if not a.execute:emit({'event':'DRY_ALL_SIX_PASS_NO_XTC_DECODE','source_plan_sha256':sha(raw)});return
    need(os.nice(0)>=19,'low_priority_required')
    import scipy, MDAnalysis
    emit({'event':'FF6_READ_START','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'source_plan_sha256':sha(raw),
          'reader_package_sha256':sha((HERE/'READER_PACKAGE.json').read_bytes()),'n_runs':6,'MD':False,'MD_tree_writes':0,
          'runtime':{'python':sys.version.split()[0],'numpy':np.__version__,'scipy':scipy.__version__,'MDAnalysis':MDAnalysis.__version__}})
    failures=[];completed=[]
    with ProcessPoolExecutor(max_workers=6) as pool:
        jobs={pool.submit(read_worker,row):row['run_id'] for row in plan['runs']}
        for rid in jobs.values():emit({'event':'RUN_START','run':rid})
        for future in as_completed(jobs):
            rid=jobs[future]
            try:
                result=future.result();need(result['run']==rid,'parent_result_identity')
                emit({'event':'RUN_READOUT_COMPLETE','result':result});completed.append(rid)
            except Exception as exc:
                failure={'run':rid,'reason':type(exc).__name__+':'+str(exc)};failures.append(failure)
                emit({'event':'RUN_READOUT_STOP','failure':failure})
    emit({'event':'FF6_ALL_SIX_READ_COMPLETE' if not failures else 'FF6_READ_STOP',
          'n_runs':len(completed),'completed':completed,'failures':failures,'MD':False,'MD_tree_writes':0,'science_acceptance_pending':True})
    if failures:raise SystemExit(1)

if __name__=='__main__':main()
