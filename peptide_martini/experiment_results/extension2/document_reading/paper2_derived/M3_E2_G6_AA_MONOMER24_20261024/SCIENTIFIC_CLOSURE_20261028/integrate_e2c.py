"""Bounded saved-array E2-C400 closure, with no MD or trajectory decoding."""
from __future__ import annotations

import ast
import datetime as dt
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
MODULE = HERE.parent
SOURCE = HERE / 'SOURCE'
PACKAGE = SOURCE / 'package'
MODELS = ('M2', 'M3')
SEQUENCES = ('WDF', 'WFD')
WINDOWS = {'E':slice(1000,20001), 'L':slice(20001,40001), 'C400':slice(1000,40001)}
STATE_KEYS = ('phi2_psi2','aromatic1_chi1','aromatic2_chi1','asp_chi1','aromatic1_chi2')
SCALARS = ('d','r_cc','theta_BBB','theta_pp','volume_nm3')
CHECKS = {}
MAX_DIFF = 0.0


def need(ok, reason):
    if not bool(ok):
        raise ValueError(reason)
    group = reason.split(':')[0]
    CHECKS[group] = CHECKS.get(group, 0) + 1


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024**2), b''):
            h.update(block)
    return h.hexdigest()


def load(path):
    return json.loads(Path(path).read_bytes())


def put(path, obj):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
    os.replace(tmp,path)


def mod(name, path):
    spec = importlib.util.spec_from_file_location(name,path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def close(a,b,label):
    global MAX_DIFF
    if isinstance(a,dict):
        need(isinstance(b,dict) and a.keys()==b.keys(),'tree_keys:'+label)
        for k in a:close(a[k],b[k],label+'/'+str(k))
    elif isinstance(a,list):
        need(isinstance(b,list) and len(a)==len(b),'tree_list:'+label)
        for i,(x,y) in enumerate(zip(a,b)):close(x,y,label+'/'+str(i))
    elif isinstance(a,(int,float)) and not isinstance(a,bool):
        delta=abs(float(a)-float(b));MAX_DIFF=max(MAX_DIFF,delta)
        need(np.isfinite(delta) and delta<=1e-11,'numeric_replay:'+label)
    else:
        need(a==b,'value_replay:'+label)


def scalar(values):
    a=np.asarray(values,float)
    need(a.ndim==1 and a.size>0 and np.isfinite(a).all(),'scalar_finite')
    return {'equal_run_mean':float(a.mean()),'run_mean_range':[float(a.min()),float(a.max())],'by_run':a.tolist()}


def tvd(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    need(a.shape==b.shape and a.ndim==1,'tvd_shape')
    need(abs(a.sum()-1)<1e-12 and abs(b.sum()-1)<1e-12,'tvd_normalized')
    return float(.5*np.abs(a-b).sum())


def angle(values):
    rad=np.radians(values);s,c=np.sin(rad).mean(),np.cos(rad).mean()
    return {'circular_mean_deg':float(np.degrees(np.arctan2(s,c))),
            'mean_resultant_length':float(np.hypot(s,c))}


def histograms(encoded, window, bins):
    out={}
    for grid,a in encoded.items():
        meta=bins.contract_metadata(grid).columns
        out[grid]={}
        for j,name in enumerate(bins.COLUMN_NAMES):
            x=a[window,j];counts=np.bincount(x,minlength=meta[j].n_bins)
            need(int(counts.sum())==len(x),'histogram_population')
            out[grid][name]={'counts':counts.tolist(),'population':len(x),
                             'probability':(counts/len(x)).tolist()}
    return out


def setup():
    manifest=load(HERE/'SOURCE_MANIFEST.json')
    for rel,m in manifest['files'].items():
        p=SOURCE/rel
        need(p.stat().st_size==m['size'] and sha(p)==m['sha256'],'source_sha:'+rel)
    receipt=load(MODULE/'ROOT_EXECUTION_ACCEPTANCE.json')
    need(sha(PACKAGE/'MANIFEST.json')==receipt['manifest_sha256'],'execution_manifest')
    pins=load(PACKAGE/'MANIFEST.json')['files']
    for rel in ('READ_BEFORE.md','read_e2.py','QUEUE.json','MAPPING_RULES.json','CG_TEMPLATES.json'):
        need(sha(PACKAGE/rel)==pins[rel],'package_pin:'+rel)
    for path in (PACKAGE/'kernels').glob('*.py'):
        rel=str(path.relative_to(PACKAGE))
        need(sha(path)==pins[rel],'kernel_pin:'+rel)
    need(sha(PACKAGE/'READ_BEFORE.md')==sha(MODULE/'READ_BEFORE.md'),'original_reading_contract')
    code=(PACKAGE/'read_e2.py').read_text();tree=ast.parse(code)
    assignment=next(n for n in tree.body if isinstance(n,ast.Assign)
                    and any(isinstance(t,ast.Name) and t.id=='STATE_DEFINITION' for t in n.targets))
    state=ast.literal_eval(assignment.value)
    state_sha=hashlib.sha256(json.dumps(state,sort_keys=True).encode()).hexdigest()
    need(state['major_population']==.05 and state['major_visited_runs']==4
         and state['major_entries']==10 and state['sustained_ns']==.1,'unchanged_state_thresholds')
    need(".replace('lys_chi1','asp_chi1')" in code,'explicit_ASP_adapter')
    original=(PACKAGE/'kernels/mono_read_before_v2_consumer_v0_1.py').read_text()
    env={'np':np,'require':need}
    functions=[ast.get_source_segment(original,n) for n in ast.parse(original).body
               if isinstance(n,ast.FunctionDef) and n.name in ('periodic','rotamer','phi_psi_region')]
    exec('\n\n'.join(functions),env)
    sys.path.insert(0,str(PACKAGE/'kernels'))
    bins=mod('e2_saved_fixed_bins',PACKAGE/'kernels/mono_bin_contract.py')
    sampling=mod('e2_saved_sampling',PACKAGE/'kernels/mono_sampling_diagnostics.py')
    queue=load(PACKAGE/'QUEUE.json')
    assigned={r['run_id']:r for r in queue['runs'] if r['configuration']=='AA-C'}
    need(len(assigned)==12,'exact12_scope')
    complete=load(SOURCE/'QUEUE_COMPLETE.json')
    need(complete['all_technical_complete'] and complete['all_science_complete'],'native_queue_complete')
    need(all(r['technical_complete'] and r['science_complete'] and not r['failed']
             and not r['science_failed'] and r['ns']==400 for r in complete['runs']),'native12_complete')
    need({r['run_id'] for r in complete['runs']}==set(assigned),'complete_exactset')
    return manifest,queue,assigned,bins,sampling,env,state,state_sha


def analyze_run(rid,expected,bins,env):
    d=SOURCE/'runs'/rid;science=d/'SCIENCE'
    summary=load(science/'RUN_SUMMARY.json');tech=load(d/'TECHNICAL_COMPLETE.json')
    build=load(d/'BUILD.json');identity=load(d/'NATIVE_IDENTITY.json');tpr=load(d/'md.TPR.json')
    need(tech['run']==expected,'queue_native_run:'+rid)
    need(tech['terminal']=={'step':200000000,'time_ps':400000.0,'ns':400.0},'native400_terminal')
    need(tech['files']['md.tpr']==tpr['sha256'],'native_tpr_pin')
    need(summary['run_id']==rid and summary['sequence']==expected['sequence']
         and summary['configuration']=='AA-C' and summary['start']==expected['start'],'summary_identity')
    need(summary['source_technical_sha256']==sha(d/'TECHNICAL_COMPLETE.json'),'science_technical_binding')
    need(sha(science/'ARRAYS.npz')==summary['array_sha256'],'saved_array_binding')
    need(sha(science/'CHEMICAL.json')==summary['chemical_sha256'],'saved_chemical_binding')
    need(build['Na']==9 and build['Cl']==8 and build['salt_pairs']==8
         and build['peptide_atoms']==59 and build['net_charge']==0,'physical_build')
    need(len(identity['atoms'])==59 and identity['charge_e']==-1
         and identity['ASP_deprotonated'] and len(identity['N_terminal_H'])==3
         and identity['C_terminal_oxygens']==['OT1','OT2'],'physical_native_identity')
    need(build['files']['NATIVE_IDENTITY.json']==sha(d/'NATIVE_IDENTITY.json'),'native_identity_binding')
    with np.load(science/'ARRAYS.npz',allow_pickle=False) as z:
        need(set(z.files)=={'time_ns','volume_nm3','M2','M3'},'array_keys')
        arrays={k:z[k] for k in z.files}
    need(np.array_equal(arrays['time_ns'],np.arange(40001,dtype=float)*10/1000),'time40001')
    need(arrays['volume_nm3'].shape==(40001,) and np.isfinite(arrays['volume_nm3']).all()
         and np.all(arrays['volume_nm3']>0),'physical_volume')
    chemical=load(science/'CHEMICAL.json')
    need(len(chemical)==40001 and summary['frames']==40001
         and summary['analysis_frames']==39001,'chemical_frame_alignment_by_original_reader')
    numeric=('r_cc','theta_pp','aromatic1_chi1','aromatic2_chi1','aromatic1_chi2',
             'aromatic2_chi2','asp_chi1','asp_chi2','phi2','phi3','psi1','psi2','omega1','omega2')
    chem={k:np.asarray([r[k] for r in chemical],float) for k in numeric}
    need(all(np.isfinite(a).all() for a in chem.values()),'chemical_finite')
    need(np.all((chem['theta_pp']>=0)&(chem['theta_pp']<=90)),'ring_plane_angle_range')
    need(all(r['aromatic1_resname']=='TRP' and r['aromatic2_resname']=='PHE'
             and r['phi1'] is None and r['psi3'] is None for r in chemical),'chemical_identity')
    states={'phi2_psi2':env['phi_psi_region'](chem['phi2'],chem['psi2'])}
    states.update({k:env['rotamer'](chem[k]) for k in STATE_KEYS if k!='phi2_psi2'})
    by_model={}
    for model in MODELS:
        a=arrays[model]
        need(a.shape==(40001,4) and np.isfinite(a).all(),'geometry_shape')
        vectors={'d':a[:,0],'phi_a':a[:,1],'phi_b':a[:,2],'theta_BBB':a[:,3],
                 'r_cc':chem['r_cc'],'theta_pp':chem['theta_pp'],'volume_nm3':arrays['volume_nm3']}
        encoded={g:np.asarray(bins.encode_seven_readouts(d_nm=a[:,0],phi_a_deg=a[:,1],
            phi_b_deg=a[:,2],theta_bbb_deg=a[:,3],grid=g).rows,dtype=np.int64)
                 for g in bins.GRID_NAMES}
        windows={}
        for w,slice_ in WINDOWS.items():
            n=len(a[slice_]);original=summary['windows'][model][{'E':'EARLY','L':'LATE','C400':'FULL'}[w]]
            means={k:float(vectors[k][slice_].mean()) for k in SCALARS}
            circular={k:angle(vectors[k][slice_]) for k in ('phi_a','phi_b')}
            replay={'frames':n,'d_mean_nm':means['d'],'theta_BBB_mean_deg':means['theta_BBB'],
                    'phi_a_circular_deg':circular['phi_a']['circular_mean_deg'],
                    'phi_b_circular_deg':circular['phi_b']['circular_mean_deg']}
            close(replay,original,rid+'/'+model+'/'+w)
            windows[w]={'frames':n,'means':means,'circular':circular,
                        'histograms':histograms(encoded,slice_,bins),
                        'states':{k:{str(i):float(np.mean(v[slice_]==i))
                            for i in range(4 if k=='phi2_psi2' else 3)} for k,v in states.items()},
                        'chemical_periodic':{k:angle(v[slice_]) for k,v in chem.items()
                                             if k not in ('r_cc','theta_pp')}}
        by_model[model]={'run_id':rid,'sequence':expected['sequence'],'start':expected['start'],
            'windows':windows,
            'E_to_L_scalar_changes':{k:windows['L']['means'][k]-windows['E']['means'][k] for k in SCALARS},
            'E_vs_L_TVD':{g:{k:tvd(windows['E']['histograms'][g][k]['probability'],
                windows['L']['histograms'][g][k]['probability']) for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}}
    return by_model,{k:v[1000:] for k,v in states.items()}


def aggregate(runs,bins):
    need(len(runs)==6,'six_original_starts')
    windows={}
    for w in WINDOWS:
        hist={g:{k:np.mean([r['windows'][w]['histograms'][g][k]['probability'] for r in runs],axis=0).tolist()
                 for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}
        odd_even={g:{k:tvd(np.mean([runs[i]['windows'][w]['histograms'][g][k]['probability'] for i in (0,2,4)],axis=0),
                           np.mean([runs[i]['windows'][w]['histograms'][g][k]['probability'] for i in (1,3,5)],axis=0))
                     for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}
        states={k:{str(i):scalar([r['windows'][w]['states'][k][str(i)] for r in runs])
                   for i in range(4 if k=='phi2_psi2' else 3)} for k in STATE_KEYS}
        windows[w]={'scalars':{k:scalar([r['windows'][w]['means'][k] for r in runs]) for k in SCALARS},
                    'states':states,'histograms_equal_run':hist,'odd_even_TVD':odd_even}
    return {'per_run':runs,'windows':windows,
            'E_to_L_scalar_changes':{k:scalar([r['E_to_L_scalar_changes'][k] for r in runs]) for k in SCALARS},
            'E_vs_L_TVD_of_equal_run_histograms':{g:{k:tvd(windows['E']['histograms_equal_run'][g][k],
                windows['L']['histograms_equal_run'][g][k]) for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}}


def diagnostic_replay(seq,model,states,group,sampling,bins,state_sha):
    original=load(SOURCE/f'{seq}__{model}__DIAGNOSIS.json')
    need(original['state_definition_sha256']==state_sha,'state_definition_sha')
    need(original['sequence']==seq and original['mapping']==model
         and original['sampling_status']=='NOT_YET_SUFFICIENT'
         and original['AA_CG_compatibility']=='UNKNOWN','original_diagnostic_identity')
    plan=sampling.derive_block_plan(original['iat_by_run'],run_lengths=[39001]*6,dt_ns=.01)
    close(plan,original['block_plan'],'block_plan_from_saved_IAT/'+seq+'/'+model)
    for key in STATE_KEYS:
        binding={'schema':sampling.STATE_CONTRACT_SCHEMA,'contract_sha256':state_sha,
                 'state_ids':list(range(4 if key=='phi2_psi2' else 3)),
                 'definition_origin':'EXTERNALLY_FROZEN_PRE_OUTPUT'}
        series=[s[key] for s in states]
        close(sampling.assess_s2_state_exchange(series,state_contract=binding,dt_ns=.01),
              original['S2'][key],'S2/'+seq+'/'+model+'/'+key)
        close(sampling.assess_s3_population_drift(series,state_contract=binding),
              original['S3'][key],'S3/'+seq+'/'+model+'/'+key)
    for i,key in enumerate(bins.COLUMN_NAMES):
        if 'd_hat' in original['S1'][i]:
            close(group['windows']['C400']['odd_even_TVD']['primary'][key],
                  original['S1'][i]['d_hat'],'S1_point/'+seq+'/'+model+'/'+key)
    return {'original_diagnostic_sha256':sha(SOURCE/f'{seq}__{model}__DIAGNOSIS.json'),
            'sampling_status':original['sampling_status'],'AA_CG_compatibility':original['AA_CG_compatibility'],
            'block_plan':original['block_plan'],
            'S1':{key:{k:v for k,v in r.items() if k in ('status','reason','d_hat','r95_pair','d_low','d_high')}
                  for key,r in zip(bins.COLUMN_NAMES,original['S1'])},
            'S2':original['S2'],'S3':original['S3'],
            'S4_status':{k:v['status'] for k,v in original['S4'].items()},
            'S2_S3_replayed_from_original_saved_arrays':True,
            'block_plan_replayed_from_saved_IAT_not_IAT_reestimated':True,
            'full_bootstrap_recomputed':False}


def main():
    started=dt.datetime.now(dt.timezone.utc).isoformat()
    manifest,queue,assigned,bins,sampling,env,state,state_sha=setup()
    sequences={}
    for seq in SEQUENCES:
        rows={m:[] for m in MODELS};states=[]
        for i in range(1,7):
            rid=f'e2mono__{seq}__AA_C__s{i}'
            result,state_arrays=analyze_run(rid,assigned[rid],bins,env)
            for m in MODELS:rows[m].append(result[m])
            states.append(state_arrays)
            print(json.dumps({'event':'run_array_and_summary_checked','run':rid}),flush=True)
        sequences[seq]={}
        for m in MODELS:
            group=aggregate(rows[m],bins)
            group['diagnosis']=diagnostic_replay(seq,m,states,group,sampling,bins,state_sha)
            sequences[seq][m]=group
    contrasts={}
    for m in MODELS:
        contrasts[m]={}
        for w in WINDOWS:
            contrasts[m][w]={}
            for k in SCALARS:
                focal=np.asarray(sequences['WFD'][m]['windows'][w]['scalars'][k]['by_run'])
                reference=np.asarray(sequences['WDF'][m]['windows'][w]['scalars'][k]['by_run'])
                cross=focal[:,None]-reference[None,:]
                contrasts[m][w][k]={'difference_of_six_run_means':float(focal.mean()-reference.mean()),
                    'all36_cross_start_range':[float(cross.min()),float(cross.max())],
                    'all36_cross_start_differences':cross.tolist(),
                    'state':('NEGATIVE_RANGE_SEPARATION' if cross.max()<0 else
                             'POSITIVE_RANGE_SEPARATION' if cross.min()>0 else 'UNRESOLVED_RANGE'),
                    'range_is_not_confidence_interval':True,'cross_sequence_pairing':False}
    out={'schema':'E2-C400-saved-array-closure-v1','status':'SCIENTIFIC_CLOSURE_PREPARED_PENDING_ROOT_ACCEPTANCE',
         'started_UTC':started,'completed_UTC':dt.datetime.now(dt.timezone.utc).isoformat(),
         'physical_runs':12,'configuration':'AA-C','two_mappings_not_two_atomistic_replicates':True,
         'windows':{'E':'10–200 ns','L':'(200,400] ns','C400':'10–400 ns'},
         'scope':'WDF/WFD original six starts each, 400 ns',
         'source_manifest_sha256':sha(HERE/'SOURCE_MANIFEST.json'),
         'reading_note_sha256':sha(HERE/'READING_NOTE.md'),'program_sha256':sha(Path(__file__)),
         'state_definition':state,'state_definition_sha256':state_sha,
         'checks_by_category':CHECKS,'checks_total':sum(CHECKS.values()),'max_numeric_replay_difference':MAX_DIFF,
         'sampling_status':'NOT_YET_SUFFICIENT','AA_CG_compatibility':'UNKNOWN',
         'bootstrap_or_IAT_reestimated':False,'raw_trajectory_read':False,'new_MD':False,
         'sequences':sequences,'WFD_minus_WDF':contrasts}
    put(HERE/'RESULTS.json',out)
    lines=['# E2-C free G6 400 ns: scientific closure from saved arrays','',
           'Original 12 runs, six starts per sequence; the two projections reuse the same AA-C trajectories. ROOT scientific acceptance pending the main executor.',
           f'Generated after the pre-read note was fixed. Verification assertions {out["checks_total"]}, largest summary/diagnostic numerical difference {MAX_DIFF:.3g}.',
           '117 source files, about 328 MB, retrieved read-only; no trajectory decoding, bootstrap/IAT re-estimation, remote writes or new MD.','',
           '## Distance and time change for each member','',
           '|Member/projection|E d/nm|L d/nm|C400 d/nm|Per-run L−E range/nm|E/L d-TVD|C400 odd/even d-TVD|',
           '|---|---:|---:|---:|---|---:|---:|']
    for seq in SEQUENCES:
        for m in MODELS:
            g=sequences[seq][m];v=[g['windows'][w]['scalars']['d']['equal_run_mean'] for w in WINDOWS]
            r=g['E_to_L_scalar_changes']['d']['run_mean_range']
            lines.append(f'|{seq}/{m}|{v[0]:.6f}|{v[1]:.6f}|{v[2]:.6f}|[{r[0]:+.6f},{r[1]:+.6f}]|'
                         f'{g["E_vs_L_TVD_of_equal_run_histograms"]["primary"]["d"]:.6f}|'
                         f'{g["windows"]["C400"]["odd_even_TVD"]["primary"]["d"]:.6f}|')
    lines+=['','## WFD−WDF fixed-horizon distance comparison','',
            '|Projection/window|Difference of six-run means/nm|Range of all 36 cross-start differences/nm|Descriptive state|','|---|---:|---|---|']
    for m in MODELS:
        for w in WINDOWS:
            r=contrasts[m][w]['d'];a,b=r['all36_cross_start_range']
            lines.append(f'|{m}/{w}|{r["difference_of_six_run_means"]:+.6f}|[{a:+.6f},{b:+.6f}]|{r["state"]}|')
    lines+=['','The full seven distributions, the two fixed grids, per-run chemical states/periodic quantities, E/L changes and the original diagnostic reasons are in RESULTS.json.',
            'TVD and the raw start ranges describe the observed data and are not equilibrium errors; the 36 cross differences do not add independent replicates.',
            'S2/S3 replayed from the original saved chemical arrays with the original core; the stored d_hat of S1 additionally checked against the original grid odd/even TVD.',
            'The block plan is only re-derived from the original IAT results; IAT was not re-estimated and no full bootstrap was run. Sampling/compatibility not upgraded.']
    (HERE/'RESULTS.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps({'event':'complete','checks':out['checks_total'],'max_difference':MAX_DIFF,
                      'results_sha256':sha(HERE/'RESULTS.json')}),flush=True)


if __name__=='__main__':main()
