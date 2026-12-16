#!/usr/bin/env python3
"""Independent small-array audit of the original six-start SWWKS AA-F unit.

No official reader/diagnose_group function is imported. Frozen definitions are
read as literals; state counts and the Geyer IAT are independently implemented.
The latter uses scipy.signal.fftconvolve rather than the production FFT code.
This checks finite-period delivery, not native trajectory reconstruction or ROOT.
"""
from pathlib import Path
from datetime import datetime, timezone
import ast
import hashlib
import json
import math
import os

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
from scipy.signal import fftconvolve

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
CLUSTER=BASE.parent
PROJECT=next(p for p in BASE.parents if p.name=='project')
PACKAGE=CLUSTER/'MONOMER_AAF30/package'
CANDIDATE=BASE/'SWWKS_SIX_START_CANDIDATE'
DT=.01
DISCARD=1000
EXTRAS=('orientation_1_2','orientation_2_3','orientation_3_4','orientation_4_5',
        'BBB_1_2_3','BBB_2_3_4','BBB_3_4_5','B_nm','S_nm','R_nm','B_dot_S_nm2','cos_B_S')
ROTS=('aromatic1_chi1','aromatic1_chi2','aromatic2_chi1','aromatic2_chi2',
      'lys_chi1','lys_chi2','lys_chi3','lys_chi4','ser1_chi1','ser5_chi1')
checks=0
floats=0
max_float_error=0.
max_iat_error=0.


def need(ok,msg):
    global checks
    checks+=1
    if not ok:raise AssertionError(msg)


def load(p):return json.loads(Path(p).read_text())
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def relative(p):return str(Path(p).relative_to(PROJECT))


def literal(path,name):
    for node in ast.parse(path.read_text()).body:
        if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id==name for t in node.targets):
            return ast.literal_eval(node.value)
    raise KeyError(name)


def compare(a,b,path='',tol=1e-12):
    global floats,max_float_error,max_iat_error
    if isinstance(a,dict):
        need(set(a)<=set(b),'missing_keys:'+path)
        for k,v in a.items():compare(v,b[k],path+'/'+str(k),tol)
    elif isinstance(a,(list,tuple)):
        need(len(a)==len(b),'length:'+path)
        for i,(u,v) in enumerate(zip(a,b)):compare(u,v,path+'/'+str(i),tol)
    elif isinstance(a,float):
        floats+=1
        err=abs(a-float(b))
        if '/IAT/' in path:max_iat_error=max(max_iat_error,err)
        else:max_float_error=max(max_float_error,err)
        need(math.isclose(a,float(b),rel_tol=1e-10,abs_tol=tol),f'value:{path}:{a}!={b}')
    else:need(a==b,f'value:{path}:{a}!={b}')


def scalar_iat(raw,kind='continuous'):
    x=np.asarray(raw,dtype=float);n=x.size
    need(x.ndim==1 and n>=32 and bool(np.isfinite(x).all()),'IAT_input')
    if float(np.ptp(x))<=32*np.finfo(float).eps*max(1.,float(np.abs(x).max())):
        return {'status':'STATE_INDICATOR_NOT_ESTIMABLE' if kind=='state_indicator' else 'CONTINUOUS_CONSTANT_UNKNOWN',
                'n_frames':n,'tau_frames':None,'tau_ns':None,'effective_independent_samples':None}
    centered=x-x.mean()
    # Independent convolution implementation of unbiased autocovariance.
    covariance=fftconvolve(centered,centered[::-1],mode='full')[n-1:]/np.arange(n,0,-1,dtype=float)
    correlation=covariance/covariance[0]
    pairs=correlation[:2*(n//2)].reshape(-1,2).sum(axis=1)
    stop=np.flatnonzero((pairs<=0)|~np.isfinite(pairs))
    if stop.size:pairs=pairs[:stop[0]]
    monotone=np.minimum.accumulate(pairs)
    tau=-.5+float(monotone.sum())
    need(math.isfinite(tau) and tau>0,'IAT_tau')
    return {'status':'IAT_ESTIMATED','n_frames':n,'tau_frames':tau,'tau_ns':tau*DT,
            'effective_independent_samples':n/(2*tau)}


def periodic_iat(x):
    r=np.asarray(x)*np.pi/180
    a=scalar_iat(np.sin(r));b=scalar_iat(np.cos(r))
    need(a['status']==b['status']=='IAT_ESTIMATED','periodic_components_estimable')
    c=max((a,b),key=lambda v:v['tau_frames'])
    return dict(c,sin=a,cos=b)


def wrapped(x):return (np.asarray(x)+180)%360-180
def rotamer(x):
    a=wrapped(x);out=np.full(a.shape,2,dtype=int)
    out[(a>=-120)&(a<0)]=0;out[(a>=0)&(a<120)]=1
    return out
def backbone(phi,psi):
    p,q=wrapped(phi),wrapped(psi);out=np.zeros(p.shape,dtype=int)
    out[p>=0]=3
    outside=(q>50)|(q<=-120)
    out[(p<0)&outside&(p<-90)]=1
    out[(p<0)&outside&(p>=-90)]=2
    return out


def exchange(runs,states):
    pops={s:float(np.mean([np.count_nonzero(x==s)/len(x) for x in runs])) for s in states}
    major=[s for s in states if pops[s]>=.05];records=[];by_run={}
    for state in major:
        visits=sum(bool(np.any(x==state)) for x in runs)
        counts=[]
        for x in runs:
            starts=np.r_[0,1+np.flatnonzero(x[1:]!=x[:-1])]
            ends=np.r_[starts[1:],len(x)]
            c=sum(bool(start>0 and x[start]==state and x[start-1] in major and
                       x[start-1]!=state and end-start>=11)
                  for start,end in zip(starts,ends))
            counts.append(c)
        entries=sum(counts) if len(major)>1 else 0
        by_run[str(state)]=counts
        records.append({'state_id':state,'equal_run_population':pops[state],'visited_runs':visits,
                        'sustained_entries_from_other_major':entries,
                        'entry_requirement':'NOT_APPLICABLE_SINGLE_MAJOR' if len(major)==1 else 10,
                        'pass':visits>=4 and (len(major)==1 or entries>=10)})
    return {'status':'PASS' if records and all(r['pass'] for r in records) else 'FAIL',
            'major_states':major,'sustain_intervals':10,'sustain_frames':11,'states':records},by_run


def drift(runs,states):
    pops={s:float(np.mean([np.count_nonzero(x==s)/len(x) for x in runs])) for s in states}
    blocks=[np.array_split(x,4) for x in runs];records=[]
    for state in states:
        if pops[state]<.05:continue
        population=[float(np.mean([np.count_nonzero(x[j]==state)/len(x[j]) for x in blocks])) for j in range(4)]
        endpoint=abs(population[3]-population[0])
        monotone=(all(a<=b for a,b in zip(population,population[1:])) or
                  all(a>=b for a,b in zip(population,population[1:])))
        bad=monotone and max(population)-min(population)>.05
        records.append({'state_id':state,'population_by_block':population,
                        'block1_block4_abs_difference':endpoint,'monotonic_drift_gt_0_05':bad,
                        'pass':endpoint<=.05 and not bad})
    return {'status':'PASS' if records and all(x['pass'] for x in records) else 'FAIL','states':records}


def block_plan(iats):
    maximums=[max(x['tau_frames'] for x in row if x['status']=='IAT_ESTIMATED') for row in iats]
    maximum=max(maximums);b=int(math.ceil(5*maximum));two=2*b;reasons=[]
    for i,tau in enumerate(maximums,1):
        if 39001<math.ceil(50*tau):reasons.append(f'run_{i}:effective_length_lt_50tau')
        if 39001//two<5:reasons.append(f'run_{i}:fewer_than_5_full_2b_blocks')
    return {'status':'BLOCK_APPROX_UNCALIBRATED' if reasons else 'BLOCK_APPROX_CALIBRATED',
            'reasons':reasons,'tau_frames_by_run':maximums,'max_tau_frames':maximum,'max_tau_ns':maximum*DT,
            'state_indicator_constant_counts':[{'run_index':i+1,'count':sum(x['status']=='STATE_INDICATOR_NOT_ESTIMABLE' for x in row)} for i,row in enumerate(iats)],
            'b_frames':b,'two_b_frames':two,'b_ns':b*DT,'two_b_ns':two*DT,
            'run_lengths':[39001]*len(iats),'run_count':len(iats),
            'min_full_blocks_b':39001//b,'min_full_blocks_2b':39001//two}


def main():
    global checks
    candidate=load(CANDIDATE/'INTEGRATION_CANDIDATE.json')
    need(candidate['physical_runs']==6 and candidate['newly_recovered_runs']==1 and candidate['mapping_views']==2,'scope')
    for path,h in candidate['source_pins'].items():need(sha(path)==h,'source_pin:'+path)
    manifest=load(PACKAGE/'MANIFEST.json')
    for name,h in manifest['files'].items():need(sha(PACKAGE/name)==h,'frozen_package:'+name)
    reader=PACKAGE/'E5/reader.py';kernel=PACKAGE/'E5/kernels/mono_sampling_diagnostics.py'
    definition=literal(reader,'STATE_DEFINITION')
    state_sha=hashlib.sha256(json.dumps(definition,sort_keys=True).encode()).hexdigest()
    compare({'discard_ns':10,'dt_ns':.01,'major_population':.05,'major_visited_runs':4,
             'major_entries':10,'sustained_ns':.1,'n_bootstrap':10000,'seed':734920},definition,'frozen_definition')
    compare(list(ROTS),definition['rotamer_states'],'rotamers')
    frozen={'MIN_BLOCKS_AT_2B':5,'S1_DELTA':.10,'MAJOR_STATE_MIN_POPULATION':.05,
            'MAJOR_STATE_MIN_RUNS':4,'MAJOR_STATE_MIN_ENTRIES':10,'MIN_SUSTAIN_NS':.1,
            'S3_MAX_DRIFT':.05,'S4_MAX_GROUP_SE':.02}
    for key,val in frozen.items():compare(val,literal(kernel,key),'frozen_kernel/'+key)
    expected={r['run_id']:r for r in load(PACKAGE/'QUEUE.json')['runs']}
    paths={}
    for p in candidate['source_pins']:
        pp=Path(p)
        if pp.name=='TECHNICAL_COMPLETE.json':paths[load(pp)['run']['run_id']]=pp.parent
    rows=[];chemistry=[];models={'M2':[],'M3':[]};extra={'M2':[],'M3':[]};source_pins={}
    for i in range(1,7):
        rid=f'e5mono__SWWKS__AA_F__s{i}';p=paths[rid]
        tech=load(p/'TECHNICAL_COMPLETE.json');summary=load(p/'SCIENCE/RUN_SUMMARY.json')
        need(tech['run']==expected[rid] and tech['terminal']=={'step':200000000,'time_ps':400000,'ns':400},'run_identity_terminal')
        need(summary['frames']==40001 and summary['analysis_frames']==39001 and summary['reader_sha256']==sha(reader),'readout_scope')
        need(summary['source_technical_sha256']==sha(p/'TECHNICAL_COMPLETE.json') and summary['array_sha256']==sha(p/'SCIENCE/ARRAYS.npz') and summary['chemical_sha256']==sha(p/'SCIENCE/CHEMICAL.json'),'source_closure')
        source_pins.update({relative(p/n):sha(p/n) for n in ('TECHNICAL_COMPLETE.json','SCIENCE/RUN_SUMMARY.json','SCIENCE/ARRAYS.npz','SCIENCE/CHEMICAL.json','NATIVE_IDENTITY.json')})
        with np.load(p/'SCIENCE/ARRAYS.npz',allow_pickle=False) as z:
            need(z['time_ns'].shape==(40001,) and np.allclose(z['time_ns'],np.arange(40001)*DT,rtol=0,atol=1e-7),'time_grid')
            for model in models:
                x=z[model];e=z[model+'_extra']
                need(x.shape==(40001,4) and e.shape==(40001,12) and np.isfinite(x).all() and np.isfinite(e).all(),'array_shape_finite')
                models[model].append(x[DISCARD:].copy());extra[model].append(e[DISCARD:].copy())
        raw=load(p/'SCIENCE/CHEMICAL.json');need(len(raw)==40001,'chemical_frames')
        keys=[k for k,v in raw[0].items() if v is not None and not k.endswith('resname')]
        c={key:np.fromiter((float(r[key]) for r in raw[DISCARD:]),dtype=float,count=39001) for key in keys}
        for a in c.values():need(np.isfinite(a).all(),'chemical_finite')
        chemistry.append(c);del raw
        rows.append({'run_id':rid,'source':relative(p),'preparation_repaired':i==2,
                     'physical_image_lower_bound_min_nm':summary['physical_image_lower_bound_min_nm'],
                     'whole_closure_max_nm':summary['whole_closure_max_nm']})
    state_runs={}
    for r in (2,3,4):state_runs[f'phi{r}_psi{r}']=([backbone(c[f'phi{r}'],c[f'psi{r}']) for c in chemistry],list(range(4)))
    for key in ROTS:state_runs[key]=([rotamer(c[key]) for c in chemistry],list(range(3)))
    s2={};s3={};entries={}
    for key,(runs,ids) in state_runs.items():s2[key],entries[key]=exchange(runs,ids);s3[key]=drift(runs,ids)
    result_models={}
    for model in models:
        signed=load(CANDIDATE/f'SWWKS__{model}__DIAGNOSIS.json')
        need(signed['state_definition_sha256']==state_sha,'state_definition_sha')
        iats=[];labels=[];perrun=[]
        for x,e,c in zip(models[model],extra[model],chemistry):
            values=[scalar_iat(x[:,0]),scalar_iat(x[:,3])];names=['mapped:d','mapped:theta_BBB']
            for j in range(4):values.append(periodic_iat(e[:,j]));names.append('extra:'+EXTRAS[j])
            for j in (4,5,6,7,8,10,11):values.append(scalar_iat(e[:,j]));names.append('extra:'+EXTRAS[j])
            for key in ('r_cc','theta_pp'):values.append(scalar_iat(c[key]));names.append('native:'+key)
            for key in c:
                if key in ('r_cc','theta_pp'):continue
                values.append(periodic_iat(c[key]));names.append('native:'+key)
            run_index=len(iats)
            for key,(runs,ids) in state_runs.items():
                for state in ids:values.append(scalar_iat((runs[run_index]==state).astype(int),'state_indicator'));names.append(f'state:{key}={state}')
            iats.append(values);labels.append(names)
            peak=max((v['tau_ns'],n) for v,n in zip(values,names) if v['status']=='IAT_ESTIMATED')
            perrun.append({'run_id':rows[run_index]['run_id'],'max_tau_ns':peak[0],'max_tau_observable':peak[1],
                           'full_d_mean_nm':float(x[:,0].mean()),
                           'early_d_mean_nm':float(x[:19001,0].mean()),'late_d_mean_nm':float(x[19001:,0].mean())})
        need(all(len(x)==len(y) for x,y in zip(iats,signed['iat_by_run'])),'IAT_scope_count')
        compare(iats,signed['iat_by_run'],f'{model}/IAT',tol=1e-7)
        plan=block_plan(iats);compare(plan,signed['block_plan'],f'{model}/block_plan',tol=1e-7)
        halves=[block_plan([iats[i] for i in indices]) for indices in ((0,2,4),(1,3,5))]
        need(all(p['status']=='BLOCK_APPROX_UNCALIBRATED' for p in halves),'S1_halves_expected_uncalibrated')
        need(len(signed['S1'])==7,'S1_seven')
        for row in signed['S1']:compare({'status':'UNKNOWN','reason':'INDEPENDENT_THREE_RUN_BLOCK_PLAN_UNCALIBRATED','split':[[1,3,5],[2,4,6]]},row,model+'/S1')
        for key in state_runs:
            compare(s2[key],signed['S2'][key],model+'/S2/'+key)
            compare(s3[key],signed['S3'][key],model+'/S3/'+key)
            compare({'status':'UNKNOWN','reason':'BLOCK_APPROX_UNCALIBRATED'},signed['S4'][key],model+'/S4/'+key)
        compare([r['full_d_mean_nm'] for r in perrun],signed['empirical_d_run_means'],model+'/d_means')
        need(not signed['sampling_valid'] and signed['sampling_status']=='NOT_YET_SUFFICIENT' and signed['AA_CG_compatibility']=='UNKNOWN','no_promotion')
        old=[r['full_d_mean_nm'] for j,r in enumerate(perrun) if j!=1]
        result_models[model]={'block_plan':plan,'independent_three_start_plans':halves,'per_run':perrun,
                              'recovered_s2_d_mean_within_old_five_range':min(old)<=perrun[1]['full_d_mean_nm']<=max(old),
                              'S1_status':'UNKNOWN','S2_statuses':{k:v['status'] for k,v in s2.items()},
                              'S3_statuses':{k:v['status'] for k,v in s3.items()},'S4_status':'UNKNOWN',
                              'sampling_status':'NOT_YET_SUFFICIENT','AA_CG_compatibility':'UNKNOWN'}
    need(sha(BASE/'COLLECTED/remote/runs/e5mono__SWWKS__AA_F__s2/PREPARATION_REPAIR.json')==candidate['preparation_repair_sha256'],'repair_pin')
    out={'UTC':datetime.now(timezone.utc).isoformat(),'status':'INDEPENDENT_SWWKS_SIX_START_AUDIT_PASS',
         'science_delivery_recommendation':'ACCEPT_FINITE_400NS_RESULT_WITH_SAMPLING_LIMITATIONS',
         'ROOT_signed_here':False,'physical_runs':6,'mapping_views':2,'source_pins_verified':len(candidate['source_pins']),
         'assertions':checks,'numeric_comparisons':floats,'max_non_IAT_absolute_error':max_float_error,'max_IAT_absolute_error':max_iat_error,
         'scope':'independent small-array statistics; no native trajectory decode, new MD or external access',
         'method':'own state RLE counts and equal-run block populations; scipy convolution Geyer reconstruction; no original reader import',
         'models':result_models,'S2':s2,'S2_entries_by_run':entries,'S3':s3,'physical_checks':rows,
         'source_pins':source_pins,'code_pins':{relative(p):sha(p) for p in [Path(__file__),reader,kernel,BASE/'integrate_swwks.py',CANDIDATE/'INTEGRATION_CANDIDATE.json']},
         'no_automatic_extension':True,'sampling_promoted':False,'AA_CG_compatibility':'UNKNOWN'}
    tmp=HERE/'INDEPENDENT_REVIEW.json.tmp';tmp.write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n');tmp.replace(HERE/'INDEPENDENT_REVIEW.json')
    print(json.dumps({k:out[k] for k in ['status','assertions','numeric_comparisons','max_non_IAT_absolute_error','max_IAT_absolute_error']}))


if __name__=='__main__':main()
