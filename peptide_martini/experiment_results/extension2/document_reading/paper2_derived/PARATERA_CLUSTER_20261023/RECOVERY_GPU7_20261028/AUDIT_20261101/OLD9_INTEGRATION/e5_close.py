#!/usr/bin/env python3
"""Array-only original E5-C18 closure; frozen diagnosis, no new gates or MD."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
from pathlib import Path
from datetime import datetime, timezone
import argparse, concurrent.futures, hashlib, importlib.util, json, subprocess, sys
import numpy as np

HERE = Path(__file__).resolve().parent
RECOVERY = HERE.parents[1]
DER = RECOVERY.parents[1]
E5 = DER / 'BJ1_E5_PENTA_AAC18_20261025'
OLD = E5 / 'SCIENTIFIC_CLOSURE_20261028/SOURCE<node>/e5_penta_AAC18_20261025/runs'
NEW = RECOVERY / 'COLLECTED/remote/bj1/runs'

def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def read(path): return json.loads(Path(path).read_text())
def need(ok, why):
    if not ok: raise ValueError(why)
def save(path, value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n');tmp.replace(path)
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    value=importlib.util.module_from_spec(spec);sys.modules[name]=value;spec.loader.exec_module(value);return value
def original_reader():
    sys.path.insert(0,str(E5/'package'))
    return module('original_e5_reader',E5/'package/read_e5.py')

def audit():
    reader=original_reader()
    independent=module('existing_e5_independent',E5/'SCIENTIFIC_CLOSURE_20261028/independent_review.py')
    expected={f'e5mono__{s}__AA_C__s{i}'for s,starts in [('SKWWS',(5,6)),('SWKWS',(5,6)),('SWWKS',(2,4,5,6))]for i in starts}
    need({p.name for p in NEW.iterdir()}==expected,'exact_original_new_eight')
    sources={};rows=[]
    for seq in ('SKWWS','SWKWS','SWWKS'):
        sources[seq]=[]
        for start in range(1,7):
            rid=f'e5mono__{seq}__AA_C__s{start}'
            d=NEW/rid if rid in expected else OLD/rid
            summary=read(d/'SCIENCE/RUN_SUMMARY.json');technical=read(d/'TECHNICAL_COMPLETE.json')
            need(summary['run_id']==rid and summary['sequence']==seq and summary['start']==f's{start}','exact_run_identity')
            need(summary['readout_complete'] and summary['frames']==40001 and summary['analysis_frames']==39001,'original400_complete')
            need(summary['reader_sha256']==sha(E5/'package/read_e5.py') and summary['state_definition_sha256']==reader.STATE_SHA,'original_reader_and_state')
            need(summary['source_technical_sha256']==sha(d/'TECHNICAL_COMPLETE.json'),'native_receipt_binding')
            need(technical['run']['expected_ns']==400 and technical['run']['run_id']==rid,'original_scope')
            pins={name:sha(d/name)for name in ('TECHNICAL_COMPLETE.json','NATIVE_IDENTITY.json','md.TPR.json','SCIENCE/ARRAYS.npz','SCIENCE/CHEMICAL.json','SCIENCE/RUN_SUMMARY.json')}
            need(pins['SCIENCE/ARRAYS.npz']==summary['array_sha256'] and pins['SCIENCE/CHEMICAL.json']==summary['chemical_sha256'],'payload_SHA')
            sources[seq].append({'run_id':rid,'directory':str(d),'source_sha256':pins,'new_from_old9':rid in expected})
            if rid not in expected: continue
            tpr=read(d/'md.TPR.json')
            need(tpr['sha256']==technical['files']['md.tpr'],'TPR_native_chain')
            need(summary['physical_image_lower_bound_min_nm']>max(tpr['effective_cutoffs_nm'].values()) and summary['whole_closure_max_nm']<1e-5,'original_PBC_vs_cutoffs')
            chemistry=read(d/'SCIENCE/CHEMICAL.json');independent.chemical_check(chemistry,40001,True)
            empirical={}
            with np.load(d/'SCIENCE/ARRAYS.npz',allow_pickle=False)as z:
                need(set(z.files)=={'time_ns','volume_nm3','M2','M2_extra','M2_BS','M3','M3_extra','M3_BS'},'array_fields')
                need(np.allclose(z['time_ns'],np.arange(40001)*.01,rtol=0,atol=1e-10),'cumulative_grid')
                need(np.isfinite(z['volume_nm3']).all() and (z['volume_nm3']>0).all(),'box_volumes')
                for model in ('M2','M3'):
                    x,e,bs=z[model],z[model+'_extra'],z[model+'_BS']
                    need(x.shape==(40001,4)and e.shape==(40001,12)and bs.shape==(40001,9),'mapped_dimensions')
                    need(all(np.isfinite(a).all()for a in (x,e,bs)),'mapped_finite')
                    need(np.allclose(bs[:,:3]+bs[:,3:6],bs[:,6:],rtol=0,atol=1e-12),'B_plus_S')
                    need(np.allclose(np.linalg.norm(bs[:,6:],axis=1),x[:,0],rtol=0,atol=1e-10),'d_vector_norm')
                    need(np.array_equal(x[:,[1,2,3]],e[:,[1,2,5]]),'core_full_column_alignment')
                    empirical[model]={}
                    for win,(a,b)in independent.WINDOWS.items():
                        xx,ee=x[a:b],e[a:b];stored=summary['windows'][model][win]
                        need(stored['frames']==b-a,'original_half_windows')
                        for j,key in enumerate(independent.FIELDS):
                            value=independent.circular(xx[:,j])[0]if j in (1,2)else xx[:,j].mean()
                            independent.near(value,stored['means'][key],rid+'/'+model+'/'+win+'/'+key,j in (1,2))
                        for j,key in enumerate(independent.EXTRA):
                            value=independent.circular(ee[:,j])[0]if j<4 else ee[:,j].mean()
                            independent.near(value,stored['extra_means'][key],rid+'/'+key,j<4)
                        for grid in independent.GRIDS:
                            for key,h in independent.histograms(xx,grid).items():
                                need(np.allclose(h,stored['histograms'][grid][key],rtol=0,atol=1e-15),'independent_frozen_histogram:'+key)
                        empirical[model][win]={**stored['means'],'r_cc_nm':float(np.mean([v['r_cc']for v in chemistry[a:b]])),
                                               'theta_pp_deg':float(np.mean([v['theta_pp']for v in chemistry[a:b]]))}
            rows.append({'run_id':rid,'status':'INDEPENDENT_SAVED_ARRAY_CHECK_PASS_PENDING_ROOT','empirical':empirical})
    result={'UTC':datetime.now(timezone.utc).isoformat(),'status':'E5_NEW_EIGHT_CHECKED_PENDING_SIX_START_UNITS',
            'new_runs':8,'total_E5_C_runs':18,'mapping_readouts':36,'sources':sources,'new_run_results':rows,
            'original_reader_sha256':sha(E5/'package/read_e5.py'),'state_definition_sha256':reader.STATE_SHA,
            'original_independent_auditor_sha256':sha(E5/'SCIENTIFIC_CLOSURE_20261028/independent_review.py'),
            'independent_checks':dict(independent.checks),'maximum_numeric_error':independent.max_error,
            'ROOT_acceptance':False,'new_MD':False,'coordinates_redecoded':False,'AA_CG_compatibility':'UNKNOWN'}
    save(HERE/'E5_INPUTS_AND_AUDIT.json',result)
    print(json.dumps({'status':result['status'],'new_runs':8,'total':18,'checks':sum(independent.checks.values())},ensure_ascii=False))

def unit(seq,model):
    config=read(HERE/'E5_INPUTS_AND_AUDIT.json');reader=original_reader()
    need(sha(E5/'package/read_e5.py')==config['original_reader_sha256'],'reader_unchanged')
    rows=config['sources'][seq];arrays=[];extras=[];chemistry=[]
    for row in rows:
        d=Path(row['directory'])
        need(all(sha(d/name)==digest for name,digest in row['source_sha256'].items()),'input_unchanged')
        with np.load(d/'SCIENCE/ARRAYS.npz',allow_pickle=False)as z:
            arrays.append(z[model].copy());extras.append(z[model+'_extra'].copy())
        chemistry.append(read(d/'SCIENCE/CHEMICAL.json'))
    result=reader.clean(reader.diagnose_group(arrays,chemistry,extras,n_bootstrap=10000,seed=734920))
    result.update(sequence=seq,mapping=model,configuration='AA-C',physical_runs=6,ROOT_acceptance=False,
                  empirical_d_run_means=[float(x[1000:,0].mean())for x in arrays],source_rows=rows,
                  source_input_audit_sha256=sha(HERE/'E5_INPUTS_AND_AUDIT.json'))
    save(HERE/f'E5/{seq}__{model}__DIAGNOSIS.json',result)
    return {'sequence':seq,'mapping':model,'sampling_status':result['sampling_status'],'block_plan':result['block_plan']['status']}

def run_units():
    jobs=[(s,m)for s in ('SKWWS','SWKWS','SWWKS')for m in ('M2','M3')]
    state={'UTC_start':datetime.now(timezone.utc).isoformat(),'status':'RUNNING_ORIGINAL_E5_DIAGNOSTICS','jobs':jobs,'completed':[],'ROOT_acceptance':False,'new_MD':False}
    save(HERE/'E5_UNIT_PROGRESS.json',state)
    with concurrent.futures.ProcessPoolExecutor(max_workers=2)as pool:
        futures={pool.submit(unit,*job):job for job in jobs}
        for future in concurrent.futures.as_completed(futures):
            state['completed'].append(future.result());state['UTC']=datetime.now(timezone.utc).isoformat();save(HERE/'E5_UNIT_PROGRESS.json',state)
    state.update(status='ORIGINAL_E5_SIX_MAPPING_UNITS_COMPLETE_PENDING_ROOT',UTC_end=datetime.now(timezone.utc).isoformat())
    save(HERE/'E5_UNIT_PROGRESS.json',state)
    print(json.dumps(state,ensure_ascii=False))

def start_units():
    with (HERE/'E5_units.stdout').open('ab')as out,(HERE/'E5_units.stderr').open('ab')as err:
        process=subprocess.Popen([sys.executable,'-B',str(Path(__file__).resolve()),'run-units'],stdout=out,stderr=err,start_new_session=True,
                                 preexec_fn=lambda:os.nice(10))
    receipt={'UTC':datetime.now(timezone.utc).isoformat(),'pid':process.pid,'max_CPU_workers':2,
             'scope':'Original E5-C18, six mapping diagnoses only; no SSH/MD',
             'n_bootstrap':10000,'seed':734920,'automatic_extension':False,'ROOT_acceptance':False}
    save(HERE/'E5_UNIT_LAUNCH.json',receipt);print(json.dumps(receipt))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=('audit','run-units','start-units'));args=p.parse_args()
    {'audit':audit,'run-units':run_units,'start-units':start_units}[args.action]()
