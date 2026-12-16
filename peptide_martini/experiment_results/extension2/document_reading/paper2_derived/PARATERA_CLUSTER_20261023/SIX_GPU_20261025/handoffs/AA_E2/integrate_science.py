"""Descriptive E2 C/F integration on the original common measurement contract.

Reads only local saved arrays and previously accepted scientific records.
Never estimates IAT/bootstrap, accesses a remote service, or changes MD.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
import sys

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
sys.dont_write_bytecode = True
import numpy as np

HERE = Path(__file__).resolve().parent
CLUSTER = HERE.parents[2]
CLOSE = CLUSTER.parent/'M3_E2_G6_AA_MONOMER24_20261024/SCIENTIFIC_CLOSURE_20261028'
AUDIT = CLUSTER/'SIX_GPU_20261025/AUDIT_20261101'
F_PACKAGE = CLUSTER/'MONOMER_AAF30/package/E2'
F_SOURCE = CLUSTER/'AA_REMAINING_20261025/dispatch/COLLECTED/remote/MONOMER_AAF30'
W = {'EARLY': slice(1000, 20001), 'LATE': slice(20001, 40001), 'FULL': slice(1000, 40001)}
CW = {'EARLY':'E', 'LATE':'L', 'FULL':'C400'}
PINS = {}
CHECKS = 0


def sha(path):
    path = Path(path)
    value = hashlib.sha256(path.read_bytes()).hexdigest()
    PINS[str(path.resolve())] = value
    return value


def load(path):
    sha(path)
    return json.loads(Path(path).read_text())


def need(ok, reason):
    global CHECKS
    CHECKS += 1
    if not bool(ok):
        raise ValueError(reason)


def close(x, y, reason):
    x, y = np.asarray(x, float), np.asarray(y, float)
    need(x.shape == y.shape and np.allclose(x, y, atol=1e-12, rtol=0), reason)


def tvd(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    need(x.shape == y.shape and abs(x.sum()-1)<1e-12 and abs(y.sum()-1)<1e-12, 'TVD comparable normalized vectors')
    return float(.5*np.abs(x-y).sum())


def difference(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    d = x[:,None]-y[None,:]
    return {'difference_equal_six_run_means':float(x.mean()-y.mean()),
            'all36_cross_run_range':[float(d.min()), float(d.max())],
            'range_is_not_CI':True, 'cross_runs_are_not_36_independent_samples':True,
            'unpaired_distribution_comparison':True}


def main():
    c = load(CLOSE/'RESULTS.json')
    f = load(AUDIT/'NEW_SCIENCE_AUDIT.json')
    ca = load(CLOSE/'ROOT_ACCEPTANCE.json')
    fa = load(AUDIT/'ROOT_ACCEPTANCE.json')
    need(sha(CLOSE/'RESULTS.json')==ca['files_sha256']['RESULTS.json'], 'accepted C result SHA')
    need(sha(AUDIT/'NEW_SCIENCE_AUDIT.json')==fa['pins'][str((AUDIT/'NEW_SCIENCE_AUDIT.json').relative_to(Path.cwd()))], 'accepted F result SHA')
    need(c['physical_runs']==12 and len(f['E2_complete_groups'])==4, 'original C12 F12 complete units')
    common_files = ['MAPPING_RULES.json','CG_TEMPLATES.json','kernels/mono_bin_contract.py',
                    'kernels/mono_sampling_diagnostics.py','kernels/mono_read_before_v2_consumer_v0_1.py']
    common = {}
    for name in common_files:
        h = sha(CLOSE/'SOURCE/package'/name)
        need(h==sha(F_PACKAGE/name), 'common measurement bytes '+name)
        common[name] = h
    spec = importlib.util.spec_from_file_location('e2_integration_bins', F_PACKAGE/'kernels/mono_bin_contract.py')
    bins = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = bins
    spec.loader.exec_module(bins)
    views = {}
    for config in ('AA-C','AA-F'):
        for seq in ('WDF','WFD'):
            for model in ('M2','M3'):
                v = c['sequences'][seq][model] if config=='AA-C' else f['E2_complete_groups'][seq+'_'+model]
                diagnostic = load((CLOSE/'SOURCE' if config=='AA-C' else F_SOURCE)/f'{seq}__{model}__DIAGNOSIS.json')
                need(diagnostic['state_definition_sha256']==c['state_definition_sha256'], 'common frozen ASP state')
                need(diagnostic['sampling_status']=='NOT_YET_SUFFICIENT' and diagnostic['AA_CG_compatibility']=='UNKNOWN', 'retain actual sampling')
                perrun = v['per_run'] if config=='AA-C' else sorted(
                    [r for r in f['monomer_perrun'] if r['scope']=='E2' and r['sequence']==seq and r['model']==model], key=lambda r:r['start'])
                need([r['start'] for r in perrun]==['s'+str(i) for i in range(1,7)], 'exact six original starts')
                result = {'physical_run_ids':[r['run_id'] for r in perrun], 'windows':{},
                          'diagnosis':{'sampling_status':diagnostic['sampling_status'],
                            'AA_CG_compatibility':diagnostic['AA_CG_compatibility'],
                            'block_plan':diagnostic['block_plan'],
                            'S1_statuses':[r['status'] for r in diagnostic['S1']],
                            'S2':diagnostic['S2'], 'S3':diagnostic['S3'],
                            'S4_statuses':{k:r['status'] for k,r in diagnostic['S4'].items()}}}
                hist_by_run = {w:{g:{k:[] for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES} for w in W}
                d_by_run = {w:[] for w in W}
                for r in perrun:
                    source = (CLOSE/'SOURCE' if config=='AA-C' else F_SOURCE)/'runs'/r['run_id']/'SCIENCE'
                    summary = load(source/'RUN_SUMMARY.json')
                    need(sha(source/'ARRAYS.npz')==summary['array_sha256'], 'saved array bound to original summary')
                    with np.load(source/'ARRAYS.npz', allow_pickle=False) as z:
                        a=z[model].copy(); time=z['time_ns'].copy()
                    need(a.shape==(40001,4) and np.array_equal(time,np.arange(40001,dtype=float)*10/1000), 'common original 400ns frame grid')
                    encoded = {g:np.asarray(bins.encode_seven_readouts(d_nm=a[:,0],phi_a_deg=a[:,1],phi_b_deg=a[:,2],theta_bbb_deg=a[:,3],grid=g).rows) for g in bins.GRID_NAMES}
                    for w,s in W.items():
                        d_by_run[w].append(float(a[s,0].mean()))
                        for g,e in encoded.items():
                            for j,k in enumerate(bins.COLUMN_NAMES):
                                n=bins.contract_metadata(g).columns[j].n_bins
                                h=np.bincount(e[s,j],minlength=n)/len(a[s])
                                hist_by_run[w][g][k].append(h)
                                saved = r['windows'][CW[w]]['histograms'][g][k]['probability'] if config=='AA-C' else r['windows'][w]['histograms'][g][k]
                                close(h,saved, 'all seven fixed histogram replay '+r['run_id']+'/'+model+'/'+w+'/'+g+'/'+k)
                for w in W:
                    original = v['windows'][CW[w]] if config=='AA-C' else v['groups'][w]
                    dsaved = original['scalars']['d']['by_run'] if config=='AA-C' else original['scalar_equal_run']['d']['by_run']
                    close(d_by_run[w],dsaved,'same six-run d order and means')
                    hist={g:{k:np.mean(hist_by_run[w][g][k],axis=0).tolist() for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}
                    for g in bins.GRID_NAMES:
                        for k in bins.COLUMN_NAMES:
                            close(hist[g][k],original['histograms_equal_run'][g][k], 'equal run histogram')
                    scalars={k:(original['scalars'][k]['equal_run_mean'] if config=='AA-C' else original['scalar_equal_run'][k]['mean']) for k in ('d','r_cc','theta_BBB','theta_pp','volume_nm3')}
                    result['windows'][w]={'frames_per_run':len(np.arange(40001)[W[w]]),
                      'scalars_equal_run':scalars, 'd_by_original_start':d_by_run[w], 'histograms_equal_run':hist}
                result['EARLY_LATE_TVD']={g:{k:tvd(result['windows']['EARLY']['histograms_equal_run'][g][k],result['windows']['LATE']['histograms_equal_run'][g][k]) for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}
                result['d_LATE_minus_EARLY_by_start']=(np.asarray(d_by_run['LATE'])-np.asarray(d_by_run['EARLY'])).tolist()
                result['FULL_odd_even_TVD']={g:{k:tvd(np.mean([hist_by_run['FULL'][g][k][i] for i in (0,2,4)],axis=0),np.mean([hist_by_run['FULL'][g][k][i] for i in (1,3,5)],axis=0)) for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES}
                views[f'{config}/{seq}/{model}']=result
    cross_aa={}; arrangement={}
    for model in ('M2','M3'):
        for w in W:
            for seq in ('WDF','WFD'):
                cv=views[f'AA-C/{seq}/{model}']['windows'][w];fv=views[f'AA-F/{seq}/{model}']['windows'][w]
                cross_aa[f'{seq}/{model}/{w}']={
                    'AA_F_minus_AA_C_d':difference(fv['d_by_original_start'],cv['d_by_original_start']),
                    'AA_F_vs_AA_C_TVD':{g:{k:tvd(fv['histograms_equal_run'][g][k],cv['histograms_equal_run'][g][k]) for k in bins.COLUMN_NAMES} for g in bins.GRID_NAMES},
                    'scalar_AA_F_minus_AA_C':{k:fv['scalars_equal_run'][k]-cv['scalars_equal_run'][k] for k in fv['scalars_equal_run']}}
            for config in ('AA-C','AA-F'):
                x=views[f'{config}/WFD/{model}']['windows'][w]['d_by_original_start'];y=views[f'{config}/WDF/{model}']['windows'][w]['d_by_original_start']
                arrangement[f'{config}/{model}/{w}']=difference(x,y)
    out={'schema':'AA_E2_same_protocol_descriptive_integration_v1',
       'UTC':datetime.now(timezone.utc).isoformat(),'status':'DESCRIPTIVE_INTEGRATION_COMPLETE',
       'scope':'original E2 AA-F12 integrated with accepted E2 AA-C12; no new physical runs',
       'physical_run_count_by_configuration':{'AA-F':12,'AA-C':12},'views_per_configuration':4,
       'window_definitions':{'EARLY':'10<=t<=200 ns, 19001 frames','LATE':'200<t<=400 ns, 20000 frames','FULL':'10<=t<=400 ns, 39001 frames'},
       'estimator':'normalize each physical run histogram, then give its six original starts equal weight',
       'comparison_type':'post-source-review descriptive; no new decision threshold or equilibrium error estimate',
       'common_measurement_files':common,'state_definition_sha256':c['state_definition_sha256'],
       'physical_configuration_distinction':{'AA-C':'CHARMM36m / modified TIP3P / matching CHARMM ions','AA-F':'ff19SB / OPC / OPC ions'},
       'sampling_status':'NOT_YET_SUFFICIENT','AA_CG_compatibility':'UNKNOWN',
       'views':views,'WFD_minus_WDF_d':arrangement,'AA_F_vs_AA_C':cross_aa,
       'checks':CHECKS,'source_pins':PINS,
       'boundaries':{'two_mappings_are_independent_AA_repeats':False,'all36_differences_are_36_samples':False,
         'free_monomer_validates_assembly_O':False,'physical_difference_identifies_one_forcefield_parameter':False,
         'bootstrap_or_IAT_reestimated':False,'remote_access':False,'MD_or_queue_changed':False}}
    (HERE/'SCIENTIFIC_INTEGRATION.json').write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':out['status'],'checks':CHECKS,'views':len(views),'pins':len(PINS)}))


if __name__=='__main__':
    main()
