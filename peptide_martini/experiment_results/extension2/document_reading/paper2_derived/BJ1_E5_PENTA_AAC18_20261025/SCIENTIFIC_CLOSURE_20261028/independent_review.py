"""Second implementation: verify saved-array evidence, not native coordinates.

No imports of the reviewed audit scripts or their statistical reducers; no MD,
trajectory decoding, bootstrap or six-start qualification is performed.
"""
from pathlib import Path
import ast
from collections import Counter
import datetime
from decimal import Decimal
import hashlib
import json
import math
import os
for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
DER = HERE.parent.parent
E5 = HERE/'SOURCE<node>/e5_penta_AAC18_20261025'
FKF = DER/'AAF_EXTENSION400_20261018/INTERRUPTED_REASSIGN_20261026/LOCAL_SCIENTIFIC_CLOSURE/FKF'
WINDOWS = {'EARLY': (1000, 20001), 'LATE': (20001, 40001), 'FULL': (1000, 40001)}
FIELDS = ('d', 'phi_a', 'phi_b', 'theta_BBB')
EXTRA = ('orientation_1_2', 'orientation_2_3', 'orientation_3_4', 'orientation_4_5',
         'BBB_1_2_3', 'BBB_2_3_4', 'BBB_3_4_5', 'B_nm', 'S_nm', 'R_nm', 'B_dot_S_nm2', 'cos_B_S')
GRIDS = {'primary': (0., .05, 40, 0., .10, 20, -180., 30., 12, 0., 10., 18),
         'sensitivity': (.025, .10, 20, .05, .20, 10, -165., 60., 6, 5., 20., 9)}
checks = Counter()
max_error = 0.


def load(p):
    return json.loads(Path(p).read_text())


def sha(p):
    with Path(p).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check(ok, category, detail=''):
    checks[category] += 1
    if not ok:
        raise ValueError(category + ':' + detail)


def near(a, b, detail, periodic=False):
    global max_error
    error = abs(float(a)-float(b))
    if periodic:
        error = abs((float(a)-float(b)+180) % 360 - 180)
    max_error = max(max_error, error)
    check(math.isfinite(error) and error < 1e-10, 'numeric_reduction', detail)


def circular(x):
    z = np.exp(1j*np.radians(x))
    return float(np.degrees(np.angle(z.mean()))), float(abs(z.mean()))


def linear_indices(x, origin, width, n):
    upper = origin+width*n
    indices = np.floor((x-origin)/width).astype(int)+1
    indices[x < origin] = 0; indices[x > upper] = n+1
    indices[x == upper] = n
    # Re-evaluate only numerical boundary candidates with the published decimal rule.
    candidates = np.where(np.abs((x-origin)/width - np.round((x-origin)/width)) < 1e-11)[0]
    o, w = Decimal(str(origin)), Decimal(str(width)); u = o+w*n
    for j in candidates:
        v = Decimal(str(float(x[j])))
        indices[j] = 0 if v < o else n+1 if v > u else n if v == u else int((v-o)//w)+1
    return indices


def periodic_indices(x, origin, width, n):
    values = np.mod(x-origin, width*n)/width
    indices = np.floor(values).astype(int)
    candidates = np.where(np.abs(values-np.round(values)) < 1e-11)[0]
    o, w = Decimal(str(origin)), Decimal(str(width)); period = w*n
    for j in candidates:
        v = (Decimal(str(float(x[j])))-o) % period
        if v < 0:
            v += period
        indices[j] = int(v//w)
    return indices


def histograms(x, grid):
    do, dw, dn, jo, jw, jn, po, pw, pn, to, tw, tn = GRIDS[grid]
    d = linear_indices(x[:, 0], do, dw, dn); dj = linear_indices(x[:, 0], jo, jw, jn)
    a = periodic_indices(x[:, 1], po, pw, pn); b = periodic_indices(x[:, 2], po, pw, pn)
    t = linear_indices(x[:, 3], to, tw, tn)
    return {name: np.bincount(ids, minlength=count)/len(x) for name, ids, count in
            [('d', d, dn+2), ('phi_a', a, pn), ('phi_b', b, pn), ('theta_bbb', t, tn+2),
             ('d_phi_a', dj*pn+a, (jn+2)*pn), ('d_phi_b', dj*pn+b, (jn+2)*pn), ('phi_a_phi_b', a*pn+b, pn*pn)]}


def chemical_check(rows, length, penta):
    check(len(rows) == length, 'chemical_length')
    keys = set(rows[0])
    for row in rows:
        check(set(row) == keys, 'chemical_schema')
        check(row['aromatic1_resname'] == row['aromatic2_resname'] == ('TRP' if penta else 'PHE'), 'aromatic_identity')
        check(row['phi1'] is None and row['psi5' if penta else 'psi3'] is None, 'terminal_undefined_torsions')
        for k, v in row.items():
            if v is None or isinstance(v, str):
                continue
            check(math.isfinite(v), 'chemical_finite')
            if k == 'r_cc':
                check(v >= 0, 'chemical_distance_domain')
            elif k == 'theta_pp':
                check(0 <= v <= 90, 'chemical_ring_angle_domain')
            elif k != 'time_ps':
                check(-180 <= v <= 180, 'chemical_torsion_domain')
    if penta:
        expected = {'aromatic1_chi1','aromatic1_chi2','aromatic2_chi1','aromatic2_chi2',
                    'aromatic1_resname','aromatic2_resname','r_cc','theta_pp',
                    'lys_chi1','lys_chi2','lys_chi3','lys_chi4','ser1_chi1','ser5_chi1','phi1','psi5'}
        expected |= {f'{name}{i}' for name in ('psi','omega') for i in range(1,5)}
        expected |= {f'phi{i}' for i in range(2,6)}
        check(keys == expected, 'whole_pentapeptide_chemical_scope')


def review_e5():
    capture = load(HERE/'SOURCE_CAPTURE.json')
    check(len(capture['files']) == 74 and capture['total_bytes'] == 532247081, 'capture_size')
    for name, expected in capture['files'].items():
        path = HERE/'SOURCE'/name.lstrip('/')
        check(path.stat().st_size == expected['size'] and sha(path) == expected['sha256'], 'captured_file_identity', name)
    manifest = load(HERE.parent/'package/MANIFEST.json')
    for name, digest in manifest['files'].items():
        check(sha(HERE.parent/'package'/name) == digest, 'local_package_kernel_pin', name)
    for name in ('read_e5.py','CG_TEMPLATES.json','MAPPING_RULES.json','READ_BEFORE.md'):
        check(sha(E5/'package'/name) == sha(HERE.parent/'package'/name), 'captured_vs_local_contract', name)
    state = None
    for node in ast.parse((E5/'package/read_e5.py').read_text()).body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'STATE_DEFINITION' for t in node.targets):
            state = ast.literal_eval(node.value)
    state_sha = hashlib.sha256(json.dumps(state, sort_keys=True).encode()).hexdigest()
    result = load(HERE/'RESULTS.json'); new = {r['run_id']: r for r in result['runs']}
    check(len(new) == 10 and result['complete_six_start_units'] == 0 and not result['sampling_assessed']
          and not result['native_mapping_recomputed'] and not result['raw_trajectory_read'], 'claim_boundary')
    expected_ids = {f'e5mono__{s}__AA_C__s{i}' for s, starts in [('SKWWS',range(1,5)),('SWKWS',range(1,5)),('SWWKS',(1,3))] for i in starts}
    check(set(new) == expected_ids, 'original_ten_identity_set')
    for rid, out in new.items():
        d = E5/'runs'/rid; s = load(d/'SCIENCE/RUN_SUMMARY.json'); t = load(d/'TECHNICAL_COMPLETE.json')
        n = load(d/'NATIVE_IDENTITY.json'); p = load(d/'md.TPR.json')
        check(s['run_id'] == t['run']['run_id'] == rid and s['sequence'] == n['sequence'] == t['run']['sequence']
              and s['start'] == t['run']['start'] and t['run']['expected_ns'] == 400, 'run_400ns_identity')
        check(s['state_definition_sha256'] == state_sha and s['reader_sha256'] == sha(E5/'package/read_e5.py'), 'reader_state_identity')
        check(s['source_technical_sha256'] == sha(d/'TECHNICAL_COMPLETE.json') and p['sha256'] == t['files']['md.tpr'], 'receipt_TPR_chain')
        check(s['physical_image_lower_bound_min_nm'] > max(p['effective_cutoffs_nm'].values())
              and s['whole_closure_max_nm'] < 1e-5, 'reported_PBC_checks_vs_actual_cutoffs')
        chem = load(d/'SCIENCE/CHEMICAL.json'); chemical_check(chem, 40001, True)
        for name, digest in [('ARRAYS.npz',s['array_sha256']),('CHEMICAL.json',s['chemical_sha256'])]:
            check(sha(d/'SCIENCE'/name) == digest, 'array_chemical_SHA')
        with np.load(d/'SCIENCE/ARRAYS.npz', allow_pickle=False) as z:
            check(np.allclose(z['time_ns'], np.arange(40001)*.01, rtol=0, atol=1e-10), 'cumulative_grid')
            for model in ('M2','M3'):
                x, e, bs = z[model], z[model+'_extra'], z[model+'_BS']
                check(x.shape == (40001,4) and e.shape == (40001,12) and bs.shape == (40001,9)
                      and np.isfinite(x).all() and np.isfinite(e).all() and np.isfinite(bs).all(), 'full_array_dimensions_finite')
                check(np.allclose(bs[:,:3]+bs[:,3:6],bs[:,6:],atol=1e-12,rtol=0), 'B_plus_S_vector_identity')
                check(np.allclose(np.linalg.norm(bs[:,6:],axis=1),x[:,0],atol=1e-10,rtol=0), 'vector_norm_matches_d')
                check(np.allclose(x[:,[1,2,3]],e[:,[1,2,5]],atol=1e-12,rtol=0), 'core_vs_full_penta_columns')
                for window, (a,b) in WINDOWS.items():
                    xx, ee = x[a:b],e[a:b]; stored = s['windows'][model][window]
                    check(stored['frames'] == b-a, 'half_window_frame_count')
                    for i,key in enumerate(FIELDS):
                        value = circular(xx[:,i])[0] if i in (1,2) else xx[:,i].mean()
                        near(value,stored['means'][key],rid+'/'+model+'/'+window+'/'+key,periodic=i in (1,2))
                    for i,key in enumerate(EXTRA):
                        value = circular(ee[:,i])[0] if i < 4 else ee[:,i].mean()
                        near(value,stored['extra_means'][key],rid+'/'+key,periodic=i<4)
                    for grid in GRIDS:
                        for name, h in histograms(xx,grid).items():
                            check(np.allclose(h,stored['histograms'][grid][name],atol=1e-15,rtol=0), 'independent_histogram',rid+'/'+model+'/'+window+'/'+grid+'/'+name)
                if model == 'M3':
                    for field, a,b in [('d_full_nm',1000,40001),('d_early_nm',1000,20001),('d_late_nm',20001,40001)]:
                        near(x[a:b,0].mean(),out[field],rid+'/'+field)
        near(out['d_late_nm']-out['d_early_nm'],out['d_late_minus_early_nm'],rid+'/late-minus-early')
        near(np.mean([r['r_cc'] for r in chem[1000:]]),out['r_cc_full_nm'],rid+'/r_cc')
        near(np.mean([r['theta_pp'] for r in chem[1000:]]),out['theta_pp_full_deg'],rid+'/theta_pp')
    return {'status':'PASS', 'runs':10,'mappings':20,'source_files':74,'local_kernel_files':len(manifest['files']),
            'source_capture_sha256':sha(HERE/'SOURCE_CAPTURE.json'),'results_sha256':sha(HERE/'RESULTS.json'),
            'complete_sequence_units':0,'native_coordinate_mapping_recomputed':False,
            'exact_window_ns':{'EARLY':[10,200],'LATE':[200.01,400],'FULL':[10,400]},
            'scientific_scope':'saved-array per-run reaggregation with full five-residue chemical records; not sampling qualification'}


def review_fkf():
    audits = sorted(FKF.glob('*__AUDIT.json'))
    check(len(audits) == 5, 'FKF_five_audits')
    refs=[]
    for audit in audits:
        r=load(audit); rid=r['run_id']; s=load(r['source_summary']['path'])
        check(sha(r['source_summary']['path']) == r['source_summary']['sha256'] and s['run_id'] == rid
              and s['production_duration_ns'] == 400, 'FKF_summary_identity')
        check(not r['complete_six_start_unit'] and not r['group_sampling_diagnosis_performed'] and r['AA_CG_compatibility']=='UNKNOWN', 'FKF_scope_boundary')
        for model,pin in r['readout_sources'].items():
            check(sha(pin['path']) == pin['sha256'] and Path(pin['path']).stat().st_size == pin['bytes'], 'FKF_readout_SHA')
            value=load(pin['path']); local=value['local']; chemical=value['chemical']
            check(value['run_id']==rid and value['mapping_model']==model and value['input_binding_sha256']==s['binding_sha256'], 'FKF_mapping_identity')
            check(len(local)==40001 and value['whole_TRR_frames']==401, 'FKF_frame_counts')
            check(np.allclose([x['time_ps'] for x in local],np.arange(40001)*10,rtol=0,atol=1e-10), 'FKF_time_grid')
            chemical_check(chemical,40001,False)
            check(np.allclose([x['time_ps'] for x in chemical],np.arange(40001)*10,rtol=0,atol=1e-10), 'FKF_chemical_time_grid')
            for win,(a,b) in WINDOWS.items():
                x=np.array([[v[k] for k in FIELDS] for v in local[a:b]])
                stored=s['by_mapping_model'][model]['windows'][win]
                check(stored['frame_count']==len(x) and stored['first_last_time_ns']==[a*.01,(b-1)*.01], 'FKF_window_identity')
                for i,key in enumerate(FIELDS):
                    if i in (1,2):
                        cm,rl=circular(x[:,i]); st=stored['periodic_angles'][key]
                        near(cm,st['circular_mean_deg'],rid+'/'+model+'/'+win+'/'+key,True)
                        near(rl,st['mean_resultant_length'],rid+'/resultant')
                    else:
                        near(x[:,i].mean(),stored['means'][key],rid+'/'+model+'/'+win+'/'+key)
            refs.append({'run_id':rid,'model':model,'source_sha256':pin['sha256']})
    return {'status':'PASS','runs':5,'mapping_arrays':10,'source_arrays':refs,'native_coordinate_mapping_recomputed':False,
            'bootstrap_performed':False,'complete_sequence_units':0,'missing_original_start':'FKF s1','AA_CG_compatibility':'UNKNOWN'}


def main():
    e5=review_e5(); fkf=review_fkf()
    result={'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'INDEPENDENT_SAVED_ARRAY_REVIEW_PASS',
            'E5':e5,'FKF':fkf,'checks_by_category':dict(checks),'total_checks':sum(checks.values()),
            'maximum_reduction_error':max_error,'source_script_sha256':sha(__file__),
            'reviewed_scripts_not_imported':True,'new_MD':False,'coordinate_decoding':False,'sampling_certification':False,
            'findings':[],'recommendation':'Accept ten E5-C and five FKF-AA-F runs at fixed-term saved-array scope; preserve incomplete unit and UNKNOWN statuses.'}
    (HERE/'INDEPENDENT_REVIEW.json').write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
    (HERE/'INDEPENDENT_REVIEW.md').write_text('# Second-implementation review of saved arrays\n\n'
      'The ten E5-C runs and the five FKF-AA-F runs all passed at per-run scope; no wrongly selected fields, mixed windows or number back-filling errors were found.\n\n'
      f'E5 checked 74 source files, {e5["local_kernel_files"]} local in-package kernel files, three windows of 20 mappings, and seven readouts on two grids; all pentapeptide chemistry fields and the B+S vector relation were checked. FKF checked the original-array identity, cumulative time, three-window linear/circular statistics and chemistry records of 10 mappings; bootstrap was not re-run. Maximum reduction difference {max_error:.3g}.\n\n'
      'Early window 10–200ns, 19001 frames in total; late window 200.01–400ns, 20000 frames in total; full window 10–400ns, 39001 frames in total, with the 10ns discarded only once. If figures or tables abbreviate this as 200–400ns, 200ns must not be added again to both windows.\n\n'
      'This is a source/array integrity and independent reduction verification, not a recomputation of mappings, chemistry angles or PBC from coordinates. The original coordinate layer relies on the existing readers and bound receipts. E5 has only 4/4/2 starts per sequence, FKF only s2–s6; neither is given complete six-start qualification, and AA–CG compatibility UNKNOWN is not upgraded.\n')
    print(json.dumps({'status':result['status'],'checks':result['total_checks'],'max_error':max_error}))


if __name__=='__main__':
    main()
