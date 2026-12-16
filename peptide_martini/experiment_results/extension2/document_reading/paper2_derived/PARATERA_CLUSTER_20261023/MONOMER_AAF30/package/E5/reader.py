#!/usr/bin/env python3
"""E5 five-residue AA reader; one native pass, two matched CG projections.

Frozen numerical kernels are reused without importing tripeptide topology gates.
This is a new E5 diagnostic scope, not a transferred v2 sampling certificate.
"""
from pathlib import Path
import argparse, ast, hashlib, itertools, json, math, os, sys
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'kernels'))
import runtime_worker as core
import mono_physical_pbc_v0_1 as PBC
import mono_bin_contract as BINS
import mono_sampling_diagnostics as SAMPLING
import free_penta_read as PENTA

STATE_DEFINITION={
    'scope':'E5_G4_AA_pentapeptide_new_units_v1',
    'core_residues':[2,3,4], 'backbone_states':['phi2_psi2','phi3_psi3','phi4_psi4'],
    'rotamer_states':['aromatic1_chi1','aromatic1_chi2','aromatic2_chi1','aromatic2_chi2',
                       'lys_chi1','lys_chi2','lys_chi3','lys_chi4','ser1_chi1','ser5_chi1'],
    'rotamer_sectors_deg':[[-120,0],[0,120],'remainder'],
    'state_kernel':'mono-v2 fixed phi/psi sectors and S1-S4 thresholds',
    'IAT_scope':'core four; all four flank/core orientations and three BBB angles; B,S,BdotS,cosBS; native r_cc,theta_pp and all defined backbone/sidechain torsions',
    'discard_ns':10, 'dt_ns':.01, 'n_bootstrap':10000,'seed':734920,
    'major_population':.05,'major_visited_runs':4,'major_entries':10,'sustained_ns':.1,
    'omega':'stored and periodic IAT; no invented rotamer-state classification',
    'no_automatic_extension':True,'AA_CG_compatibility':'UNKNOWN'}
STATE_SHA=hashlib.sha256(json.dumps(STATE_DEFINITION,sort_keys=True).encode()).hexdigest()

def need(ok,why):
    if not ok: raise ValueError(why)

def function_text(path,names):
    text=path.read_text()
    return '\n\n'.join(ast.get_source_segment(text,n) for n in ast.parse(text).body
                        if isinstance(n,ast.FunctionDef) and n.name in names)

_env={'np':np,'require':need,'SAMPLING':SAMPLING,'STATE_SHA':STATE_SHA}
exec(function_text(HERE/'kernels/mono_read_before_v2_consumer_v0_1.py',
                   ('state_binding','periodic','rotamer','phi_psi_region')),_env)
state_binding,rotamer,phi_psi_region=[_env[k] for k in ('state_binding','rotamer','phi_psi_region')]

def topology(seq,model):
    template=json.loads((HERE/'CG_TEMPLATES.json').read_text())[seq+'_'+model]
    PENTA.validate_template(template)
    return template

def projection_matrix(native,seq,model):
    mapping=json.loads((HERE/'MAPPING_RULES.json').read_text());rules=mapping[model]
    template=topology(seq,model);atoms=template['atoms']
    index={(a['resid'],a['name']):i for i,a in enumerate(native)}
    need(len(index)==len(native),'unique_native_atom_names')
    matrix=np.zeros((len(atoms),len(native)));sources=[]
    for j,a in enumerate(atoms):
        group={n:float(w) for n,w in rules[a['resname']][a['name']].items()
               if not n.startswith(('H','1','2','3')) and float(w)>0}
        if model=='M2' and a['name']=='BB':
            group.pop('O1',None);group.pop('O2',None)
        if a['resid']==5 and a['name']=='BB':
            group.pop('O',None);group.pop('OXT',None)
            group.update(O=.5 if model=='M2' else 1.,OXT=.5 if model=='M2' else 1.)
        need(group,'empty_mapping_group')
        for name,weight in group.items():
            need((a['resid'],name) in index,'mapping_atom:'+str((a['resid'],name)))
            matrix[j,index[a['resid'],name]]=weight*mapping['atomic_masses'][name[0]]
        need(matrix[j].sum()>0,'mapping_mass');matrix[j]/=matrix[j].sum();sources.append(group)
    for v in template.get('virtual',[]):
        parents=np.array(v['constructors'])-1
        weights=np.array([atoms[p]['mass'] for p in parents])
        need(v['function']==2 and weights.sum()>0,'virtual_mass_function')
        matrix[v['site']-1]=np.average(matrix[parents],weights=weights,axis=0)
    need(np.allclose(matrix.sum(1),1,rtol=0,atol=1e-14),'projection_row_sum')
    return template,matrix,sources

def chemical(atoms,whole):
    index={(a['resid'],a['name']):p for a,p in zip(atoms,whole)}
    def tor(refs):return PENTA.torsion([index[x] for x in refs])
    residues={a['resid']:(a['resname'][1:] if len(a['resname'])==4 and a['resname'][0] in 'NC' else a['resname']) for a in atoms}
    need(sorted(residues)==[1,2,3,4,5] and residues[1]==residues[5]=='SER','native_penta_identity')
    aromatic=sorted(r for r,n in residues.items() if n=='TRP');need(len(aromatic)==2,'two_TRP')
    centers=[];normals=[];out={}
    names=('CG','CD1','CD2','NE1','CE2','CE3','CZ2','CZ3','CH2')
    for i,r in enumerate(aromatic,1):
        points=np.array([index[r,n] for n in names]);center=points.mean(0)
        _,sing,vh=np.linalg.svd(points-center);need(sing[1]>1e-12,'ring_plane')
        centers.append(center);normals.append(vh[-1])
        out[f'aromatic{i}_chi1']=tor([(r,n) for n in ('N','CA','CB','CG')])
        out[f'aromatic{i}_chi2']=tor([(r,n) for n in ('CA','CB','CG','CD1')])
        out[f'aromatic{i}_resname']='TRP'
    out['r_cc']=float(np.linalg.norm(centers[0]-centers[1]))
    out['theta_pp']=math.degrees(math.acos(min(1.,abs(float(np.dot(*normals))))))
    lys=[r for r,n in residues.items() if n=='LYS'];need(len(lys)==1,'one_LYS')
    for i,names in enumerate((('N','CA','CB','CG'),('CA','CB','CG','CD'),
                               ('CB','CG','CD','CE'),('CG','CD','CE','NZ')),1):
        out[f'lys_chi{i}']=tor([(lys[0],n) for n in names])
    for r in (1,5):out[f'ser{r}_chi1']=tor([(r,n) for n in ('N','CA','CB','OG')])
    for r in range(1,5):
        out[f'psi{r}']=tor([(r,'N'),(r,'CA'),(r,'C'),(r+1,'N')])
        out[f'omega{r}']=tor([(r,'CA'),(r,'C'),(r+1,'N'),(r+1,'CA')])
    for r in range(2,6):out[f'phi{r}']=tor([(r-1,'C'),(r,'N'),(r,'CA'),(r,'C')])
    out.update(phi1=None,psi5=None);return out

def physical_whole(coords,edges,box,cutoffs):
    need(set(cutoffs)=={'rlist','rcoulomb','rvdw'},'actual_cutoffs')
    whole,res=PBC.whole_molecule(coords.tolist(),edges,box);whole=np.asarray(whole)
    length=PBC.cubic_length(box);lower=float(np.min(length-np.ptp(whole,axis=0)))
    if lower>max(cutoffs.values()):return whole,res,lower,'rigorous_axis_span_lower_bound'
    # Exact same 26 physical images as the inherited kernel; vectorized atom pairs.
    delta=whole[:,None,:]-whole[None,:,:];minimum=math.inf
    for shift in itertools.product((-1,0,1),repeat=3):
        if shift==(0,0,0):continue
        minimum=min(minimum,float(np.sqrt(np.min(np.sum((delta-length*np.array(shift))**2,axis=-1)))))
    need(minimum>max(cutoffs.values()),'physical_self_image_cutoff')
    return whole,res,minimum,'exact26'

WINDOWS={'EARLY':slice(1000,20001),'LATE':slice(20001,40001),'FULL':slice(1000,40001)}
def summary_windows(values,extras):
    out={}
    for name,s in WINDOWS.items():
        x=values[s];e=extras[s];extra={}
        for i,key in enumerate(PENTA.EXTRAS):
            if key.startswith('orientation_'):
                z=np.radians(e[:,i]);extra[key]=float(np.degrees(np.arctan2(np.sin(z).mean(),np.cos(z).mean())))
            else:extra[key]=float(e[:,i].mean())
        out[name]={'frames':len(x),'means':PENTA.mean_geometry(x),'extra_means':extra,
                   'histograms':{g:PENTA.histograms(x,g) for g in PENTA.GRIDS}}
    return out

def read_run(d,limit=None):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    complete=json.loads((d/'TECHNICAL_COMPLETE.json').read_text()) if (d/'TECHNICAL_COMPLETE.json').exists() else None
    need(complete is not None or limit is not None,'technical_receipt_required')
    identity=json.loads((d/'NATIVE_IDENTITY.json').read_text());seq=identity['sequence']
    native=identity['atoms'];edges=[tuple(b) for b in identity['bonds']]
    if complete:
        for name,digest in complete['files'].items():need(core.sha(d/name)==digest,'native_source_changed:'+name)
    cutoffs=json.loads((d/'md.TPR.json').read_text())['effective_cutoffs_nm']
    projections={m:projection_matrix(native,seq,m) for m in ('M2','M3')}
    local={m:[] for m in projections};extras={m:[] for m in projections};vectors={m:[] for m in projections}
    chem=[];times=[];volumes=[];min_image=math.inf;max_res=0.;exact=0
    source_stat=(d/'md.xtc').stat();source_identity=(source_stat.st_size,source_stat.st_mtime_ns)
    with XTCFile(str(d/'md.xtc'),'r') as stream:
        for i,frame in enumerate(stream):
            if limit is not None and i>=limit:break
            need(frame.x.shape==(len(native),3),'native_peptide_only_XTC_atom_count')
            need(abs(float(frame.time)-10*i)<1e-4,'time_grid')
            boxmatrix=np.asarray(frame.box,dtype=float)
            need(np.max(np.abs(boxmatrix-np.diag(np.diag(boxmatrix))))<1e-12,'box_offdiag')
            box=np.diag(boxmatrix).tolist()
            whole,res,minimum,mode=physical_whole(frame.x.astype(float),edges,box,cutoffs)
            min_image=min(min_image,minimum);max_res=max(max_res,res);exact+=mode=='exact26'
            for m,(template,matrix,_) in projections.items():
                value,ex,vec,_=PENTA.observables(matrix@whole,box,template)
                local[m].append(value);extras[m].append(ex);vectors[m].append(vec)
            chem.append(chemical(native,whole));times.append(float(frame.time)/1000);volumes.append(float(np.prod(box)))
    need(len(times)>0,'empty_native_stream')
    after=(d/'md.xtc').stat();need(source_identity==(after.st_size,after.st_mtime_ns),'native_stream_mutated')
    if limit is not None:return {'frames':len(times),'min_physical_image_lower_bound_nm':min_image,
        'max_whole_closure_nm':max_res,'mapped_shapes':{m:np.asarray(x).shape for m,x in local.items()},
        'chemical_keys':sorted(chem[0]),'positive_native_decode':True}
    need(len(times)==40001,'full40001_frames')
    out=d/'SCIENCE';out.mkdir(exist_ok=True)
    arrays={'time_ns':times,'volume_nm3':volumes}
    for m in projections:arrays.update({m:local[m],m+'_extra':extras[m],m+'_BS':vectors[m]})
    with (out/'ARRAYS.npz').open('wb') as f:np.savez_compressed(f,**arrays)
    core.atomic_json(out/'CHEMICAL.json',chem)
    result={'UTC':core.utc(),'run_id':complete['run']['run_id'],'sequence':seq,'start':complete['run']['start'],
        'configuration':'AA-F','readout_complete':True,'frames':40001,'analysis_frames':39001,
        'physical_image_lower_bound_min_nm':min_image,'exact_image_fallback_frames':exact,
        'whole_closure_max_nm':max_res,'two_mappings_one_AA_run':True,
        'windows':{m:summary_windows(np.asarray(local[m]),np.asarray(extras[m])) for m in projections},
        'source_technical_sha256':core.sha(d/'TECHNICAL_COMPLETE.json'),'reader_sha256':core.sha(Path(__file__)),
        'state_definition_sha256':STATE_SHA,'array_sha256':core.sha(out/'ARRAYS.npz'),
        'chemical_sha256':core.sha(out/'CHEMICAL.json'),'sampling_status':'PENDING_SIX_START_DIAGNOSIS',
        'AA_CG_compatibility':'UNKNOWN','fixed_term_empirical_readout':True}
    core.atomic_json(out/'RUN_SUMMARY.json',result);return result

def diagnose_group(arrays,chemistry,extras,n_bootstrap=10000,seed=734920):
    need(len(arrays)==len(chemistry)==len(extras)==6,'six_start_unit')
    local=SAMPLING.apply_fixed_discard(arrays,pipeline='AA',dt_ns=.01)['runs']
    chem=[c[1000:] for c in chemistry];extra=[e[1000:] for e in extras]
    need(all(len(a)==len(c)==len(e) for a,c,e in zip(local,chem,extra)),'chemical_geometry_alignment')
    encoded={g:[BINS.encode_seven_readouts(d_nm=x[:,0],phi_a_deg=x[:,1],phi_b_deg=x[:,2],theta_bbb_deg=x[:,3],grid=g) for x in local] for g in BINS.GRID_NAMES}
    states={}
    for r in (2,3,4):
        states[f'phi{r}_psi{r}']=([phi_psi_region([x[f'phi{r}'] for x in c],[x[f'psi{r}'] for x in c]) for c in chem],state_binding(range(4)))
    for key in STATE_DEFINITION['rotamer_states']:
        states[key]=([rotamer([x[key] for x in c]) for c in chem],state_binding(range(3)))
    anglekeys=[k for k,v in chem[0][0].items() if v is not None and not k.endswith('resname') and k not in ('r_cc','theta_pp')]
    iats=[]
    for i,(x,c,e) in enumerate(zip(local,chem,extra)):
        rows=[SAMPLING.estimate_iat(x[:,j],dt_ns=.01) for j in (0,3)]
        rows += [SAMPLING.estimate_periodic_angle_iat(e[:,j],dt_ns=.01) for j in range(4)]
        rows += [SAMPLING.estimate_iat(e[:,j],dt_ns=.01) for j in (4,5,6,7,8,10,11)]
        rows += [SAMPLING.estimate_iat([r[k] for r in c],dt_ns=.01) for k in ('r_cc','theta_pp')]
        rows += [SAMPLING.estimate_periodic_angle_iat([r[k] for r in c],dt_ns=.01) for k in anglekeys]
        for runs,binding in states.values():
            rows += [SAMPLING.estimate_iat((runs[i]==s).astype(int),dt_ns=.01,series_kind='state_indicator') for s in binding['state_ids']]
        iats.append(rows)
    lengths=[len(x) for x in local]
    plan=SAMPLING.derive_block_plan(iats,run_lengths=lengths,dt_ns=.01)
    halves=[SAMPLING.derive_block_plan([iats[i] for i in ids],run_lengths=[lengths[i] for i in ids],dt_ns=.01,expected_run_count=3) for ids in ((0,2,4),(1,3,5))]
    s1=[SAMPLING.assess_s1_start_memory([np.asarray(e.rows)[:,i] for e in encoded[BINS.PRIMARY]],n_bins=encoded[BINS.PRIMARY][0].n_bins[i],odd_block_plan=halves[0],even_block_plan=halves[1],n_bootstrap=n_bootstrap,seed=seed+i*100) for i in range(7)]
    s2={};s3={};s4={}
    for i,(key,(runs,binding)) in enumerate(states.items()):
        s2[key]=SAMPLING.assess_s2_state_exchange(runs,state_contract=binding,dt_ns=.01)
        s3[key]=SAMPLING.assess_s3_population_drift(runs,state_contract=binding)
        s4[key]=SAMPLING.bootstrap_state_population_error(runs,state_contract=binding,block_plan=plan,n_bootstrap=n_bootstrap,seed=seed+1000+i*100)
    valid=plan['status']=='BLOCK_APPROX_CALIBRATED' and all(r['status']=='PASS' for r in s1+list(s2.values())+list(s3.values())+list(s4.values()))
    return {'pipeline':'AA','block_plan':plan,'iat_by_run':iats,'S1':s1,'S2':s2,'S3':s3,'S4':s4,
            'sampling_valid':valid,'sampling_status':'SAMPLING_SUFFICIENT' if valid else 'NOT_YET_SUFFICIENT',
            'state_definition':STATE_DEFINITION,'state_definition_sha256':STATE_SHA,
            'scope':'new E5 unit; full five-residue native diagnostics; core seven mapped distributions',
            'AA_CG_compatibility':'UNKNOWN','no_automatic_extension':True}

def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    return x

def integrate(root):
    units=[]
    for seq in ('SKWWS','SWKWS','SWWKS'):
        dirs=[root/'runs'/f'e5mono__{seq}__AA_F__s{i}' for i in range(1,7)]
        need(all((d/'SCIENCE/RUN_SUMMARY.json').exists() for d in dirs),'six_scientific_runs_required')
        summaries=[json.loads((d/'SCIENCE/RUN_SUMMARY.json').read_text()) for d in dirs]
        for d,s in zip(dirs,summaries):
            need(s['state_definition_sha256']==STATE_SHA and s['reader_sha256']==core.sha(Path(__file__)),'same_reader_scope')
            need(s['array_sha256']==core.sha(d/'SCIENCE/ARRAYS.npz') and s['chemical_sha256']==core.sha(d/'SCIENCE/CHEMICAL.json'),'readout_source_changed')
        chemistry=[json.loads((d/'SCIENCE/CHEMICAL.json').read_text()) for d in dirs]
        for model in ('M2','M3'):
            arrays=[np.load(d/'SCIENCE/ARRAYS.npz')[model] for d in dirs]
            extras=[np.load(d/'SCIENCE/ARRAYS.npz')[model+'_extra'] for d in dirs]
            result=clean(diagnose_group(arrays,chemistry,extras))
            result.update(sequence=seq,mapping=model,configuration='AA-F',empirical_d_run_means=[float(a[1000:,0].mean()) for a in arrays])
            core.atomic_json(root/f'{seq}__{model}__DIAGNOSIS.json',result)
            units.append({k:result[k] for k in ('sequence','mapping','sampling_status','empirical_d_run_means')})
    result={'UTC':core.utc(),'units':units,'physical_runs':18,'AA_C_not_present':True,
            'AA_CG_compatibility':'UNKNOWN','no_automatic_extension':True,'state_definition_sha256':STATE_SHA}
    core.atomic_json(root/'E5_SCIENCE_COMPLETE.json',result);return result

def main():
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--run',type=Path);g.add_argument('--integrate',type=Path);p.add_argument('--limit',type=int)
    a=p.parse_args();print(json.dumps(clean(read_run(a.run,a.limit) if a.run else integrate(a.integrate)),ensure_ascii=False))
if __name__=='__main__':main()
