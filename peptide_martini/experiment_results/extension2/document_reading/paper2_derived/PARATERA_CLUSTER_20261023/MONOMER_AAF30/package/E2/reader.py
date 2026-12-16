#!/usr/bin/env python3
"""One-pass E2 native XTC read and six-start diagnostics using frozen kernels."""
from pathlib import Path
import argparse, ast, hashlib, itertools, json, math, os, sys, types
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'kernels'))
import runtime_worker as core
import mono_physical_pbc_v0_1 as PBC
import mono_bin_contract as BINS
import mono_sampling_diagnostics as SAMPLING
import mono_distribution_statistics as STATS

def need(x,msg):
 if not x:raise ValueError(msg)
def function_text(path,names):
 text=path.read_text();tree=ast.parse(text);return '\n\n'.join(ast.get_source_segment(text,n) for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names)

projection=types.SimpleNamespace()
env={'math':math,'require':need}
exec(function_text(HERE/'kernels/mono_native_projection_v0_1.py',('dot','cross','torsion','local_observables')),env)
projection.torsion=env['torsion'];observe=env['local_observables']
STATE_DEFINITION={'scope':'E2_G6_AA_new_units','parent':'mono-v2-fixed-state-definitions','nonaromatic_chi1':'ASP chi1 replaces LYS chi1; same three sectors','backbone':'same original phi2/psi2 sectors','major_population':.05,'major_visited_runs':4,'major_entries':10,'sustained_ns':.1}
STATE_SHA=hashlib.sha256(json.dumps(STATE_DEFINITION,sort_keys=True).encode()).hexdigest()
diagnostic_env={'np':np,'math':math,'require':need,'SAMPLING':SAMPLING,'BINS':BINS,'STATS':STATS,'STATE_SHA':STATE_SHA,'PROJECTION':projection}
diagnostic_source=function_text(HERE/'kernels/mono_read_before_v2_consumer_v0_1.py',('state_binding','periodic','rotamer','phi_psi_region','diagnose_group')).replace('lys_chi1','asp_chi1')
exec(diagnostic_source,diagnostic_env)

def chemical(atoms,whole):
 index={(a['resid'],a['name']):p for a,p in zip(atoms,whole)}
 def tor(refs):return projection.torsion([index[x] for x in refs])
 residues={a['resid']:(a['resname'][1:] if len(a['resname'])==4 and a['resname'][0] in 'NC' else a['resname']) for a in atoms};aromatic=sorted(r for r,n in residues.items() if n in ('PHE','TRP'));centers=[];normals=[];out={}
 for i,r in enumerate(aromatic,1):
  names=('CG','CD1','CD2','CE1','CE2','CZ') if residues[r]=='PHE' else ('CG','CD1','CD2','NE1','CE2','CE3','CZ2','CZ3','CH2')
  points=np.asarray([index[r,n] for n in names]);center=points.mean(0);_,sing,vh=np.linalg.svd(points-center);need(sing[1]>1e-12,'ring_plane');centers.append(center);normals.append(vh[-1])
  out[f'aromatic{i}_chi1']=tor([(r,n) for n in ('N','CA','CB','CG')]);out[f'aromatic{i}_chi2']=tor([(r,n) for n in ('CA','CB','CG','CD1')]);out[f'aromatic{i}_resname']=residues[r]
 out['r_cc']=float(np.linalg.norm(centers[0]-centers[1]));out['theta_pp']=math.degrees(math.acos(min(1.,abs(float(np.dot(*normals))))))
 d=next(r for r,n in residues.items() if n=='ASP');out['asp_chi1']=tor([(d,n) for n in ('N','CA','CB','CG')]);out['asp_chi2']=tor([(d,n) for n in ('CA','CB','CG','OD1')])
 for r in (1,2):out[f'psi{r}']=tor([(r,'N'),(r,'CA'),(r,'C'),(r+1,'N')]);out[f'omega{r}']=tor([(r,'CA'),(r,'C'),(r+1,'N'),(r+1,'CA')])
 for r in (2,3):out[f'phi{r}']=tor([(r-1,'C'),(r,'N'),(r,'CA'),(r,'C')])
 out.update(phi1=None,psi3=None);return out

def topology(seq,model):
 template=json.loads((HERE/'CG_TEMPLATES.json').read_text())[seq+'_'+model]
 atoms=[{**a,'mass':a['production_mass_amu']} for a in template['atoms']];virtual=[];section=''
 for raw in (HERE/'cg_itp'/model/f'{seq}.itp').read_text().splitlines():
  line=raw.split(';',1)[0].strip()
  if line.startswith('['):section=line.strip('[] ').lower();continue
  if not line or line.startswith('#'):continue
  f=line.split()
  if section=='virtual_sitesn':virtual.append(list(map(int,f)))
 return atoms,virtual

def projection_matrix(native,seq,model):
 rules=json.loads((HERE/'MAPPING_RULES.json').read_text())[model];atoms,vs=topology(seq,model)
 index={(a['resid'],a['name']):i for i,a in enumerate(native)};matrix=np.zeros((len(atoms),len(native)));sources=[]
 # The captured mapper's MASS is bound in package MAPPING_RULES below.
 oldmass=json.loads((HERE/'MAPPING_RULES.json').read_text())['atomic_masses']
 for j,a in enumerate(atoms):
  group={n:float(w) for n,w in rules[a['resname']][a['name']].items() if not n.startswith(('H','1','2','3')) and float(w)>0}
  if model=='M2' and a['name']=='BB':
   # O1/O2 are explicitly alternative legacy names, not atoms in the
   # native CHARMM topology. All actual required heavy names remain strict.
   group.pop('O1',None);group.pop('O2',None)
  if a['resid']==3 and a['name']=='BB':
   group.pop('O',None);group.pop('OXT',None);group.update({'O':.5 if model=='M2' else 1.,'OXT':.5 if model=='M2' else 1.})
  need(group,'empty_mapping_group')
  for n,w in group.items():need((a['resid'],n) in index,'mapping_atom:'+n);matrix[j,index[a['resid'],n]]=w*oldmass[n[0]]
  need(matrix[j].sum()>0,'mapping_mass');matrix[j]/=matrix[j].sum();sources.append(group)
 for site,fun,*parents in vs:
  need(fun==2,'virtual_function');weights=np.array([atoms[p-1]['mass'] for p in parents]);need(weights.sum()>0,'virtual_masses');matrix[site-1]=np.average(matrix[np.array(parents)-1],weights=weights,axis=0)
 need(np.allclose(matrix.sum(1),1,rtol=0,atol=1e-14),'projection_weight_sum')
 return atoms,matrix,sources

def physical_whole(coords,edges,box,cutoffs):
 whole,res=PBC.whole_molecule(coords.tolist(),edges,box);whole=np.asarray(whole);length=PBC.cubic_length(box)
 lower=float(np.min(length-np.ptp(whole,axis=0)))
 if lower<=max(cutoffs.values()):
  gate=PBC.image_gate(coords.tolist(),edges,box,cutoffs);return whole,res,gate['self_image_min_distance_nm'],'exact26'
 return whole,res,lower,'rigorous_axis_span_lower_bound'

def summary_windows(local):
 out={}
 for name,i,j in [('EARLY',1000,20001),('LATE',20001,40001),('FULL',1000,40001)]:
  x=local[i:j];out[name]={'frames':len(x),'d_mean_nm':float(x[:,0].mean()),'theta_BBB_mean_deg':float(x[:,3].mean()),'phi_a_circular_deg':float(np.degrees(np.arctan2(np.sin(np.radians(x[:,1])).mean(),np.cos(np.radians(x[:,1])).mean()))),'phi_b_circular_deg':float(np.degrees(np.arctan2(np.sin(np.radians(x[:,2])).mean(),np.cos(np.radians(x[:,2])).mean())))}
 return out

def read_run(d,limit=None):
 from MDAnalysis.lib.formats.libmdaxdr import XTCFile
 complete=json.loads((d/'TECHNICAL_COMPLETE.json').read_text()) if (d/'TECHNICAL_COMPLETE.json').exists() else None
 need(complete is not None or limit is not None,'technical_receipt_required')
 identity=json.loads((d/'NATIVE_IDENTITY.json').read_text());seq=identity['sequence'];native=identity['atoms'];edges=[tuple(b) for b in identity['bonds']]
 if complete:
  for n,s in complete['files'].items():need(core.sha(d/n)==s,'native_source_changed:'+n)
 cutoffs=json.loads((d/'md.TPR.json').read_text())['effective_cutoffs_nm']
 matrices={m:projection_matrix(native,seq,m) for m in ('M2','M3')};local={m:[] for m in matrices};chem=[];times=[];volumes=[];min_image=math.inf;max_res=0.;exact=0
 path=d/'md.xtc'
 with XTCFile(str(path),'r') as stream:
  for i,frame in enumerate(stream):
   if limit is not None and i>=limit:break
   need(frame.x.shape==(len(native),3),'native_peptide_only_XTC_atom_count');need(abs(float(frame.time)-10*i)<1e-4,'time_grid')
   boxmatrix=np.asarray(frame.box,dtype=float);need(np.max(np.abs(boxmatrix-np.diag(np.diag(boxmatrix))))<1e-12,'box_offdiag');box=np.diag(boxmatrix).tolist()
   whole,res,minimum,mode=physical_whole(frame.x.astype(float),edges,box,cutoffs);min_image=min(min_image,minimum);max_res=max(max_res,res);exact+=mode=='exact26'
   for m,(atoms,matrix,sources) in matrices.items():
    xyz=matrix@whole;value=observe({'beads':[{**a,'evaluated_position_nm':p.tolist()} for a,p in zip(atoms,xyz)]});local[m].append([value[k] for k in ('d','phi_a','phi_b','theta_BBB')])
   chem.append(chemical(native,whole));times.append(float(frame.time)/1000);volumes.append(float(np.prod(box)))
 if limit is None:need(len(times)==40001,'full40001_frames')
 out=d/'SCIENCE';out.mkdir(exist_ok=True)
 if limit is not None:return {'frames':len(times),'min_physical_image_lower_bound_nm':min_image,'max_whole_closure_nm':max_res,'mapped_shapes':{m:np.asarray(x).shape for m,x in local.items()},'chemical_keys':sorted(chem[0]),'positive_native_decode':True}
 with (out/'ARRAYS.npz').open('wb') as f:np.savez_compressed(f,time_ns=times,volume_nm3=volumes,M2=local['M2'],M3=local['M3'])
 core.atomic_json(out/'CHEMICAL.json',chem)
 result={'UTC':core.utc(),'run_id':complete['run']['run_id'],'sequence':seq,'start':complete['run']['start'],'configuration':'AA-F','readout_complete':True,'frames':40001,'analysis_frames':39001,'physical_image_lower_bound_min_nm':min_image,'exact_image_fallback_frames':exact,'whole_closure_max_nm':max_res,'two_mappings_one_AA_run':True,'windows':{m:summary_windows(np.asarray(rows)) for m,rows in local.items()},'source_technical_sha256':core.sha(d/'TECHNICAL_COMPLETE.json'),'array_sha256':core.sha(out/'ARRAYS.npz'),'chemical_sha256':core.sha(out/'CHEMICAL.json'),'sampling_status':'PENDING_SIX_START_DIAGNOSIS','AA_CG_compatibility':'UNKNOWN'}
 core.atomic_json(out/'RUN_SUMMARY.json',result);return result

def clean(x):
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items() if k!='encoded'}
 if isinstance(x,(list,tuple)):return [clean(v) for v in x]
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 return x

def integrate(root):
 rows=[]
 for seq in ('WDF','WFD'):
  dirs=[root/'runs'/f'e2mono__{seq}__AA_F__s{i}' for i in range(1,7)]
  need(all((d/'SCIENCE/RUN_SUMMARY.json').exists() for d in dirs),'six_scientific_runs_required')
  chemistry=[json.loads((d/'SCIENCE/CHEMICAL.json').read_text()) for d in dirs]
  for model in ('M2','M3'):
   arrays=[np.load(d/'SCIENCE/ARRAYS.npz')[model] for d in dirs]
   local=[[dict(zip(('d','phi_a','phi_b','theta_BBB'),map(float,row))) for row in arr] for arr in arrays]
   result=clean(diagnostic_env['diagnose_group'](local,chemistry,pipeline='AA',n_bootstrap=10000,seed=734920))
   result.update(sequence=seq,mapping=model,configuration='AA-F',scope='E2 G6 new unit; ASP χ1 replaces original LYS χ1',AA_CG_compatibility='UNKNOWN',empirical_d_run_means=[float(a[1000:,0].mean()) for a in arrays])
   core.atomic_json(root/f'{seq}__{model}__DIAGNOSIS.json',result);rows.append(result)
 core.atomic_json(root/'E2_SCIENCE_COMPLETE.json',{'UTC':core.utc(),'units':[{k:r[k] for k in ('sequence','mapping','sampling_status','empirical_d_run_means')} for r in rows],'physical_runs':12,'AA_C_not_present':True,'AA_CG_compatibility':'UNKNOWN','no_automatic_extension':True})

def main():
 p=argparse.ArgumentParser();p.add_argument('--run',type=Path);p.add_argument('--integrate',type=Path);p.add_argument('--limit',type=int);a=p.parse_args()
 print(json.dumps(read_run(a.run,a.limit),ensure_ascii=False) if a.run else json.dumps(integrate(a.integrate)))
if __name__=='__main__':main()
