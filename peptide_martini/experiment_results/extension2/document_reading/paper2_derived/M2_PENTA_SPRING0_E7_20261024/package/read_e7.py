#!/usr/bin/env python3
"""E7 auto-reader: accepted O/d/site-count/R kernels, M2 17-bead input adapter.

Association-qualified graph is deliberately not inferred from the M3/G6 null.
The E7 question concerns E-spring conditional effects, not a new graph claim.
"""
import argparse,fcntl,importlib.util,inspect,json,re
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
HERE=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('e7_source',HERE/'read_single_source.py')
base=importlib.util.module_from_spec(s);s.loader.exec_module(base)
base.SITE_COUNTS=(4,4)
# Only atom-count input adapter; decoder, time grid, cache and coordinates unchanged.
decoder=inspect.getsource(base.decode)
assert decoder.count('N * 12')==2
exec(compile(decoder.replace('N * 12','N * 17'),'<E7-17-bead-input-adapter>','exec'),base.__dict__)

def geometry_frame(xyz,box,bbs,backbone,k,select):
 positions=np.asarray(xyz,dtype=float).reshape(600,17,3);box=np.asarray(box,dtype=float)
 b=positions[:,bbs[1]]-positions[:,bbs[0]];b-=box*np.round(b/box)
 distance=k.site_center_distances(np.asarray(xyz,dtype=float)[select],box,600,(4,4))
 angles=[]
 for center in (1,2,3):
  u=positions[:,backbone[center-1]]-positions[:,backbone[center]];v=positions[:,backbone[center+1]]-positions[:,backbone[center]]
  u-=box*np.round(u/box);v-=box*np.round(v/box)
  cosine=(u*v).sum(axis=1)/(np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1))
  angles.append(np.degrees(np.arccos(np.clip(cosine,-1,1))))
 return np.column_stack((np.linalg.norm(b,axis=1),distance)),np.column_stack(angles)

def diagnostics(run,row):
 common=run.parent.parent/'common'/row['common_id'];out={}
 for phase,d,prefix in [('monomer',common,'mono'),('em',run,'em'),('nvt',run,'nvt'),('npt',run,'npt'),('production',run,'md')]:
  streams=[d/(prefix+'.log')]
  if phase=='production':streams +=[d/'production.stdout',d/'production.stderr']
  else:streams +=[d/(prefix+'_mdrun.stdout'),d/(prefix+'_mdrun.stderr')]
  texts={p.name:p.read_text(errors='replace')for p in streams if p.exists()};combined='\n'.join(texts.values());log=texts.get(prefix+'.log','')
  fmax=re.findall(r'Maximum force\s*=\s*([-+\d.eE]+)',log)
  rowd={'source_sha256':{p.name:base.sha(p)for p in streams if p.exists()},'LINCS_by_stream':{n:t.count('LINCS WARNING')for n,t in texts.items()},'fatal_by_stream':{n:t.count('Fatal error')for n,t in texts.items()},'finished':('Finished mdrun'in log),'Fmax':float(fmax[-1])if fmax else None,'stopping_mode':'machine_precision'if'converged to machine precision'in log else'Fmax_target'if'converged to Fmax'in log else'fixed_duration'}
  assert rowd['finished']and not any(rowd['fatal_by_stream'].values()),'unfinished_or_fatal:'+phase
  if phase!='em':assert not any(rowd['LINCS_by_stream'].values()),'LINCS_in_strict_stage:'+phase
  if phase=='monomer':assert rowd['Fmax']is not None and rowd['Fmax']<10,'monomer_Fmax'
  rowd['policy']='inherited_full_system_EM_diagnostic_not_zero_warning_or_Fmax10_gate'if phase=='em'else'strict_zero_LINCS_and_fatal'
  out[phase]=rowd
 return out

def read(run,seq,arm,out):
 run,out=Path(run),Path(out);out.mkdir(parents=True,exist_ok=True)
 with(out/'.reader.lock').open('a+')as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  plan=json.loads((HERE/'PLAN.json').read_text());row=next(r for r in plan['runs']if r['run_id']==run.name)
  assert row['sequence']==seq and row['arm']==arm and seq in ('SKWWS','SWKWS')and arm in ('A','SPRING0')
  tech=json.loads((run/'TECHNICAL_COMPLETE.json').read_text());assert tech['production_ns']==350
  assert base.sha(run/'PEP_0.itp')==base.sha(HERE/row['itp'])
  files={n:base.pin(run/n)for n in ('md.xtc','md.tpr','md.gro','md.log','PEP_0.itp','TECHNICAL_COMPLETE.json')}
  for n in ('md.xtc','md.tpr','md.gro','md.log','PEP_0.itp'):assert tech['files'][n]['sha256']==files[n]['sha256']
  identity=dict(run_id=run.name,sequence=seq,arm=arm,N=600,expected_ns=350,files=files,reader_sha256=base.sha(__file__),kernels=base.PINS)
  prep_diagnostics=diagnostics(run,row);base.atomic(out/'PREP_DIAGNOSTICS.json',prep_diagnostics)
  done=out/'READ_COMPLETE.json'
  if done.exists():
   r=json.loads(done.read_text());assert r['source_identity']==identity
   for p,h in r['output_sha256'].items():assert base.sha(out/p)==h
   return r
  k=base.load_math();k.SITE_TABLE={'TRP':['SC1','SC2','SC3','SC4']}
  atoms=k.parse_itp_atoms((run/'PEP_0.itp').read_text());assert len(atoms)==17
  assert sorted(set(a['residue_index']for a in atoms))==[1,2,3,4,5]
  residues=[i+1 for i,a in enumerate(seq)if a=='W'];local=[];bbs=[]
  for rid in residues:
   group=[(i,a)for i,a in enumerate(atoms)if a['residue_index']==rid]
   assert {a['bead_name']for i,a in group}=={'BB','SC1','SC2','SC3','SC4'}
   for name in ('SC1','SC2','SC3','SC4'):local.append(next(i for i,a in group if a['bead_name']==name))
   bbs.append(next(i for i,a in group if a['bead_name']=='BB'))
  select=np.array([17*m+i for m in range(600)for i in local])
  gro=(run/'md.gro').read_bytes();natoms,xyz=k.parse_gro_prefix(gro,10200,lambda i:(atoms[i%17]['residue_name'],atoms[i%17]['bead_name']))
  assert k.gro_peptide_atoms(gro)==10200
  scan,index=base.decode(k,run,out,identity,select,xyz);assert scan['natoms']==natoms
  saved=[base.frame_cache(out/r['path'])for r in index['frames']]
  rows=[json.loads(str(q['row']))for q in saved[:350]];counts=[json.loads(str(q['counts']))for q in saved[:350]]
  ku=[q['ku']for q in saved[:350]];ks=[q['ks']for q in saved[:350]]
  windows={'primary':(50,350),'companion':(0,300)};small=out/'SMALL_RESULTS';small.mkdir(exist_ok=True)
  basic=dict(source_identity=identity,site_roles={'W_resids':residues,'local_site_indices_0based':local,'counts':[4,4]},base_layers={n:k.window_layer(rows,a,z)for n,(a,z)in windows.items()},partner_count_layers=k.count_window_layers(counts,600),terminal_qc=json.loads(str(saved[350]['qc'])),XTC_scan=scan)
  base.atomic(small/'BASIC_SITE.json',basic)
  retention={n:k.retention_window(ku[a:z],ks[a:z],[r['logical_time_ps']for r in rows[a:z]])for n,(a,z)in windows.items()};base.atomic(small/'RETENTION.json',retention)
  backbone=[next(i for i,a in enumerate(atoms)if a['residue_index']==rid and a['bead_name']=='BB')for rid in range(1,6)]
  bd=[];angles=[]
  for q in saved[:350]:
   frame_bd,frame_angles=geometry_frame(q['xyz'],np.diag(q['box']),bbs,backbone,k,select);bd.append(frame_bd);angles.append(frame_angles)
  arr=np.array(bd);angle_array=np.array(angles);assert np.isfinite(angle_array).all()
  np.savez_compressed(out/'BACKBONE_DISTANCE.npz',B_d_nm=arr,theta_BBB_degrees=angle_array,times_ps=np.array([r['logical_time_ps']for r in rows]))
  geometry={n:dict(B_mean_nm=float(arr[a:z,:,0].mean()),d_mean_nm=float(arr[a:z,:,1].mean()),n_peptide_frames=(z-a)*600,quantiles_B_nm=np.quantile(arr[a:z,:,0],[0,.05,.25,.5,.75,.95,1]).tolist(),quantiles_d_nm=np.quantile(arr[a:z,:,1],[0,.05,.25,.5,.75,.95,1]).tolist())for n,(a,z)in windows.items()}
  for name,(a,z)in windows.items():geometry[name]['theta_BBB_mean_degrees']=angle_array[a:z].mean(axis=(0,1)).tolist()
  base.atomic(small/'GEOMETRY.json',dict(definition='B is MIC span between aromatic-residue BB beads; d is same equal-weight aromatic site-center distance as accepted penta reader; theta columns are backbone triples 1-2-3, 2-3-4, 3-4-5',windows=geometry,distribution_path='BACKBONE_DISTANCE.npz',distribution_sha256=base.sha(out/'BACKBONE_DISTANCE.npz')))
  assert basic['terminal_qc']['within_0_002nm']
  result=dict(status='COMPLETE',UTC=datetime.now(timezone.utc).isoformat(),source_identity=identity,components={'basic_sites':'COMPLETE','retention':'COMPLETE','backbone_geometry':'COMPLETE','qualified_graph':'NOT_IN_E7_PRIMARY_SCOPE'},selected_frames=350,sampling_status='NOT_ASSESSED',scientific_admission=False,output_sha256={**{str(p.relative_to(out)):base.sha(p)for p in small.glob('*.json')},'PREP_DIAGNOSTICS.json':base.sha(out/'PREP_DIAGNOSTICS.json')})
  base.atomic(done,result);return result
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--run-dir',required=True);p.add_argument('--sequence',required=True);p.add_argument('--arm',required=True);p.add_argument('--out',required=True);a=p.parse_args();r=read(a.run_dir,a.sequence,a.arm,a.out);print(json.dumps({k:r[k]for k in ('status','components','selected_frames')}))
