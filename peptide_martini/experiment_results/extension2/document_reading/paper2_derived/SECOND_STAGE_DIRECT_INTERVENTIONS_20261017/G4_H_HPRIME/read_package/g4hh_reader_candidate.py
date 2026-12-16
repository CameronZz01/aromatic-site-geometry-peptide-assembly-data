#!/usr/bin/env python3
"""G4 H/Hprime source adapter; immutable accepted G4 geometry/count mathematics."""
import argparse,ast,copy,datetime,hashlib,json,math,os,pathlib,socket,statistics,struct,sys,time,types
from numbers import Integral
import numpy as np
from scipy.spatial import cKDTree
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve().parent
FROZEN_SHA='6db9257402723cf74b67cdab37625322b97432f15f4a1d6fb2ef31c3ec5c4939'
FUNCTIONS=('require','site_layout','site_center_distances','compute_sites_frame','aggregate','scanner_namespace','emit','is_sha256','read_small','read_bound','stable','canonical','receipt_digest','boot_id','concentration_mM','parse_itp_atoms','aromatic_selection','parse_gro_prefix','gro_peptide_atoms','check_xtc_header','current_niceness','gro_composition','bind_az_run','summarize','window_layer','check','partner_counts_from_residue_keys','validate_count_frame','summarize_counts','count_window_layers','site_partner_sets_with_residue_keys','count_frame','decode_g4_counts')
CONSTANTS=('N','SITE_TABLE','AA3','XTC_FRAMES','STEP_DELTA','TIME_DELTA_PS','LAST_STEP','LAST_PS','WANTED','QC_FRAME','WINDOW_SLICES','WINDOW_NS','SCAN_SOURCE','SCANNER_SHA','COUNT_FIELDS')
ORDER=tuple(f'KWW_slo{i}_{arm}'for i in (1,2,3)for arm in ('H','HPRIME'))
def ident(p):
 b=pathlib.Path(p).read_bytes();return {'size':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def need(ok,msg):
 if not ok:raise ValueError(msg)
def load_kernel(*,xdr=False):
 raw=(HERE/'frozen_counts_source.py').read_bytes();need(hashlib.sha256(raw).hexdigest()==FROZEN_SHA,'frozen_G4_source_SHA')
 source=raw.decode();tree=ast.parse(source);functions={n.name:ast.get_source_segment(source,n)for n in tree.body if isinstance(n,ast.FunctionDef)};values={}
 for n in tree.body:
  if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id in CONSTANTS:values[n.targets[0].id]=ast.literal_eval(n.value)
 need(set(values)==set(CONSTANTS),'frozen_constant_set')
 m=types.ModuleType('G4_original_math_only');m.__dict__.update(Path=pathlib.Path,np=np,cKDTree=cKDTree,Integral=Integral,hashlib=hashlib,json=json,os=os,sys=sys,datetime=datetime,time=time,struct=struct,socket=socket,statistics=statistics,**values)
 exec(compile('\n\n'.join(functions[n]for n in FUNCTIONS),'<byte-identical-frozen-G4-functions>','exec'),m.__dict__)
 if xdr:
  from MDAnalysis.lib.formats.libmdaxdr import XTCFile
  m.XTCFile=XTCFile
 return m,functions
def bind_sources(binding_file,*,dry=True):
 """Terminal metadata and exact current small inputs; no coordinate decode."""
 b=json.loads(pathlib.Path(binding_file).read_bytes());c=json.loads((HERE/'candidate.json').read_bytes());k,_=load_kernel()
 need(b.get('schema')=='paper2-g4hh-six-final-sources-v1' and b.get('complete')is True and tuple(r['run']for r in b['runs'])==ORDER,'actual_six_complete_source_manifest_required')
 need(socket.gethostname()==c['host'] and pathlib.Path('/proc/sys/kernel/random/boot_id').read_text().strip()==c['boot_id'],'bound_host_boot')
 need(b['build_candidate_sha256']==c['build_candidate_sha256'] and b['launch_candidate_sha256']==c['launch_candidate_sha256'],'candidate_source_scope')
 for row in b['metadata_files']:
  need(ident(row['path'])==row['identity'],'native_metadata_changed:'+row['path'])
 root=pathlib.Path(c['build_root']);launch=pathlib.Path(c['launcher_root'])
 need(ident(root/'package/candidate.json')['sha256']==c['build_candidate_sha256'] and ident(launch/'package/candidate.json')['sha256']==c['launch_candidate_sha256'],'actual_build_or_launch_candidate_changed')
 bc=json.loads((root/'package/candidate.json').read_bytes());expected_arms={p['run_id']:p['new_arm']for p in bc['pairs']}
 br=json.loads((root/'receipts/build_receipt.json').read_bytes());built={p['run_id']:p for p in br['pairs']}
 need(br['candidate_sha256']==c['build_candidate_sha256'] and br['n_runs']==6 and set(built)==set(ORDER),'actual_BUILD_receipt_scope')
 terminal=json.loads((launch/'receipts/launch_terminal.json').read_bytes())
 need(terminal['status']=='G4HH_COMPLETE_6_OF_6_TECHNICAL_NOT_SCIENCE_READ' and set(terminal['passed'])==set(ORDER) and not terminal['failed'],'all_six_native_QC_required')
 acceptance=json.loads((launch/'go/ROOT_BUILD_ACCEPTANCE.json').read_bytes())
 need(acceptance['status']=='PASS' and acceptance['all_six_gates_independently_checked']is True and acceptance['n_runs']==6 and acceptance['candidate_sha256']==c['build_candidate_sha256'] and acceptance['build_receipt_sha256']==ident(root/'receipts/build_receipt.json')['sha256'],'actual_independent_BUILD_admission')
 need(not(root/'receipts/build_stop.json').exists() and not(launch/'receipts/coordinator.stop.json').exists(),'upstream_STOP')
 k.ROOT=str(root);out=[]
 for row in b['runs']:
  rid=row['run'];record=launch/'receipts'/('run_'+rid+'.pass.json');pas=json.loads(record.read_bytes())
  need(row['arm']==rid.rsplit('_',1)[1] and row['common_id']==rid.rsplit('_',1)[0],'literal_run_arm_common_identity')
  need(ident(record)==row['pass_record'],'pass_receipt_changed')
  need(pas['run_id']==rid and pas['status']=='G4HH_RUN_TECHNICAL_PASS_350NS_NOT_FORMAL_600NS' and pas['returncode']==0 and pas['log_finished_mdrun']is True,'native_run_not_QC_PASS')
  need(pas['outputs_present']=={x:True for x in ('md.cpt','md.edr','md.gro','md.log','md.xtc')},'native_outputs_incomplete')
  need(ident(root/'runs'/rid/'md.tpr')==row['tpr'] and ident(root/'runs'/rid/'PEP_0.itp')==row['itp'],'actual_TPR_ITP_changed')
  need(row['tpr']==built[rid]['md_tpr'] and row['itp']['sha256']==expected_arms[rid]['itp_sha256'],'source_not_original_accepted_H_HPRIME_TPR_ITP')
  source={'run':rid,'sequence':'KWW','arm':row['arm'],'common_id':row['common_id'],'dir':str(root/'runs'/rid),'site_counts':[5,5],'tpr':row['tpr'],'itp':row['itp']}
  passed={'record':{'path':str(record),**row['pass_record']},'artefacts':pas['artefacts']}
  identity,info,select,gro_xyz,_=k.bind_az_run(source,passed)
  need(info['beads_per_peptide']==15 and info['site_counts']==[5,5] and info['n_molecules_actual_gro']==600,'actual_G4_selection')
  out.append((row,identity,info,select,gro_xyz))
 return k,out,b
def execute(binding_file,go_file):
 c=json.loads((HERE/'candidate.json').read_bytes());go=json.loads(pathlib.Path(go_file).read_bytes())
 exact={'schema':'paper2-g4hh-basic-counts-read-go-v1','scope':'science_read_six_H_HPRIME','runs':6,'new_MD_authorized':False,'candidate_sha256':ident(HERE/'candidate.json')['sha256'],'reader_sha256':ident(pathlib.Path(__file__).resolve())['sha256'],'source_manifest_sha256':ident(binding_file)['sha256'],'read_before_sha256':c['read_before_sha256']}
 need(all(go.get(k)==v for k,v in exact.items()) and go.get('authorized_by'),'exact_ROOT_READ_GO_required')
 need(ident(HERE/'READ_BEFORE.md')['sha256']==c['read_before_sha256'],'read_before_file_changed')
 need(os.nice(0)>=19,'nice19_required')
 k,bound,b=bind_sources(binding_file);xdr,_=load_kernel(xdr=True);k.XTCFile=xdr.XTCFile
 # All six source identities are closed before the first actual frame decode.
 k.emit({'event':'READOUT_START','n_runs':6,'candidate_sha256':exact['candidate_sha256'],'graph_R_layer':'NOT_READ_SEPARATE_SOURCE_ADAPTER_REQUIRED','formal_science_admitted':False})
 complete=0
 try:
  for row,identity,info,select,gro_xyz in bound:
   rid=row['run'];k.emit({'event':'RUN_START','run':rid,'completed':complete})
   scan,layers,qc,hid,digest,counts=k.decode_g4_counts(identity['xtc']['path'],identity['xtc'],info['natoms'],select,(5,5),gro_xyz,info['n_solute'],15,{'beads_per_peptide':15})
   out={'run':rid,'sequence':'KWW','arm':row['arm'],'common_id':row['common_id'],'source_identity':identity,'base_layers':layers,'partner_count_frames':counts,'partner_count_layers':k.count_window_layers(counts,600),'xtc_scan':scan,'frame_identity_digest':hid,'frame_result_digest':digest,'final_xtc_vs_GRO_qc':qc,'read_release_hold':qc['agreement_within_0_002nm']is not True,'regression':{'frozen_compute_counts_and_time_math_byte_identical':True,'integer_identity_residual':0,'old_trajectory_values_not_assumed':True},'graph_R_layer':'NOT_READ_SEPARATE_LAYER','formal_science_admitted':False}
   complete+=1;k.emit({'event':'RUN_READOUT_COMPLETE','result':out,'completed':complete})
  k.emit({'event':'ALL_COMPLETE','n_runs':complete,'new_MD':False,'formal_science_admitted':False})
 except Exception as e:
  k.emit({'event':'READOUT_STOP_NOT_PRODUCTION_FAILURE','completed':complete,'current_run':rid,'not_read_runs':list(ORDER[complete:]),'error':type(e).__name__+':'+str(e)})
  raise
def future_binding_from_native():
 """After native terminal only: construct metadata binding, never decode/read XTC."""
 c=json.loads((HERE/'candidate.json').read_bytes());root=pathlib.Path(c['build_root']);launch=pathlib.Path(c['launcher_root'])
 need((launch/'receipts/launch_terminal.json').is_file(),'NOT_READY_production_terminal_absent')
 term=json.loads((launch/'receipts/launch_terminal.json').read_bytes())
 need(term['status']=='G4HH_COMPLETE_6_OF_6_TECHNICAL_NOT_SCIENCE_READ' and set(term['passed'])==set(ORDER) and not term['failed'],'NOT_READY_not_all_six_native_PASS')
 paths=[root/'package/candidate.json',root/'package/package_manifest.json',root/'receipts/build_receipt.json',launch/'package/candidate.json',launch/'package/package_manifest.json',launch/'go/ROOT_BUILD_ACCEPTANCE.json',launch/'go/G4HH_LAUNCH_GO.json',launch/'receipts/launch_terminal.json']
 rows=[]
 for rid in ORDER:
  rec=launch/'receipts'/('run_'+rid+'.pass.json');need(rec.is_file(),'NOT_READY_run_pass_absent:'+rid)
  rows.append({'run':rid,'arm':'HPRIME'if rid.endswith('HPRIME')else'H','common_id':rid.rsplit('_',1)[0],'itp':ident(root/'runs'/rid/'PEP_0.itp'),'tpr':ident(root/'runs'/rid/'md.tpr'),'pass_record':ident(rec)})
 return {'schema':'paper2-g4hh-six-final-sources-v1','complete':True,'build_candidate_sha256':c['build_candidate_sha256'],'launch_candidate_sha256':c['launch_candidate_sha256'],'metadata_files':[{'path':str(p),'identity':ident(p)}for p in paths],'runs':rows,'XTC_decoded':False,'new_MD':False}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--bindings');a.add_argument('--GO');a.add_argument('--dry',action='store_true');a.add_argument('--prepare-native-bindings',action='store_true');args=a.parse_args()
 if args.prepare_native_bindings:print(json.dumps(future_binding_from_native(),sort_keys=True,indent=2))
 elif args.dry:
  _,runs,_=bind_sources(args.bindings);print(json.dumps({'status':'SOURCE_BIND_DRY_PASS_NO_FRAME_DECODE','runs':len(runs)}))
 else:execute(args.bindings,args.GO)
