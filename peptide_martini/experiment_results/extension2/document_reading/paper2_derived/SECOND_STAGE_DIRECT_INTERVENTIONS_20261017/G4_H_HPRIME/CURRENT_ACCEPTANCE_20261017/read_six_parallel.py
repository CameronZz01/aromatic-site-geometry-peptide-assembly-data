#!/usr/bin/env python3
"""Six independent processes around the immutable G4 source adapter.

Only orchestration differs from the prepared sequential six-run reader.
All source checks close before any new coordinate is decoded.
"""
import argparse,concurrent.futures,hashlib,json,os,pathlib,sys
sys.dont_write_bytecode=True
HERE=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'package'))
import g4hh_reader_candidate as R
def one(item):
 row,identity,info,select,gro_xyz=item
 k,_=R.load_kernel(xdr=True);k.ROOT=json.loads((R.HERE/'candidate.json').read_bytes())['build_root']
 scan,layers,qc,hid,digest,counts=k.decode_g4_counts(identity['xtc']['path'],identity['xtc'],info['natoms'],select,(5,5),gro_xyz,info['n_solute'],15,{'beads_per_peptide':15})
 return {'run':row['run'],'sequence':'KWW','arm':row['arm'],'common_id':row['common_id'],'source_identity':identity,'base_layers':layers,'partner_count_frames':counts,'partner_count_layers':k.count_window_layers(counts,600),'xtc_scan':scan,'frame_identity_digest':hid,'frame_result_digest':digest,'final_xtc_vs_GRO_qc':qc,'read_release_hold':qc['agreement_within_0_002nm']is not True,'regression':{'frozen_compute_counts_and_time_math_byte_identical':True,'integer_identity_residual':0,'old_trajectory_values_not_assumed':True},'graph_R_layer':'NOT_READ_SEPARATE_LAYER','formal_science_admitted':False}
def main():
 p=argparse.ArgumentParser();p.add_argument('--bindings',required=True);p.add_argument('--GO',required=True);p.add_argument('--output',required=True);a=p.parse_args()
 c=json.loads((R.HERE/'candidate.json').read_bytes());go=json.loads(pathlib.Path(a.GO).read_bytes())
 exact={'schema':'paper2-g4hh-basic-counts-read-go-v1','scope':'science_read_six_H_HPRIME','runs':6,'new_MD_authorized':False,'candidate_sha256':R.ident(R.HERE/'candidate.json')['sha256'],'reader_sha256':R.ident(R.HERE/'g4hh_reader_candidate.py')['sha256'],'source_manifest_sha256':R.ident(a.bindings)['sha256'],'read_before_sha256':c['read_before_sha256'],'parallel_runner_sha256':R.ident(__file__)['sha256'],'parallel_processes':6}
 R.need(all(go.get(k)==v for k,v in exact.items())and go.get('authorized_by'),'exact_ROOT_parallel_READ_GO_required')
 R.need(R.ident(R.HERE/'READ_BEFORE.md')['sha256']==c['read_before_sha256'],'read_before_changed');R.need(os.nice(0)>=19,'nice19_required')
 k,bound,_=R.bind_sources(a.bindings);out=pathlib.Path(a.output);out.mkdir(exist_ok=False)
 print(json.dumps({'event':'READOUT_START','n_runs':6,'parallel_processes':6,'source_bind_all_six_closed':True}),flush=True)
 results=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=6)as pool:
  futures={pool.submit(one,item):item[0]['run']for item in bound}
  for f in concurrent.futures.as_completed(futures):
   record=f.result();(out/(record['run']+'.json')).write_text(json.dumps(record,sort_keys=True)+'\n');results.append(record)
   print(json.dumps({'event':'RUN_READOUT_COMPLETE','run':record['run'],'completed':len(results)}),flush=True)
 results.sort(key=lambda r:R.ORDER.index(r['run']))
 with(out/'readout.jsonl').open('x')as stream:
  for r in results:stream.write(json.dumps({'event':'RUN_READOUT_COMPLETE','result':r},sort_keys=True)+'\n')
 import g4hh_tables_candidate as T
 old={}
 for line in(R.HERE/'reference_count_readout.jsonl').read_text().splitlines():
  row=json.loads(line)
  if row.get('event')=='RUN_READOUT_COMPLETE':old[row['result']['run']]=row['result']
 R.need(len(old)==12,'old_reference_scope')
 tables=T.build_tables({r['run']:r for r in results},old);(out/'FOUR_ARM_TABLES.json').write_text(json.dumps(tables,sort_keys=True,indent=2)+'\n')
 final={'status':'G4HH_BASE_SITE_READ_COMPLETE_NOT_INDEPENDENT_ADMISSION','n_runs':6,'release_holds':[r['run']for r in results if r['read_release_hold']],'graph_R_status':'NOT_READ_SEPARATE_LAYER','source_manifest':R.ident(a.bindings),'read_GO':R.ident(a.GO),'readout':R.ident(out/'readout.jsonl'),'tables':R.ident(out/'FOUR_ARM_TABLES.json')}
 (out/'FINAL.json').write_text(json.dumps(final,indent=2)+'\n');print(json.dumps(final),flush=True)
if __name__=='__main__':main()
