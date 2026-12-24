#!/usr/bin/env python3
"""Check and tabulate 33 runs with the range rules of each batch; absent arms stay missing."""
import argparse,ast,csv,io,json,math,pathlib,sys
from penta_existing_entry import HERE,DOC,load,save,sha
from existing33_entry import SPECS,FAMILIES,LOW
QUANT={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides'}
WINDOWS={'main':(0.5,299.5),'late':(300.5,599.5)}
def table(rows):
 if not rows:return b''
 f=io.StringIO();w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t');w.writeheader();w.writerows(rows);return f.getvalue().encode()
def parse(key):
 out=HERE/key;c=json.loads((out/'candidate.json').read_bytes());meta=c['metadata'];p=out/('readout_'+key+'.jsonl')
 events=[json.loads(x)for x in p.read_bytes().splitlines()];assert events[0]['event']=='PRE_CLAIM_PROBE'
 assert events[-1]['event']=='SSH_CLOSED'and events[-1]['returncode']==0
 assert not any(e['event']in('READOUT_STOP_NOT_PRODUCTION_FAILURE','STREAM_CORRUPT','LOCAL_STREAM_ERROR')for e in events)
 start=[e for e in events if e['event']=='READOUT_START'];assert len(start)==1
 assert start[0]['candidate_sha256']==sha(out/'candidate.json')and start[0]['declaration_sha256']==meta['note_sha256']
 assert start[0]['host']==c['programs'][key]['host']and start[0]['node']=='xb3n'
 results=[e['result']for e in events if e['event']=='RUN_READOUT_COMPLETE'];assert [e['n_runs']for e in events if e['event']=='ALL_COMPLETE']==[len(c['runs'])]==[len(results)]
 assert len({r['run_id']for r in results})==len(results)
 bound={r['run']:r for r in c['runs']};source=json.loads((out/'SOURCE_CAPTURE.json').read_bytes());files=source['files']
 gates={}
 for fp in (out/'source_files').rglob('*md_full_TPR_*.json'):
  for r in json.loads(fp.read_bytes())['tprs']:gates[r['tpr']]=r
 endpoints=[];blocks=[];holds=[]
 for r in results:
  b=bound[r['run']];assert all(r[f]==b[f]for f in ('run_id','sequence','replicate','arm','half','site_counts'))
  assert r['n_molecules_actual_gro']==r['n_molecules_actual_receipt']==meta['N']
  si=r['source_identity'];assert si['receipt']['sha256']==files[b['dir']+'/run_receipt.json']['sha256']
  rc=json.loads(__import__('base64').b64decode(files[b['dir']+'/run_receipt.json']['raw']))
  for k,v in {'itp':rc['packing']['peptide_itp_sha256'],'tpr':rc['trajectory']['md_tpr_sha256'],'gro':rc['trajectory']['md_gro_sha256'],'xtc':rc['trajectory']['md_xtc']['sha256']}.items():assert si[k]['sha256']==v
  assert si['xtc']['size']==rc['trajectory']['md_xtc']['size']
  gate=gates[b['dir']+'/md.tpr'];assert gate['tpr_sha256']==si['tpr']['sha256']
  if not r['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']:holds.append(r['run_id'])
  for win,(first,last) in WINDOWS.items():
   layer=r['layers'][win];m=layer['run_mean'];bs=layer['blocks']
   assert layer['start_ns']==first and layer['end_ns']==last and m['n_frames']==300 and len(bs)==6
   for i,z in enumerate(bs):assert z['n_frames']==50 and z['block_index']==i and z['start_ns']==first+50*i and z['end_ns']==first+50*i+49
   for q,k in QUANT.items():
    nkey='O_frames_with_coverage'if q=='O'else'n_frames';weights=[z[nkey]for z in bs];den=sum(weights)
    value=math.fsum(z[k]*w for z,w in zip(bs,weights)if w)/den if den else None
    assert (value is None and m[k]is None)or abs(value-m[k])<1e-10,(key,r['run'],q)
   conc=m['concentration_frame_mean_mM'];facts=gate['facts'];seq=b['sequence']
   endpoints.append({'key':key,'cohort':meta['cohort'],'model':meta['model'],'arm':b['arm'],'run':r['run'],'run_id':b['analysis_run_id'],'window':win,
    **{q:m[k]for q,k in QUANT.items()},'O_coverage_fraction':m['O_coverage_fraction'],'O_frames_with_coverage':m['O_frames_with_coverage'],
    'N':meta['N'],'c_mM':conc,'volume_harmonic_nm3':meta['N']*1000/(0.602214076*conc),
    'edge_equivalent_nm':(meta['N']*1000/(0.602214076*conc))**(1/3),
    'volume_definition':'derived from mean inverse volume; not arithmetic mean volume',
    'aromatic_mM':2*conc,'residue_mM':len(seq)*conc,'bead_mM':r['beads_per_peptide']*conc,
    'model_mass_g_mol':facts['mass_total'],'mass_g_L':conc*facts['mass_total']/1000,'ion_counts':json.dumps(facts['ion_counts'],sort_keys=True),
    'xtc_sha256':si['xtc']['sha256'],'final_QC':r['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']})
   blocks +=[{'key':key,'run_id':b['analysis_run_id'],'window':win,**z}for z in bs]
 return meta,results,endpoints,blocks,holds
def build(keys):
 parsed={k:parse(k)for k in keys};out=HERE/('tables_'+'_'.join(keys));out.mkdir()
 sys.path.insert(0,str(LOW));import fixed_judge_draft as fixed;import old_reference_draft as oldref
 cells=[];ep=[];blocks=[];hold=[]
 for k,(meta,results,rows,bs,hh)in parsed.items():ep+=rows;blocks+=bs;hold+=hh
 groups={SPECS[k][0]for k in keys}
 for cohort in sorted(groups):
  group=[x for k,x in parsed.items()if SPECS[k][0]==cohort];model=group[0][0]['model'];runs={(model,r['sequence'],r['replicate']):r for g in group for r in g[1]}
  b=fixed.base();allseq={s for pair in FAMILIES[cohort]for s in pair}
  held_ids={run_id for g in group for run_id in g[4]}
  held={(model,r['sequence'],r['replicate']):['A9_qc_600ns']for g in group for r in g[1]if r['run_id']in held_ids}
  missing={(model,s,'r'+str(i)):{'code':'NOT_READ','upstream_cause':'other source or batch not included in this node readout'}for s in allseq for i in range(1,7)if(model,s,'r'+str(i))not in runs}
  if cohort=='hepta6':
   old=oldref.load_old()
   for q in QUANT:
    layers=oldref.layers(old,'G6_WFD_WDF',model,q)
    for win in WINDOWS:cells.append(fixed.cell(runs,missing,held,model,'G6_WFD_WDF',win,q,layers))
  else:
   for focus,ref in FAMILIES[cohort]:
    b.FOCAL=focus
    text=fixed.BASE.read_text();node=next(n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef)and n.name=='within_label')
    label=ast.get_source_segment(text,node);assert label.count('"SSFKFSS "')==1
    exec(compile(label.replace('"SSFKFSS "','FOCAL + " "'),'<actual fixed focus label>','exec'),b.__dict__)
    for q in QUANT:
     for win in WINDOWS:
      A=b.batch_cell(runs,missing,held,model,ref,win,q,b.BATCHES['A']);B=b.batch_cell(runs,missing,held,model,ref,win,q,b.BATCHES['B'])
      pooled=b.batch_cell(runs,missing,held,model,ref,win,q,b.BATCHES['A']+b.BATCHES['B'])
      cells.append({'cohort':cohort,'model':model,'focus':focus,'reference':ref,'quantity':q,'window':win,
       'batch_A':A,'batch_B':B,'pooled':pooled,'within_cross_batch':b.within_cross(A,B),
       'primary_low_reference':'NOT_READ_IN_CURRENT_SCIENTIFIC_INPUT; no fallback','migration':'not evaluable','sign_definition':'focus minus reference; above/below are absolute signs, not old-layer preservation'})
 report={'status':'NODE_READOUT_COMPLETE_PENDING_OTHER_NODE_MODULE_MERGE','n':sum(len(x[1])for x in parsed.values()),'keys':keys,
  'release_hold_run_ids':hold,'numerical_readouts_complete':not hold,'whole_module_complete':False,'scientific_sampling_claim':False,
  'original_contracts':{k:x[0]['note_sha256']for k,x in parsed.items()},'streams':{k:sha(HERE/k/('readout_'+k+'.jsonl'))for k in keys},
  'means_vs_six_fixed_blocks_reproduced':True,'actual_receipt_XTC_GRO_TPR_and_masses_bound':True}
 save(out/'ACCEPTANCE.json',report);save(out/'run_windows.tsv',table(ep));save(out/'blocks.tsv',table(blocks));save(out/'cells.json',cells)
 save(out/'OUTPUT_SHA256.json',{p.name:sha(p)for p in out.iterdir()if p.is_file()})
 print(json.dumps(report,ensure_ascii=False))
def test():
 sys.path.insert(0,str(LOW));import fixed_judge_draft as fixed
 b=fixed.base();assert b.sep([1,2,3],[4,5,6])in('below',-1)
 assert b.sep([1,2,3],[3,4,5])not in('above','below',1,-1)
 assert b.sep([4,5,6],[1,2,3])in('above',1)
 assert math.isclose(math.fsum([.1,.2,.3])/3,.2)
 print(json.dumps({'status':'PASS','frozen_range_boundary_checks':3,'mean_check':1,'no_target_read':True}))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');p.add_argument('keys',nargs='*');a=p.parse_args();test()if a.test else build(a.keys)
