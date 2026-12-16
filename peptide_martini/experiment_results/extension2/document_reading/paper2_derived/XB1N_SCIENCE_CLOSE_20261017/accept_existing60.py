#!/usr/bin/env python3
"""Original batch rules and fixed low references; local tables, no SSH/MD.

Transport parser is the already audited xb3n parser with locator-only changes.
New inputs remain separate from old accepted reference streams and split runs.
"""
import argparse,ast,json,math,pathlib,sys
sys.dont_write_bytecode=True
from read_candidate import HERE,DOC,DER,SPECS,load,save,sha
OLD=DER/'XB3N_SCIENCE_CLOSE_20261017';LOW=DER/'TETRA_EXTRA_HEPTA_EXEC'
sys.path.insert(0,str(LOW))
import fixed_judge_draft as fixed
import old_reference_draft as oldref
QUANT={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides'}
WINDOWS={'main':(.5,299.5),'late':(300.5,599.5)}
PARSER=OLD/'accept_existing33.py';PARSER_SHA='d90c6ef965d66dce6ea25bdb8533796cce3faae94a4a27c2cabe0e99134b791e'
KEYS=tuple(k for k in SPECS if k!='pentaG1B')
T18=DER/'MONO_AA_CG/production_candidate_v0_1_20261007/reader_closure_local_candidate/crosshost_AAF_candidate_v0_1_20261008/MONO_SIX_START_SCIENTIFIC_CLI_CANDIDATE_v0_2_20261009/working/SCI2_CPU6_CURRENT_20261012/RESULT_CAPTURE/actual_20261013/xb1n_metadata/read18_adapter'
PENTA=DOC/'second_paper_penta8h_tables_v2_20261004_final.py'
PENTA_SHA='44d45e982aaf000656385313571121aaaa33acc271dc1c00e64084a4db1011c9'
def parser(root=HERE,node='xb1n'):
 assert sha(PARSER)==PARSER_SHA
 source=PARSER.read_text();tree=ast.parse(source);ns={'HERE':root,'json':json,'sha':sha,'math':math,'QUANT':QUANT,'WINDOWS':WINDOWS}
 part=ast.get_source_segment(source,next(x for x in tree.body if isinstance(x,ast.FunctionDef)and x.name=='parse'))
 assert part.count("start[0]['node']=='xb3n'")==1
 part=part.replace("start[0]['node']=='xb3n'","start[0]['node']=="+repr(node))
 part=part.replace("rglob('*md_full_TPR_*.json')","rglob('*.json')").replace("json.loads(fp.read_bytes())['tprs']","json.loads(fp.read_bytes()).get('tprs',[])")
 exec(compile(part,'<original parser with locator and native gate discovery adaptation>','exec'),ns)
 return ns['parse']
def label_base(focus):
 b=fixed.base();b.FOCAL=focus
 source=fixed.BASE.read_text();n=next(n for n in ast.parse(source).body if isinstance(n,ast.FunctionDef)and n.name=='within_zh')
 s=ast.get_source_segment(source,n);assert s.count('"SSFKFSS "')==1
 exec(compile(s.replace('"SSFKFSS "','FOCAL + " "'),'<actual focus label>','exec'),b.__dict__)
 return b
def run_context(results,model,seqs,held_ids=()):
 selected=[r for r in results if r['arm'].startswith(model+'_')and r['sequence']in seqs]
 runs={(model,r['sequence'],r['replicate']):r for r in selected}
 assert len(runs)==len(selected)
 missing={(model,s,'r'+str(i)):{'code':'NOT_READ','run':s+'_r'+str(i),'upstream_cause':'not yet included in accepted scientific input'}for s in seqs for i in range(1,7)if(model,s,'r'+str(i))not in runs}
 held={(model,r['sequence'],r['replicate']):['A9_qc_600ns']for r in selected if r['run_id']in held_ids}
 return runs,missing,held
def three_layers(results,model,focus,reference,q,held_ids=()):
 """Explicit both-batch availability; partial source not replaced by another layer."""
 b=label_base(focus);r,m,h=run_context(results,model,(focus,reference),held_ids);out={}
 for w in WINDOWS:
  per={bt:b.batch_cell(r,m,h,model,reference,w,q,reps)for bt,reps in b.BATCHES.items()}
  pooled=b.batch_cell(r,m,h,model,reference,w,q,b.BATCHES['A']+b.BATCHES['B'])
  seps={x['separation']for x in per.values()};direction=next(iter(seps))if len(seps)==1 and None not in seps and 'overlap'not in seps else None
  out[w]={'batches':per,'pooled':pooled.get('C_hepta'),'scale':abs(per['A']['C_hepta']-per['B']['C_hepta'])if all('C_hepta'in x for x in per.values())else None,
   'direction_this_window':direction,'status':'COMPLETE'if all(x['separation']is not None for x in per.values())else'INCOMPLETE',
   'release_hold':sorted({x for z in per.values()for x in z['release_hold']})}
 return out
def compare_old(new,prior,w,b):
 x=prior[w];ds={p['direction_this_window']for p in prior.values()};full=next(iter(ds))if len(ds)==1 and None not in ds else None
 direction=x['direction_this_window'];rec={'status':x['status'],'old':x,'direction_two_batches_two_windows':full,
  'direction_this_window':direction,'release_hold':x['release_hold'],'C_high_minus_C_old_unpaired':None if new['pooled'].get('C_hepta')is None or x['pooled']is None else new['pooled']['C_hepta']-x['pooled'],
  'batch_scale_old':x['scale'],'main_reference_fallback':False}
 if direction is None:
  rec.update(migration='not evaluable'if x['status']=='INCOMPLETE'else'no direction in old layer',batch_A=None,batch_B=None)
 else:
  a,z=[b.against(new['batch_'+bt],direction,'')for bt in('A','B')]
  rec.update(migration=b.cross(a,z),batch_A=a,batch_B=z)
 cnew=new['pooled'].get('C_hepta');rec['abs_C_high_minus_abs_C_old'],rec['magnitude_rule']=b.magnitude(cnew,x['pooled'],x['status']=='COMPLETE')
 return rec
def reused_xb3(key):
 acc=OLD/'INDEPENDENT_REPLAY_33.json';assert sha(acc)=='04bbec36ef3c23829a9e5e3bc3f51711300ee8dc5d5097ce2cc52415898b02c7'
 return parser(OLD,'xb3n')(key)
def old_tetra18():
 acc=T18/'ACTUAL18_INDEPENDENT_UNSIGNED_TABLES/ROOT_ACTUAL18_READOUT_AND_PARTIAL_TABLES_ADMISSION.json'
 j=json.loads(acc.read_text());assert sha(acc).startswith('54359d45')
 p=T18/'ACTUAL_READ18_CANDIDATE/readout_xb1n.jsonl';assert sha(p).startswith('eca33f23')
 es=[json.loads(x)for x in p.read_text().splitlines()];assert es[-1]['event']=='SSH_CLOSED'and es[-1]['returncode']==0
 rr=[x['result']for x in es if x['event']=='RUN_READOUT_COMPLETE'];assert len(rr)==18 and all(r['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']for r in rr)
 assert all(r['arm']=='M3_TETRA6_LOW_A'for r in rr)
 return rr
def old_high_penta():
 assert sha(PENTA)==PENTA_SHA;j=load('xb1_high_old_penta',PENTA);j.check_final();j.check_pins();out={}
 entries=[(DER/'BJ2N_SCIENCE_CLOSE_20261017/penta15/readout',('M2_PENTA8H_G1_HIGH_A','M2_PENTA8H_G6_HIGH_A')),
          (OLD/'penta24',tuple('M2_PENTA8H_'+g+'_HIGH_B'for g in('G1','G4','G6')))]
 for directory,arms in entries:
  c=json.loads((directory/'candidate.json').read_text())
  rr,mm,hh,ff=j.load_readouts({a:directory/('readout_'+a+'.jsonl')for a in arms},c,sha(directory/'candidate.json'),j.NOTE_SHA,j.PAYLOAD_SHA,allow_incomplete=True)
  assert not hh and not(set(rr)&set(out));out.update(rr)
 assert len(out)==39
 return j,out
def reference_runs(key):
 if key=='high6B':return reused_xb3('low6A')[1]+reused_xb3('low6B')[1]
 if key=='highTB12':return old_tetra18()
 return []
def high_cells(key,results,held_ids,pentaj,pentaruns):
 cohort,arm,_,_,_=SPECS[key];model=arm[:2];cohort0=cohort[:-1];cells=[];oldlow=reference_runs(key)
 th=pentaj.tri_high_runs()
 for f in fixed.family_rows():
  if f['cohort']!=cohort0:continue
  b=label_base(f['focus']);r,m,h=run_context(results,model,(f['focus'],f['reference']),held_ids)
  # The contract fixes same-name low as primary. Other high layers stay separate.
  tri_f=f['main_old_focus']if f['main_old_layer']=='tri'else f['other_old_focus']
  tri_r=f['main_old_reference']if f['main_old_layer']=='tri'else f['other_old_reference']
  pent_f=f['main_old_focus']if f['main_old_layer']=='penta'else f['other_old_focus']
  pent_r=f['main_old_reference']if f['main_old_layer']=='penta'else f['other_old_reference']
  for q in QUANT:
   low=three_layers(oldlow,model,f['focus'],f['reference'],q)
   penta=three_layers(list(pentaruns.values()),model,pent_f,pent_r,q)
   tri={}
   for w in WINDOWS:
    batches=pentaj.TRI_HIGH_BATCHES[model]
    vals={(s,bt,rep):th.get((model,s,rep,w,q))for s in(tri_f,tri_r)for bt,reps in batches.items()for rep in reps}
    if any(v is None for v in vals.values()):tri[w]={'status':'INCOMPLETE','batches':{},'pooled':None,'scale':None,'direction_this_window':None,'release_hold':[]}
    else:
     z=b._layer(lambda s,bt,rep:vals[s,bt,rep],tri_f,tri_r,batches);seps={t['separation']for t in z['batches'].values()};z.update(status='COMPLETE',direction_this_window=next(iter(seps))if len(seps)==1 and 'overlap'not in seps else None,release_hold=[]);tri[w]=z
   for w in WINDOWS:
    per={bt:b.batch_cell(r,m,h,model,f['reference'],w,q,reps)for bt,reps in b.BATCHES.items()};pool=b.batch_cell(r,m,h,model,f['reference'],w,q,b.BATCHES['A']+b.BATCHES['B'])
    c={'cohort':cohort,'family':f,'model':model,'window':w,'quantity':q,'batch_A':per['A'],'batch_B':per['B'],'pooled':pool,'within_cross_batch':b.within_cross(per['A'],per['B']),
     'batch_scale_new':abs(per['A']['C_hepta']-per['B']['C_hepta'])if all('C_hepta'in x for x in per.values())else None,
     'sign_definition':'focus minus reference','unpaired':True,'primary_reference':'same-name low condition, never substituted','old_references':{}}
    for name,p in [('same_name_low',low),('high_penta_companion',penta),('high_tri_companion',tri)]:c['old_references'][name]=compare_old(c,p,w,b)
    c['primary_migration']=c['old_references']['same_name_low']['migration']
    c['release_hold']=sorted({x for z in per.values()for x in z['release_hold']}|{x for z in c['old_references'].values()for x in z['release_hold']})
    cells.append(c)
 return cells
def build(keys):
 assert keys and set(keys)<=set(KEYS)
 frozen=json.loads((HERE/'TABLE_FREEZE60.json').read_text())
 assert all(sha(path)==digest for path,digest in frozen['pins'].items()),'Frozen table code or accepted reference drift'
 out=HERE/('tables_'+'_'.join(keys));assert not out.exists(),'Never overwrite prior scientific tables'
 parsed={k:parser()(k)for k in keys};cells=[];ep=[];blocks=[];holds=[];reuse=[];old=oldref.load_old()
 pj,pr=old_high_penta()if any(SPECS[k][2]==1200 for k in keys)else(None,None)
 for key,(meta,results,rows,bs,held)in parsed.items():
  ep+=rows;blocks+=bs;holds+=held
  if key=='highTB12':
   extra=reused_xb3('highT6');assert not({r['run_id']for r in results}&{r['run_id']for r in extra[1]})
   results=results+extra[1];held=held+extra[4];reuse.append({'key':'xb3n/highT6','n':6,'stream_sha256':sha(OLD/'highT6/readout_highT6.jsonl')})
  if meta['N']==1200:cells+=high_cells(key,results,held,pj,pr);continue
  fs=[f for f in fixed.family_rows()if f['cohort']==meta['cohort']];seqs={s for f in fs for s in(f['focus'],f['reference'])};rr,mm,hh=run_context(results,meta['model'],seqs,held)
  for f in fs:
   for q in QUANT:
    prior=oldref.layers(old,f['id'],meta['model'],q)
    for w in WINDOWS:
     c=fixed.cell(rr,mm,hh,meta['model'],f['id'],w,q,prior)
     c['primary_migration']=c['old_references'][f['main_old_layer']]['migration'];c['release_hold']=sorted({x for z in(c['batch_A'],c['batch_B'])for x in z['release_hold']}|{x for z in c['old_references'].values()for x in z.get('release_hold',[])})
     cells.append(c)
 unique={r['run_id']for r in ep};assert len(ep)==2*len(unique)==2*sum(SPECS[k][-1]for k in keys)
 report={'status':'ORIGINAL_RULE_TABLES_COMPLETE_PENDING_INDEPENDENT_ACCEPTANCE','keys':keys,'new_runs':len(unique),'new_run_windows':len(ep),'reused_for_split_batch':reuse,
  'release_hold_run_ids':holds,'whole_module_complete':False,'scientific_sampling_claim':False,'original_contracts':{k:x[0]['note_sha256']for k,x in parsed.items()},
  'streams':{k:sha(HERE/k/('readout_'+k+'.jsonl'))for k in keys},'script_sha256':sha(__file__),'parser_sha256':PARSER_SHA,
  'table_freeze_sha256':sha(HERE/'TABLE_FREEZE60.json'),
  'primary_reference_never_substituted':True,'high_reference_window_and_full_window_directions_separate':True}
 out.mkdir();save(out/'ACCEPTANCE.json',report);save(out/'cells.json',cells)
 b=fixed.base();save(out/'run_windows.tsv',b.tsv(ep,list(dict.fromkeys(k for r in ep for k in r))).encode());save(out/'blocks.tsv',b.tsv(blocks,list(dict.fromkeys(k for r in blocks for k in r))).encode())
 save(out/'OUTPUT_SHA256.json',{p.name:sha(p)for p in out.iterdir()if p.is_file()})
 print(json.dumps(report,ensure_ascii=False))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('keys',nargs='+',choices=KEYS);a=p.parse_args();build(a.keys)
