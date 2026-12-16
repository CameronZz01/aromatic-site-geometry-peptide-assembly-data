#!/usr/bin/env python3
"""Independent raw-summary/four-arm replay, without the production consumer."""
import argparse,json,math,pathlib,hashlib
LAGS=(1,3,10,30,100);ARMS=('A','H','HPRIME','OFF')
def near(a,b):
 if a is None or b is None:assert a is b,(a,b)
 else:assert abs(a-b)<=1e-11,(a,b)
def average(v):return math.fsum(v)/len(v)if v and all(x is not None for x in v)else None
def read(p):
 out={}
 for line in p.read_text().splitlines():
  v=json.loads(line)
  if v.get('event')=='RUN_READOUT_COMPLETE':r=v['result'];assert r['run']not in out;out[r['run']]=r
 return out
def get(r,w,b,name):
 if r.get('read_release_hold'):return None
 if name in('association_partner_degree','largest_component_fraction'):
  lay=r['crosslayer'if name=='association_partner_degree'else'largest_component'][w];v=lay['run_mean']if b is None else lay['blocks'][b]
  return v['association_partner_degree_2EG_over_N_frame_mean'if name=='association_partner_degree'else'lcc_mean']
 if name.startswith('R_initial'):
  label,tau=name[len('R_initial'):].rsplit('_tau',1);return r['partner_retention'][w]['lags'][tau]['R_by_initial_partner_count'][label]['main_start_equal_mean']
 label,tau=name.rsplit('_tau',1);lag=r['partner_retention'][w]['lags'][tau];v=lag if b is None else lag['blocks'][b]
 if label=='mean_initial_partner_count':
  q=v.get('R',{});return q.get('sum_initial',0)/q['valid_peptide_starts']if q.get('valid_peptide_starts')else None
 return v.get(label,{}).get('main_start_equal_mean')
def allowed(allr,w,name):
 if not name.startswith('R_initial'):return True
 label,tau=name[len('R_initial'):].rsplit('_tau',1)
 return all(not r.get('read_release_hold')and r['partner_retention'][w]['lags'][tau]['R_by_initial_partner_count'][label]['coverage_peptide_start_fraction']>0 for r in allr.values())
def main():
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--package',required=True);p.add_argument('--basic',required=True);a=p.parse_args();out=pathlib.Path(a.output);pack=pathlib.Path(a.package)
 new=read(out/'readout.jsonl');old=read(pack/'old_A_OFF_readout.jsonl');base=read(pathlib.Path(a.basic));assert len(new)==6 and len(old)==12 and set(new)==set(base)
 allr={**old,**new};checks=0
 for rid,r in new.items():
  assert not r['read_release_hold']and r['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']
  for key in('source_identity','base_layers','frame_identity_digest','frame_result_digest','final_xtc_vs_GRO_qc'):assert r[key]==base[rid][key]
  for w in('primary','companion'):
   x=r['crosslayer'][w];g=r['largest_component'][w];assert x['run_mean']['n_frames']==g['run_mean']['n']==300
   assert 0<=g['run_mean']['P_frames']<=300 and 0<=g['run_mean']['lcc_min']<=g['run_mean']['lcc_mean']<=g['run_mean']['lcc_max']<=1
   for key in('association_partner_degree_2EG_over_N_frame_mean','E_G_frame_mean'):
    near(average([b[key]for b in x['blocks']]),x['run_mean'][key]);checks+=1
   near(x['run_mean']['association_partner_degree_2EG_over_N_frame_mean'],2*x['run_mean']['E_G_frame_mean']/600)
   near(average([b['lcc_mean']for b in g['blocks']]),g['run_mean']['lcc_mean']);assert sum(b['P_frames']for b in g['blocks'])==g['run_mean']['P_frames'];checks+=1
   for tau in LAGS:
    lag=r['partner_retention'][w]['lags'][str(tau)];assert lag['n_starts_grid_intact']==200 and len(lag['blocks'])==6
    assert all(b['status']=='not_applicable'and b['n_starts']==0 for b in lag['blocks'][4:])
    for name in('R','C_grid','R_shared'):
     v=lag[name];bs=[b[name]for b in lag['blocks'][:4]]
     assert v['valid_starts']==sum(b['valid_starts']for b in bs)and v['valid_peptide_starts']==sum(b['valid_peptide_starts']for b in bs)
     for k in('sum_numerator','sum_initial'):assert v[k]==sum(b[k]for b in bs)
     near(v['coverage_peptide_start_fraction'],v['valid_peptide_starts']/120000)
     if v['valid_starts']:near(v['main_start_equal_mean'],math.fsum(b['main_start_equal_mean']*b['valid_starts']for b in bs if b['valid_starts'])/v['valid_starts'])
     assert 0<=v['sum_numerator']<=v['sum_initial'];checks+=1
    assert lag['C_grid']['sum_numerator']<=lag['R']['sum_numerator'];near(lag['C_grid']['main_start_equal_mean'],lag['R']['main_start_equal_mean'])if tau==1 else None
    for st in lag['R_by_initial_partner_count'].values():
     assert 0<=st['sum_numerator']<=st['sum_initial'];near(st['coverage_peptide_start_fraction'],st['valid_peptide_starts']/120000);checks+=1
 table=json.loads((out/'FOUR_ARM_GRAPH_R_TABLES.json').read_bytes());assert not table['held_new_runs'];members={}
 for row in table['member_rows']:
  w,b,name,start=(row[k]for k in('window','block','metric','common_id'));v={arm:get(allr[start+'_'+arm],w,b,name)for arm in ARMS}
  for arm in ARMS:near(row[arm],v[arm])
  sub=lambda a,b:None if a is None or b is None else a-b
  h,hp,off=sub(v['H'],v['A']),sub(v['HPRIME'],v['A']),sub(v['OFF'],v['A'])
  effect={'H_minus_A':h,'HPRIME_minus_A':hp,'OFF_minus_A':off,'OFF_minus_H':sub(v['OFF'],v['H']),'OFF_minus_HPRIME':sub(v['OFF'],v['HPRIME']),'interaction_linear':None if any(q is None for q in(h,hp,off))else off-h-hp,'recovery_ratio_H':h/off if off and h is not None else None,'recovery_ratio_HPRIME':hp/off if off and hp is not None else None}
  ok=allowed(allr,w,name)
  for key,num in effect.items():near(row[key],num if ok else None);checks+=1
  assert row['comparison_status']==('COMPARABLE_DESCRIPTIVE_ONLY'if ok else'SUPPORT_INSUFFICIENT');members[(w,b,name,start)]=row
 for row in table['summary_rows']:
  w,b,name=(row[k]for k in('window','block','metric'));rs=[members[(w,b,name,'KWW_slo'+str(i))]for i in(1,2,3)]
  for key,value in row.items():
   if isinstance(value,dict)and 'values'in value:
    vals=[r[key]for r in rs];assert value['values']==vals;near(value['mean'],average(vals));checks+=1
  for arm,key in [('H','H_minus_A'),('HPRIME','HPRIME_minus_A')]:
   num=average([r[key]for r in rs]);den=average([r['OFF_minus_A']for r in rs]);near(row['ratio_mean_responses_'+arm],num/den if den and num is not None else None)
 for row in table['fixed_and_matched_reference_rows']:
  w,b,name=(row[k]for k in('window','block','metric'));refarm='A'if row['reference']=='fixed_WKW_A'else'OFF';rv=[get(allr[f'WKW_slo{i}_{refarm}'],w,b,name)for i in(1,2,3)];kv=[get(allr[f'KWW_slo{i}_{row["KWW_arm"]}'],w,b,name)for i in(1,2,3)]
  assert row['reference_values']==rv and row['KWW_values']==kv;ra,ka=average(rv),average(kv);near(row['contrast'],ra-ka if allowed(allr,w,name)and ra is not None and ka is not None else None);checks+=1
 for c in table['R_initial_partner_stratum_coverage']:
  vals={rid:None if r.get('read_release_hold')else r['partner_retention'][c['window']]['lags'][str(c['tau_ns'])]['R_by_initial_partner_count'][c['initial_partner_stratum']]['coverage_peptide_start_fraction']for rid,r in allr.items()}
  assert c['run_coverage']==vals and c['all_eighteen_runs_covered']==all(v is not None and v>0 for v in vals.values())
 result={'status':'INDEPENDENT_G4HH_GRAPH_R_SIX_SCIENCE_ACCEPTED','new_runs':6,'new_run_windows':12,'member_rows':len(table['member_rows']),'summary_rows':len(table['summary_rows']),'reference_rows':len(table['fixed_and_matched_reference_rows']),'arithmetic_and_raw_summary_checks':checks,'release_holds':0,'all_six_base_same_frame_regression':True,'readout_sha256':hashlib.sha256((out/'readout.jsonl').read_bytes()).hexdigest(),'tables_sha256':hashlib.sha256((out/'FOUR_ARM_GRAPH_R_TABLES.json').read_bytes()).hexdigest(),'not_equilibrium_sampling_certification':True}
 (out/'INDEPENDENT_GRAPH_R_SCIENCE_ACCEPTANCE.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':main()
