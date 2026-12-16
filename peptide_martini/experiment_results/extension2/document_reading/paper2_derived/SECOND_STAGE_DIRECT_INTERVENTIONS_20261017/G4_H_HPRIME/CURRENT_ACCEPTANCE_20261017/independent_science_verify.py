#!/usr/bin/env python3
"""Independent arithmetic replay; no import of reader or table producer."""
import argparse,hashlib,json,math,pathlib
FIELDS=('site1_partner_count_sum','site2_partner_count_sum','site_shared_partner_count_sum','site_partner_incidence_sum','aromatic_partner_count_sum','aromatic_residue_contact_count_sum')
BASE={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides'}
COUNTS={'n1':FIELDS[0],'n2':FIELDS[1],'I_site':FIELDS[2],'S_count':FIELDS[3]}
def close(a,b):
 if a is None or b is None:assert a is b
 else:assert abs(a-b)<=1e-12,(a,b)
def records(p):
 out={}
 for line in p.read_text().splitlines():
  row=json.loads(line)
  if row.get('event')=='RUN_READOUT_COMPLETE':
   r=row['result'];assert r['run']not in out;out[r['run']]=r
 return out
def means(r,w):
 b=r.get('base_layers',r.get('old_layers'))[w]['run_mean'];c=r['partner_count_layers'][w]['run_mean']
 return {**{q:b[f]for q,f in BASE.items()},**{q:c[f+'_all_peptide_frame_equal_mean']for q,f in COUNTS.items()}}
def main():
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--package',required=True);a=p.parse_args();out=pathlib.Path(a.output);pack=pathlib.Path(a.package)
 new=records(out/'readout.jsonl');old=records(pack/'reference_count_readout.jsonl');assert set(new)=={f'KWW_slo{i}_{arm}'for i in(1,2,3)for arm in('H','HPRIME')};assert len(old)==12
 checks=0
 for rid,r in new.items():
  assert not r['read_release_hold']and r['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']is True
  s=r['xtc_scan'];assert s['frames']==17501 and s['first_step']==0 and s['last_step']==17500000 and s['last_time_ps']==350000
  frames=r['partner_count_frames'];assert len(frames)==350 and[x['logical_time_ps']for x in frames]==list(range(500,350000,1000))
  for f in frames:
   n1,n2,I,S,U,A=(f[k]for k in FIELDS);assert U==n1+n2-I and S==n1+n2 and A>=S>=U
   assert f['identity_residual_max_per_peptide']==f['ordering_violation_count']==0;checks+=1
  for w,lo in [('primary',50),('companion',0)]:
   layer=r['partner_count_layers'][w]
   for block,(l,z,target)in enumerate([(lo,lo+300,layer['run_mean'])]+[(lo+50*i,lo+50*(i+1),layer['blocks'][i])for i in range(6)]):
    for name in FIELDS:
     vals=[x[name]for x in frames[l:z]];assert sum(vals)==target[name+'_over_frames'];close(sum(vals)/(600*len(vals)),target[name+'_all_peptide_frame_equal_mean']);checks+=1
   for q,name in BASE.items():
    b=r['base_layers'][w];close(math.fsum(x[name]for x in b['blocks'])/6,b['run_mean'][name]);checks+=1
   close(layer['run_mean'][FIELDS[4]+'_all_peptide_frame_equal_mean'],r['base_layers'][w]['run_mean'][BASE['U']])
   close(layer['run_mean'][FIELDS[5]+'_all_peptide_frame_equal_mean'],r['base_layers'][w]['run_mean'][BASE['A']])
 table=json.loads((out/'FOUR_ARM_TABLES.json').read_bytes());allr={**old,**new};nrows=0
 for w in('primary','companion'):
  members=table['windows'][w]['member_rows'];assert len(members)==24
  for row in members:
   start=row['common_start'];q=row['quantity'];v={arm:means(allr[f'KWW_{start}_{arm}'],w)[q]for arm in('A','H','HPRIME','OFF')}
   for arm,x in v.items():close(row['endpoints'][arm],x)
   eh=v['H']-v['A'];ep=v['HPRIME']-v['A'];eo=v['OFF']-v['A']
   for key,x in {'e_H':eh,'e_HPRIME':ep,'e_OFF':eo,'OFF_minus_H':v['OFF']-v['H'],'OFF_minus_HPRIME':v['OFF']-v['HPRIME'],'I_linear':eo-eh-ep,'r_H':eh/eo if eo else None,'r_HPRIME':ep/eo if eo else None}.items():close(row[key],x);checks+=1
   nrows+=1
  for g in table['windows'][w]['group_rows']:
   q=g['quantity'];rows=[r for r in members if r['quantity']==q]
   for key in('e_H','e_HPRIME','e_OFF','OFF_minus_H','OFF_minus_HPRIME','I_linear'):
    close(g['member_response_summaries'][key]['mean'],math.fsum(r[key]for r in rows)/3)
   for arm in('A','H','HPRIME','OFF'):
    x=math.fsum(means(allr[f'KWW_slo{i}_{arm}'],w)[q]for i in(1,2,3))/3
    close(g['arm_endpoint_summaries'][arm]['mean'],x)
    ref=math.fsum(means(allr[f'WKW_slo{i}_A'],w)[q]for i in(1,2,3))/3;close(g['primary_fixed_WKW_A_contrasts'][arm],ref-x);checks+=1
   for arm,key in [('H','e_H'),('HPRIME','e_HPRIME')]:
    num=math.fsum(r[key]for r in rows)/3;den=math.fsum(r['e_OFF']for r in rows)/3;close(g['member_response_summaries']['r_'+arm]['ratio_of_mean_responses'],num/den if den else None)
 report={'status':'INDEPENDENT_G4HH_BASE_SITE_SCIENCE_ACCEPTED','n_new_runs':6,'run_windows':12,'raw_count_frames':2100,'four_arm_member_rows':nrows,'arithmetic_checks':checks,'readout_sha256':hashlib.sha256((out/'readout.jsonl').read_bytes()).hexdigest(),'tables_sha256':hashlib.sha256((out/'FOUR_ARM_TABLES.json').read_bytes()).hexdigest(),'all_release_holds':0,'graph_R_status':'NOT_READ_SEPARATE_LAYER','no_equivalence_or_significance_claim':True}
 (out/'INDEPENDENT_SCIENCE_ACCEPTANCE.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
if __name__=='__main__':main()
