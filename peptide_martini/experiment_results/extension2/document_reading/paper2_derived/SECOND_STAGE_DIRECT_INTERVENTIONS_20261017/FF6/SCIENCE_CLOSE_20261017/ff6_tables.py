#!/usr/bin/env python3
"""Literal A/H/OFF member response tables; fixed FKF-A, never rejudge old OFF."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import statistics

QUANTITIES={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides',
            'U':'aromatic_partner_degree_all_peptides','coverage':'O_coverage_fraction'}
FROZEN_SHA={'A':'c6e5e21124acbf5168cd5e67423ea446644448cd92efcbbc83be32a0c8d3cf4f',
            'OFF':'e3dc9b1b66913cc96b807995b3ce269fa8fd72ab9828cc9a042cfa02322c4254'}

def need(x,why):
    if not x:raise ValueError(why)
def load(path):
    raw=Path(path).read_bytes();return raw, [json.loads(x) for x in raw.splitlines() if x]
def stream(path,arm):
    raw,rows=load(path)
    if arm in FROZEN_SHA:need(hashlib.sha256(raw).hexdigest()==FROZEN_SHA[arm],'frozen_source_SHA:'+arm)
    out={x['result']['run']:x['result'] for x in rows if x.get('event')=='RUN_READOUT_COMPLETE' and x['result'].get('arm')==arm}
    need(len(out)==(6 if arm=='H' else 9),'expected_arm_run_count:'+arm)
    if arm=='H':need(rows[-1].get('event')=='FF6_ALL_SIX_READ_COMPLETE','H_stream_not_complete')
    return raw,out
def value(row,w,q,block):
    layer=row['layers'][w]
    return (layer['run_mean'] if block is None else layer['blocks'][block])[QUANTITIES[q]]
def signed_ratio(top,bottom):return None if bottom==0 else top/bottom
def build(a_path,h_path,off_path,out):
    araw,A=stream(a_path,'A');hraw,H=stream(h_path,'H');oraw,OFF=stream(off_path,'OFF')
    pairs=[];summaries=[];counts=[]
    for window in ('primary','companion'):
      for block in (None,0,1,2,3,4,5):
       for q in QUANTITIES:
        reference=[value(A[f'FKF_saz{i}_A'],window,q,block) for i in (1,2,3)]
        ref=statistics.mean(reference) if all(x is not None for x in reference) else None
        for sequence in ('KFF','FFK'):
         rows=[]
         for i in (1,2,3):
          common=f'{sequence}_saz{i}';a=value(A[common+'_A'],window,q,block);h=value(H[common+'_H'],window,q,block);o=value(OFF[common+'_OFF'],window,q,block)
          valid=all(x is not None for x in (a,h,o,ref))
          row={'window':window,'block':block,'sequence':sequence,'replicate':f'saz{i}','quantity':q,
               'status':'VALUES_AVAILABLE' if valid else 'SUPPORT_INSUFFICIENT', 'A':a,'H':h,'OFF':o,'fixed_FKF_A_mean':ref,
               'H_minus_A':h-a if valid else None,'OFF_minus_A':o-a if valid else None,'H_minus_OFF':h-o if valid else None,
               'r_i':signed_ratio(h-a,o-a) if valid else None,
               'fixed_C_A':ref-a if valid else None,'fixed_C_H':ref-h if valid else None,'fixed_C_OFF':ref-o if valid else None}
          pairs.append(row);rows.append(row)
         if all(r['status']=='VALUES_AVAILABLE' for r in rows):
          means={k:statistics.mean(r[k] for r in rows) for k in ('A','H','OFF','H_minus_A','OFF_minus_A','H_minus_OFF','fixed_C_A','fixed_C_H','fixed_C_OFF')}
          den=[r['OFF_minus_A'] for r in rows]
          stable=all(x>0 for x in den) or all(x<0 for x in den)
          summaries.append({'window':window,'block':block,'sequence':sequence,'quantity':q,'n_common_starts':3,
                **means,'three_start_ranges':{k:[min(r[k] for r in rows),max(r[k] for r in rows)] for k in ('A','H','OFF','H_minus_A','OFF_minus_A','H_minus_OFF')},
                'r_mean':signed_ratio(means['H_minus_A'],means['OFF_minus_A']),
                'denominator_stable_same_sign':stable,'ratio_interpretation':'SIGNED_DESCRIPTION_ONLY_NO_EQUIVALENCE' if stable else 'DENOMINATOR_UNSTABLE_NO_INTERPRETATION'})
      # Site counts currently exist only for H; no fabricated A/OFF values.
      for name,row in H.items():counts.append({'run':name,'window':window,'arm':'H',**row['count_layers'][window],
                                            'A_OFF_site_counts':'NOT_READ_IN_THIS_SCOPE'})
    result={'schema':'paper2-ff6-three-arm-response-v1','status':'COMPLETE_SCIENCE_TABLES_PENDING_ROOT_ACCEPTANCE','n_H_runs':6,
            'sources':{k:{'path':str(p),'sha256':hashlib.sha256(raw).hexdigest()} for k,p,raw in [('A',a_path,araw),('H',h_path,hraw),('OFF',off_path,oraw)]},
            'rules':{'fixed_reference':'FKF-A mean by matching window/block; FKF-OFF not substituted','paired':'same sequence/common start only',
              'ratio':'r_i and ratio of mean responses separately; no success/equivalence threshold','window_overlap_frames':250,
              'association_R':'NOT_READ_IN_THIS_SCOPE','old_OFF_judgement':'UNCHANGED','counts':'H only; A/OFF companion counts not present'},
            'member_pairs':pairs,'member_summaries':summaries,'H_site_count_layers':counts}
    out=Path(out);out.mkdir(exist_ok=False,parents=True)
    (out/'FF6_science_tables.json').write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
    with (out/'member_pairs.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(pairs[0]),delimiter='\t');writer.writeheader();writer.writerows(pairs)
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--A',required=True);p.add_argument('--H',required=True);p.add_argument('--OFF',required=True);p.add_argument('--out',required=True);a=p.parse_args()
    print(build(a.A,a.H,a.OFF,a.out)['status'])
