"""Four-arm raw linear responses; no significance, equivalence or new PASS class."""
import math
STARTS=('slo1','slo2','slo3');ARMS=('A','H','HPRIME','OFF')
COUNT_NAMES={'n1':'site1_partner_count_sum','n2':'site2_partner_count_sum','I_site':'site_shared_partner_count_sum','S_count':'site_partner_incidence_sum'}
QUANTITIES=('O','d','A','U',*COUNT_NAMES)
BASE_NAMES={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides'}
def values(record,window):
 if record is None:return None,'NOT_READ'
 if record.get('read_release_hold')is True or record['final_xtc_vs_GRO_qc']['agreement_within_0_002nm']is not True:return None,'RELEASE_HOLD'
 basic=record.get('base_layers',record.get('old_layers'))[window]['run_mean'];counts=record['partner_count_layers'][window]['run_mean']
 out={q:basic[name]for q,name in BASE_NAMES.items()}
 out.update({q:counts[name+'_all_peptide_frame_equal_mean']for q,name in COUNT_NAMES.items()})
 if any(v is not None and not math.isfinite(v)for v in out.values()):raise ValueError('nonfinite_endpoint')
 if abs(out['U']-out['n1']-out['n2']+out['I_site'])>1e-12:raise ValueError('old_integer_identity_summary_mismatch')
 return out,'AVAILABLE'
def difference(a,b):return None if a is None or b is None else a-b
def summary(v):
 if len(v)!=3 or any(x is None for x in v):return {'status':'UNAVAILABLE_NOT_THREE_STARTS','n_available':sum(x is not None for x in v),'mean':None}
 return {'status':'DESCRIPTIVE_THREE_STARTS','n_available':3,'values':v,'mean':math.fsum(v)/3,'min':min(v),'max':max(v),'directions':[1 if x>0 else -1 if x<0 else 0 for x in v]}
def build_tables(new_records,old_records):
 """Inputs are accepted existing sources plus source-bound new raw readouts."""
 allowed={f'KWW_{s}_{a}'for s in STARTS for a in ('H','HPRIME')}
 if not set(new_records)<=allowed:raise ValueError('new_run_outside_exact_six')
 if set(old_records)!={f'{seq}_{s}_{a}'for s in STARTS for seq in ('KWW','WKW')for a in ('A','OFF')}:raise ValueError('old_reference_not_exact_12')
 out={'scope':'KWW same three common starts × four arms; fixed WKW-A primary','windows':{},'graph_R_status':'NOT_READ_SEPARATE_LAYER','new_success_categories':False,'statistical_significance_claimed':False}
 all_records={**old_records,**new_records}
 for window in ('primary','companion'):
  cells={rid:values(r,window)for rid,r in all_records.items()};members=[]
  for s in STARTS:
   endpoints={a:cells.get(f'KWW_{s}_{a}',(None,'NOT_READ'))for a in ARMS}
   for q in QUANTITIES:
    v={a:x[0][q]if x[0]is not None else None for a,x in endpoints.items()}
    eh=difference(v['H'],v['A']);ehp=difference(v['HPRIME'],v['A']);eo=difference(v['OFF'],v['A'])
    interaction=None if any(x is None for x in (eo,eh,ehp))else eo-eh-ehp
    r={a:None if eo is None or eo==0 or e is None else e/eo for a,e in (('H',eh),('HPRIME',ehp))}
    members.append({'common_start':s,'quantity':q,'endpoints':v,'endpoint_status':{a:x[1]for a,x in endpoints.items()},
     'e_H':eh,'e_HPRIME':ehp,'e_OFF':eo,'OFF_minus_H':difference(v['OFF'],v['H']),'OFF_minus_HPRIME':difference(v['OFF'],v['HPRIME']),
     'I_linear':interaction,'r_H':r['H'],'r_HPRIME':r['HPRIME'],'ratio_status':'ZERO_OR_UNAVAILABLE_DENOMINATOR'if eo is None or eo==0 else 'ARITHMETIC_ONLY_NO_NEAR_ZERO_THRESHOLD_OR_EQUIVALENCE'})
  groups=[]
  for q in QUANTITIES:
   rows=[r for r in members if r['quantity']==q]
   group={name:summary([r[name]for r in rows])for name in ('e_H','e_HPRIME','e_OFF','OFF_minus_H','OFF_minus_HPRIME','I_linear')}
   arm_summ={a:summary([r['endpoints'][a]for r in rows])for a in ARMS}
   refA=summary([cells[f'WKW_{s}_A'][0][q]if cells[f'WKW_{s}_A'][0]is not None else None for s in STARTS])
   refOFF=summary([cells[f'WKW_{s}_OFF'][0][q]if cells[f'WKW_{s}_OFF'][0]is not None else None for s in STARTS])
   contrast={a:difference(refA['mean'],arm_summ[a]['mean'])for a in ARMS}
   for a in ('H','HPRIME'):
    den=[r['e_OFF']for r in rows];mixed=all(d is not None for d in den)and min(den)<0<max(den)
    num=group['e_'+a]['mean'];d=group['e_OFF']['mean'];group['r_'+a]={'per_start':[r['r_'+a]for r in rows],'ratio_of_mean_responses':None if d is None or d==0 or num is None else num/d,'denominator_responses':den,'interpretation':'NO_INTERPRETATION_MIXED_DENOMINATOR_SIGNS'if mixed else 'DESCRIPTIVE_ARITHMETIC_ONLY_NO_CLOSE_ENOUGH_CLAIM'}
   groups.append({'quantity':q,'member_response_summaries':group,'arm_endpoint_summaries':arm_summ,'WKW_A_reference':refA,'WKW_OFF_reference':refOFF,'primary_fixed_WKW_A_contrasts':contrast,
     'HPRIME_matched_WKW_OFF_contrast':difference(refOFF['mean'],arm_summ['HPRIME']['mean']),
     'cross_sequence_start_numbers_paired':False,'main_scale':'linear difference; no log transform'})
  out['windows'][window]={'member_rows':members,'group_rows':groups,'primary_and_companion_independent':False}
 return out
