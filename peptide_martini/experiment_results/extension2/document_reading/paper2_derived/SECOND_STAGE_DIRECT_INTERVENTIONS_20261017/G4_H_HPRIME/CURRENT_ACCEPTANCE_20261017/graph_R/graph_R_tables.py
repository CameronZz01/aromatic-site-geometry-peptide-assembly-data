"""Arithmetic-only four-arm tables; no new categories or inferential gates."""
import json
import math
import statistics

ARMS=('A','H','HPRIME','OFF')
WINDOWS=('primary','companion')
LAGS=(1,3,10,30,100)


def old_records(path):
    out={}
    for line in path.read_text().splitlines():
        r=json.loads(line)
        if r.get('event')=='RUN_READOUT_COMPLETE':
            q=r['result']
            if q['run'] in out:raise ValueError('duplicate_old_run')
            out[q['run']]=q
    expected={f'{s}_slo{i}_{a}'for s in('KWW','WKW')for i in(1,2,3)for a in('A','OFF')}
    if set(out)!=expected:raise ValueError('original_twelve_scope')
    return out


def subtract(a,b):
    return None if a is None or b is None else a-b


def ratio(a,b):
    return None if a is None or b is None or b==0 else a/b


def complete_mean(values):
    return None if any(x is None for x in values) else statistics.mean(values)


def summary(values):
    good=[v for v in values if v is not None]
    return {'values':values,'mean':complete_mean(values),'minimum':min(good)if good else None,'maximum':max(good)if good else None,
            'n_valid':len(good),'signs':[None if v is None else (1 if v>0 else -1 if v<0 else 0)for v in values]}


def metrics(record,window,block=None):
    held=record.get('read_release_hold') is True
    xl=record['crosslayer'][window]
    lc=record['largest_component'][window]
    x=xl['run_mean']if block is None else xl['blocks'][block]
    c=lc['run_mean']if block is None else lc['blocks'][block]
    out={'association_partner_degree':x['association_partner_degree_2EG_over_N_frame_mean'],
         'largest_component_fraction':c['lcc_mean']}
    for tau in LAGS:
        lag=record['partner_retention'][window]['lags'][str(tau)]
        row=lag if block is None else lag['blocks'][block]
        for q in('R','C_grid'):
            out[f'{q}_tau{tau}']=row.get(q,{}).get('main_start_equal_mean')
        rr=row.get('R',{})
        out[f'mean_initial_partner_count_tau{tau}']=ratio(rr.get('sum_initial'),rr.get('valid_peptide_starts'))
        if block is None:
            for label,st in lag['R_by_initial_partner_count'].items():
                out[f'R_initial{label}_tau{tau}']=st['main_start_equal_mean']
    return {key:None if held else value for key,value in out.items()}


def effect(values, *, comparable=True):
    a,h,hp,off=[values[k]for k in ARMS]
    e_h,e_hp,e_off=subtract(h,a),subtract(hp,a),subtract(off,a)
    interaction=None if any(v is None for v in(e_off,e_h,e_hp))else e_off-e_h-e_hp
    out=dict(values,H_minus_A=e_h,HPRIME_minus_A=e_hp,OFF_minus_A=e_off,
                OFF_minus_H=subtract(off,h),OFF_minus_HPRIME=subtract(off,hp),interaction_linear=interaction,
                recovery_ratio_H=ratio(e_h,e_off),recovery_ratio_HPRIME=ratio(e_hp,e_off))
    if not comparable:
        out={k:v if k in ARMS else None for k,v in out.items()}
    return out


def build_tables(new,old):
    expected={f'KWW_slo{i}_{a}'for i in(1,2,3)for a in('H','HPRIME')}
    if set(new)!=expected:raise ValueError('new_six_scope')
    all_runs={**old,**new};member=[];combined=[];contrasts=[];coverage=[];support=[];graph_support=[]
    for window in WINDOWS:
      for block in(None,0,1,2,3,4,5):
        values={rid:metrics(r,window,block)for rid,r in all_runs.items()}
        for rid,record in all_runs.items():
          graph=record['largest_component'][window]
          graph=graph['run_mean']if block is None else graph['blocks'][block]
          graph_support.append({'run':rid,'window':window,'block':block,'raw_graph_support':graph,'read_release_hold':record.get('read_release_hold')is True})
          for tau in LAGS:
            raw=record['partner_retention'][window]['lags'][str(tau)]
            raw=raw if block is None else raw['blocks'][block]
            rr=raw.get('R',{})
            support.append({'run':rid,'window':window,'block':block,'tau_ns':tau,'R':rr,'C_grid':raw.get('C_grid'),
                            'mean_initial_partner_count':ratio(rr.get('sum_initial'),rr.get('valid_peptide_starts')),
                            'status':raw.get('status','computed'),'read_release_hold':record.get('read_release_hold')is True})
        names=list(values['KWW_slo1_A'])
        for name in names:
          stratum=name.startswith('R_initial')
          if stratum:
            label,tau=name[len('R_initial'):].rsplit('_tau',1)
            cv=[None if r.get('read_release_hold') else r['partner_retention'][window]['lags'][tau]['R_by_initial_partner_count'][label]['coverage_peptide_start_fraction']for r in all_runs.values()]
            allowed=all(v is not None and v>0 for v in cv)
          else:allowed=True
          comparison_status='COMPARABLE_DESCRIPTIVE_ONLY'if allowed else'SUPPORT_INSUFFICIENT'
          paired=[]
          for i in(1,2,3):
            v={a:values[f'KWW_slo{i}_{a}'][name]for a in ARMS}
            row={'window':window,'block':block,'metric':name,'common_id':f'KWW_slo{i}',**effect(v,comparable=allowed)}
            member.append(row);paired.append(row)
          cols={key:summary([r[key]for r in paired])for key in paired[0]if key not in('window','block','metric','common_id')}
          # Ratio of mean responses is distinct from the mean of three ratios.
          cols['ratio_mean_responses_H']=ratio(cols['H_minus_A']['mean'],cols['OFF_minus_A']['mean'])
          cols['ratio_mean_responses_HPRIME']=ratio(cols['HPRIME_minus_A']['mean'],cols['OFF_minus_A']['mean'])
          den=[r['OFF_minus_A']for r in paired]
          cols['OFF_denominator_values']=den
          cols['ratio_interpretation']='descriptive_only'if all(d is not None and d!=0 for d in den)and (all(d>0 for d in den)or all(d<0 for d in den))else'zero_missing_or_mixed_sign_denominators'
          combined.append({'window':window,'block':block,'metric':name,'comparison_status':comparison_status,**cols})
          for row in paired:row['comparison_status']=comparison_status
          wa=[values[f'WKW_slo{i}_A'][name]for i in(1,2,3)]
          wo=[values[f'WKW_slo{i}_OFF'][name]for i in(1,2,3)]
          ref=complete_mean(wa)
          for arm in ARMS:
            kv=[values[f'KWW_slo{i}_{arm}'][name]for i in(1,2,3)]
            contrasts.append({'window':window,'block':block,'metric':name,'KWW_arm':arm,'reference':'fixed_WKW_A','reference_values':wa,'KWW_values':kv,'comparison_status':comparison_status,'contrast':subtract(ref,complete_mean(kv))if allowed else None})
          hp=[values[f'KWW_slo{i}_HPRIME'][name]for i in(1,2,3)]
          contrasts.append({'window':window,'block':block,'metric':name,'KWW_arm':'HPRIME','reference':'matched_WKW_OFF','reference_values':wo,'KWW_values':hp,'comparison_status':comparison_status,'contrast':subtract(complete_mean(wo),complete_mean(hp))if allowed else None})
        if block is None:
          for tau in LAGS:
            for label in('1-4','5-8','9-12','>=13'):
              cv={rid:None if r.get('read_release_hold') else r['partner_retention'][window]['lags'][str(tau)]['R_by_initial_partner_count'][label]['coverage_peptide_start_fraction']for rid,r in all_runs.items()}
              coverage.append({'window':window,'tau_ns':tau,'initial_partner_stratum':label,'run_coverage':cv,'all_eighteen_runs_covered':all(v is not None and v>0 for v in cv.values()),
                               'comparison_rule':'if_any_required_run_missing_no_stratum_comparison'})
    return {'schema':'G4HH-original-N600-graph-R-four-arm-tables-v1','member_rows':member,'summary_rows':combined,'fixed_and_matched_reference_rows':contrasts,
            'R_initial_partner_stratum_coverage':coverage,'R_support_and_initial_partner_counts':support,'graph_support':graph_support,
            'held_new_runs':[rid for rid,r in new.items()if r.get('read_release_hold')],
            'original_A_OFF_rejudged':False,'new_categories':False,'three_common_starts_not_significance':True,'R_shared_reported':False,
            'linear_scale_only':True,'interaction_not_independent_chemical_contribution':True}
