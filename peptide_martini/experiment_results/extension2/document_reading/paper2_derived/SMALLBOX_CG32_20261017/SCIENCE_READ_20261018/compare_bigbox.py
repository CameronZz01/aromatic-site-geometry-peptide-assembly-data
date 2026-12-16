"""Equal-batch pooling and all applicable previously published same-window references."""
import hashlib,json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent
DER=HERE.parent.parent
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def avg(xs):return math.fsum(xs)/len(xs)
def main():
 table=json.loads((HERE/'SCIENCE_TABLES.json').read_text());groups=table['groups'];contrasts=table['per_batch_contrasts'];pooled=[];members=[]
 for cfg in ['M2','M3-A','M3-OFF']:
  for window in ['primary','late']:
   for seq in ['KWW','WKW']:
    gs=[g for g in groups if (g['configuration'],g['window'],g['sequence'])==(cfg,window,seq)];assert len(gs)==2
    members.append({'configuration':cfg,'window':window,'sequence':seq,'stats':{q:{'mean_equal_batches':avg([g['stats'][q]['mean'] for g in gs]),'run_values':[v for g in gs for v in g['stats'][q]['values']],'batch_means':[g['stats'][q]['mean'] for g in gs]} for q in gs[0]['stats']}})
   for quantity in groups[0]['stats']:
    cs=[r for r in contrasts if (r['configuration'],r['window'],r['quantity'])==(cfg,window,quantity)];assert len(cs)==2
    states=[r['descriptive_state'] for r in cs]
    pooled.append({'configuration':cfg,'window':window,'quantity':quantity,'C_equal_two_batches':avg([r['C_WKW_minus_KWW'] for r in cs]),'per_batch_C':[r['C_WKW_minus_KWW'] for r in cs],'per_batch_state':states,'both_batch_state':states[0] if states[0]==states[1] else 'BATCH_STATES_DIFFER'})
 paths={'LOW_B34':DER/'LOW_B34_judge_20260928.json','G4_AOFF350':DER/'G4LOW_AOFF_READOUT_20261005_reread/tables/g4low_judge.json'};big={k:json.loads(p.read_text()) for k,p in paths.items()};comparisons=[]
 for cfg,model in [('M2','m2'),('M3-A','m3')]:
  for window,oldwindow in [('primary','main'),('late','late')]:
   for quantity in ['O','d']:
    seqs={seq:big['LOW_B34']['models'][model]['sequences'][seq]['per_run'] for seq in ['KWW','WKW']};vals={seq:[v['windows'][oldwindow][quantity] for v in rows.values()] for seq,rows in seqs.items()};assert all(len(v)==6 for v in vals.values());C=avg(vals['WKW'])-avg(vals['KWW']);sm=next(c for c in pooled if (c['configuration'],c['window'],c['quantity'])==(cfg,window,quantity))
    original=big['LOW_B34']['models'][model]['differences_fixed_order']['G4'][oldwindow]['cross_batch'][quantity]
    comparisons.append({'reference':'LOW_B34','configuration':cfg,'window':window,'quantity':quantity,'C_small':sm['C_equal_two_batches'],'C_large':C,'C_small_minus_large':sm['C_equal_two_batches']-C,'small_states':sm['per_batch_state'],'original_large_category':original,'large_member_values':vals,'small_member_means':{seq:next(m['stats'][quantity]['mean_equal_batches'] for m in members if (m['configuration'],m['window'],m['sequence'])==(cfg,window,seq)) for seq in vals},'large_member_means':{seq:avg(v) for seq,v in vals.items()},'comparison_scope':'environment_package_including_N_salt_actual_density_not_isolated_size_effect'})
 for cfg,arm in [('M3-A','A'),('M3-OFF','OFF')]:
  for q in ['O','d','A','U']:
   old=big['G4_AOFF350']['windows']['companion']['items'][q][arm];sm=next(c for c in pooled if (c['configuration'],c['window'],c['quantity'])==(cfg,'primary',q));comparisons.append({'reference':'G4_AOFF350','configuration':cfg,'window':'primary','large_window':'companion_0.5_to299.5ns','quantity':q,'C_small':sm['C_equal_two_batches'],'C_large':old['C'],'C_small_minus_large':sm['C_equal_two_batches']-old['C'],'small_states':sm['per_batch_state'],'original_large_category':old['separation'],'large_member_values':{'KWW':old['KWW_values'],'WKW':old['WKW_values']},'small_member_means':{seq:next(m['stats'][q]['mean_equal_batches'] for m in members if (m['configuration'],m['window'],m['sequence'])==(cfg,'primary',seq)) for seq in ['KWW','WKW']},'large_member_means':{seq:avg(old[seq+'_values']) for seq in ['KWW','WKW']},'large_batches':1,'small_batches':2,'no_independent_replication_claim_for_window_change':True})
 result={'status':'N32_EQUAL_BATCH_POOL_AND_PUBLISHED_SAME_WINDOW_COMPARISONS','source_science_tables_sha256':h(HERE/'SCIENCE_TABLES.json'),'reference_sources':{k:{'path':str(p),'sha256':h(p)} for k,p in paths.items()},'pooled_members':members,'pooled_contrasts':pooled,'bigbox_comparisons':comparisons,'M3_OFF_late_bigbox_reference':'ABSENT_NO_MATCHING300_FRAME_WINDOW','N48_or_AA_decision':None,'sampling_or_size_equivalence_claim':False}
 out=HERE/'POOLED_AND_BIGBOX.json'
 with out.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 lines=['# N32 equal weighting of two batches, juxtaposed with existing large boxes in the same window','', 'Two batches, each of three independent packings: equal weighting first within each batch, then across the two batches. The direction states of the two batches are kept separately. N32 M2 uses a uniform 147 mM target, while the existing M2 large boxes are about 140 mM; the continuous shift therefore includes condition-package differences and is not attributed to a pure N effect. Of the existing M3 A/OFF 350 ns, only the 0.5–299.5 ns companion window can be aligned with the primary window of this package; there is no OFF reference for the full late window of this package.','', '| Configuration | Window | ΔO | Δd nm | ΔU | ΔA | O state, two batches | d state, two batches |','|---|---|---:|---:|---:|---:|---|---|']
 for cfg in ['M2','M3-A','M3-OFF']:
  for w in ['primary','late']:
   qs={q:next(c for c in pooled if (c['configuration'],c['window'],c['quantity'])==(cfg,w,q)) for q in ['O','d','U','A']};vs=' | '.join(f"{qs[q]['C_equal_two_batches']:+.6f}" for q in ['O','d','U','A']);lines.append(f"| {cfg} | {w} | {vs} | {qs['O']['both_batch_state']} | {qs['d']['both_batch_state']} |")
 lines+=['','## Continuous comparison with large boxes in the same window','', '| Large-box source | Configuration | Window | Quantity | Large-box C | N32 C | N32−large box |','|---|---|---|---|---:|---:|---:|']
 for r in comparisons:lines.append(f"| {r['reference']} | {r['configuration']} | {r['window']} | {r['quantity']} | {r['C_large']:+.6f} | {r['C_small']:+.6f} | {r['C_small_minus_large']:+.6f} |")
 lines+=['','Per-member absolute values, original large-box categories, the three runs of each batch and source SHAs are in `POOLED_AND_BIGBOX.json`. Raw O is the primary readout; random E[J] is shown alongside in `RESULTS.md` and is not subtracted. This table sets no automatic AA entry, does not choose N48/64, and does not call direction retention size equivalence.']
 (HERE/'POOLED_AND_BIGBOX.md').write_text('\n'.join(lines)+'\n')
 print(json.dumps({'pooled_contrasts':len(pooled),'comparisons':len(comparisons),'sha256':h(out)}))
if __name__=='__main__':main()
