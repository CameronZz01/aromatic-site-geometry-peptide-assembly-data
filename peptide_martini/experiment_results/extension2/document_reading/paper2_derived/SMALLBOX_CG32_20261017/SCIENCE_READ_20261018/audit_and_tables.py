"""Independent array-based recomputation; never reads production coordinates."""
import hashlib,json,math
from functools import lru_cache
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
DER=HERE.parent.parent
checks=[]
def verify(ok,name):
 if not bool(ok):raise ValueError(name)
 checks.append(name)
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,v):
 with p.open('x') as f:json.dump(v,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
@lru_cache(None)
def expected(a,b):
 if a+b==0:return float('nan')
 return math.fsum(math.comb(a,k)*math.comb(31-a,b-k)*k/(a+b-k) for k in range(max(0,a+b-31),min(a,b)+1))/math.comb(31,b)
def close(a,b,name):verify(np.allclose(a,b,rtol=0,atol=1e-12,equal_nan=True),name)
def separation(a,b):
 return 'POSITIVE_RANGE_SEPARATION' if min(a)>max(b) else 'NEGATIVE_RANGE_SEPARATION' if max(a)<min(b) else 'UNRESOLVED'
def avg(xs):return math.fsum(xs)/len(xs)
KEYS={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides','n1':'n1','n2':'n2','I_site':'I_site','random_E_Jaccard':'random_E_Jaccard','coverage':'O_coverage_fraction','concentration_mM':'concentration_frame_mM'}
def main():
 allruns=[];sources={};candidate=h(HERE/'BUNDLE/CANDIDATE.json')
 for node in ['xb1n','xb3n','bj2n']:
  source=json.loads((HERE/f'SOURCE_{node}.json').read_text());sources[node]=source
  out=HERE/'CAPTURE'/node/'READOUT';final=json.loads((out/'READ_FINAL.json').read_text());verify(final['n_runs']==12,node+':native12')
  manifest=json.loads((out.parent/'TRANSPORT_MANIFEST.json').read_text())
  for pin in manifest['files']:verify(h(out/pin['path'])==pin['sha256'],node+':transport:'+pin['path'])
  for source_row in source['rows']:
   rid=source_row['run_id'];p=out/rid;r=json.loads((p/'RESULT.json').read_text());arr=np.load(p/'PEPTIDE_FRAMES.npz');values=arr['values'];times=arr['time_ps'];fields=arr['fields'].tolist()
   verify(r['candidate_sha256']==candidate and r['source_row_sha256']==hashlib.sha256(json.dumps(source_row,sort_keys=True).encode()).hexdigest(),rid+':source_candidate')
   verify(r['NPZ_sha256']==h(p/'PEPTIDE_FRAMES.npz'),rid+':npz_sha')
   verify(values.shape==(600,32,11) and fields==['d','phi_a','phi_b','theta_BBB','n1','n2','I_site','U','A','O','random_E_Jaccard'],rid+':same_peptide_shape')
   verify(np.array_equal(times,np.arange(500,600000,1000)),rid+':exact_time_grid')
   verify(np.isfinite(values[:,:,:9]).all(),rid+':finite_geometry_counts')
   verify(np.array_equal(values[:,:,4:9],np.rint(values[:,:,4:9])),rid+':integer_counts')
   verify((values[:,:,7]==values[:,:,4]+values[:,:,5]-values[:,:,6]).all(),rid+':union_identity')
   verify((values[:,:,7]<=31).all() and (values[:,:,7]>=0).all() and (values[:,:,8]>=values[:,:,4]+values[:,:,5]).all(),rid+':partner_pool_contact_domains')
   covered=values[:,:,7]>0;over=np.full((600,32),np.nan);over[covered]=values[:,:,6][covered]/values[:,:,7][covered]
   close(values[:,:,9],over,rid+':same_peptide_O_identity')
   rand=np.asarray([[expected(int(v[4]),int(v[5])) for v in frame] for frame in values]);close(values[:,:,10],rand,rid+':independent_random_expectation')
   frames=r['frame_summaries'];recomputed={key:[] for key in KEYS}
   for i in range(600):
    v=values[i];cov=covered[i];row={'d':float(np.mean(v[:,0])),'A':float(np.mean(v[:,8])),'U':float(np.mean(v[:,7])),'n1':float(np.mean(v[:,4])),'n2':float(np.mean(v[:,5])),'I_site':float(np.mean(v[:,6])),'coverage':float(np.mean(cov)),'O':float(np.mean(v[cov,9])) if cov.any() else None,'random_E_Jaccard':float(np.mean(v[cov,10])) if cov.any() else None}
    for key in row:recomputed[key].append(row[key])
   for key in recomputed:
    if key=='concentration_mM':continue
    close([np.nan if x is None else x for x in recomputed[key]],[np.nan if f[KEYS[key]] is None else f[KEYS[key]] for f in frames],rid+':frame_mean:'+key)
   for window,sl in [('primary',slice(0,300)),('late',slice(300,600))]:
    original=r['windows'][window]
    for key,field in KEYS.items():
     sample=[f[field] for f in frames[sl] if f[field] is not None];reference=avg(sample) if sample else None
     verify((reference is None and original['run_mean'][field] is None) or abs(reference-original['run_mean'][field])<1e-12,rid+':window:'+window+':'+key)
     for b in range(6):
      sample=[f[field] for f in frames[sl][b*50:(b+1)*50] if f[field] is not None];reference=avg(sample) if sample else None
      verify((reference is None and original['blocks'][b][field] is None) or abs(reference-original['blocks'][b][field])<1e-12,rid+':block:'+window+':'+str(b)+':'+key)
    for key in ['d','phi_a','phi_b','theta_BBB']:
     hist=original['distributions'][key];got=np.histogram(values[sl,:,fields.index(key)].reshape(-1),bins=hist['edges'])[0];verify(np.array_equal(got,hist['counts']) and int(got.sum())==9600,rid+':hist:'+window+':'+key)
    for a,b in [('d','phi_a'),('d','phi_b'),('phi_a','phi_b')]:
     got=np.histogram2d(values[sl,:,fields.index(a)].reshape(-1),values[sl,:,fields.index(b)].reshape(-1),bins=[original['distributions'][a]['edges'],original['distributions'][b]['edges']])[0]
     verify(np.array_equal(got,original['distributions'][a+'__'+b]['counts']) and int(got.sum())==9600,rid+':joint:'+window+':'+a+b)
   allruns.append({'node':node,'run_id':rid,'configuration':r['configuration'],'sequence':r['sequence'],'batch':r['batch'],'replicate':r['replicate'],'windows':r['windows'],'RESULT_sha256':h(p/'RESULT.json')})
 verify(len(allruns)==len({r['run_id'] for r in allruns})==36,'exact36_unique_runs')
 for a in sources['xb3n']['rows']:
  b=next(x for x in sources['bj2n']['rows'] if x['run_id']==a['run_id'].replace('M3-A','M3-OFF'))
  aa=json.loads(a['build']['text']);bb=json.loads(b['build']['text']);verify(aa['common_system_sha256']==bb['common_system_sha256'] and aa['seeds']==bb['seeds'],a['run_id']+':A_OFF_common_origin')
 groups=[];contrasts=[];effects=[]
 for config in ['M2','M3-A','M3-OFF']:
  for batch in ['A','B']:
   for window in ['primary','late']:
    member={}
    for seq in ['KWW','WKW']:
     subset=sorted([r for r in allruns if (r['configuration'],r['sequence'],r['batch'])==(config,seq,batch)],key=lambda r:r['replicate']);verify(len(subset)==3,'three_independent_packings:'+config+seq+batch+window)
     stats={}
     for label,key in KEYS.items():
      xs=[r['windows'][window]['run_mean'][key] for r in subset];stats[label]={'values':xs,'mean':avg(xs),'min':min(xs),'max':max(xs)}
     row={'configuration':config,'batch':batch,'window':window,'sequence':seq,'run_ids':[r['run_id'] for r in subset],'stats':stats};groups.append(row);member[seq]=row
    for quantity in KEYS:
     a=member['WKW']['stats'][quantity];b=member['KWW']['stats'][quantity];contrasts.append({'configuration':config,'batch':batch,'window':window,'quantity':quantity,'C_WKW_minus_KWW':a['mean']-b['mean'],'WKW_values':a['values'],'KWW_values':b['values'],'descriptive_state':separation(a['values'],b['values'])})
 for seq in ['KWW','WKW']:
  for batch in ['A','B']:
   for window in ['primary','late']:
    A=next(g for g in groups if (g['configuration'],g['sequence'],g['batch'],g['window'])==('M3-A',seq,batch,window));OFF=next(g for g in groups if (g['configuration'],g['sequence'],g['batch'],g['window'])==('M3-OFF',seq,batch,window))
    for quantity in KEYS:
     a=A['stats'][quantity];b=OFF['stats'][quantity];effects.append({'sequence':seq,'batch':batch,'window':window,'quantity':quantity,'OFF_minus_A':b['mean']-a['mean'],'common_start_differences':[y-x for x,y in zip(a['values'],b['values'])],'A_values':a['values'],'OFF_values':b['values'],'descriptive_state_OFF_vs_A':separation(b['values'],a['values'])})
 table={'status':'N32_COMPLETE36_INDEPENDENT_ARRAY_AUDIT_PASSED_NOT_SAMPLING_OR_SIZE_EQUIVALENCE','n_runs':36,'run_windows':72,'peptide_frames':691200,'groups':groups,'per_batch_contrasts':contrasts,'within_member_A_OFF_effects':effects,'candidate_sha256':candidate,'ROOT_READ_GO_sha256':h(HERE/'ROOT_READ_GO.json'),'checks':len(checks),'sampling_PASS':False,'AA_production_authorized':False,'readout_support':'local_geometry_and_site_counts_only_no_graph_R'}
 write(HERE/'INDEPENDENT_AUDIT.json',{'status':'ALL_CHECKS_PASSED','checks':len(checks),'check_names':checks,'runs':36,'windows':72,'array_recompute_absolute_tolerance':1e-12,'producer_functions_imported_for_audit':False})
 write(HERE/'SCIENCE_TABLES.json',table)
 lines=['# G4 N32: scientific readout and independent acceptance of 36 runs of 600 ns','',f'36/36 reads completed; {len(checks)} independent array re-check items passed. Two windows per run, 300 frames per window; 691,200 same-peptide frames in total. Range separation is descriptive only, not a confidence interval.','',f'Candidate SHA `{candidate}`; ROOT READ GO `{h(HERE/"ROOT_READ_GO.json")}`. The original 552, monomer AA and original 96 denominators are unchanged.','', '## Permutation contrast (WKW−KWW)','', '| Configuration | Batch | Window | ΔO (range state) | Δd nm (range state) | ΔU | ΔA |','|---|---|---|---:|---:|---:|---:|']
 for config in ['M2','M3-A','M3-OFF']:
  for batch in ['A','B']:
   for window in ['primary','late']:
    cell={q:next(r for r in contrasts if (r['configuration'],r['batch'],r['window'],r['quantity'])==(config,batch,window,q)) for q in ['O','d','U','A']}
    lines.append(f"| {config} | {batch} | {window} | {cell['O']['C_WKW_minus_KWW']:+.6f} ({cell['O']['descriptive_state']}) | {cell['d']['C_WKW_minus_KWW']:+.6f} ({cell['d']['descriptive_state']}) | {cell['U']['C_WKW_minus_KWW']:+.6f} | {cell['A']['C_WKW_minus_KWW']:+.6f} |")
 lines+=['','## Per member and finite partner pool','', '| Configuration | Sequence | Batch | Window | O | Random E[J] | d nm | n1 | n2 | I_site | U | A | Actual mM |','|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
 for g in groups:
  st=g['stats'];values=' | '.join(f"{st[k]['mean']:.6f}" for k in ['O','random_E_Jaccard','d','n1','n2','I_site','U','A','concentration_mM']);lines.append(f"| {g['configuration']} | {g['sequence']} | {g['batch']} | {g['window']} | {values} |")
 lines+=['','Per-run values, coverage, six blocks per window and seven empirical distributions are in `CAPTURE/<node>/READOUT/<run>/RESULT.json`; the raw same-peptide fields are in `PEPTIDE_FRAMES.npz` in the same directory. `SCIENCE_TABLES.json` keeps the per-batch ranges, per-start A/OFF responses and denominators. Random E[J] is not subtracted from O.','', 'This readout does not produce small-N association/R qualification, size equivalence, AA–CG compatibility or AA launch authorization. Same-window comparisons with the large boxes are listed side by side in a separate table; the original 350 ns OFF has no late-window comparison.']
 (HERE/'RESULTS.md').write_text('\n'.join(lines)+'\n')
 print(json.dumps({'runs':36,'checks':len(checks),'tables_sha256':h(HERE/'SCIENCE_TABLES.json'),'audit_sha256':h(HERE/'INDEPENDENT_AUDIT.json'),'results':str(HERE/'RESULTS.md')}))
if __name__=='__main__':main()
