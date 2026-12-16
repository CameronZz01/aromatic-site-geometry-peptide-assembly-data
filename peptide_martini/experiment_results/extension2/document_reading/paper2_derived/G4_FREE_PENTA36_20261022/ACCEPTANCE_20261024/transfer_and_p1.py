from pathlib import Path
import ast,datetime,hashlib,json
HERE=Path(__file__).resolve().parent;PKG=HERE.parent;DER=PKG.parent;PROJ=DER.parents[4]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_bytes())
def save(n,v):
 with(HERE/n).open('x')as f:json.dump(v,f,indent=2,ensure_ascii=False);f.write('\n')
assembly=DER/'M21_SCIENCE_CLOSE18_20261018/TABLES_COMPLETE_MODULES/penta_high96_judge.json'
root_accept=DER/'M21_SCIENCE_CLOSE18_20261018/ROOT_GLOBAL552_ACCEPTANCE.json'
assert sha(root_accept)=='b694a84b912ae367695c6c98168a17f5a7b5b9771a054a6bf092007be2959d08'
source=DER.parent/'second_paper_penta8h_readout_payload_20261004_final.py'
pins=next(ast.literal_eval(n.value)for n in ast.parse(source.read_text()).body if isinstance(n,ast.Assign)and any(isinstance(t,ast.Name)and t.id=='E_ITP_SHA'for t in n.targets))
plan=load(PKG/'inputs/INPUT_PLAN36.json');topology={}
for r in plan['runs']:
 assert r['inputs']['mother_itp']['sha256']==pins[(r['sequence'],r['model'])]
 expected=4 if r['model']=='M2' else 5
 assert all(len(x['ordered_ids'])==expected for x in r['native_template']['aromatic_sites'])
 topology[r['sequence']+'__'+r['model']]=r['inputs']['mother_itp']['sha256']
free=load(PKG/'COLLECTED/remote/SCIENCE/CONTRASTS.json');rows=[]
for c in load(assembly)['cells']:
 if c['focal']!='SWKWS'or c['quantity']!='d':continue
 key=c['model']+'__SWKWS-minus-'+c['reference'];f=free['comparisons'][key]['mean_contrasts']['d']
 for condition in ['low','high']:
  value=c['low']['pooled'] if condition=='low' else c['pooled_companion']['C']
  label=c['low']['recorded_cross_batch'] if condition=='low' else c['cross_batch']
  row={'model':c['model'],'reference':c['reference'],'assembly_condition_package':condition,'assembly_window':c['window'],
   'C_free_nm':f['difference_of_equal_run_means'],'C_free_cross_start_range_nm':f['all_cross_run_difference_range'],
   'C_assembly_nm':value,'T_assembly_minus_free_nm':value-f['difference_of_equal_run_means'],
   'original_assembly_category':label,'original_assembly_context':c['low'] if condition=='low' else {'comparison_unit':c['comparison_unit_high'],'condition_package':c['condition_package']},
   'source_cell_key':{k:c[k]for k in ['model','reference','quantity','window','family']}}
  rows.append(row)
assert len(rows)==16
rows.sort(key=lambda r:(r['model'],r['reference'],r['assembly_condition_package'],r['assembly_window']))
save('FREE_ASSEMBLY_TRANSFER.json',{'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'source_assembly':str(assembly),'source_assembly_sha256':sha(assembly),
 'source_free_sha256':sha(PKG/'COLLECTED/remote/SCIENCE/CONTRASTS.json'),'source_assembly_payload_sha256':sha(source),'same_mother_ITP_sha256':topology,
 'projection_definition':'same-model equal-weight centre of all aromatic side-chain sites; M2 TRP SC1-SC4, M3 SC1-SC5 including zero-mass SC3; molecular MIC distance',
 'implementation_boundary':'free reader reconstructs native virtual sites; assembly reader uses original native coordinates. Definition/topology aligned; no new same-frame cross-reader trajectory test performed.',
 'free_window_ns':[50,200],'assembly_windows_ns':{'main':[0.5,299.5],'late':[300.5,599.5]},
 'interpretation':'environment-package and observation-window transfer; not a pure concentration/neighbour/length causal effect',
 'free_sequence_units':6,'free_contrasts':4,'report_rows':16,'not_independent_16_predictions':True,'original_assembly_categories_unchanged':True,'rows':rows})
text=['# Transfer between the free-pentapeptide and the accepted assembly distance contrasts','',
 'C=SWKWS−reference; T=C_assembly−C_free, both in nm. Each free contrast is reused for the high/low condition packages and the main/late windows; the 16 rows are not 16 independent predictions. The original assembly categories are kept in full in the JSON.', '',
 '|model|reference|assembly condition|assembly window|C_free|C_assembly|T|original assembly category|','|---|---|---|---|---:|---:|---:|---|']
for r in rows:text.append(f"|{r['model']}|{r['reference']}|{r['assembly_condition_package']}|{r['assembly_window']}|{r['C_free_nm']:+.6f}|{r['C_assembly_nm']:+.6f}|{r['T_assembly_minus_free_nm']:+.6f}|{r['original_assembly_category']}|")
text+=['','Free window 50–200ns; assembly main window 0.5–299.5ns, late window 300.5–599.5ns (300 frames each). The free and assembly observation windows, salt/counterions and multi-partner environment differ at the same time; only the environment-package transfer is reported here, and T is not attributed to a pure neighbour or concentration effect.',
 'The low-concentration SWWKS reference comes from a cross-round comparison; the original two batches share the same six runs of the old SWKWS group and are not upgraded to two independent replications. The low-concentration M2 late-window SWWKS contrast was originally unresolved in both batches; its negative point estimate does not override this category.','']
(HERE/'FREE_ASSEMBLY_TRANSFER.md').write_text('\n'.join(text))
mapfile=PROJ/'data_use_and_planning/paper1_deposit_package_v1/_staging/tools_snapshot_20261021/phaseA__A1_map/run_file_map.json';manifest=load(mapfile);expected={k:r for k,r in manifest['records'].items()if r['node']=='bj1'}
grid=PROJ/'paper1_grid_frames_1ns_archive_20261023';records={}
for p in grid.rglob('*.receipt.json'):
 r=load(p)
 if r['node']!='bj1':continue
 k=r['item_id'];assert k in expected and k not in records and r['status']=='PASS'and not r['fails']and r['n_missing']==0 and r['n_verified']==r['n_expected']==600
 assert r['xtc_path_on_node']==expected[k]['paths']['xtc']
 assert r['public_path_key']==str(p.relative_to(grid)).removesuffix('.receipt.json')
 x=p.with_name(p.name.removesuffix('.receipt.json')+'.xtc');assert x.is_file()and x.stat().st_size==r['file_bytes']
 records[k]={'receipt':str(p),'sha256':sha(p),'utc_end':r['utc_end'],'payload_bytes':x.stat().st_size}
assert set(records)==set(expected)
prior={}
for rel,h in [('Paper1_representation_diagnostics/UNIFIED_1392_ACCEPTANCE.json','8adfd878547d6a121e611296777b36794c64fa9e8ec5a783209d0145b1956d20'),('P1_FINAL_RECOMPUTE_V9_20261018/ROOT_FINAL_SCIENTIFIC_REPLAY_ACCEPTANCE.json','e9f3b36647e98db8470540b1d1e8b1c0e1b4d996b2e88711008748a7c0e1a1ed')]:
 p=DER.parent/'paper1_batch_derived'/rel;assert sha(p)==h;prior[str(p)]=h
save('PAPER1_SCOPE_CHECK.json',{'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'prior_acceptance_sha256':prior,'grid_manifest_sha256':sha(mapfile),
 'expected':len(expected),'receipt_PASS':len(records),'grid_frames':len(records)*600,'latest_utc':max(x['utc_end']for x in records.values()),'receipts':records,
 'scope':'identity/receipt SHA/payload presence and size; not new coordinate decode or payload rehash','paused_unified_reread_untouched':True})
print(json.dumps({'transfer_rows':len(rows),'grid_receipts':len(records),'topologies':len(topology)}))
