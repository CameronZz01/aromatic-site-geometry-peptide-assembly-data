#!/usr/bin/env python3
"""Check existing long-table renderings and previously collated block anchors.
Consumes only the existing results and cited records; not a new estimator.
"""
import csv,json,hashlib
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
HERE=Path(__file__).resolve().parent
BASE=HERE.parent.parent
OLD=HERE.parent/'RESULTS_1B_20261112'
checks=Counter();worst=0.
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(name):
    with (OLD/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def match(value,text,key):
    global worst
    if value is None:assert text=='',(key,value,text)
    elif isinstance(value,bool):assert text==str(value),(key,value,text)
    elif isinstance(value,str):assert value==text,(key,value,text)
    else:
        e=abs(float(value)-float(text));assert e<=1e-12,(key,value,text);worst=max(worst,e)
    checks[key]+=1
def main():
    d=json.loads((OLD/'RESULTS.json').read_text());runs=d['runs']
    for row in read('RUNS.tsv'):
        e=next(r for r in d['expected_runs'] if r['run']==row['run'])
        for k in ['family','sequence','arm','state','fine_grid']:match(e[k],row[k],'run_identity')
        match(e['common_id'],row['start'],'run_identity')
    for row in read('ORG_BLOCKS.tsv'):
        r=runs[row['run']];o=r['organisation'];b=row['block']
        for col,v in [('lcc_qualified',o['lcc_block_mean'][b]),('lcc_aromatic',r['aromatic_graph']['lcc_block_mean'][b]),('second_largest',o['second_largest_block_mean'][b]),('P_frames',o['P_frames_block'][b])]:match(v,row[col],'organization_table')
        for label,val in zip(['1','2-9','10-59','60-299','ge300'],o['size_bin_fraction_block_mean'][b]):match(val,row['size_'+label],'organization_table')
    outcomes=['DIRECT_EDGE','SAME_COMPONENT','SEPARATE_CONTACT_KEPT','SEPARATE_CONTACT_LOST'];classes=['E1','DUAL','TWO_BY_TWO','E3','E4']
    for row in read('POOL.tsv'):
        c=runs[row['run']]['pool'][row['grid']][row['cell']]
        for key in ['start_frames','pool_records','pool_mean_per_frame','new_cross_component_edges','from_pool_share']:match(c[key],row[key],'pool_table')
        match(c['new_cross_component_edges_from_pool'],row['new_edges_from_pool'],'pool_table')
        for i,out in enumerate(outcomes):
            match(c['outcomes'][i],row['n_'+out],'pool_table');match(c['outcome_fractions'][i] if c['outcome_fractions'] else None,row['f_'+out],'pool_table')
        for i,cls in enumerate(classes):
            match(c['class_records'][i],row['records_'+cls],'pool_table');match(c['class_shares'][i] if c['class_shares'] else None,row['share_'+cls],'pool_table')
            for j,out in enumerate(outcomes):match(c['by_class'][i][j],row['n_'+cls+'_'+out],'pool_table')
    contrasts={(c['sequence'],c['arm']):c for c in d['contrasts']}
    for row in read('CONTRASTS.tsv'):
        c=contrasts[row['sequence'],row['arm']];v=c['deltas'][row['reading']]
        match(v['same_sign'],row['same_sign'],'contrast_table')
        for j in range(3):
            match(c['starts'][j],row['start_'+str(j+1)],'contrast_table')
            for col in ['arm','A','delta']:match(v[col][j],row[col+'_'+str(j+1)],'contrast_table')
    for row in read('LAYOUT_CHECK.tsv'):
        c=next(r for r in d['layout_consistency'] if r['run']==row['run'] and r['grid']==row['grid'])
        for k in ['state','pool_records','consistent_with_definition']:match(c[k],row[k],'layout_check_table')
        for cls in classes:match(c['records'][cls],row['records_'+cls],'layout_check_table')
    anchors=json.loads((BASE/'EVAL_COLLATION.json').read_text());anchor_rows={r['run']:r for r in anchors['rows']}
    source_checks={}
    for name,b in anchors['sources'].items():
        p=BASE.parent/b['path'];assert sha(p)==b['sha256'];source_checks[name]=b
    for rid,r in runs.items():
        s=anchor_rows[rid];o=r['organisation']
        for key,val in [('lcc',o['lcc_main_mean']),('P_frames',o['P_frames_main']),('lcc_first50',o['lcc_block_mean']['E0']),('P_companion',o['P_frames_companion'])]:match(val,str(s[key]),'collated_block_anchor')
        for i in range(6):
            match(o['P_frames_block']['B'+str(i+1)],str(s['P_blocks'][i]),'collated_block_anchor')
            match(o['lcc_block_mean']['B'+str(i+1)],str(s['lcc_blocks'][i]),'collated_block_anchor')
    report={'status':'PASS_TABLES_AND_COLLATION_BINDINGS','created_utc':datetime.now(timezone.utc).isoformat(),
            'verifier_sha256':sha(Path(__file__)),'results_sha256':sha(OLD/'RESULTS.json'),'collation_sha256':sha(BASE/'EVAL_COLLATION.json'),
            'collation_source_byte_bindings':source_checks,'checks':dict(checks),'maximum_difference':worst,
            'scope':'Existing TSV numerical values to independently checked JSON, plus 36-run block summaries to the post hoc collation and byte hashes of its six cited sources. Does not relabel that collation as a signed table or redo original coordinate extraction.'}
    (HERE/'TABLES_AND_ANCHORS.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(json.dumps(report,ensure_ascii=False))
if __name__=='__main__':main()
