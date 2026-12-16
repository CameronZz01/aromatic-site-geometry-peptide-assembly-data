#!/usr/bin/env python3
"""Fresh saved-integer replay, source/GO pins, and independently rebuilt 60 table cells."""
from pathlib import Path
import datetime
import gzip
import hashlib
import json
import subprocess

HERE=Path(__file__).resolve().parent

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def pin(path):
    p=Path(path);return {'path':str(p),'sha256':sha(p),'size':p.stat().st_size}

def main():
    out=HERE/'local_results';receipt=json.loads((out/'LOCAL_RECEIPT.json').read_bytes())
    for key in ('results','source_capture','tables'):
        expected=receipt[key];assert pin(expected['path'])==expected,key
    payload=json.loads(gzip.decompress((out/'SOURCE_CAPTURE.json.gz').read_bytes()))
    for name,content in payload['files'].items():assert(out/name).read_text()==content,name
    assert(HERE/'ROOT_READ_GO.json').read_text()==(out/'native_ROOT_READ_GO.json').read_text()
    script=r'''
from pathlib import Path
import datetime,hashlib,json,sys
root=Path('<node>/g1_H6_R_read_20261018');sys.path.insert(0,str(root))
import read_h6_r as h
package=json.loads((root/'RUN_PACKAGE.json').read_bytes());ff,k,r,independent,baseline=h.load(package)
candidate=json.loads((root/'SOURCE_CANDIDATE_H6.json').read_bytes());go=json.loads((root/'ROOT_READ_GO.json').read_bytes())
rawplan=Path(package['native_source_plan']).read_bytes();plan=json.loads(rawplan)
plan['_actual_sha256']=hashlib.sha256(rawplan).hexdigest();ff.validate_plan(plan)
expected={'schema':'G1-H6-R-read-go-v1','authorized_by':'Codex (/root)','run_ids':package['run_ids'],
          'package_sha256':h.identity(root/'RUN_PACKAGE.json')['sha256'],'reader_sha256':h.identity(root/'read_h6_r.py')['sha256'],
          'read_before_sha256':h.identity(root/'READ_BEFORE_H6_R_DRAFT.md')['sha256'],
          'source_candidate_sha256':h.identity(root/'SOURCE_CANDIDATE_H6.json')['sha256'],'threads_per_process':1,'parallel':1,'new_MD':False}
assert all(go.get(key)==value for key,value in expected.items())and not(root/'ROOT_READ_GO.json').stat().st_mode&0o222
rows=[];saved=json.loads((root/'output/RESULTS6.json').read_bytes())
assert len(saved)==6 and [v['run']for v in saved]==package['run_ids']
for result in saved:
 rid=result['run'];old=baseline[rid]
 assert result['source_identity']==old['source_identity']and result['old_basic_and_site_counts_exact']is True
 assert result['old_frame_result_digest']==old['frame_result_digest']and set(result['basic_regression_fields'])==set(old)-{'wall_seconds','worker_pid','worker_threads'}
 for name in ('pass_record','PEP_0.itp','md.tpr','md.gro'):ff.read_pin(result['source_identity'][name])
 row=h.audit_keys(result,independent,k.np);row.update(partner_archive=result['retention_partner_keys'],native_source=result['source_identity'],old_basic_frame_digest=old['frame_result_digest'])
 assert result==json.loads((root/'output'/(rid+'.json')).read_bytes())
 rows.append(row)
final={'status':'FRESH_SIX_NATIVE_SOURCE_GO_AND_INTEGER_R_REPLAY_PASS','UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),
       'n_runs':6,'rows':rows,'GO':h.identity(root/'ROOT_READ_GO.json'),'results':h.identity(root/'output/RESULTS6.json'),
       'target_XTC_or_GRO_coordinate_decode':False,'old_basic_regression':'pinned producer required exact old basic/count frames, windows, blocks, digest and QC before writing each admitted R record; not independently re-decoded here'}
print(json.dumps(final,sort_keys=True))
'''
    p=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=15','Gromacs-bj2','<node>/envs/wp2-analysis-20260919-v1/bin/python -B -'],input=script,capture_output=True,text=True,timeout=300)
    assert p.returncode==0,p.stderr
    native=json.loads(p.stdout);assert native['n_runs']==6
    assert native['results']['sha256']==sha(out/'RESULTS6.json')
    (out/'FRESH_NATIVE_INTEGER_REPLAY_20261019.json').write_text(json.dumps(native,sort_keys=True,indent=2)+'\n')
    # Rebuild from individual records, without using collector.tables or stored table arithmetic.
    allrows={}
    for seq in ('KFF','FKF','FFK'):
        for i in (1,2,3):
            for arm in ('A','OFF'):
                rid=f'{seq}_saz{i}_{arm}';allrows[rid]=json.loads((HERE.parent/'G1_HIGH_AOFF_R_READ_20261018/local_results'/(rid+'.json')).read_bytes())
    for v in json.loads((out/'RESULTS6.json').read_bytes()):allrows[v['run']]=v
    table=json.loads((out/'TABLES_THREE_ARMS.json').read_bytes());cells=[]
    def sm(v):return {'three_values':v,'mean':sum(v)/len(v)if all(x is not None for x in v)else None}
    def difference(a,b):return [x-y if x is not None and y is not None else None for x,y in zip(a,b)]
    for window in ('primary','companion'):
        for lag in ('1','3','10','30','100'):
            for metric in ('R','C_grid','R_shared'):
                def values(s,a):return [allrows[f'{s}_saz{i}_{a}']['partner_retention'][window]['lags'][lag][metric]['main_start_equal_mean']for i in (1,2,3)]
                ref=values('FKF','A')
                for seq in ('KFF','FFK'):
                    v={arm:values(seq,arm)for arm in ('A','H','OFF')}
                    expected={'members':{arm:sm(data)for arm,data in v.items()},'member_H_minus_A':sm(difference(v['H'],v['A'])),
                              'member_OFF_minus_A':sm(difference(v['OFF'],v['A'])),'member_OFF_minus_H':sm(difference(v['OFF'],v['H'])),
                              'fixed_FKF_A_minus_member':{arm:sm(difference(ref,data))for arm,data in v.items()},
                              'original_same_arm_OFF_FKF_minus_member':sm(difference(values('FKF','OFF'),v['OFF']))}
                    assert expected==table['windows'][window][lag][metric][seq],(window,lag,metric,seq)
                    cells.append([window,lag,metric,seq])
    assert len(cells)==60
    result={'status':'H6_SIX_SOURCE_GO_FRESH_INTEGER_REPLAY_LOCAL_HASH_AND_60_TABLE_CELLS_PASS_PENDING_ROOT_ACCEPTANCE',
            'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'n_runs':6,'table_cells':60,'all_cells_exact':True,
            'primary_fixed_permutation_reference':'FKF-A','qualified_graph_or_BS_added':False,'new_MD':False,
            'results':pin(out/'RESULTS6.json'),'tables':pin(out/'TABLES_THREE_ARMS.json'),'source_capture':pin(out/'SOURCE_CAPTURE.json.gz'),
            'fresh_native_replay':pin(out/'FRESH_NATIVE_INTEGER_REPLAY_20261019.json'),'auditor':pin(__file__),
            'ROOT_scientific_total_acceptance':False}
    (out/'INDEPENDENT_FINAL_ACCEPTANCE_CANDIDATE_20261019.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(json.dumps(result,sort_keys=True))

if __name__=='__main__':main()
