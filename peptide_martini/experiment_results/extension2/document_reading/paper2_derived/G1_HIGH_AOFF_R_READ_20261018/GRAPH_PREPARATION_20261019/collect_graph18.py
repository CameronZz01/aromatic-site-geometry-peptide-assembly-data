#!/usr/bin/env python3
"""Fixed graph18 successor: five-minute metadata polling, small-result capture."""
import argparse
import base64
import datetime
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import time

HERE=Path(__file__).resolve().parent
REMOTE='<node>/g1_high_aoff_graph18_20261019/output'
PYTHON='<node>/envs/wp2-analysis-20260919-v1/bin/python'
HOST='Gromacs-bj1'
SEQUENCES=('KFF','FKF','FFK')
ORDER=tuple(f'{s}_saz{i}_{a}'for i in (1,2,3)for s in SEQUENCES for a in ('A','OFF'))
METRICS=('association_degree','LCC_fraction','P_frame_fraction','E_A','E_G','intersection_I',
         'I_over_E_A','I_over_E_G')


def need(ok,message):
    if not ok:raise ValueError(message)


def sha(raw):return hashlib.sha256(raw).hexdigest()


def atomic(path,value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n');tmp.replace(path)


def remote(code,timeout=45):
    result=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=15',HOST,
                           PYTHON+' -c '+shlex.quote(code)],capture_output=True,timeout=timeout)
    if result.returncode==255:raise ConnectionError('metadata_or_capture_ssh:'+result.stderr.decode(errors='replace')[-1000:])
    if result.returncode:raise ValueError('remote_metadata_or_capture_failed:'+result.stderr.decode(errors='replace')[-1000:])
    return result.stdout


def poll():
    code=f"""from pathlib import Path
import json
p=Path({REMOTE!r})
final=json.loads((p/'FINAL.json').read_bytes())if(p/'FINAL.json').is_file()else None
partial=json.loads((p/'PARTIAL_FAILURE.json').read_bytes())if(p/'PARTIAL_FAILURE.json').is_file()else None
accept=json.loads((p/'INDEPENDENT_ACCEPTANCE.json').read_bytes())if(p/'INDEPENDENT_ACCEPTANCE.json').is_file()else None
print(json.dumps({{'complete_runs':len(list(p.glob('*_saz*.json'))),'FINAL':final,'acceptance_status':accept.get('status')if accept else None,'partial_failure':partial}}))
"""
    return json.loads(remote(code))


def capture():
    code=f"""from pathlib import Path
import base64,gzip,hashlib,json,sys
p=Path({REMOTE!r});accepted=json.loads((p/'INDEPENDENT_ACCEPTANCE.json').read_bytes())
assert accepted['status']=='G1_GRAPH18_INTEGER_REPLAY_PASS_PENDING_ROOT'and accepted['runs']==18
names=['FINAL.json','INDEPENDENT_ACCEPTANCE.json','readout.jsonl','RUN_CONTEXT.json']+[r['run']+'.json'for r in accepted['checks']]
assert len(names)==22 and len(set(names))==22
files={{}};total=0
for name in names:
 assert '/'not in name and name.endswith(('.json','.jsonl'))
 raw=(p/name).read_bytes();total+=len(raw);assert len(raw)<16*1024**2 and total<128*1024**2
 files[name]={{'size':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'base64':base64.b64encode(raw).decode()}}
payload={{'schema':'G1-graph18-small-results-capture-v1','source_root':str(p),'files':files}}
sys.stdout.buffer.write(gzip.compress(json.dumps(payload,sort_keys=True,allow_nan=False).encode(),mtime=0))
"""
    return remote(code,180)


def verify_capture(blob):
    payload=json.loads(gzip.decompress(blob))
    need(payload['schema']=='G1-graph18-small-results-capture-v1'and payload['source_root']==REMOTE,'capture_scope')
    expected={'FINAL.json','INDEPENDENT_ACCEPTANCE.json','readout.jsonl','RUN_CONTEXT.json'}|{r+'.json'for r in ORDER}
    need(set(payload['files'])==expected,'only_exact18_small_JSON_files_no_NPZ_XTC')
    files={}
    for name,pin in payload['files'].items():
        raw=base64.b64decode(pin['base64'],validate=True)
        need(len(raw)==pin['size']and sha(raw)==pin['sha256'],'capture_SHA_or_size:'+name);files[name]=raw
    def bound(pin,name):
        need(pin['path']==REMOTE+'/'+name and pin['size']==len(files[name])and pin['sha256']==sha(files[name]),'native_cross_pin:'+name)
    accepted=json.loads(files['INDEPENDENT_ACCEPTANCE.json']);final=json.loads(files['FINAL.json'])
    need(accepted['status']=='G1_GRAPH18_INTEGER_REPLAY_PASS_PENDING_ROOT'and accepted['runs']==18,'remote_integer_audit_not_PASS18')
    need(final['status']=='G1_GRAPH18_COMPLETE_PENDING_ROOT_ADMISSION'and final['runs']==18
         and final['N']==1200 and final['H6_included']is False and final['new_MD']is False,'remote_FINAL_scope')
    bound(accepted['readout'],'readout.jsonl');bound(final['readout'],'readout.jsonl');bound(final['acceptance'],'INDEPENDENT_ACCEPTANCE.json')
    checks={r['run']:r for r in accepted['checks']};need(set(checks)==set(ORDER)and len(accepted['checks'])==18,'remote_audit_run_scope')
    context=json.loads(files['RUN_CONTEXT.json'])
    need(context['run_ids']==list(ORDER),'native_run_context_scope')
    local_go=(HERE/'ROOT_READ_GO.json').read_bytes()
    need(context['GO']['sha256']==sha(local_go)and context['GO']['size']==len(local_go)
         and context['source_plan']['sha256']==json.loads(local_go)['source_plan_sha256'],
         'native_context_matches_this_ROOT_GO_and_source')
    records={r:json.loads(files[r+'.json'])for r in ORDER}
    baseline=json.loads((HERE/'base/BASELINE18.json').read_bytes())
    for rid,row in records.items():
        check=checks[rid];bound(check['output'],rid+'.json');old=baseline[rid]
        need(check['status']=='INTEGER_EDGES_P_LCC_COUNTS_AND_AGGREGATES_PASS'and check['frames']==350
             and check['N']==1200 and check['new_trajectory_decode']is False
             and check['integer_edges']==row['integer_edges'],'remote_integer_check:'+rid)
        need(row['run']==rid and row['N']==1200 and row['H6_included']is False
             and row['status']=='G1_GRAPH18_COMPLETE_PENDING_INDEPENDENT_ADMISSION'
             and row['source_identity']==old['source_identity']and row['base_layers']==old['layers']
             and row['frame_identity_digest']==old['frame_identity_digest']
             and row['frame_result_digest']==old['frame_result_digest']
             and row['final_xtc_vs_GRO_qc']==old['final_xtc_vs_GRO_qc'],'original18_source_basic_BS_and_QC:'+rid)
    stream=[json.loads(line)['result']for line in files['readout.jsonl'].splitlines()]
    need([r['run']for r in stream]==list(ORDER)and all(r==records[r['run']]for r in stream),'readout_native_records_exact')
    return files,records


def metrics(record,window):
    unit=record['graph_layers'][window];g=unit['association_graph'];x=unit['crosslayer']
    need(g['n']==300 and x['n_frames']==300,'window300_frames')
    return {'association_degree':x['association_partner_degree_2EG_over_N_frame_mean'],
            'LCC_fraction':g['lcc_mean'],'P_frame_fraction':g['P_frames']/g['n'],
            'E_A':x['E_A_frame_mean'],'E_G':x['E_G_frame_mean'],'intersection_I':x['I_frame_mean'],
            'I_over_E_A':x['I_over_E_A']['main_frame_equal_mean'],
            'I_over_E_G':x['I_over_E_G']['main_frame_equal_mean']}


def summary(values):
    valid=[v for v in values if v is not None]
    return {'three_values':values,'valid_starts':len(valid),'all_three_available':len(valid)==3,
            'mean':sum(valid)/3 if len(valid)==3 else None,
            'mean_of_valid_values':sum(valid)/len(valid)if valid else None,
            'min':min(valid)if valid else None,'max':max(valid)if valid else None}


def subtract(xs,ys):return [x-y if x is not None and y is not None else None for x,y in zip(xs,ys)]


def build_tables(records):
    need(set(records)==set(ORDER),'table_exact18_scope')
    out={'schema':'G1-N1200-graph18-descriptive-tables-v1','N':1200,'run_ids':list(ORDER),
         'ROOT_admitted':False,'merged_with_other_modules':False,'R_exit_changed':False,'windows':{}}
    for window in ('primary','companion'):
        rows={rid:metrics(records[rid],window)for rid in ORDER};target={}
        for metric in METRICS:
            values={(s,a):[rows[f'{s}_saz{i}_{a}'][metric]for i in (1,2,3)]for s in SEQUENCES for a in ('A','OFF')}
            members={f'{s}_{a}':summary(v)for(s,a),v in values.items()}
            effects={s:summary(subtract(values[s,'OFF'],values[s,'A']))for s in SEQUENCES}
            contrasts={}
            for s in ('KFF','FFK'):
                c={a:subtract(values['FKF',a],values[s,a])for a in ('A','OFF')}
                contrasts[f'FKF_minus_{s}']={a:summary(v)for a,v in c.items()}
                contrasts[f'FKF_minus_{s}']['OFF_minus_A_contrast']=summary(subtract(c['OFF'],c['A']))
            target[metric]={'members':members,'OFF_minus_A_member':effects,'same_arm_permutation_contrasts':contrasts}
        out['windows'][window]={'per_run':rows,'metrics':target}
    return out


def render(tables,capture_sha):
    fmt=lambda x:'missing'if x is None else f'{x:.6f}'
    triple=lambda q:' / '.join(fmt(v)for v in q['three_values'])
    lines=['# G1 high-concentration A/OFF18 qualified association-layer supplementary read results','',
           '**Status: remote 18/18 and independent integer-edge audit complete; small results SHA-checked and collected, awaiting ROOT scientific admission, not yet merged into unified tables.**','',
           'Original KFF/FKF/FFK, N1200, A/OFF at three common starts; the 350 ns horizon and the frozen two windows/blocks are unchanged. Original O/d/A/U, B+S, frame digests and final-frame QC regressed value by value. The original R18 exit is unchanged; this page does not re-judge identity retention.',
           '', 'Association edges follow the original all-bead 0.600 nm, bead-disjoint matching≥2 and corrected-shift rules. Reported here are conditional readouts within the frozen support domain; largest-component saturation or periodic connection is not a material property.',
           '', 'The three values below are common starts 1/2/3 in order. OFF−A is a conditional response by common-start number; reused seeds are not treated as a precision improvement; the range of the three values is not a confidence interval, and separation of ranges is not significance. FKF−KFF and FKF−FFK share FKF and are not two independent families. The companion window overlaps the primary window and does not count as an independent replicate.',
           '', 'Association degree is 2|E_G|/N; LCC is the largest association component/N; P is the fraction of frames with periodic connection. I is the edge intersection of E_A and E_G, not the site-sharing count I_site; I/E_A and I/E_G are aggregated with equal per-frame weights following the frozen rule, not replaced by a ratio of ratios.','']
    for window,label in (('primary','Primary window 50.5–349.5 ns'),('companion','Companion window 0.5–299.5 ns')):
        lines+=['## '+label,'','|Readout|Member|A three values|OFF three values|OFF−A three values|','|---|---|---|---|---|']
        target=tables['windows'][window]['metrics']
        for metric in METRICS:
            q=target[metric]
            for seq in SEQUENCES:
                lines.append(f"|{metric}|{seq}|{triple(q['members'][seq+'_A'])}|{triple(q['members'][seq+'_OFF'])}|{triple(q['OFF_minus_A_member'][seq])}|")
        lines+=['','|Readout|Same-arm permutation contrast|A three values|OFF three values|Contrast OFF−A three values|','|---|---|---|---|---|']
        for metric in METRICS:
            for name,q in target[metric]['same_arm_permutation_contrasts'].items():
                lines.append(f"|{metric}|{name}|{triple(q['A'])}|{triple(q['OFF'])}|{triple(q['OFF_minus_A_contrast'])}|")
        lines+=['']
    lines+=['Per-run raw values, three-value descriptive means/ranges and missing status for each window are in [TABLES.json](local_results/TABLES.json). The original per-frame values, blocks and receipts are in [readout.jsonl](local_results/readout.jsonl) and the [remote independent integer audit](local_results/INDEPENDENT_ACCEPTANCE.json).',
            '', 'No NPZ or XTC was transferred to this machine and no coordinates were re-read; local verification is value-by-value/byte binding of native receipts and JSON, and does not claim an independent rebuild of the contact graphs on this machine. The original arrays remain on bj1 for later re-checking.',
            '', f'Compressed capture SHA256: `{capture_sha}`.','']
    return '\n'.join(lines)


def install(blob):
    files,records=verify_capture(blob);tables=build_tables(records)
    if shutil.disk_usage(HERE).free < len(blob)+sum(map(len,files.values()))+4*1024**3:
        raise OSError('WAIT_LOCAL_DISK_small_results_plus_4GiB')
    target=HERE/'local_results';target.mkdir(exist_ok=True)
    for name,raw in {'SOURCE_CAPTURE.json.gz':blob,**files}.items():
        path=target/name
        if path.exists():need(path.read_bytes()==raw,'existing_capture_drift:'+name)
        else:path.write_bytes(raw)
    atomic(target/'TABLES.json',tables)
    report=HERE/'G1_HIGH_AOFF_GRAPH_RESULTS.md';text=render(tables,sha(blob))
    if report.exists():need(report.read_text()==text,'existing_science_note_drift')
    else:report.write_text(text)
    value={'status':'G1_GRAPH18_SMALL_RESULTS_BOUND_PENDING_ROOT_NOT_MERGED','runs':18,
           'capture_sha256':sha(blob),'bytes':len(blob),'ROOT_admitted':False,'R_exit_changed':False,
           'remote_integer_audit_verified':True,'local_NPZ_or_trajectory_read':False}
    atomic(target/'LOCAL_CAPTURE_ACCEPTANCE.json',value);return value


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--run',action='store_true');parser.add_argument('--from-capture');a=parser.parse_args()
    if a.from_capture:print(json.dumps(install(Path(a.from_capture).read_bytes()),sort_keys=True));return
    while True:
        try:
            state=poll();state['status']='WAIT_FIXED_GRAPH18'
            if state['FINAL']and state['acceptance_status']=='G1_GRAPH18_INTEGER_REPLAY_PASS_PENDING_ROOT':state.update(install(capture()))
            elif state['partial_failure']:state['status']='STOP_REMOTE_GRAPH18_PARTIAL_FAILURE_RETAINED'
        except ValueError as error:
            state={'status':'STOP_CAPTURE_OR_SOURCE_VALIDATION_FAILED','error':type(error).__name__+':'+str(error)}
        except (ConnectionError,subprocess.TimeoutExpired,OSError)as error:
            state={'status':'WAIT_RETRY_METADATA_OR_CAPTURE','error':type(error).__name__+':'+str(error)}
        except Exception as error:
            state={'status':'STOP_CAPTURE_OR_SOURCE_VALIDATION_FAILED','error':type(error).__name__+':'+str(error)}
        state['utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
        atomic(HERE/'GRAPH_LOCAL_PROGRESS.json',state);print(json.dumps(state,sort_keys=True),flush=True)
        if state['status']in ('G1_GRAPH18_SMALL_RESULTS_BOUND_PENDING_ROOT_NOT_MERGED','STOP_REMOTE_GRAPH18_PARTIAL_FAILURE_RETAINED','STOP_CAPTURE_OR_SOURCE_VALIDATION_FAILED')or not a.run:return
        time.sleep(300)


if __name__=='__main__':main()
