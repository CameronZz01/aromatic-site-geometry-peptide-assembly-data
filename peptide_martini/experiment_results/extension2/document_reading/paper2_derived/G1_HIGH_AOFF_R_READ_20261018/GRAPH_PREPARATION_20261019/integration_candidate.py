#!/usr/bin/env python3
"""Saved-JSON-only G1 layer integration candidate; never grants ROOT admission."""
import hashlib
import json
from pathlib import Path
import collect_graph18 as C

HERE=Path(__file__).resolve().parent
R18=HERE.parent
DER=R18.parent
H6=DER/'G1_FF6_R_READ_PREP_20261018'
FF=DER/'SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/FF6/SCIENCE_CLOSE_20261017'
LAGS=('1','3','10','30','100')
STATIC={'O':'O_mean_covered_peptides','d_nm':'distance_mean_nm',
        'A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides'}
GRAPH=('association_degree','LCC_fraction','P_frame_fraction','E_A','E_G','intersection_I','I_over_E_A','I_over_E_G')
METRICS=tuple(STATIC)+GRAPH+tuple('R_tau'+lag for lag in LAGS)
need=C.need


def load(path):return json.loads(Path(path).read_bytes())


def pin(path):
    path=Path(path);raw=path.read_bytes()
    return {'path':str(path),'size':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}


def require_pin(path,sha):
    observed=pin(path);need(observed['sha256']==sha,'input_SHA:'+str(path));return observed


def stream(path):
    rows=[json.loads(line)['result']for line in Path(path).read_bytes().splitlines()if json.loads(line).get('result')]
    need(len({r['run']for r in rows})==len(rows),'stream_duplicate_runs')
    return {r['run']:r for r in rows}


def verify_inputs():
    files,graph=C.verify_capture((HERE/'local_results/SOURCE_CAPTURE.json.gz').read_bytes())
    for name,raw in files.items():need((HERE/'local_results'/name).read_bytes()==raw,'native_graph_capture_bytes:'+name)
    need(C.build_tables(graph)==load(HERE/'local_results/TABLES.json'),'stored_graph_tables_exact')
    go=load(HERE/'ROOT_READ_GO.json');context=load(HERE/'local_results/RUN_CONTEXT.json')
    sources=[]
    for name,key in (('g1_graph_read.py','reader_sha256'),('g1_graph_audit.py','auditor_sha256'),('ASSETS.json','assets_sha256'),('README.md','read_before_sha256')):
        sources.append(require_pin(HERE/name,go[key]))
    sources.append(require_pin(HERE/'ROOT_READ_GO.json',context['GO']['sha256']))
    sources.append(require_pin(HERE/'SOURCE_DRY.json',go['source_DRY']['sha256']))
    sources.append(require_pin(R18/'SOURCE_PLAN.json',go['source_plan_sha256']))
    need(go['run_ids']==list(C.ORDER)and go['N']==1200 and go['H6_included']is False
         and go['inherit_original_N1200_null']is True and go['calibration_not_regenerated']is True,'graph_GO_exact_scope')
    rr=load(R18/'ROOT_R18_SCIENCE_ACCEPTANCE.json')
    need(rr['status']=='ACCEPTED_G1_R18_DECLARED_SUPPLEMENT','original_R18_not_ROOT_accepted')
    for name,key in (('readout.jsonl','readout_jsonl'),('INDEPENDENT_ACCEPTANCE.json','independent_acceptance'),('TABLES.json','tables')):
        sources.append(require_pin(R18/'local_results'/name,rr['local_result_pins'][key]))
    r=stream(R18/'local_results/readout.jsonl');need(set(r)==set(C.ORDER),'R18_scope')
    for rid in C.ORDER:
        need(r[rid]==load(R18/'local_results'/(rid+'.json')),'R18_individual_equals_bound_stream')
        for key in ('source_identity','base_layers','frame_identity_digest','frame_result_digest','final_xtc_vs_GRO_qc'):
            need(graph[rid][key]==r[rid][key],'same_run_graph_R_and_original_basic:'+rid+':'+key)
    hr=load(H6/'ROOT_H6_R_SCIENTIFIC_ACCEPTANCE_20261019.json')
    need(hr['status']=='ROOT_ACCEPTED_FF6_H_PARTNER_RETENTION_SUPPLEMENT','H6_R_not_ROOT_accepted')
    for key in ('results','tables','candidate','fresh_independent_integer_replay'):
        sources.append(require_pin(H6/hr[key]['path'],hr[key]['sha256']))
    h={r['run']:r for r in load(H6/'local_results/RESULTS6.json')}
    fb=load(FF/'ROOT_SCIENCE_ACCEPTANCE.json');need(fb['status']=='ROOT_FF6_BASE_AND_H_COUNTS_SCIENTIFIC_READOUT_ACCEPTED','H_basic_not_ROOT_accepted')
    sources.append(require_pin(FF/'NATIVE_SCIENCE_OUTPUT/readout.jsonl',fb['ROOT_local_independent_arithmetic_replay']['source_sha256']['H']))
    basic_h=stream(FF/'NATIVE_SCIENCE_OUTPUT/readout.jsonl')
    expected={f'{s}_saz{i}_H'for s in ('KFF','FFK')for i in (1,2,3)}
    need(set(h)==set(basic_h)==expected,'H6_exact_scope')
    for rid,row in h.items():
        need(row==load(H6/'local_results'/(rid+'.json')),'H6_individual_equals_bound_results')
        need(row['source_identity']==basic_h[rid]['source_identity']and row['old_frame_result_digest']==basic_h[rid]['frame_result_digest']
             and row['qualified_graph_included']is False and row['old_basic_and_site_counts_exact']is True,'H6_same_run_basic_and_R')
    sources.extend(pin(p)for p in (HERE/'local_results/FINAL.json',HERE/'local_results/INDEPENDENT_ACCEPTANCE.json',HERE/'local_results/TABLES.json',
                                  R18/'ROOT_R18_SCIENCE_ACCEPTANCE.json',H6/'ROOT_H6_R_SCIENTIFIC_ACCEPTANCE_20261019.json',FF/'ROOT_SCIENCE_ACCEPTANCE.json'))
    return graph,r,h,basic_h,sources


def cell_metrics(basic,retention,graph,window):
    layer=basic[window];mean=layer['run_mean']
    need((layer['start_ns'],layer['end_ns'])==({'primary':(50.5,349.5),'companion':(.5,299.5)}[window]),'same_named_static_window')
    result={name:mean[key]for name,key in STATIC.items()}
    result.update(C.metrics(graph,window)if graph is not None else {name:None for name in GRAPH})
    rw=retention[window];expected=50.5 if window=='primary'else .5
    need(rw['start_ns_first']==expected and rw['start_ns_last']==expected+199 and rw['n_starts_declared']==200,'R_fixed_start_grid')
    support={}
    for lag in LAGS:
        q=rw['lags'][lag];rr=q['R']
        need(q['n_starts_grid_intact']==200 and q['end_ns_last']==expected+199+int(lag),'R_window_lag_endpoint')
        result['R_tau'+lag]=rr['main_start_equal_mean']
        support[lag]={k:rr[k]for k in ('valid_starts','valid_peptide_starts','coverage_peptide_start_fraction','missing_reason')}
    return result,support


def build(graph,r,h,basic_h):
    cells={}
    for rid in list(C.ORDER)+sorted(h):
        is_h=rid in h;original=basic_h[rid]if is_h else graph[rid]
        retention=h[rid]['partner_retention']if is_h else r[rid]['partner_retention']
        basic=original['layers']if is_h else original['base_layers']
        row={key:original[key]for key in ('run','sequence','arm','common_id','replicate','source_identity')}
        row.update(N=1200,graph_status='NOT_READ_NOT_AUTHORIZED_IN_GRAPH18'if is_h else'INTEGER_AUDIT_PASSED_PENDING_ROOT_GRAPH_ADMISSION',windows={})
        for window in ('primary','companion'):
            values,support=cell_metrics(basic,retention,None if is_h else graph[rid],window)
            row['windows'][window]={'metrics':values,'R_support':support}
        cells[rid]=row
    tables={}
    for window in ('primary','companion'):
        target={}
        for metric in METRICS:
            def values(seq,arm):return [cells[f'{seq}_saz{i}_{arm}']['windows'][window]['metrics'][metric]for i in (1,2,3)]
            members={f'{s}_{a}':C.summary(values(s,a))for s in C.SEQUENCES for a in ('A','OFF')}
            members.update({f'{s}_H':C.summary(values(s,'H'))for s in ('KFF','FFK')})
            effects={s:{'OFF_minus_A':C.summary(C.subtract(values(s,'OFF'),values(s,'A')))}for s in C.SEQUENCES}
            same={};fixed={}
            for s in ('KFF','FFK'):
                effects[s].update(H_minus_A=C.summary(C.subtract(values(s,'H'),values(s,'A'))),
                                  OFF_minus_H=C.summary(C.subtract(values(s,'OFF'),values(s,'H'))))
                c={a:C.subtract(values('FKF',a),values(s,a))for a in ('A','OFF')}
                same['FKF_minus_'+s]={a:C.summary(v)for a,v in c.items()}
                same['FKF_minus_'+s]['contrast_OFF_minus_A']=C.summary(C.subtract(c['OFF'],c['A']))
                fixed['FKF_A_minus_'+s]={a:C.summary(C.subtract(values('FKF','A'),values(s,a)))for a in ('A','H','OFF')}
            target[metric]={'members':members,'member_conditions':effects,
                            'original_same_arm_permutation_contrasts':same,'fixed_FKF_A_reference':fixed}
        tables[window]=target
    return {'schema':'G1-saved-JSON-layer-integration-candidate-v1','status':'CANDIDATE_NOT_ROOT_ACCEPTED_NOT_MERGED',
            'N':1200,'A_OFF_runs':18,'H_runs':6,'H_graph_runs':0,'new_MD':False,'XTC_reads':0,'ROOT_admission':False,
            'independent_batches_not_added':True,'R_exit_rejudged':False,'cells':cells,'tables':tables,
            'measurement_support':{
                'static_and_graph':'same run and named 300-frame window, 1 ns grid',
                'O':'only peptides with U>0, then the original frame/run aggregation',
                'd_A_U_graph':'d/A/U over all peptides; full-bead graph over all N=1200',
                'R':'200 start times per named window; lag-specific terminal samples; not the same weighting as static300',
                'site_counts':'A/OFF n1,n2,I_site not available in this scope; no inference from mean(O)*mean(U)',
                'intersection_I':'E_A intersection E_G, not I_site',
                'alignment_not_mediation':'same-run same-window integration is not per-molecule mediator matching'},
            'reference_rules':{
                'original_AOFF':'A: FKF-A minus member-A; OFF: FKF-OFF minus member-OFF',
                'H_primary':'fixed FKF-A minus KFF/FFK-H; no newly simulated FKF-H',
                'fixed_OFF':'fixed FKF-A minus member-OFF is a different contrast from original OFF',
                'no_H_graph':'missing H graph cannot be filled with A or OFF graph',
                'not_F_W':'G1 high and G4 low differ in chemistry and condition package; no pure F/W comparison'}}


def render(data):
    fmt=lambda v:'not read/missing'if v is None else f'{v:.6f}'
    mean=lambda w,m,s,a:data['tables'][w][m]['members'][f'{s}_{a}']['mean']
    lines=['# G1 integration candidate across existing levels','',
           '**This page and the JSON are only an integration candidate; Graph 18 awaits formal ROOT acceptance and has not yet been merged into a unified table; the acceptance status of the existing R18 and H6 follows the original documents, and their exits are not re-judged.**','',
           'Keeps 6 A/OFF member cells and 2 H member cells, each with three common starts; not a new batch. Common start numbering is used for conditional responses; seed reuse does not prove greater precision. Complete per-run raw values and the three values/ranges are saved in the JSON in the same directory.','',
           'The same run and a window of the same name do not mean the same statistical sample: O is defined only on molecules with U>0, d/A/U and the graph cover all N; R uses the first 200 starts and endpoints set by lag. This must not be used to identify a per-molecule d→O→graph→R channel.','',
           'I is E_A∩E_G, not the site sharing I_site. The original A/OFF has no n1/n2/I_site usable in this round, and they are not back-calculated from mean O × mean U; the existing site counts of H cannot fill in for A/OFF.','']
    labels=(('primary','Primary window 50.5–349.5 ns'),('companion','Companion window 0.5–299.5 ns'))
    for w,label in labels:
        lines+=['## '+label,'','The table below gives descriptive means over the three starts; the H graph was not read and is left blank.','',
                '|member·arm|O|d/nm|A|U|association degree|LCC/N|P frame fraction|I/E_A|I/E_G|',
                '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
        for s in C.SEQUENCES:
            for a in (('A','H','OFF')if s!='FKF'else('A','OFF')):
                metrics=('O','d_nm','A','U','association_degree','LCC_fraction','P_frame_fraction','I_over_E_A','I_over_E_G')
                lines.append('|'+s+'·'+a+'|'+'|'.join(fmt(mean(w,m,s,a))for m in metrics)+'|')
        lines+=['','|member·arm|Rτ1|Rτ3|Rτ10|Rτ30|Rτ100|','|---|---:|---:|---:|---:|---:|']
        for s in C.SEQUENCES:
            for a in (('A','H','OFF')if s!='FKF'else('A','OFF')):
                lines.append('|'+s+'·'+a+'|'+'|'.join(fmt(mean(w,'R_tau'+lag,s,a))for lag in LAGS)+'|')
        lines+=['','|τ/ns|reference member|original A contrast|original same-arm OFF contrast|fixed FKF-A−H|fixed FKF-A−OFF|',
                '|---|---|---:|---:|---:|---:|']
        for lag in LAGS:
            q=data['tables'][w]['R_tau'+lag]
            for s in ('KFF','FFK'):
                original=q['original_same_arm_permutation_contrasts']['FKF_minus_'+s]
                fixed=q['fixed_FKF_A_reference']['FKF_A_minus_'+s]
                lines.append(f"|{lag}|{s}|{fmt(original['A']['mean'])}|{fmt(original['OFF']['mean'])}|{fmt(fixed['H']['mean'])}|{fmt(fixed['OFF']['mean'])}|")
        lines+=['']
    w='primary'
    lines+=['## Level differences that can currently be described','',
            'After full OFF in FKF, association degree goes from '+fmt(mean(w,'association_degree','FKF','A'))+' to '+fmt(mean(w,'association_degree','FKF','OFF'))+
            ', a slight decrease; LCC/N, however, goes from '+fmt(mean(w,'LCC_fraction','FKF','A'))+' to '+fmt(mean(w,'LCC_fraction','FKF','OFF'))+
            ', and the P frame fraction from '+fmt(mean(w,'P_frame_fraction','FKF','A'))+' to '+fmt(mean(w,'P_frame_fraction','FKF','OFF'))+'. This shows that the conditional responses in this group cannot be summarized as "the more association partners, the larger the largest component".',
            '', 'The LCC and P responses of KFF and FFK are opposite in direction to those of FKF; association degree itself also depends on the reference: KFF decreases, FFK increases. O, association degree, LCC/P and R cannot be compressed into a single better-or-worse ranking of arrangements. The above are side-by-side responses under the specified interventions; they do not identify mediation, and the number of readouts is not taken as the number of independent pieces of evidence.',
            '', 'The arrangement references of H and of full OFF must not be mixed: the main reference of H is the fixed FKF-A; the original full OFF uses FKF-OFF. The two references are saved separately, and "H still positive, original OFF negative" cannot be directly called H not recovering the full OFF response. H has no association graph: no zero filling, no borrowing from A/OFF, no additional reads.',
            '', 'Same direction across the three starts, range separation and the size of means are all descriptions; they are not upgraded to significance, equilibrium sampling, two-batch replication, cooperative chemistry or unique attribution to a single term. The companion window overlaps the primary window and is not treated as an independent replication.','',
            'Sources and value-by-value audit: [G1_LAYER_INTEGRATION_CANDIDATE.json](G1_LAYER_INTEGRATION_CANDIDATE.json). This candidate uses only saved JSON; no XTC or NPZ was read and no new job was started.','']
    return '\n'.join(lines)


def main():
    graph,r,h,basic_h,sources=verify_inputs();data=build(graph,r,h,basic_h)
    data['source_pins']=sources
    data['alignment_audit']={'graph_R_same_run_source_basic_digest_QC_exact':18,'H_R_same_run_basic_digest_exact':6,
                             'named_windows_per_run':2,'graph_saved_edge_independent_audit':'remote_receipt_bound; no new coordinate replay here',
                             'no_source_binding_gap_found_in_saved_JSON_scope':True,
                             'not_checked':'current remote file state and fresh integer NPZ replay; handled separately by ROOT'}
    C.atomic(HERE/'G1_LAYER_INTEGRATION_CANDIDATE.json',data)
    (HERE/'G1_LAYER_INTEGRATION_CANDIDATE.md').write_text(render(data))
    print(json.dumps({'status':data['status'],'A_OFF_runs':18,'H_runs':6,'H_graph_runs':0,'windows':2,'metrics':len(METRICS),
                      'source_pins':len(sources),'same_source_run_checks':24,'XTC_reads':0,'ROOT_admission':False},sort_keys=True))


if __name__=='__main__':main()
