#!/usr/bin/env python3
"""Independent saved-edge and arithmetic audit of the existing 1a result.

No import of evaluate_1a or extraction code. No trajectories, remote access,
new graph definitions or scientific endpoints. Winding ranks are not rebuilt:
the arrays contain ranks but not the edge-image offsets needed for that task.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRED = HERE.parent
ORG = PRED.parent
DER = ORG.parent
ARRAYS = ORG / 'arrays_G1H'
GRAPH = DER / 'G1_HIGH_AOFF_R_READ_20261018/GRAPH_PREPARATION_20261019'
N = 1200
GRID = np.arange(350, dtype=np.float64) * 1000 + 500
RUNS = [f'{s}_saz{i}_H' for s in ('KFF', 'FFK') for i in (1, 2, 3)]


def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load(p):
    return json.loads(Path(p).read_text())


def components(u, v):
    """Plain union-find, independent of the frozen graph implementation."""
    parent = list(range(N))
    size = [1] * N
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in zip(u.tolist(), v.tolist()):
        aa, bb = find(a), find(b)
        if aa != bb:
            if size[aa] < size[bb]: aa, bb = bb, aa
            parent[bb] = aa
            size[aa] += size[bb]
    groups = {}
    for a in range(N): groups.setdefault(find(a), []).append(a)
    groups = sorted(groups.values(), key=lambda g: (-len(g), g[0]))
    labels = np.empty(N, dtype=np.int64)
    for i, group in enumerate(groups): labels[group] = i
    return np.array([len(g) for g in groups]), labels


def summary(p, lcc):
    """Use explicit integer sums and math.fsum, not the original reduction."""
    assert len(p) == len(lcc) == 350
    counts = [sum(int(p[i]) for i in range(50 + b*50, 100 + b*50)) for b in range(6)]
    hits = [i for i, x in enumerate(p) if x]
    first = 'did not occur within the observation period' if not hits else ('already spanning at the first grid point' if hits[0] == 0 else f'{GRID[hits[0]]/1000:.1f} ns')
    return {
        'block_P_frames': counts,
        'first_full_P_block': next((b+1 for b,c in enumerate(counts) if c==50), None),
        'first_P_grid_point': first,
        'main_window_P_frames': sum(int(x) for x in p[50:]),
        'main_window_lcc_mean': math.fsum(float(x) for x in lcc[50:])/300,
        'block_lcc_mean': [math.fsum(float(x) for x in lcc[50+b*50:100+b*50])/50 for b in range(6)],
        'early_segment_P_frames': sum(int(x) for x in p[:50]),
        'early_segment_lcc_mean': math.fsum(float(x) for x in lcc[:50])/50,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=HERE/'VERIFICATION.json')
    args = parser.parse_args()
    assert not args.out.exists(), 'audit output exists; preserve it'
    counts = Counter()
    max_error = 0.0
    source = {}
    def bind(name, p, wanted=None):
        actual = sha(p)
        if wanted is not None: assert actual == wanted, ('hash',name,actual,wanted)
        source[name] = {'path': str(p.relative_to(DER)), 'sha256': actual}
        counts['source_hashes'] += 1
        return actual
    def compare(got, want, category):
        nonlocal max_error
        if isinstance(want, dict):
            assert set(got)==set(want), (category,'keys',set(got)^set(want))
            for k in want: compare(got[k], want[k], category)
        elif isinstance(want, list):
            assert len(got)==len(want), category
            for a,b in zip(got,want): compare(a,b,category)
        elif isinstance(want, float):
            err=abs(float(got)-want)
            assert math.isfinite(float(got)) and err<=1e-12,(category,got,want,err)
            max_error=max(max_error,err);counts[category+'_float']+=1
        else:
            assert got==want,(category,got,want)
            counts[category+'_exact']+=1

    reg=load(PRED/'REGISTRATION_RESULT_1A.json')
    lock=load(PRED/'LOCK.json')
    result=load(PRED/'RESULT_1A.json')
    bind('registration',PRED/'REGISTRATION_RESULT_1A.json')
    bind('prediction_lock',PRED/'LOCK.json')
    bind('prediction',PRED/'PREDICTION_1A.md',lock['sha256'])
    for name,digest in reg['sha256'].items(): bind(name,PRED/name,digest)
    assert result['program_sha256']==reg['sha256']['evaluate_1a.py']
    assert result['prediction_sha256']==lock['sha256']==reg['prediction_sha256']
    assert result['prediction_locked_utc']==lock['locked_utc']<result['UTC']
    assert reg['counts']==result['counts']
    bind('signed_graph_acceptance',GRAPH/'ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json')
    signed_accept=load(GRAPH/'ROOT_SCIENTIFIC_ACCEPTANCE_20261019.json')
    assert signed_accept['status']=='ROOT_ACCEPTED_G1_GRAPH18_AND_SAME_RUN_LAYER_INTEGRATION'
    audit_input=next(x for x in signed_accept['inputs'] if x['path'].endswith('/ROOT_RESULT_AUDIT.json'))
    bind('signed_graph_audit',GRAPH/'ROOT_RESULT_AUDIT.json',audit_input['sha256'])
    old_audit=load(GRAPH/'ROOT_RESULT_AUDIT.json')
    readin=next(x for x in old_audit['inputs'] if x['path'].endswith('/readout.jsonl'))
    signed_path=GRAPH/'local_results/readout.jsonl'
    bind('signed_graph18',signed_path,readin['sha256'])
    assert result['inputs_sha256']['signed_graph18_readout.jsonl']==sha(signed_path)
    graph_assets=load(GRAPH/'ASSETS.json')
    bind('graph_assets',GRAPH/'ASSETS.json')
    # Validate every locally pinned small source/support file of the unchanged graph package.
    for name,entry in graph_assets['files'].items():
        candidates=[GRAPH/name,GRAPH/'graph_pkg'/name,Path(entry['original_path'])]
        existing=[f for f in candidates if f.is_file()]
        assert existing, ('missing graph asset',name)
        matching=[f for f in existing if sha(f)==entry['sha256']]
        assert matching, ('graph asset changed',name)
        counts['pinned_graph_asset_files']+=1
    plan=load(ARRAYS/'PLAN_G1H.json')
    bind('extraction_plan',ARRAYS/'PLAN_G1H.json')
    bind('extraction_program',ARRAYS/'org_arrays_g1h.py',reg['arrays']['program_sha256'])
    jobs={r['run']:r for r in plan['runs']}
    assert set(jobs)==set(RUNS+['KFF_saz1_A'])
    all_signed={}
    for line in signed_path.read_text().splitlines():
        r=json.loads(line)
        if r.get('event')=='GRAPH_RUN_COMPLETE':
            x=r['result'];assert x['run'] not in all_signed
            # Source capture keeps its original pre-admission marker; the later
            # ROOT acceptance above binds the byte-identical capture explicitly.
            assert x['N']==N and x['status']=='G1_GRAPH18_COMPLETE_PENDING_INDEPENDENT_ADMISSION', (x['run'],x['status'])
            frames=x['graph_frames']
            assert [f['logical_time_ps'] for f in frames]==GRID.tolist()
            all_signed[x['run']]=x
    assert len(all_signed)==18
    evaluated={}
    for role,rids in [('H',RUNS),('control',['KFF_saz1_A'])]:
        folder=ARRAYS/('out_H' if role=='H' else 'out_control')
        fin=load(folder/'FINAL.json')
        bind('extraction_final_'+role,folder/'FINAL.json')
        assert fin['program_sha256']==sha(ARRAYS/'org_arrays_g1h.py')
        assert fin['plan_sha256']==sha(ARRAYS/'PLAN_G1H.json')
        assert fin['package_assets_sha256']==sha(GRAPH/'ASSETS.json')
        assert sorted(fin['runs'])==sorted(rids) and not fin['smoke']
        frec={r['run']:r for r in fin['results']}
        for rid in rids:
            meta=load(folder/(rid+'.json'));job=jobs[rid]
            bind(rid+'_metadata',folder/(rid+'.json'))
            wanted=result['inputs_sha256'][rid] if role=='H' else meta['npz']['sha256']
            bind(rid+'_arrays',folder/(rid+'.npz'),wanted)
            assert wanted==meta['npz']['sha256']==frec[rid]['npz_sha256']
            assert meta['run']==rid and meta['common_id']==job['common_id']
            assert meta['sequence']==job['sequence'] and meta['arm']==job['arm']
            assert meta['role']==role and meta['status']==('H_EXACT' if role=='H' else 'CONTROL_EXACT')
            for name,ident in job['files'].items():
                assert meta['source_identity'][name]['sha256']==ident['sha256']
                assert meta['source_identity'][name]['size']==ident['size']
                counts['recorded_original_file_bindings']+=1
            assert len(meta['kernel_rows'])==351
            if role=='H':
                assert len(job['expected_frame_rows'])==350
                for row,expected in zip(meta['kernel_rows'][1:],job['expected_frame_rows']):
                    assert all(row[k]==expected[k] for k in row)
                    counts['extraction_base_row_bindings']+=1
            with np.load(folder/(rid+'.npz'),allow_pickle=False) as archive:
                z={k:archive[k] for k in ('time_ps','frame_index','P','comp_label','eg_ptr','comp_ptr','eg_u','eg_v','comp_size','comp_rank','comp_finite','lcc')}
                assert np.array_equal(z['time_ps'],np.r_[0,GRID])
                assert np.array_equal(z['frame_index'],np.r_[0,np.arange(25,17500,50)])
                assert z['P'].shape==(351,) and set(z['P'].tolist())<={0,1}
                assert z['comp_label'].shape==(351,N)
                assert len(z['eg_ptr'])==len(z['comp_ptr'])==352
                assert z['eg_ptr'][0]==z['comp_ptr'][0]==0
                assert z['eg_ptr'][-1]==len(z['eg_u'])==len(z['eg_v'])
                assert z['comp_ptr'][-1]==len(z['comp_size'])==len(z['comp_rank'])==len(z['comp_finite'])
                for i in range(351):
                    a,b=map(int,z['eg_ptr'][i:i+2]);u,v=z['eg_u'][a:b],z['eg_v'][a:b]
                    assert np.all((0<=u)&(u<v)&(v<N))
                    keys=u.astype(np.int64)*N+v
                    assert len(np.unique(keys))==len(keys)
                    sizes,labels=components(u,v)
                    ca,cb=map(int,z['comp_ptr'][i:i+2])
                    assert np.array_equal(sizes,z['comp_size'][ca:cb])
                    assert np.array_equal(labels,z['comp_label'][i])
                    compare(float(sizes[0])/N,float(z['lcc'][i]),'edge_lcc')
                    ranks=z['comp_rank'][ca:cb]
                    assert set(ranks.tolist())<={0,1,2,3}
                    assert np.array_equal(ranks==0,z['comp_finite'][ca:cb])
                    assert int(np.any(ranks>0))==int(z['P'][i])
                    counts['saved_edge_component_frames']+=1
                    counts['saved_rank_P_consistency_frames']+=1
                if role=='control':
                    signed=all_signed[rid]
                    for i,fr in enumerate(signed['graph_frames'],1):
                        compare(int(z['P'][i]),fr['P'],'control_P')
                        compare(float(z['lcc'][i]),fr['lcc'],'control_lcc')
                        compare(meta['crosslayer_rows'][i],fr['crosslayer'],'control_crosslayer')
                    assert result['inputs_sha256']['control_meta']==sha(folder/(rid+'.json'))
                    for key,name in [('gro','md.gro'),('itp','PEP_0.itp'),('tpr','md.tpr'),('xtc','md.xtc')]:
                        assert signed['source_identity'][key]['sha256']==meta['source_identity'][name]['sha256']
                else:
                    evaluated[rid]=summary(z['P'][1:],z['lcc'][1:])
                    # Original JSON retains the at-zero snapshot only internally, not in displayed arm summaries.
                    counts['H_runs']+=1
    expected_rows=[]
    for seq in ('KFF','FFK'):
        for k in (1,2,3):
            prefix=f'{seq}_saz{k}'
            hs=evaluated[prefix+'_H']
            refs={}
            for arm in ('A','OFF'):
                frames=all_signed[prefix+'_'+arm]['graph_frames']
                refs[arm]=summary([f['P'] for f in frames],[f['lcc'] for f in frames])
            aa,oo=refs['A'],refs['OFF']
            expected_rows.append({'start':f'{seq} saz{k}',
                'prediction_1_H_first_full_block_later_than_A': {'A':aa['first_full_P_block'],'H':hs['first_full_P_block'],'H_block_1_P_frames':hs['block_P_frames'][0],'holds':hs['block_P_frames'][0]<50},
                'prediction_2_main_window_lcc_H_minus_A': {'A':aa['main_window_lcc_mean'],'H':hs['main_window_lcc_mean'],'difference':hs['main_window_lcc_mean']-aa['main_window_lcc_mean'],'holds':hs['main_window_lcc_mean']<aa['main_window_lcc_mean']},
                'reported_only_OFF_minus_H': {'main_window_lcc_difference':oo['main_window_lcc_mean']-hs['main_window_lcc_mean'],'first_full_P_block':{'H':hs['first_full_P_block'],'OFF':oo['first_full_P_block']},'block_P_frames':{'H':hs['block_P_frames'],'OFF':oo['block_P_frames']}},
                'A':aa,'H':hs,'OFF':oo})
    # H at-zero is retained in the original starts, so bind it explicitly from saved component data.
    for row in expected_rows:
        rid=row['start'].replace(' ','_')+'_H'
        with np.load(ARRAYS/'out_H'/(rid+'.npz'),allow_pickle=False) as z:
            row['H']['at_0_ps']={'P':int(z['P'][0]),'lcc':float(z['lcc'][0])}
    compare(result['starts'],expected_rows,'result_leaf')
    markdown=(PRED/'RESULT_1A.md').read_text()
    blocks=lambda x:' '.join(str(n) for n in x)
    for row in expected_rows:
        aa,hh,oo=row['A'],row['H'],row['OFF']
        displays=[
            [row['start'],blocks(aa['block_P_frames']),blocks(hh['block_P_frames']),hh['first_full_P_block'] or 'none within the primary window',hh['first_P_grid_point'],'consistent' if row['prediction_1_H_first_full_block_later_than_A']['holds'] else 'not consistent'],
            [row['start'],f"{aa['main_window_lcc_mean']:.4f}",f"{hh['main_window_lcc_mean']:.4f}",f"{row['prediction_2_main_window_lcc_H_minus_A']['difference']:+.4f}",'consistent' if row['prediction_2_main_window_lcc_H_minus_A']['holds'] else 'not consistent'],
            [row['start'],blocks(hh['block_P_frames']),blocks(oo['block_P_frames']),f"{hh['first_full_P_block'] or 'none'} / {oo['first_full_P_block'] or 'none'}",f"{row['reported_only_OFF_minus_H']['main_window_lcc_difference']:+.4f}"],
            [row['start'],f"{hh['early_segment_lcc_mean']:.3f}"]+[f'{x:.3f}' for x in hh['block_lcc_mean']],
        ]
        for display in displays:
            line='| '+' | '.join(str(x) for x in display)+' |'
            assert line in markdown,('rendered row',line)
            counts['rendered_markdown_rows']+=1
    prediction_counts={'prediction_1_holds':sum(r['prediction_1_H_first_full_block_later_than_A']['holds'] for r in expected_rows),
                       'prediction_2_holds':sum(r['prediction_2_main_window_lcc_H_minus_A']['holds'] for r in expected_rows),'starts':6}
    compare(result['counts'],prediction_counts,'result_counts')
    report={'status':'PASS_INDEPENDENT_SAVED_EDGE_AND_1A_ARITHMETIC', 'created_utc':datetime.now(timezone.utc).isoformat(),
            'checker_sha256':sha(__file__),'sources':source,'checks':dict(counts),'maximum_float_difference':max_error,
            'prediction_counts':prediction_counts,
            'scope':['Six H saved association-edge graphs plus one positive-control graph, all 351 frames each',
                     'Component sizes/members and LCC rebuilt by independent union-find',
                     'P verified against stored winding ranks, with positive control P/LCC/crosslayer matching signed graph18',
                     'All six result rows, every A/H/OFF block/window summary, both predictions and OFF-minus-H reports'],
            'not_checked':['Original trajectory extraction and site/association edge eligibility from coordinates',
                           'Independent winding reconstruction: saved arrays lack periodic edge-image displacements',
                           'Source trajectory bytes on remote nodes (recorded digests bound to plan only)',
                           'Sampling adequacy, stationarity, physical model accuracy or causal mediation'],
            'no_new_MD':True,'original_outputs_modified':False,
            'interpretation':['Both registered statements hold at all six starts.',
                              'Three H runs have no fully spanning block within the main window; two of these have individual spanning frames.',
                              'OFF-minus-H is reported-only and positive for LCC at all six starts; missing H-prime prevents separating independent K-F action from interaction.',
                              'Prediction was fixed before this endpoint was computed but related arms were exposed; not blind.']}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ['status','checks','maximum_float_difference','prediction_counts']},ensure_ascii=False,indent=2))


if __name__=='__main__': main()
