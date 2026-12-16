#!/usr/bin/env python3
"""Independent integer-edge replay and aggregate audit, without opening XTC."""
import json
from pathlib import Path
import numpy as np
import g1_graph_read as R


def topology_replay(edges,N=1200):
    adjacency=[[]for _ in range(N)];pairs=set()
    for u,v,sx,sy,sz in edges.tolist():
        R.need(0<=u<v<N and (u,v)not in pairs,'unique_ordered_graph_edge')
        pairs.add((u,v));shift=(sx,sy,sz)
        adjacency[u].append((v,shift));adjacency[v].append((u,tuple(-x for x in shift)))
    seen=set();largest=0;periodic=False
    for anchor in range(N):
        if anchor in seen:continue
        labels={anchor:(0,0,0)};stack=[anchor];seen.add(anchor)
        while stack:
            u=stack.pop()
            for v,shift in adjacency[u]:
                proposed=tuple(labels[u][j]+shift[j]for j in range(3))
                if v in labels:
                    if labels[v]!=proposed:periodic=True
                else:
                    labels[v]=proposed;seen.add(v);stack.append(v)
        largest=max(largest,len(labels))
    return int(periodic),largest/N,pairs


def audit_run(path):
    path=Path(path);raw=json.loads(path.read_bytes());rid=raw['run']
    R.need(rid in R.ORDER and raw['N']==1200 and raw['H6_included']is False,'exact_AOFF18_scope')
    old=R.BASE.baseline()[rid]
    R.need(raw['base_layers']==old['layers']and raw['frame_identity_digest']==old['frame_identity_digest']
           and raw['frame_result_digest']==old['frame_result_digest']and raw['final_xtc_vs_GRO_qc']==old['final_xtc_vs_GRO_qc'],
           'exact_original_basic_BS_and_QC')
    keypath=path.parent/Path(raw['integer_edges']['path']).name
    observed=R.identity(keypath)
    R.need(all(observed[k]==raw['integer_edges'][k]for k in ('size','sha256')),'integer_edge_npz_pin')
    k,q,G,m=R.load_graph_math();groups=[];checks=0
    R.need(len(raw['graph_frames'])==350,'350_frame_rows')
    with np.load(keypath,allow_pickle=False)as arrays:
        expected={f'{prefix}_{i}'for i in range(350)for prefix in ('g','a','partnered','unpartnered')}
        R.need(set(arrays.files)==expected,'edge_array_grid_exact')
        for i,row in enumerate(raw['graph_frames']):
            R.need(row['logical_time_ps']==500.+i*1000.,'frame_grid')
            P,lcc,eg=topology_replay(arrays[f'g_{i}'])
            ea={tuple(map(int,e))for e in arrays[f'a_{i}']}
            R.need(len(ea)==len(arrays[f'a_{i}'])and all(0<=u<v<1200 for u,v in ea),'EA_unique1200')
            R.need(P==row['P']and lcc==row['lcc'],'P_LCC_independent_integer_replay')
            cross=row['crosslayer'];I=len(ea&eg)
            expect={'E_A':len(ea),'E_G':len(eg),'I':I,'E_A_minus_E_G':len(ea)-I,'E_G_minus_E_A':len(eg)-I,
                    'aromatic_partner_degree_2EA_over_N':2*len(ea)/1200.,'association_partner_degree_2EG_over_N':2*len(eg)/1200.,
                    'I_over_E_A':I/len(ea)if ea else None,'I_over_E_G':I/len(eg)if eg else None}
            R.need(all(cross[key]==value for key,value in expect.items()),'integer_edge_counts_and_ratios')
            part=frozenset(map(int,arrays[f'partnered_{i}']));unpart=frozenset(map(int,arrays[f'unpartnered_{i}']))
            derived=frozenset(u for e in ea for u in e)
            R.need(part==derived and not(part&unpart)and part|unpart==frozenset(range(1200)),'group_partition_from_EA')
            R.need(cross['n_partnered']==len(part)and cross['n_unpartnered']==len(unpart)
                   and cross['n_both_sites']+cross['n_one_site']+cross['n_no_site']==1200
                   and cross['n_both_identical']+cross['n_both_partial']+cross['n_both_disjoint']==cross['n_both_sites'],
                   'site_partition_counts')
            groups.append({'partnered':part,'unpartnered':unpart});checks+=1
    R.need(R.summarize(k,q,raw['graph_frames'],groups)==raw['graph_layers'],'exact_windows_and_12_blocks_from_saved_frames')
    return {'run':rid,'status':'INTEGER_EDGES_P_LCC_COUNTS_AND_AGGREGATES_PASS','frames':checks,
            'N':1200,'new_trajectory_decode':False,'raw_graph_reconstruction_repeated':False,
            'output':R.identity(path),'integer_edges':observed}


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('output');a=p.parse_args()
    values=[audit_run(Path(a.output)/(rid+'.json'))for rid in R.ORDER]
    R.atomic_json(Path(a.output)/'INDEPENDENT_ACCEPTANCE_REPLAY.json',{'status':'PASS','runs':18,'checks':values})
    R.emit({'status':'PASS','runs':18,'frames':sum(v['frames']for v in values)})
