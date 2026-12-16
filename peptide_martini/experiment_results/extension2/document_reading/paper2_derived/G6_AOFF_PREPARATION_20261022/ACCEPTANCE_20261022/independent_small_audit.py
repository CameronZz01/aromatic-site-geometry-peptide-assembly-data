#!/usr/bin/env python3
"""Independent G6 small-result audit; imports no production/collector summary code.

This verifies fixed-sample arithmetic and source bindings, not equilibrium sampling.
Run from any directory. It reads only this G6 task's accepted small snapshots.
"""
import ast
from datetime import datetime, timezone
import hashlib
import itertools
import json
import math
from pathlib import Path
import statistics

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REMOTE = BASE / 'COLLECTED' / 'remote'
RUNS = tuple(f'{s}_r{r}_{a}' for s in ('WDF', 'WFD') for r in (1, 2, 3) for a in ('A', 'OFF'))
WINDOWS = {'primary': (50.5, 349.5), 'companion': (0.5, 299.5)}
COUNT = ('site1_partner_count_sum', 'site2_partner_count_sum', 'site_shared_partner_count_sum',
         'site_partner_incidence_sum', 'aromatic_partner_count_sum', 'aromatic_residue_contact_count_sum')
METRIC_BASE = {'O': 'O_mean_covered_peptides', 'd_nm': 'distance_mean_nm',
               'A': 'residue_contact_degree_all_peptides', 'U': 'aromatic_partner_degree_all_peptides',
               'coverage': 'O_coverage_fraction', 'peptide_mM': 'concentration_frame_mean_mM'}
failures = []
nchecks = 0


def check(ok, name):
    global nchecks
    nchecks += 1
    if not ok:
        failures.append(name)


def close(a, b, name):
    check(a is None and b is None or a is not None and b is not None and
          math.isclose(a, b, rel_tol=2e-12, abs_tol=2e-12), name)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def summary(values):
    return {'values': values, 'mean': statistics.mean(values), 'min': min(values), 'max': max(values)}


def sign_range(values):
    return 'positive_range_separated' if min(values) > 0 else 'negative_range_separated' if max(values) < 0 else 'range_overlaps_zero'


def audit_counts(c, b, nframes, tag):
    check(c['n_molecules'] == 600 and c['planned_frames'] == c['valid_frames'] == nframes and
          c['all_peptide_frames'] == 600*nframes and c['technical_missing_frames'] == 0, tag + ':counts_scope')
    totals = [c[k + '_over_frames'] for k in COUNT]
    n1, n2, inter, inc, union, contacts = totals
    check(all(type(x) is int and x >= 0 for x in totals), tag + ':integer_counts')
    check(inc == n1+n2 and union == inc-inter and contacts >= inc >= union,
          tag + ':count_identity')
    for k, total in zip(COUNT, totals):
        close(c[k+'_all_peptide_frame_equal_mean'], total/(600*nframes), tag+':count_mean:'+k)
    close(c[COUNT[4]+'_all_peptide_frame_equal_mean'], b['aromatic_partner_degree_all_peptides'], tag+':U')
    close(c[COUNT[5]+'_all_peptide_frame_equal_mean'], b['residue_contact_degree_all_peptides'], tag+':A')
    close(c['peptides_with_aromatic_partner_frame_equal_fraction_mean'], b['O_coverage_fraction'], tag+':coverage')
    check(c['identity_residual_max_per_peptide'] == c['ordering_violation_count'] == 0, tag+':count_residual')


def audit_acc(acc, starts, tag):
    valid = acc['valid_starts']; n = acc['sum_numerator']; d = acc['sum_initial']
    check(0 <= valid <= starts and 0 <= acc['valid_peptide_starts'] <= 600*starts and 0 <= n <= d,
          tag+':bounds')
    close(acc['coverage_peptide_start_fraction'], acc['valid_peptide_starts']/(600*starts), tag+':coverage')
    close(acc['companion_sum_numerator_over_sum_initial'], n/d if d else None, tag+':ratio')
    check(acc['main_start_equal_mean'] is None if not valid else 0 <= acc['main_start_equal_mean'] <= 1,
          tag+':mean')


def audit_caches():
    """Re-aggregate scalar caches; independently rebuild contacts in 36 selected frames."""
    import numpy as np
    from scipy.spatial import cKDTree
    path = HERE/'REMOTE_SOURCE_AUDIT.json'
    if not path.exists():
        return {'status':'NOT_CHECKED', 'reason':'remote scalar/sample export absent'}
    source = read(path)
    check(source['all_passed'] and {q['run_id'] for q in source['runs']} == set(RUNS), 'cache_source_audit')
    sample_sha = {}
    for run in source['runs']:
        rid = run['run_id']; seq, rep, arm = rid.split('_')
        p = REMOTE/'runs'/rid/'SCIENCE'/'SMALL_RESULTS'
        basic, graph = read(p/'BASIC_SITE.json'), read(p/'GRAPH.json')
        frames = run['frame_scalars']; graphs = run['graph_scalars']
        check(len(frames) == len(graphs) == 350 and [f['time_ps'] for f in frames] == list(range(500,350000,1000)) and
              [g['index'] for g in graphs] == list(range(350)), rid+':cache_grid')
        for w,(start,end) in WINDOWS.items():
            a,z = (50,350) if w == 'primary' else (0,300)
            selected = frames[a:z]; sg = graphs[a:z]
            bm = basic['base_layers'][w]['run_mean']; cm = basic['partner_count_layers'][w]['run_mean']; gm = graph['windows'][w]['run_mean']
            for key in bm:
                if key == 'n_frames': continue
                elif key == 'O_frames_with_coverage': actual = sum(f['row']['O_mean_covered_peptides'] is not None for f in selected)
                else:
                    src = 'concentration_mM' if key == 'concentration_frame_mean_mM' else key
                    actual = statistics.mean(f['row'][src] for f in selected if f['row'][src] is not None)
                close(actual,bm[key],rid+':'+w+':cache_basic:'+key)
            for key in COUNT:
                check(sum(f['counts'][key] for f in selected) == cm[key+'_over_frames'],rid+':'+w+':cache_count:'+key)
            close(statistics.mean(f['P'] for f in sg),gm['P_fraction'],rid+':'+w+':cache_P')
            close(statistics.mean(f['lcc'] for f in sg),gm['largest_component_fraction_mean'],rid+':'+w+':cache_LCC')
            for key in ('E_A','E_G','I','E_A_minus_E_G','E_G_minus_E_A'):
                check(sum(f['cross'][key] for f in sg) == gm['crosslayer'][key+'_sum'],rid+':'+w+':cache_graph:'+key)
            for key in ('I_over_E_A','I_over_E_G'):
                values = [f['cross'][key] for f in sg if f['cross'][key] is not None]
                close(statistics.mean(values) if values else None,gm['crosslayer'][key]['main_frame_equal_mean'],rid+':'+w+':cache_graph_ratio:'+key)
            for group in ('partnered','unpartnered'):
                values=[f['cross']['d_'+group+'_nm'] for f in sg if f['cross']['d_'+group+'_nm'] is not None]
                out=gm['crosslayer']['d_group_'+group]
                close(statistics.mean(values) if values else None,out['d_mean_nm_frame_equal_mean'],rid+':'+w+':cache_group_d:'+group)
                check(len(set().union(*(set(f['groups'][group]) for f in sg))) == out['distinct_peptides'],rid+':'+w+':cache_group_identity:'+group)
        # Parse atom rows afresh, rather than executing the production topology selector.
        atoms=[]; section=''
        for line in (BASE/'itp'/f'{seq}_{arm}.itp').read_text().splitlines():
            clean=line.split(';',1)[0].strip()
            if clean.startswith('['): section=clean.strip('[] ').strip(); continue
            if section=='atoms' and clean and not clean.startswith('#'):
                bits=clean.split(); atoms.append((int(bits[0])-1,int(bits[2]),bits[3],bits[4]))
        aromatic=[q[0] for q in atoms if q[2] in ('TRP','PHE') and q[3] != 'BB']
        check(len(atoms)==12 and len(aromatic)==8,rid+':independent_atom_selection')
        for j in (50,199,349):
            sample=HERE/'samples'/rid/f'frame_{j:03d}.npz';sample_sha[str(sample.relative_to(HERE))]=sha(sample)
            with np.load(sample,allow_pickle=False) as f:
                xyz=np.asarray(f['xyz'],dtype=float).reshape(600,12,3)[:,aromatic,:]
                box=np.diag(f['box']); wrapped=np.mod(xyz.reshape(4800,3),box)
                oldrow=json.loads(str(f['row'])); oldcounts=json.loads(str(f['counts']))
                check(oldrow==frames[j]['row'] and oldcounts==frames[j]['counts'],rid+':sample_scalar_identity:'+str(j))
                # Independent set construction from bead-neighbour pairs.
                mol=np.repeat(np.arange(600),8);site=np.tile(np.array([0]*5+[1]*3),600)
                partners=[[set(),set()] for _ in range(600)]; contacts=set()
                for left,right in cKDTree(wrapped,boxsize=box).query_pairs(.600):
                    m,n=int(mol[left]),int(mol[right])
                    if m==n: continue
                    displacement=wrapped[right]-wrapped[left];displacement-=box*np.rint(displacement/box)
                    if np.linalg.norm(displacement)>.600:continue
                    s,t=int(site[left]),int(site[right]);partners[m][s].add(n);partners[n][t].add(m)
                    contacts.add(tuple(sorted((2*m+s,2*n+t))))
                counts=np.array([(len(a),len(b),len(a&b),len(a)+len(b),len(a|b)) for a,b in partners])
                ku=sorted(m*600+n for m,(a,b) in enumerate(partners) for n in a|b)
                ks=sorted(m*600+n for m,(a,b) in enumerate(partners) for n in a&b)
                check(np.array_equal(ku,f['ku']) and np.array_equal(ks,f['ks']),rid+':independent_partner_ids:'+str(j))
                totals=list(map(int,counts.sum(axis=0)))+[2*len(contacts)]
                for key,value in zip(COUNT,totals):check(oldcounts[key]==value,rid+':independent_counts:'+str(j)+':'+key)
                covered=counts[:,4]>0
                close(float(np.mean(counts[covered,2]/counts[covered,4])),oldrow['O_mean_covered_peptides'],rid+':independent_O:'+str(j))
                # Equal bead centres with each ring unwrapped about its own first bead.
                centres=[]
                for subset in (xyz[:,:5,:],xyz[:,5:,:]):
                    delta=subset-subset[:,:1,:];delta-=box*np.rint(delta/box)
                    centres.append((subset[:,:1,:]+delta).mean(axis=1))
                displacement=centres[1]-centres[0];displacement-=box*np.rint(displacement/box)
                distances=np.linalg.norm(displacement,axis=1)
                close(float(distances.mean()),oldrow['distance_mean_nm'],rid+':independent_d:'+str(j))
                close(float(np.median(distances)),oldrow['distance_median_nm'],rid+':independent_dmedian:'+str(j))
    return {'status':'CHECKED','scalar_frames':4200,'coordinate_frames':36,'original_XTC_decoded':False,
            'remote_export_sha256':sha(path),'sample_sha256':sample_sha,
            'R_raw_partner_identity_scope':'36 cached ku/ks sets independently rebuilt; full R aggregation verified from saved raw sums/blocks, not re-derived from all 350 partner sets'}


def main():
    collected = read(BASE/'COLLECTED'/'RESULTS.json')
    check(collected['technical_complete'] == collected['science_complete'] == 12, 'collector_counts')
    check(collected['candidate_sha256'] == sha(BASE/'package'/'candidate.json'), 'candidate_sha')
    for rel, digest in collected['source_sha256'].items():
        check(sha(REMOTE/rel) == digest, 'collected_source:'+rel)
    # Get literal hash pins only; do not execute/import the production reader.
    tree = ast.parse((BASE/'read_g6.py').read_text())
    pins = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == 'PINS' for t in n.targets))
    for name, digest in pins.items():
        check(sha(BASE/'reader_support'/name) == digest, 'kernel_pin:'+name)
    runs = {}
    for rid in RUNS:
        seq, rep, arm = rid.split('_'); p = REMOTE/'runs'/rid
        tech = read(p/'TECHNICAL_COMPLETE.json'); done = read(p/'SCIENCE'/'READ_COMPLETE.json')
        sid = done['source_identity']
        check(tech['status'] == 'TECHNICAL_COMPLETE' and tech['run_id'] == rid and tech['production_ns'] == 350 and tech['returncode'] == 0, rid+':technical')
        check(done['status'] == 'COMPLETE' and done['selected_frames'] == 350 and
              done['components'] == dict(basic_sites='COMPLETE', graph='COMPLETE', retention='COMPLETE'), rid+':completion')
        check(sid['run_id'] == rid and sid['sequence'] == seq and sid['arm'] == arm and sid['N'] == 600 and sid['expected_ns'] == 350, rid+':identity')
        check(sid['reader_sha256'] == sha(BASE/'read_g6.py') and sid['kernels'] == pins, rid+':reader_identity')
        check(sid['files']['TECHNICAL_COMPLETE.json']['sha256'] == sha(p/'TECHNICAL_COMPLETE.json'), rid+':technical_sha')
        for name in ('md.tpr', 'md.log', 'md.gro', 'md.xtc', 'PEP_0.itp'):
            check(sid['files'][name]['sha256'] == tech['files'][name]['sha256'] and sid['files'][name]['size'] == tech['files'][name]['bytes'], rid+':source_binding:'+name)
        check(sha(BASE/'itp'/f'{seq}_{arm}.itp') == tech['files']['PEP_0.itp']['sha256'], rid+':itp')
        check(set(done['output_sha256']) == {'SMALL_RESULTS/'+n+'.json' for n in ('BASIC_SITE', 'GRAPH', 'RETENTION')}, rid+':output_scope')
        for name, digest in done['output_sha256'].items():
            check(sha(p/'SCIENCE'/name) == digest, rid+':small_sha:'+name)
        basic, graph, retention = [read(p/'SCIENCE'/'SMALL_RESULTS'/(n+'.json')) for n in ('BASIC_SITE', 'GRAPH', 'RETENTION')]
        check(basic['source_identity'] == sid, rid+':basic_identity')
        roles = basic['site_roles']
        check([r['residue_name'] for r in roles] == ['TRP', 'PHE'] and
              [r['residue_index'] for r in roles] == ([1, 3] if seq == 'WDF' else [1, 2]) and
              [r['sites'] for r in roles] == [['SC1','SC2','SC3','SC4','SC5'],['SC1','SC2','SC3']], rid+':aromatic_roles')
        check(roles[0]['itp_mass'][2] == 0, rid+':virtual_site_kept')
        scan = basic['XTC_scan']
        check(scan['frames'] == 17501 and scan['first_time_ps'] == 0 and scan['last_time_ps'] == 350000 and
              scan['first_step'] == 0 and scan['last_step'] == 17500000 and scan['step_delta'] == 1000 and scan['time_delta_ps'] == 20, rid+':XTC_grid')
        check(scan['file_sha256'] == sid['files']['md.xtc']['sha256'] and scan['file_size'] == sid['files']['md.xtc']['size'], rid+':XTC_binding')
        check(basic['terminal_qc']['within_0_002nm'] and basic['terminal_qc']['max_peptide_MIC_difference_nm'] <= .002, rid+':terminal_qc')
        check(graph['status'] == 'COMPLETE' and graph['source']['sequence'] == seq and graph['source']['n_molecules'] == 600 and
              graph['source']['bead_count'] == 12 and graph['source']['rule'] == 'bead_disjoint_matching_ge_2', rid+':graph_scope')
        record = {'source_sha256': done['output_sha256'], 'windows': {}}
        for w, (start, end) in WINDOWS.items():
            b, c, g, r = basic['base_layers'][w], basic['partner_count_layers'][w], graph['windows'][w], retention[w]
            tag = rid+':'+w
            check(b['start_ns'] == c['start_ns'] == start and b['end_ns'] == c['end_ns'] == end, tag+':window')
            check(len(b['blocks']) == len(c['blocks']) == len(g['blocks']) == 6 and b['run_mean']['n_frames'] == g['run_mean']['n_frames'] == 300, tag+':frames_blocks')
            audit_counts(c['run_mean'], b['run_mean'], 300, tag)
            for k, block in enumerate(b['blocks']):
                cb = c['blocks'][k]; gb = g['blocks'][k]
                check(block['block_index'] == cb['block_index'] == k and block['start_ns'] == cb['start_ns'] == start+50*k and
                      block['end_ns'] == cb['end_ns'] == start+50*k+49 and block['n_frames'] == gb['n_frames'] == 50, tag+':block_grid:'+str(k))
                audit_counts(cb, block, 50, tag+':block:'+str(k))
            for key, value in b['run_mean'].items():
                if key == 'n_frames': continue
                if key == 'O_frames_with_coverage':
                    close(value, sum(z[key] for z in b['blocks']), tag+':block_total:'+key)
                else:
                    # All 300 frames have O coverage here; no weighting ambiguity.
                    check(all(z['O_frames_with_coverage'] == 50 for z in b['blocks']), tag+':O_coverage_frames')
                    close(value, statistics.mean(z[key] for z in b['blocks']), tag+':block_mean:'+key)
            for field in COUNT:
                close(c['run_mean'][field+'_over_frames'], sum(z[field+'_over_frames'] for z in c['blocks']), tag+':count_block_sum:'+field)
            gm = g['run_mean']; cross = gm['crosslayer']
            for key in ('P_fraction','largest_component_fraction_mean'):
                close(gm[key], statistics.mean(z[key] for z in g['blocks']), tag+':graph_block_mean:'+key)
                check(0 <= gm[key] <= 1, tag+':graph_bounds:'+key)
            for key in ('E_A','E_G','I','E_A_minus_E_G','E_G_minus_E_A'):
                close(cross[key+'_sum'], sum(z['crosslayer'][key+'_sum'] for z in g['blocks']), tag+':graph_sum:'+key)
                close(cross[key+'_frame_mean'], cross[key+'_sum']/300, tag+':graph_mean:'+key)
            check(cross['E_A_sum']-cross['I_sum'] == cross['E_A_minus_E_G_sum'] and cross['E_G_sum']-cross['I_sum'] == cross['E_G_minus_E_A_sum'], tag+':graph_edge_identity')
            close(2*cross['E_A_sum']/(600*300), b['run_mean']['aromatic_partner_degree_all_peptides'], tag+':cross_U')
            close(2*cross['E_G_sum']/(600*300), cross['association_partner_degree_2EG_over_N_frame_mean'], tag+':cross_degree')
            close(cross['d_all_nm_frame_mean'], b['run_mean']['distance_mean_nm'], tag+':cross_d')
            check(r['start_ns_first'] == start and r['start_ns_last'] == start+199 and r['n_starts_declared'] == 200 and set(r['lags']) == {'1','3','10','30','100'}, tag+':R_origins')
            for tau, lag in r['lags'].items():
                rt = tag+':R'+tau
                check(lag['tau_ns'] == int(tau) and lag['end_ns_last'] == start+199+int(tau) and lag['n_starts_grid_intact'] == 200, rt+':time')
                check(len(lag['blocks']) == 6 and all(z['status'] == 'not_applicable' and z['n_starts'] == 0 for z in lag['blocks'][4:]), rt+':empty_blocks')
                for measure in ('R','C_grid','R_shared'):
                    acc = lag[measure]; audit_acc(acc, 200, rt+':'+measure)
                    blocks = [z[measure] for z in lag['blocks'][:4]]
                    for k, z in enumerate(blocks): audit_acc(z, 50, rt+':'+measure+':block'+str(k))
                    for key in ('valid_starts','valid_peptide_starts','sum_numerator','sum_initial'):
                        check(acc[key] == sum(z[key] for z in blocks), rt+':'+measure+':blocksum:'+key)
                    close(acc['main_start_equal_mean'], sum(z['main_start_equal_mean']*z['valid_starts'] for z in blocks)/acc['valid_starts'], rt+':'+measure+':blockmean')
                check(lag['C_grid']['sum_numerator'] <= lag['R']['sum_numerator'] and lag['C_grid']['main_start_equal_mean'] <= lag['R']['main_start_equal_mean'], rt+':C_le_R')
                if tau == '1': check(lag['R'] == lag['C_grid'], rt+':R_equals_C')
                for key in ('valid_peptide_starts','sum_numerator','sum_initial'):
                    check(lag['R'][key] == sum(z[key] for z in lag['R_by_initial_partner_count'].values()), rt+':strata_sum:'+key)
            vals = {k: b['run_mean'][v] for k,v in METRIC_BASE.items()}
            vals.update({k: c['run_mean'][field+'_all_peptide_frame_equal_mean'] for k,field in zip(('nW','nF','I_site'),COUNT[:3])})
            vals.update(degree=cross['association_partner_degree_2EG_over_N_frame_mean'], LCC=gm['largest_component_fraction_mean'], P=gm['P_fraction'])
            vals.update({f'R{tau}': r['lags'][str(tau)]['R']['main_start_equal_mean'] for tau in (1,3,10,30,100)})
            record['windows'][w] = vals
        runs[rid] = record
    cache_audit = audit_caches()
    tables = {}
    for w in WINDOWS:
        tables[w] = {}
        for metric in runs[RUNS[0]]['windows'][w]:
            vals = {s+'_'+a:[runs[f'{s}_r{r}_{a}']['windows'][w][metric] for r in (1,2,3)] for s in ('WDF','WFD') for a in ('A','OFF')}
            effects = {s:[o-a for o,a in zip(vals[s+'_OFF'], vals[s+'_A'])] for s in ('WDF','WFD')}
            contrasts = {a:[f-d for f,d in itertools.product(vals['WFD_'+a], vals['WDF_'+a])] for a in ('A','OFF')}
            did = [f-d for f,d in itertools.product(effects['WFD'],effects['WDF'])]
            tables[w][metric] = {'groups': {k:summary(v) for k,v in vals.items()},
                'paired_member_OFF_minus_A': {k:summary(v) for k,v in effects.items()},
                'permutation_WFD_minus_WDF': {k:{**summary(v),'range_status':sign_range(v)} for k,v in contrasts.items()},
                'contrast_change': {**summary(did),'range_status':sign_range(did)}}
    result = {'schema':'G6-independent-small-audit-v1', 'UTC':datetime.now(timezone.utc).isoformat(),
        'status':'PASS_FIXED_SAMPLE_SMALL_ARITHMETIC' if not failures else 'FAIL',
        'checks':nchecks,'failures':failures,'run_count':len(runs),'reader_imported':False,
        'raw_trajectories_read':False,'equilibrium_sampling_assessed':False,'AA_CG_compatibility':'NOT_APPLICABLE',
        'scope':'Small SHA/source identities; complete time and block grids; count and graph invariants; independent aggregate arithmetic and paired effects. Raw-coordinate/cache audit is separate.',
        'contrast_rule':'Within-member OFF-A paired by r1-r3. WFD and WDF starts are not paired: ranges use all 3x3 cross-member differences, not 9 independent replicates.',
        'analysis_unit':'run; two overlapping windows and six blocks are not independent repetitions',
        'source_sha256':{'read_g6.py':sha(BASE/'read_g6.py'),'READ_BEFORE.md':sha(BASE/'READ_BEFORE.md'),'COLLECTED/RESULTS.json':sha(BASE/'COLLECTED'/'RESULTS.json')},
        'cache_audit':cache_audit,
        'runs':runs,'tables':tables}
    (HERE/'independent_small_audit.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':result['status'],'checks':nchecks,'failures':failures},ensure_ascii=False))
    if failures: raise SystemExit(1)


if __name__ == '__main__':
    main()
