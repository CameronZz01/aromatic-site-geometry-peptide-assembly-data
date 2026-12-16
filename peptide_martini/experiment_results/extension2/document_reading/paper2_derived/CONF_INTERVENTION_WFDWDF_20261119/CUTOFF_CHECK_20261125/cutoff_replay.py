#!/usr/bin/env python3
"""Offline CI-24 replay. No download, submission or partial scientific results."""
import argparse
import hashlib
import importlib.util
import json
import statistics
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
CI = Path(__file__).resolve().parents[1]
G = CI.parent / 'GEOMETRIC_OPPORTUNITY_20261124'
COL = CI / 'production/DEPLOY/POSTREAD_COLLECTED_20261124/collected'
REG = CI / 'readout/READ_20261124/direction/PER_RUN.json'
STARTS = [b + '__p' + str(p) for b in 'AB' for p in (1, 2, 3)]
CUTS = (0.55, 0.60, 0.65)
WINS = {'main': (10000, 299000), 'main_shift300': (310000, 599000)}
CLASS = {'E1': (1, 2, 4, 8), 'FOCAL2': (5, 10), 'PARTNER2': (3, 12),
         'SAME': (9,), 'CROSS': (6,), 'E3': (7, 11, 13, 14), 'E4': (15,)}


def must(ok, why):
    if not ok:
        raise ValueError(why)


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load(p):
    return json.loads(p.read_text())


def rid(c, a, s):
    return f'ciaa__X24Y08__{c}__{a}__{s}'


def inventory(extra):
    inv = G / 'SOURCE_INVENTORY.json'
    must(sha(inv) == '6e2533d245fd8b4d6bb7f6d730c213f46dc80d6478a49db0604b1910b40e044b', 'inventory identity')
    must(sha(REG) == '9ec834778ef241b5d919ecca9c7207dfacfa5f4ef53112a729a743795551d67c', 'accepted PER_RUN identity')
    records = {r['run_id']: r for r in load(inv)['records'] if r['group'] == 'CI'}
    reg = load(REG)['runs']
    expected = {rid(c, a, s) for c in ('AA_C','AA_F') for a in ('NEAR','FAR') for s in STARTS}
    must(set(records) == set(reg) == expected, 'full population of 24 distinct recognized runs required')
    rows = {}
    for name, r in records.items():
        sci = COL / name / 'SCIENCE'
        must(sha(sci/'IDENTITY.json') == r['identity_json_sha256'], 'identity ' + name)
        d = load(sci/'IDENTITY.json')
        gro = CI / 'parents' / reg[name]['parent_run_id'] / 'npt.gro'
        must(sha(gro) == d['inputs']['label_gro']['sha256'], 'parent labels')
        entry = d['inputs']['xtc'][0]
        must(len(d['inputs']['xtc']) == 1 and entry == r['xtc_expected'] and d['run_id'] == name, 'trajectory identity')
        must(d['arrays_sha256']['SITE_FRAMES_100PS.npz'] == reg[name]['sites_sha256'], 'cache binding')
        loc = next((p for root in [*extra, G/'cache', G/'adequacy/cache'] if
                    (p := root/name/'md.xtc').is_file() and p.stat().st_size == entry['bytes']), None)
        rows[name] = (d, gro, sci/'SITE_FRAMES_100PS.npz', loc, reg[name])
    return rows


def hist(keys):
    k = np.asarray(keys, dtype=np.int64)
    i, j = k//64, k%64
    must(np.all((i < j) & (i//2 < j//2) & (i >= 0) & (j < 64)) and len(np.unique(k)) == len(k), 'malformed residue keys')
    h = (i < 48) & (j >= 48)
    m = np.zeros(192, dtype='uint8')
    np.bitwise_or.at(m, 8*(i[h]//2)+(j[h]//2-24), (1 << (2*(i[h]%2)+j[h]%2)).astype('uint8'))
    return np.bincount(m, minlength=16)


def summarize(h):
    n = int(sum(h[1:]))
    must(n > 0, 'zero contacts: do not silently omit')
    counts = {k:int(sum(h[i] for i in masks)) for k,masks in CLASS.items()}
    return dict(contact_pairs=n, possible_pair_frames=int(sum(h)), hist16=h.tolist(), classes=counts,
                delta=(counts['PARTNER2']-counts['FOCAL2'])/n,
                M=sum(counts[k] for k in ('SAME','CROSS','E3','E4'))/n)


def modules():
    spec = importlib.util.spec_from_file_location('legacy_extract_ci', G/'extract_geometry.py')
    e = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(e)
    return e.frozen_modules_cached()


def replay(name, row, smoke):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    d, gro, site, xtc, reg = row
    H, raw = modules()
    must(sha(xtc) == d['inputs']['xtc'][0]['sha256'] and sha(site) == reg['sites_sha256'], 'raw/cache hash')
    reader = H.MixedFrameReader(gro, ['WFD']*24+['WDF']*8, reg['configuration'], models=('M3',))
    sels = [reader.context[s]['models']['M3']['select'] for s in reader.species]
    totals = {w:{c:np.zeros(16,dtype=np.int64) for c in CUTS} for w in WINS}
    seen = {w:0 for w in WINS}
    with np.load(site, allow_pickle=False) as z:
        clock, offsets, keys = (z[k] for k in ('time_ps','residue_key_offsets','residue_keys'))
        must(np.array_equal(clock, np.arange(10000,600001,100)), 'accepted time grid')
        must(str(z['run_id']) == name and str(z['label_gro_sha256']) == d['inputs']['label_gro']['sha256'] and
             str(z['xtc_sha256']) == d['inputs']['xtc'][0]['sha256'], 'cache labels')
    for t, _, f in raw.native_frames(H,np,XTCFile,[xtc],reader,10000,{}):
        if t > 599000: break
        w = next((w for w,(lo,hi) in WINS.items() if lo<=t<=hi and t%100==0),None)
        if w is None: continue
        box = raw.box_lengths(H,np,f,t)
        _, mapped, _ = reader.mapped_frame(f.x, box)
        beads = np.concatenate([mapped['M3'][i, sel] for i,sel in enumerate(sels)], axis=0)
        idx = int((t-10000)//100)
        sets = {}
        for c in ((0.60,) if smoke else CUTS):
            _, k = reader.site_values(beads,box,'M3',c)
            sets[c] = set(k.tolist())
            if c == 0.60:
                must(np.array_equal(k,keys[offsets[idx]:offsets[idx+1]]),f'0.60 residue-key mismatch {name} {t}')
            totals[w][c] += hist(k)
        seen[w] += 1
        if smoke: return {'run':name,'time_ps':int(t),'technical_0.60_frame_key_parity':True}
        must(sets[.55] <= sets[.60] <= sets[.65], 'non-nested edges')
    must(list(seen.values()) == [2891,2891], 'complete window grids required')
    out = {}
    for w,bycut in totals.items():
        result = {f'{c:.2f}': summarize(h) for c,h in bycut.items()}
        ref = reg['windows'][w]; ctl = result['0.60']
        must(ctl['contact_pairs'] == ref['D']['X>Y'] and ctl['possible_pair_frames'] == 192*2891, '0.60 denominator')
        for k,cn in ctl['classes'].items():
            must(abs(cn-ctl['contact_pairs']*ref['q']['X>Y'][k]) < 1e-7, '0.60 class '+k)
        out[w] = result
    return out


def groups(runs):
    result={}
    for w in WINS:
        result[w] = {}
        for c in CUTS:
            key=f'{c:.2f}'
            groups={}
            for conf in ('AA_C','AA_F'):
                g={}
                for metric in ('delta','M'):
                    diffs=[runs[rid(conf,'NEAR',s)][w][key][metric]-runs[rid(conf,'FAR',s)][w][key][metric] for s in STARTS]
                    g[metric]={'near_minus_far_by_start':diffs,'mean':statistics.mean(diffs)}
                groups[conf]=g
            groups['F_minus_C_response']={m:groups['AA_F'][m]['mean']-groups['AA_C'][m]['mean'] for m in ('delta','M')}
            result[w][key]=groups
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('inventory','smoke','all','self-test'))
    p.add_argument('--cache-root',type=Path,action='append',default=[],help='directory containing <run_id>/md.xtc (repeatable)')
    p.add_argument('--output',type=Path,help='new all-24 JSON file')
    a=p.parse_args()
    if a.mode=='self-test':
        for mask in range(16):
            k=[64*(i//2)+48+i%2 for i in range(4) if mask & (1<<i)]
            got=hist(k); oracle=np.zeros(16,dtype=int); oracle[0]=191; oracle[mask]+=1
            must(np.array_equal(got,oracle),'mask orientation')
        # Both homotypic edges are excluded; each of the three mixed pairs counts once.
        mixed=hist([2, 48*64+50, 48, 112, 2*64+50, 2*64+51, 4*64+52, 4*64+53, 5*64+52])
        s=summarize(mixed)
        must(s['possible_pair_frames']==192 and s['contact_pairs']==3 and s['delta']==0
             and s['M']==1/3 and s['classes']['E3']==1,'direction, joint, denominator')
        toy={}
        for conf in ('AA_C','AA_F'):
            for arm in ('NEAR','FAR'):
                for i,start in enumerate(STARTS):
                    val=(i+1 if arm=='NEAR' else i)+(1 if conf=='AA_F' and arm=='NEAR' else 0)
                    toy[rid(conf,arm,start)]={w:{f'{c:.2f}':dict(delta=val,M=-val) for c in CUTS} for w in WINS}
        for window in groups(toy).values():
            for g in window.values():
                must(g['F_minus_C_response']=={'delta':1,'M':-1}
                     and g['AA_F']['delta']['near_minus_far_by_start']==[2]*6,'paired contrasts')
        print('PASS 16 X/Y masks; contact denominator and joint layout; both homotypic exclusions; paired contrasts')
        return
    rows=inventory(a.cache_root); missing=[n for n,r in rows.items() if r[3] is None]
    if a.mode=='inventory':
        print(json.dumps(dict(planned=len(rows),available=len(rows)-len(missing), missing=missing,
                              missing_bytes=sum(rows[n][0]['inputs']['xtc'][0]['bytes'] for n in missing)),indent=2))
        return
    if a.mode=='smoke':
        chosen=[n for n in sorted(rows) if n.endswith('__A__p1')]
        must(all(rows[n][3] for n in chosen),'technical sources unavailable')
        print(json.dumps([replay(n,rows[n],True) for n in chosen],indent=2))
        return
    must(not missing, f'{len(missing)} planned trajectories missing: no full/partial result written')
    must(a.output and not a.output.exists(), 'new output file required')
    runs={n:replay(n,row,False) for n,row in sorted(rows.items())}
    with a.output.open('x') as out:
        json.dump({'scope':'retrospective 24 biased runs, two windows, paired starts',
                   'cutoffs_nm':CUTS,'starts':STARTS,'runs':runs,'responses':groups(runs)},out,allow_nan=False,indent=1)


if __name__=='__main__': main()
