"""Rebuild Tables S101a,b from the paired WFD series and integer probe counts."""
from collections import defaultdict
from pathlib import Path
from statistics import mean,stdev
from math import sqrt
import csv

def read(file):
    with (Path(__file__).resolve().parent/'source/rev291'/file).open() as h:
        return list(csv.DictReader(h,delimiter='\t'))

def num(x,d=3):
    return f'{x:+.{d}f}'.replace('-','−')

def interval(x,d=3):
    assert len(x)==6
    m=mean(x)
    r=2.570581835636314*stdev(x)/sqrt(6)
    return f'{num(m,d)} [{num(m-r,d)}, {num(m+r,d)}]'

def table(rows):
    return '\n'.join('| '+' | '.join(x)+' |' for x in [rows[0],['---']+['---:']*(len(rows[0])-1)]+rows[1:])

def levels():
    agg=defaultdict(list)
    for r in read('frames.tsv'):
        j=int(r['j'])
        assert int(r['ps'])==50500+10000*j
        n,s,a,e=(int(r[x]) for x in ['n','self_open','all_open','extra_blocked'])
        assert n==230400 and 0<=a<=s<=n and s==a+e
        for window in ('all','j_odd' if j%2 else 'j_even'):
            agg[r['arm'],r['probe'],float(r['cut_nm']),window].append((j,n,s,a,e))
    out={}
    for r in read('arms.tsv'):
        key=r['arm'],r['probe'],float(r['cut_nm']),r['window']
        data=agg.pop(key)
        assert sorted(x[0] for x in data)==[j for j in range(30) if r['window']=='all' or j%2==int(r['window']=='j_odd')]
        _,n,s,a,e=map(sum,zip(*data))
        y=[100*s/n,100*e/n,100*a/n,100*e/s]
        assert all(abs(v-float(r[q]))<1e-9 for v,q in zip(y,'SEA'))
        if r['window']=='all':
            out[key[:3]]=y
    assert not agg and len(out)==144
    return out

def blocks():
    z=levels()
    x={(r['contrast'],int(r['packing'])):r for r in read('crossed.tsv')}
    evt={(r['target_nm'],int(r['packing'])):r for r in read('S89c.tsv')}
    assert len(x)==24 and len(evt)==12
    probes=[['Contrast','Probe','Gap (nm)','ΔS','ΔE','ΔA','ΔB [95% CI]','B rose']]
    ids=range(1,7)
    for tag,lo,hi in [('RF','F25','F5'),('RN','N25','N5'),('D25','F25','N25'),('D5','F5','N5')]:
        for probe in ['WFD','bead']:
            for gap in [.40,.35,.45]:
                paired=[]
                for i in ids:
                    a,b=[z[f's{i}_k{q[1:]}_{q[0]}',probe,gap] for q in [lo,hi]]
                    diff=[v-u for u,v in zip(a,b)]
                    if probe=='WFD' and gap==.40:
                        row=x[tag,i]
                        assert (row['first'],row['second'])==(lo,hi)
                        assert all(abs(v-float(row[q]))<1e-9 for v,q in zip(diff,['S','E','A','blocked_given_clear_pp']))
                    paired.append(diff)
                s,e,a,b=list(zip(*paired))
                if tag in ('RF','RN'):
                    assert min(s)>0 and min(b)>0 and max(a)<0
                probes.append([hi+'−'+lo,probe,f'{gap:.2f}',num(mean(s)),num(mean(e)),num(mean(a)),interval(b),str(sum(v>0 for v in b))+'/6'])
    responses=[['Target (nm)','Measure','Change [95% CI]','Increased','Leave-one-out means']]
    def result(t,l,v,d=2):
        loo=[mean(v[:i]+v[i+1:]) for i in range(6)]
        responses.append([t,l,interval(v,d),str(sum(u>0 for u in v))+'/6',num(min(loo),d)+' to '+num(max(loo),d)])
    for q in 'UIAG':
        result('Both',q,[mean(float(x[t,i][q]) for t in ['RN','RF']) for i in ids],2 if q=='G' else 3)
    for target,tag in [('0.95','RF'),('0.80','RN')]:
        result(target,'G',[float(x[tag,i]['G']) for i in ids])
        for k,l in [('full','Post-contact'),('matched','Late entry')]:
            result(target,l,[float(evt[target,i][k]) for i in ids])
    return '\n\n'.join([
        'For each run we pooled the trial counts across the 30 snapshots. Of the trials that cleared the target, neighbors blocked B = 100 E/S percent. Thus A = S(1 − B/100). A decrease in E can reflect a smaller pool of eligible trials even when neighbors block a larger fraction of that pool.',
        '**Table S101a. Obstruction among paths that clear the target.** Differences in pp. Gap is the exclusion distance. The main probe is rigid WFD at 0.40 nm. Each row compares the same six packings. The last column counts positive paired changes in B.',
        table(probes),
        'Weakening the torsion raised S and B and lowered A in every packing at both distances for both probes and all three gaps. Shortening the target separation at 25 kJ/mol gave opposite mean changes in B for some combinations of probe and gap. These sensitivity checks use the same coordinates.',
        '**Table S101b. Responses to a weaker torsion at fixed target separation.** Changes are 5 minus 25 kJ/mol. For the exploratory averages labeled Both, we first averaged the two target-specific changes within each packing. U and I are partners per peptide. Other changes are in pp. Post-contact and late entry follow Table S89c. The final column gives the range of means after omitting each packing in turn.',
        table(responses)])
if __name__=='__main__':
    print(blocks())
