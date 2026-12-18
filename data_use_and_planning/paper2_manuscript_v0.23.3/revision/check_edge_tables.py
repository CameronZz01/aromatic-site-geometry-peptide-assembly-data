"""Verify the SI S8 example, Table S64 and Table S65 from the 2400 independent recounts."""
from pathlib import Path
import csv, json, statistics as st
D=Path(__file__).resolve().parents[1]
T=D/'tables'/'edge_test'
m=(D/'manuscript.md').read_text()
s=(D/'supporting_information.md').read_text()
with (T/'independent.tsv').open() as f:
    rows={(x['run'],x['t_ns']):x for x in csv.DictReader(f,delimiter='\t')}
assert len(rows)==2400
with (T/'per_frame.tsv').open() as f:
    check=list(csv.DictReader(f,delimiter='\t'))
assert len(check)==2400
for x in check:
    y=rows[x['run'],x['t_ns']]
    for k in ('edges','largest','worst','sum_loss','random_loss'):
        assert float(x[k])==float(y[k])
peak=lambda x:int(x['worst'])
mean=lambda items:st.mean(peak(x) for x in items)
def installed(data):
    assert '| '+' | '.join(map(str,data))+' |' in s,data
for seq,prefix in [('WFD','WFD_r'),('KWW','KWW_slo')]:
    for arm,label in [('A','Retained'),('H','Removed')]:
        a=[x for (run,t),x in rows.items() if run.startswith(prefix) and run.endswith(arm)]
        assert len(a)==600
        random=st.mean(float(x['random_loss']) for x in a)
        high=[x for x in a if peak(x)>=8]
        installed([seq,label,sum(peak(x)>0 for x in a),len(high),f'{mean(a):.3f}',f'{random:.6f}', max(map(peak,a))])
        assert random<0.005
        if arm=='A': assert not high
        else:
            assert str(len(high))+' of 600 '+seq in m
            assert sum(int(x['largest'])<600 for x in high)==(19 if seq=='WFD' else 12)
    for i in '123':
        diffs=[]
        for lo,hi,n in [(500,700,3),(500,600,2),(600,700,2)]:
            a,h=([x for (r,t),x in rows.items() if r==prefix+i+'_'+arm and lo<float(t)<hi] for arm in 'AH')
            assert len(a)==len(h)==hi-lo
            if n==3:high=[x for x in h if peak(x)>=8]
            diffs.append(f'{mean(h)-mean(a):+.{n}f}'.replace('-','−'))
        installed([seq,i,*diffs,len(high),sum(int(x['largest'])<600 for x in high)])
assert min(peak(x) for x in rows.values() if peak(x)>2)==40
q=json.loads((T/'independent.json').read_text())
assert q['verified_counts']['bridges']==784
f=q['selected_example']
assert f['edge']==[278,416] and f['zero_based']
assert sorted(map(len,f['members']))==[253,347]
assert f['components_after_deletion']=={'515.5':[600],'517.5':[347,253]}
assert sorted(len(x['cross_edges']) for x in f['cases'])==11*[1]+3*[2]
assert f['cases'][0]['cross_edges']==[[36,416],[278,416]]
assert f['cases'][1]['cross_edges']==[[278,416]]
assert [int(rows['WFD_r2_H',str(t)]['edges']) for t in [515.5,517.5]]==[2183,2179]
assert 'SI Figure S8' in m and 'SI Tables S63–S65' in m and '**Figure S8.' in s
print('PASS: S8, S64, S65, main-text counts; all frames recounted independently')
