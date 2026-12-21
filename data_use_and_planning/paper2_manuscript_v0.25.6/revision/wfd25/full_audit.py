"""Extend the independent implementation to all 4,200 time frames at 0.60 nm."""
from read import HERE,digest,ROOT
from audit import check
import csv,json,itertools,numpy as np
from pathlib import Path
run=json.loads((HERE/'audit/run.json').read_text())
assert digest(HERE/'audit/check.py')==run['script_sha256']
assert digest(HERE/'audit/check.tsv')==run['tsv_sha256']
check.NATIVE_TIMES=check.ALL_TIMES
for code in range(512):
    a,b=np.nonzero(np.array([(code>>i)&1 for i in range(9)]).reshape(3,3))
    u,v=check.full_graph(np.zeros_like(a),np.ones_like(b),a,b)
    expect=any(x!=z and y!=t for (x,y),(z,t) in itertools.combinations(zip(a,b),2))
    assert len(u)==int(expect)
fields='nW nF I U L_ar L_all'.split()
src=HERE/'readout/frames.tsv'
with src.open() as fp:
    main={(r['model'],int(r['start']),r['arm'],int(r['t_ps'])):tuple(int(r[x]) for x in fields)
          for r in csv.DictReader(fp,delimiter='\t') if float(r['r_nm'])==.60}
assert len(main)==4200
for meta in run['inputs']:
    path=Path(meta['path'])
    assert digest(path)==meta['sha256']
    native=path.suffix=='.xtc'
    start,arm=path.stem.split('_')[-2:]
    seq=(check.from_xtc if native else check.from_npz)(path)
    for t,*vals in seq:
        k=('native' if native else 'adapted',int(start[1:]),arm,t)
        assert main.pop(k)==tuple(vals), (k,vals)
    print(path.name,len(main),flush=True)
assert not main
summary=dict(status='passed',frames=4200,values=25200,fields=fields,threshold_nm=.60,
             shared_input=True,bipartite_tests=512,primary_data_sha256=digest(src),
             audit_script_sha256=run['script_sha256'],extension_sha256=digest(Path(__file__)))
(HERE/'audit/full.json').write_text(json.dumps(summary,indent=2)+'\n')
