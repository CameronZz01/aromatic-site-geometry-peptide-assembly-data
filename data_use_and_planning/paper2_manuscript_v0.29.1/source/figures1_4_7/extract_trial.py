"""Extract the trial of Figure 4a from the trajectories: python extract_trial.py FOLDER_OF_PROBE_PY [--write]"""
from pathlib import Path
import sys, json
import numpy as np
from scipy.spatial.transform import Rotation
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import probe as ref

def read(key,time):
    with XTCFile(str(ref.path(key)/'md.xtc'),'r') as src:
        src.seek(time//20)
        f=src.read()
        assert f.time==time and f.x.shape==(7200,3)
        return f.x.astype(float),np.diag(f.box).astype(float)

def extract():
    data={a:[read(a,50500)] for a in ref.arms_order}
    u,r=ref.patterns(data)[15]
    x,L=read('s1_k5_N',200500)
    y=ref.probe(x,L,ref.T,u,r).reshape(600,8,48,4)>=2
    assert list(y[...,2:].sum(axis=(0,1,2)))==[38185,972]
    trial=y[133]
    meta=json.loads((HERE/'pymol_assets/fig4a_rays.json').read_text())
    allowed={(b,d):bool(trial[i,d,3]) for i,b in enumerate(ref.A) for d in range(48) if trial[i,d,2]}
    assert allowed=={(a['bead_idx'],a['dir_idx']):a['survives_all'] for a in meta['rays']}
    assert len(allowed)==66 and sum(allowed.values())==3
    rng=np.random.default_rng(261219)
    for frame in range(16):
        Rotation.random(random_state=rng)
        anchors=rng.permutation(np.tile(ref.A,6))
        ids=rng.permutation(48)
        Rotation.random(48,random_state=rng)
    records=[]
    for i,j in np.argwhere(trial[:,:,2] & ~trial[:,:,3]):
        b=int(ref.A[i])
        z=x-x[133*12+b]
        z-=L*np.rint(z/L)
        orig=z.reshape(600,12,3)[133]
        offsets=np.roll(r[j],int(anchors[j]),axis=0)
        arm=ref.arms_order[ids[j]//2]
        first,L0=data[arm][0]
        native=first.reshape(600,12,3)[ids[j]%2]
        diff=native-native[anchors[j]]
        diff-=L0*np.rint(diff/L0)
        assert np.allclose(np.linalg.norm(diff,axis=1),np.linalg.norm(offsets,axis=1))
        def distance(obs):
            delta=obs[None,:,:]-offsets[:,None,:]
            a=delta@u[j]
            rho2=np.maximum(np.sum(delta**2,axis=-1)-a*a,0.)
            dmin=np.sqrt(rho2+(a-np.clip(a,.55,1.05))**2)
            enter=np.where(dmin<.4,np.minimum(1.05,a+np.sqrt(np.maximum(.16-rho2,0))),0)
            return dmin,enter
        selfmin=distance(orig)[0].min()
        assert selfmin>=.4
        others=z.reshape(600,12,3)
        idx=np.where((np.linalg.norm(others,axis=2).min(axis=1)<4.0)&(np.arange(600)!=133))[0]
        dist,enter=distance(others[idx].reshape(-1,3))
        assert (dist[int(anchors[j])].min()>=.4)==trial[i,j,1] and dist.min()<.4
        m,bb=np.unravel_index(enter.argmax(),enter.shape)
        hit=enter[m,bb]
        host=idx[bb//12]
        rec=dict(target=orig.tolist(),relative_probe=offsets.tolist(),neighbor=others[host].tolist(),
            axis=u[j].tolist(),target_bead=b,anchor=int(anchors[j]),direction=int(j),probe_arm=arm,
            probe_mol=int(ids[j]%2+1),touch_probe=int(m),touch_neighbor=int(bb%12),
            neighbor_mol=int(host+1),contact_nm=float(hit),min_target_nm=float(selfmin),
            min_anchor_others_nm=float(dist[anchors[j]].min()),min_others_nm=float(dist.min()),
            crossings=int((enter>0).sum()),mol=134,time_ps=200500,arm='s1_k5_N',seed=261219)
        records.append(rec)
    return records

if __name__=='__main__':
    records=extract()
    assert len(records)==63
    ex, = [a for a in records if a['min_anchor_others_nm'] >= .40 and
           a['crossings']==1 and .55 < a['contact_nm'] < 1.05]
    assert (ex['target_bead'],ex['direction'],ex['neighbor_mol'])==(8,42,361)
    scene = HERE/'pymol_assets/fig4a_trial.json'
    if sys.argv[2:]==['--write']:
        scene.write_text(json.dumps(ex,indent=2)+'\n')
    assert json.loads(scene.read_text()) == ex
    print('384 trials: 66 clear the target, 63 blocked, 3 still open. Verified #361.')
