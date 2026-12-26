"""Coordinates (nm) and projection of Figure 4a."""
from pathlib import Path
import numpy as np
import json
ROOT = Path(__file__).resolve().parent
ASSET = ROOT/"pymol_assets"
W, H = 162,104
SCALE = 41.8
CENTER = np.array([101,52.8,0.])
TILT, YAW = -31, -35

def selected():
    d=json.loads((ASSET/'fig4a_trial.json').read_text())
    assert (d['mol'],d['neighbor_mol'],d['time_ps'],d['direction'])==(134,361,200500,42)
    tgt, off, nb, u = [np.array(d[key]) for key in ('target','relative_probe','neighbor','axis')]
    p=(d["anchor"],d["target_bead"])
    q=(d["touch_probe"],d["touch_neighbor"])
    assert p==(8,8) and q==(9,0)
    x=-u
    start=off+1.05*u
    end=off+.55*u
    y0=end[q[0]]-nb[q[1]]
    y0-=x*(x@y0)
    y0/=np.linalg.norm(y0)
    tilt,yaw=np.deg2rad([TILT,YAW])
    y=np.cos(tilt)*y0+np.sin(tilt)*np.cross(x,y0)
    x=np.cos(yaw)*x+np.sin(yaw)*np.cross(x,y)
    frame=np.column_stack((x,y,np.cross(x,y)))
    assert np.allclose(frame.T@frame,np.eye(3)) and np.isclose(np.linalg.det(frame),1)
    arr=np.array([start,end,tgt,nb])
    rotated=arr@frame
    assert np.allclose(np.linalg.norm(arr[:,None,:,:]-arr[:,:,None,:],axis=-1),
                       np.linalg.norm(rotated[:,None,:,:]-rotated[:,:,None,:],axis=-1))
    assert np.allclose(np.linalg.norm(rotated[1]-rotated[0],axis=-1),.50)
    return rotated

def project(a):
    return a*SCALE+CENTER
