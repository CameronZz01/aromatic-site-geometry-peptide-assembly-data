"""Validated grid-to-counter glue. NO path / production CLI / release credential.

The caller owns receipt verification and supplies an already bound decoder and
frozen mapping. Nothing here may be used to open an arm before whole-batch release.
"""
import numpy as np
from frame_layout_candidate import masks_from_positions
from window_counts_candidate import Window, BOUNDS, frame_masks


def check(cond, message):
    if not cond:
        raise ValueError(message)

# Independent integer rows in the two archived, cell-registered identity
# records (AA-C 6a11bd80..., AA-F 2bbdb5eb...). Do not accept ring swaps:
# those preserve M and R while swapping the reported identity of the bridge.
REGISTERED_ROWS=np.array([[4,5,6,7,8,10,11,12,13,14]]*24+
                         [[1,2,3,4,5,10,11,12,13,14]]*8)

def verify_site_order(reader,site_ids):
    a=np.asarray(site_ids)
    check(list(reader.species)==["KWW"]*24+["WKW"]*8 and a.dtype.kind in "iu" and
          np.array_equal(a,REGISTERED_ROWS), "wrong registered species or ordered ring bead identity")


def sample(decoder, reader, site_ids, t_ps):
    verify_site_order(reader,site_ids)
    decoder.seek(t_ps//10)
    fr=decoder.read()
    check(np.isfinite(fr.time) and abs(float(fr.time)-t_ps)<.001 and int(fr.step)==500*t_ps, "XTC frame time/step")
    box=np.asarray(fr.box, dtype=float)
    check(box.shape==(3,3) and np.isfinite(box).all() and np.all(np.diag(box)>1.3)
          and np.allclose(box,np.diag(np.diag(box)),rtol=0,atol=1.e-6), "unexpected box; inspect rather than ignoring tilts")
    xyz=np.asarray(fr.x, dtype=float)
    check(xyz.shape==(reader.peptide_atoms,3) and np.isfinite(xyz).all(), "peptide-only XYZ shape or coordinates")
    diag=np.diag(box)
    _,beads,_=reader.mapped_frame(xyz,diag)
    selected=beads["M3"][np.arange(32)[:,None],site_ids]
    check(selected.shape==(32,10,3), "ordered M3 sites")
    return selected, diag


def frame_keys(reader, selected, box):
    keys={}
    for cutoff in (.55,.60,.65):
        v=reader.site_values(selected.reshape(-1,3),box,"M3",cutoff)[1]
        keys[cutoff]=np.asarray(v,dtype=np.int64)
    check(set(keys[.55]) <= set(keys[.60]) <= set(keys[.65]), "cutoff nesting")
    return keys


def stream_window(decoder, reader, site_ids, name, contact_blocks):
    check(name in BOUNDS and len(decoder)==60001, "unknown window or incomplete native stream")
    check(len(contact_blocks)==6 and all(isinstance(n,int) and not isinstance(n,bool) and n>=0 for n in contact_blocks),
          "missing registered boolean block denominators")
    lo,hi=BOUNDS[name]
    counters={c:Window(name,c) for c in (.55,.60,.65)}
    for t_ps in range(lo,hi+1,100):
        selected,box=sample(decoder,reader,site_ids,t_ps)
        entries=frame_keys(reader,selected,box)
        # Independently recompute every heterotypic mask at the registered
        # cutoff, in addition to six-block parity against technical acceptance.
        expected=masks_from_positions(selected,box,cutoff=.60)
        check(np.array_equal(frame_masks(entries[.60])[:24,24:],expected), "independent heterotypic masks")
        for c in counters:
            counters[c].update(t_ps,entries[c])
    return {f"{c:.2f}":w.finish(contact_blocks if c==.60 else None) for c,w in counters.items()}
