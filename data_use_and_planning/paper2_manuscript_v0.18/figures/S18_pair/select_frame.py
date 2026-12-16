"""One fixed frame; writes deterministic heavy-atom PDBs and role masks, not population data."""
import hashlib, json, re, sys
from pathlib import Path
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

OUT=Path(__file__).resolve().parent
ROOT=Path("<project>/peptide_martini/experiment_results/extension2/document_reading/paper2_derived")
PACK=ROOT/"KW_PRODUCTION_20261130"
RD=PACK/"readout_preparation/READ_20261202_FROZEN_BATCH"
RUNTIME=PACK/"readout_preparation/verified_batch_runtime"
sys.path.insert(0,str(RUNTIME))
import run_kw_frozen_batch as api
from frame_layout_candidate import masks_from_positions
from window_counts_candidate import frame_masks
from xtc_grid_candidate import verify_site_order

def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def save(name,data): (OUT/name).write_text(json.dumps(data,indent=2)+"\n")
def unit(v):
    assert np.linalg.norm(v)>1e-7
    return v/np.linalg.norm(v)

def main():
    auditfile=RD/"INPUT_AUDIT.json"
    assert digest(auditfile)=="d024bd191019d329d851d4f392e2e18518467346ab18bd454e51d356874c1b17"
    audit=json.loads(auditfile.read_bytes())
    for f,h in audit["program_sha256"].items(): assert digest(RUNTIME/f)==h
    rid="kwci__K24W08__AA_F__SHORT__A__p1"
    binding=audit["input_streams"][rid]
    xtc=PACK/"collected/AA_F__A__p1_20261202T0228Z/short/md.xtc"
    assert digest(xtc)==binding["xtc_sha"]
    af=ROOT/"KW_PREFLIGHT_20261129/accept_preflight.py"
    receipt=json.loads((PACK/"results/ACCEPTANCE_AA_F__A__p1.json").read_bytes())
    assert digest(af)==receipt["identity"]["preflight_program_sha256"]
    import importlib.util
    spec=importlib.util.spec_from_file_location("accepted_adapter",af)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    reader,ids=mod.reader_for("AA_F");verify_site_order(reader,ids)
    with XTCFile(str(xtc),"r") as dec:
        dec.seek(16000);fr=dec.read()
        assert abs(fr.time-160000)<.001 and fr.step==80000000
        box=np.diag(fr.box).copy().astype(float);assert np.allclose(fr.box,np.diag(box),atol=1e-6)
        whole,beads,_=reader.mapped_frame(np.asarray(fr.x,dtype=float),box)
    selected=beads["M3"][np.arange(32)[:,None],ids]
    masks=frame_masks(np.asarray(reader.site_values(selected.reshape(-1,3),box,"M3",.60)[1]))[:24,24:]
    assert np.array_equal(masks,masks_from_positions(selected,box,cutoff=.60))
    center,_=reader.rings(whole); meta={}
    for role,codes in {"strict":(5,10),"three":(7,11,13,14)}.items():
        pairs=np.argwhere(np.isin(masks,codes))
        if not len(pairs):meta[role]=None;continue
        i,j=map(int,pairs[0]); mask=int(masks[i,j]);j+=24
        # Choose nearest inter-molecular site bead pair's image once for the whole WKW.
        raw=selected[j][None,:,:]-selected[i][:,None,:]
        shifts=-box*np.rint(raw/box)
        closest=np.unravel_index(np.linalg.norm(raw+shifts,axis=2).argmin(),(10,10))
        sh=shifts[closest]; h=np.linalg.norm(raw+sh,axis=2).reshape(2,5,2,5).min(axis=(1,3))
        assert sum(1<<(2*x+y) for x in range(2) for y in range(2) if h[x,y]<=.60)==mask
        cent=np.array([center[i],center[j]+sh]);axis=unit(cent[0,1]-cent[0,0])
        v=cent[1].mean(0)-cent[0].mean(0);up=unit(v-v.dot(axis)*axis);depth=np.cross(axis,up)
        basis=np.stack([axis,up,depth],axis=1);origin=cent.mean(axis=(0,1))
        convert=lambda x:(x-origin)@basis*10.
        pdb=[];links=[];serial=0;extent=0.
        for chain,idx,delta in (("A",i,0),("B",j,sh)):
            nums={}
            for ai,at in enumerate(reader.native[idx]):
                name=at["name"]; el=re.sub("[^A-Z]","",name)[0]
                if el=="H":continue
                assert el in ("C","N","O")
                r=at["resid"];res=("LYS" if reader.species[idx][r-1]=="K" else "TRP")
                xyz=convert(whole[idx][ai]+delta);extent=max(extent,np.max(np.abs(xyz)))
                serial+=1;nums[ai+1]=serial
                pdb.append(f"ATOM  {serial:5d} {name:>4s} {res:>3s} {chain}{r:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.:6.2f}{0.:6.2f}          {el:>2s}")
            pdb.append("TER")
            for a,b in reader.edges[idx]:
                if a in nums and b in nums:links.append(f"CONECT{nums[a]:5d}{nums[b]:5d}")
        (OUT/(role+".pdb")).write_text("\n".join(pdb+links+["END"])+"\n")
        meta[role]=dict(X_peptide=i+1,Y_peptide=j+1,mask=mask,
            ring_centers_angstrom=convert(cent).tolist(),display_shift_nm=sh.tolist(),
            direct_mapped_bead_min_nm=h.tolist(),half_extent_angstrom=float(extent))
    save("SELECTION_RESULT.json",dict(run=rid,time_ps=160000,step=80000000,coordinate_unit="nm at input; angstrom in PDB",
            box_nm=box.tolist(),xtc_sha=binding["xtc_sha"],audit_sha=digest(auditfile),panels=meta))
if __name__=="__main__":main()
