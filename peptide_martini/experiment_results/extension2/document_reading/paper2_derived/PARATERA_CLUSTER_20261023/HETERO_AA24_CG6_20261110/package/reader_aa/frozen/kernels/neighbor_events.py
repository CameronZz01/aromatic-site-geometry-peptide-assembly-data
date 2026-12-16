"""Saved integer aromatic-residue keys -> bounded identity endpoint events.

No trajectories, MD, clustering or sampling upgrades. uint32 masks retain
molecule IDs and sampled original keys retain both aromatic residue slots.
"""
import argparse
import datetime as dt
import fcntl
import hashlib
import json
import os
from pathlib import Path
import time
import numpy as np

HERE=Path(__file__).resolve().parent
N=32
LAGS_PS=(1000,10000)
WINDOWS={"main":(10000.,300000.,True),"half_1":(10000.,155000.,False),"half_2":(155000.,300000.,True)}
COUNT_FIELDS=("n1","n2","I_site","U","A","O")
EVENT_FIELDS=("old","new_total","retained","gained","lost","R","LENS","J")


def now():return dt.datetime.now(dt.timezone.utc).isoformat()
def need(ok,why):
    if not ok:raise ValueError(why)
def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(8*1024**2),b""):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(Path(p).read_text())
def save(p,v):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+".tmp");tmp.write_text(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+"\n");tmp.replace(p)
def pin(p,d):need(sha(p)==d,"source_changed:"+str(p))


def from_keys(keys,n=N):
    keys=np.asarray(keys,dtype=np.int64)
    need(keys.ndim==1 and len(np.unique(keys))==len(keys),"keys_not_unique_1d")
    left,right=keys//(2*n),keys%(2*n)
    need(((left>=0)&(right<2*n)&(left<right)).all(),"noncanonical_residue_keys")
    a,b=left//2,right//2
    need((a!=b).all(),"intramolecular_key")
    masks=np.zeros((n,2),dtype=np.uint32)
    for l,r,i,j in zip(left,right,a,b):
        masks[i,l%2]|=np.uint32(1)<<np.uint32(j)
        masks[j,r%2]|=np.uint32(1)<<np.uint32(i)
    bits=((masks[:,:,None]>>np.arange(n,dtype=np.uint32))&1).astype(bool)
    n1,n2=bits[:,0].sum(-1),bits[:,1].sum(-1)
    shared=(bits[:,0]&bits[:,1]).sum(-1);union=(bits[:,0]|bits[:,1]).sum(-1)
    incident=np.bincount(np.concatenate((a,b)),minlength=n)
    o=np.divide(shared,union,out=np.full(n,np.nan),where=union>0)
    return masks,np.column_stack((n1,n2,shared,union,incident,o))


def equal_defined(values):
    finite=np.isfinite(values)
    count=finite.sum(axis=1)
    per_frame=np.divide(np.nansum(values,axis=1),count,out=np.full(len(values),np.nan),where=count>0)
    good=np.isfinite(per_frame)
    return {"equal_frame_mean":float(per_frame[good].mean()) if good.any() else None,
            "defined_target_pairs":int(finite.sum()),"all_target_pairs":int(values.size),
            "defined_time_pairs":int(good.sum()),"all_time_pairs":len(values)}


def events(masks,time_ps):
    need(masks.shape==(len(time_ps),N,2),"mask_dimensions")
    bit=((masks[:,:,:,None]>>np.arange(N,dtype=np.uint32))&1).astype(bool)
    diagonal=np.arange(N)
    need(not bit[:,diagonal,:,diagonal].any(),"self_partner")
    state=(bit[:,:,0].astype(np.uint8)+2*bit[:,:,1].astype(np.uint8))
    state=np.array([0,1,3,2],dtype=np.uint8)[state]
    neighborhoods={"site1":bit[:,:,0],"site2":bit[:,:,1],"union":bit.any(axis=2)}
    output={};report={}
    for lag_ps in LAGS_PS:
        step=lag_ps//100
        t0,t1=time_ps[:-step],time_ps[step:]
        need(np.array_equal(t1-t0,np.full(len(t0),lag_ps)),"lag_grid")
        tag=f"tau{lag_ps}ps"
        output[tag+"__time_old_ps"]=t0;output[tag+"__time_new_ps"]=t1
        codes=state[:-step]*4+state[step:]
        offdiag=~np.eye(N,dtype=bool)
        codes=codes[:,offdiag].astype(np.int64)
        labels=codes+np.arange(len(codes))[:,None]*16
        transitions=np.bincount(labels.ravel(),minlength=len(codes)*16).reshape(-1,4,4)
        need(np.array_equal(transitions.sum(axis=(1,2)),np.full(len(t0),N*(N-1))),"transition_conservation")
        output[tag+"__state_transitions"]=transitions
        report[tag]={}
        for role,neighbors in neighborhoods.items():
            old,new=neighbors[:-step],neighbors[step:]
            oldn,newn=old.sum(-1),new.sum(-1)
            keep=(old&new).sum(-1);gained=(~old&new).sum(-1);lost=(old&~new).sum(-1)
            need(np.array_equal(oldn,keep+lost) and np.array_equal(newn,keep+gained),"event_conservation")
            R=np.divide(keep,oldn,out=np.full(oldn.shape,np.nan),where=oldn>0)
            den=oldn+newn
            lens=np.divide(lost+gained,den,out=np.full(den.shape,np.nan),where=den>0)
            jd=den-keep
            j=np.divide(keep,jd,out=np.full(jd.shape,np.nan),where=jd>0)
            finite=den>0
            need(np.allclose(lens[finite],(1-j[finite])/(1+j[finite]),rtol=0,atol=1e-15),"LENS_J_identity")
            a=np.stack((oldn,newn,keep,gained,lost,R,lens,j),axis=-1)
            output[tag+"__"+role+"__events"]=a
            by_window={}
            for window,(lo,hi,inclusive) in WINDOWS.items():
                selected=(t0>=lo)&((t1<=hi) if inclusive else (t1<hi))
                z=a[selected]
                by_window[window]={"time_pairs":int(selected.sum()),"metrics":{field:equal_defined(z[:,:,i]) for i,field in enumerate(EVENT_FIELDS)}}
                if role=="union":
                    by_window[window]["state_transition_counts"]=transitions[selected].sum(axis=0).tolist()
            report[tag][role]=by_window
    return output,report


def initialize():
    source=HERE.parent/"G4_CHEMICAL_CONDITIONAL_20261028"
    contract=read(source/"SOURCE_CONTRACT.json")
    need(len(contract["runs"])==24,"source24")
    p=HERE/"SOURCE_CONTRACT.json"
    if p.exists():need(p.read_bytes()==(source/p.name).read_bytes(),"contract_copy_drift")
    else:p.write_bytes((source/p.name).read_bytes())
    indexes={}
    for r in contract["runs"]:
        old=read(source/"runs"/r["run_id"]/"RUN_CONDITIONAL.json")
        need(old["run"]["run_id"]==r["run_id"] and old["arrays_subdir"]==r["arrays_subdir"],"prior_index_identity")
        indexes[r["run_id"]]=old["source_index_sha256"]
    lock={"UTC_before_new_result":now(),"post_hoc":True,"reading_note_sha256":sha(HERE/"READING_NOTE.md"),
          "contract_sha256":sha(p),"source_index_sha256":indexes,"script_sha256":sha(__file__),
          "mapping":"M3","cutoff_nm":0.60,"sample_interval_ps":100,"lags_ps":list(LAGS_PS)}
    need(not (HERE/"INPUT_LOCK.json").exists(),"lock_exists")
    save(HERE/"INPUT_LOCK.json",lock)
    print(json.dumps({"locked":True,"runs":24,"read_MD":False}))


def one_run(row,lock):
    start=time.perf_counter();root=Path(row["remote_run_directory"]);arrays=root/row["arrays_subdir"]
    indexpath=arrays/"READ_RESULT.json";pin(indexpath,lock["source_index_sha256"][row["run_id"]]);idx=read(indexpath)
    need(idx["source_identity"]==row["source_identity"] and idx["transport_complete"] and idx["selected_frames"]==29001,"source_index")
    for name,d in row["small_sha256"].items():pin(root/"SCIENCE/SMALL_RESULTS"/name,d)
    times=[];masklist=[];geom=[];chem=[];keylist=[];keyoffset=[0];reference=[];maxerror=0.;nchunk=0;totalbytes=0
    for ch in idx["chunks"]:
        p=arrays/ch["path"];need(p.parent==arrays,"chunk_path");pin(p,ch["sha256"]);totalbytes+=p.stat().st_size
        with np.load(p,allow_pickle=False) as z:
            ts=z["time_ps"]
            need(ts[0]==ch["first_time_ps"] and ts[-1]==ch["last_time_ps"] and len(ts)==ch["frames"],"chunk_times")
            chosen=np.flatnonzero(((ts-10000)%100)==0)
            offsets=z["M3_r0p60_residue_key_offsets"];keys=z["M3_r0p60_residue_keys"]
            source=z["M3_r0p60_sites"]
            for k in chosen:
                rawkeys=keys[offsets[k]:offsets[k+1]]
                masks,values=from_keys(rawkeys)
                expect=source[k,:,:6]
                need(np.array_equal(values[:,:5],expect[:,:5]),"sample_count_regression")
                need(np.array_equal(np.isfinite(values[:,5]),np.isfinite(expect[:,5])),"sample_O_coverage")
                diff=np.nanmax(np.abs(values[:,5]-expect[:,5])) if np.isfinite(values[:,5]).any() else 0.
                maxerror=max(maxerror,float(diff));need(diff<1e-12,"sample_O_regression")
                times.append(float(ts[k]));masklist.append(masks);geom.append(z["M3_geometry"][k]);chem.append(z["chemical"][k]);reference.append(expect)
                keylist.append(rawkeys.copy());keyoffset.append(keyoffset[-1]+len(rawkeys))
        nchunk+=1
        if nchunk%100==0:print(json.dumps({"UTC":now(),"run":row["run_id"],"chunks":nchunk}),flush=True)
    times=np.asarray(times);masks=np.asarray(masklist,dtype=np.uint32)
    need(np.array_equal(times,np.arange(10000.,300001.,100.)),"full_sample_grid")
    event_arrays,report=events(masks,times)
    out=HERE/"runs"/row["run_id"];out.mkdir(parents=True,exist_ok=True)
    payload={"time_ps":times,"partner_masks":masks,"M3_geometry":np.asarray(geom),"chemical_geometry":np.asarray(chem),
             "source_sites_six_fields":np.asarray(reference),"residue_keys":np.concatenate(keylist),"residue_key_offsets":np.asarray(keyoffset,dtype=np.int64),**event_arrays}
    with (out/"SAMPLED_EVENTS.npz.tmp").open("wb") as f:np.savez_compressed(f,**payload)
    (out/"SAMPLED_EVENTS.npz.tmp").replace(out/"SAMPLED_EVENTS.npz")
    pin(indexpath,lock["source_index_sha256"][row["run_id"]])
    result={"UTC":now(),"status":"COMPUTED_CANDIDATE_NOT_ROOT_ACCEPTED","run":{k:row[k] for k in ("run_id","sequence","aa_model","batch","packing_id")},
            "source_index_sha256":lock["source_index_sha256"][row["run_id"]],"arrays_subdir":row["arrays_subdir"],
            "source_contract_sha256":lock["contract_sha256"],"reading_note_sha256":lock["reading_note_sha256"],
            "checked_sample_frames":len(times),"checked_sample_target_frames":len(times)*N,"sample_count_regression_exact":True,
            "sample_O_max_error":maxerror,"chunk_count":nchunk,"compressed_bytes_read":totalbytes,
            "sampled_payload_sha256":sha(out/"SAMPLED_EVENTS.npz"),"window_lag_reports":report,
            "event_fields":list(EVENT_FIELDS),"state_order":["none","site1_only","shared","site2_only"],
            "elapsed_seconds":time.perf_counter()-start,"XTC_read":False,"MD_started":False,
            "sampling_status":"NOT_ASSESSED","AA_CG_compatibility":"UNKNOWN","ROOT_acceptance":False}
    save(out/"RUN_EVENTS.json",result);return result


def consume():
    lock=read(HERE/"INPUT_LOCK.json");pin(HERE/"READING_NOTE.md",lock["reading_note_sha256"]);pin(HERE/"SOURCE_CONTRACT.json",lock["contract_sha256"]);pin(__file__,lock["script_sha256"])
    contract=read(HERE/"SOURCE_CONTRACT.json")
    with (HERE/".consumer.lock").open("a") as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        save(HERE/"RUNNING.json",{"UTC":now(),"pid":os.getpid(),"CPU":1,"nice":19,"runs":24})
        for row in contract["runs"]:
            out=HERE/"runs"/row["run_id"]/"RUN_EVENTS.json"
            if out.exists():
                r=read(out);pin(out.with_name("SAMPLED_EVENTS.npz"),r["sampled_payload_sha256"]);continue
            try:r=one_run(row,lock)
            except Exception as e:
                save(HERE/"ERROR.json",{"UTC":now(),"run_id":row["run_id"],"error":str(e)});raise
            print(json.dumps({"complete":row["run_id"],"seconds":r["elapsed_seconds"]}),flush=True)
        save(HERE/"CONSUMPTION_COMPLETE.json",{"UTC":now(),"runs":24,"ROOT_acceptance":False,"XTC_read":False,"MD_started":False})


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=("initialize","consume"));a=p.parse_args()
    {"initialize":initialize,"consume":consume}[a.mode]()
