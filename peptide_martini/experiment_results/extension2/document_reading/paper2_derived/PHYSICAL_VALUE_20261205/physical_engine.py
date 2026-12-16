"""Local, staged physical-value runner. No credentials, scheduler, signing, or automatic retries."""
import argparse
import hashlib
import io
import json
import os
import shutil
import signal
import sys
import tempfile
import time
from pathlib import Path

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"  # set before scientific imports in this CLI process
sys.dont_write_bytecode=True

from physical_gate import HERE, ROOT, canonical, inv, json_doc, need, checked_bundle, review_permission, review_bundle, stamp, trusted


class RunDir:
    """Exclusive, never overwrite. Any incomplete folder has no COMPLETE.json."""
    def __init__(self, root, cap):
        self.p=root; self.cap=cap; self.written=0
        root.parent.mkdir(parents=True,exist_ok=True)
        need(shutil.disk_usage(root.parent).free>=max(cap["min_free_bytes"],cap["output_bytes"]), "disk admission refused")
        root.mkdir(exist_ok=False)
        self.started=time.monotonic(); self.cpu=time.process_time()

    def checkpoint(self):
        need(time.monotonic()-self.started<self.cap["wall_seconds"],"wall budget reached")
        need(time.process_time()-self.cpu<self.cap["cpu_seconds"],"CPU budget reached")
        need(shutil.disk_usage(self.p).free>=self.cap["min_free_bytes"],"free-space floor reached")

    def write(self,name,data):
        self.checkpoint()
        need(Path(name).name==name and 0<len(data)<=self.cap["output_bytes"]-self.written,"path/byte limit")
        need(shutil.disk_usage(self.p).free-len(data)>=self.cap["min_free_bytes"],"free-space floor")
        # Never expose an incomplete COMPLETE (or NPZ) at its public path.
        # Hard-link publication is atomic and refuses to replace prior content.
        with tempfile.NamedTemporaryFile(dir=self.p,prefix=".pending-") as f:
            f.write(data); f.flush(); os.fsync(f.fileno())
            self.checkpoint()
            os.link(f.name,self.p/name)
        self.written+=len(data)
        return hashlib.sha256(data).hexdigest()


def _pack(obj):
    import numpy as np
    out=io.BytesIO(); np.savez_compressed(out,**obj); return out.getvalue()


def validate_panel(arr,keys):
    import numpy as np
    need(set(arr)==set(keys)|{"time_ps","step","WFD_index"},"unexpected feature/label columns")
    t=np.r_[np.arange(10,300),np.arange(310,600)]*1000
    for name,ref in (("time_ps",t),("step",t*500),("WFD_index",np.arange(24))):
        a=np.asarray(arr[name])
        need(a.dtype.kind in "iu" and np.array_equal(a,ref),"misaligned "+name)
    a={k:np.asarray(arr[k]) for k in keys}
    need(all(v.shape==(580,24) and v.dtype.kind in "iuf" and np.isfinite(v).all() for v in a.values()),"invalid matrix")
    if set(keys)=={"d","S","G"}:
        need((a["d"]>0).all() and (a["S"]>=0).all() and (a["G"]<=1).all() and (a["S"]<=a["G"]).all(),"invalid geometry")
    else:
        need(all(v.dtype.kind in "iu" for v in a.values()) and (a["k"]>=0).all() and
             (a["k"]<=a["n"]).all() and (a["n"]<=8).all(),"invalid bridge counts")


def model_columns(row,feat,lab):
    import numpy as np
    validate_panel(feat,("d","S","G")); validate_panel(lab,("n","k"))
    out={k:np.repeat(v,580*24) for k,v in
         {"run_id":row["run_id"],"parent_run_id":row["parent_run_id"],"config":row["configuration"].replace("_","-"),
          "batch":row["batch"],"packing":"p"+str(row["replicate"])}.items()}
    out.update(window=np.repeat(["primary","late"],290*24), step=np.repeat(feat["step"],24),
               time_ps=np.repeat(feat["time_ps"],24),WFD_index=np.tile(feat["WFD_index"],580))
    for name,key,data in (("d_nm","d",feat),("S","S",feat),("G","G",feat),("n","n",lab),("k","k",lab)):
        out[name]=data[key].ravel()
    return out


def check_receipt(folder,lock_sha,external,feat_dir,rows):
    """The feature stage cannot itself create the independent permission for labels."""
    receipt=folder/"FEATURE_ACCEPTANCE.json"
    trusted(receipt,external,"independent feature acceptance")
    r=json_doc(receipt)
    need(r.get("schema")=="physical-features-v1" and r.get("status")=="ACCEPTED" and
         r.get("branch")=="wfd" and r.get("science_lock_sha256")==lock_sha and
         isinstance(r.get("reviewer"),str) and r["reviewer"].strip(),"feature acceptance not bound")
    c=feat_dir/"COMPLETE.json"; trusted(c,r.get("feature_complete_sha256"),"feature completion")
    report=json_doc(c)
    need(report.get("stage")=="features" and report.get("branch")=="wfd" and
         report.get("science_lock_sha256")==lock_sha and report.get("status")=="COMPLETED_NUMERICAL_STAGE",
         "feature release unrelated")
    files=report["files"]
    need(set(files)=={v["run_id"]+".npz" for v in rows},"feature cohort mismatch")
    for n,h in files.items(): trusted(feat_dir/n,h,"sealed "+n)
    return files


def execute(branch,stage,lock_sha,receipt_sha):
    lock,cap=review_permission(branch,stage,lock_sha)
    start=time.monotonic();cpu_start=time.process_time()
    def stop(sig,frame): raise TimeoutError("wall/CPU limit; no completed release")
    # Actual input re-hash and feature re-verification are part of the run budget.
    for timer,sig,k in [(signal.ITIMER_REAL,signal.SIGALRM,"wall_seconds"),
                        (signal.ITIMER_PROF,signal.SIGPROF,"cpu_seconds")]:
        signal.signal(sig,stop); signal.setitimer(timer,cap[k])
    try:
        folder=HERE/"approvals"/branch
        if branch=="wfd" and stage=="score":
            trusted(folder/"FEATURE_ACCEPTANCE.json",receipt_sha,"independent feature acceptance")
        bundle=checked_bundle(branch,lock)
        rows=bundle["rows"]; release=HERE/"runs"/branch/lock_sha
        sealed={}
        if branch=="wfd" and stage=="score":
            sealed=check_receipt(folder,lock_sha,receipt_sha,release/"features",rows)
        out=RunDir(release/stage,cap)
        files={}
        if branch=="wfd" and stage=="features":
            from wfd_adapter import feature_stage
            for r in rows:
                f=feature_stage(r,checkpoint=out.checkpoint)
                validate_panel(f,("d","S","G"))
                name=r["run_id"]+".npz"; files[name]=out.write(name,_pack(f))
        elif branch=="wfd":
            from wfd_adapter import label_stage
            from wfd_evaluate import evaluate
            import numpy as np
            records=[]; audits={}
            for r in rows:
                rid=r["run_id"]
                packed=(release/"features"/(rid+".npz")).read_bytes()
                need(hashlib.sha256(packed).hexdigest()==sealed[rid+".npz"],"changed feature at open")
                with np.load(io.BytesIO(packed),allow_pickle=False) as raw:
                    feat={k:raw[k] for k in raw.files}
                lab,audits[rid]=label_stage(r,checkpoint=out.checkpoint)
                records.append(model_columns(r,feat,lab)); out.checkpoint()
            result=evaluate({k:np.concatenate([c[k] for c in records]) for k in records[0]})
            files["alignment.json"]=out.write("alignment.json",canonical(audits))
            files["result.json"]=out.write("result.json",canonical(result))
        else:
            from kww_pipeline import decode_box,analyze_panel
            boxes=[]
            for r in rows:
                out.checkpoint(); boxes.append(decode_box(ROOT,r))
            result=analyze_panel(boxes,**{k:lock["calculation"][k] for k in
                        ("min_times","min_train_boxes","min_test_boxes","min_retained")})
            files["result.json"]=out.write("result.json",canonical(result))
        receipt={"branch":branch,"stage":stage,"status":"COMPLETED_NUMERICAL_STAGE",
                 "science_lock_sha256":lock_sha,"review_bundle_sha256":stamp(bundle),"files":files,
                 "feature_acceptance_sha256":receipt_sha if branch=="wfd" and stage=="score" else None,
                 "runtime":bundle["runtime"],"elapsed_seconds":time.monotonic()-start,
                 "cpu_seconds":time.process_time()-cpu_start,"scientific_acceptance":False}
        out.write("COMPLETE.json",canonical(receipt))
        return {"output":str(out.p), "receipt_sha256":inv.sha(out.p/"COMPLETE.json")}
    finally:
        signal.setitimer(signal.ITIMER_REAL,0);signal.setitimer(signal.ITIMER_PROF,0)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    cmd=p.add_subparsers(dest="action",required=True)
    for name in ("status","prepare","run"):
        sub=cmd.add_parser(name); sub.add_argument("branch",choices=["wfd","kww"])
        if name=="prepare":
            sub.add_argument("--save-review",action="store_true",help="save a content-addressed review packet, never an approval")
        if name=="run":
            sub.add_argument("stage",choices=["features","score"]); sub.add_argument("--lock-sha256")
            sub.add_argument("--feature-acceptance-sha256")
    a=p.parse_args(argv)
    try:
        if a.action=="status":
            # Do not open or authenticate files in status mode.
            present=(HERE/"approvals"/a.branch/"SCIENCE_LOCK.json").is_file()
            value={"branch":a.branch,"status":"LOCK_PRESENT_NOT_VALIDATED" if present else "WAIT_SCIENCE_LOCK",
                   "science_data_decoded":False}
        elif a.action=="prepare":
            bundle=review_bundle(a.branch)
            value={"review_bundle_sha256":stamp(bundle),"bundle":bundle,"authorization":False,
                   "science_data_decoded":False}
            if a.save_review:
                directory=HERE/"review_only"; directory.mkdir(exist_ok=True)
                dest=directory/(a.branch+"-"+stamp(bundle)+".json")
                data=canonical(value)
                if dest.exists():
                    trusted(dest,hashlib.sha256(data).hexdigest(),"previous review packet")
                else:
                    with dest.open("xb") as f:
                        f.write(data);f.flush();os.fsync(f.fileno())
                value={"review_packet":str(dest),"review_bundle_sha256":stamp(bundle),
                       "review_packet_file_sha256":inv.sha(dest),"runs":len(bundle["rows"]),
                       "authorization":False,"science_data_decoded":False}
        else:
            value=execute(a.branch,a.stage,a.lock_sha256,a.feature_acceptance_sha256)
        print(json.dumps(value,allow_nan=False,ensure_ascii=False,sort_keys=True));return 0
    except (OSError,ValueError,KeyError,ImportError,RuntimeError,TimeoutError) as e:
        print(json.dumps({"status":"STOPPED","message":str(e)},ensure_ascii=False),file=sys.stderr);return 2


if __name__=="__main__":
    raise SystemExit(main())
