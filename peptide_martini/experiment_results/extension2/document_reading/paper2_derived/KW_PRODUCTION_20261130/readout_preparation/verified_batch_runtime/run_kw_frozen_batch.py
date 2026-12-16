"""Run the entire passed KW batch under the frozen scientific definitions.

No layout is decoded until all sealed input bytes are validated and the
preread manifest is saved. Reports are published together after every arm
and cross-check succeeds; results still require scientific acceptance.
"""
import argparse
import hashlib
import importlib.util
import json
import multiprocessing as mp
import os
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from datetime import datetime, timezone

from batch_stream_binding_candidate import live_documents, plan_batch, verify_streams, sha
from xtc_grid_candidate import stream_window
from joined_report_candidate import build_verified_batch_report

INDEPENDENT_SUMMARY = "d81743b126d015b91ccbda68170683be6d6f4284eb16c70329a24f89ff2da7df"
PER_ARM_XTC = "verified_trajectory.xtc"
MODULES = ("run_kw_frozen_batch.py","batch_stream_binding_candidate.py","xtc_grid_candidate.py",
           "frame_layout_candidate.py","window_counts_candidate.py","layout_counts_candidate.py",
           "joined_report_candidate.py","paired_stats_candidate.py","secondary_report_candidate.py","crowding_candidate.py")


def digest(path):
    with open(path,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def publish(path, payload):
    # Only publish a complete object; no replace of an accepted file.
    tmp=path.with_name("."+path.name+".tmp")
    with tmp.open("x",encoding="utf-8") as f:
        json.dump(payload,f,indent=2,ensure_ascii=False,allow_nan=False)
        f.flush()
        os.fsync(f.fileno())
    os.link(tmp,path)
    tmp.unlink()


def worker(meta, snapshot, expected_hash, adapter_path, expected_adapter):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    if digest(adapter_path)!=expected_adapter or digest(snapshot)!=expected_hash:
        raise ValueError("frozen preflight adapter or private XTC pin changed")
    spec=importlib.util.spec_from_file_location("kw_frozen_preflight",adapter_path)
    adapter=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(adapter)
    # Exactly one trajectory per spawned process. Frozen module state is not
    # shared between trajectories.
    rd,ids=adapter.reader_for(meta["cfg"])
    before=snapshot.stat()
    with XTCFile(str(snapshot),"r") as decoder:
        counts={w:stream_window(decoder,rd,ids,w,meta["blocks_contacts"][k])
                for k,w in enumerate(("primary","shift"))}
    after=snapshot.stat()
    if ((before.st_ino,before.st_size,before.st_mtime_ns,before.st_ctime_ns)
        !=(after.st_ino,after.st_size,after.st_mtime_ns,after.st_ctime_ns) or digest(snapshot)!=expected_hash):
        raise ValueError("private verified XTC changed while being decoded")
    return counts


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--production",type=Path,required=True)
    p.add_argument("--outdir",type=Path,required=True)
    p.add_argument("--workers",type=int,default=6,choices=range(1,9))
    p.add_argument("--verify-inputs-only",action="store_true")
    a=p.parse_args()
    root=a.production.resolve()
    summary=(root/"readout_preparation"/"KW_BATCH_TECHNICAL_DISPOSITION_20261202.json").read_bytes()
    lock,index,receipts=live_documents(root)
    bound=plan_batch(lock,index,receipts,summary,INDEPENDENT_SUMMARY)
    if bound["status"]!="CANDIDATE_METADATA_ONLY_NOT_SCIENCE_RELEASE" or len(bound["streams"])!=24:
        raise ValueError("both configurations must close before decoding")
    # Output path is exclusive, so two concurrent readers cannot publish the
    # same batch run. An earlier verify-only run uses a separate path.
    a.outdir.mkdir(mode=0o700)
    source=Path(__file__).resolve().parent
    adapter=root.parent/"KW_PREFLIGHT_20261129"/"accept_preflight.py"
    contract=json.loads(summary)
    adapter_sha=contract["identity"]["preflight_program_sha256"]
    pinned={root.parent/rel:h for rel,h in contract["identity"]["pinned_inputs"].items()}
    pinned[adapter]=adapter_sha
    def verify_dependencies():
        if any(path.resolve()!=path or not path.is_relative_to(root.parent) or digest(path)!=h for path,h in pinned.items()):
            raise ValueError("frozen mapping or reference dependency changed")
    verify_dependencies()
    hashes={n:digest(source/n) for n in MODULES}
    ingested={}
    rows={}
    # Private seekable snapshots keep the decoder on the same verified bytes
    # even if a public collected/ path is replaced. Output only counts/results.
    with tempfile.TemporaryDirectory(prefix="kw_read_snapshot_",dir=a.outdir) as tmp:
        snapshots={}
        for key,item in sorted(bound["streams"].items()):
            base=Path(tmp)/item["run"]
            base.mkdir(mode=0o700)
            snapshot=base/PER_ARM_XTC
            shutil.copyfile(root/item["xtc_path"],snapshot)
            snapshot.chmod(0o400)
            with (root/item["archive_path"]).open("rb") as ar,(root/item["tpr_path"]).open("rb") as tp,snapshot.open("rb") as xtc:
                ingested[item["run"]]=dict(verify_streams(bound,key,ar,tp,xtc),receipt_sha=item["receipt_sha"],
                                           archive_sha=item["archive_sha"],run_id=item["run"])
            snapshots[key]=snapshot
        verify_dependencies()
        if any(digest(source/n)!=v for n,v in hashes.items()):
            raise ValueError("reader changed before opening layouts")
        publish(a.outdir/"INPUT_AUDIT.json",dict(
            status="ALL_24_STREAMS_BYTE_VERIFIED",scientific_layouts_read=False,
            technical_summary_sha=sha(summary),program_sha256=hashes,science_lock_sha=sha(lock.raw),
            input_streams=ingested,scope="24 arms, both configurations, frozen production windows",
            timestamp_utc=datetime.now(timezone.utc).isoformat()))
        print("ALL_INPUTS_VERIFIED 24 arms; verified bytes pinned",flush=True)
        if a.verify_inputs_only:
            return
        pool=ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context("spawn"),max_tasks_per_child=1)
        try:
            jobs={pool.submit(worker,dict(item),snapshots[key],ingested[item["run"]]["xtc_sha"],adapter,adapter_sha):item
                  for key,item in sorted(bound["streams"].items())}
            for fut in as_completed(jobs):
                item=jobs[fut]
                slot=(item["cfg"],item["parent"],item["arm"])
                rows[slot]=fut.result()
                print(f"COUNTED {item['run']} {len(rows)}/24",flush=True)
        except BaseException:
            pool.shutdown(wait=True,cancel_futures=True)
            raise
        else:
            pool.shutdown(wait=True)
        if any(digest(source/n)!=v for n,v in hashes.items()):
            raise ValueError("reader changed during run")
        result=build_verified_batch_report(rows,bound)
        result["provenance"]=dict(technical_summary_sha=sha(summary),science_lock_sha=sha(lock.raw),
                                   input_audit_sha256=digest(a.outdir/"INPUT_AUDIT.json"),
                                   program_sha256=hashes,
                                   completed_utc=datetime.now(timezone.utc).isoformat())
        result["integer_windows"]={"|".join(k):r for k,r in sorted(rows.items())}
        publish(a.outdir/"FROZEN_BATCH_READOUT.json",result)
        print("READOUT_WRITTEN 24/24; scientific acceptance pending",flush=True)


if __name__=="__main__":
    main()
