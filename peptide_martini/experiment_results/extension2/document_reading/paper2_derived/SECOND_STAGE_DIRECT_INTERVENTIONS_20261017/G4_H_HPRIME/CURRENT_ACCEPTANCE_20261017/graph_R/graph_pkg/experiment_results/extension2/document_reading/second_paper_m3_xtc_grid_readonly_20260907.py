"""M3 B1 nine-run exploratory A/O on authenticated XTC bytes and fixed grids.

One read-only SSH computation. No MD, B2, production writes, index cache or
trajectory transfer. Full XTC SHA is checked once; only 601 selected frames/run
are decoded in a second sparse read. JSONL stdout allows completed runs to survive
a later read failure. All compute/scanner code is sourced from existing files.
"""
from pathlib import Path
import ast
import hashlib
import json
import subprocess
import sys

def scanner_namespace(scan_source, wanted):
    """Execute unchanged frozen scanner in private memory; capture frame offsets."""
    ns = {"__name__": "_second_paper_readonly_scan"}
    exec(compile(scan_source, "<frozen_xtc_grid_source>", "exec"), ns)
    base = ns["_HashedReader"]
    captured = []

    class CapturingReader(base):
        def __init__(self, stream, size):
            super().__init__(stream, size)
            self.frame_index = -1
            self.active = False
            self.frame_start = 0
            self.frame_hash = None
            self.prefix = bytearray()

        def finish_selected(self):
            if self.active:
                import struct
                head = bytes(self.prefix)
                natoms = struct.unpack(">i", head[4:8])[0]
                captured.append({
                    "frame_index": self.frame_index, "byte_offset": self.frame_start,
                    "byte_length": self.offset - self.frame_start,
                    "raw_frame_sha256": self.frame_hash.hexdigest(),
                    "natoms": natoms, "step": struct.unpack(">i", head[8:12])[0],
                    "time_ps": struct.unpack(">f", head[12:16])[0],
                    "box": list(struct.unpack(">9f", head[16:52])),
                    "precision": struct.unpack(">f", head[56:60])[0] if natoms > 9 else None,
                })
                self.active = False

        def read_magic_or_eof(self):
            self.finish_selected()
            if self.offset == self.size:
                return None
            self.frame_index += 1
            self.frame_start = self.offset
            self.active = self.frame_index in wanted
            self.frame_hash = hashlib.sha256() if self.active else None
            self.prefix = bytearray()
            return super().read_magic_or_eof()

        def read_exact(self, count, where):
            raw = super().read_exact(count, where)
            if self.active:
                self.frame_hash.update(raw)
                self.prefix.extend(raw[:max(0, 92 - len(self.prefix))])
            return raw

    ns["_HashedReader"] = CapturingReader
    return ns, captured

REMOTE = r'''
import os, sys, datetime, time, signal, struct, math, shutil, subprocess, collections
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import scipy, MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
signal.alarm(1200)
os.nice(15)
if shutil.which("ionice"):
    subprocess.run(["ionice","-c","3","-p",str(os.getpid())],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=5)
started=time.monotonic()
HOST="<node-host>"
BOOT="bc8f03b4-854a-4a46-a125-13d9d9c52069"
import socket
require(socket.gethostname()==HOST, "host_ne")
require(Path("/proc/sys/kernel/random/boot_id").read_text().strip()==BOOT, "boot_ne")
def emit(value):
    print(json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",",":")), flush=True)
def read_bound(path, expected_sha=None):
    path=Path(path); st=path.lstat()
    require(path.is_file() and not path.is_symlink() and not(st.st_mode&0o222) and st.st_size<20000000, "small_source_not_frozen")
    raw=path.read_bytes(); sha=hashlib.sha256(raw).hexdigest()
    if expected_sha: require(sha==expected_sha, "source_sha_ne:"+str(path))
    return raw, {"path":str(path),"size":len(raw),"sha256":sha}
def stable(st):
    return (st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns)
def canonical(value):
    return json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def summarize(rows):
    out=aggregate(rows)
    c=[r["concentration_mM"] for r in rows]
    out["concentration_frame_mean_mM"]=float(np.mean(c))
    return out
reg_raw, reg_identity=read_bound("<node>/m3_exact38_stage2_v0_4/control/registry.json",REGISTRY_SHA)
reg=json.loads(reg_raw)
runtime={"python":sys.version.split()[0],"numpy":np.__version__,"scipy":scipy.__version__,"MDAnalysis":MDAnalysis.__version__}
import inspect
lib=Path(inspect.getfile(XTCFile))
runtime["xdr_library_sha256"]=hashlib.sha256(lib.read_bytes()).hexdigest()
emit({"event":"READOUT_START","utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
      "host":HOST,"boot_id":BOOT,"scope":"M3_B1_KFF_FKF_FFK_s1_s2_s3_only","runtime":runtime,
      "definitions":DEFINITIONS,"scanner_sha256":SCANNER_SHA,"kernel_module_sha256":KERNEL_MODULE_SHA,
      "remote_program_reader_sha256":READER_SHA,"registry":reg_identity})
completed=0
try:
 for binding in BINDINGS:
    name=binding["run"]; seq=binding["sequence"]
    run=Path("<node>/m3_b1_production_v0_2")/name
    begin=time.monotonic(); cpu=time.process_time()
    raw,pid=read_bound(run/"production_run_pass.json",binding["identities"]["pass"]["sha256"])
    passed=json.loads(raw)
    raw,sid=read_bound(run/"production_run_state.json",binding["identities"]["state"]["sha256"])
    state=json.loads(raw)
    raw,gid=read_bound(run/"md_xtc_grid_evidence.json",binding["identities"]["grid"]["sha256"])
    grid=json.loads(raw)
    tpr,tid=read_bound(run/"md.tpr",passed["artefacts"]["md_tpr"]["sha256"]); del tpr
    require(passed["status"]=="M3_RUN_TECHNICAL_PASS" and passed["run_id"]==name, "run_pass_ne")
    require(state["run_id"]==name and state["half"]=="B1"
            and state["authorization_digest"]==AUTH_SHA and state["manifest_digest"]==MANIFEST_SHA, "run_identity_ne")
    require(state["run_closure"]==passed["closure"] and tid["sha256"]==state["tpr"]["sha256"], "tpr_closure_ne")
    expected=passed["artefacts"]["md_xtc"]
    require(expected==grid["artifact"] and passed["trajectory"]["frames"]==30001
            and passed["trajectory"]["terminal_ps"]==600000.0, "trajectory_evidence_ne")
    gro,gro_id=read_bound(run/"md.gro",binding["identities"]["gro"]["sha256"])
    lines=gro.decode("ascii").splitlines(); natoms=int(lines[1])
    require(natoms==grid["scan"]["natoms"] and len(lines)==natoms+3, "gro_header_natoms_ne")
    template=reg[seq]["beads"]
    require(len(template)==11, "template_count_ne")
    gro_xyz=np.empty((13200,3),dtype=float)
    for i,line in enumerate(lines[2:13202]):
        b=template[i%11]
        require(line[5:10].strip()==b["residue"] and line[10:15].strip()==b["bead_name"]
                and int(line[:5])==b["residue_index"] and int(line[15:20])==i+1, "ordered_registry_prefix_ne")
        gro_xyz[i]=[float(line[20:28]),float(line[28:36]),float(line[36:44])]
    require(not any(line[5:10].strip() in ("PHE","LYS") for line in lines[13202:-1]), "extra_peptides")
    positions=[i+1 for i,a in enumerate(seq) if a=="F"]
    local=[i for i,b in enumerate(template) if b["residue"]=="PHE" and b["bead_name"] in ("SC1","SC2","SC3")]
    require(len(local)==6 and all(sum(template[i]["residue_index"]==p for i in local)==3 for p in positions), "PHE_template_ne")
    select=np.array([11*m+i for m in range(1200) for i in local],dtype=int)
    mol=np.repeat(np.arange(1200),6)
    slots=np.tile([positions.index(template[i]["residue_index"]) for i in local],1200)
    xtc=run/"md.xtc"; before=xtc.stat()
    require(not xtc.is_symlink() and not(before.st_mode&0o222) and before.st_size==expected["size"], "xtc_not_frozen_or_size_ne")
    wanted=set(range(25,30000,50))|{30000}
    ns,frames=scanner_namespace(SCAN_SOURCE,wanted)
    emit({"event":"RUN_HASH_START","run":name,"bytes":before.st_size,"completed":completed})
    with xtc.open("rb",buffering=8<<20) as handle:
        require(stable(os.fstat(handle.fileno()))==stable(before),"xtc_open_identity_ne")
        scan=ns["_scan_stream"](handle,before.st_size,expected_size=expected["size"],
           expected_sha256=expected["sha256"],expected_frames=30001,
           expected_step_delta=1000,expected_time_delta_ps=20.0)
        require(stable(os.fstat(handle.fileno()))==stable(before),"xtc_changed_in_hash")
    require(scan["header_grid_digest"]==grid["scan"]["header_grid_digest"]
            and scan["natoms"]==natoms and len(frames)==601, "scan_grid_or_selection_ne")
    require([f["frame_index"] for f in frames]==list(range(25,30000,50))+[30000], "selected_frame_grid_ne")
    emit({"event":"RUN_HASH_VERIFIED","run":name,"hash_seconds":time.monotonic()-begin,
          "sha256":scan["file_sha256"],"selected_frames":601})
    rows=[]; row_hash=hashlib.sha256(); header_hash=hashlib.sha256(); qc=None
    require(stable(xtc.stat())==stable(before),"xtc_changed_before_decode")
    with XTCFile(str(xtc),"r") as xdr:
      for frame in frames:
        xdr._bytes_seek(frame["byte_offset"])
        data=xdr.read()
        require(data.step==frame["step"] and data.time==frame["time_ps"]
                and data.x.shape==(natoms,3) and np.isfinite(data.x).all(), "decoded_frame_identity_ne")
        box=np.asarray(data.box,dtype=float)
        require(np.array_equal(box,np.array(frame["box"]).reshape(3,3)), "decoded_box_ne_header")
        lengths=np.diag(box)
        require(np.max(np.abs(box-np.diag(lengths)))<1e-12 and (lengths>1.2).all()
                and float(data.prec)==frame["precision"], "box_or_precision_ne")
        coords=np.asarray(data.x[select],dtype=float)
        result=compute_frame(coords,lengths,mol,slots,1200,0.600)
        xyz_sha=hashlib.sha256(np.ascontiguousarray(data.x[select],dtype="<f4").tobytes()).hexdigest()
        row={"frame_index":frame["frame_index"],"logical_time_ps":frame["time_ps"],
             "window":"main" if frame["time_ps"]<300000 else "late",
             "concentration_mM":float(1200000/(0.602214076*np.prod(lengths))),
             "decoded_PHE_xyz_f32le_sha256":xyz_sha,**result}
        header_hash.update(canonical(frame)+b"\n")
        if frame["frame_index"]==30000:
            delta=np.asarray(data.x[:13200],dtype=float)-gro_xyz
            delta-=lengths*np.round(delta/lengths)
            max_error=float(np.linalg.norm(delta,axis=1).max())
            qc={"frame_index":30000,"time_ps":float(data.time),"raw_frame_sha256":frame["raw_frame_sha256"],
                "gro_max_peptide_MIC_difference_nm":max_error,
                "agreement_within_0_002nm":max_error<=0.002,
                "tolerance_reason":"two coordinate records rounded near 0.001nm; conservative vector bound, not bit equality",
                "metrics":result}
        else:
            rows.append(row); row_hash.update(canonical(row)+b"\n")
    require(stable(xtc.stat())==stable(before),"xtc_changed_during_sparse_decode")
    require(len(rows)==600 and [r["logical_time_ps"] for r in rows]==list(range(500,600000,1000)), "output_grid_ne")
    layers={}
    for layer,start in (("main",0),("late",300)):
        r=rows[start:start+300]
        layers[layer]={"start_ns":r[0]["logical_time_ps"]/1000,"end_ns":r[-1]["logical_time_ps"]/1000,
          "run_mean":summarize(r),
          "blocks":[{"block_index":b,"start_ns":r[b*50]["logical_time_ps"]/1000,
                     "end_ns":r[b*50+49]["logical_time_ps"]/1000,
                     **summarize(r[b*50:(b+1)*50])} for b in range(6)]}
    result={"run":name,"sequence":seq,"replicate":binding["replicate"],"half":"B1",
       "status":"EXPLORATORY_MATCHED_GRID_READOUT_PASS_NOT_FORMAL_SCIENCE_AUTH",
       "source_identity":{"pass":pid,"state":sid,"grid":gid,"tpr":tid,"gro":gro_id,
                          "xtc":{"path":str(xtc),**expected},"registry":reg_identity},
       "scan":scan,"selected_time_grid":{"first_ps":500,"last_ps":599500,"stride_ps":1000,
                                         "n_analysis_frames":600,"n_qc_frames":1},
       "coordinate_unit":"nm","contact_cutoff_nm":0.600,
       "frame_identity_digest":header_hash.hexdigest(),"frame_result_digest":row_hash.hexdigest(),
       "layers":layers,"final_xtc_vs_GRO_qc":qc,"cpu_seconds":time.process_time()-cpu,
       "wall_seconds":time.monotonic()-begin}
    completed+=1
    emit({"event":"RUN_READOUT_COMPLETE","result":result,"completed":completed})
 emit({"event":"ALL_NINE_COMPLETE","n_runs":completed,"wall_seconds":time.monotonic()-started,
       "utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"no_MD":True,"no_B2":True})
except Exception as exc:
 emit({"event":"READOUT_STOP_NOT_PRODUCTION_FAILURE","completed":completed,
       "error":type(exc).__name__+":"+str(exc),"wall_seconds":time.monotonic()-started})
'''

def build_program():
    base=Path(__file__).resolve().parent
    root=base.parents[2]
    kernel_path=base/"second_paper_aromatic_partners_20260906.py"
    source=kernel_path.read_text()
    tree=ast.parse(source)
    funcs="\n\n".join(ast.get_source_segment(source,n) for n in tree.body
                     if isinstance(n,ast.FunctionDef) and n.name in ("require","compute_frame","aggregate"))
    metrics=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign)
                 and any(isinstance(t,ast.Name) and t.id=="METRICS" for t in n.targets))
    reader_tree=ast.parse(Path(__file__).read_text())
    scanner_wrapper=next(ast.get_source_segment(Path(__file__).read_text(),n) for n in reader_tree.body
                         if isinstance(n,ast.FunctionDef) and n.name=="scanner_namespace")
    scan_path=root/"analysis/morphology/wp2/wp2_m3_xtc_physical_grid_v0_1.py"
    scan_source=scan_path.read_text()
    prior=json.loads((base/"paper2_M3_final_state_aromatic_contact_and_partner_sharing_2026-09-06.json").read_text())
    bindings=prior["runs"]
    assert len(bindings)==9 and all(r["half"]=="B1" for r in bindings)
    definitions={"kind":"exploratory geometric A/O, no formal D/F/P/energy inference",
        "main_ps":[500,299500],"late_ps":[300500,599500],"stride_ps":1000,
        "frames_per_window":300,"block_frames":50,"same_kernel_as_M2":True,
        "fullstream_SHA_then_sparse_decode":True,
        "no_high_level_XTCReader_no_offsets_cache":True,
        "molecule_map":"authenticated run TPR + frozen registry 1200x11, atom-order corroborated by GRO labels",
        "O_missing":"empty partner union missing; report coverage; no imputation",
        "inference":"three run means/ranges per sequence, no frame-IID inference"}
    prefix="import hashlib,json\n"
    for key,value in {
       "SCAN_SOURCE":scan_source,"SCANNER_SHA":hashlib.sha256(scan_path.read_bytes()).hexdigest(),
       "KERNEL_MODULE_SHA":hashlib.sha256(kernel_path.read_bytes()).hexdigest(),
       "READER_SHA":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "REGISTRY_SHA":prior["registry"]["sha256"],"BINDINGS":bindings,"METRICS":metrics,
       "DEFINITIONS":definitions,
       "AUTH_SHA":"aa245bc1f010fce2a7e10a7fe80714bfcdc625296d81b073fa54d0e9fb5e233c",
       "MANIFEST_SHA":"55d05efbde686cdc8ed5f767be22921269186fff94706bc3e8ffe7a978c0a028"
    }.items(): prefix+=key+"="+repr(value)+"\n"
    prefix+="import numpy as np\nfrom scipy.spatial import cKDTree\n"+funcs+"\n"+scanner_wrapper+"\n"
    return prefix+REMOTE

def main():
    program=build_program()
    command=["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15","-o","ConnectionAttempts=1",
             "-o","ControlMaster=no","-o","ControlPath=none","-i","<ssh-key>",
             "Gromacs-m3","PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 <node-conda>/bin/python -B -"]
    proc=subprocess.Popen(command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    try:
        proc.stdin.write(program)
        proc.stdin.close()
    except BrokenPipeError:
        # A failed SSH handshake may close stdin before the payload is sent.
        # Preserve the transport diagnostic; never reconnect here.
        try:
            proc.stdin.close()
        except BrokenPipeError:
            pass
    for line in proc.stdout:
        json.loads(line)
        print(line,end="",flush=True)
    stderr=proc.stderr.read()
    rc=proc.wait()
    print(json.dumps({"event":"SSH_CLOSED","returncode":rc,"stderr":stderr,
                      "remote_program_sha256":hashlib.sha256(program.encode()).hexdigest()},
                     ensure_ascii=False,separators=(",",":")),flush=True)
if __name__=="__main__":
    main()
