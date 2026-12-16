"""Fail-closed pre-read candidate; no MD/scientific decoder and no production CLI.

live_documents() reads JSON/manifest/scripts only (not tar/TPR/XTC). When the
turn has a complete, independently pinned official summary, plan_batch() may
return candidate descriptors for an all-pass batch. The pin must come from a
reviewed external release record, NEVER calculated ad hoc by the caller. Mixed
or deficient dispositions go to human review; this is intentionally stricter
than the scientific protocol. verify_streams() is a future read-time adapter,
only exercised on synthetic bytes here. It consumes the *same* open descriptors
the decoder will use, returns them rewound, opens no path, and reads no layouts.
"""
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import tarfile
from types import MappingProxyType

CAPS = {f"AA_{c}__{b}__p{i}" for c in "FC" for b in "AB" for i in (1,2,3)}
ARMS = ("short", "mid")
RELOCATIONS={"AA_C__A__p3":"bjb1","AA_C__B__p3":"bjb2",
             "AA_C__B__p1":"bjb3","AA_C__B__p2":"bjb3"}
LOCK = "54b3709d0542c30de4a01a4cf6ad493023213e2e950f11f1cff24802f1c46e4c"
ACCEPT = "bf521f5410153e9f8c7ee42c784ddc872df46f5f8bcd878e9305c139ecb65101"
HEX = re.compile(r"[0-9a-f]{64}")


class Refusal(ValueError):
    pass


class _PinnedJSON(dict):
    """Retain exact serialized bytes for revalidation at the handoff."""
    def __init__(self, raw):
        super().__init__(doc(raw))
        self.raw=raw


class _SealedRoster:
    """Immutable metadata handoff; available only after joint gate validation."""
    __slots__=("rows",)

    def __init__(self, rows):
        object.__setattr__(self,"rows",MappingProxyType({k:MappingProxyType(dict(v)) for k,v in rows.items()}))

    def __setattr__(self,*_):
        raise AttributeError("sealed descriptor")


def ck(test, reason):
    if not test:
        raise Refusal(reason)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def doc(data):
    def unique(pairs):
        out = {}
        for k,v in pairs:
            ck(k not in out, "duplicate JSON key")
            out[k]=v
        return out
    return json.loads(data, object_pairs_hook=unique)


def live_documents(root):
    """Load only official, known-named metadata; existence is NOT attestation."""
    root=Path(root)
    def safe(base,name):
        path=base/name
        ck(path.resolve()==base.resolve()/name, f"unexpected link/path: {name}")
        return path.read_bytes()
    rb=safe(root,"locks/SCIENCE_LOCK.json")
    ck(sha(rb)==LOCK,"science lock digest")
    lock=doc(rb)
    ck(lock["status"]=="FROZEN","science lock not frozen")
    for member in (*lock["pre_read_pieces"].values(),lock["technical_acceptance_rule"],lock["release_check_receipt"]):
        ck(sha(safe(root.parent,member["file"]))==member["sha256"],"frozen document mismatch")
    ck(sha(safe(root,"accept_kw.py"))==ACCEPT,"qualified program changed")
    index=safe(root,"PREPARED_INDEX.json")
    ck(sha(index)==lock["prepared_index_sha256"],"prepared index drift")
    ck(sha(safe(root,"package/MANIFEST.sha256"))==lock["package_manifest_sha256"],"package drift")
    receipts={c:safe(root,f"results/ACCEPTANCE_{c}.json") for c in CAPS
              if (root/f"results/ACCEPTANCE_{c}.json").is_file()}
    names={p.name for p in (root/"results").glob("ACCEPTANCE_*.json")}
    ck(names=={f"ACCEPTANCE_{c}.json" for c in receipts},"unexpected receipt")
    return _PinnedJSON(rb), _PinnedJSON(index), receipts


def _time_grid(a):
    info=a["xtc"]
    ck((info["frames"],info["first_time_ps"],info["last_time_ps"],
        info["frames_with_invalid_box"],info["first_invalid_box_frame"])==
       (60001,0,600000,0,None),"native XTC grid/box")
    for window,start in (("primary",10000),("shift",310000)):
        v=a["windows"][window]
        ck(v["time_points"]==2891 and v["molecule_times"]["n"]==2891*24,
           "window coverage")
        ck(len(v["blocks"])==6,"window requires six blocks")
        time=start; contacts=0
        for i,b in enumerate(v["blocks"]):
            n=482 if i<5 else 481
            ck((b["from_ps"],b["to_ps"],b["time_points"])==(time,time+100*(n-1),n),
               "block grid")
            ncontact=b["contact_pair_times"]["n"]
            ck(type(ncontact) is int and 0<=ncontact<=n*192,"contact denominator")
            contacts+=ncontact;time+=100*n
        ck(contacts==v["contact_pair_times"]["n"] and
           (contacts>0 or window!="primary"),"window denominator")


def plan_batch(lock,index,receipts,summary_bytes=None,expected_summary_sha=None):
    """Pure metadata gate; never invokes a sampler or science callback."""
    ck(set(receipts)<=CAPS,"foreign capsule")
    if set(receipts)!=CAPS:
        return dict(status="PENDING_ALL_DISPOSITIONS",missing=sorted(CAPS-set(receipts)),streams=())
    if not summary_bytes or not expected_summary_sha:
        return dict(status="WAIT_INDEPENDENT_SUMMARY_PIN",streams=())
    ck(isinstance(lock,_PinnedJSON) and sha(lock.raw)==LOCK,"supply verified science lock bytes")
    lock=doc(lock.raw)
    ck(isinstance(index,_PinnedJSON) and sha(index.raw)==lock["prepared_index_sha256"],
       "supply verified prepared-index bytes")
    index=doc(index.raw)
    ck(sha(summary_bytes)==expected_summary_sha,"reviewed summary pin mismatch")
    s=doc(summary_bytes)
    want={"program_sha256":ACCEPT,"science_lock_sha256":LOCK,
          "prepared_index_sha256":lock["prepared_index_sha256"],
          "rule_sha256":lock["technical_acceptance_rule"]["sha256"],
          "package_manifest_sha256":lock["package_manifest_sha256"],
          "preread_note_sha256":lock["pre_read_pieces"]["main_note"]["sha256"]}
    def identity(v):
        ck(all(v["identity"].get(k)==h for k,h in want.items()) and
           v["qualification_record"]["this_program_listed"] is True,"identity/qualification")
    identity(s)
    ck(len(s["inputs"])==len(CAPS) and
       {Path(path).name:h for path,h in s["inputs"].items()}==
       {f"ACCEPTANCE_{c}.json":sha(v) for c,v in receipts.items()},"receipt pins")
    ck(index["package_manifest_sha256"]==lock["package_manifest_sha256"],"index contract")
    expected_runs=set()
    arms={}
    deferred=[]
    for cap,raw in sorted(receipts.items()):
        cfg,b,p=cap.split("__")
        r=doc(raw); identity(r)
        ck((r["mode"],r["configuration"],r["capsule"],r["parent"])==
           ("production",cfg,cap,f"hetaa__K24W08__{cfg}__N32__HIGH__{b}__{p}"),
           "capsule/parent")
        for field in ("run_ids","runs","arms"):
            ck(set(r[field])==set(ARMS),"missing or duplicate arm")
        for arm in ARMS:
            run=f"kwci__K24W08__{cfg}__{arm.upper()}__{b}__{p}"
            expected_runs.add(run)
            a=r["arms"][arm]; terse=r["runs"][arm]; prep=index["runs"][run]
            ck(terse["run_id"]==r["run_ids"][arm]==run and
               (prep["capsule"],prep["arm"])==(cap,arm),"wrong indexed run")
            ck((terse["technical"],terse["geometry"])==(a["technical"],a["geometry"]),
               "arm decision disagrees with capsule")
            if a["technical"]!="PASS" or a["geometry"]!="PASS":
                deferred.append((cap,arm,a["technical"],a["geometry"]))
                continue
            h=prep["tpr_sha256"];pin=a["tpr_sha256"]
            ck(isinstance(pin,dict) and HEX.fullmatch(h) and
               all(pin.get(k)==h for k in ("planned","remote_listing","local")) and
               pin.get("relocation_record")== (h if cap in RELOCATIONS else None),"TPR pin")
            ck(a["endpoint"]["endpoint_txt"].split()==
               ["step","300000000","time_ps","600000","single","1","reached_end","yes"],
               "endpoint not explicitly closed")
            ck(all(a["items"].get(k) is True for k in
                   ("1_endpoint","2_continuity","3_input_identity","4_walls","5_energy_and_log",
                    "6_independent_ring_distance","7_molecule_coverage_primary","8_contact_coverage_primary")),
               "failed acceptance items")
            _time_grid(a)
            c=r["collection"]
            platform="autodl:"+RELOCATIONS[cap] if cap in RELOCATIONS else "paratera"
            collector="autodl_relocation/collect_autodl.sh full" if cap in RELOCATIONS else "collect_kw.sh --collect"
            ck(c["collector"]==collector and c["platform"]==platform and
               arm in c["arms_at_end_point"] and not c["stop_marks"] and
               not c["data_files_missing_for_arms_at_end_point"] and HEX.fullmatch(c["tar_sha256"]) and
               Path(c["tar"]).name==c["tar"] and c["tar"].startswith("kwprod_"+cap+"_"),"full collection required")
            coll=Path("collected")/c["tar"].removeprefix("kwprod_").removesuffix(".tar")
            arms[(cap,arm)] = dict(run=run,capsule=cap,arm=arm,
                cfg=cfg,parent=b+p[1:],parent_run=r["parent"],
                xtc_path=str(coll/arm/"md.xtc"),tpr_path=str(coll/arm/"md.tpr"),
                archive_path=str(coll/c["tar"]),
                receipt_sha=sha(raw),archive_sha=c["tar_sha256"],archive=c["tar"],
                tpr_sha=prep["tpr_sha256"],archive_size=c["tar_bytes"],
                primary_contacts=a["windows"]["primary"]["contact_pair_times"]["n"],
                shifted_contacts=a["windows"]["shift"]["contact_pair_times"]["n"],
                blocks_contacts=tuple(tuple(b["contact_pair_times"]["n"] for b in a["windows"][w]["blocks"])
                                      for w in ("primary","shift")))
    ck(set(index["runs"])==expected_runs,"indexed run set changed")
    if deferred:
        return dict(status="REQUIRES_WRITTEN_DISPOSITION_REVIEW",deferred=deferred,streams=())
    ck(s["D"]=="readable","official D not readable")
    for cfg in ("AA_F","AA_C"):
        q=s[cfg]
        ck(q["status"]=="MET" and q["runs_reported"]==q["runs_passing"]==12 and
           not q["missing_capsules"] and not q["not_passing"],"configuration not met")
        expected={(c,arm,h["run"]) for (c,arm),h in arms.items() if c.startswith(cfg+"__")}
        ck(len(q["runs"])==12 and all(x["technical"]==x["geometry"]=="PASS" for x in q["runs"]) and
           {(x["capsule"],x["arm"],x["run_id"]) for x in q["runs"]}==expected,"official run roster")
    seal=_SealedRoster(arms)
    return dict(status="CANDIDATE_METADATA_ONLY_NOT_SCIENCE_RELEASE",streams=seal.rows,_seal=seal)


def _stream_hash(f):
    f.seek(0);h=hashlib.sha256()
    for blk in iter(lambda:f.read(1<<20),b""):
        h.update(blk)
    f.seek(0)
    return h.hexdigest()


def verify_streams(plan, slot, archive,tpr,xtc):
    """No seek or read before the full reviewed and complete batch gate."""
    seal=plan.get("_seal")
    ck(isinstance(seal,_SealedRoster) and
       plan.get("status")=="CANDIDATE_METADATA_ONLY_NOT_SCIENCE_RELEASE" and
       plan.get("streams") is seal.rows and slot in seal.rows,
       "verified complete roster required; no stream opened")
    return _verify_bytes(seal.rows[slot],archive,tpr,xtc)


def _verify_bytes(binding,archive,tpr,xtc):
    """Checks seekable *opaque bytes* against signed-batch chain; no decoding.

    The caller must use the same immutable/snapshotted descriptors afterward
    (not reopen by pathname). No real production binary passed in tests.
    """
    archive.seek(0,2)
    ck(archive.tell()==binding["archive_size"] and _stream_hash(archive)==binding["archive_sha"],
       "sealed archive size/hash")
    with tarfile.open(fileobj=archive,mode="r:") as tar:
        manifests=[m for m in tar.getmembers() if m.name=="FILES.sha256"]
        ck(len(manifests)==1 and manifests[0].isfile() and manifests[0].size<=1048576,"unique bounded remote manifest")
        raw=tar.extractfile(manifests[0]).read().decode("utf8")
        lines={}
        for row in raw.splitlines():
            m=re.fullmatch(r"([0-9a-f]{64})  (.+)",row)
            ck(m is not None,"malformed member hash")
            val,key=m.groups()
            ck(key not in lines and key==str(PurePosixPath(key)) and
               not PurePosixPath(key).is_absolute() and ".." not in PurePosixPath(key).parts,
               "duplicate/unsafe path")
            lines[key]=val
        arm=binding["arm"]
        for basename,stream in (("md.tpr",tpr),("md.xtc",xtc)):
            key=f"{arm}/{basename}"; matches=[m for m in tar.getmembers() if m.name==key]
            ck(len(matches)==1 and matches[0].isfile() and matches[0].size>0 and key in lines,
               "absent/duplicate/empty/nonregular registered member")
            stream.seek(0,2)
            ck(stream.tell()==matches[0].size and _stream_hash(stream)==lines[key],
               "input byte stream does not match sealed remote digest")
            if basename=="md.tpr":
                ck(lines[key]==binding["tpr_sha"],"archive TPR differs from frozen index")
    return dict(tpr_sha=lines[f"{arm}/md.tpr"],xtc_sha=lines[f"{arm}/md.xtc"])
