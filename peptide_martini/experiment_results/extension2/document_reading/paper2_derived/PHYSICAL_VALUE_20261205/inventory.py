"""Offline input inventory; never imports a trajectory/science reader. Stdout JSON only.

Default: hash all selected inputs except XTC. --hash-xtc streams the opaque bytes,
without interpreting a frame. ZIP/NPY inspections never materialize array values.
"""
import argparse
import ast
import hashlib
import json
import re
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CI = Path("CONF_INTERVENTION_WFDWDF_20261119")
G = Path("GEOMETRIC_OPPORTUNITY_20261124")
SRC = G / "SOURCE_INVENTORY.json"
SRC_PIN = "6e2533d245fd8b4d6bb7f6d730c213f46dc80d6478a49db0604b1910b40e044b"
TECH = CI / "production/DEPLOY/FINAL_TECH_20261124/extracted/runs"
SITE = CI / "production/DEPLOY/POSTREAD_COLLECTED_20261124/collected"
CACHE = [CI / "CUTOFF_CHECK_20261125/staged", G / "adequacy/cache", G / "cache"]
CG = Path("SMALLBOX_CG32_20261017/SCIENCE_READ_20261018")
BR = Path("G4_AA_BRIDGE_PREPARATION_20261019")
A = BR / "EXECUTION_20261020/A_BATCH_IDENTITY_KEYS_20261103"
BJ5 = Path("BJ5_ORIGINAL_AAF4_20261029")
B = Path("PARATERA_CLUSTER_20261023/SIX_GPU_20261025/G4_LOW_NEIGHBOR_EVENTS_20261029")
CG_FIELDS = ["d","phi_a","phi_b","theta_BBB","n1","n2","I_site","U","A","O","random_E_Jaccard"]


def require(ok, what):
    if not ok:
        raise ValueError(what)


def sha(path):
    with open(path, "rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
        return h.hexdigest()


def keys(*names):
    return dict.fromkeys(names, True)


_WS = re.compile(r"[ \n\t\r]*")
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?")
_STRING = re.compile(r'"[^"\\\x00-\x1f]*(?:\\(?:["\\/bfnrt]|u[0-9a-fA-F]{4})[^"\\\x00-\x1f]*)*"')


def project_json(text, schema):
    """Project specified JSON paths. None: validate and skip; True: selected scalar.

    Unselected scalar tokens are advanced lexically; no int/float/string decoder
    sees their lexemes. Separators, escaping and closing delimiters are checked
    even inside skipped values. Parser errors never echo data.
    """
    def scalar(a, b):
        return json.loads(text[a:b])

    def value(i, s, depth):
        require(depth <= 128, "json_depth")
        i = _WS.match(text, i).end()
        c = text[i:i+1]
        if c in ("{", "["):
            obj = c == "{"
            require(s is None or (isinstance(s,dict) if obj else isinstance(s,list) and len(s)==1),
                    "unexpected_json_container")
            out = None if s is None else ({} if obj else [])
            seen = set() if obj and s is not None else None
            end = "}" if obj else "]"
            i = _WS.match(text, i+1).end()
            if text[i:i+1] == end: return i+1, out
            while True:
                sub = None
                if obj:
                    m = _STRING.match(text,i)
                    require(m is not None, "invalid_json_key")
                    if s is not None:
                        key = scalar(i,m.end())
                        require(key not in seen, "duplicate_json_key")
                        seen.add(key)
                        sub = s.get(key)
                    i = _WS.match(text,m.end()).end()
                    require(text[i:i+1] == ":", "json_key_separator")
                    i += 1
                elif s is not None:
                    sub = s[0]
                i,v = value(i,sub,depth+1)
                if sub is not None:
                    if obj: out[key] = v
                    else: out.append(v)
                i = _WS.match(text,i).end()
                if text[i:i+1]==end: return i+1,out
                require(text[i:i+1]==",","json_value_separator")
                i = _WS.match(text,i+1).end()
        require(s is None or s is True, "unexpected_json_scalar")
        m = _STRING.match(text,i) if c=='"' else _NUMBER.match(text,i)
        if m is not None:
            j = m.end()
        else:
            w = next((w for w in ("true","false","null") if text.startswith(w,i)),None)
            require(w is not None,"invalid_json_scalar")
            j = i + len(w)
        return j, None if s is None else scalar(i,j)

    i,out = value(0,schema,0)
    require(_WS.match(text,i).end()==len(text),"trailing_json_data")
    return out


_REG_RUN = keys("candidate_id","N","sequence","configuration","packing_replica",
                "initial_nominal_peptide_mM","nominal_peptide_mM")
_REG = {
    SRC: {"records":[dict(keys("run_id","group","composition","configuration","identity_json_sha256",
                               "accepted_sites_sha256"),xtc_expected=keys("sha256","bytes"),
                         label_gro_expected=keys("sha256"))]},
    BR/"INPUT_MANIFEST.json":{"runs":[_REG_RUN]},
    Path("M21_E1_G4_AA_B12_20261024/package/QUEUE.json"):{"runs":[_REG_RUN]},
    B/"SOURCE_AVAILABILITY.json":{"runs":[keys("run_id","source_node")]}}


def doc(p, schema=None):
    if schema is None:
        if p == CI/"readout/READ_20261124/direction/PER_RUN.json":
            # Only used by wfd_adapter.label_stage AFTER the separate science gate.
            return json.loads((ROOT/p).read_bytes())
        require(p in _REG, "unspecified_metadata_projection")
        schema = _REG[p]
    return project_json((ROOT/p).read_text(encoding="utf-8"),schema)


def one(rows, field, val):
    hits = [r for r in rows if r[field] == val]
    require(len(hits) == 1, "missing_or_duplicate_registry_row")
    return hits[0]


def matches(d, **expected):
    require(all(d.get(k) == v for k,v in expected.items()), "metadata_identity_mismatch")


def checked(path, exp, source, *, size=None, dohash=True):
    require(re.fullmatch("[a-f0-9]{64}", exp or ""), "invalid_expected_digest")
    p = ROOT / path
    require(p.is_file(), "file_missing:" + str(path))
    n = p.stat().st_size
    require(size is None or n == size, "size_mismatch:" + str(path))
    actual = sha(p) if dohash else None
    require(not dohash or actual == exp, "digest_mismatch:" + str(path))
    return dict(path=str(path), bytes=n, expected_sha256=exp, observed_sha256=actual,
                expected_from=str(source), verification="byte_sha256" if dohash else "size_and_expected_digest_only")


def headers(path, spec):
    """Inspect bounded .npy headers only; -1 is an unconstrained 1D key count."""
    result = {}
    with zipfile.ZipFile(ROOT / path) as z:
        names = z.namelist()
        require(len(names) == len(set(names)), "duplicate_npz_member")
        for key,(dims,typ) in spec.items():
            with z.open(key + ".npy") as f:
                require(f.read(6) == b"\x93NUMPY", "bad_numpy_magic")
                ver = f.read(2)
                require(ver in (b"\x01\x00",b"\x02\x00",b"\x03\x00"),"bad_numpy_version")
                n = int.from_bytes(f.read(2 if ver[0] == 1 else 4), "little")
                require(0 < n <= 16384, "unbounded_npy_header")
                h = ast.literal_eval(f.read(n).decode("utf-8" if ver[0]==3 else "latin1"))
            shape = h["shape"]
            require(len(shape)==len(dims) and all(isinstance(x,int) and x>=0 and (d==-1 or d==x)
                       for d,x in zip(dims,shape)), "header_shape_mismatch:"+key)
            require(h["descr"] == typ and h["fortran_order"] is False, "header_type_mismatch:"+key)
            result[key] = [list(shape),typ]
    return result


def cached_xtc(rid):
    paths = [p/rid/"md.xtc" for p in CACHE if (ROOT/p/rid/"md.xtc").is_file()]
    require(len(paths)==1, "missing_or_duplicate_xtc_candidate:" + rid)
    return paths[0]


def wfd(rid, cfg, band, batch, rep, records, verify_xtc):
    parent = f"hetaa__X24Y08__{cfg}__N32__HIGH__{batch}__p{rep}"
    r = one(records,"run_id",rid)
    matches(r,group="CI",composition="X24Y08",configuration=cfg.replace("_","-"))
    tp = TECH/rid/"TECHNICAL_COMPLETE.json"
    ip = SITE/rid/"SCIENCE/IDENTITY.json"
    rp = SITE/rid/"READ_TECHNICAL.json"
    t=doc(tp,{"files":keys("md.xtc"),"run":keys("run_id","parent_run_id","intervention","configuration",
          "batch","packing_replica","N","n_WFD","n_WDF","nominal_peptide_mM","species_order","role")})
    ident=doc(ip,dict(keys("run_id","N","n_WFD","n_WDF","batch","packing_replica","configuration"),
            species=[True],arrays_sha256=keys("SITE_FRAMES_100PS.npz"),inputs={
            "xtc":[keys("path","sha256","bytes")],"label_gro":keys("sha256"),
            "run_directory_files_sha256":keys(tp.name)}))
    read=doc(rp,{"run_id":True,"outputs_sha256":keys("SCIENCE/SITE_FRAMES_100PS.npz")})
    matches(t["run"],run_id=rid,parent_run_id=parent,intervention=band.lower(),
            configuration=cfg.replace("_","-"),batch=batch,packing_replica=rep,N=32,n_WFD=24,
            n_WDF=8,nominal_peptide_mM=300,species_order="WFD_block_then_WDF_block",role="production")
    matches(ident,run_id=rid,N=32,n_WFD=24,n_WDF=8,batch=batch,packing_replica=rep,
            configuration=cfg.replace("_","-"),species=["WFD"]*24+["WDF"]*8)
    matches(read,run_id=rid)
    site = ip.parent/"SITE_FRAMES_100PS.npz"
    require(len(ident["inputs"]["xtc"])==1, "segmented_xtc_needs_separate_binding")
    e = ident["inputs"]["xtc"][0]
    require(Path(e["path"]).parts[-2:]==(rid,"md.xtc") and
            e["sha256"]==r["xtc_expected"]["sha256"]==t["files"]["md.xtc"] and
            e["bytes"]==r["xtc_expected"]["bytes"], "xtc_metadata_mismatch")
    require(ident["arrays_sha256"][site.name]==r["accepted_sites_sha256"]==
            read["outputs_sha256"]["SCIENCE/"+site.name], "label_cache_metadata_mismatch")
    gp = CI/"parents"/parent/"npt.gro"
    gpmeta = gp.with_name("npt.COMPLETE.json")
    gp_sha = ident["inputs"]["label_gro"]["sha256"]
    require(gp_sha==r["label_gro_expected"]["sha256"]==doc(gpmeta,keys("gro_sha256"))["gro_sha256"],"parent_gro_mismatch")
    a = [checked(ip,r["identity_json_sha256"],SRC), checked(tp,
        ident["inputs"]["run_directory_files_sha256"][tp.name],ip),
        checked(cached_xtc(rid),e["sha256"],tp,size=e["bytes"],dohash=verify_xtc),
        checked(gp,gp_sha,gpmeta),checked(site,r["accepted_sites_sha256"],SRC)]
    hdr = headers(site,{"time_ps":((5901,),"<f8"),"species":((32,),"<U3"),
            "residue_keys":((-1,),"<i8"),"residue_key_offsets":((5902,),"<i8"),
            "ring_centers_nm":((5901,32,2,3),"<f8"),"ring_normals":((5901,32,2,3),"<f8")})
    return dict(run_id=rid,cohort="WFD_"+band,parent_run_id=parent,configuration=cfg,
                batch=batch,replicate=rep,inputs=a,header_schema=hdr)


def cg(rid, cfg, batch, rep):
    node="xb3n" if cfg=="M3-A" else "bj2n"
    root=CG/"CAPTURE"/node
    meta=CG/("SOURCE_"+node+".json")
    loc=root/"READOUT"/rid
    man=root/"TRANSPORT_MANIFEST.json"
    listfiles={"files":[keys("path","sha256","bytes")]}
    files=doc(man,listfiles)["files"]
    cand=CG/"BUNDLE/CANDIDATE.json"
    read_go=CG/"ROOT_READ_GO.json"
    checked(cand,doc(read_go,keys("candidate_sha256"))["candidate_sha256"],read_go)
    metadata_pin=one(doc(cand,listfiles)["files"],"path",meta.name)
    source_binding=checked(meta,metadata_pin["sha256"],cand,size=metadata_pin["bytes"])
    sm=one(doc(meta,{"rows":[{"run_id":True,"build":keys("text","sha256")}]})["rows"],"run_id",rid)["build"]
    require(hashlib.sha256(sm["text"].encode()).hexdigest()==sm["sha256"],"build_text_digest")
    build=project_json(sm["text"],dict(keys("run_id","sequence","model","configuration","batch",
          "replicate","common_system_sha256"),physical=keys("concentration_in_tolerance")))
    matches(build,run_id=rid,sequence="KWW",model="M3",configuration=cfg,batch=batch,replicate=rep)
    require(build["physical"]["concentration_in_tolerance"],"wrong_concentration")
    result=loc/"RESULT.json"
    result_pin=one(files,"path",rid+"/RESULT.json")
    result_binding=checked(result,result_pin["sha256"],man,size=result_pin["bytes"])
    res=doc(result,dict(keys("run_id","sequence","configuration","batch","replicate","NPZ_sha256"),fields=[True]))
    matches(res,run_id=rid,sequence="KWW",configuration=cfg,batch=batch,replicate=rep,fields=CG_FIELDS)
    f=one(files,"path",rid+"/PEPTIDE_FRAMES.npz")
    require(f["sha256"]==res["NPZ_sha256"],"cg_payload_identity")
    pf=loc/"PEPTIDE_FRAMES.npz"
    return dict(run_id=rid,cohort="KWW_CG",configuration=cfg,batch=batch,replicate=rep,
        common_packed_system_sha256=build["common_system_sha256"],source_metadata=str(meta),
        inputs=[checked(pf,f["sha256"],man,size=f["bytes"]),result_binding,source_binding],
        header_schema=headers(pf,{"time_ps":((600,),"<f8"),"values":((600,32,11),"<f8"),"fields":((11,),"<U16")}),
        fields=CG_FIELDS,raw_angles_computed=False)


def aa(rid, cfg, batch, rep, contracts, legacy):
    node=one(legacy,"run_id",rid)["source_node"]
    ct = one(contracts[batch],"candidate_id",rid)
    matches(ct,N=32,sequence="KWW",configuration=cfg,packing_replica=rep)
    require(ct["initial_nominal_peptide_mM" if batch=="A" else "nominal_peptide_mM"]==147,"not_low")
    if batch=="A" and (cfg,rep)==("AA-F",3):
        root=BJ5/"AUDIT_20261030"; loc=root/"IDENTITY_P3/runs"/rid
        record=root/"ROOT_ACCEPTANCE.json"
        raw=BJ5/"COLLECTED/original_aaf4/remote/work"/rid/"SCIENCE/arrays"
        node="bj5 (recovery; original assignment "+node+")"
    elif batch=="A":
        root=A; loc=A/"runs"/rid; record=A/"ROOT_ACCEPTANCE.json"
        raw=A/"KEYS"/node/rid.removeprefix("g4aa_candidate__")
    elif (cfg,rep)==("AA-C",3):
        root=B/"RECOVERED_BP3_20261101"; loc=root/"runs"/rid
        record=root/"INDEPENDENT_REPLAY.json"
        raw=root/"source"/rid/"SCIENCE/arrays"
    else:
        root=B; loc=B/"EXECUTION_M21/work"/rid/"runs"/rid
        record=B/"EXECUTION_M21/ROOT_ACCEPTANCE.json"; raw=None
    ep=loc/"RUN_EVENTS.json"; pf=loc/"SAMPLED_EVENTS.npz"
    rr=doc(ep,dict(keys("sampled_payload_sha256","source_index_sha256"),
             run=keys("run_id","sequence","aa_model","batch","packing_id")))
    matches(rr["run"],run_id=rid,sequence="KWW",aa_model=cfg,batch=batch,packing_id=rep)
    if root==A:
        pins=doc(record,{"runs":{rid:{"sha256":keys(pf.name,ep.name)}}})["runs"][rid]["sha256"]
        ph,eh=pins[pf.name],pins[ep.name]
    elif raw is not None and batch=="B":
        rootpin=root/"ROOT_ACCEPTANCE.json"
        checked(record,doc(rootpin,{"pins":keys(record.name)})["pins"][record.name],rootpin)
        audit=doc(record,keys("run_id","payload_sha256","result_sha256"))
        matches(audit,run_id=rid); ph,eh=audit["payload_sha256"],audit["result_sha256"]
    else:
        pins=doc(record,{"files_sha256":keys(str(pf.relative_to(root)),str(ep.relative_to(root)))})["files_sha256"]
        ph,eh=pins[str(pf.relative_to(root))],pins[str(ep.relative_to(root))]
    require(rr["sampled_payload_sha256"]==ph, "aa_payload_digest_disagreement")
    ip=(raw/"READ_RESULT.json" if raw is not None else B/"EXECUTION_M21/source_indexes"/(rid+".json"))
    index=doc(ip,{"source_identity":keys("run_id","sequence","configuration","n_peptides"),
                  "fields":{"geometry":[True]},"chunks":[keys("path")]})
    matches(index["source_identity"],run_id=rid,sequence="KWW",configuration=cfg,n_peptides=32)
    require(index["fields"]["geometry"]==["d_nm","phi_a_deg","phi_b_deg","theta_BBB_deg"],
            "angle_field_schema_mismatch")
    raw_local=(sum((ROOT/raw/ch["path"]).is_file() for ch in index["chunks"])
               if raw is not None else None)
    return dict(run_id=rid,cohort="KWW_AA",configuration=cfg,batch=batch,replicate=rep,
        nominal_peptide_mM=147,historical_node=node,inputs=[checked(pf,ph,record),checked(ep,eh,record),
        checked(ip,rr["source_index_sha256"],ep)],raw_10ps_optional={
            "catalog_chunks":len(index["chunks"]),"local_chunk_names_present":raw_local,
            "availability":"named_local_path_not_digest_rechecked" if raw else "not_staged_at_known_input_roots",
            "current_remote_state":"not_queried"},
        header_schema=headers(pf,{"time_ps":((2901,),"<f8"),"M3_geometry":((2901,32,4),"<f8"),
           "source_sites_six_fields":((2901,32,6),"<f8"),"partner_masks":((2901,32,2),"<u4"),
           "residue_keys":((-1,),"<i8"),"residue_key_offsets":((2902,),"<i8")}),
        measured_geometry_fields=index["fields"]["geometry"],raw_angles_computed=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hash-xtc",action="store_true",help="stream all selected XTC bytes; no XTC decoder")
    opt=parser.parse_args()
    report=dict(scope="WFD 12 far + 12 near secondary; KWW low pure N32 12 CG + 12 AA",
                authorization="none; not a science reader or expert lock",
                labels_angles_or_coordinates_decoded=False,network_access=False,hash_xtc=opt.hash_xtc,
                exclusions=["optional high-concentration mixtures","N600","10ps AA chunks are not required for primary comparison"],
                rows=[],errors=[])
    rows,errors=report["rows"],report["errors"]
    def attempt(rid,fn,*args):
        try: rows.append(fn(rid,*args))
        except (OSError,ValueError,KeyError,TypeError,zipfile.BadZipFile) as e:
            msg=(str(e) if isinstance(e,(ValueError,KeyError)) else type(e).__name__)
            errors.append({"run_id":rid,"problem":msg})
    try:
        checked(SRC,SRC_PIN,"WFD_CANDIDATE.md")
        records=doc(SRC)["records"]
        for cfg in ("AA_C","AA_F"):
            for band in ("FAR","NEAR"):
                for batch in "AB":
                    for rep in (1,2,3):
                        rid=f"ciaa__X24Y08__{cfg}__{band}__{batch}__p{rep}"
                        attempt(rid,wfd,cfg,band,batch,rep,records,opt.hash_xtc)
    except (OSError,ValueError,KeyError) as e: errors.append(dict(scope="WFD_registry",problem=type(e).__name__))
    try:
        contracts={"A":doc(BR/"INPUT_MANIFEST.json")["runs"],
          "B":doc(Path("M21_E1_G4_AA_B12_20261024/package/QUEUE.json"))["runs"]}
        legacy=doc(B/"SOURCE_AVAILABILITY.json")["runs"]
        for batch in "AB":
            for rep in (1,2,3):
                for cfg in ("M3-A","M3-OFF"): attempt(f"{cfg}_KWW_{batch}{rep}",cg,cfg,batch,rep)
                for cfg in ("AA-C","AA-F"):
                    c=cfg.replace("-","_")
                    rid=f"g4aa_candidate__KWW__{c}__N32__p{rep}" if batch=="A" else f"g4aa_E1__KWW__{c}__N32__B__p{rep}"
                    attempt(rid,aa,cfg,batch,rep,contracts,legacy)
    except (OSError,ValueError,KeyError) as e: errors.append(dict(scope="KWW_registry",problem=type(e).__name__))
    for batch in "AB":
        for rep in (1,2,3):
            g=[r["common_packed_system_sha256"] for r in rows if r["cohort"]=="KWW_CG"
               and (r["batch"],r["replicate"])==(batch,rep)]
            if len(g)!=2 or len(set(g))!=1: errors.append(dict(scope=f"CG_packed_parent_{batch}{rep}",problem="unverified_pair"))
    seen={}
    for r in rows:
        pf=r["inputs"][2 if r["cohort"].startswith("WFD") else 0]["expected_sha256"]
        if pf in seen: errors.append(dict(run_id=r["run_id"],problem="duplicate_payload_across_runs",other=seen[pf]))
        seen[pf]=r["run_id"]
    report["cohort_counts"]={k:sum(r["cohort"]==k for r in rows) for k in ("WFD_FAR","WFD_NEAR","KWW_CG","KWW_AA")}
    report["status"]=("BLOCKED" if errors or len(rows)!=48 else
                      "INPUT_BYTES_AND_HEADERS_VERIFIED" if opt.hash_xtc else "METADATA_AND_HEADERS_VERIFIED_XTC_NOT_REHASHED")
    print(json.dumps(report,ensure_ascii=False,sort_keys=True,indent=2))
    return int(report["status"]=="BLOCKED")


if __name__=="__main__":
    raise SystemExit(main())
