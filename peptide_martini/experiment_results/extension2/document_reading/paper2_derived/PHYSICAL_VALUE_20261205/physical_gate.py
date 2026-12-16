"""Read-only identities and review gate for PHYSICAL_VALUE. Does not import science readers."""
import hashlib
import json
import math
import sys
from importlib.metadata import version
from pathlib import Path

import inventory as inv


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BOTH = ("physical_gate.py", "physical_engine.py", "inventory.py")
SCRIPTS = {
    "wfd": BOTH + ("wfd_geometry.py", "wfd_adapter.py", "wfd_evaluate.py", "bridge_counts.py"),
    "kww": BOTH + ("kww_geometry.py", "kww_pipeline.py"),
}
WFD_DEPS = (
    inv.SRC, inv.CI / "readout/READ_20261124/direction/PER_RUN.json",
    inv.CI / "CUTOFF_CHECK_20261125/cutoff_replay.py", inv.G / "extract_geometry.py",
    *(Path("PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/reader_c/aa") / name
      for name in ("read_hetaa.py", "hetero_adapter.py", "SOURCE_LOCK.json")),
)
KWW_DEPS = (Path("SMALLBOX_CG32_20261017/inputs/M3/KWW.itp"),
            Path("SMALLBOX_CG32_20261017/inputs/M3-OFF/KWW.itp"),
            inv.B / "EXECUTION_M21/code/accepted_E10.py")
CALCULATION = {
    "wfd": {"cohort":"WFD_FAR_only","parents_per_config":6,"frames_per_window":290,
            "windows_ns_inclusive":[[10,299],[310,599]],"molecules_per_frame":24,
            "stride_ps":1000,"shell_nm":0.45,"probe_nm":0.17,"directions":128,"contact_nm":0.60,
            "d_bin_nm":0.1,"min_training_parents_per_config":4,"min_distinct_contact_times":10,
            "S_quantile_intersection":[0.05,0.95],"min_validation_D_fraction":0.5,
            "min_shared_held_contact_bins_per_fold":2,"slope_penalty":0.0001,
            "fold":"hold same batch/packing slot in both, primary training only"},
    "kww": {"cohort":"N32_KWW_pure_only","configurations":["AA-C","AA-F","M3-A","M3-OFF"],
            "grid_ps":[10500,299500,1000],"well_center_deg":[-170.8,-163.5],
            "well_halfwidth_deg":30,"d_grid_nm":[0,3,0.1],
            "min_times":10,"min_train_boxes":2,"min_test_boxes":2,"min_retained":0.5,
            "fold":"train A/test B and reverse"},
}


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def canonical(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True, ensure_ascii=False,
                      separators=(",", ":")).encode("utf8")


def stamp(obj):
    return hashlib.sha256(canonical(obj)).hexdigest()


def json_doc(path):
    def unique(pairs):
        d = dict(pairs)
        need(len(d) == len(pairs), "duplicate JSON member")
        return d
    return json.loads(path.read_bytes(), object_pairs_hook=unique,
                      parse_constant=lambda _: (_ for _ in ()).throw(ValueError("nonfinite JSON")))


def runtime(branch):
    pkgs = ("numpy", "scipy", "MDAnalysis") if branch == "wfd" else ("numpy",)
    return {"python": sys.version.split()[0], "packages": {name: version(name) for name in pkgs}}


def branch_rows(branch):
    """Verify the bytes of THIS branch only, then return its identities (no values)."""
    need(branch in SCRIPTS, "unknown branch")
    out = []
    if branch == "wfd":
        need(inv.sha(ROOT / inv.SRC) == inv.SRC_PIN, "WFD registry changed")
        rec = inv.doc(inv.SRC)["records"]
        for c in ("AA_C", "AA_F"):
            for b in "AB":
                for i in (1, 2, 3):
                    rid = f"ciaa__X24Y08__{c}__FAR__{b}__p{i}"
                    out.append(inv.wfd(rid, c, "FAR", b, i, rec, True))
    else:
        contracts = {"A": inv.doc(inv.BR/"INPUT_MANIFEST.json")["runs"],
                     "B": inv.doc(Path("M21_E1_G4_AA_B12_20261024/package/QUEUE.json"))["runs"]}
        legacy = inv.doc(inv.B/"SOURCE_AVAILABILITY.json")["runs"]
        for b in "AB":
            for i in (1, 2, 3):
                g = [inv.cg(f"{c}_KWW_{b}{i}", c, b, i) for c in ("M3-A","M3-OFF")]
                need(g[0]["common_packed_system_sha256"] == g[1]["common_packed_system_sha256"], "wrong CG pair")
                out.extend(g)
                for c in ("AA-C","AA-F"):
                    t=c.replace("-","_")
                    rid=f"g4aa_candidate__KWW__{t}__N32__p{i}" if b=="A" else f"g4aa_E1__KWW__{t}__N32__B__p{i}"
                    out.append(inv.aa(rid,c,b,i,contracts,legacy))
    hashes = [row["inputs"][2 if branch=="wfd" else 0]["observed_sha256"] for row in out]
    need(len(set(hashes)) == len(out) and None not in hashes, "duplicate/unverified physical input")
    return sorted(out, key=lambda r:r["run_id"])


def review_bundle(branch):
    rows = branch_rows(branch)
    files = list((HERE / f) for f in SCRIPTS[branch])
    files.extend(ROOT / p for p in (WFD_DEPS if branch=="wfd" else KWW_DEPS))
    files.append(HERE / (branch.upper()+"_CANDIDATE.md"))
    return {"format":"physical-review-v1", "branch":branch, "runtime":runtime(branch),
            "calculation":CALCULATION[branch],
            "files":{str(p.relative_to(ROOT)):inv.sha(p) for p in files}, "rows":rows}


def trusted(path, expected, what):
    import re
    need(isinstance(expected,str) and re.fullmatch("[0-9a-f]{64}",expected), "missing external digest: "+what)
    need(path.is_file() and not path.is_symlink() and inv.sha(path)==expected,"missing or changed: "+what)


def review_permission(branch, stage, external_sha, approval_dir=None):
    """Cheap gate: lock only, before any inventory or scientific input."""
    need(branch in SCRIPTS and stage in (("features","score") if branch=="wfd" else ("score",)), "wrong stage")
    folder = (HERE/"approvals" if approval_dir is None else approval_dir)/branch
    p=folder/"SCIENCE_LOCK.json"
    trusted(p,external_sha,"expert SCIENCE_LOCK.json")
    lock=json_doc(p)
    trusted(p,external_sha,"unchanged expert SCIENCE_LOCK.json")
    need(lock.get("schema")=="physical-science-v1" and lock.get("branch")==branch and
         lock.get("status")=="FIXED" and lock.get("stages")==(["features","score"] if branch=="wfd" else ["score"]),
         "wrong scope or science lock not fixed")
    need(isinstance(lock.get("reviewer"),str) and lock["reviewer"].strip(),"reviewer required")
    need(lock.get("calculation")==CALCULATION[branch],"calculation contract differs from executable; revise and retest")
    trusted(folder/"PLAN_FIXED.md",lock.get("fixed_plan_sha256"),"PLAN_FIXED.md")
    need(isinstance(lock.get("interpretation"),str) and lock["interpretation"]=="numerical_outputs_only",
         "engine does not implement scientific signoff")
    # A reviewer owns the actual formulation. Do not invent a positive finding threshold in code.
    decisions=lock.get("interpretation_decisions",{})
    floor=decisions.get("min_mean_brier_gain")
    need(type(floor) in (float,int) and math.isfinite(floor) and 0<floor<1,
         "fix a positive meaningful gain, in Brier probability-squared units, before reading")
    terms=("parent_uncertainty","support_and_precision","coefficient_direction" if branch=="wfd" else "deletion_sensitivity")
    for field in terms:
        val=decisions.get(field)
        need(isinstance(val,str) and len(val.strip())>=8 and not any(s in val.lower() for s in
             ("tbd","placeholder","to be determined","to be filled","<fill in")), "unresolved interpretation rule: "+field)
    b=lock.get("budgets_by_stage",{}).get(stage,{})
    need(set(b)=={"wall_seconds","cpu_seconds","output_bytes","min_free_bytes","threads","gpu_hours"} and
         all(type(v) is int for v in b.values()) and b["threads"]==1 and b["gpu_hours"]==0 and
         all(b[k]>0 for k in ("wall_seconds","cpu_seconds","output_bytes","min_free_bytes")),
         "missing/invalid stage limits")
    return lock,b


def checked_bundle(branch,lock):
    bundle=review_bundle(branch)
    need(stamp(bundle)==lock.get("review_bundle_sha256"),"inputs, code, candidate, or runtime changed")
    return bundle


def authorize(branch,stage,external_sha,approval_dir=None):
    lock,cap=review_permission(branch,stage,external_sha,approval_dir)
    return lock,checked_bundle(branch,lock),cap
