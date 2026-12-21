"""Verify the output-only overlay. Run: python3 -B verify_input/check_trr.py.

Build two throwaway production TPRs per job using the original packed GRO.
No mdrun, no restart, no writes to production/ or trr/.
"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
import production_check as pc
from audit import sha, require, mdp, binary, check_index

TRR = pc.P2 / "trr"
TRR_SHA = "c57fa1178dc364cf2bc2b9c1f00f097b970fadd3b62eabbceda1a4af4c8a97e8"
OUT = Path(__file__).resolve().with_suffix(".json")
OLD_CHECK = "58fdadb1811db0137bc516de856216526ac57c92822e1cb54b54e2538d28c1ef"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def compile_one(path):
    proc = subprocess.run([pc.GMX, "grompp", "-f", "production.mdp", "-c", "system.gro",
                           "-p", "topol.top", "-n", "index.ndx", "-o", "production.tpr",
                           "-po", "production_out.mdp"], env=pc.ENV, cwd=path, check=True,
                          capture_output=True, timeout=30)
    require(not re.search(rb"(?m)^WARNING", proc.stdout + proc.stderr), "grompp warning")
    text = subprocess.run([pc.GMX, "dump", "-s", "production.tpr"], env=pc.ENV, cwd=path,
                          text=True, check=True, capture_output=True, timeout=30).stdout
    return (path / "production.tpr").read_bytes(), text


def verify(job, original, new_sha, original_tpr):
    src, update = pc.PROD / job, TRR / job / "production.mdp"
    require(not update.is_symlink() and sha(update) == new_sha, job)
    before, after = mdp(src / "production.mdp"), mdp(update)
    require("nstxout" not in before and after == dict(before, nstxout="25000"), f"{job}: MDP")
    require(after["compressed-x-grps"] == "Physical", "XTC selection")
    check_index(src, original["n"], "Physical")
    with tempfile.TemporaryDirectory(prefix="static_trr_") as tmp:
        old, new = Path(tmp)/"old", Path(tmp)/"new"
        for dst in [old, new]:
            dst.mkdir()
            for f in pc.FILES:
                overlay = dst == new and f == "production.mdp"
                shutil.copyfile((TRR/job if dst == new else src) / f, dst / f)
                require(sha(dst / f) == (new_sha if overlay else original["hashes"][f]),
                        f"source digest {job}/{f}")
        ob, ot = compile_one(old)
        nb, nt = compile_one(new)
    require(digest(ob) == original_tpr, f"{job}: original TPR not reproduced")
    # XDR stores a 32-bit big-endian nstxout. Independently match this to the dump.
    diffs = [i for i, (x,y) in enumerate(zip(ob,nb)) if x != y]
    require(len(ob) == len(nb) and len(diffs) == 2 and diffs[1] == diffs[0]+1, "binary changes")
    offset = diffs[0]-2
    require(ob[offset:offset+4] == struct.pack(">i", 0) and
            nb[offset:offset+4] == struct.pack(">i", 25000), "nstxout binary delta")
    replaced, count = re.subn(r"(?m)^( +nstxout += +)0$", r"\g<1>25000", ot)
    require(count == 1 and replaced == nt, "unexpected change in compiled dump")
    require(binary(ot) == binary(nt), "LJ, atoms, exclusions or bonded terms")
    require(re.findall(r"#molecules\s*=\s*(\d+)", nt) ==
            ["600",str(original["n"]-7800-2046),"1323","723"], "molecule counts")
    pc.compiled_md(nt, "production", original["n"], original["seeds"], binary(ot))
    for key, number in {"tinit":0, "init-step":0, "dt":0.02, "nsteps":17500000,
                        "nstxout":25000,"nstvout":0,"nstfout":0,
                        "nstxout-compressed":1000,"natoms":original["n"]}.items():
        match = re.search(rf"(?m)^ +{key} += +(\S+)", nt)
        require(match and float(match[1]) == number, (job,key))
    return job, dict(original_tpr_sha256=digest(ob), overlay_tpr_sha256=digest(nb),
                     overlay_mdp_sha256=new_sha, nstxout_offset_bytes=offset,
                     normalized_dump_sha256=digest(nt.encode()), atoms=original["n"])


def main():
    old = pc.read(pc.PROD/"manifest.json", pc.PROD_SHA)
    new = pc.read(TRR/"manifest.json", TRR_SHA)
    anchor = pc.read(pc.OUT, OLD_CHECK)
    require(anchor["gmx_sha256"] == sha(Path(pc.GMX)) and
            anchor["manifest_sha256"] == pc.PROD_SHA, "engine or baseline changed")
    require(len(old) == 24 and set(new) == set(old) == set(anchor["arms"]), "arm identities")
    for job, record in new.items():
        mdp_hash = record["hashes"]["production.mdp"]
        expected = dict(old[job], hashes={**old[job]["hashes"], "production.mdp": mdp_hash})
        require(record == expected, f"{job}: manifest changed outside production.mdp")
        folder = TRR / job
        require(not folder.is_symlink() and {p.name for p in folder.iterdir()} == set(pc.FILES)
                and all(not (folder/f).is_symlink() for f in pc.FILES), job)
        require((folder/"production.mdp").read_bytes() ==
                (pc.PROD/job/"production.mdp").read_bytes() + b"nstxout = 25000\n", job)
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks = [pool.submit(verify, job, old[job], rec["hashes"]["production.mdp"],
                            anchor["arms"][job]["static_tpr"]["production"]["sha256"])
                 for job, rec in new.items()]
        result = dict(t.result() for t in tasks)
    for home, table, expected in [(TRR,new,TRR_SHA), (pc.PROD,old,pc.PROD_SHA)]:
        require(sha(home/"manifest.json") == expected and
                all(sha(home/job/f) == h for job,r in table.items() for f,h in r["hashes"].items()),
                "inputs changed during preflight")
    report = dict(status="PASS_LOCAL_STATIC_TRR_OVERLAY_ONLY", mdrun=False,
                  manifest_sha256=TRR_SHA, trr_manifest_sha256=TRR_SHA,
                  original_manifest_sha256=pc.PROD_SHA, production_report_sha256=OLD_CHECK,
                  checker_sha256=sha(Path(__file__)), gmx_sha256=anchor["gmx_sha256"],
                  gmx_version=anchor["gmx_version"], static_compilations=48, arms=result,
                  checks=["Reproduced all 24 prior local production TPR hashes",
                          "Complete dump equal except nstxout, and binary delta only 0 to 25000",
                          "Unchanged bonded terms, LJ, exclusions, thermostat and compressed groups"],
                  only_change={"nstxout":[0,25000]}, nsteps=17500000, dt_ps=0.02,
                  trr=dict(selection="full system including solvent, ions and virtual sites",
                           interval_ps=500, nstvout=0, nstfout=0, expected_grid_points=701),
                  xtc=dict(selection="Physical", atoms=7200, nstxout_compressed=1000,
                           interval_ps=20, expected_grid_points=17501),
                  scope="Packed-GRO compile only. No dynamics, actual frames or phase handoff tested.")
    payload = json.dumps(report, indent=2, sort_keys=True)+"\n"
    if OUT.exists():
        require(OUT.read_text() == payload, "existing report differs")
    else:
        with OUT.open("x") as fp:
            fp.write(payload)
    print(report["status"], len(result), sha(OUT))


if __name__ == "__main__":
    main()

