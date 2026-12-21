"""Local-only static preflight. python3 -B verify_input/production_check.py

Does not import the package generator. Reuses the independent pilot reader audit.py.
All four grompp checks start from the packed GRO. Outputs live only in a temporary
directory, cannot be used for production, and are not evidence of phase handoff.
"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
import audit as a
from audit import require, sha, P2

OUT = Path(__file__).resolve().parent / "production_check.json"
PROD = P2 / "production"
PACK = P2 / "pack"
PROD_SHA = "3e0287bd93f4f72efa109c1f42a090c6d1badfbdca3aaa82ccc51a0ff0154cb2"
PACK_SHA = "b5fd1b8ca2ceb002841e5072515bb50f8532b40097c56b20004ae2a412bbedc7"
PILOT_SHA = "86a65a6dd7724b6d2c1574581de0599f7f4abf66047cf80d5a655a2ed8646616"
FILES = a.FILES + ["center.itp"]
STAGES = ("em", "nvt", "npt", "production")
GMX = shutil.which("gmx")
ENV = dict(os.environ, OMP_NUM_THREADS="1")


def read(path, expected):
    require(sha(path) == expected, path)
    return json.loads(path.read_text())


def parent(sid, record, base):
    src = PACK / sid
    receipt = read(src / "packing.json", record["receipt_sha256"])
    n, water = record["system_atoms"], record["water_beads"]
    require((receipt["common_id"], receipt["N"], receipt["NA"], receipt["CL"],
             receipt["system_atoms"], receipt["water_beads"], receipt["seeds"]) ==
            (sid,600,1323,723,n,water,record["seeds"]) and n == 7200+water+2046, sid)
    require({f: sha(src / f) for f in ("system.gro","index.ndx","topol.top")}
            == receipt["sha256"], "packing artifacts")
    for log in receipt["commands"][3:]:
        require(sha(src / "logs" / log["log"]) == log["sha256"], "packing provenance")
    require((src/"topol.top").read_text().split() ==
            (base/"topol.top").read_text().replace("53672", str(water)).split(), "water count")
    coords = (src / "system.gro").read_text().splitlines()
    solute = hashlib.sha256("\n".join(coords[2:7202]).encode()).hexdigest()
    require(solute == receipt["solute_sha256"] and int(coords[1]) == n and
            coords[-1].split() == (base/"system.gro").read_text().splitlines()[-1].split(),
            "packing coordinates or box")
    require([row[5:15].split() for row in coords[7202:-1]] ==
            [["W","W"]]*water + [["NA","NA"]]*1323 + [["CL","CL"]]*723, "solute boundary")
    return solute


def inputs(sid, k, label, record, base, pilot, pack):
    job = f"{sid}_k{k}_{label}"
    folder, src = PROD / job, PACK / sid
    centre = a.CENTRES[label]
    require(not folder.is_symlink() and {p.name for p in folder.iterdir()} == set(FILES)
            and all(not (folder/f).is_symlink() for f in FILES), job)
    hashes = {f: sha(folder/f) for f in FILES}
    require(hashes == record["hashes"] and record["k"] == k and record["r0"] == centre, job)
    # These source hashes bind all new terms to already-audited pilot branches.
    anchor = pilot[f"p1_k{k}_{label}"]["hashes"]
    require(all(hashes[f] == anchor[f] for f in ("PEP_0.itp","center.itp")), "pilot Hamiltonian")
    require(all(hashes[f] == sha(base/f) for f in a.FF), "force-field changes")
    top = list(a.rows(src / "topol.top"))
    top.insert(1, '#include "center.itp"')
    require(list(a.rows(folder / "topol.top")) == top, "molecule inventory")
    n, details = a.check_coordinates(src, folder, "FVC", centre)
    require(n == record["n"] == pack["system_atoms"]+600, job)
    a.check_index(folder, n, "Physical")
    seeds = record["seeds"]
    require(len(seeds) == 4 and all(0 < s < 2**31-1 for s in seeds), "seeds")
    for i, f in enumerate(a.MDP):
        expected = a.mdp(base/f)
        if i == 0:
            expected["emstep"] = "0.0001"
        else:
            expected.update({"ld-seed": str(seeds[i-1]), "compressed-x-grps": "Physical",
                             "lincs-order": "6", "lincs-iter": "2"})
            if i == 1:
                expected["gen-seed"] = str(seeds[3])
            if i == 3:
                expected["nstlog"] = "10000"
                require(expected["nsteps"] == "17500000", "350 ns")
        require(a.mdp(folder/f) == expected, f"{job} {f}")
    return details


def compiled_md(text, stage, n, seeds, em_binary):
    i = STAGES.index(stage)
    for key, val in {"ld-seed": seeds[i-1], "nsteps": 17500000 if i == 3 else 50000,
                     "dt": 0.01 if i == 1 else 0.02, "lincs-iter": 2, "lincs-order": 6,
                     "nstxout-compressed": 1000 if i == 3 else 5000}.items():
        m = re.search(rf"(?m)^ +{key} += +(\S+)", text)
        require(m and float(m[1]) == val, (stage, key))
    require("grp[Compressed X] nr=2, name=[ Physical rest]" in text and
            "grp[T-Coupling  ] nr=2, name=[ Solute Solvent]" in text, "compiled group names")
    groups = re.findall(r"groupnr\[ *(\d+)\] = +([0-9 ]+)", text)
    require(len(groups) == n, "missing TPR groups")
    observed = []
    for j, (idx, raw) in enumerate(groups, 1):
        g = raw.split()
        require(int(idx) == j-1 and int(g[0]) == int(j > 7800), "compiled thermostat indices")
        if g[7] == "0":
            observed.append(j)
    require(observed == a.VISIBLE, "compiled XTC ordering")
    atoms, terms, excl, lj = a.binary(text)
    pos = [t for t in terms if t[0] == "POSRES"]
    require([t[1] for t in pos] == ([(0,), (6,), (10,)] if i in (1,2) else []),
            "backbone position restraints")
    require((atoms, [t for t in terms if t not in pos], excl, lj) == em_binary,
            f"{stage} altered interaction")


def compile_job(job, entry, ref):
    folder = PROD / job
    artifacts = {}
    with tempfile.TemporaryDirectory(prefix="wfd_static_") as tmp:
        run = Path(tmp)
        for f in FILES:
            shutil.copyfile(folder/f, run/f)
            require(sha(run/f) == entry["hashes"][f], "snapshot changed")
        for stage in STAGES:
            argv = [GMX, "grompp", "-f", stage+".mdp", "-c", "system.gro", "-p", "topol.top",
                    "-n", "index.ndx", "-o", stage+".tpr", "-po", stage+"_out.mdp"]
            if stage in ("nvt","npt"):
                argv.extend(["-r","system.gro"])
            proc = subprocess.run(argv, cwd=run, env=ENV, text=True, capture_output=True, timeout=30)
            log = proc.stdout + proc.stderr
            require(proc.returncode == 0 and not re.search(r"(?m)^WARNING", log),
                    (job, stage, log[-1500:]))
            tpr = run / (stage+".tpr")
            if stage == "em":
                a.check_em(ref, run, entry["n"], entry["r0"], entry["k"])
                em_binary = a.binary(a.dump(tpr))
            else:
                compiled_md(a.dump(tpr), stage, entry["n"], entry["seeds"], em_binary)
            artifacts[stage] = dict(sha256=sha(tpr), notes=len(re.findall(r"(?m)^NOTE ",log)))
    return job, artifacts


def main():
    pack = read(PACK / "packing_manifest.json", PACK_SHA)
    prod = read(PROD / "manifest.json", PROD_SHA)
    pilot = read(P2 / "pilot/manifest.json", PILOT_SHA)
    require(set(pack) == {f"s{i}" for i in range(1,7)}, "six packings")
    require(set(prod) == {f"{s}_k{k}_{b}" for s in pack for k in (5,25) for b in a.CENTRES},
            "crossed arm set")
    bases, refs = {}, {}
    for k, sig in a.EM_REF.items():
        bases[k] = a.sources(1,k)
        old = a.OLD / f"WFD_r1_k{k}/em.tpr"
        require(sha(old) == sig, "P1 EM reference")
        refs[k] = a.binary(a.dump(old))
        for lab, centre in a.CENTRES.items():
            pilot_job = f"p1_k{k}_{lab}"
            folder = P2 / "pilot" / pilot_job
            a.topology(bases[k], folder, k, centre)
            require(all(sha(folder/f) == pilot[pilot_job]["hashes"][f]
                        for f in ("PEP_0.itp","center.itp")), "pilot digest")
    arms, parents = {}, {}
    used = {seed for rec in pilot.values() for seed in rec["seeds"]}
    starts = set()
    for sid, record in pack.items():
        digest = parent(sid, record, bases[5])
        require(digest not in starts, "duplicate packing")
        starts.add(digest)
        fixed = None
        for k in (5,25):
            for label in a.CENTRES:
                job = f"{sid}_k{k}_{label}"
                rec = prod[job]
                arms[job] = inputs(sid,k,label,rec,bases[k],pilot,record)
                common = {f:v for f,v in rec["hashes"].items() if f != "PEP_0.itp"}
                if fixed is None:
                    fixed = common
                require(common == fixed, "within-parent branch difference")
        seeds = prod[f"{sid}_k5_N"]["seeds"]
        new = set(seeds + list(record["seeds"].values()))
        require(len(new) == 6 and not used.intersection(new), "shared RNG across packings")
        used.update(new)
        parents[sid] = dict(record, solute_sha256=digest, motion_seeds=seeds,
                            tpr_atoms=record["system_atoms"]+600)
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [pool.submit(compile_job, job, rec, refs[rec["k"]]) for job,rec in prod.items()]
        for future in futures:
            job, artifacts = future.result()
            arms[job]["static_tpr"] = artifacts
            print(job, "checked", flush=True)
    require(sha(PROD / "manifest.json") == PROD_SHA and all(
        sha(PROD/job/f) == val for job,rec in prod.items() for f,val in rec["hashes"].items()),
        "production input changed during check")
    report = dict(status="PASS_LOCAL_STATIC_PRODUCTION_INPUTS_ONLY", mdrun=False,
        scope="All stages compiled independently from the packed GRO, not from intermediate states. "
              "No checkpoints, production-ready TPRs, runtime stability or scientific validation.",
        manifest_sha256=PROD_SHA, production_manifest="production/manifest.json",
        packing_manifest_sha256=PACK_SHA, pilot_manifest_sha256=PILOT_SHA,
        p1_r1_source_fingerprints={k:a.SOURCE[1,k] for k in bases}, p1_em_sha256=a.EM_REF,
        gmx_sha256=sha(Path(GMX)), gmx_version=subprocess.check_output(
            [GMX,"--version"],text=True,stderr=subprocess.STDOUT).split("GROMACS version:")[1].split()[0],
        checker_sha256=sha(Path(__file__)), reader_sha256=sha(Path(a.__file__)),
        branches=24, packed_starts=6, stages=list(STAGES), static_compilations=96, warnings=0,
        input_files=24*len(FILES), nsteps=17500000, production_ns=350, compressed_atoms=7200,
        checks=["Per-packing water, ions, and restoration of all original GRO records",
                "Only PEP_0.itp differs across matched four-arm branches",
                "Compared original P1b 32 terms, charges, masses, exclusions and 64 LJ entries",
                "ZP2 inert, harmonic 8000 at 0.80/0.95 nm, W1-F2 scFix 5/25",
                "MD compiled groups, XTC indices, seeds, timestep, restraints and Hamiltonian"],
        parents=parents, arms=arms)
    payload = json.dumps(report,sort_keys=True,indent=2)+"\n"
    if OUT.exists():
        require(OUT.read_text() == payload, "report changed; review before replacing")
    else:
        with OUT.open("x") as f:
            f.write(payload)
    print(report["status"], sha(OUT))


if __name__ == "__main__":
    main()

