#!/usr/bin/env python3
"""Build P2a s1..s6, locally and once. No mdrun. Use --check for readback."""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

sys.dont_write_bytecode = True
OUT = Path(__file__).resolve().parent
BASE = OUT.parents[1]
SRC = BASE / "paper2_P1_continuation_and_packing_originals_20261217/bj1/second_paper_G6_AOFF12_20261022"
PKG = SRC / "package"
REF = BASE / "paper2_P1a_continuation_and_P1b_strength_20261217/inputs/WFD_r1_k25"
MONO = SRC / "common/WFD_r1/monomer_em.gro"
ARTIFACTS = ["system.gro", "topol.top", "index.ndx"]
SHARED = ["martini_v3.0.0.itp", "martini_v3.0.0_ions_v1.itp",
          "martini_v3.0.0_solvents_v1.itp"]
STEPS = ["insert-molecules", "solvate", "grompp", "genion", "select"]


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def seed(sid, key):
    raw = f"P2a_WFD_20261218:{sid}:{key}".encode("ascii")
    return int(hashlib.sha256(raw).hexdigest(), 16) % 2147483646 + 1


def inputs():
    mf = PKG / "manifest.json"
    require(sha(mf) == "c6a7b673e72758cacd33b4f43312cb838b13ddf97ff8b48fa973e19e34f605f8", mf)
    for entry in load(mf)["files"] + load(mf)["external_assets"]:
        path = PKG / (entry.get("path") or entry["package_relpath"])
        require(sha(path) == entry["sha256"], path)
    for i in range(1, 4):
        path = SRC / f"common/WFD_r{i}/monomer_em.gro"
        require(sha(path) == "f98d47304ac5293e8b8fe52597c919902d713d34cb556750bfeffec6746c6be7", path)
    for name in ARTIFACTS + SHARED:
        require(sha(REF / name) == sha(MONO.parent / name), name)
    for name in SHARED:
        require(sha(REF / name) == sha(PKG / "assets" / name), name)
    require(sha(PKG / "itp/WFD_A.itp") == sha(MONO.parent / "PEP_0.itp"), "A ITP")
    all_seeds = {f"s{i}": {key: seed(f"s{i}", key) for key in ("insert_seed", "genion_seed")}
                 for i in range(1, 7)}
    used = {v for r in load(PKG / "seed_ledger.json")["commons"] for v in r["seeds"].values()}
    fresh = {v for pair in all_seeds.values() for v in pair.values()}
    require(len(fresh) == 12 and not (used & fresh), "G6 seed collision")
    return all_seeds


def verify(folder):
    lines = (folder / "system.gro").read_text().splitlines()
    n = int(lines[1])
    require(n == len(lines) - 3 and list(map(float, lines[-1].split())) == [20.] * 3, folder)
    atoms = lines[2:-1]
    require(all(int(row[15:20]) == i and len(row) == 44
                and all(math.isfinite(float(row[j:j+8])) for j in (20, 28, 36))
                for i, row in enumerate(atoms, 1)), "GRO atom IDs / finite xyz")
    require([row[5:15] for row in atoms[:7200]] ==
            [row[5:15] for row in MONO.read_text().splitlines()[2:-1]] * 600, "WFD order")
    water = n - 7200 - 1323 - 723
    require(water > 0 and [row[5:15].split() for row in atoms[7200:]] ==
            [["W", "W"]] * water + [["NA", "NA"]] * 1323 + [["CL", "CL"]] * 723, "solvent/ions")
    require((folder / "topol.top").read_text().split() ==
            (REF / "topol.top").read_text().replace("53672", str(water)).split(), "topology")
    tokens = (folder / "index.ndx").read_text().split()
    require(tokens == ["[", "Solute", "]"] + list(map(str, range(1, 7201))) +
            ["[", "Solvent", "]"] + list(map(str, range(7201, n+1))), "index groups")
    return {"N": 600, "water_beads": water, "NA": 1323, "CL": 723, "system_atoms": n,
            "solute_sha256": hashlib.sha256("\n".join(atoms[:7200]).encode()).hexdigest(),
            "sha256": {name: sha(folder / name) for name in ARTIFACTS}}


def run_cmd(logdir, i, name, argv, env, cwd, outputs, stdin):
    # Reuse the archived post-conditioning monomer. Only dispatch G6 steps 4..8.
    if i <= 3:
        require(name == ("monomer_box", "monomer_grompp", "monomer_em")[i - 1], name)
        if i == 3:
            shutil.copyfile(MONO, Path(cwd) / "monomer_em.gro")
        return {"name": name, "status": "reused_conditioned_monomer"}
    require(4 <= i <= 8 and argv[1] == STEPS[i - 4], argv)
    result = subprocess.run(argv, input=stdin or "", text=True, cwd=cwd, env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    log = Path(logdir) / f"{i:02d}_{name}.log"
    log.write_text(result.stdout)
    require(result.returncode == 0 and all((Path(cwd) / fn).is_file() for fn in outputs),
            result.stdout[-2000:])
    if "-seed" in argv:
        require("Using random seed " + argv[argv.index("-seed")+1] in result.stdout, name)
    warnings = [line for line in result.stdout.splitlines() if "WARNING" in line]
    require(not warnings or (i in (4,5) and warnings ==
            ["WARNING: Masses and atomic (Van der Waals) radii will be guessed"]), warnings)
    return {"name": name, "argv": argv, "stdin": stdin, "log": log.name, "sha256": sha(log),
            "returncode": result.returncode}


def build(sid, seeds, g6, provenance):
    gmx = provenance["gmx"]
    obj = SimpleNamespace(GMX=gmx, ENV=dict(os.environ, OMP_NUM_THREADS="1", GMX_MAXBACKUP="-1",
                          GMXLIB=str(Path(gmx).resolve().parents[1] / "share/gromacs/top")),
                          BINDING={"copy_from_common": ARTIFACTS + SHARED}, run_cmd=run_cmd)
    config = dict(load(PKG / "config/WFD_r1.json"), id=sid, seeds=seeds)
    with tempfile.TemporaryDirectory(prefix=f".{sid}-", dir=OUT) as work:
        tmp = Path(work)
        for sub in ("common", "logs", "ready"):
            (tmp / sub).mkdir()
        data = g6.common_start(tmp, obj, config)
        src, ready = tmp / "common" / sid, tmp / "ready"
        for file in ARTIFACTS:
            shutil.copyfile(src / file, ready / file)
        shutil.copytree(tmp / "logs" / sid, ready / "logs")
        values = verify(ready)
        require(all(values[k] == data[k] for k in ("N","NA","CL","water_beads","system_atoms")), sid)
        # genion renumbers residue IDs to 1..3 per peptide, as in G6.
        inserted = (src / "inserted.gro").read_text().splitlines()[2:-1]
        final = (ready / "system.gro").read_text().splitlines()[2:7202]
        require([r[5:] for r in inserted] == [r[5:] for r in final], "inserted peptides changed")
        require([r[:5] for r in final] ==
                [r[:5] for r in (REF / "system.gro").read_text().splitlines()[2:7202]], "residue IDs")
        record = dict(values, **provenance, common_id=sid, sequence="WFD", seeds=seeds,
                      commands=data["commands"], status="PACKED_ONLY", mdrun=False)
        g6.record(ready / "packing.json", record)
        ready.rename(OUT / sid)


def main(check):
    seeds = inputs()
    spec = importlib.util.spec_from_file_location("g6", PKG / "build_g6.py")
    g6 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(g6)
    gmx = shutil.which("gmx")
    ver = subprocess.check_output([gmx, "--version"], text=True, stderr=subprocess.STDOUT)
    source = dict(gmx=gmx, gmx_sha256=sha(Path(gmx)), gmx_version=next(
                  line.split()[-1] for line in ver.splitlines() if "GROMACS version:" in line),
                  old_gmx_version="2026.0-conda_forge", g6_manifest_sha256=sha(PKG / "manifest.json"),
                  packing_A_sha256=sha(PKG / "itp/WFD_A.itp"), monomer_sha256=sha(MONO),
                  monomer_path=str(MONO), recipe=str(PKG / "build_g6.py"))
    seen = {verify(SRC / f"common/WFD_r{i}")["solute_sha256"] for i in range(1, 4)}
    summary = {}
    for sid, pair in seeds.items():
        dest = OUT / sid
        if not check and not dest.exists():
            build(sid, pair, g6, source)
        data = load(dest / "packing.json")
        fields = dict(verify(dest), **source, seeds=pair, common_id=sid)
        require(all(data[k] == v for k, v in fields.items()), sid)
        for cmd in data["commands"][3:]:
            require(sha(dest / "logs" / cmd["log"]) == cmd["sha256"], cmd)
        require(data["solute_sha256"] not in seen, "duplicate solute coordinates")
        seen.add(data["solute_sha256"])
        summary[sid] = dict(seeds=pair, water_beads=data["water_beads"],
                            system_atoms=data["system_atoms"], receipt_sha256=sha(dest / "packing.json"))
        print(sid, summary[sid], flush=True)
    if not check:
        g6.record(OUT / "packing_manifest.json", summary)
    require(load(OUT / "packing_manifest.json") == summary, "manifest")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    main(parser.parse_args().check)
