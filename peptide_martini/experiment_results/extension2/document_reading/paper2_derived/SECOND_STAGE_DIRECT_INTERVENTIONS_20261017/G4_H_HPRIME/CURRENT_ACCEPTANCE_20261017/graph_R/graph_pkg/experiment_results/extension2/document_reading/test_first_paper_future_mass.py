"""Bounded synthetic and archived-real-dump tests; no SSH, MD or trajectories."""
import base64
import copy
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import first_paper_future_mass as M

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / "paper1_batch_derived/B3_future_analysis"
RESIDUES = {value: key for key, value in M.AA3.items()}


def embedded(text, name):
    raw = text.encode()
    return {"path": "/synthetic-or-captured/" + name, "size": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(), "text": text}


def fixture(sequence="AMF", model="M3", n=600, vsite=False):
    rows = [f"{i} {'Q5' if model == 'M3' else 'P5'} {i} {RESIDUES[a]} BB {i} 0"
            for i, a in enumerate(sequence, 1)]
    nb = len(rows)
    native_type = "TC5" if model == "M3" else "SC4"
    rows += [f"{nb + 1} {native_type} {len(sequence)} {RESIDUES[sequence[-1]]} SC1 {nb + 1} 0",
             f"{nb + 2} {native_type} {len(sequence)} {RESIDUES[sequence[-1]]} SC2 {nb + 2} 0 36"]
    if vsite:
        rows += [f"{nb + 3} TC5v {len(sequence)} {RESIDUES[sequence[-1]]} SC3 {nb + 3} 0 0"]
    native = "[ moleculetype ]\nPEP 1\n[ atoms ]\n" + "\n".join(rows) + "\n"
    if vsite:
        native += f"[ virtual_sitesn ]\n{nb + 3} 2 1 2 3 4\n"
    adapted = M.ADAPTER.adapt_peptide_itp(native)["adapted_text"] if model == "M3" else native
    ff = "[ atomtypes ]\nQ5 72 0 A 0 0\nQ4 72 0 A 0 0\nP5 72 0 A 0 0\nTC5 36 0 A 0 0\nSC4 54 0 A 0 0\nTC5v 36 0 A 0 0\n"
    registry = M.build_registry_from_itp(embedded(native, "native.itp"),
        embedded(adapted, "adapted.itp"), embedded(ff, "ff.itp"),
        sequence=sequence, model=model, n_molecules=n, molecule_name="PEP")
    return registry, dump_fixture(registry)


def dump_fixture(registry):
    beads = registry["beads"]
    n, nb = registry["n_molecules"], len(beads)
    lines = ["topology:", f"   #atoms = {n * nb + 2}", "   #molblock = 2",
        "   molblock (0):", '      moltype = 0 "PEP"', f"      #molecules = {n}",
        "   molblock (1):", '      moltype = 1 "W"', "      #molecules = 2",
        "   moltype (0):", '      name="PEP"', "      atoms:", f"         atom ({nb}):"]
    types = {name: i for i, name in enumerate(dict.fromkeys(b["adapted_type"] for b in beads))}
    for i, bead in enumerate(beads):
        role = "VSite" if bead["particle_role"] == "virtual_site" else "Atom"
        mass = bead["model_mass"]
        lines.append(f"            atom[{i:6d}]={{type= {types[bead['adapted_type']]}, typeB= {types[bead['adapted_type']]}, ptype= {role}, m= {mass}, q= 0.0, mB= {mass}, qB= 0.0, resind= {bead['residue_index'] - 1}, atomnumber= -1}}")
    lines += [f"         atom ({nb}):"]
    lines += [f'            atom[{i}]={{name="{b["bead_name"]}"}}' for i, b in enumerate(beads)]
    lines += [f"         type ({nb}):"]
    lines += [f'            type[{i}]={{name="{b["adapted_type"]}",nameB="{b["adapted_type"]}"}}' for i, b in enumerate(beads)]
    lines += [f'            residue[{i}]={{name="{RESIDUES[a]}", nr={i + 1},ic=" "}}' for i, a in enumerate(registry["sequence"])]
    lines += ["   moltype (1):", '      name="W"', "      atoms:", "         atom (1):",
        "            atom[0]={type= 9, typeB= 9, ptype= Atom, m= 72.0, q= 0.0, mB= 72.0, qB= 0.0, resind= 0, atomnumber= -1}",
        "         atom (1):", '            atom[0]={name="W"}', "         type (1):",
        '            type[0]={name="W",nameB="W"}', '            residue[0]={name="W", nr=1,ic=" "}']
    return "\n".join(lines) + "\n"


class FutureMassTests(unittest.TestCase):
    def test_both_counts_models_and_lengths(self):
        for n in (600, 1200):
            for sequence in ("AMF", "EASF"):
                for model in ("M2", "M3"):
                    registry, text = fixture(sequence, model, n)
                    context = M.parse_tpr_mass_dump(text, registry)
                    nb = len(registry["beads"])
                    self.assertEqual(len(context["molecule_masses_amu"]), n)
                    self.assertEqual(len(context["flat_masses_amu"]), n * nb)
                    self.assertEqual(context["global_particle_indices"][-1], list(range((n - 1) * nb, n * nb)))
                    self.assertTrue(context["uniform_monomer_masses"])

    def test_adapted_default_not_native_reference(self):
        registry, text = fixture()
        result = M.parse_tpr_mass_dump(text, registry)
        self.assertEqual(result["monomer_masses_amu"][-2:], [54., 36.])
        self.assertEqual(registry["beads"][-2]["native_type"], "TC5")
        self.assertEqual(registry["beads"][-2]["adapted_type"], "SC4")
        with self.assertRaisesRegex(ValueError, "TPR_mass_ne_source_model"):
            M.parse_tpr_mass_dump(text.replace("m= 54.0", "m= 36.0").replace("mB= 54.0", "mB= 36.0"), registry)

    def test_vsite_zero(self):
        registry, text = fixture(vsite=True)
        result = M.parse_tpr_mass_dump(text, registry)
        self.assertEqual(result["monomer_masses_amu"][-1], 0)
        self.assertEqual(result["ptypes"][-1], "VSite")
        with self.assertRaisesRegex(ValueError, "mass|role"):
            M.parse_tpr_mass_dump(text.replace("ptype= VSite", "ptype= Atom"), registry)

    def test_unknown_particle_type_rejected(self):
        registry, text = fixture()
        with self.assertRaisesRegex(ValueError, "TPR_particle_type_invalid"):
            M.parse_tpr_mass_dump(text.replace("ptype= Atom", "ptype= Shell", 1), registry)

    def test_atom_name_type_residue_and_order_rejected(self):
        registry, text = fixture()
        for bad in (text.replace('atom[0]={name="BB"}', 'atom[0]={name="SC1"}'),
                    text.replace('type[0]={name="Q4",nameB="Q4"}', 'type[0]={name="TC5",nameB="TC5"}'),
                    text.replace("resind= 0", "resind= 1", 1)):
            with self.assertRaisesRegex(ValueError, "TPR_particle_identity_mismatch"):
                M.parse_tpr_mass_dump(bad, registry)
        with self.assertRaisesRegex(ValueError, "reader_particle_order_mismatch"):
            M.parse_tpr_mass_dump(text, registry, expected_particle_indices=[1, 0])

    def test_alchemical_mass_rejected(self):
        registry, text = fixture()
        with self.assertRaisesRegex(ValueError, "atom_A_B_m_q_ne"):
            M.parse_tpr_mass_dump(text.replace("mB= 72.0", "mB= 71.0", 1), registry)

    def test_duplicate_truncated_and_count_mismatch(self):
        registry, text = fixture()
        atom = next(line for line in text.splitlines() if "atom[     0]" in line)
        for bad in (text.replace(atom, atom + "\n" + atom), text.replace("#molecules = 600", "#molecules = 599"),
                    text.replace("#atoms = 3002", "#atoms = 3003"), text.replace('type[4]={name="SC4",nameB="SC4"}', "")):
            with self.assertRaises((ValueError, KeyError)):
                M.parse_tpr_mass_dump(bad, registry)

    def test_nonprefix_and_duplicate_block_rejected(self):
        registry, text = fixture()
        for bad in (text.replace("molblock (0)", "molblock (2)"), text.replace("molblock (1)", "molblock (0)")):
            with self.assertRaises(ValueError):
                M.parse_tpr_mass_dump(bad, registry)

    def test_registry_tampering_and_native_override_rejected(self):
        registry, text = fixture()
        altered = copy.deepcopy(registry)
        altered["beads"][-1]["model_mass"] = 54
        with self.assertRaisesRegex(ValueError, "registry_digest_mismatch"):
            M.parse_tpr_mass_dump(text, altered)
        altered["registry_digest"] = M.digest({k: v for k, v in altered.items() if k != "registry_digest"})
        with self.assertRaisesRegex(ValueError, "source_rebuild"):
            M.parse_tpr_mass_dump(text, altered)

    def test_missing_ff_and_adaptation_change_rejected(self):
        registry, _ = fixture()
        sources = registry["source_texts"]
        with self.assertRaisesRegex(ValueError, "FF_type_missing"):
            M.build_registry_from_itp(embedded(sources["native_itp"], "native"), embedded(sources["adapted_itp"], "adapted"),
                embedded("[ atomtypes ]\nQ5 72\n", "ff"), sequence="AMF", model="M3", n_molecules=600, molecule_name="PEP")
        with self.assertRaisesRegex(ValueError, "adaptation"):
            M.build_registry_from_itp(embedded(sources["native_itp"], "native"), embedded(sources["native_itp"], "adapted"),
                embedded(sources["ff"], "ff"), sequence="AMF", model="M3", n_molecules=600, molecule_name="PEP")

    def test_full_binding_capture_live_mock_and_tamper(self):
        temporary = tempfile.TemporaryDirectory(prefix="future_mass_synthetic_")
        self.addCleanup(temporary.cleanup)
        work = Path(temporary.name)
        registry, text = fixture(vsite=True)
        paths = {}
        for key, value in registry["source_texts"].items():
            paths[key] = work / (key + ".itp")
            paths[key].write_text(value)
        registry = M.build_registry_from_itp(paths["native_itp"], paths["adapted_itp"], paths["ff"],
            sequence="AMF", model="M3", n_molecules=600, molecule_name="PEP")
        tpr = work / "synthetic_not_production.tpr"
        tpr.write_bytes(b"SYNTHETIC fixture; no actual TPR or production evidence")
        ti, gi = M.file_identity(tpr), M.file_identity(Path(sys.executable).resolve())
        receipt = {"tpr": ti, "gmx": gi, "argv": [gi["path"], "dump", "-s", ti["path"]], "returncode": 0,
                   "stdout_size": len(text.encode()), "stdout_sha256": hashlib.sha256(text.encode()).hexdigest()}
        result = M.load_tpr_mass_context(ti, registry, gmx_identity=gi, dump_text=text, dump_identity=receipt)
        self.assertEqual(result["mass_authority"], "ACTUAL_TPR")
        self.assertFalse(result["formal_science_admitted"])
        self.assertNotIn("source_authenticated", result)
        with patch.object(M.subprocess, "run", return_value=subprocess.CompletedProcess([], 0, text.encode(), b"")) as run:
            live = M.load_tpr_mass_context(ti, registry, gmx_identity=gi)
            self.assertEqual(live["binding_mode"], "LIVE_READ_ONLY_GMX_DUMP")
            self.assertEqual(run.call_count, 1)
            self.assertEqual(run.call_args.args[0][1], "dump")
        with self.assertRaisesRegex(ValueError, "dump_stdout_identity_mismatch"):
            M.load_tpr_mass_context(ti, registry, gmx_identity=gi, dump_text=text + "\n", dump_identity=receipt)
        tpr.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "identity_size_mismatch"):
            M.load_tpr_mass_context(ti, registry, gmx_identity=gi, dump_text=text, dump_identity=receipt)

    def test_archived_actual_M2_M3_dump_formats(self):
        root = HERE.parents[2]
        required = [HERE / ("paper2_" + model + "effective_TPR_topology_read_2026-09-07.json.gz.b64") for model in ("M2", "M3")]
        required += [root / "scripts/martini_v2.1.itp", root / "martini3/martini_v3.0.0.itp"]
        if not all(path.is_file() for path in required):
            self.skipTest("Archived actual TPR captures/FF not supplied in this package; no synthetic substitute")
        evidence = {"schema": "future-mass-archived-parser-validation-v1", "status": "PASS",
            "scope": "Archived 2026-09-07 actual TPR topology excerpts; NOT new B3 production binding.",
            "network_connections": 0, "TPR_binary_reread": False, "trajectory_reads": 0,
            "MD_invocations": 0, "new_B3_production_validated": False, "records": []}
        for model in ("M2", "M3"):
            path = HERE / ("paper2_" + model + "effective_TPR_topology_read_2026-09-07.json.gz.b64")
            data = json.loads(gzip.decompress(base64.b64decode(path.read_bytes())))
            ff = root / ("scripts/martini_v2.1.itp" if model == "M2" else "martini3/martini_v3.0.0.itp")
            for record in data["records"]:
                sequence = record["sequence"]
                native = record["sources"]["PEP_A.itp"] if model == "M2" else data["native_itps"][sequence]
                adapted = native if model == "M2" else embedded(M.ADAPTER.adapt_peptide_itp(native["text"])["adapted_text"], model + "_adapted_" + sequence)
                registry = M.build_registry_from_itp(native, adapted, ff, sequence=sequence, model=model,
                    n_molecules=1200, molecule_name="PEP_A" if model == "M2" else "PEP_0")
                sha = record["dump"]["topology_excerpt_sha256"]
                text = data["topology_excerpts_by_sha256"][sha]
                self.assertEqual(hashlib.sha256(text.encode()).hexdigest(), sha)
                parsed = M.parse_tpr_mass_dump(text, registry)
                self.assertEqual(parsed["n_molecules"], 1200)
                evidence["records"].append({"model": model, "sequence": sequence,
                    "topology_excerpt_sha256": sha, "capture_path": str(path),
                    "capture_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                    "system_natoms": parsed["system_natoms"], "beads_per_molecule": parsed["beads_per_molecule"],
                    "monomer_masses_amu": parsed["monomer_masses_amu"],
                    "source_TPR": record["files"].get("md.tpr", record["files"].get("tpr")),
                    "binding_status": "ARCHIVED_PARSE_ONLY_NOT_LIVE_TPR_REVERIFIED"})
        self.assertEqual(len(evidence["records"]), 18)
        # No writes to the immutable deployment/source tree. The original local
        # validation artifact is retained separately and is not regenerated here.


if __name__ == "__main__":
    unittest.main(verbosity=2)
