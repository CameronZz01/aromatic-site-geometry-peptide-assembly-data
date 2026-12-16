#!/usr/bin/env python3
"""Low-concentration G4 A/OFF (adapted-M3, KWW / WKW): LOCAL render of the BUILD/LAUNCH package (2026-10-04).

Authority: the user's GO, archived verbatim at paper1_batch_derived/rulings/AUTHOR_INPUT_20261004c_G4_lowconc_AOFF_go.md
(sha 4125262a...; the user's words are only "Go"; the design summary and the executor's reading are quoted there).
This script renders locally only: it opens no connection, runs no GROMACS, writes no GO file and deploys nothing.

Design (GO archive :14-22, :24-30):
  2 sequences (KWW, WKW) x 3 NEW common starts (labels slo1-slo3) x 2 arms = 12 runs x 350 ns = 4.2 us;
  600 peptides per box, nominal 20 nm, 0.15 M NaCl (the B3/B4 low-concentration condition);
  arm A   = the original adapted-M3 ITP (byte-identical to the B3/B4 production PEP_0.itp);
  arm OFF = the same ITP with ONLY the k of the two registered SC1-BB-BB-SC1 dihedrals 75 -> 0
            (phases, multiplicity, the four scFix angles and everything else unchanged).
  Common starts are built once on one host; the two arms branch at the full-system EM (A/Z v3b layout).
  Same-numbered starts of different sequences are not paired.

Derivation (thin; explicit replacement tables below; every input pinned by sha256 in PINS):
  reuse/build_az.py            byte-identical A/Z v3b BUILD program (6d916cbe...), imported, never edited
  build_g4low.py               new thin BUILD: bind / common_start (A/Z text + COMMON_START_EDITS, executed in the
                               reused namespace) / gate_modules / topology_pair (difference gate) / load_go / main
  gate/g4low_aoff_gate.py      difference-gate pieces: GATE_EDITS-derived texts (M2 parse_atoms; OFF v2 dihedral_rows,
                               itp_off_only and drop_pdihs) + the new a_side_check
  gate/M2_..., gate/M3_...     byte-identical frozen parsers (the G1 phase module is not shipped)
  launch_g4low.py              executed A/Z launcher launch_az.py (79bfb8fe...) + LAUNCH_EDITS
  gate_rehearsal_g4low.py      new read-only pre-GO rehearsal on the target host
  bin/wp2_m3_prep_pack_c600_v0_1.py   frozen formal helper (e73c65ea...) + HELPER_EDITS (600 peptides, B3 topol text)
  bin/ (formats, adapter), inputs/ (FF, packing, registry, resolver, coverage)   byte-identical copies
  inputs/native_itp/           reconstructed from the A ITP and the registry native types (sha = B3 config record)
  itp/                         A = B3/B4 PEP_0.itp bytes; OFF = A with the two registered k tokens 75 -> 0
  mdp/                         shared EM / monomer EM byte-identical; per common start NVT/NPT/production rendered from
                               the B3 M3 templates with the B3 renderer, production nsteps 30000000 -> 17500000; one set
                               per common start, used by both arms (common random numbers)
  config/                      6 packing configs in the frozen config schema (the A/Z common_config construction)
  seed_ledger.json             36 new seeds: c600 M3 roots reused, new run-id namespace, checked against every seed universe
  candidate.json               build binding, arms, expectations, overrides, allowed differences
  package_manifest.json        files + relay (the two cg_mono PDBs: sha and size known locally, bytes not held)

  python3 -B derive_g4low_aoff.py --render     write package/, deployment_package.tar.gz, deployment_archive.json,
                                               postbuild_fullkey_compare_g4low.py and MANIFEST.json into this directory
                                               (O_EXCL; refuses if any target exists)
"""
from __future__ import annotations

import argparse
import ast
import copy
import datetime
import gzip
import hashlib
import importlib.util
import io
import json
import os
import re
import sys
import tarfile
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent                    # document_reading/paper2_derived/G4LOW_AOFF_PREP_20261004
D2 = HERE.parent                                          # document_reading/paper2_derived
DOCS = D2.parent                                          # document_reading
X2 = DOCS.parent                                          # experiment_results/extension2
PROJECT = DOCS.parents[2]                                 # peptide_martini
WP2 = PROJECT / "analysis" / "morphology" / "wp2"
AZ_DIR = D2 / "AZ_scfix_v3_20260930"
AZ = AZ_DIR / "package_v3b"
OFFP = D2 / "OFF_scfix_PREP_v2_20261003"
TRI = D2 / "PENTA_G4_E_topology_20261003" / "tri_reference" / "M3"
B3 = DOCS / "paper1_batch_derived" / "B3_source"
RULINGS = DOCS / "paper1_batch_derived" / "rulings"
RELAY_DIR = D2 / "AZ_scfix_20260929" / "relay_20260929"

GO_ARCHIVE = RULINGS / "AUTHOR_INPUT_20261004c_G4_lowconc_AOFF_go.md"
RULING_30A = RULINGS / "AUTHOR_INPUT_20260930a_w24_adopt_AZ_optionA_v3_bj1.md"
RULING_29C = RULINGS / "AUTHOR_INPUT_20260929c_AZ_mdp_build_launch_repro_rule.md"
RULING_01A = RULINGS / "AUTHOR_INPUT_20261001a_A1A20_rulings_WFD_lanes_receiptA_readnote.md"
RULING_04A = RULINGS / "RULING_20261004a_relayed_G4_retention_addendum.md"
G4_NOTE = DOCS / "paper2_G4_pentapeptide_preread_note_2026-10-03.md"
AZ_README = AZ_DIR / "README_v3b.md"
AZ_COMPARATOR = AZ_DIR / "postbuild_check" / "postbuild_fullkey_compare.py"
OFF_BUILD = OFFP / "build_off.py"
OFF_SELFTEST = OFFP / "selftest_off.py"
OFF_CANDIDATE = OFFP / "candidate.json"
OFF_SEED_PAIRING = OFFP / "seed_pairing.json"
OFF_V2_GATE_RECORD = D2 / "OFF_scfix_EXEC_20261003" / "fetched_v0_2" / "receipts" / "gate_KFF_saz1.json"
TRI_ITP = {s: TRI / s / "PEP_0.itp" for s in ("KWW", "WKW")}
TRI_REMOTE_SHA = TRI / "remote_sha.txt"
B3_CONFIGS = {(s, r): B3 / "config" / "m3" / ("%s_%s.json" % (s, r))
              for s in ("KWW", "WKW") for r in ("s7", "s8", "s9", "s10", "s11", "s12")}
B3_TEMPLATES = {ph: B3 / "mdp" / "m3" / ("%s.mdp.in" % ph) for ph in ("nvt", "npt", "production")}
B3_RENDER = B3 / "bin" / "b3_render_mdp.py"
B3_HELPER = B3 / "bin" / "wp2_m3_b3_pack_helper_v0_1.py"
B3_SPEC = B3 / "control" / "B3_BUILD_SPEC_v0.1.md"
MONO_READ = DOCS / "paper2_M3_single_peptide_reference_conformation_read_2026-09-07.json"
LOW_XLAYER_M3 = D2 / "LOW_XLAYER_20260929" / "full" / "readout_m3.jsonl"
PENTA3_READOUT_M3 = D2 / "PENTA3_READOUT_20261002" / "readout_m3.jsonl"
PE_MODULE = DOCS / "second_paper_pentapeptide_EC_topology_diff_20260930.py"
HEPTA_DIFF = D2 / "HEPTA_E_topology_20261003" / "second_paper_heptapeptide_E_topology_diff_v0_2_20261003.py"
C600_PY = DOCS / "first_paper_b3_seed_manifest.py"
B2P_PY = DOCS / "first_paper_b2prime_seed_manifest.py"
SMOKE_PY = WP2 / "wp2_m3_smoke_wrapper_renderer_v0_1.py"
SEED_LEDGERS = {
    "new12": DOCS / "paper1_batch_derived" / "New12_source" / "seed" / "new12_seed_manifest.json",
    "new12_m2_high": DOCS / "paper1_batch_derived" / "New12_source" / "seed" / "new12_m2_high_seed_manifest.json",
    "new12_m2_low": DOCS / "paper1_batch_derived" / "New12_source" / "seed" / "new12_m2_low_seed_manifest.json",
    "penta3": D2 / "PENTA3_source_20261002" / "seed" / "penta3_seed_manifest.json",
    "penta3_m2_low": D2 / "PENTA3_source_20261002" / "seed" / "penta3_m2_low_seed_manifest.json",
    "pentag4": D2 / "PENTAG4_source_20261003" / "seed" / "pentag4_seed_manifest.json",
    "pentag4_m2_low": D2 / "PENTAG4_source_20261003" / "seed" / "pentag4_m2_low_seed_manifest.json",
}
AZ_LEDGER = AZ / "seed_ledger.json"
M2_TECH_SEEDS = X2 / "M2_REFERENCE_PRODUCTION_SEED_DISJOINTNESS_EVIDENCE_v0.1.json"
M3_SMOKE_SEEDS = X2 / "M3_SMOKE_SEED_PREREGISTRATION_v0.1.json"

# Byte-identical copies into the package: package relpath -> source file.
COPY = {
    "reuse/build_az.py": AZ / "build_az.py",
    "bin/wp2_m3_prep_physical_formats_v0_1.py": AZ / "bin" / "wp2_m3_prep_physical_formats_v0_1.py",
    "bin/wp2_m3_topology_adapter_v0_1.py": AZ / "bin" / "wp2_m3_topology_adapter_v0_1.py",
    "gate/M2_effective_topology_summary_20260907.py": AZ / "gate" / "M2_effective_topology_summary_20260907.py",
    "gate/M3_effective_topology_summary_20260907.py": AZ / "gate" / "M3_effective_topology_summary_20260907.py",
    "inputs/forcefield/martini_v3.0.0.itp": AZ / "inputs" / "forcefield" / "martini_v3.0.0.itp",
    "inputs/forcefield/martini_v3.0.0_ions_v1.itp": AZ / "inputs" / "forcefield" / "martini_v3.0.0_ions_v1.itp",
    "inputs/forcefield/martini_v3.0.0_solvents_v1.itp": AZ / "inputs" / "forcefield" / "martini_v3.0.0_solvents_v1.itp",
    "inputs/packing/water.gro": AZ / "inputs" / "packing" / "water.gro",
    "inputs/packing/vdwradii.dat": AZ / "inputs" / "packing" / "vdwradii.dat",
    "inputs/registry.json": AZ / "inputs" / "registry.json",
    "inputs/resolver/m3_packing_resolver.json": RELAY_DIR / "m3_packing_resolver.json",
    "inputs/resolver/packing_coverage_receipt.json": RELAY_DIR / "packing_coverage_receipt.json",
    "mdp/shared/em.mdp": AZ / "mdp" / "shared" / "em.mdp",
    "mdp/shared/monomer_condition_em.mdp": AZ / "mdp" / "shared" / "monomer_condition_em.mdp",
}
AZ_HELPER = AZ / "bin" / "wp2_m3_prep_pack_v0_1.py"
AZ_LAUNCH = AZ / "launch_az.py"
AZ_PKG_MANIFEST = AZ / "package_manifest.json"

PINS = {
    GO_ARCHIVE: "4125262a3aa78752ea54e6c69f2a8b90107de8a5abaa5b875a1a82af8ece790f",
    RULING_30A: "885d52f4940855ed23d81638b76625b33a43e2c7a63ea48db8e9df6e16c0798b",
    RULING_29C: "c31adc2380347667103ff9b4380d60c20d66ee66854b80bbaad2032d4e1641e4",
    RULING_01A: "495e898220a6a8c2c0357f94d2109743d417311475104fa85ccc18d5bb71fd4c",
    RULING_04A: "ab57db7e77e348b0d03ece1053c886e945953fcc78b4ca902e514afaf5629078",
    G4_NOTE: "0010178c8e2799571e0ed47dccbdf7d1c4d196e1c819eb0f8806bf0c510ed085",
    AZ_README: "c49ba02d92fcfffecb453bb85c51c381212be81f1c27a13703bf1ac92018ea4a",
    AZ_COMPARATOR: "72e3a091fddac9a6db0df3ed415fd8581dfa3982d5e0e4a8c75ea658b3e2b5ad",
    AZ_PKG_MANIFEST: "878d137128770a6045b36ab52cda72420889c80fd75ca391017483f2e1426fd5",
    AZ / "build_az.py": "854ba450be6d7274a89e5c95405228bcd42503b7d0a375868df30afe680bcc53",
    AZ_LAUNCH: "79bfb8fe5c64e1e115ee477ae3311df8b61cc3743920374c3e9f8d95dc3efb66",
    AZ_HELPER: "9174f15c1b995177aabc2bf70da2fff0ba36056c389eba20a80294edeaad9d68",
    AZ / "bin" / "wp2_m3_prep_physical_formats_v0_1.py": "179ce0d0fd67833632e0d7d14270e193411b2afe0a90f1ed62752f51b442e4b4",
    AZ / "bin" / "wp2_m3_topology_adapter_v0_1.py": "e1a0db95b8a6a862ccb7880047057b86c40b29ea5abfc02ff93f3cc1930b834e",
    AZ / "gate" / "M2_effective_topology_summary_20260907.py": "811ca0ccd66f00061d28e498389867b48e8bbd95c2560966ad19ef8f305893a8",
    AZ / "gate" / "M3_effective_topology_summary_20260907.py": "4e687ccdba988e2199eb2cd87f12e9665465f103e8575f107bfd08706252cc45",
    AZ / "inputs" / "forcefield" / "martini_v3.0.0.itp": "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894",
    AZ / "inputs" / "forcefield" / "martini_v3.0.0_ions_v1.itp": "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f",
    AZ / "inputs" / "forcefield" / "martini_v3.0.0_solvents_v1.itp": "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e",
    AZ / "inputs" / "packing" / "water.gro": "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24",
    AZ / "inputs" / "packing" / "vdwradii.dat": "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7",
    AZ / "inputs" / "registry.json": "d2400f1e4d9e52a3477a42cb704065d06070aeff593bd204369695ea5de4697b",
    RELAY_DIR / "m3_packing_resolver.json": "c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec",
    RELAY_DIR / "packing_coverage_receipt.json": "c4ffcc8ad9a24c2542124543957e0ae7b33410689d00ab3fba583b72eeacd048",
    AZ / "mdp" / "shared" / "em.mdp": "615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855",
    AZ / "mdp" / "shared" / "monomer_condition_em.mdp": "c593aee875764d577f066fd7af37d67d98bbd394a4d2563297cd81f93b6f93a6",
    AZ_LEDGER: "a6b7b457e25c1d32a8ebcd8f44b373d3f9efc56b5b5073f2925f2a2c313ed42a",
    OFF_BUILD: "e4df16c95b5949c9e310c1b4f5689e11de29ba00e1009ba5f798ff717b4f7e85",
    OFF_SELFTEST: "fa09cb00535b3e8cb0546e6b797399886ad09c27d786c557ef00b1b587fcdc24",
    OFF_CANDIDATE: "e4259dc6bb0bc1239a2ac0c34e54c4f4057e24243e88312ba9ce0dc915d58226",
    OFF_SEED_PAIRING: "15c518998fee02e3226353b2e72e196f17973d693545981867652302c7ce7caa",
    OFF_V2_GATE_RECORD: "5dbc40474c4e28cda1b15b31bd955a8b803e759508a1f811daa3d33dc5383c86",
    TRI_ITP["KWW"]: "81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9",
    TRI_ITP["WKW"]: "f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5",
    TRI_REMOTE_SHA: "87cf2514df089e64d83051c90f1f4a4e6183ea6e4254374ad756686c57165be6",
    B3_CONFIGS[("KWW", "s7")]: "113de866931739c371ca5c0fd7b114e77cfa9598cdd791928d8fda9f766171e0",
    B3_CONFIGS[("KWW", "s8")]: "ff639e699b27ae19c4d4bcf863b9372a89c7db5a43fa81deab55b76d203d72ff",
    B3_CONFIGS[("KWW", "s9")]: "c6705557284949e384d7d891886817a3540adaaea32b0bc89f8ca3b9b1fcdfba",
    B3_CONFIGS[("KWW", "s10")]: "cf6846808d71bcad68ae2d441652a96af892daa62d150e6ff20a6513be6490fd",
    B3_CONFIGS[("KWW", "s11")]: "de7054db2b97f715710d851abbb89d80ff42efa159f6488d804c2634b700517b",
    B3_CONFIGS[("KWW", "s12")]: "1cfe26b0aa2a8e8969cd09df3322451b06c0c63503286a0ddd1f4e4455ea6f8d",
    B3_CONFIGS[("WKW", "s7")]: "e27acfc6c4aca9361f2d4c0d9a2cf2f967e266c4dfe26782e6accbe51de4a039",
    B3_CONFIGS[("WKW", "s8")]: "ada1b6daac5c4ca18ee4965507842af8dfd9690bee9370798bcaa958e0891246",
    B3_CONFIGS[("WKW", "s9")]: "3de2fc5be9fbfb7a8b6109b60a80d73a8c0bbc1a4960a2c8a9abab4ac5b4a11c",
    B3_CONFIGS[("WKW", "s10")]: "41092502f6c9c03ede97417f2cc88f4801bc394908bd81b09e8f66641112cd26",
    B3_CONFIGS[("WKW", "s11")]: "a57cb8f70e51c389306a4872e29364ccf2f6f0de33f111f706e9bc94138da473",
    B3_CONFIGS[("WKW", "s12")]: "09b3f85e5b547eb2417f32c9cc903a557e621845fe47c04d86db21d5b8333685",
    B3_TEMPLATES["nvt"]: "d32665894677880bc61f785fda32746b1ec9b70411f6dd75df85a9f6a2eae1e7",
    B3_TEMPLATES["npt"]: "80cd7b45ffa7fba5f3b4742938a6b8aed6fe2d801d69a659ccb121cfbf0406c0",
    B3_TEMPLATES["production"]: "352b677496ef8e545258e09cba8dd564e4c1d81eb77a629cc10831367270dca0",
    B3_RENDER: "0e674b3f02f840a4a4f08c825a2448359f46a0c7e402ce895fec6e0e76dafd9b",
    B3_HELPER: "275989a8a8c6ff6cce56ec71461772e4d146c36fb172948f0bc405aa998e19bf",
    B3_SPEC: "353bae0ad3e4c28eea8ae932b7af8dad307eefa9bf8253657151bb581c2a9c7e",
    MONO_READ: "9f73ad8434492784f47ee30b47093b37243d0bbf0b4dd6236f4ab115d44c4d2d",
    LOW_XLAYER_M3: "34053f0b943cb96d7ed4cce524c11f6ebb15bfa8906157ae88efc7aaf9e43dc2",
    PENTA3_READOUT_M3: "c6b54a8455df8a64c8495d0ff9012c852c52720b4952f805dc01720cb5f1686e",
    PE_MODULE: "6b88372f92437ac8f3c464227d582ff360d3a550534c5d1a4a3d23f4e4cde288",
    HEPTA_DIFF: "7a2fc6167df5a01ee8a56c3ac9a0ee3b01de46526e6cfa4e05937db8b4b34622",
    C600_PY: "ded82a5ecbce7e5ed98d5cc254d2461a47b76a433fb5fc761155b854bbfd78df",
    B2P_PY: "7c85086b05312a1ad2a1781293277304f2d263b30882017552bc3f99ab63b1b6",
    SMOKE_PY: "bdb1ab09e5525c09aa58efdb77f43b16ae89da079c055d70c3aceb6ecb63df28",
    SEED_LEDGERS["new12"]: "a5e3251306dcf92f3e82eea0ab349780b4f8edeaacbe870221359abd757de01c",
    SEED_LEDGERS["new12_m2_high"]: "d518317c4898046386295372091ed908ee15562b18ab7d75fec50df99f795cec",
    SEED_LEDGERS["new12_m2_low"]: "73b9f0e03dab83195f1bacb4f4643d1ac398749bcb6d9bd3181ece3d1d027624",
    SEED_LEDGERS["penta3"]: "0b98b8891a90d0a9187a7b60cb298391006a260eda181b1df3fc254f0caa11f0",
    SEED_LEDGERS["penta3_m2_low"]: "d6077036d049300bfd1983359ebed7a4037fb8999f6f6904460f40bf30945e8d",
    SEED_LEDGERS["pentag4"]: "b8ccab200f55b60da4d48bfa5438f7ed82c7ed0b14ef6ef931656e5976e4a433",
    SEED_LEDGERS["pentag4_m2_low"]: "a68065a21f1bf76d4155e696d11c0a5221716fed17edea16a904b461c160c6a0",
    M2_TECH_SEEDS: "d400bd293fa96783eae40809860b09ffc4a719256f335c5c48bac95453825dbf",
    M3_SMOKE_SEEDS: "541bd1a8fccfb2f0b156096f9ed220b9254675586cda9ee18beaa8fb2a3ab60b",
}

# ------------------------------------------------------------------------------------------------------ design constants
SEQUENCES = ("KWW", "WKW")
LABELS = ("slo1", "slo2", "slo3")                 # frozen helper requires replicate.startswith("s") (pack :220)
ARM_NAMES = ("A", "OFF")
N_PEPTIDES = 600                                  # B3/B4 low condition (B3_BUILD_SPEC :28; B3 pack.sh :56)
NS_PER_RUN = 350
NSTEPS = 17500000                                 # 350 ns at dt 0.02 ps
B3_NSTEPS = 30000000                              # 600 ns in the B3 production template
N_RUNS = len(SEQUENCES) * len(LABELS) * len(ARM_NAMES)
REMOTE_ROOT = "<node>/second_paper_scfix_dihedral_off_low_v0_1"
ALIAS = "Gromacs-m3"
HOST = "<node-host>"     # m3: PENTA3_READOUT_20261002/readout_m3.jsonl lines 1-2 (2026-10-04 07:23Z)
BOOT_LAST_SEEN = "bc8f03b4-854a-4a46-a125-13d9d9c52069"
BUILD_NTOMP = 16                                  # A/Z BUILD value (NVT/NPT mdrun of each arm), unchanged
LAUNCH_NTOMP, RUNS_PER_GPU, MAX_LANES = 8, 3, 3   # ruling 10-01a (WFD) and the B3/B4 runner: 3 x 8 threads, -pin off
DISK_MIN_BUILD = 200 * 10 ** 9
DISK_MIN_LAUNCH = 150 * 10 ** 9
POLL_SECONDS = 60
GO_SCHEMA = "second-paper-g4low-aoff-go-v0.1"
BUILD_GO_RELPATH = "go/G4LOW_BUILD_GO.json"
LAUNCH_GO_RELPATH = "go/G4LOW_LAUNCH_GO.json"
SEED_PREFIX = "second_paper/g4low_aoff/"
SEED_NAMESPACE = SEED_PREFIX + "M3/low"
COPY_FROM_COMMON = ("system.gro", "topol.top", "index.ndx", "martini_v3.0.0.itp",
                    "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp")
# Registered SC1-BB-BB-SC1 rows (ITP lines 109-110 of both A ITPs; G4 note 2026-10-03 :214-215 for the phases).
DESIGN_ROWS = {"KWW": [([2, 1, 4, 5], "9.2"), ([5, 4, 10, 11], "16.5")],
               "WKW": [([2, 1, 7, 8], "15.7"), ([8, 7, 10, 11], "13.1")]}
NATIVE_SHA = {"KWW": "3c62ecd702c803cebe2160cf720b6362ccbc4cc3808eb91b90e57e1aeb5893d3",   # B3 config adapted_itp.native_itp_sha256
              "WKW": "ebd2d0f8323866449c17e959bf3ff8f805f1cf161e18f0895644ab39fb70bcaf"}
REHEARSAL_RUN = {"KWW": "KWW_s7", "WKW": "WKW_s7"}         # existing B3 runs with the same A ITP (m3)
MDP_HEADERS = {
    "nvt": "; adapted-M3 G4LOW-AOFF %s NVT (common random numbers: arms A and OFF share these preregistered seeds)",
    "npt": "; adapted-M3 G4LOW-AOFF %s NPT (common random numbers: arms A and OFF share this preregistered seed)",
    "production": "; adapted-M3 G4LOW-AOFF %s: 350 ns production input, 20 ps XTC (arms A and OFF; diagnostic, not formal)"}

RLIST_RULE = ("ruling 2026-09-30a option A, applied unchanged with the arm labels A and OFF: only the inputrec 'rlist' "
              "line of the post-branch production md.tpr may differ between arms; both values must be finite and >= "
              "max(rvdw, rcoulomb) of the same arm, and |rlist_A - rlist_OFF| <= 0.002 nm (engineering alert bound, "
              "not a proven physical-equivalence threshold); otherwise STOP, never widened; em.tpr, common start, "
              "topology, MDP and mdout are not relaxed")
RLIST_EXEMPTION = {"max_abs_delta_nm": "0.002", "applies_to": "md.tpr inputrec line 'rlist' only", "rule": RLIST_RULE}
TPR_FORM = ("OFF TPR = A TPR without the two registered PDIHS rows and their functypes (later functype numbers shifted "
            "down, ntypes reduced): GROMACS 2026.0 grompp omits proper dihedrals whose force constant is 0, observed in "
            "the real A/OFF em.tpr and md.tpr pairs of the 2026-10-03 OFF BUILDs (gmx 41bd8ba6)")
ALLOWED_DIFFERENCES = [
    {"item": "two_registered_dihedral_force_constants",
     "where": ("ITP: k field of the two registered SC1-BB-BB-SC1 [ dihedrals ] rows of each sequence (KWW 2-1-4-5 and "
               "5-4-10-11; WKW 2-1-7-8 and 8-7-10-11; line 109-110 of each ITP); TPR: PEP_0 PDIHS of em.tpr and of the "
               "production md.tpr"),
     "what": ("ITP k 75 -> 0 in exactly those two rows (phase, multiplicity, the four scFix angles and every other line "
              "unchanged); " + TPR_FORM),
     "check": ("difference gate (build_g4low.topology_pair): OFF ITP equals A ITP except those two k tokens; A excerpt "
               "checked against the registry beads (name, residue, type, mass, charge, ptype Atom/VSite), the "
               "ITP-derived interaction family counts, the registered PDIHS rows (atoms, phase, k 75, mult 1) and the "
               "600 peptides; OFF excerpt byte-equal to the A excerpt without its PDIHS functypes and Proper Dih. rows; "
               "any other form (both rows kept with k 0, one row left, any further change) stops the BUILD")},
    {"item": "grompp_generated_seeds",
     "where": "ld-seed line of the em.tpr inputrec; gen-seed key of the em/npt/production mdout",
     "what": ("values grompp generates for MDP fields left at -1 (em.mdp sets no ld-seed; the em/npt/production MDPs "
              "set no gen-seed and have gen-vel no or a minimizer); unused by the steep minimizer and by runs without "
              "velocity generation. The four preregistered dynamics seeds are common to both arms (common random "
              "numbers) and are not an allowed difference"),
     "check": ("reused A/Z rule unchanged: mdout values may differ only in gen-seed/ld-seed and the pre-topology TPR "
               "lines only in ld-seed (plus the bounded production rlist); md.tpr ld-seed must equal the ledger "
               "production_ld_seed in both arms (in the 2026-10-03 OFF v2 BUILD under common random numbers: "
               "em/npt/production mdout differed in gen-seed only, nvt in nothing, md.tpr in no seed line)")},
    {"item": "dump_header_buffer_size",
     "where": "'buffer size' line of the gmx dump header (em.tpr and md.tpr)",
     "what": "serialized TPR body size; the OFF body is smaller by the two PDIHS functypes and rows",
     "check": "recorded per arm; present in both dumps or in neither"},
    {"item": "production_tpr_rlist",
     "where": "inputrec line 'rlist' of the production md.tpr only",
     "what": "grompp's automatic Verlet-buffer estimate for each arm's own post-NPT box (verlet-buffer-tolerance equal)",
     "check": (RLIST_RULE + "; recorded per arm with the TPR value, max(rvdw, rcoulomb) and grompp's auto-estimate "
               "lines (log path + sha); mdrun's actual neighbour-list settings are recorded from md.log at LAUNCH")},
    {"item": "md_tpr_initial_state",
     "where": "state section (box, x, v) of md.tpr",
     "what": "post-branch prep outputs of each arm's own EM/NVT/NPT (as in the A/Z and OFF BUILDs)",
     "check": "recorded as state_equal; the em.tpr state must be equal"}]


# ------------------------------------------------------------------------------------------------------ small helpers
class DeriveError(Exception):
    """Fail-closed refusal of the local renderer."""


def require(condition, reason):
    if not condition:
        raise DeriveError(reason)


def sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")


def pretty(value):
    return (json.dumps(value, sort_keys=True, indent=1, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")


def read_pinned(path):
    raw = Path(path).read_bytes()
    require(sha(raw) == PINS[Path(path)], "pinned_input_drifted:%s" % path)
    return raw


def check_pins():
    for path in PINS:
        read_pinned(path)
    return len(PINS)


def rel(path):
    """Path relative to document_reading when inside it, else relative to the folder that holds peptide_martini."""
    path = Path(path)
    return str(path.relative_to(DOCS)) if DOCS in path.parents else str(path.relative_to(PROJECT.parent))


def load_module(name, path):
    read_pinned(path)
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def source_of(path, name):
    """Exact source text of one top-level function or assignment of a pinned file (ast, never retyped) + its line range."""
    text = read_pinned(path).decode("utf-8")
    found = []
    for node in ast.parse(text).body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            found.append(node)
        elif (isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
              and node.targets[0].id == name):
            found.append(node)
    require(len(found) == 1, "source_not_once:%s:%s" % (Path(path).name, name))
    return ast.get_source_segment(text, found[0]), [found[0].lineno, found[0].end_lineno]


def apply_edits(text, edits, where):
    """Each edit is (label, old, new, count): old must occur exactly `count` times; every occurrence is replaced."""
    for label, old, new, count in edits:
        require(text.count(old) == count, "edit_anchor_count_ne:%s:%s:%d" % (where, label, text.count(old)))
        text = text.replace(old, new)
    return text


def revert_edits(text, edits, where):
    for label, old, new, count in reversed(edits):
        require(text.count(new) == count, "revert_anchor_count_ne:%s:%s" % (where, label))
        text = text.replace(new, old)
    return text


def write_once(path, raw, mode=0o444):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(path), os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0), mode)
    try:
        view = memoryview(bytes(raw))
        while view:
            view = view[os.write(fd, view):]
        os.fsync(fd)
    finally:
        os.close(fd)
    require(path.read_bytes() == bytes(raw), "readback_ne:%s" % path)


# ------------------------------------------------------------------------------------------------------ replacement tables
# (label, old, new, expected count); old must occur exactly `count` times in the pinned source text.
HELPER_EDITS = [   # reuse source: package_v3b/bin/wp2_m3_prep_pack_v0_1.py (e73c65ea...), lines 29, 313-314, 350
    ("n_peptides_600", "N_PEPTIDES = 1200\n", "N_PEPTIDES = 600\n", 1),
    ("topol_system_line_and_count_as_B3",
     r'"adapted-M3 formal prep: 1200 peptides, 20 nm, 0.15 M\n\n[ molecules ]\n"' + "\n" + r'            "PEP_0 1200\n")',
     r'"adapted-M3 c600 prep: 600 peptides, 20 nm, 0.15 M in water\n\n[ molecules ]\n"' + "\n" + r'            "PEP_0 600\n")',
     1),
    ("finalize_message_600", '"packing_system_lt_1200_peptides"', '"packing_system_lt_600_peptides"', 1)]
COMMON_START_EDITS = [   # reuse source: reuse/build_az.py:196-242 (function common_start)
    ("c600_helper", 'helper = PKG + "/bin/wp2_m3_prep_pack_v0_1.py"', 'helper = PKG + "/bin/wp2_m3_prep_pack_c600_v0_1.py"', 1),
    ("nmol_600", '"-nmol", "1200",', '"-nmol", "600",', 1)]
GATE_EDITS = {
    # M2_effective_topology_summary_20260907.py:73-93 parse_atoms: virtual sites (ptype VSite) are recorded, not refused
    "parse_atoms": [("ptype_atom_or_vsite", "require(row['ptype'] == 'Atom', \"unexpected_particle_role\")",
                     "require(row['ptype'] in ('Atom', 'VSite'), \"unexpected_particle_role\")", 1)],
    # OFF_scfix_PREP_v2_20261003/build_off.py:31-45 dihedral_rows
    "dihedral_rows": [("require", "az.require(", "require(", 1)],
    # OFF_scfix_PREP_v2_20261003/build_off.py:48-67 itp_off_only (applied to the adapted ITPs written as PEP_0.itp)
    "itp_off_only": [("signature_targets", "def itp_off_only(native, off, sequence):", "def itp_off_only(native, off, targets):", 1),
                     ("require", "az.require(", "require(", 5),
                     ("targets", "TARGETS[sequence]", "targets", 2),
                     ("record_keys", '"native_A_sha256": az.sha(native.encode()), "native_OFF_sha256": az.sha(off.encode())}',
                      '"itp_A_sha256": sha(native.encode()), "itp_OFF_sha256": sha(off.encode())}', 1)],
    # OFF_scfix_PREP_v2_20261003/selftest_off.py:139-151 drop_pdihs (validated byte-exact on the real v0_1 A/OFF dumps)
    "drop_pdihs": [("assert_block", "    assert gone and len(block.findall(excerpt)) == 1\n",
                    "    require(gone and len(block.findall(excerpt)) == 1, \"a_pdihs_block_ne_one\")\n", 1),
                   ("assert_ntypes", '    assert len(re.findall(r"(?m)^[ \\t]+ntypes=\\d+$", text)) == 1\n',
                    '    require(len(re.findall(r"(?m)^[ \\t]+ntypes=\\d+$", text)) == 1, "ffparams_ntypes_line_ne_one")\n', 1)]}
GATE_SOURCES = (("parse_atoms", AZ / "gate" / "M2_effective_topology_summary_20260907.py"),
                ("dihedral_rows", OFF_BUILD), ("itp_off_only", OFF_BUILD), ("drop_pdihs", OFF_SELFTEST))


def launch_edits(old_binding_line, new_binding_line):
    """Every change from launch_az.py (79bfb8fe..., executed: AZ_LAUNCH_COMPLETE_18_OF_18) to launch_g4low.py."""
    return [
        ("binding", old_binding_line, new_binding_line, 1),
        ("go_runs_12", 'go.get("runs") == 18', 'go.get("runs") == 12', 1),
        ("lanes_per_gpu",
         'def choose_lanes(res):\n'
         '    gpus = sorted(g["index"] for g in res["gpus"])\n'
         '    n = min(len(gpus), int(res["quota_cores"] // BINDING["ntomp"]), BINDING["max_lanes"])\n'
         '    require(n >= 1, "no_lane_available")\n'
         '    return gpus[:n]\n',
         'def choose_lanes(res):\n'
         '    # G4LOW: up to runs_per_gpu concurrent mdruns per GPU, at most max_lanes in total, lowest-index GPU first\n'
         '    # (ruling 2026-10-01a for the WFD extension and the B3/B4 low-concentration runner: 3 x 8 threads, -pin off).\n'
         '    gpus = sorted(g["index"] for g in res["gpus"])\n'
         '    slots = [g for g in gpus for _ in range(BINDING["runs_per_gpu"])]\n'
         '    n = min(len(slots), int(res["quota_cores"] // BINDING["ntomp"]), BINDING["max_lanes"])\n'
         '    require(n >= 1, "no_lane_available")\n'
         '    return slots[:n]\n', 1),
        ("self_name", 'manifest_sha = verify_package("launch_az.py")', 'manifest_sha = verify_package("launch_g4low.py")', 1),
        ("build_receipt",
         'require(receipt.get("status") == "AZ_BUILD_PASS_NOT_MD_AUTH" and receipt.get("n_runs") == 18',
         'require(receipt.get("status") == "G4LOW_BUILD_PASS_NOT_MD_AUTH" and receipt.get("n_runs") == 12\n'
         '            and receipt.get("candidate_sha256") == BINDING["candidate_sha256"]', 1),
        ("pin_off",
         '"-gpu_id", "0", "-pin", "on", "-pinoffset", str(slot * BINDING["ntomp"]),\n            "-pinstride", "1"]',
         '"-gpu_id", "0", "-pin", "off"]', 1),
        ("pass_status", '"AZ_RUN_TECHNICAL_PASS_350NS_NOT_FORMAL_600NS"', '"G4LOW_RUN_TECHNICAL_PASS_350NS_NOT_FORMAL_600NS"', 1),
        ("fail_status", '"AZ_RUN_TECHNICAL_FAIL_NO_RETRY"', '"G4LOW_RUN_TECHNICAL_FAIL_NO_RETRY"', 1),
        ("claim_schema", '"second-paper-scfix-az-launch-claim-v0.1"', '"second-paper-g4low-aoff-launch-claim-v0.1"', 1),
        ("claim_candidate", '"resources": res, "package_manifest_sha256": manifest_sha,',
         '"resources": res, "package_manifest_sha256": manifest_sha, "candidate_sha256": BINDING["candidate_sha256"],', 1),
        ("refused_event", '"AZ_LAUNCH_REFUSED"', '"G4LOW_LAUNCH_REFUSED"', 1),
        ("terminal_status",
         'status = "AZ_LAUNCH_COMPLETE_18_OF_18" if len(passed) == 18 and not failed else "AZ_LAUNCH_STOP_NO_RETRY"',
         'status = "G4LOW_LAUNCH_COMPLETE_12_OF_12" if len(passed) == 12 and not failed else "G4LOW_LAUNCH_STOP_NO_RETRY"', 1),
        ("terminal_schema", '"second-paper-scfix-az-launch-terminal-v0.1"', '"second-paper-g4low-aoff-launch-terminal-v0.1"', 1),
        ("discipline", '"no phase change, no added replicate;', '"no force-constant or phase change, no added replicate;', 1),
        ("return_status", 'return 0 if status == "AZ_LAUNCH_COMPLETE_18_OF_18" else 2',
         'return 0 if status == "G4LOW_LAUNCH_COMPLETE_12_OF_12" else 2', 1)]


COMPARATOR_EDITS = [   # reuse source: AZ_scfix_v3_20260930/postbuild_check/postbuild_fullkey_compare.py (72e3a091...)
    ("docstring",
     '"""LAUNCH condition 3 (final execution note §4): full-key comparison of the 18 research production_mdout.mdp written by BUILD\n'
     'against the executed M3-B1 production_mdout.mdp of the same sequence (template shared across the nine runs; out_m3.jsonl).\n'
     'Every key, both directions; only nsteps, ld-seed, gen-seed and comments may differ. Input: a directory of fetched files\n'
     '<run_id>.production_mdout.mdp. Writes postbuild_fullkey_result.json (exclusive create)."""',
     '"""G4LOW A/OFF LAUNCH condition (29c-style actual-MDP check, run locally after BUILD): full-key comparison of the 12\n'
     'production_mdout.mdp written by the G4LOW BUILD against the executed B3 low-concentration production_mdout.mdp of the\n'
     'same sequence (KWW_s7, WKW_s7 on m3; fetched read-only into the same directory as B3_<SEQ>_s7.production_mdout.mdp).\n'
     'Every key, both directions; only nsteps (350 vs 600 ns), ld-seed, gen-seed and comments may differ. Input: a directory\n'
     'of fetched files <run_id>.production_mdout.mdp plus the two references. Writes postbuild_fullkey_result.json\n'
     '(exclusive create) next to this script."""', 1),
    ("references",
     'runs = [json.loads(l) for l in open(H / "out_m3.jsonl") if \'"event": "RUN"\' in l]\n'
     'formal = {r["run"].split("_")[0]: parse(r["prep_dir_mdps"]["production_mdout.mdp"]["text"]) for r in runs if r["run"].endswith("_s1")}\n'
     'src = Path(sys.argv[1]); files = sorted(src.glob("*.production_mdout.mdp"))\n'
     'assert len(files) == 18, f"expected 18 research mdouts, got {len(files)}"\n',
     'src = Path(sys.argv[1])\n'
     'REFS = {"KWW": "B3_KWW_s7.production_mdout.mdp", "WKW": "B3_WKW_s7.production_mdout.mdp"}\n'
     'formal = {seq: parse((src / name).read_text()) for seq, name in REFS.items()}\n'
     'files = sorted(f for f in src.glob("*.production_mdout.mdp") if f.name not in REFS.values())\n'
     'assert len(files) == 12, f"expected 12 research mdouts, got {len(files)}"\n', 1),
    ("result_header",
     'res = {"condition": "LAUNCH condition 3", "n_research": len(out),',
     'res = {"condition": "G4LOW LAUNCH condition (29c-style actual MDP check)",\n'
     '       "references": {n: hashlib.sha256((src / n).read_bytes()).hexdigest() for n in REFS.values()}, "n_research": len(out),', 1)]


# ------------------------------------------------------------------------------------------------------ new program texts
GATE_HEADER = '''"""Topology difference gate of the low-concentration G4 (KWW / WKW) A/OFF BUILD: pure functions, no I/O, no GROMACS.

Why a new gate: the frozen adapted-M3 verifier (M3_effective_topology_summary_20260907.verify_topology) accepts only the
11-bead two-PHE tripeptides it was written for (11 atoms, seven bead types, two three-bead rings, ptype Atom only, no
improper dihedral and no virtual site, one [ dihedrals ] section).  KWW and WKW have 15 beads with two zero-mass TRP SC3
virtual sites, two improper dihedrals and two [ dihedrals ] sections, so that verifier is neither edited nor called.  Its
general parsers are passed in by the caller unchanged: M2 parse_moltypes / interactions / display_check, M3
parse_parameters.

Derived texts (each is the source function with the listed asserted replacements; derive_g4low_aoff.py GATE_EDITS):
  parse_atoms    M2_effective_topology_summary_20260907.py:73-93; one line: ptype may be VSite as well as Atom
  dihedral_rows  OFF v2 build_off.py:31-45; az.require -> require
  itp_off_only   OFF v2 build_off.py:48-67; az.require -> require, TARGETS[sequence] -> targets, record keys itp_*
                 (applied to the adapted ITPs that each arm writes as PEP_0.itp; the type adapter changes atom types only)
  drop_pdihs     OFF v2 selftest_off.py:139-151 (validated byte-exact on the real A -> OFF em.tpr and md.tpr pair of the
                 2026-10-03 v0_1 BUILD, gmx 41bd8ba6); assert -> require
New: a_side_check (the A excerpt against the registry beads and the ITP-derived expectations of candidate.json).
"""
import hashlib
import re
from collections import Counter


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


'''

A_SIDE_CHECK = r'''def a_side_check(excerpt, expect, M2, M3):
    """A TPR topology excerpt (em.tpr or md.tpr) against the registry beads and the expectations derived from the A ITP.

    Checks: no intermolecular list; molecule types PEP_0/W/NA/CL; every PEP_0 atom (number, residue, residue number,
    name, effective type, mass, charge, ptype Atom or VSite by registry role); interaction family counts of PEP_0 equal
    the ITP-derived counts; the PDIHS rows are exactly the registered rows in order (phase and k at dump precision,
    multiplicity); no PDIHS outside PEP_0; the PEP_0 molecule count; one '#atoms' line."""
    require(re.findall(r'bIntermolecularInteractions\s*=\s*(\w+)', excerpt) == ['false'], 'intermolecular_interactions_present')
    moltypes = M2.parse_moltypes(excerpt)
    require(set(moltypes) == {'PEP_0', 'W', 'NA', 'CL'}, 'molecule_type_domain_ne')
    atoms = parse_atoms(moltypes['PEP_0'])
    beads = expect['registry_beads']
    require(len(atoms) == len(beads) == expect['n_atoms'], 'peptide_atom_rows_ne')
    for atom, bead in zip(atoms, beads):
        role = 'VSite' if bead['particle_role'] == 'virtual_site' else 'Atom'
        require((atom['atom_id_1based'], atom['resnr'], atom['resname'], atom['atomname'], atom['native_type'],
                 atom['mass'], atom['charge'], atom['particle_role']) ==
                (bead['atom_nr'], bead['residue_index'], bead['residue'], bead['bead_name'], bead['adapted_type'],
                 bead['model_mass'], bead['charge'], role), 'atom_ne_registry:%d' % bead['atom_nr'])
    atnr, params = M3.parse_parameters(excerpt)
    effective = M2.interactions(moltypes['PEP_0'], params)
    counts = dict(sorted(Counter(x['family'] for x in effective).items()))
    require(counts == dict(sorted(expect['families'].items())), 'family_counts_ne_itp:%s' % counts)
    pdihs = [x for x in effective if x['family'] == 'PDIHS']
    require(len(re.findall(r'\(PDIHS\)', excerpt)) == len(pdihs), 'pdihs_outside_peptide_moltype')
    rows = expect['registered']
    require([x['atoms_1based'] for x in pdihs] == [r['atoms_1based'] for r in rows], 'pdihs_rows_ne_registered')
    checked = []
    for x, r in zip(pdihs, rows):
        require(set(x['parameters']) == {'phiA', 'cpA', 'phiB', 'cpB', 'mult'}, 'pdihs_parameter_set_ne')
        require(int(x['parameters']['mult']) == int(r['mult']), 'pdihs_multiplicity_ne')
        for key, target in (('phiA', r['phase']), ('phiB', r['phase']), ('cpA', r['k']), ('cpB', r['k'])):
            M2.display_check(x['parameters'][key], float(target))
        checked.append({'atoms_1based': x['atoms_1based'], 'parameters': x['parameters']})
    molecules = {name: int(n) for name, n in re.findall(r'moltype\s*=\s*\d+ "([^"]+)"\s+#molecules\s*=\s*(\d+)', excerpt)}
    require(molecules.get('PEP_0') == expect['n_peptides'], 'peptide_count_ne:%s' % molecules.get('PEP_0'))
    natoms = [int(x) for x in re.findall(r'#atoms\s*=\s*(\d+)', excerpt)]
    require(len(natoms) == 1, 'natoms_line_ne_one')
    return {'atoms_checked': len(atoms), 'atnr': atnr,
            'virtual_sites_1based': [a['atom_id_1based'] for a in atoms if a['particle_role'] == 'VSite'],
            'family_counts': counts, 'registered_pdihs': checked, 'molecule_counts': molecules, 'natoms': natoms[0]}
'''

BUILD_TEMPLATE = r'''"""BUILD of the low-concentration G4 A/OFF diagnostic: adapted-M3, KWW / WKW, 600 peptides per box (nominal 20 nm,
0.15 M NaCl), 6 new common starts x {A, OFF} = 12 runs x 350 ns.  Refuses to start without go/G4LOW_BUILD_GO.json.

Thin derivation of the executed A/Z v3b BUILD program: reuse/build_az.py is byte-identical (sha bound in candidate.json
and in the package manifest), imported and never edited.  Each common start is built once and the two arms branch at the
full-system EM exactly as there (common start = packing rows 1-11; each arm = EM, NVT 0.5 ns, NPT 1 ns, production
grompp; the pair gate then compares the em.tpr and md.tpr of the two arms).  Whole-function overrides, all bound in the
reused namespace:
  common_start   reuse/build_az.py:196-242 text with exactly two asserted replacements (helper -> the c600 helper;
                 insert-molecules -nmol 600), executed in the reused module's namespace
  gate_modules   reuse/build_az.py:370-380: frozen M2/M3 parsers + gate/g4low_aoff_gate.py, sha-bound; no phase module
  topology_pair  reuse/build_az.py:390-407 replaced by the difference gate (candidate.json allowed_differences[0])
  load_go        reuse/build_az.py:103-110: 12 runs; candidate and package manifest bound
  main           reuse/build_az.py:478-531: same steps and records; arms A and OFF (Z is the reused gate's internal
                 label of the OFF arm; every gate record carries "labels")
Everything else (package and relay verification, resources, branch, mdout and TPR pair comparison, the rlist bound of
ruling 30a, receipts, no cleanup and no retry) is the reused code.

    <node-conda>/bin/python3 -B <root>/package/build_g4low.py
"""
import sys
sys.dont_write_bytecode = True
import copy  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("g4low_reused_build_az", str(HERE / "reuse" / "build_az.py"))
az = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(az)
CANDIDATE = None

# reuse/build_az.py:196-242 with exactly the two replacements of candidate.json overrides.common_start.edits
COMMON_START = r"""@@COMMON_START@@"""
exec(compile(COMMON_START, str(HERE / "build_g4low.py") + ":COMMON_START", "exec"), az.__dict__)


def bind(candidate):
    """Rebind every module-level name the reused program derived from its own (A/Z) binding."""
    global CANDIDATE
    CANDIDATE = candidate
    binding = copy.deepcopy(candidate["build_binding"])
    az.BINDING = binding
    az.ROOT = binding["root"]
    az.PKG = str(HERE)
    az.RECEIPTS = az.ROOT + "/receipts"
    az.LOGS = az.ROOT + "/logs"
    az.GMX = binding["gmx"]["path"]
    az.ENV = dict(binding["env"])
    az.NVSMI = binding["nvidia_smi"]
    az.ARMS = {}
    for arm in binding["arms"]:
        key = arm["common_id"] + "_" + {"A": "A", "OFF": "Z"}[arm["arm"]]      # Z = internal label of the OFF arm
        az.require(key not in az.ARMS, "arm_binding_duplicate:" + arm["run_id"])
        az.ARMS[key] = arm
    az.require(len(az.ARMS) == 2 * len(binding["commons"]), "arm_binding_count_ne")
    return candidate


def gate_modules():
    """Frozen M2/M3 parsers and the G4LOW difference gate, each sha-bound in the build binding."""
    d = str(HERE / "gate")
    if d not in sys.path:
        sys.path.insert(0, d)
    import M2_effective_topology_summary_20260907 as M2
    import M3_effective_topology_summary_20260907 as M3
    import g4low_aoff_gate as G
    for mod, name in ((M2, "M2_effective_topology_summary_20260907.py"),
                      (M3, "M3_effective_topology_summary_20260907.py"), (G, "g4low_aoff_gate.py")):
        az.require(az.sha(az.read(mod.__file__)) == az.BINDING["gate_module_sha256"][name], "gate_module_ne:" + name)
    return M2, M3, G


def topology_pair(ea, eo, sequence):
    """Difference gate of one pair (A excerpt ea, OFF excerpt eo) of em.tpr or md.tpr."""
    M2, M3, G = gate_modules()
    a_itp = az.read(str(HERE / "itp" / ("%s_A.itp" % sequence))).decode("utf-8")
    o_itp = az.read(str(HERE / "itp" / ("%s_OFF.itp" % sequence))).decode("utf-8")
    itp = G.itp_off_only(a_itp, o_itp, CANDIDATE["targets_1based"][sequence])
    a_side = G.a_side_check(ea, CANDIDATE["a_side_expectations"][sequence], M2, M3)
    az.require(eo == G.drop_pdihs(ea), "off_tpr_topology_ne_A_without_registered_PDIHS")
    return {"itp_level": itp, "a_side": a_side, "tpr_form": G.TPR_FORM, "off_equals_A_without_registered_PDIHS": True,
            "excerpt_sha256": {"A": az.sha(ea.encode()), "OFF": az.sha(eo.encode())},
            "molecule_counts": a_side["molecule_counts"], "natoms": a_side["natoms"]}


def load_go(manifest_sha):
    go = json.loads(az.read(az.ROOT + "/" + az.BINDING["build_go_relpath"]))
    az.require(go.get("schema") == az.BINDING["go_schema"] and go.get("scope") == "build"
               and go.get("runs") == CANDIDATE["n_runs"] and go.get("ns_per_run") == az.BINDING["ns_per_run"],
               "g4low_build_go_identity_ne")
    az.require(go.get("candidate_sha256") == az.file_sha(str(HERE / "candidate.json"))["sha256"]
               and go.get("package_manifest_sha256") == manifest_sha, "g4low_build_go_binding_ne")
    az.require(isinstance(go.get("authorized_by"), str) and go["authorized_by"].strip(), "g4low_build_go_authorized_by_empty")
    return go


def main():
    try:
        bind(json.loads(az.read(str(HERE / "candidate.json"))))
        facts = az.host_facts()
        az.require(os.path.realpath(az.ROOT) == az.ROOT and sorted(os.listdir(az.ROOT)) == ["go", "package"],
                   "research_root_layout_ne_go_package_only")
        az.require(str(HERE) == az.ROOT + "/package", "package_root_ne")
        manifest_sha = az.verify_package("build_g4low.py")
        go = load_go(manifest_sha)
        res = az.resources(az.BINDING["disk_min_build"])
        az.require(az.BINDING["build_gpu_index"] in [g["index"] for g in res["gpus"]], "build_gpu_index_absent")
    except Exception as exc:
        print(json.dumps({"event": "G4LOW_BUILD_REFUSED_NO_WRITES", "error": type(exc).__name__ + ":" + str(exc)}),
              flush=True)
        return 1
    for d in (az.RECEIPTS, az.LOGS, az.ROOT + "/common", az.ROOT + "/runs"):
        os.mkdir(d, 0o755)
    done = []
    try:
        candidate_sha = az.file_sha(str(HERE / "candidate.json"))["sha256"]
        az.record("build.claim.json", {"schema": "second-paper-g4low-aoff-build-claim-v0.1", **facts,
                                       "package_manifest_sha256": manifest_sha, "candidate_sha256": candidate_sha,
                                       "go_sha256": az.sha(az.read(az.ROOT + "/" + az.BINDING["build_go_relpath"])),
                                       "resources": res, "pid": os.getpid()})
        pairs, md = [], {}
        for c in az.BINDING["commons"]:
            common = az.common_start(c)
            az.record("common_%s.json" % c["id"], common)
            done.append(c["id"])
            arms = {}
            for label in ("A", "Z"):
                a = az.ARMS[c["id"] + "_" + label]
                arms[label] = az.branch(a, common)
                az.record("branch_%s.json" % a["run_id"], arms[label])
                md[a["run_id"]] = arms[label]["files"]["md.tpr"]
                done.append(a["run_id"])
            g = az.gate(c, arms)
            g["labels"] = {"A": az.ARMS[c["id"] + "_A"]["run_id"], "Z": az.ARMS[c["id"] + "_Z"]["run_id"],
                           "note": "Z is the reused A/Z gate's internal label of the OFF arm"}
            g["status"] = "G4LOW_PAIR_GATE_PASS_ALLOWED_DIFFERENCES_ONLY"
            az.record("gate_%s.json" % c["id"], g)
            pr = g["md.tpr"]["production_rlist"]
            pairs.append({"common_id": c["id"], "A_run": az.ARMS[c["id"] + "_A"]["run_id"],
                          "OFF_run": az.ARMS[c["id"] + "_Z"]["run_id"],
                          "gate_sha256": az.sha(az.read(az.RECEIPTS + "/gate_%s.json" % c["id"])),
                          "production_rlist_nm": {"A": pr["A"]["tpr_rlist_nm"], "OFF": pr["Z"]["tpr_rlist_nm"],
                                                  "abs_delta": pr["abs_delta_nm"]}})
            done.append("gate_" + c["id"])
        az.record("build_receipt.json", {"schema": "second-paper-g4low-aoff-build-receipt-v0.1",
                                         "status": "G4LOW_BUILD_PASS_NOT_MD_AUTH", "utc": az.utc(),
                                         "package_manifest_sha256": manifest_sha, "candidate_sha256": candidate_sha,
                                         "md_tpr": md, "pairs": pairs, "n_runs": len(md), "n_pairs": len(pairs),
                                         "ns_per_run": az.BINDING["ns_per_run"], "seed_policy": CANDIDATE["seed_policy"],
                                         "allowed_differences": az.BINDING["allowed_differences"]})
        print(json.dumps({"event": "G4LOW_BUILD_PASS", "n_runs": len(md), "production_started": False,
                          "build_receipt_sha256": az.sha(az.read(az.RECEIPTS + "/build_receipt.json"))}), flush=True)
        return 0
    except Exception as exc:
        stop = {"schema": "second-paper-g4low-aoff-build-stop-v0.1", "status": "G4LOW_BUILD_STOP_NOT_PRODUCTION_FAILURE",
                "error": type(exc).__name__ + ":" + str(exc), "utc": az.utc(), "completed": done,
                "discipline": "no cleanup, no retry; raw streams kept under logs/"}
        try:
            az.record("build_stop.json", stop)
        finally:
            print(json.dumps(stop), flush=True)
        return 2


az.gate_modules = gate_modules
az.topology_pair = topology_pair
az.load_go = load_go
az.main = main

if __name__ == "__main__":
    sys.exit(main())
'''

REHEARSAL_TEMPLATE = r'''"""Read-only pre-GO rehearsal of the low-concentration G4 A/OFF BUILD on the target host (prints one JSON line).

Run once after the package is unpacked to <root>/package and the two relay cg_mono PDBs are in place, BEFORE any GO
file exists:
    <node-conda>/bin/python3 -B <root>/package/gate_rehearsal_g4low.py
Writes nothing; runs no grompp and no mdrun.  Reports: host and gmx identity; root layout (package only); package
manifest and relay files; interpreter; the BUILD resource preconditions; the lanes the launcher would use; and the
A-side topology gate on the two existing B3 low-concentration runs that use the same A ITPs (candidate.json
rehearsal_references): each md.tpr is sha-checked and read with `gmx dump -s <md.tpr> -param`; the OFF form is then
derived from the A excerpt (smoke test of the transformation on a TRP topology).  A failed check is reported, not fixed.
"""
import sys
sys.dont_write_bytecode = True
import datetime  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent


def load(name, relpath):
    spec = importlib.util.spec_from_file_location(name, str(HERE / relpath))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def main():
    started = time.monotonic()
    out = {"schema": "second-paper-g4low-aoff-gate-rehearsal-v0.1", "utc_started": utc(), "md_invocations": 0,
           "remote_file_writes": 0, "checks": {}, "details": {}, "errors": []}

    def step(name, fn):
        try:
            value = fn()
            out["checks"][name] = True
            return value
        except Exception as exc:
            out["checks"][name] = False
            out["errors"].append(name + ":" + type(exc).__name__ + ":" + str(exc)[:400])
            return None

    B = step("build_program_loaded", lambda: load("g4low_build_for_rehearsal", "build_g4low.py"))
    cand = None if B is None else step("candidate_bound", lambda: B.bind(json.loads(B.az.read(str(HERE / "candidate.json")))))
    if cand is not None:
        az = B.az
        out["details"]["host"] = step("host_and_gmx_identity", az.host_facts)
        step("root_holds_package_only", lambda: az.require(
            os.path.realpath(az.ROOT) == az.ROOT and sorted(os.listdir(az.ROOT)) == ["package"]
            and str(HERE) == az.ROOT + "/package", "root_layout_ne_package_only"))
        out["details"]["package_manifest_sha256"] = step("package_manifest_and_relay_files",
                                                         lambda: az.verify_package("gate_rehearsal_g4low.py"))
        step("interpreter_present", lambda: az.require(os.path.isfile(az.BINDING["interpreter"]), "interpreter_absent"))
        res = step("build_resources", lambda: az.resources(az.BINDING["disk_min_build"]))
        out["details"]["resources"] = res
        lo = step("launch_program_loaded", lambda: load("g4low_launch_for_rehearsal", "launch_g4low.py"))
        if res is not None and lo is not None:
            def lanes():
                got = lo.choose_lanes(res)
                az.require(len(got) == lo.BINDING["max_lanes"], "launch_lanes_ne_plan:%s" % got)
                return got
            out["details"]["launch_lanes"] = step("launch_lanes_eq_plan", lanes)
        modules = step("gate_modules", B.gate_modules)
        for seq, ref in sorted(cand["rehearsal_references"].items()):
            def one(seq=seq, ref=ref):
                az.require(modules is not None, "gate_modules_unavailable")
                M2, M3, G = modules
                az.require(az.file_sha(ref["path"]) == {"size": ref["size"], "sha256": ref["sha256"]},
                           "reference_tpr_identity_ne")
                proc = subprocess.run([az.GMX, "dump", "-s", ref["path"], "-param"], cwd="/root", env=dict(az.ENV),
                                      stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=900)
                az.require(proc.returncode == 0, "gmx_dump_rc_ne_0:%d" % proc.returncode)
                body, buffer_size = az.strip_buffer_size(proc.stdout)
                pre, excerpt, groups, state = az.split_dump(body)
                a_side = G.a_side_check(excerpt, cand["a_side_expectations"][seq], M2, M3)
                off = G.drop_pdihs(excerpt)
                az.require("(PDIHS)" not in off and off.count("      Proper Dih.:\n         nr: 0\n") == 1,
                           "off_form_ne")
                return {"reference": ref, "dump_stdout_sha256": az.sha(proc.stdout), "header_buffer_size": buffer_size,
                        "a_excerpt_sha256": az.sha(excerpt.encode()), "off_form_excerpt_sha256": az.sha(off.encode()),
                        "a_side": a_side}
            out["details"]["a_side_" + seq] = step("a_side_gate_on_" + ref["run"], one)
    out["status"] = ("G4LOW_GATE_REHEARSAL_PASS_NOT_AUTH" if out["checks"] and all(out["checks"].values())
                     else "G4LOW_GATE_REHEARSAL_REVIEW_NOT_PRODUCTION_FAILURE")
    out["utc_completed"] = utc()
    out["wall_seconds"] = time.monotonic() - started
    print(json.dumps(out, ensure_ascii=False, separators=(",", ":")), flush=True)
    return 0 if out["status"] == "G4LOW_GATE_REHEARSAL_PASS_NOT_AUTH" else 2


if __name__ == "__main__":
    sys.exit(main())
'''


# ------------------------------------------------------------------------------------------------------ pinned modules
def module_from_text(name, text, filename):
    import types
    module = types.ModuleType(name)
    module.__file__ = filename
    exec(compile(text, filename, "exec"), module.__dict__)
    return module


def frozen_helper():
    """The frozen formal helper with its two byte-identical sibling modules (A/Z package bin/)."""
    for name in ("wp2_m3_prep_physical_formats_v0_1.py", "wp2_m3_topology_adapter_v0_1.py"):
        read_pinned(AZ / "bin" / name)
    if str(AZ / "bin") not in sys.path:
        sys.path.insert(0, str(AZ / "bin"))
    return module_from_text("g4low_frozen_pack_helper", read_pinned(AZ_HELPER).decode("utf-8"), str(AZ_HELPER))


def c600_helper_text():
    text = apply_edits(read_pinned(AZ_HELPER).decode("utf-8"), HELPER_EDITS, "helper")
    require("1200" not in text and text.startswith("#!<node-conda>/bin/python3\n"), "c600_helper_residue_or_shebang")
    compile(text, "wp2_m3_prep_pack_c600_v0_1.py", "exec")
    return text


def c600_helper():
    frozen_helper()                                   # puts the pinned bin/ siblings on sys.path
    return module_from_text("g4low_c600_pack_helper", c600_helper_text(), "wp2_m3_prep_pack_c600_v0_1.py")


def seed_modules():
    for path in (C600_PY, B2P_PY):
        read_pinned(path)
    if str(DOCS) not in sys.path:
        sys.path.insert(0, str(DOCS))
    import first_paper_b3_seed_manifest as C600      # noqa: E402  (bytes pinned above)
    import first_paper_b2prime_seed_manifest as B2P  # noqa: E402
    require(Path(C600.__file__).resolve() == C600_PY and Path(B2P.__file__).resolve() == B2P_PY, "seed_module_path_ne")
    return C600, B2P


def family_map():
    text, _ = source_of(HEPTA_DIFF, "FAMILY")
    return ast.literal_eval(text.split("=", 1)[1].strip())


# ------------------------------------------------------------------------------------------------------ ITPs
def native_from_adapted(adapted, beads):
    """Undo the type adapter (same-length type tokens; registry native_type) on the [ atoms ] rows only."""
    out, section, i = [], None, 0
    for line in adapted.split("\n"):
        body = line.split(";", 1)[0].strip()
        header = re.fullmatch(r"\[\s*(\w+)\s*\]", body)
        if header:
            section = header.group(1)
        elif section == "atoms" and body:
            bead = beads[i]
            i += 1
            token = list(re.finditer(r"\S+", line.split(";", 1)[0]))[1]
            require(token.group() == bead["adapted_type"] and len(bead["native_type"]) == len(token.group()),
                    "adapted_type_ne_registry:%d" % i)
            line = line[:token.start()] + bead["native_type"] + line[token.end():]
        out.append(line)
    require(i == len(beads), "atom_rows_ne_registry")
    return "\n".join(out)


def registered_rows(a_text):
    """Active func-1 dihedral rows of the A ITP (the two scFix SC1-BB-BB-SC1 rows), with line numbers and k / phase."""
    rows = []
    for no, line in enumerate(a_text.splitlines(), 1):
        body, _, comment = line.partition(";")
        fields = body.split()
        if len(fields) == 8 and fields[4] == "1" and comment.strip() == "SC-BB-BB-SC":
            rows.append({"atoms_1based": [int(x) for x in fields[:4]], "phase": fields[5], "k": fields[6],
                         "mult": fields[7], "itp_line_1based": no, "A_line": line})
    return rows


def off_from_a(a_text, sequence):
    """OFF ITP = A ITP with the k token of the two registered rows 75 -> 0; nothing else changes."""
    rows = registered_rows(a_text)
    require([[r["atoms_1based"], r["phase"]] for r in rows] == [list(x) for x in DESIGN_ROWS[sequence]]
            and all(r["k"] == "75" and r["mult"] == "1" for r in rows) and [r["itp_line_1based"] for r in rows] == [109, 110],
            "registered_rows_ne_design:" + sequence)
    lines = a_text.splitlines(keepends=True)
    for r in rows:
        i = r["itp_line_1based"] - 1
        body, sep, comment = lines[i].partition(";")
        k = list(re.finditer(r"\S+", body))[6]
        lines[i] = body[:k.start()] + "0" + body[k.end():] + sep + comment
    return "".join(lines), rows


def expectations(a_text, beads, n_peptides):
    """A-side expectations from the A ITP (pinned parse_itp of the 09-30 E/C diff module and the hepta family map)."""
    PE = load_module("g4low_pe_diff", PE_MODULE)
    family = family_map()
    p = PE.parse_itp(a_text)
    counts = Counter()
    for t in p["terms"]:
        if t["active"]:
            require((t["section"], t["funct"]) in family, "itp_term_family_unknown:%s/%s" % (t["section"], t["funct"]))
            counts[family[(t["section"], t["funct"])]] += 1
    vsites = [o for o in p["other_sections"] if o["section"] == "virtual_sitesn"]
    require(all(o["active"] and o["tokens"][1] in ("1", "2") for o in vsites)
            and not [o for o in p["other_sections"] if o["section"] != "virtual_sitesn"], "itp_other_section_unexpected")
    if vsites:
        counts["VSITEN"] = sum(len(o["tokens"]) - 2 for o in vsites)
    rows = [{k: r[k] for k in ("atoms_1based", "phase", "k", "mult", "itp_line_1based")} for r in registered_rows(a_text)]
    require(counts.get("PDIHS") == len(rows) == 2, "registered_rows_ne_pdihs_terms")
    require(len(p["atoms"]) == len(beads), "itp_atoms_ne_registry")
    return {"n_atoms": len(beads), "n_peptides": n_peptides, "registry_beads": beads,
            "families": dict(sorted(counts.items())), "registered": rows,
            "virtual_sites_1based": [int(o["tokens"][0]) for o in vsites]}


# ------------------------------------------------------------------------------------------------------ seeds
def derive_seed(C600, root, seed_run_id, role):
    """C600.derive arithmetic (signed31 of sha256(root\\0run_id\\0role)) with the run-id prefix guard retargeted."""
    require(bool(C600._HEX64.fullmatch(root)) and role in C600.SEED_FIELDS and seed_run_id.startswith(SEED_PREFIX),
            "seed_derivation_input_invalid")
    return C600.signed31("\0".join((root, seed_run_id, role)))


def existing_universes(C600, B2P):
    """Every seed universe found locally: {name: (set(seeds), set(run ids))}."""
    out = {}
    used, _ = C600.sealed_seed_universe()
    out["sealed_0p3M_M2B2_M3B1B2_plus_literals"] = (set(used), set(B2P._sealed_run_ids()))
    c600_rows = C600.rows()
    out["c600_B3_B4"] = ({v for r in c600_rows for v in r["seeds"].values()},
                         {r["run_id"] for r in c600_rows} | {r["physical_dir_m3"] for r in c600_rows})
    b2p_rows = B2P.rows()
    out["b2prime"] = ({v for r in b2p_rows for v in r["seeds"].values()}, {r["run_id"] for r in b2p_rows})
    for name, path in SEED_LEDGERS.items():
        doc = json.loads(read_pinned(path))
        out[name] = ({v for r in doc["rows"] for v in r["seeds"].values()},
                     {r["run_id"] for r in doc["rows"]} | {r["analysis_run_id"] for r in doc["rows"] if "analysis_run_id" in r})
    az_ledger = json.loads(read_pinned(AZ_LEDGER))
    entries = az_ledger["commons"] + az_ledger["arms"]
    out["az_scfix"] = ({v for r in entries for v in r["seeds"].values()},
                       {r["seed_run_id"] for r in entries} | {r["run_id"] for r in az_ledger["arms"]}
                       | {r["common_id"] for r in az_ledger["commons"]})
    pairing = json.loads(read_pinned(OFF_SEED_PAIRING))
    out["off_g1_seed_pairing"] = ({v for r in pairing for v in r["seeds"].values()},
                                  {r["A_run"] for r in pairing} | {r["OFF_run"] for r in pairing} | {r["common_id"] for r in pairing})
    smoke = load_module("g4low_smoke_renderer", SMOKE_PY)
    ledger = smoke.render_seed_ledger()
    smoke_json = json.loads(read_pinned(M3_SMOKE_SEEDS))["seeds"]
    require(smoke_json == ledger, "smoke_ledger_ne_preregistration")
    out["adapted_m3_smoke"] = ({v for i in ledger.values() for v in i.values()}, set(ledger))
    tech = json.loads(read_pinned(M2_TECH_SEEDS))["technical_seed_recomputation"]["role_seed_ledger"]
    out["m2_b2_reference_technical"] = ({v for r in tech.values() for v in r.values()}, set(tech))
    return out


def seed_ledger(C600, B2P):
    C600.verify()                                     # frozen formula self-tests (four published runs) before any row
    B2P.verify()
    roots = {"packing": C600.ROOT[("M3", "packing")], "dynamics": C600.ROOT[("M3", "dynamics")]}
    commons, arms = [], []
    for lab in LABELS:
        for seq in SEQUENCES:
            cid = "%s_%s" % (seq, lab)
            srid = "%s/%s/%s" % (SEED_NAMESPACE, seq, lab)
            seeds = {role: derive_seed(C600, roots[C600.DOMAIN_OF_ROLE[role]], srid, role) for role in C600.SEED_FIELDS}
            commons.append({"common_id": cid, "sequence": seq, "replicate": lab, "seed_run_id": srid, "seeds": seeds})
            for arm in ARM_NAMES:
                arms.append({"run_id": "%s_%s" % (cid, arm), "common_id": cid, "sequence": seq, "replicate": lab,
                             "arm": arm, "seeds": {r: seeds[r] for r in C600.DYNAMICS_SEED_FIELDS}})
    new = [v for c in commons for v in c["seeds"].values()]
    require(len(commons) == 6 and len(arms) == N_RUNS and len(new) == 36 == len(set(new)), "seed_count_or_uniqueness_ne")
    require(all(C600._FIRST_ALLOWED_SEED <= v <= C600._MAX_SIGNED_31BIT for v in new), "seed_out_of_range")
    ids = {c["common_id"] for c in commons} | {c["seed_run_id"] for c in commons} | {a["run_id"] for a in arms}
    universes, report = existing_universes(C600, B2P), {}
    for name, (values, run_ids) in sorted(universes.items()):
        hit, clash = sorted(set(new) & values), sorted(ids & run_ids)
        require(not hit and not clash, "seed_or_run_id_intersects:%s:%s:%s" % (name, hit[:4], clash[:4]))
        report[name] = {"seeds": len(values), "run_ids": len(run_ids), "seed_intersection": 0, "run_id_intersection": 0}
    union = set().union(*(v for v, _ in universes.values()))
    ledger = {
        "schema": "second-paper-g4low-aoff-seed-ledger-v0.1", "status": "FIXED_AT_RENDER_NOT_AUTH",
        "namespace": SEED_NAMESPACE, "policy": "common_random_numbers",
        "policy_text": ("insert/genion seeds build each common start; the four dynamics seeds (velocity, nvt_ld, npt_ld, "
                        "production_ld) belong to the common start and are used by BOTH arms (one MDP set per common "
                        "start), so the only input difference between A and OFF is the two k tokens; the arms are not "
                        "independent replicates and seed reuse is not a basis for a more precise paired difference"),
        "roots": {"M3/packing": roots["packing"], "M3/dynamics": roots["dynamics"]},
        "mint_method": ("NOT_MINTED: the c600 adapted-M3 domain roots of first_paper_b3_seed_manifest.ROOT (minted "
                        "2026-09-18) are reused with a new run-id namespace, as penta3/pentag4 did"),
        "derivation": C600.DERIVATION + "; run-id prefix " + SEED_PREFIX + " (C600.signed31)",
        "domain_of_role": dict(C600.DOMAIN_OF_ROLE), "replicate_labels": list(LABELS),
        "commons": commons, "arms": arms,
        "exclusion": {"n_new_seeds": len(new), "internal_unique": True, "union_size": len(union),
                      "universes": report, "run_ids_checked": sorted(ids)}}
    ledger["ledger_digest"] = sha(canonical(ledger))
    return ledger


# ------------------------------------------------------------------------------------------------------ MDPs and configs
def render_mdps(R, cid, seeds):
    templates = {ph: read_pinned(B3_TEMPLATES[ph]) for ph in B3_TEMPLATES}
    out = {"nvt": R.render_bytes(templates["nvt"], "m3", {"HEADER_COMMENT": MDP_HEADERS["nvt"] % cid,
                                                         "VELOCITY_SEED": seeds["velocity_seed"],
                                                         "NVT_LD_SEED": seeds["nvt_ld_seed"]}),
           "npt": R.render_bytes(templates["npt"], "m3", {"HEADER_COMMENT": MDP_HEADERS["npt"] % cid,
                                                         "NPT_LD_SEED": seeds["npt_ld_seed"]}),
           "production": R.render_bytes(templates["production"], "m3", {"HEADER_COMMENT": MDP_HEADERS["production"] % cid,
                                                                       "PRODUCTION_LD_SEED": seeds["production_ld_seed"]})}
    old = b"nsteps                   = %d\n" % B3_NSTEPS
    require(out["production"].count(old) == 1, "production_nsteps_anchor_ne_once")
    out["production"] = out["production"].replace(old, b"nsteps                   = %d\n" % NSTEPS)
    return out


def file_row(root, relpath, raw):
    return {"path": root + "/package/" + relpath, "size": len(raw), "sha256": sha(raw)}


def common_config(helper, seq, rep, six_seeds, mdp_rows, root, rows, beads, expected_n):
    """The A/Z common_config construction (second_paper_scfix_az_package_v3b_20260930.py:538-573) with the helper,
    root and peptide count as parameters; `rows` maps package relpaths to {path, size, sha256}."""
    assets = {"native_itp": rows["inputs/native_itp/%s.itp" % seq],
              "martini_ff": rows["inputs/forcefield/martini_v3.0.0.itp"],
              "ions_itp": rows["inputs/forcefield/martini_v3.0.0_ions_v1.itp"],
              "solvents_itp": rows["inputs/forcefield/martini_v3.0.0_solvents_v1.itp"],
              "water_gro": rows["inputs/packing/water.gro"],
              "radii": rows["inputs/packing/vdwradii.dat"],
              "resolver": rows["inputs/resolver/m3_packing_resolver.json"],
              "coverage_receipt": rows["inputs/resolver/packing_coverage_receipt.json"],
              "monomer_em_mdp": rows["mdp/shared/monomer_condition_em.mdp"]}
    includes = [{"relpath": "martini3/martini_v3.0.0.itp", **assets["martini_ff"]},
                {"relpath": "native/%s.itp" % seq, **assets["native_itp"]},
                {"relpath": "martini3/martini_v3.0.0_solvents_v1.itp", **assets["solvents_itp"]},
                {"relpath": "martini3/martini_v3.0.0_ions_v1.itp", **assets["ions_itp"]}]
    peptide = {"n_atoms": len(beads), "atom_names": [b.get("bead_name") for b in beads],
               "adapted_types": [b.get("adapted_type") for b in beads],
               "charges": [b.get("charge") for b in beads], "masses": [b.get("model_mass") for b in beads],
               "bead_order": [b.get("row_ordinal") for b in beads],
               "particle_roles": [b.get("particle_role") for b in beads]}
    peptide["facts_digest"] = helper._digest(peptide)
    cid = "%s_%s" % (seq, rep)
    config = {"schema": helper.CONFIG_SCHEMA, "work_root": root + "/common/" + cid, "execution_run_id": cid,
              "sequence": seq, "replicate": rep, "six_seeds": dict(six_seeds),
              "n_peptides": helper.N_PEPTIDES, "cg_mono": rows["inputs/cg_mono/%s.pdb" % seq],
              "packing_assets": assets, "topology_includes": includes, "mdp_files": mdp_rows,
              "peptide_atom_facts": peptide}
    config["config_digest"] = helper._digest(config)
    require(config["n_peptides"] == expected_n and peptide["bead_order"] == list(range(1, peptide["n_atoms"] + 1)),
            "config_peptide_count_or_order_ne")
    helper.validate_config(config, rehash_physical=False)
    return config


# ------------------------------------------------------------------------------------------------------ records read once
def binding_line_of(text):
    lines = [line for line in text.splitlines() if line.startswith("BINDING = ")]
    require(len(lines) == 1, "binding_line_ne_once")
    return lines[0]


def toolchain():
    """gmx (41bd8ba6, same sm120 package on every node), env, interpreter, nvidia-smi and claim path of the executed
    A/Z BUILD binding (package_v3b/build_az.py:4); only host, root and the plan change."""
    b = ast.literal_eval(binding_line_of(read_pinned(AZ / "build_az.py").decode("utf-8"))[len("BINDING = "):])
    require(b["gmx"]["sha256"] == "41bd8ba63a4a3bed9e3b869751181e2c03e4660b5a0116775108c3f30d253580", "gmx_ne")
    return {k: copy.deepcopy(b[k]) for k in ("gmx", "env", "interpreter", "nvidia_smi", "claim")}


def host_evidence():
    lines = [json.loads(x) for x in read_pinned(PENTA3_READOUT_M3).decode("utf-8").splitlines()[:2]]
    require(lines[0].get("event") == "PRE_CLAIM_PROBE" and lines[0].get("hostname") == HOST
            and lines[0].get("boot_id") == BOOT_LAST_SEEN and lines[1].get("event") == "READOUT_START"
            and lines[1].get("host") == HOST and lines[1].get("node") == "m3", "m3_host_evidence_ne")
    return {"node": "m3", "host": HOST, "boot_id": BOOT_LAST_SEEN, "utc": lines[1]["utc"],
            "source": rel(PENTA3_READOUT_M3) + " lines 1-2", "sha256": PINS[PENTA3_READOUT_M3]}


def relay_rows():
    """cg_mono PDBs of KWW/WKW: sha and size from the stage-2 cg_mono manifest (read 09-07) and the 12 B3 configs."""
    files = json.loads(read_pinned(MONO_READ))["result"]["files"]
    item = files["manifests/cg_mono_manifest.json"]
    require(sha(item["text"].encode("utf-8")) == item["sha256"] and len(item["text"].encode("utf-8")) == item["size"],
            "cg_mono_manifest_text_ne_record")
    manifest = json.loads(item["text"])
    rows = []
    for seq in SEQUENCES:
        m = manifest[seq]
        require(m["path"] == "cg_mono/%s.pdb" % seq, "cg_mono_manifest_path_ne")
        for r in ("s7", "s8", "s9", "s10", "s11", "s12"):
            cg = json.loads(read_pinned(B3_CONFIGS[(seq, r)]))["cg_mono"]
            require({k: cg[k] for k in ("size", "sha256")} == {"size": m["size"], "sha256": m["sha256"]},
                    "cg_mono_b3_config_ne_manifest:%s_%s" % (seq, r))
        rows.append({"relpath": "inputs/cg_mono/%s.pdb" % seq, "size": m["size"], "sha256": m["sha256"]})
    return rows


def b3_consistency(a_itps, beads_of):
    """The 12 B3/B4 configs of KWW and WKW: same adapted ITP and native sha, same bead facts, same packing parameters
    and frozen asset shas, 600 peptides.  Returns the per-config adapted / native shas (all equal)."""
    out = {}
    for (seq, r), path in sorted(B3_CONFIGS.items()):
        cfg = json.loads(read_pinned(path))
        beads = beads_of[seq]
        facts = cfg["peptide_atom_facts"]
        require(cfg["n_peptides"] == N_PEPTIDES and cfg["sequence"] == seq and cfg["replicate"] == r
                and cfg["adapted_itp"]["sha256"] == sha(a_itps[seq]) and cfg["adapted_itp"]["size"] == len(a_itps[seq])
                and cfg["adapted_itp"]["native_itp_sha256"] == NATIVE_SHA[seq]
                and cfg["packing_parameters"] == {"box_edge_nm": 20.0, "insert_radius_nm": 0.21, "insert_scale": 1.0,
                                                  "salt_molar": 0.15, "solvate_radius_nm": 0.21, "solvate_scale": 1.0}
                and facts["atom_names"] == [b["bead_name"] for b in beads]
                and facts["adapted_types"] == [b["adapted_type"] for b in beads]
                and facts["charges"] == [b["charge"] for b in beads] and facts["masses"] == [b["model_mass"] for b in beads]
                and facts["particle_roles"] == [b["particle_role"] for b in beads], "b3_config_ne:%s_%s" % (seq, r))
        for role, src in (("martini_ff", "inputs/forcefield/martini_v3.0.0.itp"),
                          ("ions_itp", "inputs/forcefield/martini_v3.0.0_ions_v1.itp"),
                          ("solvents_itp", "inputs/forcefield/martini_v3.0.0_solvents_v1.itp"),
                          ("water_gro", "inputs/packing/water.gro"), ("radii", "inputs/packing/vdwradii.dat"),
                          ("resolver", "inputs/resolver/m3_packing_resolver.json"),
                          ("coverage_receipt", "inputs/resolver/packing_coverage_receipt.json")):
            require(cfg["packing_assets"][role]["sha256"] == PINS[COPY[src]], "b3_asset_ne:%s:%s_%s" % (role, seq, r))
        out["%s_%s" % (seq, r)] = {"config_sha256": PINS[path], "adapted_itp_sha256": cfg["adapted_itp"]["sha256"],
                                   "native_itp_sha256": cfg["adapted_itp"]["native_itp_sha256"]}
    remote = read_pinned(TRI_REMOTE_SHA).decode("utf-8").split()
    require(remote[0] == sha(a_itps["KWW"]) and remote[1].endswith("/KWW_s7/PEP_0.itp")
            and remote[2] == sha(a_itps["WKW"]) and remote[3].endswith("/WKW_s7/PEP_0.itp"), "tri_remote_sha_ne")
    return out


def rehearsal_references(a_itps):
    refs = {}
    for line in read_pinned(LOW_XLAYER_M3).decode("utf-8").splitlines():
        rec = json.loads(line)
        res = rec.get("result") if isinstance(rec.get("result"), dict) else None
        if rec.get("event") == "RUN_READOUT_COMPLETE" and res and res.get("run") in REHEARSAL_RUN.values():
            seq = res["sequence"]
            require(res["run"] == REHEARSAL_RUN[seq] and res["source_identity"]["itp"]["sha256"] == sha(a_itps[seq]),
                    "rehearsal_reference_itp_ne_A")
            tpr = res["source_identity"]["tpr"]
            require(tpr["path"] == "<node>/first_paper_b3_m3_runs_v0_1/%s/md.tpr" % res["run"], "tpr_path_ne")
            refs[seq] = {"run": res["run"], "path": tpr["path"], "size": tpr["size"], "sha256": tpr["sha256"],
                         "source": rel(LOW_XLAYER_M3) + " (RUN_READOUT_COMPLETE source_identity.tpr)"}
    require(sorted(refs) == list(SEQUENCES), "rehearsal_references_ne")
    return refs


def override_sources():
    text = read_pinned(AZ / "build_az.py").decode("utf-8")
    expected = {"load_go": [103, 110], "common_start": [196, 242], "gate_modules": [370, 380],
                "topology_pair": [390, 407], "main": [478, 531]}
    for name, lines in expected.items():
        require(source_of(AZ / "build_az.py", name)[1] == lines, "override_line_range_ne:" + name)
    return text, expected


# ------------------------------------------------------------------------------------------------------ assembly
def gate_module_text():
    parts = [GATE_HEADER, "TPR_FORM = " + repr(TPR_FORM) + "\n", source_of(OFF_SELFTEST, "FT")[0] + "\n\n\n"]
    for name, path in GATE_SOURCES:
        parts.append(apply_edits(source_of(path, name)[0], GATE_EDITS[name], "gate:" + name) + "\n\n\n")
    parts.append(A_SIDE_CHECK)
    text = "".join(parts)
    tree = ast.parse(text)
    names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
    require(not ({"az", "TARGETS", "sequence"} & names) and not any(isinstance(n, ast.Assert) for n in ast.walk(tree)),
            "gate_module_residue:%s" % sorted({"az", "TARGETS", "sequence"} & names))
    compile(text, "g4low_aoff_gate.py", "exec")
    return text


def common_start_text():
    original, lines = source_of(AZ / "build_az.py", "common_start")
    require(lines == [196, 242], "common_start_line_range_ne")
    text = apply_edits(original, COMMON_START_EDITS, "common_start")
    require('"""' not in text and not text.endswith("\\") and "1200" not in text, "common_start_text_unembeddable")
    return text


def build_program_text():
    text = BUILD_TEMPLATE.replace("@@COMMON_START@@", common_start_text())
    require(text.count('COMMON_START = r"""def common_start(c):') == 1, "build_template_common_start_ne")
    compile(text, "build_g4low.py", "exec")
    embedded = [n for n in ast.parse(text).body if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
                and n.targets[0].id == "COMMON_START"]
    require(len(embedded) == 1 and ast.literal_eval(embedded[0].value) == common_start_text(), "embedded_common_start_ne")
    return text


def launch_binding(tool, candidate_sha):
    b = {"root": REMOTE_ROOT, "host": HOST, "gmx": tool["gmx"], "env": tool["env"], "interpreter": tool["interpreter"],
         "nvidia_smi": tool["nvidia_smi"], "claim": tool["claim"], "ntomp": LAUNCH_NTOMP, "go_schema": GO_SCHEMA,
         "ns_per_run": NS_PER_RUN, "schema": "second-paper-g4low-aoff-launch-binding-v0.1",
         "launch_go_relpath": LAUNCH_GO_RELPATH, "disk_min_launch": DISK_MIN_LAUNCH, "max_lanes": MAX_LANES,
         "runs_per_gpu": RUNS_PER_GPU, "poll_seconds": POLL_SECONDS, "order": order(), "candidate_sha256": candidate_sha}
    return b


def launch_program_text(binding):
    src = read_pinned(AZ_LAUNCH).decode("utf-8")
    old = binding_line_of(src)
    edits = launch_edits(old, "BINDING = " + repr(binding))
    text = apply_edits(src, edits, "launch")
    for token in ("AZ_", "-az-", "launch_az", "== 18", "18_OF_18", "pinoffset", "saz", "KFF", "FKF", "FFK"):
        require(token not in text, "launch_residue:" + token)
    compile(text, "launch_g4low.py", "exec")
    require(revert_edits(text, edits, "launch") == src, "launch_revert_ne_az")
    return text, edits


def comparator_text():
    src = read_pinned(AZ_COMPARATOR).decode("utf-8")
    text = apply_edits(src, COMPARATOR_EDITS, "comparator")
    compile(text, "postbuild_fullkey_compare_g4low.py", "exec")
    require("out_m3.jsonl" not in text and "== 18" not in text, "comparator_residue")
    return text


def order():
    return ["%s_%s_%s" % (seq, lab, arm) for lab in LABELS for seq in SEQUENCES for arm in ARM_NAMES]


def deterministic_tarball(members):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.PAX_FORMAT) as tf:
        for name in sorted(members):
            data = members[name]
            info = tarfile.TarInfo(name)
            info.size, info.mode, info.mtime, info.uid, info.gid, info.uname, info.gname = len(data), 0o444, 0, 0, 0, "root", "root"
            tf.addfile(info, io.BytesIO(data))
    out = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as gz:
        gz.write(buf.getvalue())
    return out.getvalue()


def assemble():
    """Everything of the package in memory: {package relpath: bytes}, plus metadata.  Writes nothing."""
    check_pins()
    go_lines = read_pinned(GO_ARCHIVE).decode("utf-8").splitlines()
    require(go_lines[7] == "> Go", "go_archive_quote_ne")
    root, pkg = REMOTE_ROOT, REMOTE_ROOT + "/package"
    tool, host = toolchain(), host_evidence()
    registry = json.loads(read_pinned(AZ / "inputs" / "registry.json"))
    beads_of = {seq: registry[seq]["beads"] for seq in SEQUENCES}
    frozen = frozen_helper()
    helper = c600_helper()
    R = load_module("g4low_b3_render_mdp", B3_RENDER)
    C600, B2P = seed_modules()
    override_sources()

    files = {relpath: read_pinned(src) for relpath, src in COPY.items()}
    az_manifest = json.loads(read_pinned(AZ_PKG_MANIFEST))
    for relpath, src in COPY.items():
        if AZ in src.parents:
            row = az_manifest["files"][str(src.relative_to(AZ))]
            require({"size": row["size"], "sha256": row["sha256"]} == {"size": len(files[relpath]), "sha256": sha(files[relpath])},
                    "copy_ne_az_manifest:" + relpath)
    relay_az = {r["relpath"]: r for r in az_manifest["relay"]}
    for relpath in ("inputs/resolver/m3_packing_resolver.json", "inputs/resolver/packing_coverage_receipt.json"):
        require({"size": relay_az[relpath]["size"], "sha256": relay_az[relpath]["sha256"]}
                == {"size": len(files[relpath]), "sha256": sha(files[relpath])}, "relay_local_copy_ne_az:" + relpath)
    files["bin/wp2_m3_prep_pack_c600_v0_1.py"] = c600_helper_text().encode("utf-8")

    a_itps, natives, offs, registered, expect = {}, {}, {}, {}, {}
    for seq in SEQUENCES:
        a_raw = read_pinned(TRI_ITP[seq])
        native = native_from_adapted(a_raw.decode("utf-8"), beads_of[seq]).encode("utf-8")
        require(sha(native) == NATIVE_SHA[seq], "native_reconstruction_sha_ne:" + seq)
        types = [b["adapted_type"] for b in beads_of[seq]]
        require(frozen.derive_adapted_itp(native, types)[0] == a_raw == helper.derive_adapted_itp(native, types)[0],
                "native_to_A_derivation_ne:" + seq)
        off_text, rows = off_from_a(a_raw.decode("utf-8"), seq)
        a_itps[seq], natives[seq], offs[seq], registered[seq] = a_raw, native, off_text.encode("utf-8"), rows
        expect[seq] = expectations(a_raw.decode("utf-8"), beads_of[seq], N_PEPTIDES)
        files["inputs/native_itp/%s.itp" % seq] = native
        files["itp/%s_A.itp" % seq] = a_raw
        files["itp/%s_OFF.itp" % seq] = offs[seq]
    b3 = b3_consistency(a_itps, beads_of)
    relay = relay_rows()
    refs = rehearsal_references(a_itps)

    ledger = seed_ledger(C600, B2P)
    files["seed_ledger.json"] = pretty(ledger)
    commons_of = {c["common_id"]: c for c in ledger["commons"]}
    mdp_rel = {}
    for cid, c in commons_of.items():
        for phase, raw in render_mdps(R, cid, c["seeds"]).items():
            mdp_rel[(cid, phase)] = "mdp/%s/%s.mdp" % (cid, phase)
            files[mdp_rel[(cid, phase)]] = raw
    rows = {relpath: file_row(root, relpath, raw) for relpath, raw in files.items()
            if relpath.startswith(("inputs/", "mdp/shared/"))}
    for r in relay:
        rows[r["relpath"]] = {"path": pkg + "/" + r["relpath"], "size": r["size"], "sha256": r["sha256"]}
    configs, commons_bind, arms_bind = {}, [], []
    for cid, c in commons_of.items():
        seq, lab = c["sequence"], c["replicate"]
        mdp_rows = {"em": {"relpath": "mdp/shared/em.mdp", **rows["mdp/shared/em.mdp"]}}
        for phase in ("nvt", "npt", "production"):
            mdp_rows[phase] = {"relpath": mdp_rel[(cid, phase)], **file_row(root, mdp_rel[(cid, phase)], files[mdp_rel[(cid, phase)]])}
        config = common_config(helper, seq, lab, c["seeds"], mdp_rows, root, rows, beads_of[seq], N_PEPTIDES)
        files["config/%s.json" % cid] = helper._canonical_bytes(config)
        configs[cid] = config["config_digest"]
        commons_bind.append({"id": cid, "sequence": seq, "replicate": lab, "config_relpath": "config/%s.json" % cid,
                             "insert_seed": c["seeds"]["insert_seed"], "genion_seed": c["seeds"]["genion_seed"],
                             "A_itp_sha256": sha(a_itps[seq])})
        for arm in ARM_NAMES:
            itp_rel = "itp/%s_%s.itp" % (seq, arm)
            arms_bind.append({"run_id": "%s_%s" % (cid, arm), "common_id": cid, "sequence": seq, "arm": arm,
                              "itp_relpath": itp_rel, "itp_sha256": sha(files[itp_rel]),
                              "seeds": {r: c["seeds"][r] for r in C600.DYNAMICS_SEED_FIELDS},
                              "mdp": {ph: {"relpath": mdp_rows[ph]["relpath"], "sha256": mdp_rows[ph]["sha256"]}
                                      for ph in ("em", "nvt", "npt", "production")}})
    require([a["run_id"] for a in arms_bind] == order(), "arm_order_ne")
    files["gate/g4low_aoff_gate.py"] = gate_module_text().encode("utf-8")
    gate_shas = {Path(r).name: sha(files[r]) for r in ("gate/M2_effective_topology_summary_20260907.py",
                                                       "gate/M3_effective_topology_summary_20260907.py",
                                                       "gate/g4low_aoff_gate.py")}
    build_binding = {"root": root, "host": HOST, **tool, "ntomp": BUILD_NTOMP, "go_schema": GO_SCHEMA,
                     "ns_per_run": NS_PER_RUN, "schema": "second-paper-g4low-aoff-build-binding-v0.1",
                     "build_go_relpath": BUILD_GO_RELPATH, "disk_min_build": DISK_MIN_BUILD, "build_gpu_index": 0,
                     "monomer_em_mdp": pkg + "/mdp/shared/monomer_condition_em.mdp", "em_mdp": pkg + "/mdp/shared/em.mdp",
                     "water_gro": pkg + "/inputs/packing/water.gro", "copy_from_common": list(COPY_FROM_COMMON),
                     "commons": commons_bind, "arms": arms_bind, "nsteps": NSTEPS, "gate_module_sha256": gate_shas,
                     "seed_ledger_digest": ledger["ledger_digest"], "allowed_differences": ALLOWED_DIFFERENCES,
                     "rlist_exemption": RLIST_EXEMPTION}
    overrides = {
        "bind": "rebinds BINDING, ROOT, PKG, RECEIPTS, LOGS, GMX, ENV, NVSMI (reuse/build_az.py:4-11) and ARMS (:153)",
        "common_start": {"source": "reuse/build_az.py:196-242", "how": "source text + asserted edits, executed in the "
                         "reused namespace (old strings: MANIFEST.json replacement_tables of the local render)",
                         "edits": [{"label": l, "new": n, "count": k} for l, o, n, k in COMMON_START_EDITS]},
        "gate_modules": {"source": "reuse/build_az.py:370-380", "how": "replaced (no phase-diagnostic module)"},
        "topology_pair": {"source": "reuse/build_az.py:390-407", "how": "replaced by the difference gate"},
        "load_go": {"source": "reuse/build_az.py:103-110", "how": "replaced (12 runs; candidate + manifest bound)"},
        "main": {"source": "reuse/build_az.py:478-531", "how": "replaced (same steps; arms A/OFF; G4LOW records)"}}
    candidate = {
        "schema": "second-paper-g4low-aoff-candidate-v0.1", "status": "LOCAL_RENDER_NOT_DEPLOYED_NO_GO",
        "scope": ("adapted-M3, low concentration (600 peptides per box, nominal 20 nm, 0.15 M NaCl, as the B3/B4 runs); "
                  "G4 KWW and WKW; 3 new common starts per sequence (slo1-slo3); arm A = original ITP, arm OFF = k of the "
                  "two registered SC1-BB-BB-SC1 dihedrals 75 -> 0; 12 runs x 350 ns = 4.2 us; nothing else"),
        "authority": {"go_archive": rel(GO_ARCHIVE), "go_archive_sha256": PINS[GO_ARCHIVE],
                      "user_words_verbatim": "Go", "go_files": "not written by the renderer"},
        "n_runs": N_RUNS, "n_pairs": len(commons_bind), "ns_per_run": NS_PER_RUN, "production_us_total": 4.2,
        "sequences": list(SEQUENCES), "replicate_labels": list(LABELS), "arms": list(ARM_NAMES), "order": order(),
        "pairing": ("A and OFF of the same sequence and the same common start form a pair; same-numbered starts of "
                    "different sequences are not paired"),
        "seed_policy": ledger["policy_text"],
        "targets_1based": {seq: [r["atoms_1based"] for r in registered[seq]] for seq in SEQUENCES},
        "a_side_expectations": expect, "rehearsal_references": refs,
        "launch_plan": {"host": HOST, "gpus_used": 1, "runs_per_gpu": RUNS_PER_GPU, "ntomp": LAUNCH_NTOMP,
                        "max_lanes": MAX_LANES, "mdrun_pin": "off", "build_ntomp": BUILD_NTOMP},
        "allowed_differences": ALLOWED_DIFFERENCES, "overrides": overrides, "build_binding": build_binding}
    files["candidate.json"] = pretty(candidate)
    lb = launch_binding(tool, sha(files["candidate.json"]))
    launch_text, l_edits = launch_program_text(lb)
    files["launch_g4low.py"] = launch_text.encode("utf-8")
    files["build_g4low.py"] = build_program_text().encode("utf-8")
    files["gate_rehearsal_g4low.py"] = REHEARSAL_TEMPLATE.encode("utf-8")
    compile(REHEARSAL_TEMPLATE, "gate_rehearsal_g4low.py", "exec")
    manifest = {"schema": "second-paper-g4low-aoff-package-manifest-v0.1",
                "files": {r: {"size": len(raw), "sha256": sha(raw)} for r, raw in sorted(files.items())},
                "relay": relay}
    files["package_manifest.json"] = pretty(manifest)
    tarball = deterministic_tarball({"package/" + r: raw for r, raw in files.items()})
    meta = {"ledger": ledger, "candidate": candidate, "launch_binding": lb, "launch_edits": l_edits, "relay": relay,
            "b3": b3, "host": host, "tool": tool, "configs": configs, "a_itps": a_itps, "natives": natives, "offs": offs,
            "registered": registered, "tarball": tarball, "comparator": comparator_text().encode("utf-8")}
    return files, meta


# ------------------------------------------------------------------------------------------------------ resolutions
RESOLUTIONS = [
    {"choice": "build map 1: node and lanes",
     "resolution": ("single host m3 (<node-host>; 1 x RTX 5090, 25-core quota); BUILD as A/Z "
                    "(NVT/NPT 16 threads); LAUNCH 3 concurrent mdruns x 8 threads on GPU 0, -pin off, max_lanes 3"),
     "basis": ("recommended option; precedent ruling 2026-10-01a (WFD extension, 3 x 8 = 24 cores within the 25-core "
               "quota) and the B3/B4 low-concentration runner (b3_runner.sh:949, --per-gpu 3 --ntomp 8 -pin off); m3 "
               "holds the B3 KWW/WKW reference runs, the B3 source tree (cg_mono) and the first-paper v0_4 package"),
     "needs_user_confirmation": ("yes: differs from the scFix single-lane precedent (29c 'm2.1 single GPU, one MD at a time', "
                                 "continued for A/Z and OFF); choosing 1 x 16 instead needs a re-render before deployment "
                                 "(the launcher is a package file bound by the BUILD GO)")},
    {"choice": "build map 2: topology gate",
     "resolution": ("difference gate (OFF excerpt byte-equal to the A excerpt without its two PDIHS) + light A-side "
                    "check; the frozen G1 verifier is not called; real-data pre-validation by gate_rehearsal_g4low.py "
                    "on the B3 KWW_s7 / WKW_s7 md.tpr (read-only gmx dump -s -param) before any GO"),
     "basis": "recommended option and its recommended readiness dump"},
    {"choice": "build map 3 / note map 1: dynamics seed policy",
     "resolution": ("common random numbers: one MDP set per common start, used by both arms; the only input "
                    "difference between A and OFF is the two k tokens"),
     "basis": ("build-map recommendation (OFF v2 precedent) and the user's design 'everything else unchanged'; the "
               "note map recommended independent per-arm seeds (A/Z ledger semantics); the two maps conflict and the "
               "pre-read note must state the policy actually rendered here (arms not independent replicates; seed "
               "reuse not a precision basis); independent seeds would need a re-render")},
    {"choice": "build map 4: seed roots",
     "resolution": "c600 adapted-M3 roots reused (not minted), new run-id namespace second_paper/g4low_aoff/M3/low",
     "basis": "recommended option (penta3/pentag4 precedent); 36 new seeds checked against every local seed universe"},
    {"choice": "build map 5: cg_mono source",
     "resolution": ("relay entries in the package manifest (sha/size from the stage-2 cg_mono manifest and the 12 B3 "
                    "configs); the operator copies KWW.pdb / WKW.pdb from <node>/first_paper_b3_source_v0_1/"
                    "assets/m3/cg_mono/ on m3 into <root>/package/inputs/cg_mono/; verify_package refuses absence or "
                    "any other bytes"),
     "basis": ("the recommended option (fetch read-only, carry in the package) needs remote access, excluded in this "
               "task; the relay form is the A/Z v1/v2 mechanism and needs no re-render")},
    {"choice": "build map 6: actual MDP check",
     "resolution": ("LAUNCH condition: postbuild_fullkey_compare_g4low.py (A/Z comparator + COMPARATOR_EDITS) on the 12 "
                    "production_mdout.mdp written by BUILD vs the executed B3 KWW_s7 / WKW_s7 production_mdout.mdp; only "
                    "nsteps, ld-seed, gen-seed and comments may differ"),
     "basis": "recommended option (29c §2 style)"},
    {"choice": "build map 7: rlist exemption",
     "resolution": "ruling 30a option A unchanged (production md.tpr rlist only, finite, >= cutoff, |delta| <= 0.002 nm)",
     "basis": "recommended option"},
    {"choice": "build map 8: naming",
     "resolution": ("labels slo1-slo3; run ids <SEQ>_<label>_<A|OFF>; remote root " + REMOTE_ROOT + "; topol.top "
                    "system line = the B3 line; local directory name fixed by the task (G4LOW_AOFF_PREP_20261004)"),
     "basis": "recommended option; the local directory name comes from the task text"},
    {"choice": "build map 9: container restart",
     "resolution": ("the launcher has no resume path: on a restart stop and report; any replay (the 10-03 'C' form) "
                    "needs a new user approval"),
     "basis": "recommended option"},
    {"choice": "build map 10: 'Added 600 molecules' check",
     "resolution": ("not added: an incomplete insertion makes topol.top and the coordinates disagree and the ions "
                    "grompp stops; finalize also checks 600 x 15 atom names"),
     "basis": "recommended option"}]


def edits_record(edits):
    return [{"label": label, "old": old, "new": new, "count": count} for label, old, new, count in edits]


def local_manifest(files, meta, tar_info):
    me = Path(__file__).resolve()
    ledger, cand = meta["ledger"], meta["candidate"]
    launch = meta["launch_edits"]
    return {
        "schema": "second-paper-g4low-aoff-local-render-v0.1",
        "status": "LOCAL_RENDER_ONLY_NOT_DEPLOYED_NO_GO_FILE_WRITTEN",
        "rendered_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "renderer": {"path": rel(me), "sha256": sha(me.read_bytes())},
        "authority": {"go_archive": rel(GO_ARCHIVE), "sha256": PINS[GO_ARCHIVE], "user_words_verbatim": "Go",
                      "design_lines": "14-22 (user's design quoted); 24-30 (executor's reading)",
                      "not_authorized_here": "deployment, BUILD, LAUNCH, readout; no GO file is written by this renderer"},
        "package_dir": "package", "package_target_on_host": REMOTE_ROOT + "/package",
        "package_manifest_sha256": sha(files["package_manifest.json"]),
        "candidate_sha256": sha(files["candidate.json"]),
        "package_files": json.loads(files["package_manifest.json"])["files"],
        "relay_not_local": [{**r, "copy_on_host_from": "<node>/first_paper_b3_source_v0_1/assets/m3/cg_mono/"
                             + Path(r["relpath"]).name, "known_holders": ["m3", "bj1"]} for r in meta["relay"]],
        "deployment_tarball": tar_info,
        "seed_ledger": {"file_sha256": sha(files["seed_ledger.json"]), "ledger_digest": ledger["ledger_digest"],
                        "policy": ledger["policy"], "exclusion": ledger["exclusion"]},
        "run_matrix": {"order": cand["order"], "commons": ledger["commons"], "arms": ledger["arms"]},
        "remote": {"alias": ALIAS, "host": HOST, "root": REMOTE_ROOT, "host_evidence": meta["host"],
                   "toolchain": meta["tool"], "launch_plan": cand["launch_plan"]},
        "go_files_required": {
            "build": {"relpath": BUILD_GO_RELPATH, "fields": {"schema": GO_SCHEMA, "scope": "build", "runs": N_RUNS,
                                                                "ns_per_run": NS_PER_RUN,
                                                                "candidate_sha256": sha(files["candidate.json"]),
                                                                "package_manifest_sha256": sha(files["package_manifest.json"]),
                                                                "authorized_by": "Go (verbatim; interpretation goes to executed_by)",
                                                                "executed_by": "<executor and its reading>", "utc": "<utc>"}},
            "launch": {"relpath": LAUNCH_GO_RELPATH, "fields": {"schema": GO_SCHEMA, "scope": "launch", "runs": N_RUNS,
                                                                  "ns_per_run": NS_PER_RUN,
                                                                  "package_manifest_sha256": sha(files["package_manifest.json"]),
                                                                  "build_receipt_sha256": "<sha256 of the real receipts/build_receipt.json; never pre-filled>",
                                                                  "authorized_by": "Go (verbatim)", "executed_by": "<...>", "utc": "<utc>"}}},
        "byte_identical_copies": {r: {"source": rel(src), "sha256": PINS[src]} for r, src in sorted(COPY.items())},
        "replacement_tables": {
            "bin/wp2_m3_prep_pack_c600_v0_1.py": {"source": rel(AZ_HELPER), "source_sha256": PINS[AZ_HELPER],
                                                  "edits": edits_record(HELPER_EDITS)},
            "build_g4low.py:COMMON_START": {"source": rel(AZ / "build_az.py") + ":196-242",
                                            "edits": edits_record(COMMON_START_EDITS)},
            "gate/g4low_aoff_gate.py": {name: {"source": rel(path), "source_sha256": PINS[path],
                                                "edits": edits_record(GATE_EDITS[name])} for name, path in GATE_SOURCES},
            "launch_g4low.py": {"source": rel(AZ_LAUNCH), "source_sha256": PINS[AZ_LAUNCH],
                                "binding_line": {"old_sha256": sha(launch[0][1].encode()), "new": meta["launch_binding"]},
                                "edits": edits_record(launch[1:])},
            "postbuild_fullkey_compare_g4low.py": {"source": rel(AZ_COMPARATOR), "source_sha256": PINS[AZ_COMPARATOR],
                                                   "edits": edits_record(COMPARATOR_EDITS)},
            "mdp/<common>/{nvt,npt,production}.mdp": {"templates": {ph: {"source": rel(p), "sha256": PINS[p]}
                                                                    for ph, p in B3_TEMPLATES.items()},
                                                      "renderer": {"source": rel(B3_RENDER), "sha256": PINS[B3_RENDER],
                                                                   "function": "render_bytes(template, 'm3', tokens)"},
                                                      "headers": MDP_HEADERS,
                                                      "extra_edit": "production nsteps %d -> %d" % (B3_NSTEPS, NSTEPS)},
            "itp/<SEQ>_OFF.itp": "itp/<SEQ>_A.itp with the k token of lines 109 and 110 replaced: 75 -> 0",
            "inputs/native_itp/<SEQ>.itp": ("itp/<SEQ>_A.itp with the [ atoms ] type token replaced by the registry "
                                            "native_type (same length); sha equals the B3 config record")},
        "b3_consistency": meta["b3"],
        "packing_config_digests": meta["configs"],
        "allowed_differences": ALLOWED_DIFFERENCES,
        "resolutions": RESOLUTIONS,
        "estimates": {
            "build": "about 1 h: 12 single-thread CPU EMs (A/Z and OFF records: 190-240 s each) + short NVT/NPT + 6 gates",
            "launch_3x8": ("4 waves of 3: about 2.2-3.1 h per wave at 2700-3900 ns/day per slot (600-peptide 3 x 8 "
                           "receipts; TRP rings may be slower), 8.6-12.4 h in total; not a commitment"),
            "storage": "12 x 350 ns XTC of a 600-peptide box: about 70 GB (B3 600-ns XTC ~10 GB each)"},
        "pins": {rel(p): h for p, h in sorted(PINS.items(), key=lambda kv: str(kv[0]))}}


def render(outdir=HERE):
    files, meta = assemble()
    outdir = Path(outdir)
    targets = [outdir / "package", outdir / "deployment_package.tar.gz", outdir / "deployment_archive.json",
               outdir / "postbuild_fullkey_compare_g4low.py", outdir / "MANIFEST.json"]
    require(not any(os.path.lexists(t) for t in targets), "render_target_exists")
    for relpath, raw in sorted(files.items()):
        write_once(outdir / "package" / relpath, raw)
    write_once(outdir / "deployment_package.tar.gz", meta["tarball"])
    with tarfile.open(outdir / "deployment_package.tar.gz", "r:gz") as tf:
        members = {m.name: tf.extractfile(m).read() for m in tf.getmembers()}
    require(members == {"package/" + r: raw for r, raw in files.items()}, "tarball_readback_ne")
    tar_info = {"path": "deployment_package.tar.gz", "size": len(meta["tarball"]), "sha256": sha(meta["tarball"]),
                "n_members": len(members), "members": "package/<every package_manifest file> + package/package_manifest.json",
                "relay_files_not_included": [r["relpath"] for r in meta["relay"]],
                "status": "PACKED_LOCAL_READBACK_VERIFIED_NOT_DEPLOYED"}
    write_once(outdir / "deployment_archive.json", pretty(tar_info))
    write_once(outdir / "postbuild_fullkey_compare_g4low.py", meta["comparator"], 0o444)
    write_once(outdir / "MANIFEST.json", pretty(local_manifest(files, meta, tar_info)))
    summary = {"status": "RENDERED_LOCAL_NOT_DEPLOYED_NO_GO", "n_package_files": len(files),
               "package_manifest_sha256": sha(files["package_manifest.json"]),
               "candidate_sha256": sha(files["candidate.json"]), "tarball_sha256": sha(meta["tarball"]),
               "manifest_sha256": sha((outdir / "MANIFEST.json").read_bytes()),
               "seed_ledger_digest": meta["ledger"]["ledger_digest"]}
    print(json.dumps(summary, indent=1))
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--render", action="store_true", help="write the package into this directory (O_EXCL)")
    ap.add_argument("--check", action="store_true", help="assemble in memory only; write nothing")
    args = ap.parse_args(argv)
    if args.render:
        render()
    else:
        files, meta = assemble()
        print(json.dumps({"assembled_in_memory": len(files), "package_manifest_sha256": sha(files["package_manifest.json"]),
                          "candidate_sha256": sha(files["candidate.json"])}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
