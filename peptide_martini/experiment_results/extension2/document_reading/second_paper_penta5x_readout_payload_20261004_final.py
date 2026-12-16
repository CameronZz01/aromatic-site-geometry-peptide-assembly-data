"""Thin read-only payload: second paper, penta5x pentapeptides (SWWKS / SWDFS / SWFDS), low concentration (N = 600), 0-600 ns (2026-10-04).

Defined by the penta5x pre-read note paper2_SWWKS_and_G6_pentapeptide_preread_note_2026-10-04.md (bound by sha at render; the executor writes it from the
draft paper2_SWWKS_and_G6_pentapeptide_preread_note_draft_2026-10-04.md before any penta5x data) and the production configuration
paper2_derived/PENTA5X_source_20261004/PRODUCTION_CONFIG.md (281c5d72...), under the user's own words of 2026-10-04 (paper1_batch_derived/rulings/
AUTHOR_INPUT_20261004f_expand_parallel_8penta_highlow.md, 266f0a8b...; AUTHOR_INPUT_20261004e_go_after_prep.md, 366f7ea4..., a conditional
release). This file is not a GO. Derived from the G4 payload second_paper_pentag4_readout_payload_20261003_final.py (4056481f..., not
modified) by the explicit replacement table of derive_penta5x_readout.py (record derive_penta5x_readout.record.json): names, roots, arms,
sequences, aromatic residues, counts, pins of the new inputs, the definitions text, a render-time arm -> node table and the local
candidate fields (launch records and per-run concentration facts, adapted from the hepta3 payload c6cfe9dc...) change; the self-test is
rewritten for the new inputs. The REMOTE program text after the constants block of a node program is pentag4's byte for byte (the
self-test builds pentag4's program with the pentag4 final payload and compares): the low-concentration payload's remote text and constants
(second_paper_lowconc_sites_readout_payload_20260928.py, 194234b6..., by ast), the frozen site kernel, scanner and scanner_namespace
wrapper, and penta3's one remote override (aromatic_selection residue-count guard = sequence length). The transport is the WFD sibling's
(0a4a6d8c..., by ast: control master, pre-claim probe with niceness >= 19, one claim, one ssh -T run, O_EXCL streams, exit codes
0/1/3/4, no re-execution path); the remote command runs under nice -n 19 (and ionice -c3 -t when present).
Scope: SWWKS / SWDFS / SWFDS x M2 / M3 x A (r1-r3) / B (r4-r6) = 36 runs, one arm per node. The arm -> node table defaults to
PRODUCTION_CONFIG §5 (tentative: M2_PENTA5X_LOW_A m2.1, M2_PENTA5X_LOW_B bj2, M3_PENTA5X_LOW_A bj1, M3_PENTA5X_LOW_B m3) and is set at
render (and dry check) with --arm-node FILE (JSON arm -> node; four distinct nodes of the host table) to the nodes that ran the arms; the
candidate records it. Bindings come from the two frozen penta5x seed manifests (M2 runs from the M2 sidecar, prep run_id
runs_penta5x/cg_<SEQ>_martini21_path_<rep>, sidecar digest in M2 receipts; M3 runs from the main manifest, main digest in M3 receipts),
physical directories by the production formulas, and the launch records of the run part (the arm's two wave lists, sha-pinned, must list
exactly the node's bound run directories; wave 1 = A r1 / B r4 of each sequence = the --only of the first-wave dry check). Receipt check
unchanged (first-paper-b3-run-receipt-v0.1, B3_RUN_TECHNICAL_PASS, 30001 frames at 20 ps to 600000 ps, N = 600). Sites (PRODUCTION_CONFIG
§9): TRP M2 SC1-SC4 / adapted-M3 SC1-SC5 (SC3 = zero-mass virtual site, kept), PHE SC1-SC3 in both; site counts SWWKS M2 (4,4) / M3 (5,5),
SWDFS and SWFDS M2 (4,3) / M3 (5,3); aromatic residues SWWKS W2,W3 / SWDFS W2,F4 / SWFDS W2,F3; slot 0 = W2. Local only, in the candidate:
per-run concentration facts for the pre-read note §3 (factors 2 / 5 / beads of c; expected masses M2 1008 / 891 / 891, M3 828 / 792 / 792
g/mol pending the production TPR check; NA / CL from the receipt's packing.molecule_counts through a local receipt copy bound by the
readout's receipt sha256; expected NA - CL = -600 q, q = +1 SWWKS, -1 SWDFS / SWFDS).

  --self-test [--tmp DIR]     local checks only (no SSH, no real trajectories)
  --dry-check NODE [--arm-node FILE] [--only RUNS]   print the read-only remote check program (bindings, receipts, GROs, ITP, XTC header); not run
  --render --note FILE [--arm-node FILE] [--exclude FILE]   write the programs + candidate.json into a NEW dir (O_EXCL)
  --execute NODE --adopted-sha SHA    pre-claim probe, one claim, one ssh run (exit codes as the WFD sibling)
"""
from __future__ import annotations
import argparse, ast, hashlib, json, os, re, struct, subprocess, sys, datetime, atexit
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUTDIR = HERE / "paper2_derived" / "PENTA5X_READOUT_20261004"
LOW_PAYLOAD = HERE / "second_paper_lowconc_sites_readout_payload_20260928.py"
WFD_PAYLOAD = HERE / "second_paper_lowconc_wfd_ext_readout_payload_20261002.py"
KERNEL = HERE / "second_paper_aromatic_sites_kernel_20260910.py"
DEFS_DECL = HERE / "paper2_preread_statement_2026-09-10.md"
NOTE = HERE / "paper2_SWWKS_and_G6_pentapeptide_preread_note_2026-10-04.md"      # the penta5x pre-read note: final file written by the executor from the draft (O_EXCL, 0444)
NOTE_SHA = "cf8934d216f5012b0a34a159865bac9f34a4216fef84890ccd38896f8700cfe1"      # "__NOTE_SHA__" until the note is final (render refuses); filled by re-derivation (derive_penta5x_readout.py --note-sha)
SCANNER = ROOT / "analysis/morphology/wp2/wp2_m3_xtc_physical_grid_v0_1.py"
M3_READER = HERE / "second_paper_m3_xtc_grid_readonly_20260907.py"
PKG = HERE / "paper2_derived" / "PENTA5X_source_20261004"
MAIN_MANIFEST = PKG / "seed" / "penta5x_seed_manifest.json"
M2_SIDECAR = PKG / "seed" / "penta5x_m2_low_seed_manifest.json"
TOPO = HERE / "paper2_derived" / "PENTA5X_E_topology_20261004" / "remote_copy"
PINS = {LOW_PAYLOAD: "194234b618ba63b23a2b11cdc6259b43596f88427eed1276fe70fae203ba99f2",
        WFD_PAYLOAD: "0a4a6d8ce4c99c75f93ea939513230414ae6766b7c7ace093bf6828a1d6111c0",
        KERNEL: "c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416",
        SCANNER: "521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3",
        M3_READER: "4c45f5d369f43a64f5565a6bb8746ef05665fa5d5e44ce7bede7b0476b61745c",
        DEFS_DECL: "745b124e2ccfe6b23aae9563acb51a42c95051aace55ea69751f794433ab1b31",
        MAIN_MANIFEST: "12d6de8dcbc47437d44fdca16323220d4abc072a6e4d47361622843cfc74edcb",
        M2_SIDECAR: "9f54e7ff47cddd1771cd11b61892b02dcd58a9430bd7df396e8af04ba31275e4"}
DIGEST = {"M3": "f47e3764b812c7f3c8d9353e270c9daf17907a3e0548e23cbbbf1399a18f38ed",     # main manifest (M3 receipts)
          "M2": "fbbf039a00ed0b301f7f3221f84579ade3533a282e144b1c03a358f8de2b44a2"}     # M2 sidecar (M2 receipts)
E_ITP_SHA = {("SWWKS", "M2"): "2e8aa27c61ef8a17310e345a112061b66810b09c4d85d0ff02624f6565bbbdf5",
             ("SWWKS", "M3"): "362804600995c64b88ee40d2a8a118c43fcf7462ead933ed099e320b1e827536",
             ("SWDFS", "M2"): "727e1669a70e6efc51e9d2d863583c6aeef664cf668cf33495d1a008d666921c",
             ("SWDFS", "M3"): "b13901619772e80c1e79d691121eb4a565e7867fec42b2951164d59f164220dc",
             ("SWFDS", "M2"): "2277ebc22cc42c7a9e41601119a928292544dc464f8983f5e75e91202faeccfc",
             ("SWFDS", "M3"): "4b51ee77405a613e76c8338ada7cef91335dfa53eb911b87a266a07f594ee44b"}
#            10-04 E topology T5/remote_copy (receipt a6da8b8f, PENTA5X_E_TOPOLOGY_PASS), full sha256; the M3 run ITP is this PEP_0.itp byte for byte
M2_RUN_ITP_SHA = {"SWWKS": "069b9b5fed130b465b687c63e28b9f8f763b655570a5d3cbd4d9759c29e54bf0",
                  "SWDFS": "c8bedcfaf15a728a4222005ab255474d730f1ac07bded946f5985e2a8ad095ea",
                  "SWFDS": "abd49431e3a57ca9a9fc9dbf5a9f7b0517a802a5ed8a039625407c07a7a25412"}
#            M2 ITP regenerated in-run: predicted sha (PRODUCTION_CONFIG §4 :96-102), equal to T5 with comments stripped (self-test)
G4_PAYLOAD = HERE / "second_paper_pentag4_readout_payload_20261003_final.py"     # self-test only: the remote tail must equal pentag4's
G4_PAYLOAD_SHA = "4056481f2e5deeebc02298047d8ac0fa05f9dfb6a75a9315619efeb74a29240b"
CFG, DEPLOY, DRIVER = PKG / "PRODUCTION_CONFIG.md", PKG / "run" / "DEPLOY_MANIFEST.md", PKG / "bin" / "penta5x_node_drive.sh"     # self-test only
CFG_SHA = {CFG: "281c5d7276281d952934ace711e7e8ba88fb083afa60b57baa6eb41ddd4f10a3",
           DEPLOY: "9cec26598379459017e3472654080fcefe00b51b2a43089c2e7f1ed8b856ebb1",
           DRIVER: "eddf19fd9fa3010ecea26882abdf46b4efb4fffc6fa21300f77f700607a4a008"}


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check_pins():
    for p, h in PINS.items(): assert sha(p) == h, f"pinned source drifted: {p}"


def _constants(path, names):
    """Module-level literal assignments of a pinned file by ast: string constants and '+' concatenations of earlier ones."""
    tree = ast.parse(Path(path).read_text(encoding="utf-8")); env = {}

    def ev(n):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Add): return ev(n.left) + ev(n.right)
        if isinstance(n, ast.Name): return env[n.id]
        return ast.literal_eval(n)
    for n in tree.body:
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            try: env[n.targets[0].id] = ev(n.value)
            except Exception: pass
    missing = set(names) - set(env); assert not missing, f"constants missing in {path}: {missing}"
    return {k: env[k] for k in names}


def _functions(path, names):
    src = Path(path).read_text(encoding="utf-8"); tree = ast.parse(src)
    got = {n.name: ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names}
    assert set(got) == set(names), f"functions missing in {path}: {set(names) - set(got)}"
    return got


check_pins()
LOW = _constants(LOW_PAYLOAD, ("N", "SITES", "AA3", "RECEIPT_SCHEMA", "ITP_NAME", "MODEL_LABEL", "SSH", "REMOTE_PY", "PLACEHOLDER",
                               "REMOTE_IMPORTS", "REMOTE_REQUIRE", "REMOTE_FUNCS", "REMOTE_DECODE", "REMOTE_MAIN", "REMOTE_DRY"))
N, SITES, AA3, ITP_NAME, MODEL_LABEL, SSH, PLACEHOLDER = (LOW[k] for k in ("N", "SITES", "AA3", "ITP_NAME", "MODEL_LABEL", "SSH", "PLACEHOLDER"))
_py = LOW["REMOTE_PY"]
REMOTE_PY = (f"if command -v ionice >/dev/null 2>&1; then exec ionice -c3 -t nice -n 19 env P2_IONICE=c3 {_py}; "
             f"else exec nice -n 19 env P2_IONICE=none {_py}; fi")
MUX = True
STDERR_TAIL, STREAM_HEAD = 16384, 512
PROBE = _constants(WFD_PAYLOAD, ("PROBE",))["PROBE"]      # the WFD sibling's probe text: reports niceness, which its probe() requires (>= 19)


def aromatic_override():
    """The low payload's aromatic_selection with ONLY its residue-count guard generalized to the sequence length."""
    funcs = LOW["REMOTE_FUNCS"]
    i = funcs.index("def aromatic_selection(seq, template):"); j = funcs.index("\ndef ", i + 1)
    orig = funcs[i:j]
    old = '    require(len(order)==3 and len(set(order))==3, "itp_residue_count_ne_3")'
    new = '    require(len(order)==len(seq) and len(set(order))==len(seq), "itp_residue_count_ne_sequence_length")'
    assert orig.count(old) == 1
    over = orig.replace(old, new)
    a, b = orig.split("\n"), over.split("\n")
    assert len(a) == len(b) and sum(x != y for x, y in zip(a, b)) == 1
    return "\n# penta3 override (pre-read note §8): residue-count guard = sequence length; every other line identical\n" + over + "\n"


AROMATIC_OVERRIDE = aromatic_override()

SEQS = ("SWWKS", "SWDFS", "SWFDS")                         # written order (PRODUCTION_CONFIG §1 :23)
AROM_RESIDUES = {"SWWKS": (2, 3), "SWDFS": (2, 4), "SWFDS": (2, 3)}      # PRODUCTION_CONFIG §9 :221-228; slot 0 = W2
BEADS = {"M2": {"SWWKS": 17, "SWDFS": 15, "SWFDS": 15}, "M3": {"SWWKS": 19, "SWDFS": 16, "SWFDS": 16}}      # :30 (M3 incl. virtual sites)
MASS_EXPECTED = {"M2": {"SWWKS": 1008.0, "SWDFS": 891.0, "SWFDS": 891.0}, "M3": {"SWWKS": 828.0, "SWDFS": 792.0, "SWFDS": 792.0}}   # :31
CHARGE = {"SWWKS": 1, "SWDFS": -1, "SWFDS": -1}            # :32 net charge per peptide
ION_KEYS = {"M2": ("NA+", "CL-"), "M3": ("NA", "CL")}      # [ molecules ] names in a receipt's packing.molecule_counts (bin/penta5x_tpr_check.py ION_NAMES)
WAVE1_REP = {"A": "r1", "B": "r4"}                         # first wave = one run per sequence (PRODUCTION_CONFIG §5 :151-158)
HALVES = {"A": ("r1", "r2", "r3"), "B": ("r4", "r5", "r6")}
ARMS = ("M2_PENTA5X_LOW_A", "M2_PENTA5X_LOW_B", "M3_PENTA5X_LOW_A", "M3_PENTA5X_LOW_B")
HOSTS = {"m2.1": "<node-host>", "bj2": "<node-host>",
         "bj1": "<node-host>", "m3": "<node-host>",
         "xb1n": "<node-host>", "xb3n": "<node-host>"}
#            run/DEPLOY_MANIFEST.md §3 :171-174 (m2.1, bj2, bj1, m3); xb1n / xb3n as the pentag4 payload (M2ENV_verify_20261004/RECORD.md :9-10)
ARM_NODE_DEFAULT = {"M2_PENTA5X_LOW_A": "m2.1", "M2_PENTA5X_LOW_B": "bj2", "M3_PENTA5X_LOW_A": "bj1", "M3_PENTA5X_LOW_B": "m3"}   # §5 :140-143 (tentative)
ARM_NODE, NODES = {}, {}


def set_arm_node(mapping):
    """The arm -> node table (render time): the four arms on four distinct nodes of the host table; NODES (node -> host, model) follows."""
    assert isinstance(mapping, dict) and set(mapping) == set(ARMS), f"arm table ne the four penta5x arms: {sorted(mapping)}"
    assert len(set(mapping.values())) == 4 and all(n in HOSTS for n in mapping.values()), f"arm table needs four distinct known nodes: {mapping}"
    ARM_NODE.clear(); ARM_NODE.update(mapping); NODES.clear()
    NODES.update({n: {"host": HOSTS[n], "model": a[:2]} for a, n in sorted(mapping.items())})


set_arm_node(ARM_NODE_DEFAULT)
RUN_ROOTS = {"M2": "<node>/second_paper_penta5x_m2_runs_low_v0_1", "M3": "<node>/second_paper_penta5x_m3_runs_low_v0_1"}
LAUNCH_ROOT = "<node>/second_paper_penta5x_launch_v0_1"      # driver L (bin/penta5x_node_drive.sh :15): <arm>.state, wave lists
WAVE_DIR = PKG / "run" / "waves"                                          # the lists placed in LAUNCH_ROOT (local copies)
WAVE_SHA = {("M2_PENTA5X_LOW_A", "wave1"): "d4e5049fb9dce6dbefde2dcfd8a65f926708db7c412fc32096fff8a371db18fc",
            ("M2_PENTA5X_LOW_A", "rest"): "f8083d919f4375180ae61e9b16a6b126eb20041aa65ac9a7be1226baa0bd97de",
            ("M2_PENTA5X_LOW_B", "wave1"): "470dbc9dca059a118e54181d875daa297f04c4da93a455009e7ce981c19180d3",
            ("M2_PENTA5X_LOW_B", "rest"): "87cb75c0eeab5029bf369d2931d7de88f8fccc20cfa23d339c5fd3545d412110",
            ("M3_PENTA5X_LOW_A", "wave1"): "80b9dfb98636176bc012271d88c3726b0798b7693ea8d9bcdfcbaa83630e82d5",
            ("M3_PENTA5X_LOW_A", "rest"): "9c5d7f8287345ebccd127e0bd2700f1c014e87ab8cb14623f53928ce4519ff8f",
            ("M3_PENTA5X_LOW_B", "wave1"): "65a0d90e2a6d39c7bd6770b66c43b848a4a82c569cbf806f50a2d3bed60086c1",
            ("M3_PENTA5X_LOW_B", "rest"): "09c8a9fd9fecbab236224a2dec504e3e8c0f5dd4ad1408923f1c16b31fec2093"}


def model_of(node): return NODES[node]["model"]


def expected_site_counts(seq, model):
    arom = [AA3[a] for a in seq if a in "FYW"]; assert len(arom) == 2, f"not double-aromatic: {seq}"
    return [len(SITES[model][r]) for r in arom]


def kernel_functions():
    src = KERNEL.read_text(); tree = ast.parse(src)
    return "\n\n".join(ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef))


def scanner_wrapper():
    src = M3_READER.read_text(); tree = ast.parse(src)
    return next(ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "scanner_namespace")


def bindings(node, exclude=None, only=None):
    """exclude: run -> quoted upstream status (runs without a PASS receipt are not bound; pre-read note §5); only: first-wave dry check."""
    exclude = exclude or {}; model = model_of(node)
    main = json.loads(MAIN_MANIFEST.read_text(encoding="utf-8")); side = json.loads(M2_SIDECAR.read_text(encoding="utf-8"))
    assert main["manifest_digest"] == DIGEST["M3"] and side["manifest_digest"] == DIGEST["M2"] and side["source_manifest_digest"] == DIGEST["M3"]
    assert main["n_runs"] == 36 and main["box_edge_nm"] == 20.0 and main["salt_molar"] == 0.15
    out = []
    for arm in sorted(a for a, n in ARM_NODE.items() if n == node):
        half = arm[-1]
        for seq in SEQS:
            for rep in HALVES[half]:
                mrow = [r for r in main["rows"] if r["arm"] == arm and r["sequence"] == seq and r["replicate"] == rep]
                assert len(mrow) == 1 and mrow[0]["pipeline"] == model and mrow[0]["n_molecules"] == N and mrow[0]["condition"] == "low", (arm, seq, rep)
                mrow = mrow[0]
                if model == "M2":
                    srow = [r for r in side["rows"] if r["arm"] == arm and r["sequence"] == seq and r["replicate"] == rep]
                    assert len(srow) == 1 and srow[0]["analysis_run_id"] == mrow["run_id"] and srow[0]["seeds"] == mrow["seeds"], (arm, seq, rep)
                    run_id = srow[0]["run_id"]; pdir = f"cg_{seq}_martini21_path_s{mrow['seeds']['insert_seed']}"; rel = f"{arm}/{pdir}"
                    assert run_id == f"runs_penta5x/cg_{seq}_martini21_path_{rep}"
                else:
                    run_id = mrow["run_id"]; pdir = f"{seq}_{rep}"; rel = pdir
                    assert run_id == f"future/pentapeptide/penta5x/{arm}/low/{seq}/{rep}"
                out.append({"run": f"{seq}_{rep}", "run_id": run_id, "analysis_run_id": mrow["run_id"], "sequence": seq, "replicate": rep, "arm": arm,
                            "half": half, "physical_dir": pdir, "dir": RUN_ROOTS[model] + "/" + rel, "seeds": dict(mrow["seeds"]),
                            "site_counts": expected_site_counts(seq, model)})
    assert out and len({b["dir"] for b in out}) == len(out) and len({b["run"] for b in out}) == len(out)
    assert set(exclude) <= {b["run"] for b in out}, f"exclusion names a run not on {node}: {set(exclude) - {b['run'] for b in out}}"
    out = [b for b in out if b["run"] not in exclude]
    if only is not None:
        assert set(only) <= {b["run"] for b in out}, f"--only names a run not bindable on {node}"
        out = [b for b in out if b["run"] in set(only)]
    assert out, f"nothing to bind on {node}"
    return out


def concentration_facts(b, model):
    """Per-run facts for the concentration and composition columns of the pre-read note §3, fixed before any data. Local only: the remote
    program reports the per-frame molecular c (N counted in the bound GRO, frame volume); the judge derives the rest from c, the production
    TPR check receipts and the receipt copies."""
    seq = b["sequence"]; na, cl = ION_KEYS[model]
    return {"n_nominal": N, "residues_per_peptide": len(seq), "aromatic_residues_per_peptide": 2, "beads_per_peptide": BEADS[model][seq],
            "factors_of_c": {"aromatic_residue": 2, "residue": len(seq), "bead": BEADS[model][seq]},
            "mass_g_per_mol_expected": MASS_EXPECTED[model][seq],
            "mass_source": "per-peptide TPR mass of the production TPR check (PRODUCTION_CONFIG §6 item 3 (i)); this value is the expectation only",
            "net_charge_per_peptide": CHARGE[seq], "box_edge_nominal_nm": 20.0, "salt": "genion -neutral -conc 0.15",
            "na_cl": {"receipt": b["dir"] + "/run_receipt.json", "field": "packing.molecule_counts", "keys": [na, cl],
                      "expected_na_minus_cl": -N * CHARGE[seq], "binding": "local copy whose sha256 equals the readout's source_identity.receipt.sha256"},
            "box_edge_equivalent": "L_c = (N*1000/(0.602214076*c))**(1/3) nm from the window-mean c"}


def launch_records(node, binds=None):
    """The node's launch records as the penta5x run part writes them (bin/penta5x_node_drive.sh :15; run/WAVES.md §3): its arm's two wave
    lists (sha-pinned) must list exactly the node's bound run directories; wave 1 = one run per sequence (A r1 / B r4)."""
    binds = bindings(node) if binds is None else binds
    arm = [a for a, n in ARM_NODE.items() if n == node]; assert len(arm) == 1, node; arm = arm[0]
    out = {"arm": arm, "launch_root": LAUNCH_ROOT, "state": f"{LAUNCH_ROOT}/{arm}.state", "pass_preps": f"{LAUNCH_ROOT}/{arm}.runs.txt", "waves": {}}
    seen = []
    for wave in ("wave1", "rest"):
        p = WAVE_DIR / f"{arm}.{wave}.txt"; assert sha(p) == WAVE_SHA[(arm, wave)], f"wave list drifted: {p}"
        lines = p.read_text(encoding="utf-8").splitlines(); seen += lines
        out["waves"][wave] = {"local": str(p), "node_path": f"{LAUNCH_ROOT}/{arm}.{wave}.txt", "sha256": WAVE_SHA[(arm, wave)],
                              "runs": [x["run"] for x in binds if x["dir"] in set(lines)]}
    assert len(seen) == len(set(seen)) and sorted(seen) == sorted(x["dir"] for x in binds), f"wave lists ne bindings on {node}"
    want = [f"{s}_{WAVE1_REP[arm[-1]]}" for s in SEQS]
    assert out["waves"]["wave1"]["runs"] == want, f"wave 1 ne one run per sequence on {node}"
    out["dry_check_only"] = ",".join(want)
    return out


def definitions():
    return {"kind": "second-paper exploratory A/partners/O/d readout of the penta5x pentapeptides: SWWKS (G4 third permutation) and SWDFS / SWFDS "
                    "(G6), Martini-2.1 and adapted-M3, E encoding, low concentration (N=600), batches A r1-r3 / B r4-r6; not formal science derivation",
            "contact": "cross-peptide aromatic side-chain site MIC distance <= 0.600 nm; dedup residue pair then peptide pair (same kernel as the low read)",
            "sites": "declaration 2026-09-10 §2 table: TRP M2 SC1-SC4, adapted-M3 SC1-SC5 (SC3 = zero-mass virtual site, kept in contact and "
                     "geometry); PHE SC1-SC3 in both; two aromatic residues per peptide: SWWKS W2,W3 (site counts M2 (4,4) / M3 (5,5)), SWDFS W2,F4 and "
                     "SWFDS W2,F3 (M2 (4,3) / M3 (5,3)); slot 0 = W2; order peptide -> residue -> site; checked per run against the receipt-bound ITP",
            "frames": "every grid frame enters the site readout whatever its D/F/P state; no frame skipped",
            "O": "per peptide |intersection|/|union| of the two aromatic residues' partner-peptide sets; empty union missing (never 0)",
            "coverage": "O_coverage_fraction (frame mean) and O_frames_with_coverage per window and block",
            "d": "MIC distance between the equal-weight site centres of the two aromatic residues, every peptide (G6: W centre to F centre, "
                 "different site counts); guards as the kernel; endpoint = mean",
            "windows": {"main_ps": [500, 299500], "late_ps": [300500, 599500], "stride_ps": 1000, "frames_per_window": 300, "block_frames": 50,
                        "blocks_per_window": 6, "qc_frame_ps": 600000},
            "aggregation": "equal frame weight; run endpoint = whole-window valid-frame mean; blocks never reweight it; batch = three runs equally weighted",
            "concentration": "per frame N_actual*1000/(0.602214076*V_frame) mM with N_actual counted in the receipt-bound GRO (= 600); window value = "
                             "frame mean c. Derived by the judge only (pre-read note §3): aromatic residues 2c, residues 5c, beads 17c/15c/15c (M2) or "
                             "19c/16c/16c (M3), mass c*M/1000 g/L with M from the production TPR check, NA / CL counts from the receipt's "
                             "packing.molecule_counts (local copy, sha256 = source_identity.receipt.sha256), expected NA - CL = -600 q",
            "independence": "independent runs are the replicate unit; frames, blocks and the two windows of one run are not",
            "reading": "description only; the three comparison families (G6 SWFDS - SWDFS; SWKWS - SWWKS and SKWWS - SWWKS against the frozen G4-round "
                       "runs) are formed by the judge with the rules of the pre-read note"}


def build(node, binds, extra, dry=False):
    model = model_of(node)
    consts = {"NODE": node, "HOST": NODES[node]["host"], "MODEL": model, "MODEL_LABEL": MODEL_LABEL[model], "N": N, "ITP_NAME": ITP_NAME[model],
              "SITE_TABLE": SITES[model], "AA3": AA3, "RECEIPT_SCHEMA": LOW["RECEIPT_SCHEMA"], "SEED_MANIFEST_DIGEST": DIGEST[model],
              "SCOPE": f"{node.upper()}_{model}_PENTA5X_LOW_{'_'.join(a for a, n in sorted(ARM_NODE.items()) if n == node)}", "BINDINGS": binds, **extra}
    if not dry:
        consts.update({"SCAN_SOURCE": SCANNER.read_text(), "SCANNER_SHA": sha(SCANNER), "KERNEL_SHA": sha(KERNEL),
                       "DEFINITIONS_DECLARATION_SHA": sha(DEFS_DECL), "CANDIDATE_SHA": "__FILLED_AT_EXECUTE__", "DEFINITIONS": definitions()})
    prefix = "import hashlib,json\n"
    if dry: prefix = f"# read-only dry check (no frame decoding, no site kernel); run: {' '.join(SSH)} Gromacs-{node} '{REMOTE_PY}' < this_file\n" + prefix
    for k, v in consts.items(): prefix += k + "=" + repr(v) + "\n"
    prefix += LOW["REMOTE_IMPORTS"]
    if dry: return prefix + LOW["REMOTE_REQUIRE"] + LOW["REMOTE_FUNCS"] + AROMATIC_OVERRIDE + LOW["REMOTE_DRY"]
    return prefix + kernel_functions() + "\n" + scanner_wrapper() + "\n" + LOW["REMOTE_FUNCS"] + AROMATIC_OVERRIDE + LOW["REMOTE_DECODE"] + LOW["REMOTE_MAIN"]


def write_once(path, text, mode=0o444):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, mode)
    with os.fdopen(fd, "w", encoding="utf-8") as fh: fh.write(text)


def render(note, outdir=OUTDIR, excluded=None, arm_node=None):
    """excluded: node -> {run: quoted upstream status}, built from the production records (runs without a PASS receipt); arm_node: the arm ->
    node table of the actual deployment (default PRODUCTION_CONFIG §5)."""
    check_pins(); excluded = excluded or {}
    set_arm_node(dict(arm_node) if arm_node is not None else dict(ARM_NODE_DEFAULT))
    note = Path(note).resolve(); assert note == NOTE.resolve() and sha(note) == NOTE_SHA, "render needs the final pre-read note (pinned sha)"
    assert set(excluded) <= set(NODES), f"exclusion names a node not in the arm table: {set(excluded) - set(NODES)}"
    assert all(isinstance(v, str) and v for d in excluded.values() for v in d.values()), "every exclusion needs a quoted status"
    binds = {n: bindings(n, excluded.get(n)) for n in NODES}; counts = {n: len(b) for n, b in binds.items()}
    assert counts == {n: 9 - len(excluded.get(n, {})) for n in NODES}, counts
    prog = {n: build(n, b, {"DECLARATION_SHA": sha(note)}) for n, b in binds.items()}
    for t in prog.values(): compile(t, "<remote_program>", "exec"); assert t.count(PLACEHOLDER) == 1
    outdir.mkdir(parents=False, exist_ok=False)
    for n, t in prog.items(): write_once(outdir / f"remote_program_{n}.py", t)
    src = lambda p: {"path": str(p), "sha256": sha(p)}
    cand = {"schema": "second-paper-penta5x-readout-candidate-v0.1", "status": "RENDERED_NO_EXECUTION",
            "rendered_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "payload": src(Path(__file__).resolve()),
            "declaration": src(note), "definitions_declaration": src(DEFS_DECL), "sibling_payload": src(LOW_PAYLOAD), "transport_source": src(WFD_PAYLOAD),
            "kernel": src(KERNEL), "scanner": src(SCANNER), "scanner_wrapper": src(M3_READER),
            "seed_manifests": {"main": {**src(MAIN_MANIFEST), "manifest_digest": DIGEST["M3"]}, "m2_sidecar": {**src(M2_SIDECAR), "manifest_digest": DIGEST["M2"]}},
            "arm_node": dict(ARM_NODE), "arm_node_is_default": dict(ARM_NODE) == ARM_NODE_DEFAULT,
            "programs": {n: {"path": str(outdir / f"remote_program_{n}.py"), "sha256": hashlib.sha256(t.encode()).hexdigest(), "alias": f"Gromacs-{n}",
                             "host": NODES[n]["host"], "model": model_of(n), "arm": [a for a, x in ARM_NODE.items() if x == n][0], "python": REMOTE_PY,
                             "n_runs": counts[n]} for n, t in prog.items()},
            "runs": {n: [{**{k: x[k] for k in ("run", "run_id", "analysis_run_id", "sequence", "replicate", "arm", "half", "physical_dir", "dir", "site_counts")},
                          "concentration_facts": concentration_facts(x, model_of(n))} for x in b] for n, b in binds.items()},
            "launch_records": {n: launch_records(n) for n in NODES},
            "excluded_not_bound": excluded,
            "limits": {"planned_runs": 36, "max_executions_per_node": 1, "MD": False, "remote_writes": False, "automatic_retry": False,
                       "reexecution": False, "hostname_bound": True, "pre_claim_probe": True,
                       "node_precondition": "all 9 penta5x runs of the node's arm finished (run_receipt.json in every bound directory; "
                                            "<launch root>/<arm>.state DONE after the rest wave); read-only dry check first",
                       "priority": "nice -n 19 (+ ionice -c3 -t when present)"},
            "definitions": definitions()}
    cpath = outdir / "candidate.json"; write_once(cpath, json.dumps(cand, ensure_ascii=False, indent=1, sort_keys=True))
    print(json.dumps({"candidate": str(cpath), "candidate_sha256": sha(cpath), "arm_node": dict(ARM_NODE), "runs": counts}, ensure_ascii=False))


# transport: the WFD sibling's functions taken by ast (bound to this module's globals: SSH, MUX, REMOTE_PY, PLACEHOLDER, PROBE, OUTDIR, ...)
_TRANSPORT = _functions(WFD_PAYLOAD, ("_transport_opts", "_mux_check", "_mux_close", "_mux_open", "probe", "_stream_line", "_corrupt_record",
                                      "_stderr_facts", "_end_child", "_console", "execute"))
for _name, _src in _TRANSPORT.items(): exec(compile(_src, f"<{WFD_PAYLOAD.name}:{_name}>", "exec"), globals())


# ---------------------------------------------------------------- self-test (local, synthetic)
def _remote_ns(model):
    consts = {"MODEL": model, "N": N, "ITP_NAME": ITP_NAME[model], "SITE_TABLE": SITES[model], "AA3": AA3, "RECEIPT_SCHEMA": LOW["RECEIPT_SCHEMA"],
              "SEED_MANIFEST_DIGEST": DIGEST[model]}
    # local namespace as in the WFD sibling's self-test: the remote helper text without the MDAnalysis import (not needed to bind or select)
    src = ("import hashlib,json\n" + "".join(f"{k}={v!r}\n" for k, v in consts.items())
           + "import os, sys, datetime, time, struct, socket\nfrom pathlib import Path\nimport numpy as np\nfrom scipy.spatial import cKDTree\n"
           + LOW["REMOTE_REQUIRE"] + LOW["REMOTE_FUNCS"])
    ns = {"__name__": "_penta5x_selftest"}; exec(compile(src, "<remote_funcs>", "exec"), ns)
    orig = ns["aromatic_selection"]; exec(compile(AROMATIC_OVERRIDE, "<override>", "exec"), ns)
    return ns, orig


_STUB_SSH = r"""
import json, os, subprocess, sys
alias = sys.argv[1]; cmd = sys.argv[2] if len(sys.argv) > 2 else ""; data = sys.stdin.read(); kind = "probe" if 'out={"hostname"' in data else "main"
mode = alias.split("-", 1)[1]
if kind == "probe":
    if mode == "probefail": sys.exit(255)
    # run the REAL probe text through the REAL low-priority command (python path swapped for the local one; stub MDAnalysis on PYTHONPATH)
    real = cmd.replace(os.environ["P3_REMOTE_PYBIN"], sys.executable)
    r = subprocess.run(["bash", "-c", real], input=data, capture_output=True, text=True)
    rec = json.loads(r.stdout.strip().splitlines()[0]); rec["hostname"] = "stub-host"     # host is the only field the stub rewrites
    print(json.dumps(rec)); sys.exit(0)
print(json.dumps({"event": "READOUT_START", "candidate_filled": "__FILLED_AT_EXECUTE__" not in data}), flush=True)
print(json.dumps({"event": "RUN_START", "run": "X_r1"}), flush=True); print(json.dumps({"event": "RUN_READOUT_COMPLETE", "result": {}}), flush=True)
print(json.dumps({"event": "ALL_COMPLETE", "n_runs": 1}), flush=True)
"""


def self_test(tmp_root):
    import tempfile, io, contextlib, importlib.util
    checks = []

    def ok(name, cond):
        assert cond, name; checks.append(name)

    def raises(fn, msg):
        try: fn()
        except Exception as exc: return str(exc).startswith(msg)
        return False
    check_pins(); ok("pins", all(sha(p) == h for p, h in CFG_SHA.items()) and sha(G4_PAYLOAD) == G4_PAYLOAD_SHA)
    ok("remote_text_from_low_payload_by_ast", LOW["REMOTE_MAIN"].startswith(_constants(LOW_PAYLOAD, ("REMOTE_RUNTIME",))["REMOTE_RUNTIME"])
       and "def check_receipt(rc, b):" in LOW["REMOTE_FUNCS"] and "def decode_and_compute(" in LOW["REMOTE_DECODE"])
    ok("override_one_line", AROMATIC_OVERRIDE.count("itp_residue_count_ne_sequence_length") == 1 and "itp_residue_count_ne_3" not in AROMATIC_OVERRIDE)
    expect = {("SWWKS", "M2"): [3, 4, 5, 6, 8, 9, 10, 11], ("SWDFS", "M2"): [3, 4, 5, 6, 10, 11, 12], ("SWFDS", "M2"): [3, 4, 5, 6, 8, 9, 10],
              ("SWWKS", "M3"): [3, 4, 5, 6, 7, 9, 10, 11, 12, 13], ("SWDFS", "M3"): [3, 4, 5, 6, 7, 11, 12, 13], ("SWFDS", "M3"): [3, 4, 5, 6, 7, 9, 10, 11]}
    wmass = {"M2": [None] * 4, "M3": [36.0, 36.0, 0.0, 36.0, 36.0]}      # ITP mass column per TRP; M3 SC3 = the zero-mass virtual site (kept)
    ns_of = {}
    for model, sub, name in (("M2", "m2_E", "PEP_A.itp"), ("M3", "m3_E", "PEP_0.itp")):
        ns, orig = _remote_ns(model); ns_of[model] = ns
        for seq in SEQS:
            p = TOPO / seq / sub / name; assert sha(p) == E_ITP_SHA[(seq, model)], (seq, model)
            tpl = ns["parse_itp_atoms"](p.read_text(encoding="utf-8"))
            local, counts, residues = ns["aromatic_selection"](seq, tpl)
            assert (local == expect[(seq, model)] and counts == expected_site_counts(seq, model) and len(tpl) == BEADS[model][seq]
                    and [r["residue_index"] for r in residues] == list(AROM_RESIDUES[seq])
                    and [r["residue_name"] for r in residues] == (["TRP", "TRP"] if seq == "SWWKS" else ["TRP", "PHE"])
                    and [r["itp_mass"] for r in residues] == [wmass[model], wmass[model] if seq == "SWWKS" else [None] * 3]), (seq, model, local)
            assert raises(lambda: orig(seq, tpl), "itp_residue_count_ne_3")
            assert raises(lambda: ns["aromatic_selection"]("SKFS", tpl), "itp_residue_count_ne_sequence_length")
    ok("real_E_itps_W_and_F_site_mapping_both_models_and_original_guard_rejects",
       {(s, m): expected_site_counts(s, m) for s in SEQS for m in ("M2", "M3")} == {("SWWKS", "M2"): [4, 4], ("SWDFS", "M2"): [4, 3], ("SWFDS", "M2"): [4, 3],
                                                                                 ("SWWKS", "M3"): [5, 5], ("SWDFS", "M3"): [5, 3], ("SWFDS", "M3"): [5, 3]})
    strip = lambda t: [ln.split(";", 1)[0].rstrip() for ln in t.split("\n")]

    def m2_run_itp(seq):     # the in-run PEP_A.itp predicted by PRODUCTION_CONFIG §4: T5 text, comment line 3 '-f ../aa_<SEQ>.pdb' -> '-f aa_<SEQ>.pdb'
        lines = (TOPO / seq / "m2_E" / "PEP_A.itp").read_text(encoding="utf-8").split("\n")
        assert lines[2].startswith(";") and lines[2].count(f"-f ../aa_{seq}.pdb") == 1, seq
        lines[2] = lines[2].replace(f"-f ../aa_{seq}.pdb", f"-f aa_{seq}.pdb"); return "\n".join(lines)
    for seq in SEQS:
        ref, run_itp = (TOPO / seq / "m2_E" / "PEP_A.itp").read_text(encoding="utf-8"), m2_run_itp(seq)
        assert (hashlib.sha256(run_itp.encode()).hexdigest() == M2_RUN_ITP_SHA[seq] and run_itp != ref and strip(run_itp) == strip(ref)
                and ns_of["M2"]["aromatic_selection"](seq, ns_of["M2"]["parse_itp_atoms"](run_itp))[0] == expect[(seq, "M2")]), seq
    ok("m2_inrun_itp_predicted_sha_comment_stripped_eq_T5_same_sites", True)
    b = {n: bindings(n) for n in NODES}
    ok("bindings_36_default_arm_table", set(NODES) == {"m2.1", "bj2", "bj1", "m3"} and {n: len(v) for n, v in b.items()} == {"m2.1": 9, "bj2": 9, "bj1": 9, "m3": 9}
       and b["m2.1"][0]["run_id"].startswith("runs_penta5x/cg_") and b["bj1"][0]["run_id"].startswith("future/pentapeptide/penta5x/M3_PENTA5X_LOW_A/")
       and all(x["dir"].startswith(RUN_ROOTS["M2"] + "/M2_PENTA5X_LOW_A/cg_") for x in b["m2.1"])
       and all(x["dir"].startswith(RUN_ROOTS["M2"] + "/M2_PENTA5X_LOW_B/cg_") for x in b["bj2"])
       and all(x["dir"] == RUN_ROOTS["M3"] + "/" + x["run"] for x in b["bj1"] + b["m3"])
       and {x["half"] for x in b["m2.1"] + b["bj1"]} == {"A"} and {x["half"] for x in b["bj2"] + b["m3"]} == {"B"}
       and {x["sequence"]: x["site_counts"] for x in b["m3"]} == {"SWWKS": [5, 5], "SWDFS": [5, 3], "SWFDS": [5, 3]})
    alt = {"M2_PENTA5X_LOW_A": "m2.1", "M2_PENTA5X_LOW_B": "bj2", "M3_PENTA5X_LOW_A": "xb1n", "M3_PENTA5X_LOW_B": "xb3n"}
    try:
        set_arm_node(alt); balt = {n: bindings(n) for n in NODES}
        alt_ok = (set(NODES) == {"m2.1", "bj2", "xb1n", "xb3n"} and model_of("xb3n") == "M3" and NODES["xb1n"]["host"] == HOSTS["xb1n"]
                  and [x["dir"] for x in balt["xb1n"]] == [x["dir"] for x in b["bj1"]] and [x["dir"] for x in balt["xb3n"]] == [x["dir"] for x in b["m3"]])
        bad_maps = (raises(lambda: set_arm_node({k: v for k, v in alt.items() if k != "M3_PENTA5X_LOW_B"}), "arm table ne the four penta5x arms")
                    and raises(lambda: set_arm_node({**alt, "M3_PENTA5X_LOW_B": "xb1n"}), "arm table needs four distinct known nodes")
                    and raises(lambda: set_arm_node({**alt, "M3_PENTA5X_LOW_B": "xb2"}), "arm table needs four distinct known nodes"))
    finally:
        set_arm_node(ARM_NODE_DEFAULT)
    ok("arm_node_table_set_at_render_same_bindings_bad_tables_refused", alt_ok and bad_maps and set(NODES) == {"m2.1", "bj2", "bj1", "m3"})
    # receipt check accepts a synthetic receipt built from a binding (both models) and refuses mutations
    for node in NODES:
        ns, _ = _remote_ns(model_of(node)); bb = b[node][0]
        rc = {"schema": LOW["RECEIPT_SCHEMA"], "status": "B3_RUN_TECHNICAL_PASS", "arm": bb["arm"], "pipeline": model_of(node), "sequence": bb["sequence"],
              "replicate": bb["replicate"], "run_id": bb["run_id"], "physical_dir": bb["physical_dir"], "seeds": dict(bb["seeds"]),
              "program": {"seed_manifest_digest": DIGEST[model_of(node)]}, "packing": {"n_molecules_actual": 600, "peptide_itp_sha256": "a" * 64},
              "trajectory": {"frames": 30001, "dt_ps": 20.0, "last_ps": 600000.0, "md_tpr_sha256": "b" * 64, "md_gro_sha256": "c" * 64,
                             "md_xtc": {"path": bb["dir"] + "/md.xtc", "size": 10, "sha256": "d" * 64}}}
        rc["receipt_digest"] = ns["receipt_digest"]({k: v for k, v in rc.items() if k != "receipt_digest"})
        assert ns["check_receipt"](rc, bb)["path"] == bb["dir"] + "/md.xtc"
        r2 = dict(rc, run_id="x"); assert raises(lambda: ns["check_receipt"](r2, bb), "receipt_digest_ne")
        r3 = json.loads(json.dumps(rc)); r3["program"]["seed_manifest_digest"] = DIGEST["M3" if model_of(node) == "M2" else "M2"]
        r3["receipt_digest"] = ns["receipt_digest"]({k: v for k, v in r3.items() if k != "receipt_digest"})
        assert raises(lambda: ns["check_receipt"](r3, bb), "receipt_seeds_ne")
    ok("receipt_check_per_model_digest_four_nodes", True)
    th = Path(tempfile.mkdtemp(prefix="penta5x_payload_selftest_h_", dir=tmp_root))

    def synth_run(node, bb, itp_text, n_copies=N):
        # synthetic run directory: real ITP, GRO with n_copies peptides (ITP labels) + W + ions, XTC frame-0 header, receipt bound by sha
        model = model_of(node); tpl = ns_of[model]["parse_itp_atoms"](itp_text); na, cl = ION_KEYS[model]
        run = th / "bind" / node / bb["physical_dir"]; run.mkdir(parents=True, exist_ok=True)
        rows = [f"{(m + 1) % 100000:5d}{t['residue_name']:<5s}{t['bead_name']:>5s}{(m * len(tpl) + i + 1) % 100000:5d}{0.03 * m:8.3f}{0.1 * i:8.3f}{0.3:8.3f}"
                for m in range(n_copies) for i, t in enumerate(tpl)]
        rows += [f"{99999:5d}{nm:<5s}{nm:>5s}{1:5d}{1.0:8.3f}{1.0:8.3f}{1.0:8.3f}" for nm in ["W"] * 5 + [na] * 2 + [cl] * 3]
        gro = "\n".join(["synthetic penta5x", f"{len(rows):5d}"] + rows + ["  20.00000  20.00000  20.00000", ""]).encode("ascii")
        xtc = struct.pack(">iiif9fi", 1995, len(rows), 0, 0.0, 20.0, 0, 0, 0, 20.0, 0, 0, 0, 20.0, len(rows)) + b"x" * 200
        files = {ITP_NAME[model]: itp_text.encode("utf-8"), "md.tpr": b"tpr-bytes", "md.gro": gro, "md.xtc": xtc}
        for k, v in files.items(): (run / k).write_bytes(v)
        h = {k: hashlib.sha256(v).hexdigest() for k, v in files.items()}
        rc = {"schema": LOW["RECEIPT_SCHEMA"], "status": "B3_RUN_TECHNICAL_PASS", "arm": bb["arm"], "pipeline": model, "sequence": bb["sequence"],
              "replicate": bb["replicate"], "run_id": bb["run_id"], "physical_dir": bb["physical_dir"], "seeds": dict(bb["seeds"]),
              "program": {"seed_manifest_digest": DIGEST[model]},
              "packing": {"n_molecules_actual": N, "peptide_itp_sha256": h[ITP_NAME[model]], "molecule_counts": {ITP_NAME[model][:-4]: N, "W": 5, na: 2, cl: 3}},
              "trajectory": {"frames": 30001, "dt_ps": 20.0, "last_ps": 600000.0, "md_tpr_sha256": h["md.tpr"], "md_gro_sha256": h["md.gro"],
                             "md_xtc": {"path": str(run / "md.xtc"), "size": len(xtc), "sha256": h["md.xtc"]}}}
        rc["receipt_digest"] = ns_of[model]["receipt_digest"](rc)
        q = run / "run_receipt.json"
        if q.exists(): q.unlink()
        q.write_text(json.dumps(rc), encoding="utf-8")
        return dict(bb, dir=str(run)), len(rows)
    for node in NODES:
        model = model_of(node)
        for bb in [x for x in b[node] if x["replicate"] in ("r1", "r4")]:
            seq = bb["sequence"]; nb = BEADS[model][seq]; ex = expect[(seq, model)]
            itp_text = m2_run_itp(seq) if model == "M2" else (TOPO / seq / "m3_E" / "PEP_0.itp").read_text(encoding="utf-8")
            b2, natoms = synth_run(node, bb, itp_text)
            ident, info, select, _ = ns_of[model]["bind_run"](b2)
            assert (info["beads_per_peptide"] == nb and info["n_solute"] == N * nb and info["n_molecules_actual_gro"] == N and info["natoms"] == natoms
                    and info["site_counts"] == expected_site_counts(seq, model) and select.size == N * len(ex) and [int(v) for v in select[:len(ex)]] == ex
                    and int(select[len(ex)]) == nb + ex[0] and int(select[-1]) == nb * (N - 1) + ex[-1]
                    and [r["residue_index"] for r in info["aromatic_residues"]] == list(AROM_RESIDUES[seq])
                    and ident["itp"]["sha256"] == (M2_RUN_ITP_SHA[seq] if model == "M2" else E_ITP_SHA[(seq, "M3")])), (node, bb["run"])
    bb = b["bj1"][0]; b2, _ = synth_run("bj1", bb, (TOPO / bb["sequence"] / "m3_E" / "PEP_0.itp").read_text(encoding="utf-8"), n_copies=N + 1)
    nb = BEADS["M3"][bb["sequence"]]
    ok("bind_run_real_itps_four_nodes_one_run_per_sequence_and_601_copies_rejected",
       raises(lambda: ns_of["M3"]["bind_run"](b2), f"gro_peptide_atoms_ne_N_copies:{(N + 1) * nb}:{N * nb}"))
    # node programs: compile, override after the original, and the remote tail is pentag4's byte for byte
    spec = importlib.util.spec_from_file_location("_pentag4_final_payload_for_penta5x_selftest", G4_PAYLOAD)
    g4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g4)
    tail = lambda t: t[t.index(LOW["REMOTE_IMPORTS"]):]
    g4_full = g4.build("xb1n", g4.bindings("xb1n"), {"DECLARATION_SHA": "0" * 64}); g4_dry = g4.build("m2.1", g4.bindings("m2.1"), {}, dry=True)
    for node in NODES:
        full = build(node, b[node], {"DECLARATION_SHA": "0" * 64}); dry = build(node, b[node], {}, dry=True)
        compile(full, "<full>", "exec"); compile(dry, "<dry>", "exec")
        assert full.count(PLACEHOLDER) == 1 and full.index("penta3 override") > full.index("def aromatic_selection") and f"SEED_MANIFEST_DIGEST={DIGEST[model_of(node)]!r}" in full
        assert all(s not in dry for s in ("compute_sites_frame", "decode_and_compute(", "_scan_stream"))
        assert full.count(LOW["REMOTE_IMPORTS"]) == 1 and tail(full) == tail(g4_full) and tail(dry) == tail(g4_dry), node
        assert f"SCOPE={(node.upper() + '_' + model_of(node) + '_PENTA5X_LOW_' + [a for a, n in ARM_NODE.items() if n == node][0])!r}" in full
    ok("programs_compile_and_remote_tail_byte_identical_to_pentag4_final", True)
    # exclusions (runs without a PASS receipt are not bound), the first-wave dry check and the launch records
    ex = bindings("bj1", {"SWDFS_r2": "B3_RUN_TECHNICAL_FAIL"}); one = bindings("m2.1", None, ["SWFDS_r1", "SWWKS_r1", "SWDFS_r1"])
    ok("exclusion_and_only", len(ex) == 8 and "SWDFS_r2" not in {x["run"] for x in ex} and [x["run"] for x in one] == ["SWWKS_r1", "SWDFS_r1", "SWFDS_r1"]
       and raises(lambda: bindings("bj2", {"SWWKS_r1": "x"}), "exclusion names a run not on bj2"))
    lr = {n: launch_records(n) for n in NODES}
    ok("launch_records_eq_wave_lists_and_bindings", all(
        lr[n]["arm"] == a and lr[n]["waves"]["wave1"]["runs"] == [f"{s}_{WAVE1_REP[a[-1]]}" for s in SEQS]
        and sorted(lr[n]["waves"]["wave1"]["runs"] + lr[n]["waves"]["rest"]["runs"]) == sorted(x["run"] for x in b[n])
        and [x["run"] for x in bindings(n, None, lr[n]["dry_check_only"].split(","))] == lr[n]["waves"]["wave1"]["runs"]
        and lr[n]["state"] == f"{LAUNCH_ROOT}/{a}.state" for a, n in ARM_NODE.items())
       and raises(lambda: launch_records("bj2", b["bj2"][1:]), "wave lists ne bindings on bj2"))
    cfg, dep, drv = (p.read_text(encoding="utf-8").split("\n") for p in (CFG, DEPLOY, DRIVER))
    ok("constants_eq_production_config_deploy_manifest_driver",
       f"M2:SWWKS {BEADS['M2']['SWWKS']},SWDFS/SWFDS {BEADS['M2']['SWDFS']};M3:SWWKS {BEADS['M3']['SWWKS']}" in cfg[29] and f"SWDFS/SWFDS {BEADS['M3']['SWFDS']}(including 1)" in cfg[29]
       and "M2:%d / %d / %d;M3:%d / %d / %d(SWWKS / SWDFS / SWFDS)" % tuple(MASS_EXPECTED[m][s] for m in ("M2", "M3") for s in SEQS) in cfg[30]
       and "SWWKS +1;SWDFS −1;SWFDS −1" in cfg[31] and all(cfg[139 + i].startswith(f"| `{a}` | {ARM_NODE_DEFAULT[a]}(`Gromacs-{ARM_NODE_DEFAULT[a]}`) |") for i, a in enumerate(ARMS))
       and all(dep[170 + i].startswith(f"| `{a}` | {ARM_NODE_DEFAULT[a]}(`Gromacs-{ARM_NODE_DEFAULT[a]}`) | `{HOSTS[ARM_NODE_DEFAULT[a]]}` |") for i, a in enumerate(ARMS))
       and drv[14] == "L=" + LAUNCH_ROOT and drv[18] == 'if [ "$PL" = M2 ]; then RR=' + RUN_ROOTS["M2"].replace("_low_", "_${COND}_")
       and drv[19] == "else RR=" + RUN_ROOTS["M3"].replace("_low_", "_${COND}_") + "; fi")
    # render: refused under the placeholder NOTE_SHA; renders under a stand-in note with the default and with a deployment arm table
    nt = th / "note_standin.md"; nt.write_text("stand-in pre-read note for the render self-test only\n", encoding="utf-8")
    saved = (NOTE, NOTE_SHA)
    try:
        globals()["NOTE"] = nt
        refused = raises(lambda: render(nt, outdir=th / "render_refused"), "render needs the final pre-read note")
        globals()["NOTE_SHA"] = sha(nt)
        with contextlib.redirect_stdout(io.StringIO()):
            render(nt, outdir=th / "render"); render(nt, outdir=th / "render_alt", arm_node=alt, excluded={"xb3n": {"SWFDS_r6": "B3_RUN_TECHNICAL_FAIL"}})
    finally:
        globals()["NOTE"], globals()["NOTE_SHA"] = saved; set_arm_node(ARM_NODE_DEFAULT)
    cand = json.loads((th / "render" / "candidate.json").read_text(encoding="utf-8")); runs = [x for n in cand["runs"] for x in cand["runs"][n]]
    calt = json.loads((th / "render_alt" / "candidate.json").read_text(encoding="utf-8"))
    progs = True
    for n in cand["programs"]:
        t = Path(cand["programs"][n]["path"]).read_text(encoding="utf-8"); compile(t, "<rendered>", "exec")
        progs = progs and (t.count(PLACEHOLDER) == 1 and t.count(f"DECLARATION_SHA={sha(nt)!r}") == 1 and cand["programs"][n]["n_runs"] == 9
                           and hashlib.sha256(t.encode()).hexdigest() == cand["programs"][n]["sha256"] and cand["programs"][n]["host"] == HOSTS[n])
    ok("render_refuses_placeholder_then_renders_default_and_deployment_arm_tables", refused and not (th / "render_refused").exists() and progs
       and cand["schema"] == "second-paper-penta5x-readout-candidate-v0.1" and cand["declaration"]["sha256"] == sha(nt) and len(runs) == 36
       and cand["arm_node"] == ARM_NODE_DEFAULT and cand["arm_node_is_default"] is True
       and all(x["concentration_facts"]["factors_of_c"] == {"aromatic_residue": 2, "residue": 5, "bead": BEADS[x["arm"][:2]][x["sequence"]]}
               and x["concentration_facts"]["na_cl"]["receipt"] == x["dir"] + "/run_receipt.json"
               and x["concentration_facts"]["na_cl"]["expected_na_minus_cl"] == -600 * CHARGE[x["sequence"]]
               and x["concentration_facts"]["mass_g_per_mol_expected"] == MASS_EXPECTED[x["arm"][:2]][x["sequence"]] for x in runs)
       and {n: cand["launch_records"][n]["dry_check_only"] for n in cand["programs"]} == {n: lr[n]["dry_check_only"] for n in lr}
       and calt["arm_node"] == alt and calt["arm_node_is_default"] is False and set(calt["programs"]) == set(alt.values())
       and calt["programs"]["xb3n"]["n_runs"] == 8 and calt["programs"]["xb1n"]["host"] == HOSTS["xb1n"] and calt["programs"]["xb3n"]["arm"] == "M3_PENTA5X_LOW_B"
       and calt["excluded_not_bound"] == {"xb3n": {"SWFDS_r6": "B3_RUN_TECHNICAL_FAIL"}})
    ok("probe_text_reports_niceness", '"niceness":os.nice(0)' in PROBE)
    # transport wiring: stub ssh that runs the REAL probe text through the REAL low-priority command (no network)
    td = Path(tempfile.mkdtemp(prefix="penta5x_payload_selftest_", dir=tmp_root)); stub = td / "stub_ssh.py"; stub.write_text(_STUB_SSH)
    fake = td / "fakemods" / "MDAnalysis" / "lib" / "formats"; fake.mkdir(parents=True)
    (td / "fakemods" / "MDAnalysis" / "__init__.py").write_text("__version__ = 'stub'\n")
    (td / "fakemods" / "MDAnalysis" / "lib" / "__init__.py").write_text(""); (fake / "__init__.py").write_text("")
    (fake / "libmdaxdr.py").write_text("class XTCFile:\n    pass\n")
    os.environ["PYTHONPATH"] = str(td / "fakemods"); os.environ["P3_REMOTE_PYBIN"] = _py.split()[-3]
    saved = (globals()["SSH"], globals()["MUX"]); globals()["SSH"] = [sys.executable, "-B", str(stub)]; globals()["MUX"] = False
    try:
        for mode, want in (("probefail", "exit_no_claim"), ("ok", "complete")):
            d = td / mode; d.mkdir(); prog = d / "remote_program_m3.py"; text = "# stub\n" + PLACEHOLDER + "\n"; prog.write_text(text)
            (d / "candidate.json").write_text(json.dumps({"programs": {"m3": {"path": str(prog), "sha256": hashlib.sha256(text.encode()).hexdigest(),
                                                                               "alias": f"stub-{mode}", "host": "stub-host", "n_runs": 1}}}))
            buf = io.StringIO()
            try:
                with contextlib.redirect_stdout(buf): execute("m3", sha(d / "candidate.json"), outdir=d)
                got = "complete"
            except SystemExit as exc: got = "exit_no_claim" if not os.path.lexists(d / "executed_m3.claim") else f"exit_{exc.code}"
            assert got == want, (mode, got)
    finally:
        globals()["SSH"], globals()["MUX"] = saved
    ok("transport_probe_fail_no_claim_and_complete", True)
    print(json.dumps({"self_test": "PASS", "n_checks": len(checks), "checks": checks}, ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--render", action="store_true"); ap.add_argument("--note")
    ap.add_argument("--execute", choices=tuple(HOSTS)); ap.add_argument("--adopted-sha"); ap.add_argument("--dry-check", choices=tuple(HOSTS))
    ap.add_argument("--self-test", action="store_true"); ap.add_argument("--tmp")
    ap.add_argument("--exclude", help="JSON file: node -> {run: quoted upstream status} for runs without a PASS receipt")
    ap.add_argument("--arm-node", help="JSON file: arm -> node of the actual deployment (default PRODUCTION_CONFIG §5)")
    ap.add_argument("--only", help="comma-separated run names for a first-wave dry check")
    a = ap.parse_args()
    arm_node = json.loads(Path(a.arm_node).read_text(encoding="utf-8")) if a.arm_node else None
    if a.self_test:
        import tempfile; self_test(a.tmp or tempfile.gettempdir())
    elif a.dry_check:
        if arm_node is not None: set_arm_node(arm_node)
        assert a.dry_check in NODES, f"{a.dry_check} carries no arm in the arm table {dict(ARM_NODE)}"
        ex = json.loads(Path(a.exclude).read_text(encoding="utf-8")).get(a.dry_check) if a.exclude else None
        sys.stdout.write(build(a.dry_check, bindings(a.dry_check, ex, a.only.split(",") if a.only else None), {}, dry=True))
    elif a.render:
        assert a.note, "--note required"
        render(a.note, excluded=json.loads(Path(a.exclude).read_text(encoding="utf-8")) if a.exclude else None, arm_node=arm_node)
    elif a.execute:
        assert a.adopted_sha, "explicit adopted candidate sha required"; execute(a.execute, a.adopted_sha)
    else: ap.print_help()
