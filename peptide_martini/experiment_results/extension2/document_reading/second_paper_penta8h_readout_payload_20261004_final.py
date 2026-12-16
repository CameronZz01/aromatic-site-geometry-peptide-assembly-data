"""Thin read-only payload: second paper, penta8h = the eight pentapeptides at the high condition package (N = 1200), 0-600 ns (2026-10-04).

Defined by the penta8h pre-read note paper2_eight_pentapeptides_high_concentration_preread_note_2026-10-04.md (bound by sha at render; the executor writes it from the draft
paper2_eight_pentapeptides_high_concentration_preread_note_draft_2026-10-04.md before any penta8h data) and the production configuration
paper2_derived/PENTA8H_source_20261004/PRODUCTION_CONFIG.md (25f550d1...), under the user's own words of 2026-10-04 (paper1_batch_derived/rulings/
AUTHOR_INPUT_20261004f_expand_parallel_8penta_highlow.md, 266f0a8b...: :33 'eight pentapeptides, high concentration | 96 | prepare now, start after wiring acceptance'; :52 condition package).
This file is not a GO. Derived from the penta5x payload second_paper_penta5x_readout_payload_20261004.py (3dc3ff33..., not modified; itself
derived from the G4 payload 4056481f...) by the explicit replacement table of derive_penta8h_readout.py (record derive_penta8h_readout.record.json).
The REMOTE program text after the constants block is pentag4's and penta5x's byte for byte (the self-test builds both programs and compares):
the low-concentration payload's remote text (second_paper_lowconc_sites_readout_payload_20260928.py, 194234b6..., by ast), the frozen site
kernel, scanner and scanner_namespace wrapper, and penta3's one remote override (aromatic_selection residue-count guard = sequence length).
Only the constants of a program change: N = 1200 (the low payload's N = 600 is not used), sequences and sites, seed-ledger digest, bindings,
node / host, scope, definitions text. Local changes: one program per ARM (twelve), because the tentative layout puts an M2 and an M3 arm on one
node (xb1n, xb3n) and a program is model-specific (as the WWK payload, 10-04): files remote_program_<ARM>.py, and the transport's program key is
the arm (executed_<ARM>.claim, readout_<ARM>.jsonl, stderr_<ARM>.log; one execution per arm; arms on one node read one at a time).
The transport is the WFD sibling's (0a4a6d8c..., by ast: control master, pre-claim probe with niceness >= 19, one claim, one ssh -T run, O_EXCL
streams, exit codes 0/1/3/4, no re-execution path); the remote command runs under nice -n 19 (and ionice -c3 -t when present), single thread.
Scope: SKFFS / SFKFS / SFFKS (G1), SKWWS / SWKWS / SWWKS (G4), SWDFS / SWFDS (G6) x M2 / M3 x A (r1-r3) / B (r4-r6) = 96 runs in twelve arms
M{2,3}_PENTA8H_{G1,G4,G6}_HIGH_{A,B} (9 / 9 / 6 runs), each arm with its own runs root <node>/second_paper_penta8h_m{2,3}_runs_high_<G>_<A|B>_v0_1.
The arm -> node table defaults to PRODUCTION_CONFIG §5 (tentative, two arms per node) and is set at render (and dry check) with --arm-node FILE
(JSON, all twelve arms; each node known and able to run the arm's model, §5 :159); the candidate records it. Bindings come from the two frozen
penta8h seed manifests (M2 runs from the M2 sidecar, prep run_id runs_penta8h/cg_<SEQ>_martini21_path_<rep>, sidecar digest in M2 receipts; M3
runs from the main manifest, main digest in M3 receipts), physical directories by the production formulas, and the launch records of the run
part (the arm's two wave lists, sha-pinned, must list exactly its bound run directories; wave 1 = A r1 / B r4 of each sequence = the --only of
the first-wave dry check). Receipt check unchanged (first-paper-b3-run-receipt-v0.1, B3_RUN_TECHNICAL_PASS, 30001 frames at 20 ps to 600000 ps,
n_molecules_actual = N = 1200). Sites (pre-read notes of penta3 §2, G4 §2 and penta5x §2; re-checked by the self-test on the real E
ITPs of the three topology receipts the PENTA8H M3 configs read): PHE SC1-SC3 in both models; TRP M2 SC1-SC4 / adapted-M3 SC1-SC5 (SC3 = zero-mass
virtual site, kept); aromatic residues SKFFS F3,F4 / SFKFS F2,F4 / SFFKS F2,F3 / SKWWS W3,W4 / SWKWS W2,W4 / SWWKS W2,W3 / SWDFS W2,F4 /
SWFDS W2,F3; slot 0 = the N-terminal aromatic residue. Local only, in the candidate: per-run concentration facts for the pre-read note §3
(factors 2 / 5 / beads of c; expected masses M2 918 / 1008 / 891, M3 864 / 828 / 792 g/mol (G1 / G4 / G6) pending the production TPR check;
NA / CL from the receipt's packing.molecule_counts through a local receipt copy bound by the readout's receipt sha256; expected NA - CL =
-1200 q, q = +1 G1 / G4, -1 G6; salt pairs 723).

  --self-test [--tmp DIR]     local checks only (no SSH, no real trajectories)
  --dry-check ARM [--arm-node FILE] [--only RUNS]   print the read-only remote check program (bindings, receipts, GROs, ITP, XTC header); not run
  --render --note FILE [--arm-node FILE] [--exclude FILE]   write the twelve programs + candidate.json into a NEW dir (O_EXCL)
  --execute ARM --adopted-sha SHA    pre-claim probe, one claim, one ssh run (exit codes as the WFD sibling)
"""
from __future__ import annotations
import argparse, ast, hashlib, json, os, re, struct, subprocess, sys, datetime, atexit
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUTDIR = HERE / "paper2_derived" / "PENTA8H_READOUT_20261004"
LOW_PAYLOAD = HERE / "second_paper_lowconc_sites_readout_payload_20260928.py"
WFD_PAYLOAD = HERE / "second_paper_lowconc_wfd_ext_readout_payload_20261002.py"
KERNEL = HERE / "second_paper_aromatic_sites_kernel_20260910.py"
DEFS_DECL = HERE / "paper2_preread_statement_2026-09-10.md"
NOTE = HERE / "paper2_eight_pentapeptides_high_concentration_preread_note_2026-10-04.md"      # the penta8h pre-read note: final file written by the executor from the draft (O_EXCL, 0444)
NOTE_SHA = "60691579c94889cece52a962cfee479a3b2cf88e9c45c3ae69425f2eb1510b6f"      # "__NOTE_SHA__" until the note is final (render refuses); filled by re-derivation (derive_penta8h_readout.py --note-sha)
SCANNER = ROOT / "analysis/morphology/wp2/wp2_m3_xtc_physical_grid_v0_1.py"
M3_READER = HERE / "second_paper_m3_xtc_grid_readonly_20260907.py"
PKG = HERE / "paper2_derived" / "PENTA8H_source_20261004"
MAIN_MANIFEST = PKG / "seed" / "penta8h_seed_manifest.json"
M2_SIDECAR = PKG / "seed" / "penta8h_m2_high_seed_manifest.json"
TOPO_RECEIPTS = {"G1": HERE / "paper2_derived" / "PENTA_EC_topology_20260930" / "remote_copy" / "pentapeptide_EC_topology_receipt.json",
                 "G4": HERE / "paper2_derived" / "PENTA_G4_E_topology_20261003" / "remote_copy" / "pentaG4_E_topology_receipt.json",
                 "P5X": HERE / "paper2_derived" / "PENTA5X_E_topology_20261004" / "remote_copy" / "penta5x_E_topology_receipt.json"}
TOPO_RECEIPT_SHA = {"G1": "40fad7aaf9732e0cfdb7fa7643cc3d7109351a217050b6c47b07ef347f738d36",
                    "G4": "2f9e212bc0991eab5be2e852c70ed1b0a01fa8c21a8acddc8d3293a2880a70fb",
                    "P5X": "a6da8b8f806eb3ec3bab93cd51291a5773b1b8f1f71e4df89373b349b74165a8"}
#            the three topology receipts the PENTA8H M3 configs read (bin/penta8h_m3_configs.py :67-74); ITPs at <receipt dir>/<SEQ>/{m2_E/PEP_A.itp, m3_E/PEP_0.itp}
TOPO_OF = {"SKFFS": "G1", "SFKFS": "G1", "SFFKS": "G1", "SKWWS": "G4", "SWKWS": "G4", "SWWKS": "P5X", "SWDFS": "P5X", "SWFDS": "P5X"}
PINS = {LOW_PAYLOAD: "194234b618ba63b23a2b11cdc6259b43596f88427eed1276fe70fae203ba99f2",
        WFD_PAYLOAD: "0a4a6d8ce4c99c75f93ea939513230414ae6766b7c7ace093bf6828a1d6111c0",
        KERNEL: "c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416",
        SCANNER: "521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3",
        M3_READER: "4c45f5d369f43a64f5565a6bb8746ef05665fa5d5e44ce7bede7b0476b61745c",
        DEFS_DECL: "745b124e2ccfe6b23aae9563acb51a42c95051aace55ea69751f794433ab1b31",
        MAIN_MANIFEST: "7fcbbe0b0bf8817c248993119c455bc44004e93ce4bfdc34b1f40251951f1ac6",
        M2_SIDECAR: "9de5626ad6e77f6fb95a668a646c90668fc47278462a4057ad69d45867173a8b"}
DIGEST = {"M3": "494ab32d9cb3b4d325f9d92a3434d71bf87e58ca192cfd372a2ae84e894774ab",     # main manifest (M3 receipts)
          "M2": "c650a08bd40fa2eb05405ac422ddd72ccc4dd678f6223a0ff8c67096a3621580"}     # M2 sidecar (M2 receipts; bin/penta8h_node_drive.sh :119-122)
E_ITP_SHA = {("SKFFS", "M2"): "dedbb27af50fea474b6a9b09c0c1355a0c7dfb9e0b07efd6af4959e66e92b3e0",
             ("SKFFS", "M3"): "c79ffddc783ef4a93c62c6555991587540ff1c249185df30a8eac571853e45f9",
             ("SFKFS", "M2"): "29b83d053ae3ac270baf52ef39531837c45bec960c37a2ed0770ef437b609233",
             ("SFKFS", "M3"): "1c1bb19d448799251e8691a4dbd016653640179cb4af16309a8291a6536506a8",
             ("SFFKS", "M2"): "d3cdfcac527506b7cb8f556fb09cf618610d7db292655cef129600595c137906",
             ("SFFKS", "M3"): "348cf7a4431ed9cf87b2c21c81589ce86458809b1e6bd1f369eecfdd1bfe11b2",
             ("SKWWS", "M2"): "29d9fd718aee69599f76fa18d814d138bf01bdfedd83e3ee383f7fa5046cc982",
             ("SKWWS", "M3"): "8ccd58bd591b4cc337e0971a40ca448f9adf3071042c8e1f4b10060ecd0725c9",
             ("SWKWS", "M2"): "e70478989401bf9a50d90a40d0b4b83d3b541310c3ac26489c7e113b4ff4f29a",
             ("SWKWS", "M3"): "b16f76920cb43a9583d8b8124a9da9237bb23b4fd34143777ab4472327593147",
             ("SWWKS", "M2"): "2e8aa27c61ef8a17310e345a112061b66810b09c4d85d0ff02624f6565bbbdf5",
             ("SWWKS", "M3"): "362804600995c64b88ee40d2a8a118c43fcf7462ead933ed099e320b1e827536",
             ("SWDFS", "M2"): "727e1669a70e6efc51e9d2d863583c6aeef664cf668cf33495d1a008d666921c",
             ("SWDFS", "M3"): "b13901619772e80c1e79d691121eb4a565e7867fec42b2951164d59f164220dc",
             ("SWFDS", "M2"): "2277ebc22cc42c7a9e41601119a928292544dc464f8983f5e75e91202faeccfc",
             ("SWFDS", "M3"): "4b51ee77405a613e76c8338ada7cef91335dfa53eb911b87a266a07f594ee44b"}
#            E topology ITPs of the three receipts (rows[].encodings.E.m2.itp / .m3.adapted_itp), full sha256; the M3 run ITP is this PEP_0.itp byte for byte
M2_RUN_ITP_SHA = {"SKFFS": "307319c0bc60a494347a40d638064866081afd98e9d38cdac3adfb3dd450c1c9",
                  "SFKFS": "8b54ce9d14574b5fd2e354081765444b43c576bfc4c8a96311dad47840fece85",
                  "SFFKS": "f28b9e5157e6eee3803c27b0427b5697033225bc21cf74b4cd7545dd5ca44494",
                  "SKWWS": "f63af2470bd3b45c00e079aced49f73a601e618cada56c5e5f6c30e9880099f6",
                  "SWKWS": "237ff9006ca954912692094f213b5201f55cd89fe4ca260cf30eb26893369377",
                  "SWWKS": "069b9b5fed130b465b687c63e28b9f8f763b655570a5d3cbd4d9759c29e54bf0",
                  "SWDFS": "c8bedcfaf15a728a4222005ab255474d730f1ac07bded946f5985e2a8ad095ea",
                  "SWFDS": "abd49431e3a57ca9a9fc9dbf5a9f7b0517a802a5ed8a039625407c07a7a25412"}
#            M2 ITP regenerated in-run: predicted sha (PRODUCTION_CONFIG §4 :104-113), equal to the E ITP with comments stripped (self-test)
G4_PAYLOAD = HERE / "second_paper_pentag4_readout_payload_20261003_final.py"     # self-test only: the remote tail must equal pentag4's ...
G4_PAYLOAD_SHA = "4056481f2e5deeebc02298047d8ac0fa05f9dfb6a75a9315619efeb74a29240b"
P5X_PAYLOAD = HERE / "second_paper_penta5x_readout_payload_20261004.py"            # ... and penta5x's (the derivation source; self-test only)
P5X_PAYLOAD_SHA = "3dc3ff3376eba8c016b38eb94542c735b79f928e6f3d2aee692bc4773175eb43"
CFG, DEPLOY, DRIVER, WAVES = PKG / "PRODUCTION_CONFIG.md", PKG / "run" / "DEPLOY_MANIFEST.md", PKG / "bin" / "penta8h_node_drive.sh", PKG / "run" / "WAVES.md"   # self-test only
CFG_SHA = {CFG: "25f550d193bb1b9e9f1f1c11d277213d36403579079620d42006253083bda377",
           DEPLOY: "ed68e557147f69bc1924681226f485efadd14e0d1bb68a183e4b1f35d3c7401a",
           DRIVER: "d06f02405c0d4e9449a142179286b66b1f7d15106283d6e0cc8b1e33f3ce523c",
           WAVES: "76e5e401aee299049124a27d8694de66dd3056778e45847201a8943ca89b1b4e"}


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
N_LOW, SITES, AA3, ITP_NAME, MODEL_LABEL, SSH, PLACEHOLDER = (LOW[k] for k in ("N", "SITES", "AA3", "ITP_NAME", "MODEL_LABEL", "SSH", "PLACEHOLDER"))
N = 1200      # penta8h: the high condition package, 1200 peptides per box (PRODUCTION_CONFIG §1 :28); the low payload's N (600) is not used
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

SEQS = ("SKFFS", "SFKFS", "SFFKS", "SKWWS", "SWKWS", "SWWKS", "SWDFS", "SWFDS")     # written order (PRODUCTION_CONFIG §1 :25)
GROUP = {"SKFFS": "G1", "SFKFS": "G1", "SFFKS": "G1", "SKWWS": "G4", "SWKWS": "G4", "SWWKS": "G4", "SWDFS": "G6", "SWFDS": "G6"}
GROUP_SEQS = {g: tuple(s for s in SEQS if GROUP[s] == g) for g in ("G1", "G4", "G6")}
AROM_RESIDUES = {"SKFFS": (3, 4), "SFKFS": (2, 4), "SFFKS": (2, 3), "SKWWS": (3, 4), "SWKWS": (2, 4), "SWWKS": (2, 3), "SWDFS": (2, 4), "SWFDS": (2, 3)}
#            penta3 note §2 :37-39, G4 note §2 :47-50, penta5x note (cf8934d2...) §2 :35-37; slot 0 = the N-terminal aromatic residue
BEADS = {"M2": {"SKFFS": 15, "SFKFS": 15, "SFFKS": 15, "SKWWS": 17, "SWKWS": 17, "SWWKS": 17, "SWDFS": 15, "SWFDS": 15},
         "M3": {"SKFFS": 15, "SFKFS": 15, "SFFKS": 15, "SKWWS": 19, "SWKWS": 19, "SWWKS": 19, "SWDFS": 16, "SWFDS": 16}}      # §1 :32 (M3 incl. virtual sites)
MASS_EXPECTED = {"M2": {"SKFFS": 918.0, "SFKFS": 918.0, "SFFKS": 918.0, "SKWWS": 1008.0, "SWKWS": 1008.0, "SWWKS": 1008.0, "SWDFS": 891.0, "SWFDS": 891.0},
                 "M3": {"SKFFS": 864.0, "SFKFS": 864.0, "SFFKS": 864.0, "SKWWS": 828.0, "SWKWS": 828.0, "SWWKS": 828.0, "SWDFS": 792.0, "SWFDS": 792.0}}   # :33
CHARGE = {"SKFFS": 1, "SFKFS": 1, "SFFKS": 1, "SKWWS": 1, "SWKWS": 1, "SWWKS": 1, "SWDFS": -1, "SWFDS": -1}     # :34 net charge per peptide
ION_KEYS = {"M2": ("NA+", "CL-"), "M3": ("NA", "CL")}      # [ molecules ] names in a receipt's packing.molecule_counts (bin/penta8h_tpr_check.py :72)
N_SALT_PAIRS = 723                                         # min(NA, CL) at 8000 nm3 x 0.15 M (bin/penta8h_tpr_check.py :67; §1 :35); judge reports it
WAVE1_REP = {"A": "r1", "B": "r4"}                         # first wave = one run per sequence (PRODUCTION_CONFIG §5 :178)
HALVES = {"A": ("r1", "r2", "r3"), "B": ("r4", "r5", "r6")}
ARMS = tuple(f"{m}_PENTA8H_{g}_HIGH_{h}" for m in ("M2", "M3") for g in ("G1", "G4", "G6") for h in ("A", "B"))
ARM_INFO = {a: {"model": a[:2], "group": a.split("_")[2], "half": a[-1], "seqs": GROUP_SEQS[a.split("_")[2]], "n_runs": 3 * len(GROUP_SEQS[a.split("_")[2]])}
            for a in ARMS}                                 # §1 :31 (9 / 9 / 6 runs per arm)
HOSTS = {"m2.1": "<node-host>", "bj2": "<node-host>",
         "bj1": "<node-host>", "m3": "<node-host>",
         "xb1n": "<node-host>", "xb3n": "<node-host>"}
#            run/DEPLOY_MANIFEST.md §3 :254-259
CAPABLE = {"M2": ("m2.1", "bj2", "xb1n", "xb3n"), "M3": ("bj1", "m3", "xb1n", "xb3n")}      # PRODUCTION_CONFIG §5 :159
ARM_NODE_DEFAULT = {"M2_PENTA8H_G1_HIGH_A": "m2.1", "M2_PENTA8H_G1_HIGH_B": "bj2", "M2_PENTA8H_G4_HIGH_A": "xb1n", "M2_PENTA8H_G4_HIGH_B": "xb3n",
                    "M2_PENTA8H_G6_HIGH_A": "m2.1", "M2_PENTA8H_G6_HIGH_B": "bj2", "M3_PENTA8H_G1_HIGH_A": "bj1", "M3_PENTA8H_G1_HIGH_B": "m3",
                    "M3_PENTA8H_G4_HIGH_A": "xb1n", "M3_PENTA8H_G4_HIGH_B": "xb3n", "M3_PENTA8H_G6_HIGH_A": "bj1", "M3_PENTA8H_G6_HIGH_B": "m3"}
#            §5 :163-170 (tentative; two arms per node, run one after the other)
ARM_NODE = {}


def set_arm_node(mapping):
    """The arm -> node table (render time): all twelve arms, each on a known node able to run the arm's model (PRODUCTION_CONFIG §5 :159); a
    node may carry several arms (one program and one execution per arm; arms on one node are read one at a time)."""
    assert isinstance(mapping, dict) and set(mapping) == set(ARMS), f"arm table ne the twelve penta8h arms: {sorted(mapping)}"
    bad = {a: n for a, n in mapping.items() if n not in HOSTS or n not in CAPABLE[a[:2]]}
    assert not bad, f"arm table names a node unknown or not able to run the arm's model: {bad}"
    ARM_NODE.clear(); ARM_NODE.update(mapping)


set_arm_node(ARM_NODE_DEFAULT)


def node_of(arm): return ARM_NODE[arm]


def model_of(arm): return ARM_INFO[arm]["model"]


def runs_root(arm):
    i = ARM_INFO[arm]; return f"<node>/second_paper_penta8h_m{i['model'][1]}_runs_high_{i['group']}_{i['half']}_v0_1"      # driver :25-27


LAUNCH_ROOT = "<node>/second_paper_penta8h_launch_v0_1"      # driver L (bin/penta8h_node_drive.sh :21): <arm>.state, wave lists
WAVE_DIR = PKG / "run" / "waves"                                          # the lists placed in LAUNCH_ROOT (local copies; run/WAVES.md §4)
WAVE_SHA = {("M2_PENTA8H_G1_HIGH_A", "wave1"): "3cd2092e19b2742fe2c81ddf5dda6460ed7f41592cf0b6b433869f8fa6c3895e",
            ("M2_PENTA8H_G1_HIGH_A", "rest"): "f8ed791e6c8ac21caf0457f557d0936eceaf922a92c54048bf1c797e3ecb32c8",
            ("M2_PENTA8H_G1_HIGH_B", "wave1"): "3f4e2edfff2d2769c08b243a0ebe7dbb293c7785b8f47fd145df5a28a8d34cf5",
            ("M2_PENTA8H_G1_HIGH_B", "rest"): "9cccd755f4f7d2c825a8c7e62d3b9254381757fc2bb2a21924c385479c59785d",
            ("M2_PENTA8H_G4_HIGH_A", "wave1"): "868d54a78feb91a91bb911a002e9c5692d73d617d526c78a870dcdea136a2626",
            ("M2_PENTA8H_G4_HIGH_A", "rest"): "601efeb782ea4d606a9687e232a9c49e500782451f2c6f693943bae015f8152c",
            ("M2_PENTA8H_G4_HIGH_B", "wave1"): "9844e005321fa30ac960d94f12c96847b66671eeba3a949772b9741552640a33",
            ("M2_PENTA8H_G4_HIGH_B", "rest"): "2c51b07fa01278ff165fd33723cd3235e8f18a4b05142a3d7a052cfb44e1f2a6",
            ("M2_PENTA8H_G6_HIGH_A", "wave1"): "db824e537ff800a17fa23a6b82497177795cbad202adc0ca25a990c9b31f7d82",
            ("M2_PENTA8H_G6_HIGH_A", "rest"): "21d26908875797329815c44dc0460e2fcda085e122e23494a166a6b094c78f62",
            ("M2_PENTA8H_G6_HIGH_B", "wave1"): "bfc1ac7eacde2bd07b52ade21105a7ff161e5d592da343226521f9be403fe8da",
            ("M2_PENTA8H_G6_HIGH_B", "rest"): "c9fcfa5daf61ac0290a611f6282a3ee7404f593730575af67c3afe31f0abec3a",
            ("M3_PENTA8H_G1_HIGH_A", "wave1"): "76ad35aabbe3d0a344f44a02fb6ff190d76f5fdc4ab495fb724d50c651fac81b",
            ("M3_PENTA8H_G1_HIGH_A", "rest"): "b0c2acee8678089d992d89705929b28215295e8998eebe37ff49b4ad4562cb35",
            ("M3_PENTA8H_G1_HIGH_B", "wave1"): "c43a3ef6be1d69b08e4e5a99c0b7c353a10c0a55afd8e6beac34b0321ff141fe",
            ("M3_PENTA8H_G1_HIGH_B", "rest"): "9e1378ef9c0f127c79113dae36a4880b8d55db07105a5889afdb744fd3b85d7b",
            ("M3_PENTA8H_G4_HIGH_A", "wave1"): "112b069ea019403ee7a870aa65b7dbf0f9462d5e243ab53b1e80ad6f1877d34d",
            ("M3_PENTA8H_G4_HIGH_A", "rest"): "dd934cf9c36ff40a2b52176c77abc42b504ed3fd918f7dda03b68d2513150299",
            ("M3_PENTA8H_G4_HIGH_B", "wave1"): "cd3f592f49474303f7bd05884a85c9f78a2e857d0e022b3e2a527488b9859587",
            ("M3_PENTA8H_G4_HIGH_B", "rest"): "28864663451e8ba1e37138fcd890d6974bae2d212324b9fa0779b4656165e2c3",
            ("M3_PENTA8H_G6_HIGH_A", "wave1"): "ed7dad8cd1bffe0cb6ff40b85e1ba8f653cb43cafe79a19c8d3f5f945acd8062",
            ("M3_PENTA8H_G6_HIGH_A", "rest"): "80b94210ada7cdd86c626278e4b1b1240789b9d561781c729b39c7ed8e7cdfb1",
            ("M3_PENTA8H_G6_HIGH_B", "wave1"): "c6634de07f32e265818c8fd76c5ca534ce4be37f8659265b60bbf954b0cd11a0",
            ("M3_PENTA8H_G6_HIGH_B", "rest"): "3341977e0261bcf8edf263305ad939d484234968d7811e046888ed5883d83906"}


def expected_site_counts(seq, model):
    arom = [AA3[a] for a in seq if a in "FYW"]; assert len(arom) == 2, f"not double-aromatic: {seq}"
    return [len(SITES[model][r]) for r in arom]


def kernel_functions():
    src = KERNEL.read_text(); tree = ast.parse(src)
    return "\n\n".join(ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef))


def scanner_wrapper():
    src = M3_READER.read_text(); tree = ast.parse(src)
    return next(ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "scanner_namespace")


def bindings(arm, exclude=None, only=None):
    """exclude: run -> quoted upstream status (runs without a PASS receipt are not bound; pre-read note §5); only: first-wave dry check."""
    exclude = exclude or {}; info = ARM_INFO[arm]; model, half = info["model"], info["half"]
    main = json.loads(MAIN_MANIFEST.read_text(encoding="utf-8")); side = json.loads(M2_SIDECAR.read_text(encoding="utf-8"))
    assert main["manifest_digest"] == DIGEST["M3"] and side["manifest_digest"] == DIGEST["M2"] and side["source_manifest_digest"] == DIGEST["M3"]
    assert main["n_runs"] == 96 and main["box_edge_nm"] == 20.0 and main["salt_molar"] == 0.15 and side["n_molecules"] == N and side["condition"] == "high"
    out = []
    for seq in info["seqs"]:
        for rep in HALVES[half]:
            mrow = [r for r in main["rows"] if r["arm"] == arm and r["sequence"] == seq and r["replicate"] == rep]
            assert len(mrow) == 1 and mrow[0]["pipeline"] == model and mrow[0]["n_molecules"] == N and mrow[0]["condition"] == "high", (arm, seq, rep)
            mrow = mrow[0]
            if model == "M2":
                srow = [r for r in side["rows"] if r["arm"] == arm and r["sequence"] == seq and r["replicate"] == rep]
                assert len(srow) == 1 and srow[0]["analysis_run_id"] == mrow["run_id"] and srow[0]["seeds"] == mrow["seeds"], (arm, seq, rep)
                run_id = srow[0]["run_id"]; pdir = f"cg_{seq}_martini21_path_s{mrow['seeds']['insert_seed']}"; rel = f"{arm}/{pdir}"
                assert run_id == f"runs_penta8h/cg_{seq}_martini21_path_{rep}"
            else:
                run_id = mrow["run_id"]; pdir = f"{seq}_{rep}"; rel = pdir
                assert run_id == f"future/pentapeptide/penta8h/{arm}/high/{seq}/{rep}"
            out.append({"run": f"{seq}_{rep}", "run_id": run_id, "analysis_run_id": mrow["run_id"], "sequence": seq, "replicate": rep, "arm": arm,
                        "half": half, "physical_dir": pdir, "dir": runs_root(arm) + "/" + rel, "seeds": dict(mrow["seeds"]),
                        "site_counts": expected_site_counts(seq, model)})
    assert len(out) == info["n_runs"] and len({b["dir"] for b in out}) == len(out) and len({b["run"] for b in out}) == len(out)
    assert set(exclude) <= {b["run"] for b in out}, f"exclusion names a run not in {arm}: {set(exclude) - {b['run'] for b in out}}"
    out = [b for b in out if b["run"] not in exclude]
    if only is not None:
        assert set(only) <= {b["run"] for b in out}, f"--only names a run not bindable in {arm}"
        out = [b for b in out if b["run"] in set(only)]
    assert out, f"nothing to bind in {arm}"
    return out


def concentration_facts(b, arm):
    """Per-run facts for the concentration and composition columns of the pre-read note §3, fixed before any data. Local only: the remote
    program reports the per-frame molecular c (N counted in the bound GRO, frame volume); the judge derives the rest from c, the production
    TPR check receipts and the receipt copies."""
    seq = b["sequence"]; model = model_of(arm); na, cl = ION_KEYS[model]
    return {"n_nominal": N, "residues_per_peptide": len(seq), "aromatic_residues_per_peptide": 2, "beads_per_peptide": BEADS[model][seq],
            "factors_of_c": {"aromatic_residue": 2, "residue": len(seq), "bead": BEADS[model][seq]},
            "mass_g_per_mol_expected": MASS_EXPECTED[model][seq],
            "mass_source": "per-peptide TPR mass of the production TPR check receipts (PRODUCTION_CONFIG §6 item 3 (i)); this value is the expectation only",
            "net_charge_per_peptide": CHARGE[seq], "box_edge_nominal_nm": 20.0, "salt": "genion -neutral -conc 0.15",
            "na_cl": {"receipt": b["dir"] + "/run_receipt.json", "field": "packing.molecule_counts", "keys": [na, cl],
                      "expected_na_minus_cl": -N * CHARGE[seq], "expected_salt_pairs_min_na_cl": N_SALT_PAIRS,
                      "binding": "local copy whose sha256 equals the readout's source_identity.receipt.sha256"},
            "box_edge_equivalent": "L_c = (N*1000/(0.602214076*c))**(1/3) nm from the window-mean c",
            "condition_package": "high: N 1200, nominal 249.1 mM at V0 = 8000 nm3; the low pentapeptide package has N 600 (124.5 mM); counter-ions "
                                 "1323 -> 1923 of the counter-charge species, salt pairs 723 in both (PRODUCTION_CONFIG §1 :38)"}


def launch_records(arm, binds=None):
    """The arm's launch records as the penta8h run part writes them (bin/penta8h_node_drive.sh :21-29; run/WAVES.md §4): its two wave lists
    (sha-pinned) must list exactly the arm's bound run directories; wave 1 = one run per sequence (A r1 / B r4)."""
    binds = bindings(arm) if binds is None else binds
    out = {"arm": arm, "node": node_of(arm), "launch_root": LAUNCH_ROOT, "state": f"{LAUNCH_ROOT}/{arm}.state",
           "pass_preps": f"{LAUNCH_ROOT}/{arm}.runs.txt", "waves": {}}
    seen = []
    for wave in ("wave1", "rest"):
        p = WAVE_DIR / f"{arm}.{wave}.txt"; assert sha(p) == WAVE_SHA[(arm, wave)], f"wave list drifted: {p}"
        lines = p.read_text(encoding="utf-8").splitlines(); seen += lines
        out["waves"][wave] = {"local": str(p), "node_path": f"{LAUNCH_ROOT}/{arm}.{wave}.txt", "sha256": WAVE_SHA[(arm, wave)],
                              "runs": [x["run"] for x in binds if x["dir"] in set(lines)]}
    assert len(seen) == len(set(seen)) and sorted(seen) == sorted(x["dir"] for x in binds), f"wave lists ne bindings in {arm}"
    want = [f"{s}_{WAVE1_REP[ARM_INFO[arm]['half']]}" for s in ARM_INFO[arm]["seqs"]]
    assert out["waves"]["wave1"]["runs"] == want, f"wave 1 ne one run per sequence in {arm}"
    out["dry_check_only"] = ",".join(want)
    return out


def definitions():
    return {"kind": "second-paper exploratory A/partners/O/d readout of the eight pentapeptides at the high condition package (penta8h): G1 SKFFS / "
                    "SFKFS / SFFKS, G4 SKWWS / SWKWS / SWWKS, G6 SWDFS / SWFDS; Martini-2.1 and adapted-M3, E encoding, N=1200, batches A r1-r3 / "
                    "B r4-r6; not formal science derivation",
            "contact": "cross-peptide aromatic side-chain site MIC distance <= 0.600 nm; dedup residue pair then peptide pair (same kernel as the low read)",
            "sites": "declaration 2026-09-10 §2 table: PHE SC1-SC3 in both models; TRP M2 SC1-SC4, adapted-M3 SC1-SC5 (SC3 = zero-mass virtual "
                     "site, kept in contact and geometry); two aromatic residues per peptide: SKFFS F3,F4 / SFKFS F2,F4 / SFFKS F2,F3 (3,3); SKWWS "
                     "W3,W4 / SWKWS W2,W4 / SWWKS W2,W3 (M2 (4,4) / M3 (5,5)); SWDFS W2,F4 / SWFDS W2,F3 (M2 (4,3) / M3 (5,3)); slot 0 = the "
                     "N-terminal aromatic residue; order peptide -> residue -> site; checked per run against the receipt-bound ITP",
            "frames": "every grid frame enters the site readout whatever its D/F/P state; no frame skipped",
            "O": "per peptide |intersection|/|union| of the two aromatic residues' partner-peptide sets; empty union missing (never 0)",
            "coverage": "O_coverage_fraction (frame mean) and O_frames_with_coverage per window and block",
            "d": "MIC distance between the equal-weight site centres of the two aromatic residues, every peptide (G6: W centre to F centre, "
                 "different site counts); guards as the kernel; endpoint = mean",
            "windows": {"main_ps": [500, 299500], "late_ps": [300500, 599500], "stride_ps": 1000, "frames_per_window": 300, "block_frames": 50,
                        "blocks_per_window": 6, "qc_frame_ps": 600000},
            "aggregation": "equal frame weight; run endpoint = whole-window valid-frame mean; blocks never reweight it; batch = three runs equally weighted",
            "concentration": "per frame N_actual*1000/(0.602214076*V_frame) mM with N_actual counted in the receipt-bound GRO (= 1200); window value = "
                             "frame mean c. Derived by the judge only (pre-read note §3): aromatic residues 2c, residues 5c, beads 15c/17c/15c (M2 "
                             "G1/G4/G6) or 15c/19c/16c (M3), mass c*M/1000 g/L with M from the production TPR check receipts, NA / CL counts from "
                             "the receipt's packing.molecule_counts (local copy, sha256 = source_identity.receipt.sha256), expected NA - CL = -1200 q",
            "independence": "independent runs are the replicate unit; frames, blocks and the two windows of one run are not",
            "reading": "description only; the six comparison families within each high batch (G1a SFKFS-SKFFS, G1b SFKFS-SFFKS, G4 SWKWS-SKWWS, "
                       "G4-13 SWKWS-SWWKS, G4-adj SKWWS-SWWKS, G6 SWFDS-SWDFS) and the condition-package comparison with the low "
                       "pentapeptide reads are formed by the judge with the rules of the pre-read note"}


def build(arm, binds, extra, dry=False):
    model, node = model_of(arm), node_of(arm)
    consts = {"NODE": node, "HOST": HOSTS[node], "MODEL": model, "MODEL_LABEL": MODEL_LABEL[model], "N": N, "ITP_NAME": ITP_NAME[model],
              "SITE_TABLE": SITES[model], "AA3": AA3, "RECEIPT_SCHEMA": LOW["RECEIPT_SCHEMA"], "SEED_MANIFEST_DIGEST": DIGEST[model],
              "SCOPE": f"{node.upper()}_{model}_PENTA8H_HIGH_{arm}", "BINDINGS": binds, **extra}
    if not dry:
        consts.update({"SCAN_SOURCE": SCANNER.read_text(), "SCANNER_SHA": sha(SCANNER), "KERNEL_SHA": sha(KERNEL),
                       "DEFINITIONS_DECLARATION_SHA": sha(DEFS_DECL), "CANDIDATE_SHA": "__FILLED_AT_EXECUTE__", "DEFINITIONS": definitions()})
    prefix = "import hashlib,json\n"
    if dry: prefix = f"# read-only dry check (no frame decoding, no site kernel); arm {arm}; run: {' '.join(SSH)} Gromacs-{node} '{REMOTE_PY}' < this_file\n" + prefix
    for k, v in consts.items(): prefix += k + "=" + repr(v) + "\n"
    prefix += LOW["REMOTE_IMPORTS"]
    if dry: return prefix + LOW["REMOTE_REQUIRE"] + LOW["REMOTE_FUNCS"] + AROMATIC_OVERRIDE + LOW["REMOTE_DRY"]
    return prefix + kernel_functions() + "\n" + scanner_wrapper() + "\n" + LOW["REMOTE_FUNCS"] + AROMATIC_OVERRIDE + LOW["REMOTE_DECODE"] + LOW["REMOTE_MAIN"]


def write_once(path, text, mode=0o444):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, mode)
    with os.fdopen(fd, "w", encoding="utf-8") as fh: fh.write(text)


def render(note, outdir=OUTDIR, excluded=None, arm_node=None):
    """excluded: arm -> {run: quoted upstream status}, built from the production records (runs without a PASS receipt); arm_node: the arm ->
    node table of the actual deployment (default PRODUCTION_CONFIG §5)."""
    check_pins(); excluded = excluded or {}
    set_arm_node(dict(arm_node) if arm_node is not None else dict(ARM_NODE_DEFAULT))
    note = Path(note).resolve(); assert note == NOTE.resolve() and sha(note) == NOTE_SHA, "render needs the final pre-read note (pinned sha)"
    assert set(excluded) <= set(ARMS), f"exclusion names an unknown arm: {set(excluded) - set(ARMS)}"
    assert all(isinstance(v, str) and v for d in excluded.values() for v in d.values()), "every exclusion needs a quoted status"
    binds = {a: bindings(a, excluded.get(a)) for a in ARMS}; counts = {a: len(b) for a, b in binds.items()}
    assert counts == {a: ARM_INFO[a]["n_runs"] - len(excluded.get(a, {})) for a in ARMS}, counts
    prog = {a: build(a, b, {"DECLARATION_SHA": sha(note)}) for a, b in binds.items()}
    for t in prog.values(): compile(t, "<remote_program>", "exec"); assert t.count(PLACEHOLDER) == 1
    outdir.mkdir(parents=False, exist_ok=False)
    for a, t in prog.items(): write_once(outdir / f"remote_program_{a}.py", t)
    src = lambda p: {"path": str(p), "sha256": sha(p)}
    cand = {"schema": "second-paper-penta8h-readout-candidate-v0.1", "status": "RENDERED_NO_EXECUTION",
            "rendered_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "payload": src(Path(__file__).resolve()),
            "declaration": src(note), "definitions_declaration": src(DEFS_DECL), "sibling_payload": src(LOW_PAYLOAD), "transport_source": src(WFD_PAYLOAD),
            "kernel": src(KERNEL), "scanner": src(SCANNER), "scanner_wrapper": src(M3_READER),
            "seed_manifests": {"main": {**src(MAIN_MANIFEST), "manifest_digest": DIGEST["M3"]}, "m2_sidecar": {**src(M2_SIDECAR), "manifest_digest": DIGEST["M2"]}},
            "arm_node": dict(ARM_NODE), "arm_node_is_default": dict(ARM_NODE) == ARM_NODE_DEFAULT, "program_key": "arm",
            "programs": {a: {"path": str(outdir / f"remote_program_{a}.py"), "sha256": hashlib.sha256(t.encode()).hexdigest(), "alias": f"Gromacs-{node_of(a)}",
                             "node": node_of(a), "host": HOSTS[node_of(a)], "model": model_of(a), "arm": a, "group": ARM_INFO[a]["group"],
                             "half": ARM_INFO[a]["half"], "scope": f"{node_of(a).upper()}_{model_of(a)}_PENTA8H_HIGH_{a}", "seed_manifest_digest": DIGEST[model_of(a)],
                             "python": REMOTE_PY, "n_runs": counts[a]} for a, t in prog.items()},
            "runs": {a: [{**{k: x[k] for k in ("run", "run_id", "analysis_run_id", "sequence", "replicate", "arm", "half", "physical_dir", "dir", "site_counts")},
                          "concentration_facts": concentration_facts(x, a)} for x in b] for a, b in binds.items()},
            "launch_records": {a: launch_records(a) for a in ARMS},
            "excluded_not_bound": excluded,
            "limits": {"planned_runs": 96, "max_executions_per_arm": 1, "MD": False, "remote_writes": False, "automatic_retry": False,
                       "reexecution": False, "hostname_bound": True, "pre_claim_probe": True,
                       "arm_precondition": "all 96 penta8h runs finished (run_receipt.json in every bound directory; every arm's <launch root>/<arm>.state "
                                           "DONE after its rest wave); read-only dry check of the arm first",
                       "node_precondition": "the node is not running a full MD load (3 mdrun x 8 threads) while the arm is read (10-04f :119); arms on "
                                            "one node are read one at a time; one process, runs in order",
                       "priority": "nice -n 19 (+ ionice -c3 -t when present); OPENBLAS / OMP threads 1 in the remote command"},
            "definitions": definitions()}
    cpath = outdir / "candidate.json"; write_once(cpath, json.dumps(cand, ensure_ascii=False, indent=1, sort_keys=True))
    print(json.dumps({"candidate": str(cpath), "candidate_sha256": sha(cpath), "arm_node": dict(ARM_NODE), "runs": counts}, ensure_ascii=False))


# the transport's first argument (called 'node' in its text) is the program key, here the ARM (as the WWK payload): candidate programs, claim
# executed_<ARM>.claim, stream readout_<ARM>.jsonl, stderr_<ARM>.log; the alias and host come from the candidate (the arm's node)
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
    ns = {"__name__": "_penta8h_selftest"}; exec(compile(src, "<remote_funcs>", "exec"), ns)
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
    check_pins()
    ok("pins", all(sha(p) == h for p, h in CFG_SHA.items()) and sha(G4_PAYLOAD) == G4_PAYLOAD_SHA and sha(P5X_PAYLOAD) == P5X_PAYLOAD_SHA
       and all(sha(TOPO_RECEIPTS[k]) == h for k, h in TOPO_RECEIPT_SHA.items()))
    ok("remote_text_from_low_payload_by_ast_and_N_1200", LOW["REMOTE_MAIN"].startswith(_constants(LOW_PAYLOAD, ("REMOTE_RUNTIME",))["REMOTE_RUNTIME"])
       and "def check_receipt(rc, b):" in LOW["REMOTE_FUNCS"] and "def decode_and_compute(" in LOW["REMOTE_DECODE"] and N_LOW == 600 and N == 1200)
    ok("override_one_line", AROMATIC_OVERRIDE.count("itp_residue_count_ne_sequence_length") == 1 and "itp_residue_count_ne_3" not in AROMATIC_OVERRIDE)
    expect = {("SKFFS", "M2"): [6, 7, 8, 10, 11, 12], ("SFKFS", "M2"): [3, 4, 5, 10, 11, 12], ("SFFKS", "M2"): [3, 4, 5, 7, 8, 9],
              ("SKWWS", "M2"): [6, 7, 8, 9, 11, 12, 13, 14], ("SWKWS", "M2"): [3, 4, 5, 6, 11, 12, 13, 14], ("SWWKS", "M2"): [3, 4, 5, 6, 8, 9, 10, 11],
              ("SWDFS", "M2"): [3, 4, 5, 6, 10, 11, 12], ("SWFDS", "M2"): [3, 4, 5, 6, 8, 9, 10],
              ("SKFFS", "M3"): [6, 7, 8, 10, 11, 12], ("SFKFS", "M3"): [3, 4, 5, 10, 11, 12], ("SFFKS", "M3"): [3, 4, 5, 7, 8, 9],
              ("SKWWS", "M3"): [6, 7, 8, 9, 10, 12, 13, 14, 15, 16], ("SWKWS", "M3"): [3, 4, 5, 6, 7, 12, 13, 14, 15, 16],
              ("SWWKS", "M3"): [3, 4, 5, 6, 7, 9, 10, 11, 12, 13], ("SWDFS", "M3"): [3, 4, 5, 6, 7, 11, 12, 13], ("SWFDS", "M3"): [3, 4, 5, 6, 7, 9, 10, 11]}
    #   local 0-based site indices as printed in the penta3 note §2 :37-39, the G4 note §2 :47-50 and the penta5x note §2 :35-37
    wmass = {"M2": [None] * 4, "M3": [36.0, 36.0, 0.0, 36.0, 36.0]}      # ITP mass column per TRP; M3 SC3 = the zero-mass virtual site (kept)
    ns_of = {}
    for model, sub, name, key in (("M2", "m2_E", "PEP_A.itp", "itp"), ("M3", "m3_E", "PEP_0.itp", "adapted_itp")):
        ns, orig = _remote_ns(model); ns_of[model] = ns
        for seq in SEQS:
            rec = json.loads(TOPO_RECEIPTS[TOPO_OF[seq]].read_text(encoding="utf-8")); row = [r for r in rec["rows"] if r["sequence"] == seq]
            p = TOPO_RECEIPTS[TOPO_OF[seq]].parent / seq / sub / name
            assert (len(row) == 1 and rec["status"].endswith("_TOPOLOGY_PASS") and sha(p) == E_ITP_SHA[(seq, model)]
                    == row[0]["encodings"]["E"][model.lower()][key]["sha256"]), (seq, model)
            tpl = ns["parse_itp_atoms"](p.read_text(encoding="utf-8"))
            local, counts, residues = ns["aromatic_selection"](seq, tpl)
            names = [{"F": "PHE", "W": "TRP"}[seq[i - 1]] for i in AROM_RESIDUES[seq]]
            assert (local == expect[(seq, model)] and counts == expected_site_counts(seq, model) and len(tpl) == BEADS[model][seq]
                    and [r["residue_index"] for r in residues] == list(AROM_RESIDUES[seq]) and [r["residue_name"] for r in residues] == names
                    and [r["itp_mass"] for r in residues] == [wmass[model] if x == "TRP" else [None] * 3 for x in names]), (seq, model, local)
            assert raises(lambda: orig(seq, tpl), "itp_residue_count_ne_3")
            assert raises(lambda: ns["aromatic_selection"]("SKFS", tpl), "itp_residue_count_ne_sequence_length")
    ok("real_E_itps_of_the_three_topology_receipts_site_mapping_8_sequences_both_models_and_original_guard_rejects",
       {(s, m): expected_site_counts(s, m) for s in SEQS for m in ("M2", "M3")}
       == {**{(s, m): [3, 3] for s in GROUP_SEQS["G1"] for m in ("M2", "M3")}, **{(s, "M2"): [4, 4] for s in GROUP_SEQS["G4"]},
           **{(s, "M3"): [5, 5] for s in GROUP_SEQS["G4"]}, **{(s, "M2"): [4, 3] for s in GROUP_SEQS["G6"]}, **{(s, "M3"): [5, 3] for s in GROUP_SEQS["G6"]}})
    strip = lambda t: [ln.split(";", 1)[0].rstrip() for ln in t.split("\n")]

    def m2_run_itp(seq):     # the in-run PEP_A.itp predicted by PRODUCTION_CONFIG §4: E text, comment line 3 '-f ../aa_<SEQ>.pdb' -> '-f aa_<SEQ>.pdb'
        lines = (TOPO_RECEIPTS[TOPO_OF[seq]].parent / seq / "m2_E" / "PEP_A.itp").read_text(encoding="utf-8").split("\n")
        assert lines[2].startswith(";") and lines[2].count(f"-f ../aa_{seq}.pdb") == 1, seq
        lines[2] = lines[2].replace(f"-f ../aa_{seq}.pdb", f"-f aa_{seq}.pdb"); return "\n".join(lines)
    for seq in SEQS:
        ref, run_itp = (TOPO_RECEIPTS[TOPO_OF[seq]].parent / seq / "m2_E" / "PEP_A.itp").read_text(encoding="utf-8"), m2_run_itp(seq)
        assert (hashlib.sha256(run_itp.encode()).hexdigest() == M2_RUN_ITP_SHA[seq] and run_itp != ref and strip(run_itp) == strip(ref)
                and ns_of["M2"]["aromatic_selection"](seq, ns_of["M2"]["parse_itp_atoms"](run_itp))[0] == expect[(seq, "M2")]), seq
    ok("m2_inrun_itp_predicted_sha_8_sequences_comment_stripped_eq_E_same_sites", True)
    b = {a: bindings(a) for a in ARMS}
    ok("bindings_96_twelve_arms_default_table", sum(len(v) for v in b.values()) == 96
       and {a: len(v) for a, v in b.items()} == {a: (6 if "_G6_" in a else 9) for a in ARMS}
       and all(x["dir"].startswith(runs_root(a) + "/" + a + "/cg_") and x["run_id"].startswith("runs_penta8h/cg_") for a in ARMS if a[:2] == "M2" for x in b[a])
       and all(x["dir"] == runs_root(a) + "/" + x["run"] and x["run_id"] == f"future/pentapeptide/penta8h/{a}/high/{x['sequence']}/{x['replicate']}"
               for a in ARMS if a[:2] == "M3" for x in b[a])
       and all({x["half"] for x in b[a]} == {a[-1]} and {x["sequence"] for x in b[a]} == set(ARM_INFO[a]["seqs"]) for a in ARMS)
       and len({x["dir"] for v in b.values() for x in v}) == 96 and runs_root("M3_PENTA8H_G6_HIGH_B") == "<node>/second_paper_penta8h_m3_runs_high_G6_B_v0_1"
       and {x["sequence"]: x["site_counts"] for x in b["M3_PENTA8H_G6_HIGH_A"]} == {"SWDFS": [5, 3], "SWFDS": [5, 3]})
    alt = dict(ARM_NODE_DEFAULT, M3_PENTA8H_G4_HIGH_A="bj1", M3_PENTA8H_G4_HIGH_B="m3", M3_PENTA8H_G1_HIGH_A="xb1n", M3_PENTA8H_G1_HIGH_B="xb3n",
               M2_PENTA8H_G6_HIGH_A="xb1n", M2_PENTA8H_G6_HIGH_B="xb3n")
    try:
        set_arm_node(alt); balt = {a: bindings(a) for a in ARMS}; talt = build("M3_PENTA8H_G1_HIGH_A", balt["M3_PENTA8H_G1_HIGH_A"], {}, dry=True)
        alt_ok = (balt == b and node_of("M3_PENTA8H_G1_HIGH_A") == "xb1n" and f"HOST={HOSTS['xb1n']!r}" in talt and "NODE='xb1n'" in talt
                  and "Gromacs-xb1n" in talt)
        bad_maps = (raises(lambda: set_arm_node({k: v for k, v in alt.items() if k != "M3_PENTA8H_G6_HIGH_B"}), "arm table ne the twelve penta8h arms")
                    and raises(lambda: set_arm_node({**alt, "M3_PENTA8H_G6_HIGH_B": "xb2"}), "arm table names a node unknown")
                    and raises(lambda: set_arm_node({**alt, "M2_PENTA8H_G1_HIGH_A": "bj1"}), "arm table names a node unknown")
                    and raises(lambda: set_arm_node({**alt, "M3_PENTA8H_G1_HIGH_B": "m2.1"}), "arm table names a node unknown"))
    finally:
        set_arm_node(ARM_NODE_DEFAULT)
    ok("arm_node_table_set_at_render_same_bindings_bad_tables_refused", alt_ok and bad_maps and node_of("M3_PENTA8H_G1_HIGH_A") == "bj1")
    # receipt check accepts a synthetic receipt built from a binding (both models, N = 1200) and refuses mutations
    for a in ("M2_PENTA8H_G6_HIGH_B", "M3_PENTA8H_G4_HIGH_A"):
        ns = ns_of[model_of(a)]; bb = b[a][0]
        rc = {"schema": LOW["RECEIPT_SCHEMA"], "status": "B3_RUN_TECHNICAL_PASS", "arm": bb["arm"], "pipeline": model_of(a), "sequence": bb["sequence"],
              "replicate": bb["replicate"], "run_id": bb["run_id"], "physical_dir": bb["physical_dir"], "seeds": dict(bb["seeds"]),
              "program": {"seed_manifest_digest": DIGEST[model_of(a)]}, "packing": {"n_molecules_actual": 1200, "peptide_itp_sha256": "a" * 64},
              "trajectory": {"frames": 30001, "dt_ps": 20.0, "last_ps": 600000.0, "md_tpr_sha256": "b" * 64, "md_gro_sha256": "c" * 64,
                             "md_xtc": {"path": bb["dir"] + "/md.xtc", "size": 10, "sha256": "d" * 64}}}
        rc["receipt_digest"] = ns["receipt_digest"]({k: v for k, v in rc.items() if k != "receipt_digest"})
        assert ns["check_receipt"](rc, bb)["path"] == bb["dir"] + "/md.xtc"
        r2 = dict(rc, run_id="x"); assert raises(lambda: ns["check_receipt"](r2, bb), "receipt_digest_ne")
        r3 = json.loads(json.dumps(rc)); r3["program"]["seed_manifest_digest"] = DIGEST["M3" if model_of(a) == "M2" else "M2"]
        r3["receipt_digest"] = ns["receipt_digest"]({k: v for k, v in r3.items() if k != "receipt_digest"})
        assert raises(lambda: ns["check_receipt"](r3, bb), "receipt_seeds_ne")
        r4 = json.loads(json.dumps(rc)); r4["packing"]["n_molecules_actual"] = 600
        r4["receipt_digest"] = ns["receipt_digest"]({k: v for k, v in r4.items() if k != "receipt_digest"})
        assert raises(lambda: ns["check_receipt"](r4, bb), "receipt_n_ne")
    ok("receipt_check_per_model_digest_and_n_1200", True)
    th = Path(tempfile.mkdtemp(prefix="penta8h_payload_selftest_h_", dir=tmp_root))

    def synth_run(a, bb, itp_text, n_copies=N):
        # synthetic run directory: real ITP, GRO with n_copies peptides (ITP labels) + W + ions, XTC frame-0 header, receipt bound by sha
        model = model_of(a); tpl = ns_of[model]["parse_itp_atoms"](itp_text); na, cl = ION_KEYS[model]
        run = th / "bind" / a / bb["physical_dir"]; run.mkdir(parents=True, exist_ok=True)
        rows = [f"{(m + 1) % 100000:5d}{t['residue_name']:<5s}{t['bead_name']:>5s}{(m * len(tpl) + i + 1) % 100000:5d}{0.015 * m:8.3f}{0.1 * i:8.3f}{0.3:8.3f}"
                for m in range(n_copies) for i, t in enumerate(tpl)]
        rows += [f"{99999:5d}{nm:<5s}{nm:>5s}{1:5d}{1.0:8.3f}{1.0:8.3f}{1.0:8.3f}" for nm in ["W"] * 5 + [na] * 2 + [cl] * 3]
        gro = "\n".join(["synthetic penta8h", f"{len(rows):5d}"] + rows + ["  20.00000  20.00000  20.00000", ""]).encode("ascii")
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
    for a in ARMS:
        model = model_of(a)
        for bb in [x for x in b[a] if x["replicate"] == WAVE1_REP[ARM_INFO[a]["half"]]]:
            seq = bb["sequence"]; nb = BEADS[model][seq]; ex = expect[(seq, model)]
            itp_text = m2_run_itp(seq) if model == "M2" else (TOPO_RECEIPTS[TOPO_OF[seq]].parent / seq / "m3_E" / "PEP_0.itp").read_text(encoding="utf-8")
            b2, natoms = synth_run(a, bb, itp_text)
            ident, info, select, _ = ns_of[model]["bind_run"](b2)
            assert (info["beads_per_peptide"] == nb and info["n_solute"] == N * nb and info["n_molecules_actual_gro"] == N and info["natoms"] == natoms
                    and info["site_counts"] == expected_site_counts(seq, model) and select.size == N * len(ex) and [int(v) for v in select[:len(ex)]] == ex
                    and int(select[len(ex)]) == nb + ex[0] and int(select[-1]) == nb * (N - 1) + ex[-1]
                    and [r["residue_index"] for r in info["aromatic_residues"]] == list(AROM_RESIDUES[seq])
                    and ident["itp"]["sha256"] == (M2_RUN_ITP_SHA[seq] if model == "M2" else E_ITP_SHA[(seq, "M3")])), (a, bb["run"])
    a6 = "M3_PENTA8H_G6_HIGH_A"; bb = b[a6][0]
    b2, _ = synth_run(a6, bb, (TOPO_RECEIPTS[TOPO_OF[bb["sequence"]]].parent / bb["sequence"] / "m3_E" / "PEP_0.itp").read_text(encoding="utf-8"), n_copies=N + 1)
    nb = BEADS["M3"][bb["sequence"]]
    ok("bind_run_real_itps_twelve_arms_one_run_per_sequence_and_1201_copies_rejected",
       raises(lambda: ns_of["M3"]["bind_run"](b2), f"gro_peptide_atoms_ne_N_copies:{(N + 1) * nb}:{N * nb}"))
    # node programs: compile, override after the original, N = 1200, and the remote tail is pentag4's and penta5x's byte for byte
    mods = {}
    for key, path in (("g4", G4_PAYLOAD), ("p5x", P5X_PAYLOAD)):
        spec = importlib.util.spec_from_file_location(f"_{key}_payload_for_penta8h_selftest", path)
        mods[key] = importlib.util.module_from_spec(spec); spec.loader.exec_module(mods[key])
    tail = lambda t: t[t.index(LOW["REMOTE_IMPORTS"]):]
    ref_full = {"g4": mods["g4"].build("xb1n", mods["g4"].bindings("xb1n"), {"DECLARATION_SHA": "0" * 64}),
                "p5x": mods["p5x"].build("bj1", mods["p5x"].bindings("bj1"), {"DECLARATION_SHA": "0" * 64})}
    ref_dry = {"g4": mods["g4"].build("m2.1", mods["g4"].bindings("m2.1"), {}, dry=True), "p5x": mods["p5x"].build("m3", mods["p5x"].bindings("m3"), {}, dry=True)}
    for a in ARMS:
        full = build(a, b[a], {"DECLARATION_SHA": "0" * 64}); dry = build(a, b[a], {}, dry=True)
        compile(full, "<full>", "exec"); compile(dry, "<dry>", "exec")
        assert full.count(PLACEHOLDER) == 1 and full.index("penta3 override") > full.index("def aromatic_selection") and f"SEED_MANIFEST_DIGEST={DIGEST[model_of(a)]!r}" in full
        assert "\nN=1200\n" in full and "\nN=1200\n" in dry and f"HOST={HOSTS[node_of(a)]!r}" in full and f"SCOPE={(node_of(a).upper() + '_' + model_of(a) + '_PENTA8H_HIGH_' + a)!r}" in full
        assert all(s not in dry for s in ("compute_sites_frame", "decode_and_compute(", "_scan_stream"))
        assert full.count(LOW["REMOTE_IMPORTS"]) == 1 and all(tail(full) == tail(ref_full[k]) and tail(dry) == tail(ref_dry[k]) for k in ref_full), a
    ok("programs_compile_N_1200_and_remote_tail_byte_identical_to_pentag4_final_and_penta5x", True)
    # exclusions (runs without a PASS receipt are not bound), the first-wave dry check and the launch records
    ex = bindings("M3_PENTA8H_G1_HIGH_B", {"SFFKS_r5": "B3_RUN_TECHNICAL_FAIL"}); one = bindings("M2_PENTA8H_G4_HIGH_A", None, ["SWWKS_r1", "SKWWS_r1", "SWKWS_r1"])
    ok("exclusion_and_only", len(ex) == 8 and "SFFKS_r5" not in {x["run"] for x in ex} and [x["run"] for x in one] == ["SKWWS_r1", "SWKWS_r1", "SWWKS_r1"]
       and raises(lambda: bindings("M2_PENTA8H_G6_HIGH_B", {"SWWKS_r4": "x"}), "exclusion names a run not in M2_PENTA8H_G6_HIGH_B"))
    lr = {a: launch_records(a) for a in ARMS}
    ok("launch_records_eq_wave_lists_and_bindings", all(
        lr[a]["waves"]["wave1"]["runs"] == [f"{s}_{WAVE1_REP[a[-1]]}" for s in ARM_INFO[a]["seqs"]]
        and len(lr[a]["waves"]["wave1"]["runs"]) == len(ARM_INFO[a]["seqs"]) and len(lr[a]["waves"]["rest"]["runs"]) == 2 * len(ARM_INFO[a]["seqs"])
        and sorted(lr[a]["waves"]["wave1"]["runs"] + lr[a]["waves"]["rest"]["runs"]) == sorted(x["run"] for x in b[a])
        and [x["run"] for x in bindings(a, None, lr[a]["dry_check_only"].split(","))] == lr[a]["waves"]["wave1"]["runs"]
        and lr[a]["state"] == f"{LAUNCH_ROOT}/{a}.state" for a in ARMS)
       and raises(lambda: launch_records("M3_PENTA8H_G4_HIGH_B", b["M3_PENTA8H_G4_HIGH_B"][1:]), "wave lists ne bindings in M3_PENTA8H_G4_HIGH_B"))
    cfg, dep, drv, wav = (p.read_text(encoding="utf-8").split("\n") for p in (CFG, DEPLOY, DRIVER, WAVES))
    ok("constants_eq_production_config_deploy_manifest_driver_waves",
       "M2:G1 15,G4 17,G6 15;M3:G1 15,G4 19(including 2 zero-mass virtual sites),G6 16(including 1)" in cfg[31]
       and "M2:G1 918,G4 1008,G6 891;M3:G1 864,G4 828,G6 792" in cfg[32] and "G1, G4 six sequences **+1**;SWDFS, SWFDS **−1**" in cfg[33]
       and "1200 peptides per box" in cfg[27] and "NA 723 / CL 1923" in cfg[34] and "nsalt = 723" in cfg[34]
       and all(f"| runs root · `{a}`({ARM_INFO[a]['n_runs']} runs) | `{runs_root(a)}` |" in cfg[144:156] for a in ARMS)
       and all(any(ln.startswith(f"| Gromacs-{n} | `{h}` |") for ln in dep[253:259]) for n, h in HOSTS.items())
       and all(any(ln.startswith(f"| Gromacs-{n} | `{x}` → `{y}` |") for ln in cfg[164:170])
               for n, (x, y) in {n: tuple(a for a in ARMS if ARM_NODE_DEFAULT[a] == n) for n in HOSTS}.items())
       and "M2 = m2.1, bj2, xb1n, xb3n" in cfg[158] and "M3 = bj1, m3, xb1n, xb3n" in cfg[158]
       and drv[20] == "L=" + LAUNCH_ROOT and drv[25].startswith("if [ \"$PL\" = M2 ]; then RR=<node>/second_paper_penta8h_m2_runs_${COND}_${GRP}_${BAT}_v0_1")
       and drv[26] == "else RR=<node>/second_paper_penta8h_m3_runs_${COND}_${GRP}_${BAT}_v0_1; fi"
       and all(any(ln == f"| `waves/{a}.{w}.txt` | {n} | `{WAVE_SHA[(a, w)]}` |" for ln in wav)
               for a in ARMS for w, n in (("wave1", len(ARM_INFO[a]["seqs"])), ("rest", 2 * len(ARM_INFO[a]["seqs"])))))
    # render: refused under the placeholder NOTE_SHA; renders under a stand-in note with the default and with a deployment arm table
    nt = th / "note_standin.md"; nt.write_text("stand-in pre-read note for the render self-test only\n", encoding="utf-8")
    saved = (NOTE, NOTE_SHA)
    try:
        globals()["NOTE"] = nt
        refused = raises(lambda: render(nt, outdir=th / "render_refused"), "render needs the final pre-read note")
        globals()["NOTE_SHA"] = sha(nt)
        with contextlib.redirect_stdout(io.StringIO()):
            render(nt, outdir=th / "render")
            render(nt, outdir=th / "render_alt", arm_node=alt, excluded={"M2_PENTA8H_G6_HIGH_B": {"SWFDS_r6": "B3_RUN_TECHNICAL_FAIL"}})
    finally:
        globals()["NOTE"], globals()["NOTE_SHA"] = saved; set_arm_node(ARM_NODE_DEFAULT)
    cand = json.loads((th / "render" / "candidate.json").read_text(encoding="utf-8")); runs = [x for a in cand["runs"] for x in cand["runs"][a]]
    calt = json.loads((th / "render_alt" / "candidate.json").read_text(encoding="utf-8"))
    progs = True
    for a in cand["programs"]:
        t = Path(cand["programs"][a]["path"]).read_text(encoding="utf-8"); compile(t, "<rendered>", "exec")
        progs = progs and (t.count(PLACEHOLDER) == 1 and t.count(f"DECLARATION_SHA={sha(nt)!r}") == 1 and cand["programs"][a]["n_runs"] == ARM_INFO[a]["n_runs"]
                           and hashlib.sha256(t.encode()).hexdigest() == cand["programs"][a]["sha256"] and cand["programs"][a]["host"] == HOSTS[ARM_NODE_DEFAULT[a]]
                           and cand["programs"][a]["alias"] == f"Gromacs-{ARM_NODE_DEFAULT[a]}" and Path(cand["programs"][a]["path"]).name == f"remote_program_{a}.py")
    ok("render_refuses_placeholder_then_renders_default_and_deployment_arm_tables", refused and not (th / "render_refused").exists() and progs
       and cand["schema"] == "second-paper-penta8h-readout-candidate-v0.1" and cand["declaration"]["sha256"] == sha(nt) and len(runs) == 96
       and set(cand["programs"]) == set(ARMS) and cand["arm_node"] == ARM_NODE_DEFAULT and cand["arm_node_is_default"] is True and cand["program_key"] == "arm"
       and all(x["concentration_facts"]["factors_of_c"] == {"aromatic_residue": 2, "residue": 5, "bead": BEADS[x["arm"][:2]][x["sequence"]]}
               and x["concentration_facts"]["n_nominal"] == 1200 and x["concentration_facts"]["na_cl"]["receipt"] == x["dir"] + "/run_receipt.json"
               and x["concentration_facts"]["na_cl"]["expected_na_minus_cl"] == -1200 * CHARGE[x["sequence"]]
               and x["concentration_facts"]["mass_g_per_mol_expected"] == MASS_EXPECTED[x["arm"][:2]][x["sequence"]] for x in runs)
       and {a: cand["launch_records"][a]["dry_check_only"] for a in cand["programs"]} == {a: lr[a]["dry_check_only"] for a in lr}
       and calt["arm_node"] == alt and calt["arm_node_is_default"] is False and calt["programs"]["M2_PENTA8H_G6_HIGH_B"]["n_runs"] == 5
       and calt["programs"]["M3_PENTA8H_G1_HIGH_A"]["host"] == HOSTS["xb1n"] and calt["programs"]["M3_PENTA8H_G1_HIGH_A"]["node"] == "xb1n"
       and calt["excluded_not_bound"] == {"M2_PENTA8H_G6_HIGH_B": {"SWFDS_r6": "B3_RUN_TECHNICAL_FAIL"}})
    ok("probe_text_reports_niceness", '"niceness":os.nice(0)' in PROBE)
    # transport wiring: stub ssh that runs the REAL probe text through the REAL low-priority command (no network); the program key is an arm
    td = Path(tempfile.mkdtemp(prefix="penta8h_payload_selftest_", dir=tmp_root)); stub = td / "stub_ssh.py"; stub.write_text(_STUB_SSH)
    fake = td / "fakemods" / "MDAnalysis" / "lib" / "formats"; fake.mkdir(parents=True)
    (td / "fakemods" / "MDAnalysis" / "__init__.py").write_text("__version__ = 'stub'\n")
    (td / "fakemods" / "MDAnalysis" / "lib" / "__init__.py").write_text(""); (fake / "__init__.py").write_text("")
    (fake / "libmdaxdr.py").write_text("class XTCFile:\n    pass\n")
    os.environ["PYTHONPATH"] = str(td / "fakemods"); os.environ["P3_REMOTE_PYBIN"] = _py.split()[-3]
    saved = (globals()["SSH"], globals()["MUX"]); globals()["SSH"] = [sys.executable, "-B", str(stub)]; globals()["MUX"] = False
    key = "M3_PENTA8H_G4_HIGH_B"
    try:
        for mode, want in (("probefail", "exit_no_claim"), ("ok", "complete")):
            d = td / mode; d.mkdir(); prog = d / f"remote_program_{key}.py"; text = "# stub\n" + PLACEHOLDER + "\n"; prog.write_text(text)
            (d / "candidate.json").write_text(json.dumps({"programs": {key: {"path": str(prog), "sha256": hashlib.sha256(text.encode()).hexdigest(),
                                                                             "alias": f"stub-{mode}", "host": "stub-host", "n_runs": 1}}}))
            buf = io.StringIO()
            try:
                with contextlib.redirect_stdout(buf): execute(key, sha(d / "candidate.json"), outdir=d)
                got = "complete"
            except SystemExit as exc: got = "exit_no_claim" if not os.path.lexists(d / f"executed_{key}.claim") else f"exit_{exc.code}"
            assert got == want, (mode, got)
        assert (td / "ok" / f"readout_{key}.jsonl").exists() and (td / "ok" / f"executed_{key}.claim").exists()
    finally:
        globals()["SSH"], globals()["MUX"] = saved
    ok("transport_probe_fail_no_claim_and_complete_with_arm_key", True)
    print(json.dumps({"self_test": "PASS", "n_checks": len(checks), "checks": checks}, ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--render", action="store_true"); ap.add_argument("--note")
    ap.add_argument("--execute", choices=ARMS); ap.add_argument("--adopted-sha"); ap.add_argument("--dry-check", choices=ARMS)
    ap.add_argument("--self-test", action="store_true"); ap.add_argument("--tmp")
    ap.add_argument("--exclude", help="JSON file: arm -> {run: quoted upstream status} for runs without a PASS receipt")
    ap.add_argument("--arm-node", help="JSON file: arm -> node of the actual deployment (all twelve arms; default PRODUCTION_CONFIG §5)")
    ap.add_argument("--only", help="comma-separated run names for a first-wave dry check")
    a = ap.parse_args()
    arm_node = json.loads(Path(a.arm_node).read_text(encoding="utf-8")) if a.arm_node else None
    if a.self_test:
        import tempfile; self_test(a.tmp or tempfile.gettempdir())
    elif a.dry_check:
        if arm_node is not None: set_arm_node(arm_node)
        ex = json.loads(Path(a.exclude).read_text(encoding="utf-8")).get(a.dry_check) if a.exclude else None
        sys.stdout.write(build(a.dry_check, bindings(a.dry_check, ex, a.only.split(",") if a.only else None), {}, dry=True))
    elif a.render:
        assert a.note, "--note required"
        render(a.note, excluded=json.loads(Path(a.exclude).read_text(encoding="utf-8")) if a.exclude else None, arm_node=arm_node)
    elif a.execute:
        assert a.adopted_sha, "explicit adopted candidate sha required"; execute(a.execute, a.adopted_sha)
    else: ap.print_help()
