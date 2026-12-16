"""Judge and tables for the first heptapeptide round (hepta3), reading frame v2, 2026-10-04. Implements §3-§5 of
paper2_heptapeptide_first_round_preread_note_2026-10-04.md (NOTE_SHA '__NOTE_SHA__' until final; written from the v2 draft paper2_heptapeptide_first_round_preread_note_draft_v2_2026-10-04.md)
and nothing else: no test, no threshold, no p value, no gate, no label across windows. Input: the readouts of
second_paper_hepta3_readout_payload_20261004_final.py (PAYLOAD_SHA '__PAYLOAD_SHA__' until final) and its candidate. Build refuses while
either sha is a placeholder; paper2_derived/HEPTA3_source_20261004/readout/finalize_hepta3_judge.py replaces exactly those two lines into a new
_final file. Derived by explicit replacement (readout/derive_hepta3_tables_v2.py) from second_paper_hepta3_tables_20261004.py (e4844dfa...,
v1 frame with the tripeptide layer as main; not modified): readout loading, missing codes, holds, the re-derivation and cross-checks of the
two frozen layers, the TPR check receipts, the run receipt copies and the companion tables are v1's. The reading frame is the user's 10-04f
(§3, §4): the heptapeptides are compared within themselves first, the pentapeptide layer is the main transfer reference, the tripeptide
layer the whole-process reference.

Per model (M2, M3) x window (main 0.5-299.5 ns primary; late 300.5-599.5 ns reported separately) x reference (SSKFFSS, SSFFKSS) x quantity
(O, d, U = aromatic partner degree, A = residue contact degree); focus SSFKFSS; C7 = mean(SSFKFSS) - mean(ref) per batch (A r1-r3, B r4-r6)
and pooled 6 v 6; C5 = SFKFS - SKFFS / SFFKS (penta3 A / B) and C3 = FKF - KFF / FFK (B3 / B4) from the pinned tables. Batches of different
lengths are not paired, and equal batch names are not paired samples:
  - within the heptapeptides first (no reference): per batch strict range separation at full precision -> SSFKFSS higher / lower (d: longer /
    shorter) (range separated) or unresolved (ranges overlap); cross-batch both batches <word> or the batch pair;
  - main transfer layer = pentapeptide direction (re-derived; asserted equal to PENTA_DIR and, row by row, to the note): per batch
    same-direction range separated / reverse range separated / unresolved, cross-batch names as penta3; no pentapeptide direction (M2 O vs SSFFKSS) -> no pentapeptide direction, the cell
    reported against the tripeptide direction only;
  - whole-process layer = tripeptide direction (= penta3 judge REF_DIR): the same categories tagged ·tripeptide direction (A, U also ·post-hoc direction); no
    tripeptide direction (M3 U vs SSKFFSS) -> no tripeptide direction;
  - derived label (note §4.4), defined before data, description only, never a gate: pentapeptide relation continues / returns to tripeptide direction / reverse to pentapeptide / unresolved /
    not evaluable; the cell without a pentapeptide direction: same direction as tripeptide (no pentapeptide direction) / reverse to tripeptide (no pentapeptide direction) / unresolved / not evaluable;
  - magnitudes (note §4.5): C3, C5, C7 (batches, pooled); C5 - C3, C7 - C5, C7 - C3 (pooled, unpaired, always reported); batch scales s3,
    s5, s7; the batch-value resolution of each shift (both batch C of the later length strictly above / below both of the earlier, else
    shift unresolved); |C7| - |C5| and |C7| - |C3| only where that layer has a direction and the pooled values share a non-zero sign (larger / smaller);
  - model level: the four main-window O, d labels listed (late beside); no joint sentence;
  - embedding-shift check (note §4.6; pre-declared description, not a test): sign of C7 - C5 against C5 - C3 per cell with both
    resolutions, counted per window over 16 cells; the post-hoc G1 / G4 pattern with its denominators is disclosed in the output;
  - companions: per-run and per-block tables; batch offsets; level shifts (hepta - penta, hepta - tri; confounder label = note §4.5);
    concentration per run x window (c, 2c, 7c, 19c, c*M/1000 g/L with M from passing production TPR check receipts, NA / CL from local
    copies of the readout-bound run receipts, equivalent cubic edge, residue 7c beside the tripeptide high package residue 3c) and per length
    (tripeptide low, pentapeptide, heptapeptide: c, aromatic residues 2c, residues, beads, mass, composition): a fixed molecular
    concentration design, reported quantity by quantity, never as one 'same' or 'higher' concentration.
Missing codes TECHNICAL_STOP / NOT_READ (upstream cause quoted) / SUPPORT_INSUFFICIENT (O, run x window) and RELEASE_HOLD (600 ns QC A9;
a node's transport anomaly) as penta3, four nodes with one batch each, propagated to every category, label, resolution, magnitude, scale,
the embedding check, level shifts, batch offsets and both concentration tables. Never filled with 0, never re-judged on fewer runs.

  --build --readout NODE=FILE ... --candidate F --out NEW_DIR [--allow-incomplete] [--tpr-check F ...] [--receipts DIR ...]
  --check-note FILE      the §4.3 row check of a note text against the re-derived layers (e.g. the final note before NOTE_SHA is filled)
  --self-test [--tmp DIR]
"""
from __future__ import annotations
import argparse, csv, datetime, hashlib, io, json, math, os, re, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
D2 = HERE / "paper2_derived"
NOTE = HERE / "paper2_heptapeptide_first_round_preread_note_2026-10-04.md"
NOTE_SHA = "f5f310469d3098e7b618586e963d9bfdea7409932f53921c02c85c67d900d8df"                                    # filled once the note is final; build refuses until then
PAYLOAD = HERE / "second_paper_hepta3_readout_payload_20261004_final.py"
PAYLOAD_SHA = "b7865e9a350a07e71964a0a9ddcd78d73c85ae8ace8597a76dc59f671406fffd"                              # the _final payload carrying the final NOTE_SHA; build refuses until filled
DRAFT_NOTE = HERE / "paper2_heptapeptide_first_round_preread_note_draft_v2_2026-10-04.md"   # self-test only (same §4.3 rows as the final)
DRAFT_SHA = "e6a4adc8cca20b8c7ac7a79b1796c3bd3d0836e1f94c9aaba3bafbabeff91b79"
TRI_TABLE = D2 / "LOW_B34_full_table_20260928.tsv"
P3R = D2 / "PENTA3_READOUT_20261002"
P3T = P3R / "tables"
P3_RUNS, P3_CELLS, P3_LEVEL, P3_OFFSETS = (P3T / f"penta3_{n}.tsv" for n in ("runs", "cells", "level_shifts", "batch_offsets"))
P3_READOUTS = (("M2", P3R / "readout_m2.1.jsonl"), ("M2", P3R / "readout_bj2.jsonl"), ("M3", P3R / "readout_m3.jsonl"))
LOW_RESULT = HERE / "paper2_low_concentration_readout_2026-09-28.md"
M3B2_RESULT = HERE / "paper2_M3-B2_test_results_2026-09-27.md"
TPR_CHECKER = D2 / "HEPTA3_source_20261004" / "bin" / "hepta3_tpr_check.py"
PINS = {TRI_TABLE: "3c129e97d8e5bcaaaf255adcb5aa926006ce9f86d5ec086c69cd826ec5d51848",
        P3_RUNS: "d29f1b5608feddb3fd101483ece07c837a8f4ecacfb213a46f25ec85558651d7",
        P3_CELLS: "82e5ae065176d0d8f0c524eab56f4fcf325e678edc4bf410869e7286efbedb4e",
        P3_LEVEL: "448c452db2b652eee20fc9bf8bde5cd9941f4f1a23a35a1821052ccefef38b3e",
        P3_OFFSETS: "7185cada10485de8e253ba10050e2611d93d1f3a0c0129277ffd301ebc22ceba",
        P3_READOUTS[0][1]: "6b173d51e50e47c162ac43ae0b2165896af64f5fd146bca0eaf56377dfa56105",
        P3_READOUTS[1][1]: "cd84c136afff956f65b223a9a527e48419bd377afff2b0ef6ca397881c5cea1a",
        P3_READOUTS[2][1]: "c6b54a8455df8a64c8495d0ff9012c852c52720b4952f805dc01720cb5f1686e",
        LOW_RESULT: "912d53d4ad59488446a13f254f704c448babf9cba8e2ac6d135ff2c0c1ae203f",
        M3B2_RESULT: "741fc9536bf7798b9ff77bab8fa2bb0dae25d9718e3ada097b3cefe64aa75e8d",
        TPR_CHECKER: "03989906eefa95abbf8a89a9f572cf5479af61cd12fe40eb0927e1ce829b7a19"}
NODES = ("m2.1", "bj2", "xb1n", "xb3n")                     # H3/PRODUCTION_CONFIG.md :167-170; one batch per node (note §5)
NODE_ARM = {"m2.1": "M2_HEPTA3_LOW_A", "bj2": "M2_HEPTA3_LOW_B", "xb1n": "M3_HEPTA3_LOW_A", "xb3n": "M3_HEPTA3_LOW_B"}
NODE_MODEL = {"m2.1": "M2", "bj2": "M2", "xb1n": "M3", "xb3n": "M3"}
MODELS = ("M2", "M3")
SEQS = ("SSKFFSS", "SSFKFSS", "SSFFKSS"); FOCAL = "SSFKFSS"; REFS = ("SSKFFSS", "SSFFKSS")
PENTA = {"SSKFFSS": "SKFFS", "SSFKFSS": "SFKFS", "SSFFKSS": "SFFKS"}
CORE = {"SSKFFSS": "KFF", "SSFKFSS": "FKF", "SSFFKSS": "FFK"}
BATCHES = {"A": ("r1", "r2", "r3"), "B": ("r4", "r5", "r6")}
TRI_BATCHES = {"B3": ("s7", "s8", "s9"), "B4": ("s10", "s11", "s12")}
WINDOWS = {"main": (0.5, 299.5), "late": (300.5, 599.5)}
QUANT = {"O": "O_mean_covered_peptides", "d": "distance_mean_nm", "U": "aromatic_partner_degree_all_peptides", "A": "residue_contact_degree_all_peptides"}
TRI_COL = {"O": "O", "d": "d_mean_nm", "U": "aromatic_partner_degree", "A": "A_residue_contact_degree"}
P3_COL = {"O": "O", "d": "d_mean_nm", "U": "U", "A": "A"}
SOURCE_TRI = {"O": "09-10 prespecified (retained in both windows at low concentration)", "d": "09-10 prespecified (retained in both windows at low concentration)", "U": "09-28 readout, post-hoc description in the 09-29 cross-layer side-by-side comparison",
              "A": "09-28 readout, post-hoc description in the 09-29 cross-layer side-by-side comparison"}
SOURCE_PENTA = "10-04 pentapeptide readout (pentapeptide results :43–81), seen before this note was finalized"
# frozen layer directions of SSFKFSS - ref (note §4.3: penta = main transfer layer, tri = whole-process layer); None = no direction in that
# layer; re-derived and asserted at every build
TRI_DIR = {("M2", "O"): {"SSKFFSS": "below", "SSFFKSS": "below"}, ("M2", "d"): {"SSKFFSS": "above", "SSFFKSS": "above"},
           ("M2", "U"): {"SSKFFSS": "above", "SSFFKSS": "above"}, ("M2", "A"): {"SSKFFSS": "below", "SSFFKSS": "below"},
           ("M3", "O"): {"SSKFFSS": "above", "SSFFKSS": "above"}, ("M3", "d"): {"SSKFFSS": "below", "SSFFKSS": "below"},
           ("M3", "U"): {"SSKFFSS": None, "SSFFKSS": "above"}, ("M3", "A"): {"SSKFFSS": "above", "SSFFKSS": "above"}}
PENTA_DIR = {("M2", "O"): {"SSKFFSS": "above", "SSFFKSS": None}, ("M2", "d"): {"SSKFFSS": "above", "SSFFKSS": "above"},
             ("M2", "U"): {"SSKFFSS": "above", "SSFFKSS": "above"}, ("M2", "A"): {"SSKFFSS": "above", "SSFFKSS": "above"},
             ("M3", "O"): {"SSKFFSS": "above", "SSFFKSS": "above"}, ("M3", "d"): {"SSKFFSS": "below", "SSFFKSS": "below"},
             ("M3", "U"): {"SSKFFSS": "above", "SSFFKSS": "above"}, ("M3", "A"): {"SSKFFSS": "above", "SSFFKSS": "above"}}
RELATION_COUNTS = {"both layers same direction": 11, "both layers opposite direction": 3, "tripeptide layer only": 1, "pentapeptide layer only": 1}
E_ITP = {"SSKFFSS": "d6a4fe6be6b76fc83ba92aead64de3fc668cf4d5b092ea414faf0a18e9167961",
         "SSFKFSS": "e3599a84bc7dcb8d420f442e57cc10727c976970437bd5d1d7be1a497cef2330",
         "SSFFKSS": "22621cfdac15a23b838bad17741a3cc19619642de013d03bbd9ac6a080ce920d"}   # 10-03 E adapted-M3 PEP_0.itp (H3 config :133-135)
M2_ITP_PREDICTED = {"SSKFFSS": "4ce7f6f95003468a3368d8321ab9b5bd0019a20ef4e5945dc61f3e95a099872b",
                    "SSFKFSS": "0590c16f9e8205ec28b1ad36f5ef2138233b07c4ff452c541b96f980993a900d",
                    "SSFFKSS": "7cb6a28504f37cfb63a279d4c013ac9f4d1a2f2af23816981d936627af3bed03"}   # H3 config :124-126 (fact only; checked at TPR (i))
N_PEP, BEADS, RESIDUES, AROMATIC = 600, 19, 7, 2
AVOGADRO_NM3 = 0.602214076
MASS_EXPECTED = {"M2": 1206.0, "M3": 1080.0}
TPR_SCHEMA, TPR_PASS = "second-paper-hepta3-tpr-check-receipt-v0.1", "HEPTA3_TPR_CHECK_PASS"
NA_NAMES, CL_NAMES = ("NA", "NA+"), ("CL", "CL-")
# tripeptide high package (note §3): c per model, the cited line must still carry these tokens
TRI_HIGH = {"M2": {"c_mM": (276.0, 299.0), "approx": True, "file": LOW_RESULT, "line": 378, "tokens": ("276", "299"),
                   "cite": "paper2_low_concentration_readout_2026-09-28.md:378(approx. 276 / 299 mM)"},
            "M3": {"c_mM": (318.2, 324.5), "approx": False, "file": M3B2_RESULT, "line": 27, "tokens": ("318.2", "324.5"),
                   "cite": "paper2_M3-B2_test_results_2026-09-27.md:27(318.2–324.5 mM)"}}
# per-length facts (note §3, §4.5): residues and beads per peptide; per-peptide masses of the penta / tri rows from the note's level-shift
# label (the penta one also checked against penta3_runs.tsv); the hepta mass comes from passing production TPR check receipts only
LENGTH_FACTS = {"tri": {"residues": 3, "beads": 11}, "penta": {"residues": 5, "beads": 15}, "hepta": {"residues": RESIDUES, "beads": BEADS}}
MASS_LENGTH = {"tri": {"M2": 630.0, "M3": 648.0}, "penta": {"M2": 918.0, "M3": 864.0}}
CAT_ZH = {"same_direction_separated": "same-direction range separated", "reverse_separated": "reverse range separated", "unresolved": "unresolved"}
WITHIN_WORDS = {"O": ("higher", "lower"), "d": ("longer", "shorter"), "U": ("higher", "lower"), "A": ("higher", "lower")}
POSTHOC = {"A", "U"}; POSTHOC_TAG = "·post-hoc direction"; TRI_TAG = "·tripeptide direction"
NO_PENTA, NO_TRI = "no pentapeptide direction (reported against the tripeptide direction only)", "no tripeptide direction"
LABEL_CONT, LABEL_BACK, LABEL_REV = "pentapeptide relation continues", "returns to tripeptide direction", "reverse to pentapeptide"
LABEL_TRI_SAME, LABEL_TRI_REV = "same direction as tripeptide (no pentapeptide direction)", "reverse to tripeptide (no pentapeptide direction)"
UNRESOLVED, NOT_EVALUABLE, UNJUDGEABLE = "unresolved", "not evaluable", "cannot be judged"
LABELS = (LABEL_CONT, LABEL_BACK, LABEL_REV, LABEL_TRI_SAME, LABEL_TRI_REV, UNRESOLVED, NOT_EVALUABLE)
MODEL_LEVEL = "the derived labels and the tripeptide-layer cross-batch names of the four primary-window O, d cells are listed cell by cell, late window alongside; no joint sentence, no conclusion from the number of cells"
LEVEL_NOTE = ("unpaired; confounded with differences in length, mass per peptide (M2 1206 / 918 / 630, M3 1080 / 864 / 648 g/mol, for hepta- / penta- / tripeptide in that order), number of beads (19 / 15 / 11), S content (4/7, 2/5, 0), "
              "E bonds (9 / 5 / 0), direct bonds between F backbone beads and S backbone beads of the charged termini (heptapeptide 3/2/3, pentapeptide 4/4/4) and residue concentration (7c / 5c / 3c); "
              "M3 additionally differs in the number of scFix terms (dihedral / angle: 6/12, 4/8, 2/4) and in phase")
EMBED_DENOM = "8 = 2 models × 4 readouts (O, d, U, A); each cell pools three values (G1 vs SKFFS, G1 vs SFFKS, G4 vs SKWWS), counted as same sign only when all three have the same sign"
EMBED_DISCLOSURE = ("Pre-declared descriptive check, not a test (note §4.6). Before this was finalized the executor had seen the signs of C5 − C3 (pooled value) for the two G1 references and the one G4 reference"
                    " (H3/readout/run_log.txt:38–55; G4 = SWKWS − SKWWS, taking dC_pooled_unpaired from pentag4_cells.tsv): " + EMBED_DENOM + "; primary window 7/8, "
                    "exception M2 U (G1 +0.660 / +0.457, G4 −0.0152; |−0.0152| is smaller than the G4 tripeptide batch scale 0.0272 and larger than the G4 pentapeptide batch scale 0.0095, batch-value ranges overlap, "
                    "i.e. shift unresolved), late window 8/8; O, d only: the 12 values (3 references × 2 models × 2 readouts) all have the same sign within each (model, readout) cell, in both windows. These values share trajectories "
                    "(the two G1 references use the same set of SFKFS and FKF runs) and the readouts are correlated (the four readouts are taken from the same frames); they are not independent verification. This table looks, on the new data only, at the sign relation between the pentapeptide → heptapeptide step and the previous"
                    " step, with the batch-value resolution of the two steps side by side in each row; same sign is not written as continuation, opposite sign is not written as reversal, shift unresolved is not written as stopping at the pentapeptide; no threshold, no p value, no conclusion drawn from counts.")
CONC_STATEMENT = ("Design with a fixed molecular peptide concentration (600 peptides per box): two aromatic residues per sequence, so the aromatic-residue concentration is about 2c, approximately the same; residue, bead and mass concentrations differ and are reported quantity by quantity "
                  "(note §3). Placing heptapeptide 7c beside tripeptide high-concentration package 3c is only a comparison of residue concentration; it is not grounds for saying that heptapeptide low concentration is overall more concentrated than tripeptide high concentration.")
REQUIRED_NOTE_STRINGS = LABELS + (POSTHOC_TAG, TRI_TAG, NO_PENTA, NO_TRI, "SSFKFSS higher (range separated)", "SSFKFSS lower (range separated)", "unresolved (ranges overlap)",
                                  "shift unresolved (batch values overlap)", LEVEL_NOTE, EMBED_DENOM)
BINDING_STOP_RUN = re.compile(r"binding_stop_before_any_decode:([A-Z]+_r\d+):")


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mean(v): return math.fsum(v) / len(v)


def require(cond, msg):
    if not cond: raise ValueError(msg)


def check_pins(pins=None):
    for p, h in (pins or PINS).items(): require(sha(p) == h, "pinned_source_drifted:" + str(p))
    for m, t in TRI_HIGH.items():
        line = Path(t["file"]).read_text(encoding="utf-8").splitlines()[t["line"] - 1]
        require(all(x in line for x in t["tokens"]), "tri_high_concentration_citation_ne:" + m)


def check_final():
    require(NOTE_SHA != "__NOTE_SHA__" and PAYLOAD_SHA != "__PAYLOAD_SHA__", "note_or_payload_not_final")
    require(sha(NOTE) == NOTE_SHA and sha(PAYLOAD) == PAYLOAD_SHA, "note_or_payload_sha_ne_pin")


def sep(f, g):
    if min(f) > max(g): return "above"
    if max(f) < min(g): return "below"
    return "overlap"


# ---------------------------------------------------------------- frozen reference layers (re-derived from the pinned tables)
def _tsv(path):
    with open(path, encoding="utf-8", newline="") as fh: return list(csv.DictReader(fh, delimiter="\t"))


def tri_runs():
    out = {}
    for q in _tsv(TRI_TABLE):
        if q["sequence"] in ("KFF", "FKF", "FFK") and q["block"] == "run":
            k = (q["model"].upper(), q["sequence"], q["batch"], q["replicate"], q["window"]); require(k not in out, "tri_duplicate:" + str(k)); out[k] = q
    require(len(out) == 72, "tri_table_G1_runs_ne_72:%d" % len(out))
    return out


def penta_table():
    out = {}
    for q in _tsv(P3_RUNS):
        k = (q["model"], q["sequence"], q["replicate"], q["window"]); require(q["unit"] == "run" and k not in out, "penta3_runs_row:" + str(k)); out[k] = q
    require(len(out) == 72, "penta3_runs_ne_72:%d" % len(out))
    return out


def penta_full():
    out = {}
    for model, path in P3_READOUTS:
        for line in path.read_text(encoding="utf-8").splitlines():
            e = json.loads(line)
            if e.get("event") != "RUN_READOUT_COMPLETE": continue
            r = e["result"]
            for w in WINDOWS:
                k = (model, r["sequence"], r["replicate"], w); require(k not in out, "penta3_readout_duplicate:" + str(k)); out[k] = r["layers"][w]["run_mean"]
    require(len(out) == 72, "penta3_readouts_ne_72:%d" % len(out))
    return out


def _layer(get, fseq, rseq, batches):
    out = {"batches": {}}
    for b, reps in batches.items():
        f = [get(fseq, b, r) for r in reps]; g = [get(rseq, b, r) for r in reps]
        out["batches"][b] = {"C": mean(f) - mean(g), "separation": sep(f, g)}
    allr = [(b, r) for b, reps in batches.items() for r in reps]
    out["pooled"] = mean([get(fseq, b, r) for b, r in allr]) - mean([get(rseq, b, r) for b, r in allr])
    b1, b2 = batches; out["scale"] = abs(out["batches"][b1]["C"] - out["batches"][b2]["C"])
    return out


def tri_layer(tr, model, ref, w, q):
    return _layer(lambda s, b, r: float(tr[(model, s, b, r, w)][TRI_COL[q]]), "FKF", CORE[ref], TRI_BATCHES)


def penta_layer(pt, model, ref, w, q, full=None):
    get = (lambda s, b, r: float(pt[(model, s, r, w)][P3_COL[q]])) if full is None else (lambda s, b, r: float(full[(model, s, r, w)][QUANT[q]]))
    return _layer(get, "SFKFS", PENTA[ref], BATCHES)


def _direction(per_window):
    seps = {x["separation"] for L in per_window.values() for x in L["batches"].values()}
    return seps.pop() if len(seps) == 1 and "overlap" not in seps else None


def relation(t, p):
    if t is not None and p is not None: return "both layers same direction" if t == p else "both layers opposite direction"
    if t is not None: return "tripeptide layer only"
    if p is not None: return "pentapeptide layer only"
    return "neither layer has a direction"


def reference_layers():
    """Both layers per (model, quantity, reference) with per-window batch contrasts, separations, pooled C, batch scale and dC1; plus the
    tripeptide and pentapeptide per-sequence bases of the level shifts and batch offsets. Every cross-check refuses on mismatch."""
    tr, pt, full = tri_runs(), penta_table(), penta_full()
    cells_p3 = {(q["model"], q["window"], q["reference"], q["quantity"]): q for q in _tsv(P3_CELLS)}
    require(len(cells_p3) == 32, "penta3_cells_ne_32")
    layers, n_cells = {}, 0
    for m in MODELS:
        for q in QUANT:
            for ref in REFS:
                T = {w: tri_layer(tr, m, ref, w, q) for w in WINDOWS}
                P = {w: penta_layer(pt, m, ref, w, q) for w in WINDOWS}
                PF = {w: penta_layer(pt, m, ref, w, q, full) for w in WINDOWS}
                basis = TRI_DIR[(m, q)][ref]
                for w in WINDOWS:
                    c = cells_p3[(m, w, PENTA[ref], q)]
                    for col, v in (("C_penta_A", PF[w]["batches"]["A"]["C"]), ("C_penta_B", PF[w]["batches"]["B"]["C"]), ("C_penta_pooled", PF[w]["pooled"]),
                                   ("C_tri_B3", T[w]["batches"]["B3"]["C"]), ("C_tri_B4", T[w]["batches"]["B4"]["C"]), ("C_tri_pooled", T[w]["pooled"])):
                        require("%.6f" % v == c[col], f"penta3_cells_ne_rederived:{m}:{w}:{ref}:{q}:{col}")
                    for b in BATCHES:
                        x, y = P[w]["batches"][b], PF[w]["batches"][b]
                        require(x["separation"] == y["separation"] and "%+.4f" % x["C"] == "%+.4f" % y["C"], f"penta_table_ne_full_precision:{m}:{w}:{ref}:{q}:{b}")
                        if basis is not None:
                            s = y["separation"]; cat = "unresolved" if s == "overlap" else ("same_direction_separated" if s == basis else "reverse_separated")
                            require(c["category_" + b].startswith(CAT_ZH[cat]), f"penta3_category_ne_rederived:{m}:{w}:{ref}:{q}:{b}")
                    require("%+.4f" % P[w]["pooled"] == "%+.4f" % PF[w]["pooled"], f"penta_pooled_table_ne_full:{m}:{w}:{ref}:{q}")
                    n_cells += 1
                t, p = _direction(T), _direction(P)
                require(p == _direction(PF), f"penta_direction_table_ne_full:{m}:{q}:{ref}")
                layers[(m, q, ref)] = {"tri_dir": t, "penta_dir": p, "relation": relation(t, p), "tri": T, "penta": P,
                                       "dC1": {w: P[w]["pooled"] - T[w]["pooled"] for w in WINDOWS}}
    require({k: {r: layers[(k[0], k[1], r)]["tri_dir"] for r in REFS} for k in TRI_DIR} == TRI_DIR, "tri_directions_ne_frozen_constant")
    require({k: {r: layers[(k[0], k[1], r)]["penta_dir"] for r in REFS} for k in PENTA_DIR} == PENTA_DIR, "penta_directions_ne_frozen_constant")
    rel = [L["relation"] for L in layers.values()]
    require({k: rel.count(k) for k in RELATION_COUNTS} == RELATION_COUNTS and len(rel) == 16, "layer_relation_counts_ne_note")
    # per-sequence bases (pooled six runs; batch offsets) == the pinned penta3 tables
    lv = {(q["model"], q["window"], q["sequence"], q["quantity"]): q for q in _tsv(P3_LEVEL)}
    off = {(q["model"], q["window"], q["sequence"], q["quantity"]): q for q in _tsv(P3_OFFSETS)}
    bases = {}
    for m in MODELS:
        for w in WINDOWS:
            for hs in SEQS:
                for q in QUANT:
                    ps, ts = PENTA[hs], CORE[hs]
                    pa = [float(pt[(m, ps, r, w)][P3_COL[q]]) for r in BATCHES["A"]]; pb = [float(pt[(m, ps, r, w)][P3_COL[q]]) for r in BATCHES["B"]]
                    ta = [float(tr[(m, ts, "B3", r, w)][TRI_COL[q]]) for r in TRI_BATCHES["B3"]]; tb = [float(tr[(m, ts, "B4", r, w)][TRI_COL[q]]) for r in TRI_BATCHES["B4"]]
                    x = {"penta_mean": mean(pa + pb), "tri_mean": mean(ta + tb), "penta_offset": mean(pb) - mean(pa), "tri_offset": mean(tb) - mean(ta)}
                    a, o = lv[(m, w, ps, q)], off[(m, w, ps, q)]
                    require(abs(float(a["penta_mean_six_runs"]) - x["penta_mean"]) < 2e-6 and "%.6f" % x["tri_mean"] == a["tri_mean_six_runs"]
                            and abs(float(o["penta_batch_offset_B_minus_A"]) - x["penta_offset"]) < 2e-6 and "%.6f" % x["tri_offset"] == o["tri_batch_offset_B4_minus_B3"],
                            f"penta3_level_or_offset_ne_rederived:{m}:{w}:{hs}:{q}")
                    bases[(m, w, hs, q)] = x
    return layers, bases, {"penta3_cells_rechecked": n_cells, "level_and_offset_bases_rechecked": len(bases)}


# ---------------------------------------------------------------- the note's frozen rows (§4.2), checked at the printed precision
NUM_CELL = re.compile(r"([+−-])(\d+\.\d+)\((\+|−|overlap)\)")
NUM = re.compile(r"([+−-])(\d+\.\d+)")
SYM = {"above": "+", "below": "−", "overlap": "overlap"}


def _word(q, d):
    if d is None: return "no direction"
    return {"above": "longer", "below": "shorter"}[d] if q == "d" else {"above": "higher", "below": "lower"}[d]


def _eq(v, sg, digits): return ("%+." + str(len(digits.split(".")[1])) + "f") % v == ("-" if sg in "−-" else "+") + digits


UNUM = re.compile(r"(\d+\.\d+)")


def resolution(later, earlier):
    """Batch-value resolution of a shift between two lengths (note §4.5; unpaired, two batch values against two, description only): 'above'
    when both batch C of the later length are strictly above both of the earlier, 'below' when strictly below, else 'overlap'; None when a
    batch value is missing. Signed C, not |C|."""
    if later is None or earlier is None or None in later or None in earlier: return None
    if min(later) > max(earlier): return "above"
    if max(later) < min(earlier): return "below"
    return "overlap"


def resolution_zh(r, a, b):
    if r is None: return UNJUDGEABLE
    return {"above": f"{a} above {b} (batch values separated)", "below": f"{a} below {b} (batch values separated)", "overlap": f"{a}−{b} shift unresolved (batch values overlap)"}[r]


def check_note_text(text, layers):
    """Each (model, quantity, reference) has exactly one direction row '| M | q | ref |' (10 columns: pentapeptide direction word in column 4,
    tripeptide direction word in column 7, layer relation in column 10; 8 value cells penta main A, B, penta late A, B, tri main B3, B4, tri
    late B3, B4 equal at the printed digits, with the re-derived range symbol) and exactly one pooled row '| pooled | M | q | ref |' (10 columns;
    per window C3 / C5 / C5 - C3, the batch scales s3 / s5 and the batch-value resolution word of C5 against C3); the label names, tags,
    category words, the level-shift label and the denominator sentence of the embedding disclosure are present verbatim. Any mismatch refuses."""
    lines = text.splitlines()
    for (m, q, ref), L in layers.items():
        rows = [x for x in lines if x.startswith(f"| {m} | {q} | {ref} |")]
        require(len(rows) == 1, f"note_direction_row_not_unique:{m}:{q}:{ref}")
        cols = [c.strip() for c in rows[0].strip().strip("|").split("|")]
        require(len(cols) == 10 and cols[3] == _word(q, L["penta_dir"]) and cols[6] == _word(q, L["tri_dir"]) and cols[9] == L["relation"],
                f"note_layer_words_ne:{m}:{q}:{ref}")
        want = [(L[k][w]["batches"][b]["C"], L[k][w]["batches"][b]["separation"]) for k, bs in (("penta", BATCHES), ("tri", TRI_BATCHES)) for w in WINDOWS for b in bs]
        cells = NUM_CELL.findall(rows[0]); require(len(cells) == 8, f"note_direction_cells_ne_8:{m}:{q}:{ref}")
        for (sg, dg, sy), (v, s) in zip(cells, want): require(_eq(v, sg, dg) and SYM[s] == sy, f"note_value_ne_rederived:{m}:{q}:{ref}")
        prow = [x for x in lines if x.startswith(f"| pooled | {m} | {q} | {ref} |")]
        require(len(prow) == 1, f"note_pooled_row_not_unique:{m}:{q}:{ref}")
        pc = [c.strip() for c in prow[0].strip().strip("|").split("|")]
        require(len(pc) == 10, f"note_pooled_columns_ne_10:{m}:{q}:{ref}")
        for w, (iv, isc, ir) in zip(WINDOWS, ((4, 5, 6), (7, 8, 9))):
            T, P = L["tri"][w], L["penta"][w]
            nums = NUM.findall(pc[iv]); require(len(nums) == 3, f"note_pooled_numbers_ne_3:{m}:{q}:{ref}:{w}")
            for (sg, dg), v in zip(nums, (T["pooled"], P["pooled"], L["dC1"][w])): require(_eq(v, sg, dg), f"note_pooled_value_ne_rederived:{m}:{q}:{ref}:{w}")
            sc = UNUM.findall(pc[isc]); require(len(sc) == 2 and not set("+−-") & set(pc[isc]), f"note_scales_ne_2:{m}:{q}:{ref}:{w}")
            for dg, v in zip(sc, (T["scale"], P["scale"])): require(("%." + str(len(dg.split(".")[1])) + "f") % v == dg, f"note_scale_ne_rederived:{m}:{q}:{ref}:{w}")
            r = resolution([P["batches"][b]["C"] for b in BATCHES], [T["batches"][b]["C"] for b in TRI_BATCHES])
            require(pc[ir] == resolution_zh(r, "C5", "C3"), f"note_shift_word_ne_rederived:{m}:{q}:{ref}:{w}")
    for s in REQUIRED_NOTE_STRINGS: require(s in text, "note_required_string_missing:" + s)


# ---------------------------------------------------------------- hepta readouts (penta3 loader, four nodes with one batch each)
def arm_runs(node):
    half = NODE_ARM[node][-1]
    return [f"{s}_{r}" for s in SEQS for r in BATCHES[half]]


def load_readouts(paths, cand, csha, note_sha, payload_sha, allow_incomplete=False):
    """Every node of the candidate is accounted for: read runs, excluded runs (quoted status), missing readouts, stops, holds."""
    require(cand.get("declaration", {}).get("sha256") == note_sha, "candidate_declaration_ne_note")
    require(cand.get("payload", {}).get("sha256") == payload_sha, "candidate_payload_ne_pin")
    require(set(cand.get("programs", {})) == set(NODES) and set(cand.get("runs", {})) == set(NODES), "candidate_nodes_ne_four")
    require(set(paths) <= set(NODES), "readout_node_unknown:" + ",".join(sorted(set(paths) - set(NODES))))
    runs, missing, holds, facts = {}, {}, {}, {}
    for node in NODES:
        prog = cand["programs"][node]; model = prog["model"]; want = {c["run"]: c for c in cand["runs"][node]}
        excluded = (cand.get("excluded_not_bound") or {}).get(node, {})
        require(model == NODE_MODEL[node] and all(c["arm"] == NODE_ARM[node] for c in want.values()), "candidate_node_arm_or_model_ne:" + node)
        require(not (set(want) & set(excluded)) and sorted(set(want) | set(excluded)) == sorted(arm_runs(node)) and prog["n_runs"] == len(want),
                "candidate_runs_ne_arm:" + node)
        for name, status in excluded.items():
            seq, rep = name.split("_"); missing[(model, seq, rep)] = {"run": name, "node": node, "code": "NOT_READ", "upstream_cause": status}
        path = paths.get(node); raw = Path(path).read_bytes() if path and Path(path).exists() else b""
        rows = [json.loads(x) for x in raw.decode("utf-8").splitlines()] if raw.strip() else []
        if not rows:
            require(allow_incomplete, "readout_missing_refused_without_allow_incomplete:" + node)
            for name, c in want.items():
                missing[(model, c["sequence"], c["replicate"])] = {"run": name, "node": node, "code": "NOT_READ", "upstream_cause": "readout missing (not executed or readout empty)"}
            facts[node] = {"path": str(path) if path else None, "complete": False, "n_runs_read": 0, "readout_missing": True, "status": "READOUT_MISSING"}
            continue
        ev = [e["event"] for e in rows]
        require(ev[0] == "PRE_CLAIM_PROBE" and rows[0].get("hostname") == prog["host"], "readout_head_ne:" + node)
        start = [e for e in rows if e["event"] == "READOUT_START"]
        require(len(start) == 1 and start[0].get("candidate_sha256") == csha and start[0].get("node") == node and start[0].get("host") == prog["host"]
                and start[0].get("declaration_sha256") == note_sha, "readout_start_ne_candidate_or_note:" + node)
        done = [e["result"] for e in rows if e["event"] == "RUN_READOUT_COMPLETE"]; ends = [e.get("n_runs") for e in rows if e["event"] == "ALL_COMPLETE"]
        bad = {"READOUT_STOP_NOT_PRODUCTION_FAILURE", "STREAM_CORRUPT", "LOCAL_STREAM_ERROR", "CLAIMED_NOT_STARTED"} & set(ev)
        closed = ev[-1] == "SSH_CLOSED" and rows[-1].get("returncode") == 0
        complete = not bad and closed and ends == [len(done)] and len(done) == prog["n_runs"]
        require(complete or allow_incomplete, "readout_incomplete_refused_without_allow_incomplete:" + node)
        got = set()
        for r in done:
            c = want.get(r["run"]); require(c is not None and r["run"] not in got, "result_run_ne_candidate:" + str(r.get("run")))
            require(r["sequence"] == c["sequence"] and r["replicate"] == c["replicate"] and r["arm"] == c["arm"] and r["run_id"] == c["run_id"]
                    and r["site_counts"] == [3, 3] and r.get("beads_per_peptide") == BEADS and r.get("n_molecules_actual_gro") == N_PEP,
                    "result_identity_ne:" + r["run"])
            for w, (s0, s1) in WINDOWS.items():
                lay = r["layers"][w]
                require(lay["start_ns"] == s0 and lay["end_ns"] == s1 and lay["run_mean"]["n_frames"] == 300 and len(lay["blocks"]) == 6, "layer_grid_ne:" + r["run"])
            if model == "M3": require(r["source_identity"]["itp"]["sha256"] == E_ITP[r["sequence"]], "m3_itp_not_E_topology:" + r["run"])
            got.add(r["run"]); runs[(model, r["sequence"], r["replicate"])] = r
            if not r["final_xtc_vs_GRO_qc"].get("agreement_within_0_002nm", False):
                holds.setdefault((model, r["sequence"], r["replicate"]), []).append("A9_qc_600ns")
        stop = next((e for e in rows if e["event"] == "READOUT_STOP_NOT_PRODUCTION_FAILURE"), None)
        started = {e.get("run") for e in rows if e["event"] == "RUN_START"} - got
        bind_stop = BINDING_STOP_RUN.search(stop["error"]) if stop else None
        for name, c in want.items():
            if name in got: continue
            key = (model, c["sequence"], c["replicate"])
            if stop and (name in started or (bind_stop and bind_stop.group(1) == name)):
                missing[key] = {"run": name, "node": node, "code": "TECHNICAL_STOP", "detail": stop["error"]}
            elif name in started: missing[key] = {"run": name, "node": node, "code": "NOT_READ", "upstream_cause": "transport interrupted: no completion record after RUN_START"}
            else: missing[key] = {"run": name, "node": node, "code": "NOT_READ", "upstream_cause": "read not reached" + (f" (node read stopped: {stop['error']})" if stop else "")}
        anomaly = bool(bad - {"READOUT_STOP_NOT_PRODUCTION_FAILURE"}) or not closed
        if anomaly:
            for name in got: holds.setdefault((model, want[name]["sequence"], want[name]["replicate"]), []).append("TRANSPORT_ANOMALY_CHECK_UNDER_A9")
        facts[node] = {"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "complete": complete, "n_runs_read": len(got),
                       "transport_anomaly": anomaly, "status": "TRANSPORT_ANOMALY_CHECK_UNDER_A9" if anomaly else ("COMPLETE" if complete else "INCOMPLETE"),
                       "readout_start_utc": start[0].get("utc")}
    return runs, missing, holds, facts


def value(runs, model, seq, rep, w, q):
    r = runs.get((model, seq, rep))
    if r is None: return None, None
    s = r["layers"][w]["run_mean"]
    if q == "O" and s["O_frames_with_coverage"] == 0: return None, "SUPPORT_INSUFFICIENT"
    return s[QUANT[q]], None


def collect(runs, missing, holds, model, seqs, reps, w, q):
    vals, miss, held = {}, [], set()
    for seq in seqs:
        vals[seq] = []
        for rep in reps:
            v, why = value(runs, model, seq, rep, w, q)
            if v is None: miss.append(missing.get((model, seq, rep)) or {"run": f"{seq}_{rep}", "code": why or "NOT_READ"})
            vals[seq].append(v)
            held |= set(holds.get((model, seq, rep), []))
    return vals, miss, sorted(held)


def batch_cell(runs, missing, holds, model, ref, w, q, reps):
    """One batch (or the pooled six v six): C7, the strict range separation and the within-heptapeptide word; a missing run -> codes."""
    vals, miss, held = collect(runs, missing, holds, model, (FOCAL, ref), reps, w, q)
    f, g = vals[FOCAL], vals[ref]
    if miss: return {"separation": None, "missing_codes": sorted({m["code"] for m in miss}), "missing": miss, "release_hold": held, "focus_values": f, "ref_values": g}
    s = sep(f, g)
    return {"C_hepta": mean(f) - mean(g), "separation": s, "within_zh": within_zh(q, s), "focus_values": f, "ref_values": g,
            "focus_range": [min(f), max(f)], "ref_range": [min(g), max(g)], "release_hold": held}


def within_zh(q, s):
    if s == "overlap": return "unresolved (ranges overlap)"
    hi, lo = WITHIN_WORDS[q]; return "SSFKFSS " + (hi if s == "above" else lo) + " (range separated)"


def within_cross(a, b):
    """Within the heptapeptides (note §4.2 step 1): both batches <word> when both batches separate the same way, else the batch pair."""
    name = lambda x: x["within_zh"] if x["separation"] else "/".join(x["missing_codes"])
    if a["separation"] and a["separation"] == b["separation"] and a["separation"] != "overlap": return "both batches " + a["within_zh"]
    return f"A {name(a)} / B {name(b)}"


def against(b, basis, tag):
    """One batch against a layer direction: the pentapeptide (main transfer) layer, or the tripeptide (whole-process) layer with its tag."""
    if b["separation"] is None: return {"category": None, "missing_codes": b["missing_codes"]}
    s = b["separation"]; cat = "unresolved" if s == "overlap" else ("same_direction_separated" if s == basis else "reverse_separated")
    return {"category": cat, "category_zh": CAT_ZH[cat] + (tag if cat != "unresolved" else ""), "separation": s}


def cross(a, b, tag=""):
    name = lambda x: x["category_zh"] if x["category"] else "/".join(x["missing_codes"])
    if a["category"] == b["category"] == "same_direction_separated": return "both batches same-direction range separated" + tag
    if a["category"] == b["category"] == "reverse_separated": return "both batches reverse range separated" + tag
    return f"A {name(a)} / B {name(b)}"


def derived_label(t, p, a, b):
    """Note §4.4, defined before data, description only, never a gate: relative to the pentapeptide (main transfer) direction p; the cell
    without one (M2 O vs SSFFKSS) against the tripeptide direction t only. a, b: the two batches (separation None = a batch missing)."""
    require(t is not None or p is not None, "cell_without_any_layer_direction")
    if a["separation"] is None or b["separation"] is None: return NOT_EVALUABLE
    sa, sb = a["separation"], b["separation"]
    if sa != sb or sa == "overlap": return UNRESOLVED
    if p is None: return LABEL_TRI_SAME if sa == t else LABEL_TRI_REV
    if sa == p: return LABEL_CONT
    return LABEL_BACK if t is not None and t != p else LABEL_REV


def magnitude(c, cref, has_direction):
    """|C7| - |C_ref| only where that layer has a direction and the pooled values share a non-zero sign (note §4.5)."""
    if c is None: return None, "not_computed"
    if not has_direction: return None, "no_direction_in_layer_no_comparison"
    if c != 0 and cref != 0 and (c > 0) == (cref > 0): return abs(c) - abs(cref), "same_sign"
    return None, "sign_differs_or_zero_category_only"


def size_word(x): return None if x is None else ("larger" if x > 0 else ("smaller" if x < 0 else "equal"))


def sign_relation(a, b):
    if a is None or b is None: return UNJUDGEABLE
    if a == 0 or b == 0: return "has 0"
    return "same sign" if (a > 0) == (b > 0) else "opposite sign"


def judge(runs, missing, holds, layers):
    """Note §4: within the heptapeptides first, then the pentapeptide (main transfer) layer with the derived label, then the tripeptide
    (whole-process) layer; C3 / C5 / C7, the three shifts with their batch-value resolutions, scales and |C| comparisons; embedding check."""
    cells, models, shifts = [], {}, []
    for model in MODELS:
        od = {}
        for w in WINDOWS:
            for ref in REFS:
                for q in QUANT:
                    L = layers[(model, q, ref)]; t, p = L["tri_dir"], L["penta_dir"]; P, T = L["penta"][w], L["tri"][w]
                    per = {bt: batch_cell(runs, missing, holds, model, ref, w, q, reps) for bt, reps in BATCHES.items()}
                    pooled = batch_cell(runs, missing, holds, model, ref, w, q, BATCHES["A"] + BATCHES["B"])
                    main = whole = None
                    if p is not None:
                        ma, mb = against(per["A"], p, ""), against(per["B"], p, "")
                        main = {"batch_A": ma, "batch_B": mb, "cross_batch": cross(ma, mb)}
                    if t is not None:
                        ttag = TRI_TAG + (POSTHOC_TAG if q in POSTHOC else "")
                        ta, tb = against(per["A"], t, ttag), against(per["B"], t, ttag)
                        whole = {"batch_A": ta, "batch_B": tb, "cross_batch": cross(ta, tb, ttag)}
                    c7b = [per[bt].get("C_hepta") for bt in BATCHES]; c7 = pooled.get("C_hepta")
                    c5b = [P["batches"][bt]["C"] for bt in BATCHES]; c3b = [T["batches"][bt]["C"] for bt in TRI_BATCHES]
                    c5, c3 = P["pooled"], T["pooled"]
                    res = {"C5_vs_C3": resolution(c5b, c3b), "C7_vs_C5": resolution(c7b, c5b), "C7_vs_C3": resolution(c7b, c3b)}
                    m75, r75 = magnitude(c7, c5, p is not None); m73, r73 = magnitude(c7, c3, t is not None)
                    held = sorted(set(per["A"]["release_hold"]) | set(per["B"]["release_hold"]))
                    cell = {"model": model, "window": w, "window_role": "primary" if w == "main" else "reported_separately_not_merged",
                            "reference": ref, "penta_reference": PENTA[ref], "tri_reference": CORE[ref], "quantity": q,
                            "batch_A": per["A"], "batch_B": per["B"], "within_cross_batch": within_cross(per["A"], per["B"]),
                            "penta_direction": p, "penta_direction_source": SOURCE_PENTA if p is not None else "none", "main_layer": main,
                            "derived_label": derived_label(t, p, per["A"], per["B"]),
                            "tri_direction": t, "tri_direction_source": SOURCE_TRI[q] if t is not None else "none", "whole_process_layer": whole,
                            "layer_relation": L["relation"], "pooled_companion": pooled,
                            "C7": {"A": c7b[0], "B": c7b[1], "pooled": c7}, "C5": {"A": c5b[0], "B": c5b[1], "pooled": c5},
                            "C3": {"B3": c3b[0], "B4": c3b[1], "pooled": c3},
                            "C5_minus_C3": L["dC1"][w], "C7_minus_C5": None if c7 is None else c7 - c5, "C7_minus_C3": None if c7 is None else c7 - c3,
                            "scales": {"s7_C7_A_minus_B_abs": None if None in c7b else abs(c7b[0] - c7b[1]), "s5_C5_A_minus_B_abs": P["scale"],
                                       "s3_C3_B3_minus_B4_abs": T["scale"]},
                            "resolution": res, "resolution_zh": {"C5_vs_C3": resolution_zh(res["C5_vs_C3"], "C5", "C3"),
                                                                 "C7_vs_C5": resolution_zh(res["C7_vs_C5"], "C7", "C5"),
                                                                 "C7_vs_C3": resolution_zh(res["C7_vs_C3"], "C7", "C3")},
                            "abs_C7_minus_abs_C5": m75, "magnitude_rule_penta": r75, "size_word_penta": size_word(m75),
                            "abs_C7_minus_abs_C3": m73, "magnitude_rule_tri": r73, "size_word_tri": size_word(m73),
                            "release_hold": held, "missing": pooled.get("missing", [])}
                    cells.append(cell)
                    shifts.append({"model": model, "window": w, "reference": ref, "quantity": q, "dC1_C5_minus_C3": L["dC1"][w],
                                   "dC2_C7_minus_C5": cell["C7_minus_C5"], "relation": sign_relation(L["dC1"][w], cell["C7_minus_C5"]),
                                   "resolution_C5_vs_C3": cell["resolution_zh"]["C5_vs_C3"], "resolution_C7_vs_C5": cell["resolution_zh"]["C7_vs_C5"],
                                   "release_hold": held, "missing": cell["missing"]})
                    if q in ("O", "d"): od[(w, ref, q)] = cell
        key = lambda r, q: f"{r}:{q}"
        models[model] = {"statement": MODEL_LEVEL,
                         "main_labels": {key(r, q): od[("main", r, q)]["derived_label"] for r in REFS for q in ("O", "d")},
                         "main_whole_process": {key(r, q): (od[("main", r, q)]["whole_process_layer"] or {}).get("cross_batch", NO_TRI) for r in REFS for q in ("O", "d")},
                         "late_labels_reported_beside": {key(r, q): od[("late", r, q)]["derived_label"] for r in REFS for q in ("O", "d")},
                         "release_hold": sorted({h for (w, r, q), c in od.items() if w == "main" for h in c["release_hold"]})}
    counts = {w: {k: sum(1 for s in shifts if s["window"] == w and s["relation"] == k) for k in ("same sign", "opposite sign", "has 0", UNJUDGEABLE)} for w in WINDOWS}
    for w in WINDOWS: counts[w]["cells"] = sum(counts[w].values())
    return {"cells": cells, "models": models, "embedding_shift": {"rows": shifts, "counts_per_window": counts, "disclosure": EMBED_DISCLOSURE},
            "missing": sorted(missing.values(), key=lambda m: (m.get("node", ""), m["run"])),
            "release_hold": {f"{k[0]}:{k[1]}_{k[2]}": v for k, v in sorted(holds.items())}}


# ---------------------------------------------------------------- concentration inputs (TPR check receipts; local run-receipt copies)
def load_tpr_checks(paths):
    """Per pipeline the per-peptide mass from passing production TPR check receipts (all rows passing, one mass, = expectation). A receipt that
    is not PASS is recorded and not used; a wrong schema / checker or two different masses refuse."""
    mass, facts = {}, []
    for p in paths:
        doc = json.loads(Path(p).read_text(encoding="utf-8"))
        require(doc.get("schema") == TPR_SCHEMA and doc.get("checker", {}).get("sha256") == PINS[TPR_CHECKER], "tpr_check_schema_or_checker_ne:" + str(p))
        pl, rows = doc.get("pipeline"), doc.get("tprs") or []
        require(pl in MODELS, "tpr_check_pipeline_ne:" + str(p))
        used = doc.get("status") == TPR_PASS and bool(rows) and all(r.get("pass") for r in rows)
        f = {"path": str(p), "sha256": sha(p), "pipeline": pl, "status": doc.get("status"), "n_tprs": len(rows), "host": doc.get("host"),
             "utc": doc.get("utc"), "argv": doc.get("argv"), "used_for_mass": used}
        if used:
            ms = {float(r["facts"]["mass_total"]) for r in rows}; nb = {r["facts"].get("n_atoms") for r in rows}
            require(len(ms) == 1 and nb == {BEADS}, "tpr_check_rows_disagree:" + str(p))
            m = ms.pop(); require(abs(m - MASS_EXPECTED[pl]) <= 1e-3, "tpr_check_mass_ne_expected:" + str(p))
            require(pl not in mass or mass[pl] == m, "tpr_check_masses_disagree:" + pl); mass[pl] = m; f["mass_total"] = m
        facts.append(f)
    return mass, facts


def index_receipts(dirs):
    idx = {}
    for d in dirs:
        for p in sorted(Path(d).rglob("*.json")): idx.setdefault(sha(p), p)
    return idx


def ions(r, idx):
    h = r["source_identity"]["receipt"]["sha256"]; p = idx.get(h)
    if p is None: return None, None, "no local receipt copy with a matching sha"
    rc = json.loads(p.read_text(encoding="utf-8"))
    if rc.get("run_id") != r["run_id"]: return None, None, "receipt run_id does not match"
    mc = (rc.get("packing") or {}).get("molecule_counts") or {}
    na, cl = [mc[k] for k in NA_NAMES if k in mc], [mc[k] for k in CL_NAMES if k in mc]
    if len(na) != 1 or len(cl) != 1: return None, None, "molecule_counts has no unique NA/CL entry"
    return na[0], cl[0], str(p)


def tri_high_range(model):
    lo, hi = TRI_HIGH[model]["c_mM"]; return 3 * lo, 3 * hi


def composition(seq, beads):
    return " ".join(f"{a}{seq.count(a)}" for a in ("S", "F", "K") if seq.count(a)) + f"; {beads} beads"


def concentration_table(runs, missing, holds, mass, idx):
    """Per run x window (note §3): c, 2c, 7c, 19c, mass, NA / CL, equivalent edge, composition; residue 7c beside the tripeptide high package
    residue 3c (a residue-concentration comparison only)."""
    rows = []
    for node in NODES:
        model = NODE_MODEL[node]; lo, hi = tri_high_range(model)
        for name in arm_runs(node):
            seq, rep = name.split("_"); r = runs.get((model, seq, rep)); m = missing.get((model, seq, rep))
            for w in WINDOWS:
                row = {"model": model, "node": node, "arm": NODE_ARM[node], "sequence": seq, "replicate": rep, "window": w,
                       "composition_per_peptide": composition(seq, BEADS), "tri_high_residue_3c_low_mM": lo, "tri_high_residue_3c_high_mM": hi,
                       "tri_high_source": TRI_HIGH[model]["cite"] + (" (approximate)" if TRI_HIGH[model]["approx"] else ""),
                       "release_hold": ";".join(holds.get((model, seq, rep), []))}
                if r is None:
                    code = m["code"] if m else "NOT_READ"
                    row["missing"] = code + (":" + (m.get("upstream_cause") or m.get("detail") or "") if m else ""); rows.append(row); continue
                c = r["layers"][w]["run_mean"]["concentration_frame_mean_mM"]; n = r["n_molecules_actual_gro"]
                na, cl, src = ions(r, idx); M = mass.get(model)
                c7 = RESIDUES * c
                row.update({"n_peptides": n, "c_mM": c, "aromatic_2c_mM": AROMATIC * c, "residue_7c_mM": c7, "bead_19c_mM": BEADS * c,
                            "mass_per_peptide_g_per_mol": M, "mass_conc_g_per_L": None if M is None else c * M / 1000.0,
                            "mass_source": "production TPR check receipt" if M is not None else "no passing production TPR check receipt: this column not given",
                            "NA_count": na, "CL_count": cl, "ion_source": src,
                            "box_edge_equiv_nm": (n * 1000.0 / (AVOGADRO_NM3 * c)) ** (1.0 / 3.0),
                            "residue_7c_vs_tri_high_residue_3c": "above" if c7 > hi else ("below" if c7 < lo else "within"),
                            "m2_itp_sha_eq_predicted": (r["source_identity"]["itp"]["sha256"] == M2_ITP_PREDICTED[seq]) if model == "M2" else None,
                            "missing": ""})
                rows.append(row)
    return rows


def concentration_by_length(runs, missing, holds, mass):
    """Note §3: per model x window x heptapeptide sequence, the tripeptide-low, pentapeptide and heptapeptide rows (six runs each): peptide
    concentration c, aromatic residues 2c, residues and beads per length, mass and composition, side by side and never merged into one
    'concentration'. Tripeptide and pentapeptide values from the pinned tables; the pentapeptide mass is checked against the note's label."""
    tr, pt = tri_runs(), penta_table(); rows = []
    for model in MODELS:
        for w in WINDOWS:
            for hs in SEQS:
                ts, ps = CORE[hs], PENTA[hs]; reps = BATCHES["A"] + BATCHES["B"]
                tc = [float(tr[(model, ts, b, r, w)]["concentration_frame_mean_mM"]) for b, rr in TRI_BATCHES.items() for r in rr]
                pc = [float(pt[(model, ps, r, w)]["conc_molecular_mM"]) for r in reps]
                require(all(abs(float(pt[(model, ps, r, w)]["conc_mass_g_per_L"]) * 1000.0 / float(pt[(model, ps, r, w)]["conc_molecular_mM"])
                                - MASS_LENGTH["penta"][model]) < 1e-3 for r in reps), "penta3_mass_ne_note_label:" + model)
                hk = [(model, hs, r) for r in reps]
                hmiss = [f"{missing[k]['run']}:{missing[k]['code']}" if k in missing else f"{k[1]}_{k[2]}:NOT_READ" for k in hk if k not in runs]
                hc = None if hmiss else [runs[k]["layers"][w]["run_mean"]["concentration_frame_mean_mM"] for k in hk]
                hold = ";".join(sorted({h for k in hk for h in holds.get(k, [])}))
                hsrc = "production TPR check receipt" if model in mass else "no passing production TPR check receipt: mass concentration not given"
                for length, seq, cs, M, src, miss, hd in (("tri", ts, tc, MASS_LENGTH["tri"][model], "mass per peptide labelled in note §4.5", "", ""),
                                                          ("penta", ps, pc, MASS_LENGTH["penta"][model], "penta3_runs.tsv (= labelled in note §4.5)", "", ""),
                                                          ("hepta", hs, hc, mass.get(model), hsrc, ";".join(hmiss), hold)):
                    f = LENGTH_FACTS[length]; c = None if cs is None else mean(cs)
                    rows.append({"model": model, "window": w, "heptapeptide_row": hs, "length": length, "sequence": seq,
                                 "composition_per_peptide": composition(seq, f["beads"]), "n_runs": 0 if cs is None else len(cs),
                                 "c_mM": c, "c_min_mM": None if cs is None else min(cs), "c_max_mM": None if cs is None else max(cs),
                                 "aromatic_residue_2c_mM": None if c is None else AROMATIC * c, "residues_per_peptide": f["residues"],
                                 "residue_mM": None if c is None else f["residues"] * c, "beads_per_peptide": f["beads"],
                                 "bead_mM": None if c is None else f["beads"] * c, "mass_per_peptide_g_per_mol": M,
                                 "mass_conc_g_per_L": None if c is None or M is None else c * M / 1000.0, "mass_source": src,
                                 "missing": miss, "release_hold": hd})
    return rows


# ---------------------------------------------------------------- companion tables
def companion_tables(runs, missing, holds, bases):
    per_run, per_block, offsets, level = [], [], [], []
    for (model, seq, rep), r in sorted(runs.items()):
        for w in WINDOWS:
            for unit, s in [("run", r["layers"][w]["run_mean"])] + [(f"block_{b + 1}", x) for b, x in enumerate(r["layers"][w]["blocks"])]:
                row = {"model": model, "sequence": seq, "replicate": rep, "window": w, "unit": unit, "O": s["O_mean_covered_peptides"] if s["O_frames_with_coverage"] else None,
                       "O_coverage_fraction": s["O_coverage_fraction"], "O_frames_with_coverage": s["O_frames_with_coverage"], "d_mean_nm": s["distance_mean_nm"],
                       "d_median_nm": s["distance_median_nm"], "U": s["aromatic_partner_degree_all_peptides"], "A": s["residue_contact_degree_all_peptides"],
                       "conc_molecular_mM": s["concentration_frame_mean_mM"], "release_hold": ";".join(holds.get((model, seq, rep), []))}
                (per_run if unit == "run" else per_block).append(row)
    for model in MODELS:
        for w in WINDOWS:
            for seq in SEQS:
                for q in QUANT:
                    b = bases[(model, w, seq, q)]; bm, bmiss = {}, []
                    for bt, reps in BATCHES.items():
                        vals, miss, _ = collect(runs, missing, holds, model, (seq,), reps, w, q); bmiss += miss
                        bm[bt] = None if miss else mean(vals[seq])
                    oh = sorted({h for rep in BATCHES["A"] + BATCHES["B"] for h in holds.get((model, seq, rep), [])})
                    ms = ";".join(f"{m['run']}:{m['code']}" for m in bmiss)
                    offsets.append({"model": model, "window": w, "sequence": seq, "quantity": q,
                                    "hepta_batch_offset_B_minus_A": UNJUDGEABLE if None in bm.values() else bm["B"] - bm["A"],
                                    "penta_sequence": PENTA[seq], "penta_batch_offset_B_minus_A": b["penta_offset"],
                                    "tri_sequence": CORE[seq], "tri_batch_offset_B4_minus_B3": b["tri_offset"], "missing": ms, "release_hold": ";".join(oh),
                                    "note": "batches of different lengths do not correspond to one another; values reported only, not a gate"})
                    hm = None if bmiss else mean([value(runs, model, seq, rep, w, q)[0] for rep in BATCHES["A"] + BATCHES["B"]])
                    level.append({"model": model, "window": w, "sequence": seq, "penta_sequence": PENTA[seq], "tri_sequence": CORE[seq], "quantity": q,
                                  "hepta_mean_six_runs": hm, "penta_mean_six_runs": b["penta_mean"], "tri_mean_six_runs": b["tri_mean"],
                                  "shift_hepta_minus_penta": UNJUDGEABLE if hm is None else hm - b["penta_mean"],
                                  "shift_hepta_minus_tri": UNJUDGEABLE if hm is None else hm - b["tri_mean"],
                                  "missing": ms, "release_hold": ";".join(oh), "note": LEVEL_NOTE})
    return per_run, per_block, offsets, level


# ---------------------------------------------------------------- output
def fmt(v):
    if v is None: return ""
    if isinstance(v, bool): return "true" if v else "false"
    return "%.6f" % v if isinstance(v, float) else str(v)


def tsv(rows, cols):
    buf = io.StringIO(); wr = csv.writer(buf, delimiter="\t", lineterminator="\n"); wr.writerow(cols)
    for r in rows: wr.writerow([fmt(r.get(c)) for c in cols])
    return buf.getvalue()


def write_once(path, text):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o444)
    with os.fdopen(fd, "w", encoding="utf-8") as fh: fh.write(text); fh.flush(); os.fsync(fh.fileno())


MAG_TEXT = {"not_computed": UNJUDGEABLE, "no_direction_in_layer_no_comparison": "no direction in this layer: values and raw differences only listed side by side, |C| not compared",
            "sign_differs_or_zero_category_only": "opposite sign or 0: only the category and the raw difference reported"}


def cell_rows(j):
    out = []
    u = lambda v: UNJUDGEABLE if v is None else v
    wz = lambda x: x["within_zh"] if x["separation"] else "/".join(x["missing_codes"])
    catn = lambda x: x.get("category_zh") or "/".join(x["missing_codes"])
    for c in j["cells"]:
        a, b, ml, wl, s = c["batch_A"], c["batch_B"], c["main_layer"], c["whole_process_layer"], c["scales"]
        mag = lambda key, rule: c[key] if c[rule] == "same_sign" else MAG_TEXT[c[rule]]
        out.append({"model": c["model"], "window": c["window"], "reference": c["reference"], "penta_reference": c["penta_reference"],
                    "tri_reference": c["tri_reference"], "quantity": c["quantity"],
                    "within_A": wz(a), "within_B": wz(b), "within_cross_batch": c["within_cross_batch"],
                    "penta_direction": c["penta_direction"] or "none", "penta_direction_source": c["penta_direction_source"],
                    "main_category_A": catn(ml["batch_A"]) if ml else NO_PENTA, "main_category_B": catn(ml["batch_B"]) if ml else NO_PENTA,
                    "main_cross_batch": ml["cross_batch"] if ml else NO_PENTA, "derived_label": c["derived_label"],
                    "tri_direction": c["tri_direction"] or "none", "tri_direction_source": c["tri_direction_source"],
                    "tri_category_A": catn(wl["batch_A"]) if wl else NO_TRI, "tri_category_B": catn(wl["batch_B"]) if wl else NO_TRI,
                    "tri_cross_batch": wl["cross_batch"] if wl else NO_TRI, "layer_relation": c["layer_relation"],
                    "C7_A": u(c["C7"]["A"]), "C7_B": u(c["C7"]["B"]), "C7_pooled": u(c["C7"]["pooled"]),
                    "C5_A": c["C5"]["A"], "C5_B": c["C5"]["B"], "C5_pooled": c["C5"]["pooled"],
                    "C3_B3": c["C3"]["B3"], "C3_B4": c["C3"]["B4"], "C3_pooled": c["C3"]["pooled"],
                    "C5_minus_C3": c["C5_minus_C3"], "C7_minus_C5": u(c["C7_minus_C5"]), "C7_minus_C3": u(c["C7_minus_C3"]),
                    "s7_C7_A_minus_B_abs": u(s["s7_C7_A_minus_B_abs"]), "s5_C5_A_minus_B_abs": s["s5_C5_A_minus_B_abs"],
                    "s3_C3_B3_minus_B4_abs": s["s3_C3_B3_minus_B4_abs"],
                    "resolution_C5_vs_C3": c["resolution_zh"]["C5_vs_C3"], "resolution_C7_vs_C5": c["resolution_zh"]["C7_vs_C5"],
                    "resolution_C7_vs_C3": c["resolution_zh"]["C7_vs_C3"],
                    "abs_C7_minus_abs_C5": mag("abs_C7_minus_abs_C5", "magnitude_rule_penta"), "size_word_penta": c["size_word_penta"] or "",
                    "magnitude_rule_penta": c["magnitude_rule_penta"],
                    "abs_C7_minus_abs_C3": mag("abs_C7_minus_abs_C3", "magnitude_rule_tri"), "size_word_tri": c["size_word_tri"] or "",
                    "magnitude_rule_tri": c["magnitude_rule_tri"],
                    "missing": ";".join(f"{m['run']}:{m['code']}" for m in c["missing"]), "release_hold": ";".join(c["release_hold"]),
                    "note": "heptapeptide A/B, pentapeptide A/B and tripeptide B3/B4 do not correspond to one another (batches with the same name are not paired samples either) and are not read batch against batch; across lengths only differences of pooled values and batch-value ranges are compared, unpaired"})
    return out


def shift_rows(j):
    return [{**{k: s[k] for k in ("model", "window", "reference", "quantity", "dC1_C5_minus_C3")},
             "dC2_C7_minus_C5": UNJUDGEABLE if s["dC2_C7_minus_C5"] is None else s["dC2_C7_minus_C5"], "relation": s["relation"],
             "resolution_C5_vs_C3": s["resolution_C5_vs_C3"], "resolution_C7_vs_C5": s["resolution_C7_vs_C5"],
             "missing": ";".join(f"{m['run']}:{m['code']}" for m in s["missing"]), "release_hold": ";".join(s["release_hold"])} for s in j["embedding_shift"]["rows"]]


def render_outputs(j, meta, companions, conc, conc_len):
    per_run, per_block, offsets, level = companions; crow, srow = cell_rows(j), shift_rows(j)
    cols = lambda rows: list(rows[0]) if rows else ["model"]
    conc_cols = ["model", "node", "arm", "sequence", "replicate", "window", "missing", "composition_per_peptide", "n_peptides", "c_mM", "aromatic_2c_mM",
                 "residue_7c_mM", "bead_19c_mM", "mass_per_peptide_g_per_mol", "mass_conc_g_per_L", "mass_source", "NA_count", "CL_count", "ion_source",
                 "box_edge_equiv_nm", "tri_high_residue_3c_low_mM", "tri_high_residue_3c_high_mM", "tri_high_source", "residue_7c_vs_tri_high_residue_3c",
                 "m2_itp_sha_eq_predicted", "release_hold"]
    return {"hepta3_cells.tsv": tsv(crow, cols(crow)), "hepta3_embedding_shift.tsv": tsv(srow, cols(srow)),
            "hepta3_runs.tsv": tsv(per_run, cols(per_run)), "hepta3_blocks.tsv": tsv(per_block, cols(per_block)),
            "hepta3_concentration.tsv": tsv(conc, conc_cols), "hepta3_concentration_by_length.tsv": tsv(conc_len, cols(conc_len)),
            "hepta3_batch_offsets.tsv": tsv(offsets, cols(offsets)), "hepta3_level_shifts.tsv": tsv(level, cols(level)),
            "hepta3_judge.json": json.dumps({**meta, **j}, ensure_ascii=False, indent=1, sort_keys=True, allow_nan=False),
            "hepta3_meta.json": json.dumps(meta, ensure_ascii=False, indent=1, sort_keys=True, allow_nan=False)}


def write_outputs(out, texts):
    out = Path(out); out.mkdir(parents=False, exist_ok=False)
    for name, text in texts.items(): write_once(out / name, text)


def tabulate(runs, missing, holds, facts, layers, bases, mass, tfacts, idx, extra_meta):
    j = judge(runs, missing, holds, layers); comp = companion_tables(runs, missing, holds, bases)
    conc = concentration_table(runs, missing, holds, mass, idx); conc_len = concentration_by_length(runs, missing, holds, mass)
    status = "JUDGED_COMPLETE_INPUT" if all(f.get("status") == "COMPLETE" for f in facts.values()) and not missing else "JUDGED_INCOMPLETE_INPUT_affected_units_cannot_be_judged"
    meta = {"schema": "second-paper-hepta3-judge-v0.2", "status": status, "built_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "frame": {"order": ["within_heptapeptides", "main_transfer_layer_pentapeptide", "whole_process_layer_tripeptide"],
                      "source": "user 10-04f §3, §4 (paper1_batch_derived/rulings/AUTHOR_INPUT_20261004f_expand_parallel_8penta_highlow.md)",
                      "labels": list(LABELS), "gate": "none: labels and resolutions are descriptions, never a qualification gate"},
            "readouts": facts, "tpr_checks": tfacts, "mass_per_peptide_used": mass,
            "concentration": {"factors": {"aromatic": AROMATIC, "residue": RESIDUES, "bead": BEADS}, "per_length": LENGTH_FACTS,
                              "mass_per_peptide_tri_penta": MASS_LENGTH, "avogadro_nm3_mM": AVOGADRO_NM3,
                              "box_edge": "equivalent cubic edge from the window mean c (harmonic mean of per-frame volume), not the arithmetic mean edge",
                              "tri_high_package": {m: {"c_mM": TRI_HIGH[m]["c_mM"], "3c_mM": tri_high_range(m), "source": TRI_HIGH[m]["cite"],
                                                       "approx": TRI_HIGH[m]["approx"]} for m in MODELS},
                              "statement": CONC_STATEMENT, "run_receipt_copies_indexed": len(idx)},
            "layers": {f"{m}:{q}:{r}": {"main_transfer_layer_penta_direction": L["penta_dir"], "whole_process_layer_tri_direction": L["tri_dir"],
                                        "relation": L["relation"]} for (m, q, r), L in layers.items()},
            **extra_meta}
    return meta, j, render_outputs(j, meta, comp, conc, conc_len)


def build(paths, candidate, out, allow_incomplete=False, tpr_checks=(), receipt_dirs=()):
    check_final(); check_pins()
    layers, bases, xfacts = reference_layers()
    check_note_text(NOTE.read_text(encoding="utf-8"), layers)
    cand = json.loads(Path(candidate).read_text(encoding="utf-8")); csha = sha(candidate)
    runs, missing, holds, facts = load_readouts(paths, cand, csha, NOTE_SHA, PAYLOAD_SHA, allow_incomplete)
    mass, tfacts = load_tpr_checks(tpr_checks); idx = index_receipts(receipt_dirs)
    extra = {"script": {"path": str(Path(__file__).resolve()), "sha256": sha(Path(__file__).resolve())}, "pins": {str(k): v for k, v in PINS.items()},
             "note": {"path": str(NOTE), "sha256": NOTE_SHA}, "payload": {"path": str(PAYLOAD), "sha256": PAYLOAD_SHA},
             "candidate": {"path": str(candidate), "sha256": csha}, "reference_layer_cross_checks": xfacts,
             "run_receipt_dirs": [str(d) for d in receipt_dirs]}
    meta, j, texts = tabulate(runs, missing, holds, facts, layers, bases, mass, tfacts, idx, extra)
    write_outputs(out, texts)
    return meta, j


# ---------------------------------------------------------------- self-test (synthetic readouts; real pinned tables and the v2 draft note)
_BASE = {"M2": {"O": {"SSKFFSS": 0.30, "SSFKFSS": 0.25, "SSFFKSS": 0.31}, "d": {"SSKFFSS": 0.70, "SSFKFSS": 0.85, "SSFFKSS": 0.95},
                "U": {"SSKFFSS": 9.0, "SSFKFSS": 9.5, "SSFFKSS": 9.0}, "A": {"SSKFFSS": 12.0, "SSFKFSS": 12.5, "SSFFKSS": 12.0}},
         "M3": {"O": {"SSKFFSS": 0.15, "SSFKFSS": 0.35, "SSFFKSS": 0.16}, "d": {"SSKFFSS": 1.00, "SSFKFSS": 0.62, "SSFFKSS": 0.99},
                "U": {"SSKFFSS": 9.8, "SSFKFSS": 9.5, "SSFFKSS": 10.0}, "A": {"SSKFFSS": 11.0, "SSFKFSS": 12.0, "SSFFKSS": 11.5}}}
# (model, sequence, batch, quantity) overrides. Baseline: one batch overlapping (M2 A vs SSFFKSS) and two batches separated in opposite
# directions (M3 A vs SSFFKSS). Variant: reverse to tripeptide (no pentapeptide direction) (M2 O vs SSFFKSS), returns to tripeptide direction for A (M2 A vs SSKFFSS), and an unresolved
# C7 - C5 shift in the main window with a resolved one in the late window (M3 O vs SSKFFSS).
_OVR = {("M2", "SSFFKSS", "B", "A"): 12.5, ("M3", "SSFFKSS", "B", "A"): 12.5}
_VARIANT = {("M2", "SSFFKSS", "A", "O"): 0.20, ("M2", "SSFFKSS", "B", "O"): 0.20, ("M2", "SSKFFSS", "A", "A"): 13.0, ("M2", "SSKFFSS", "B", "A"): 13.0,
            ("M3", "SSKFFSS", "A", "O"): 0.10, ("M3", "SSKFFSS", "B", "O"): 0.093}


def _result(model, seq, rep, arm, i, receipt_sha, c=145.0, cov=300, qc=True, ovr=None):
    o = {**_OVR, **(ovr or {})}
    v = {q: o.get((model, seq, arm[-1], q), _BASE[model][q][seq]) + 0.001 * i for q in QUANT}
    lay = {}
    for w, (s0, s1) in WINDOWS.items():
        rm = {"n_frames": 300, "O_frames_with_coverage": cov, "O_mean_covered_peptides": v["O"], "O_coverage_fraction": 0.99, "distance_mean_nm": v["d"],
              "distance_median_nm": v["d"], "aromatic_partner_degree_all_peptides": v["U"], "residue_contact_degree_all_peptides": v["A"], "concentration_frame_mean_mM": c}
        lay[w] = {"start_ns": s0, "end_ns": s1, "run_mean": rm, "blocks": [dict(rm, n_frames=50) for _ in range(6)]}
    itp = E_ITP[seq] if model == "M3" else M2_ITP_PREDICTED[seq]
    return {"run": f"{seq}_{rep}", "run_id": f"rid/{model}/{seq}/{rep}", "sequence": seq, "replicate": rep, "arm": arm, "half": arm[-1], "site_counts": [3, 3],
            "beads_per_peptide": BEADS, "n_molecules_actual_gro": N_PEP, "layers": lay, "final_xtc_vs_GRO_qc": {"agreement_within_0_002nm": qc},
            "source_identity": {"itp": {"sha256": itp}, "receipt": {"sha256": receipt_sha}}}


def self_test(tmp_root=None):
    checks = []

    def ok(name, cond):
        if not cond: raise AssertionError(name)
        checks.append(name)

    def refused(fn, prefix):
        try: fn()
        except ValueError as exc: return str(exc).startswith(prefix)
        return False
    check_pins(); ok("pins_and_tri_high_citations", True)
    ok("build_refuses_placeholders", NOTE_SHA != "__NOTE_SHA__" or refused(check_final, "note_or_payload_not_final"))
    layers, bases, xf = reference_layers()
    L = lambda m, q, r: layers[(m, q, r)]
    ok("layers_rederived_eq_constants_and_penta3_tables", xf == {"penta3_cells_rechecked": 32, "level_and_offset_bases_rechecked": 48}
       and abs(L("M3", "O", "SSKFFSS")["tri"]["main"]["batches"]["B3"]["C"] - 0.2416) < 5e-5 and abs(L("M2", "A", "SSKFFSS")["penta"]["main"]["batches"]["A"]["C"] - 1.689) < 5e-4
       and L("M3", "U", "SSKFFSS")["relation"] == "pentapeptide layer only" and L("M2", "O", "SSFFKSS")["relation"] == "tripeptide layer only"
       and abs(L("M2", "U", "SSKFFSS")["dC1"]["main"] - 0.660) < 5e-4)
    # the note's frozen rows: the v2 draft (pinned) passes; mutations are refused
    require(sha(DRAFT_NOTE) == DRAFT_SHA, "draft_note_drifted"); draft = DRAFT_NOTE.read_text(encoding="utf-8")
    check_note_text(draft, layers); ok("note_rows_check_passes_on_v2_draft", True)
    muts = {"digit": ("| M2 | O | SSKFFSS | higher | +0.0214(+)", "| M2 | O | SSKFFSS | higher | +0.0215(+)", "note_value_ne_rederived:M2:O:SSKFFSS"),
            "symbol": ("+0.0067(overlap) / +0.0086(+)", "+0.0067(+) / +0.0086(+)", "note_value_ne_rederived:M2:O:SSFFKSS"),
            "penta_word": ("| M3 | d | SSKFFSS | shorter |", "| M3 | d | SSKFFSS | longer |", "note_layer_words_ne:M3:d:SSKFFSS"),
            "tri_word": ("+1.209(+) / +1.346(+) | no direction |", "+1.209(+) / +1.346(+) | higher |", "note_layer_words_ne:M3:U:SSKFFSS"),
            "relation": ("−0.4050(−) / −0.4049(−) | both layers same direction |", "−0.4050(−) / −0.4049(−) | both layers opposite direction |", "note_layer_words_ne:M3:d:SSKFFSS"),
            "pooled": ("| pooled | M3 | A | SSFFKSS | +4.637 / +6.915 / +2.278", "| pooled | M3 | A | SSFFKSS | +4.637 / +6.915 / +2.279",
                       "note_pooled_value_ne_rederived:M3:A:SSFFKSS:main"),
            "scale": ("| 0.0043 / 0.0071 |", "| 0.0043 / 0.0072 |", "note_scale_ne_rederived:M2:O:SSKFFSS:main"),
            "shift_word": ("+0.1730 / +0.0827 / −0.0903 | 0.0014 / 0.0130 | C5 below C3 (batch values separated)", "+0.1730 / +0.0827 / −0.0903 | 0.0014 / 0.0130 | C5 above C3 (batch values separated)",
                           "note_shift_word_ne_rederived:M2:d:SSKFFSS:main"),
            "label": (LABEL_BACK, "returns to tripeptide", "note_required_string_missing"),
            "denominator": (EMBED_DENOM, EMBED_DENOM.replace("8 = 2", "8 = 4"), "note_required_string_missing")}
    res = {}
    for k, (a, b, msg) in muts.items():
        require(draft.count(a) >= 1, "mutation_anchor_absent:" + k); res[k] = refused(lambda: check_note_text(draft.replace(a, b), layers), msg)
    dup = draft + "\n" + next(x for x in draft.splitlines() if x.startswith("| M2 | d | SSKFFSS |"))
    res["duplicate_row"] = refused(lambda: check_note_text(dup, layers), "note_direction_row_not_unique:M2:d:SSKFFSS")
    ok("note_rows_check_refuses_mutations_%d" % len(res), all(res.values()) and len(res) == 11)
    # the label table of note §4.4, every label and the missing case, and the shift / magnitude rules of §4.5
    T_, B_, O_ = "above", "below", "overlap"
    cases = [(T_, T_, T_, T_, LABEL_CONT), (T_, T_, B_, B_, LABEL_REV), (B_, T_, B_, B_, LABEL_BACK), (B_, T_, T_, T_, LABEL_CONT),
             (T_, B_, T_, T_, LABEL_BACK), (None, T_, B_, B_, LABEL_REV), (None, T_, T_, T_, LABEL_CONT), (B_, None, B_, B_, LABEL_TRI_SAME),
             (B_, None, T_, T_, LABEL_TRI_REV), (B_, None, O_, B_, UNRESOLVED), (T_, T_, T_, O_, UNRESOLVED), (T_, T_, T_, B_, UNRESOLVED),
             (T_, T_, O_, O_, UNRESOLVED), (B_, T_, None, B_, NOT_EVALUABLE), (B_, None, B_, None, NOT_EVALUABLE)]
    lab = lambda t, p, sa, sb: derived_label(t, p, {"separation": sa}, {"separation": sb})
    ok("derived_label_table_every_label_and_missing", all(lab(*x[:4]) == x[4] for x in cases) and {x[4] for x in cases} == set(LABELS)
       and refused(lambda: lab(None, None, T_, T_), "cell_without_any_layer_direction"))
    ok("shift_resolution_rule", resolution([2.0, 3.0], [0.0, 1.0]) == "above" and resolution([0.0, 0.5], [1.0, 2.0]) == "below"
       and resolution([0.5, 1.5], [1.0, 2.0]) == "overlap" and resolution([1.0, 2.0], [2.0, 3.0]) == "overlap" and resolution([None, 1.0], [0.0, 0.1]) is None
       and resolution(None, [0.0, 0.1]) is None and resolution_zh(None, "C7", "C5") == UNJUDGEABLE
       and resolution_zh("overlap", "C7", "C5") == "C7−C5 shift unresolved (batch values overlap)" and resolution_zh("above", "C7", "C3") == "C7 above C3 (batch values separated)")
    ok("magnitude_rule", magnitude(None, 1.0, True) == (None, "not_computed") and magnitude(0.5, 1.0, False) == (None, "no_direction_in_layer_no_comparison")
       and magnitude(-0.5, 1.0, True) == (None, "sign_differs_or_zero_category_only") and magnitude(0.0, 1.0, True)[1] == "sign_differs_or_zero_category_only"
       and magnitude(-0.5, -1.0, True) == (-0.5, "same_sign") and size_word(-0.5) == "smaller" and size_word(0.2) == "larger" and size_word(0.0) == "equal")
    # synthetic candidate, receipts, streams (baseline and variant share the candidate and the receipts)
    td = Path(tempfile.mkdtemp(prefix="hepta3_tables_v2_selftest_", dir=tmp_root)).resolve(); rdir = td / "receipts"; rdir.mkdir()
    note_sha, payload_sha = "f" * 64, "e" * 64
    cand = {"declaration": {"sha256": note_sha}, "payload": {"sha256": payload_sha}, "programs": {}, "runs": {}}; rs_by, rs_var = {}, {}
    cmap = {("M3", "SSKFFSS", "r4"): 137.0, ("M3", "SSKFFSS", "r5"): 130.0}
    for node in NODES:
        model, arm = NODE_MODEL[node], NODE_ARM[node]; rs, rv = [], []
        for i, name in enumerate(arm_runs(node)):
            seq, rep = name.split("_"); k = i % 3
            rc = {"run_id": f"rid/{model}/{seq}/{rep}", "packing": {"molecule_counts": ({"PEP_A": 600, "W": 66000, "NA+": 720 + k, "CL-": 1320 + k} if model == "M2"
                                                                                       else {"PEP_0": 600, "W": 66000, "NA": 720 + k, "CL": 1320 + k})}}
            if (model, seq, rep) == ("M2", "SSFFKSS", "r2"): rc["run_id"] = "rid/other"
            p = rdir / f"{node}_{name}.json"; p.write_text(json.dumps(rc)); rsha = sha(p)
            if (model, seq, rep) == ("M3", "SSFFKSS", "r6"): rsha = "0" * 64
            cc = cmap.get((model, seq, rep), 145.0 + 0.1 * k)
            rs.append(_result(model, seq, rep, arm, k, rsha, c=cc)); rv.append(_result(model, seq, rep, arm, k, rsha, c=cc, ovr=_VARIANT))
        cand["programs"][node] = {"host": "h-" + node, "model": model, "n_runs": len(rs)}
        cand["runs"][node] = [{"run": r["run"], "sequence": r["sequence"], "replicate": r["replicate"], "arm": r["arm"], "run_id": r["run_id"]} for r in rs]
        rs_by[node], rs_var[node] = rs, rv
    cpath = td / "candidate.json"; cpath.write_text(json.dumps(cand)); csha = sha(cpath)
    seq_n = [0]

    def stream(node, rs, tail=None, start_sha=note_sha, cs=None):
        ev = [{"event": "PRE_CLAIM_PROBE", "hostname": "h-" + node}, {"event": "READOUT_START", "candidate_sha256": cs or csha, "node": node, "host": "h-" + node,
                                                                       "declaration_sha256": start_sha}]
        for r in rs: ev += [{"event": "RUN_START", "run": r["run"]}, {"event": "RUN_READOUT_COMPLETE", "result": r}]
        ev += tail if tail is not None else [{"event": "ALL_COMPLETE", "n_runs": len(rs)}, {"event": "SSH_CLOSED", "returncode": 0}]
        seq_n[0] += 1; f = td / f"readout_{node}_{seq_n[0]}.jsonl"; f.write_text("".join(json.dumps(e) + "\n" for e in ev)); return f
    files = {n: stream(n, rs_by[n]) for n in NODES}
    load = lambda fs, c=cand, cs=csha, inc=False: load_readouts(fs, c, cs, note_sha, payload_sha, inc)
    runs, missing, holds, facts = load(files)
    ok("baseline_loads_36_complete", len(runs) == 36 and not missing and not holds and all(f["status"] == "COMPLETE" for f in facts.values()))
    j = judge(runs, missing, holds, layers)
    cell = lambda jj, m, w, r, q: next(c for c in jj["cells"] if (c["model"], c["window"], c["reference"], c["quantity"]) == (m, w, r, q))
    want = {("M2", "O", "SSKFFSS"): LABEL_BACK, ("M2", "O", "SSFFKSS"): LABEL_TRI_SAME, ("M2", "d", "SSKFFSS"): LABEL_CONT, ("M2", "d", "SSFFKSS"): LABEL_REV,
            ("M2", "U", "SSKFFSS"): LABEL_CONT, ("M2", "U", "SSFFKSS"): LABEL_CONT, ("M2", "A", "SSKFFSS"): LABEL_CONT, ("M2", "A", "SSFFKSS"): UNRESOLVED,
            ("M3", "O", "SSKFFSS"): LABEL_CONT, ("M3", "O", "SSFFKSS"): LABEL_CONT, ("M3", "d", "SSKFFSS"): LABEL_CONT, ("M3", "d", "SSFFKSS"): LABEL_CONT,
            ("M3", "U", "SSKFFSS"): LABEL_REV, ("M3", "U", "SSFFKSS"): LABEL_REV, ("M3", "A", "SSKFFSS"): LABEL_CONT, ("M3", "A", "SSFFKSS"): UNRESOLVED}
    ok("derived_labels_baseline_both_windows", all(cell(j, m, w, r, q)["derived_label"] == lb for (m, q, r), lb in want.items() for w in WINDOWS))
    ok("within_heptapeptide_first", cell(j, "M2", "main", "SSKFFSS", "d")["within_cross_batch"] == "both batches SSFKFSS longer (range separated)"
       and cell(j, "M2", "main", "SSKFFSS", "O")["within_cross_batch"] == "both batches SSFKFSS lower (range separated)"
       and cell(j, "M2", "main", "SSFFKSS", "A")["within_cross_batch"] == "A SSFKFSS higher (range separated) / B unresolved (ranges overlap)"
       and cell(j, "M3", "main", "SSFFKSS", "A")["within_cross_batch"] == "A SSFKFSS higher (range separated) / B SSFKFSS lower (range separated)"
       and cell(j, "M3", "late", "SSFFKSS", "d")["within_cross_batch"] == "both batches SSFKFSS shorter (range separated)")
    o, e, f2, a2 = (cell(j, "M2", "main", "SSKFFSS", "O"), cell(j, "M3", "main", "SSKFFSS", "U"), cell(j, "M2", "main", "SSFFKSS", "O"),
                    cell(j, "M2", "main", "SSKFFSS", "A"))
    ok("main_penta_layer_and_whole_process_tri_layer", o["main_layer"]["cross_batch"] == "both batches reverse range separated"
       and o["whole_process_layer"]["cross_batch"] == "both batches same-direction range separated·tripeptide direction" and a2["main_layer"]["cross_batch"] == "both batches same-direction range separated"
       and a2["whole_process_layer"]["cross_batch"] == "both batches reverse range separated·tripeptide direction·post-hoc direction" and e["whole_process_layer"] is None
       and e["main_layer"]["cross_batch"] == "both batches reverse range separated" and e["tri_direction_source"] == "none" and f2["main_layer"] is None
       and f2["whole_process_layer"]["cross_batch"] == "both batches same-direction range separated·tripeptide direction" and f2["penta_direction_source"] == "none"
       and cell(j, "M3", "main", "SSFFKSS", "A")["main_layer"]["cross_batch"] == "A same-direction range separated / B reverse range separated"
       and cell(j, "M2", "main", "SSFFKSS", "A")["whole_process_layer"]["cross_batch"] == "A reverse range separated·tripeptide direction·post-hoc direction / B unresolved")
    ok("magnitudes_shifts_scales_resolutions", o["magnitude_rule_penta"] == "sign_differs_or_zero_category_only" and o["magnitude_rule_tri"] == "same_sign"
       and abs(o["abs_C7_minus_abs_C3"] - (0.05 - abs(o["C3"]["pooled"]))) < 1e-9 and o["size_word_tri"] == "smaller"
       and abs(o["C7_minus_C5"] - (-0.05 - o["C5"]["pooled"])) < 1e-9 and abs(o["C7_minus_C3"] - (-0.05 - o["C3"]["pooled"])) < 1e-9
       and abs(o["C5_minus_C3"] - (o["C5"]["pooled"] - o["C3"]["pooled"])) < 1e-12 and abs(o["scales"]["s7_C7_A_minus_B_abs"]) < 1e-9
       and abs(o["scales"]["s3_C3_B3_minus_B4_abs"] - 0.0043) < 1e-4 and o["resolution_zh"] == {"C5_vs_C3": "C5 above C3 (batch values separated)",
                                                                                                   "C7_vs_C5": "C7 below C5 (batch values separated)", "C7_vs_C3": "C7 above C3 (batch values separated)"}
       and e["magnitude_rule_tri"] == "no_direction_in_layer_no_comparison" and e["magnitude_rule_penta"] == "sign_differs_or_zero_category_only"
       and f2["magnitude_rule_penta"] == "no_direction_in_layer_no_comparison" and abs(f2["abs_C7_minus_abs_C3"] - (0.06 - abs(f2["C3"]["pooled"]))) < 1e-9
       and cell(j, "M3", "main", "SSKFFSS", "A")["size_word_penta"] == "smaller")
    ok("model_level_listing_no_joint_sentence", j["models"]["M2"]["main_labels"] == {"SSKFFSS:O": LABEL_BACK, "SSKFFSS:d": LABEL_CONT,
                                                                                    "SSFFKSS:O": LABEL_TRI_SAME, "SSFFKSS:d": LABEL_REV}
       and j["models"]["M2"]["statement"] == MODEL_LEVEL and j["models"]["M3"]["main_whole_process"]["SSKFFSS:O"] == "both batches same-direction range separated·tripeptide direction"
       and j["models"]["M3"]["late_labels_reported_beside"]["SSFFKSS:d"] == LABEL_CONT)
    es = j["embedding_shift"]; s0 = next(s for s in es["rows"] if (s["model"], s["window"], s["reference"], s["quantity"]) == ("M2", "main", "SSKFFSS", "O"))
    ok("embedding_shift_rows_and_counts", all(es["counts_per_window"][w]["cells"] == 16 and es["counts_per_window"][w][UNJUDGEABLE] == 0 for w in WINDOWS)
       and s0["relation"] == "opposite sign" and s0["resolution_C7_vs_C5"] == "C7 below C5 (batch values separated)" and s0["resolution_C5_vs_C3"] == "C5 above C3 (batch values separated)"
       and sign_relation(1.0, 0.0) == "has 0" and sign_relation(None, 1.0) == UNJUDGEABLE and es["disclosure"] == EMBED_DISCLOSURE)
    jv = judge(*load({n: stream(n, rs_var[n]) for n in NODES})[:3], layers); v3 = lambda w: cell(jv, "M3", w, "SSKFFSS", "O")
    ok("variant_labels_and_unresolved_shift", all(cell(jv, "M2", w, "SSFFKSS", "O")["derived_label"] == LABEL_TRI_REV
                                                  and cell(jv, "M2", w, "SSKFFSS", "A")["derived_label"] == LABEL_BACK
                                                  and cell(jv, "M2", w, "SSFFKSS", "O")["whole_process_layer"]["cross_batch"] == "both batches reverse range separated·tripeptide direction" for w in WINDOWS)
       and v3("main")["derived_label"] == LABEL_CONT and v3("main")["resolution"]["C7_vs_C5"] == "overlap"
       and v3("main")["resolution_zh"]["C7_vs_C5"] == "C7−C5 shift unresolved (batch values overlap)" and v3("late")["resolution"]["C7_vs_C5"] == "above"
       and abs(v3("main")["scales"]["s7_C7_A_minus_B_abs"] - 0.007) < 1e-9
       and next(s for s in jv["embedding_shift"]["rows"] if (s["model"], s["window"], s["reference"], s["quantity"]) == ("M3", "main", "SSKFFSS", "O"))["resolution_C7_vs_C5"]
       == "C7−C5 shift unresolved (batch values overlap)")
    pr, pb, off, lv = companion_tables(runs, missing, holds, bases)
    x = next(r for r in lv if (r["model"], r["window"], r["sequence"], r["quantity"]) == ("M3", "main", "SSKFFSS", "O"))
    ok("companion_tables", len(pr) == 72 and len(pb) == 72 * 6 and len(off) == 48 and len(lv) == 48 and x["note"] == LEVEL_NOTE
       and abs(x["shift_hepta_minus_penta"] - (0.151 - bases[("M3", "main", "SSKFFSS", "O")]["penta_mean"])) < 1e-9
       and abs(x["shift_hepta_minus_tri"] - (0.151 - bases[("M3", "main", "SSKFFSS", "O")]["tri_mean"])) < 1e-9
       and all(abs(r["hepta_batch_offset_B_minus_A"]) < 1e-12 for r in off if (r["model"], r["sequence"], r["quantity"]) not in {("M2", "SSFFKSS", "A"), ("M3", "SSFFKSS", "A")}))
    # concentration: TPR receipts (mass), local receipt copies (ions), box edge, residue 7c beside the tripeptide high 3c, per-length table
    def tdoc(pl, status="HEPTA3_TPR_CHECK_PASS", m=None, checker=None, rows=1):
        d = {"schema": TPR_SCHEMA, "status": status, "pipeline": pl, "checker": {"sha256": checker or PINS[TPR_CHECKER]}, "host": "h", "utc": "u", "argv": [],
             "tprs": [{"pass": status == TPR_PASS, "facts": {"mass_total": m or MASS_EXPECTED[pl], "n_atoms": BEADS}} for _ in range(rows)]}
        seq_n[0] += 1; p = td / f"tpr_{seq_n[0]}.json"; p.write_text(json.dumps(d)); return p
    mass, tf = load_tpr_checks([tdoc("M2", rows=9), tdoc("M3", rows=3), tdoc("M3", status="HEPTA3_TPR_CHECK_STOP")])
    ok("tpr_check_receipts_schema_checker_pass_sha_recorded", mass == {"M2": 1206.0, "M3": 1080.0} and [f["used_for_mass"] for f in tf] == [True, True, False]
       and all(len(f["sha256"]) == 64 for f in tf)
       and refused(lambda: load_tpr_checks([tdoc("M2", checker="1" * 64)]), "tpr_check_schema_or_checker_ne")
       and refused(lambda: load_tpr_checks([tdoc("M3", m=1079.0)]), "tpr_check_mass_ne_expected")
       and load_tpr_checks([])[0] == {})
    idx = index_receipts([rdir]); conc = concentration_table(runs, missing, holds, mass, idx)
    row = lambda rows, m, s, r, w="main": next(x for x in rows if (x["model"], x["sequence"], x["replicate"], x["window"]) == (m, s, r, w))
    a = row(conc, "M2", "SSKFFSS", "r1"); edge = (600 * 1000.0 / (AVOGADRO_NM3 * 145.0)) ** (1 / 3)
    ok("concentration_columns", len(conc) == 72 and a["residue_7c_mM"] == 7 * 145.0 and a["bead_19c_mM"] == 19 * 145.0 and a["aromatic_2c_mM"] == 290.0
       and abs(a["mass_conc_g_per_L"] - 145.0 * 1.206) < 1e-9 and (a["NA_count"], a["CL_count"]) == (720, 1320) and abs(a["box_edge_equiv_nm"] - edge) < 1e-12
       and abs(600 * 1000.0 / (AVOGADRO_NM3 * a["box_edge_equiv_nm"] ** 3) - 145.0) < 1e-9 and a["residue_7c_vs_tri_high_residue_3c"] == "above"
       and a["composition_per_peptide"] == "S4 F2 K1; 19 beads" and a["m2_itp_sha_eq_predicted"] is True
       and row(conc, "M3", "SSKFFSS", "r4")["residue_7c_vs_tri_high_residue_3c"] == "within"
       and row(conc, "M3", "SSKFFSS", "r5")["residue_7c_vs_tri_high_residue_3c"] == "below" and row(conc, "M3", "SSFKFSS", "r1")["NA_count"] == 720
       and row(conc, "M3", "SSFFKSS", "r6")["ion_source"] == "no local receipt copy with a matching sha" and row(conc, "M3", "SSFFKSS", "r6")["NA_count"] is None
       and row(conc, "M2", "SSFFKSS", "r2")["ion_source"] == "receipt run_id does not match"
       and concentration_table(runs, missing, holds, {}, {})[0]["mass_conc_g_per_L"] is None)
    cl = concentration_by_length(runs, missing, holds, mass); trr = tri_runs()
    g = lambda rows, m, w, hs, ln: next(x for x in rows if (x["model"], x["window"], x["heptapeptide_row"], x["length"]) == (m, w, hs, ln))
    t0, p0, h0 = (g(cl, "M2", "main", "SSKFFSS", ln) for ln in ("tri", "penta", "hepta"))
    tri_c = mean([float(trr[("M2", "KFF", b, r, "main")]["concentration_frame_mean_mM"]) for b, rr in TRI_BATCHES.items() for r in rr])
    ok("concentration_by_length", len(cl) == 36 and t0["sequence"] == "KFF" and abs(t0["c_mM"] - tri_c) < 1e-9 and abs(t0["residue_mM"] - 3 * t0["c_mM"]) < 1e-9
       and t0["composition_per_peptide"] == "F2 K1; 11 beads" and abs(t0["mass_conc_g_per_L"] - t0["c_mM"] * 0.630) < 1e-9
       and p0["sequence"] == "SKFFS" and p0["composition_per_peptide"] == "S2 F2 K1; 15 beads" and abs(p0["bead_mM"] - 15 * p0["c_mM"]) < 1e-9
       and h0["n_runs"] == 6 and abs(h0["c_mM"] - 145.1) < 1e-9 and abs(h0["residue_mM"] - 7 * 145.1) < 1e-9 and abs(h0["aromatic_residue_2c_mM"] - 290.2) < 1e-9
       and abs(h0["mass_conc_g_per_L"] - 145.1 * 1.206) < 1e-9 and h0["mass_source"] == "production TPR check receipt" and not h0["missing"]
       and concentration_by_length(runs, missing, holds, {})[2]["mass_conc_g_per_L"] is None)
    # identity / sha refusals
    ok("refuses_note_sha_in_readout_start", refused(lambda: load({**files, "xb1n": stream("xb1n", rs_by["xb1n"], start_sha="0" * 64)}), "readout_start_ne_candidate_or_note:xb1n"))
    ok("refuses_candidate_payload_sha", refused(lambda: load_readouts(files, cand, csha, note_sha, "0" * 64), "candidate_payload_ne_pin"))
    bad_c = json.loads(json.dumps(cand)); bad_c["runs"]["bj2"][0]["arm"] = "M2_HEPTA3_LOW_A"
    ok("refuses_node_arm_mismatch", refused(lambda: load_readouts(files, bad_c, csha, note_sha, payload_sha), "candidate_node_arm_or_model_ne:bj2"))
    bad_r = [dict(r) for r in rs_by["xb3n"]]; bad_r[0] = dict(bad_r[0], beads_per_peptide=15)
    ok("refuses_bead_count_ne_19", refused(lambda: load({**files, "xb3n": stream("xb3n", bad_r)}), "result_identity_ne:" + bad_r[0]["run"]))
    # (a) a node's readout missing -> its 9 runs NOT_READ; within / layer cross names carry the code; labels not evaluable; resolutions and the
    #     embedding check cannot be judged; level shift cannot be judged; both concentration tables carry the code
    r2 = load({n: files[n] for n in NODES if n != "xb3n"}, inc=True); j2 = judge(*r2[:3], layers); k2 = cell(j2, "M3", "main", "SSKFFSS", "O")
    ok("missing_readout_node", sum(1 for m in r2[1].values() if m["node"] == "xb3n" and m["code"] == "NOT_READ") == 9 and r2[3]["xb3n"]["status"] == "READOUT_MISSING"
       and k2["derived_label"] == NOT_EVALUABLE and k2["within_cross_batch"] == "A SSFKFSS higher (range separated) / B NOT_READ"
       and k2["main_layer"]["cross_batch"] == "A same-direction range separated / B NOT_READ" and k2["whole_process_layer"]["cross_batch"] == "A same-direction range separated·tripeptide direction / B NOT_READ"
       and k2["resolution"]["C7_vs_C5"] is None and k2["resolution_zh"]["C7_vs_C3"] == UNJUDGEABLE and k2["scales"]["s7_C7_A_minus_B_abs"] is None
       and k2["magnitude_rule_penta"] == "not_computed" and k2["C7_minus_C5"] is None
       and set(j2["models"]["M3"]["main_labels"].values()) == {NOT_EVALUABLE} and j2["models"]["M2"]["main_labels"]["SSKFFSS:O"] == LABEL_BACK
       and j2["embedding_shift"]["counts_per_window"]["main"][UNJUDGEABLE] == 8
       and cell(j2, "M3", "main", "SSKFFSS", "U")["main_layer"]["cross_batch"].endswith("/ B NOT_READ"))
    lv2 = companion_tables(*r2[:3], bases)[3]; cc2 = concentration_table(*r2[:3], mass, idx); cl2 = concentration_by_length(*r2[:3], mass)
    ls2 = next(r for r in lv2 if (r["model"], r["window"], r["sequence"], r["quantity"]) == ("M3", "main", "SSKFFSS", "O"))
    ok("missing_propagates_to_level_shift_and_concentration", ls2["shift_hepta_minus_penta"] == UNJUDGEABLE and ls2["shift_hepta_minus_tri"] == UNJUDGEABLE
       and ls2["missing"].count(":NOT_READ") == 3 and row(cc2, "M3", "SSKFFSS", "r4")["missing"].startswith("NOT_READ:readout missing")
       and row(cc2, "M3", "SSKFFSS", "r4").get("c_mM") is None and row(cc2, "M3", "SSKFFSS", "r1")["c_mM"] == 145.0
       and g(cl2, "M3", "main", "SSKFFSS", "hepta")["c_mM"] is None and g(cl2, "M3", "main", "SSKFFSS", "hepta")["missing"].count(":NOT_READ") == 3
       and g(cl2, "M3", "main", "SSKFFSS", "penta")["c_mM"] is not None)
    ok("refuses_incomplete_without_flag", refused(lambda: load({n: files[n] for n in NODES if n != "xb3n"}), "readout_missing_refused_without_allow_incomplete:xb3n"))
    # (b) stream break on bj2 after 4 runs: read runs held (transport anomaly), run 5 transport interrupted, the rest read not reached
    rb = rs_by["bj2"]; fb = stream("bj2", rb[:4], tail=[{"event": "RUN_START", "run": rb[4]["run"]}, {"event": "STREAM_CORRUPT"}, {"event": "SSH_CLOSED", "returncode": 0}])
    r3 = load({**files, "bj2": fb}, inc=True); j3 = judge(*r3[:3], layers)
    ok("transport_break", sum(1 for k, v in r3[2].items() if "TRANSPORT_ANOMALY_CHECK_UNDER_A9" in v) == 4 and r3[3]["bj2"]["status"] == "TRANSPORT_ANOMALY_CHECK_UNDER_A9"
       and r3[1][("M2",) + tuple(rb[4]["run"].split("_"))]["upstream_cause"] == "transport interrupted: no completion record after RUN_START"
       and sum(1 for m in r3[1].values() if m["node"] == "bj2" and m.get("upstream_cause") == "read not reached") == 4
       and "TRANSPORT_ANOMALY_CHECK_UNDER_A9" in cell(j3, "M2", "main", "SSKFFSS", "d")["release_hold"])
    # (c) decode stop: TECHNICAL_STOP for that run only, rest read not reached (node read stopped: ...), no hold
    rx = rs_by["xb1n"]; stop_tail = [{"event": "RUN_START", "run": rx[5]["run"]}, {"event": "READOUT_STOP_NOT_PRODUCTION_FAILURE", "error": "RuntimeError:x"},
                                     {"event": "SSH_CLOSED", "returncode": 0}]
    r4 = load({**files, "xb1n": stream("xb1n", rx[:5], tail=stop_tail)}, inc=True)
    ok("decode_stop_is_technical_stop_of_that_run_only", [m["run"] for m in r4[1].values() if m["code"] == "TECHNICAL_STOP"] == [rx[5]["run"]]
       and sum(1 for m in r4[1].values() if m["code"] == "NOT_READ" and m["upstream_cause"].startswith("read not reached (node read stopped:")) == 3 and not r4[2])
    # (d) excluded run (no PASS receipt): NOT_READ with the quoted status; batch A not evaluable everywhere, including the tripeptide-only cell
    c5 = json.loads(json.dumps(cand)); c5["excluded_not_bound"] = {"m2.1": {"SSFKFSS_r2": "B3_RUN_TECHNICAL_FAIL"}}
    c5["runs"]["m2.1"] = [c for c in c5["runs"]["m2.1"] if c["run"] != "SSFKFSS_r2"]; c5["programs"]["m2.1"]["n_runs"] = 8
    p5 = td / "candidate5.json"; p5.write_text(json.dumps(c5)); s5 = sha(p5)
    f5 = {n: stream(n, [r for r in rs_by[n] if r["run"] != "SSFKFSS_r2" or n != "m2.1"], cs=s5) for n in NODES}
    r5 = load(f5, c5, s5); j5 = judge(*r5[:3], layers); d5 = cell(j5, "M2", "main", "SSKFFSS", "d")
    ok("excluded_run_quoted_not_read", r5[1][("M2", "SSFKFSS", "r2")] == {"run": "SSFKFSS_r2", "node": "m2.1", "code": "NOT_READ", "upstream_cause": "B3_RUN_TECHNICAL_FAIL"}
       and d5["derived_label"] == NOT_EVALUABLE and d5["main_layer"]["cross_batch"] == "A NOT_READ / B same-direction range separated"
       and d5["within_cross_batch"] == "A NOT_READ / B SSFKFSS longer (range separated)" and d5["scales"]["s7_C7_A_minus_B_abs"] is None
       and cell(j5, "M2", "main", "SSFFKSS", "O")["derived_label"] == NOT_EVALUABLE and cell(j5, "M2", "late", "SSFFKSS", "O")["main_layer"] is None
       and set(j5["models"]["M2"]["main_labels"].values()) == {NOT_EVALUABLE})
    # (e) SUPPORT_INSUFFICIENT: no O-covered frame in one run x window -> only that window's O cells; d, U, A unaffected
    rq = [dict(r) for r in rs_by["xb1n"]]; i0 = next(i for i, r in enumerate(rq) if r["run"] == "SSFKFSS_r1")
    rr = json.loads(json.dumps(rq[i0])); rr["layers"]["main"]["run_mean"]["O_frames_with_coverage"] = 0; rq[i0] = rr
    r6 = load({**files, "xb1n": stream("xb1n", rq)}); j6 = judge(*r6[:3], layers)
    ok("support_insufficient_only_O_of_that_window", cell(j6, "M3", "main", "SSKFFSS", "O")["derived_label"] == NOT_EVALUABLE
       and cell(j6, "M3", "main", "SSKFFSS", "O")["batch_A"]["missing_codes"] == ["SUPPORT_INSUFFICIENT"] and cell(j6, "M3", "late", "SSKFFSS", "O")["derived_label"] == LABEL_CONT
       and cell(j6, "M3", "main", "SSKFFSS", "d")["derived_label"] == LABEL_CONT and j6["models"]["M3"]["main_labels"]["SSKFFSS:O"] == NOT_EVALUABLE)
    # (f) QC hold (A9) propagates to cells, model level, embedding rows, level shifts and both concentration tables
    rh = [dict(r) for r in rs_by["xb3n"]]; rh[0] = dict(rh[0], final_xtc_vs_GRO_qc={"agreement_within_0_002nm": False})
    r7 = load({**files, "xb3n": stream("xb3n", rh)}); j7 = judge(*r7[:3], layers); key = ("M3",) + tuple(rh[0]["run"].split("_"))
    lv7 = companion_tables(*r7[:3], bases)[3]; cc7 = concentration_table(*r7[:3], mass, idx); cl7 = concentration_by_length(*r7[:3], mass)
    ok("qc_hold_propagates", r7[2] == {key: ["A9_qc_600ns"]} and "A9_qc_600ns" in j7["models"]["M3"]["release_hold"]
       and "A9_qc_600ns" in cell(j7, "M3", "main", "SSKFFSS", "O")["release_hold"] and cell(j7, "M3", "main", "SSKFFSS", "O")["derived_label"] == LABEL_CONT
       and not cell(j7, "M3", "main", "SSFFKSS", "O")["release_hold"]
       and any("A9_qc_600ns" in s["release_hold"] for s in j7["embedding_shift"]["rows"])
       and next(r for r in lv7 if (r["model"], r["sequence"], r["quantity"], r["window"]) == ("M3", key[1], "O", "main"))["release_hold"] == "A9_qc_600ns"
       and row(cc7, *key)["release_hold"] == "A9_qc_600ns" and g(cl7, "M3", "main", key[1], "hepta")["release_hold"] == "A9_qc_600ns")
    # outputs: rendered, written O_EXCL 0444, a second write refused
    meta, jj, texts = tabulate(runs, missing, holds, facts, layers, bases, mass, tf, idx, {"self_test": True})
    out = td / "out"; write_outputs(out, texts)
    modes = {p.name: oct(p.stat().st_mode & 0o777) for p in out.iterdir()}
    again = False
    try: write_outputs(out, texts)
    except FileExistsError: again = True
    cells_tsv = list(csv.DictReader(io.StringIO(texts["hepta3_cells.tsv"]), delimiter="\t"))
    ok("outputs_written_once_0444", meta["status"] == "JUDGED_COMPLETE_INPUT" and len(modes) == 10 and set(modes.values()) == {"0o444"} and again
       and len(cells_tsv) == 32 and {r["derived_label"] for r in cells_tsv} == {LABEL_BACK, LABEL_TRI_SAME, LABEL_CONT, LABEL_REV, UNRESOLVED}
       and {r["main_cross_batch"] for r in cells_tsv} >= {NO_PENTA} and {r["tri_cross_batch"] for r in cells_tsv} >= {NO_TRI}
       and len(texts["hepta3_concentration.tsv"].splitlines()) == 73 and len(texts["hepta3_concentration_by_length.tsv"].splitlines()) == 37
       and meta["frame"]["order"][1] == "main_transfer_layer_pentapeptide" and meta["concentration"]["statement"] == CONC_STATEMENT)
    print(json.dumps({"self_test": "PASS", "n_checks": len(checks), "checks": checks, "note_final": NOTE_SHA != "__NOTE_SHA__",
                      "payload_final": PAYLOAD_SHA != "__PAYLOAD_SHA__", "tmp": str(td)}, ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--build", action="store_true"); ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--check-note"); ap.add_argument("--tmp")
    ap.add_argument("--readout", action="append", default=[]); ap.add_argument("--candidate"); ap.add_argument("--out")
    ap.add_argument("--allow-incomplete", action="store_true"); ap.add_argument("--tpr-check", action="append", default=[])
    ap.add_argument("--receipts", action="append", default=[])
    a = ap.parse_args()
    if a.self_test: self_test(a.tmp)
    elif a.check_note:
        check_pins(); lay = reference_layers()[0]; check_note_text(Path(a.check_note).read_text(encoding="utf-8"), lay)
        print(json.dumps({"note_rows_check": "PASS", "note": a.check_note, "sha256": sha(a.check_note)}, ensure_ascii=False))
    elif a.build:
        paths = dict(x.split("=", 1) for x in a.readout); require(a.candidate and a.out, "build_needs_candidate_out")
        m, _ = build(paths, a.candidate, a.out, a.allow_incomplete, a.tpr_check, a.receipts)
        print(json.dumps({"status": m["status"], "out": a.out}, ensure_ascii=False))
    else: ap.print_help()
