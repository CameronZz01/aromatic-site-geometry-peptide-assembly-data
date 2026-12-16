"""v2 of second_paper_penta8h_tables_20261004.py (62073dc4..., kept unchanged): identical except the adapted-M3 G1 tripeptide-high layer
(note v2 §4.6), the draft pin (paper2_eight_pentapeptides_high_concentration_preread_note_draft_v2_2026-10-04.md) and the self-test checks for both. v1 had no M3 G1 in
its high source (judge_S1S2_20260929.json) and wrote it as missing; v2 takes M3-B1 (KFF / FKF / FFK s1-s3) from paper2_M3_local_geometry_and_sharing_
2026-09-07.json (8035ba63...; O, d, U, A per run and window) and M3-B2 (s4-s6) from paper2_derived/B2_18run_20260910/readout_m3.jsonl
(fe801208...), pooled B1 + B2 as the other M3 groups of judge_S1S2. B2 was read with the frozen kernel c54821fa... (the kernel of
judge_S1S2); B1 on 09-07 with its predecessors (contact second_paper_aromatic_partners_20260906.py 2969ccc8..., geometry
second_paper_geometry_overlap_kernel_20260907.py 9b363b30...), which the 09-10 regression paper2_site_kernel_regression_2026-09-10.json
(b4475bd4..., PASS) showed equal to the frozen kernel bit for bit on (3,3) PHE layouts and frame by frame on nine real M2-B1 runs;
same scanner, reader wrapper, 1 ns grid and windows. Description layer only (C3_high and the differences / sign relations built on it);
no category uses it. Finalize THIS file (derive_penta8h_readout.py --judge-final, two lines).

Judge and tables for penta8h, the eight pentapeptides at the high condition package (N = 1200), 2026-10-04. Implements §3-§5 and §4.6-§4.7
of paper2_eight_pentapeptides_high_concentration_preread_note_2026-10-04.md (NOTE_SHA '__NOTE_SHA__' until final) and nothing else: no test, no threshold, no p value, no
label across windows. Input: the per-arm readouts of second_paper_penta8h_readout_payload_20261004.py (PAYLOAD_SHA '__PAYLOAD_SHA__' until the
payload carrying the final NOTE_SHA, its _final copy, exists) and its candidate. --build refuses while either sha is a placeholder. Written from
the penta5x judge v2 second_paper_penta5x_tables_v2_20261004.py (999ca0bb..., not modified): readout loading, missing codes, holds, per-batch
categories, cross-batch names, replicate support and the concentration / ion table are that code with the program key = ARM (twelve arms) and
N = 1200; the frozen-table reading of the G1 and G4 families follows the penta3 / pentag4 judges (per-run full-precision values of their judge
records, cross-checked against their runs tables at six decimals). The condition-package layer, the reference rule, the full-process table and
the level shifts are the additions of the note. Under the user's 10-04f (AUTHOR_INPUT_20261004f_expand_parallel_8penta_highlow.md, 266f0a8b...):
:52 condition-package comparison, :82 three layers, :84, :88, :90 no hard gate, :92 denominators, :98 concentrations, :117, :119.

Families (note §4.1), per model (M2, M3) x window (main 0.5-299.5 ns primary; late 300.5-599.5 ns separately) x quantity (O, d, U, A); 96 cells:
  G1a SFKFS-SKFFS, G1b SFKFS-SFFKS, G4 SWKWS-SKWWS, G4-13 SWKWS-SWWKS, G4-adj SKWWS-SWWKS, G6 SWFDS-SWDFS; high: within each batch three
  v three (A r1-r3, B r4-r6; the three G4 sequences are in one arm), pooled 6 v 6 companion.
  - reference direction per cell (note §4.2): the low-pentapeptide cell of the same family / model / window / quantity, when both low batches
    are strictly range-separated the same way; else none (exploratory). G1a / G1b / G4 from the pinned penta3 / pentag4 judge records (directions
    re-derived and equal to REF_DIR; the note table parsed row by row); G4-13 / G4-adj / G6 from the penta5x judge record given at build
    (--penta5x-judge FILE=SHA; its note sha = PENTA5X_NOTE_SHA), the SWWKS families' low cells being cross-round (tag ·reference is a cross-round low-concentration cell);
    absent or incomplete record -> those families' low layer 'low-concentration readout absent: not reported' (or the record status), high in-round comparison reported;
  - per batch same-direction range separation / reverse range separation / unresolved at full precision; exploratory 'separation (<focal> higher/lower or longer/shorter)·exploratory'; cross-batch names
    same-direction range separation in both batches / reverse range separation in both batches or the literal batch pair (a missing batch written with its missing code); replicate support over 2;
  - condition package: C_high (A, B, pooled), C_low (A, B, pooled), dC_cond = C_high(pooled) - C_low(pooled) (unpaired), |C_high| - |C_low|
    for non-zero same-sign pooled values (larger at high concentration / smaller at high concentration), scales |C_high(A) - C_high(B)| and |C_low(A) - C_low(B)|, wording
    'magnitude change does not exceed the existing batch scales' when |dC_cond| <= the larger scale;
  - model level (main window, one sentence per family x model): 'In the primary window, the joint O, d direction of <family> under this model in the high-concentration condition package is the same as in the low-concentration pentapeptides' when both
    O and d are same-direction range separation in both batches; 'not evaluable' with a missing batch; 'not applicable (...)' without low reads; else listed cell by cell;
  - full-process table (note §4.6; description only): C3_low, C3_high, C5_low, C5_high (pooled) and the four differences, sign relations C5 v C3
    per package; tripeptides from the low full table (B3+B4), the high judge record judge_S1S2_20260929.json (M2 B2+B2', M3 B1+B2; its M3 has no
    G1, which comes from the 09-07 M3-B1 and 09-27 M3-B2 readouts, pooled B1+B2),
    and for WKW-WWK / KWW-WWK the WWK judge record (--wwk-judge FILE=SHA; its note sha = WWK_NOTE_SHA; C re-derived from the tripeptide tables).
Companions: per-run and per-block tables; concentration per run x window (c, 2c, 5c, beads x c, c*M/1000 g/L with M from passing production TPR
check receipts (--tpr-check; none -> empty column), NA / CL from local run-receipt copies matched by the readout's receipt sha256 (--receipts;
none -> empty), direction NA - CL = -1200 q and salt pairs min(NA, CL) v 723, M2 ITP sha v the predicted in-run sha); concentrations by
condition (high v low pentapeptide, tripeptide cores); per-sequence batch offsets (high B - A beside low B - A); per-sequence level shifts
high - low (6 v 6, unpaired). Missing codes TECHNICAL_STOP / NOT_READ (upstream cause quoted) / SUPPORT_INSUFFICIENT and RELEASE_HOLD (600 ns QC
A9; an arm's transport anomaly) as penta5x; never filled with 0, never re-judged on fewer runs.

  --build --readout ARM=FILE ... --candidate F --out NEW_DIR [--allow-incomplete] [--tpr-check F ...] [--receipts DIR ...]
          [--penta5x-judge FILE=SHA [--penta5x-runs FILE=SHA]] [--wwk-judge FILE=SHA]
  --check-note FILE      the §4.2 row and phrase check of a note text (e.g. the final note before NOTE_SHA is filled)
  --self-test [--tmp DIR]
"""
from __future__ import annotations
import argparse, csv, datetime, hashlib, io, json, math, os, re, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
D2 = HERE / "paper2_derived"
NOTE = HERE / "paper2_eight_pentapeptides_high_concentration_preread_note_2026-10-04.md"
NOTE_SHA = "60691579c94889cece52a962cfee479a3b2cf88e9c45c3ae69425f2eb1510b6f"                                    # filled once the note is final; build refuses until then
PAYLOAD = HERE / "second_paper_penta8h_readout_payload_20261004_final.py"
PAYLOAD_SHA = "f82ba414067943facb633da8b6b188a26271093ef3487f51524d3c054ab7525b"                              # the payload carrying the final NOTE_SHA (its _final copy); build refuses until filled
PLACEHOLDERS = ("__NOTE_SHA__", "__PAYLOAD_SHA__")
DRAFT_NOTE = HERE / "paper2_eight_pentapeptides_high_concentration_preread_note_draft_v2_2026-10-04.md"      # self-test only (same §4.2 rows as the final)
DRAFT_SHA = "9029599b0238bb0f1575c1912b69d88e9ca034475fff0bc125e156aba1ae2b5b"
PENTA5X_NOTE_SHA = "cf8934d216f5012b0a34a159865bac9f34a4216fef84890ccd38896f8700cfe1"    # paper2_SWWKS_and_G6_pentapeptide_preread_note_2026-10-04.md (final, 19:59:02Z)
PENTA5X_SCHEMA = "second-paper-penta5x-judge-v0.1"
WWK_NOTE_SHA = "10cea0ef26e62386d0f1a9f0520b0267e4beb75e64c437f7d1fb7afa45e5c57c"        # paper2_WWK_tripeptide_preread_note_2026-10-04.md (final)
WWK_SCHEMA = "second-paper-wwk-judge-v0.1"
TRI_TABLE = D2 / "LOW_B34_full_table_20260928.tsv"
HIGH_RECORD = D2 / "HIGH_S1S2_20260929" / "judge_S1S2_20260929.json"
P3T, G4T = D2 / "PENTA3_READOUT_20261002" / "tables", D2 / "PENTAG4_READOUT_20261003" / "tables"
P3_JUDGE, P3_RUNS, G4_JUDGE, G4_RUNS = P3T / "penta3_judge.json", P3T / "penta3_runs.tsv", G4T / "pentag4_judge.json", G4T / "pentag4_runs.tsv"
P3_NOTE_SHA = "5e20f220ff3c6579d7efcea53a3df22ea8f37e718795769a4bee08c5e887b416"
G4_NOTE_SHA = "0010178c8e2799571e0ed47dccbdf7d1c4d196e1c819eb0f8806bf0c510ed085"
TPR_CHECKER = D2 / "PENTA8H_source_20261004" / "bin" / "penta8h_tpr_check.py"
M3_G1_B1 = HERE / "paper2_M3_local_geometry_and_sharing_2026-09-07.json"            # M3-B1 KFF / FKF / FFK s1-s3, 09-07 read (O, d, U, A; main and late)
M3_G1_B2 = D2 / "B2_18run_20260910" / "readout_m3.jsonl"              # M3-B2 KFF / FKF / FFK s4-s6, 09-27 read (paper2_M3-B2_test_results_2026-09-27.md)
KERNEL_REGRESSION = HERE / "paper2_site_kernel_regression_2026-09-10.json"         # frozen kernel c54821fa == the 09-07 kernels on (3,3) PHE layouts
PINS = {TRI_TABLE: "3c129e97d8e5bcaaaf255adcb5aa926006ce9f86d5ec086c69cd826ec5d51848",
        HIGH_RECORD: "2c29ebbfd8d1587b4c052b388f172e4ab06822ffccc1170c6b44070fe632b481",
        P3_JUDGE: "0edceb7076eeb19ffdfb72d81711ed68ef943afe6a2c92b0429a2c3be645cf91",
        P3_RUNS: "d29f1b5608feddb3fd101483ece07c837a8f4ecacfb213a46f25ec85558651d7",
        G4_JUDGE: "c12cbb51a37d9fecba2ee2ffee8703fcf21c0ee9a41538235ba53e0a9619a7e8",
        G4_RUNS: "94638e15e122eea4213996446c6b8976e215923469e1cd33a39a711759655b51",
        TPR_CHECKER: "59041e615e5d676ad83e5ac44043e58f4c0b5c77a02805b7376ea44a9b99f340",
        M3_G1_B1: "8035ba63cd28ed3aabc6ada5a8dfc1bf172ba94153cd8b7ffc481496ca0b154d",
        M3_G1_B2: "fe8012086c32502ec007d4716dc75c4fe2dcb41bbe292c98ffc78184cdefc9df",
        KERNEL_REGRESSION: "b4475bd4fb000827da1b72f466f115ed0eb83fc2f7a20fc8e49a9a1fa09ef7f0"}
FROZEN_KERNEL_SHA, SCANNER_SHA, M3_READER_SHA = ("c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416",
                                                 "521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3",
                                                 "4c45f5d369f43a64f5565a6bb8746ef05665fa5d5e44ce7bede7b0476b61745c")
B1_KERNELS = {"contact": "2969ccc80cc24235af673f5e7dc27b927fb4d24260d7833ea35fb753280fa790", "geometry": "9b363b30b121404209908daa0bed4b032df9a53f6ec8c7280a1ea32ec79dceba"}
B1_DECLARED_MEANS = {"O": (0.123, 0.353, 0.132), "d": (1.018, 0.616, 0.999)}   # paper2_preread_statement_2026-09-10.md :25, adapted-M3 KFF / FKF / FFK main
MODELS = ("M2", "M3")
SEQS = ("SKFFS", "SFKFS", "SFFKS", "SKWWS", "SWKWS", "SWWKS", "SWDFS", "SWFDS")
GROUP = {"SKFFS": "G1", "SFKFS": "G1", "SFFKS": "G1", "SKWWS": "G4", "SWKWS": "G4", "SWWKS": "G4", "SWDFS": "G6", "SWFDS": "G6"}
ARMS = {f"{m}_PENTA8H_{g}_HIGH_{h}": (m, g, h) for m in MODELS for g in ("G1", "G4", "G6") for h in ("A", "B")}
BATCHES = {"A": ("r1", "r2", "r3"), "B": ("r4", "r5", "r6")}; ALL6 = BATCHES["A"] + BATCHES["B"]
TRI_BATCHES = {"B3": ("s7", "s8", "s9"), "B4": ("s10", "s11", "s12")}
TRI_HIGH_BATCHES = {"M2": {"B2": ("s4", "s5", "s6"), "B2′": ("s13", "s14", "s15")}, "M3": {"B1": ("s1", "s2", "s3"), "B2": ("s4", "s5", "s6")}}
HIGH_BATCH_NAME = {"B2": "B2", "B2prime": "B2′", "B1": "B1"}
WINDOWS = {"main": (0.5, 299.5), "late": (300.5, 599.5)}
QUANT = {"O": "O_mean_covered_peptides", "d": "distance_mean_nm", "U": "aromatic_partner_degree_all_peptides", "A": "residue_contact_degree_all_peptides"}
TRI_COL = {"O": "O", "d": "d_mean_nm", "U": "aromatic_partner_degree", "A": "A_residue_contact_degree"}
HIGH_COL = {"O": "O", "d": "d", "U": "partners", "A": "A"}
RUNS_COL = {"O": "O", "d": "d_mean_nm", "U": "U", "A": "A"}
FAM = {"G1a": {"label": "G1a SFKFS−SKFFS", "focal": "SFKFS", "ref": "SKFFS", "low": "penta3", "tri": ("FKF", "KFF"), "cross_round_low": False},
       "G1b": {"label": "G1b SFKFS−SFFKS", "focal": "SFKFS", "ref": "SFFKS", "low": "penta3", "tri": ("FKF", "FFK"), "cross_round_low": False},
       "G4": {"label": "G4 SWKWS−SKWWS", "focal": "SWKWS", "ref": "SKWWS", "low": "pentag4", "tri": ("WKW", "KWW"), "cross_round_low": False},
       "G4_13": {"label": "G4-13 SWKWS−SWWKS", "focal": "SWKWS", "ref": "SWWKS", "low": "penta5x", "p5x_family": "W13", "tri": ("WKW", "WWK"),
                 "cross_round_low": True},
       "G4_adj": {"label": "G4-adj SKWWS−SWWKS", "focal": "SKWWS", "ref": "SWWKS", "low": "penta5x", "p5x_family": "WADJ", "tri": ("KWW", "WWK"),
                  "cross_round_low": True},
       "G6": {"label": "G6 SWFDS−SWDFS", "focal": "SWFDS", "ref": "SWDFS", "low": "penta5x", "p5x_family": "G6", "tri": ("WFD", "WDF"), "cross_round_low": False}}
LABEL_FAM = {v["label"]: k for k, v in FAM.items()}
P5X_FAM = {v["p5x_family"]: k for k, v in FAM.items() if v["low"] == "penta5x"}
_G1 = {"O": "above", "d": "above", "U": "above", "A": "above"}
REF_DIR_FROZEN = {}      # (family, model, window, quantity) -> direction of the low pentapeptide cell (note §4.2); equal in both windows here
for _w in WINDOWS:
    for _q, _d in {"O": "above", "d": "above", "U": "above", "A": "above"}.items(): REF_DIR_FROZEN[("G1a", "M2", _w, _q)] = _d
    for _q, _d in {"O": "above", "d": "below", "U": "above", "A": "above"}.items(): REF_DIR_FROZEN[("G1a", "M3", _w, _q)] = _d
    for _q, _d in {"O": None, "d": "above", "U": "above", "A": "above"}.items(): REF_DIR_FROZEN[("G1b", "M2", _w, _q)] = _d
    for _q, _d in {"O": "above", "d": "below", "U": "above", "A": "above"}.items(): REF_DIR_FROZEN[("G1b", "M3", _w, _q)] = _d
    for _q, _d in {"O": "above", "d": "below", "U": None, "A": "above"}.items(): REF_DIR_FROZEN[("G4", "M2", _w, _q)] = _d
    for _q, _d in {"O": "above", "d": "below", "U": "below", "A": "above"}.items(): REF_DIR_FROZEN[("G4", "M3", _w, _q)] = _d
SITE_COUNTS = {"M2": {"SKFFS": [3, 3], "SFKFS": [3, 3], "SFFKS": [3, 3], "SKWWS": [4, 4], "SWKWS": [4, 4], "SWWKS": [4, 4], "SWDFS": [4, 3], "SWFDS": [4, 3]},
               "M3": {"SKFFS": [3, 3], "SFKFS": [3, 3], "SFFKS": [3, 3], "SKWWS": [5, 5], "SWKWS": [5, 5], "SWWKS": [5, 5], "SWDFS": [5, 3], "SWFDS": [5, 3]}}
E_ITP_M3 = {"SKFFS": "c79ffddc783ef4a93c62c6555991587540ff1c249185df30a8eac571853e45f9", "SFKFS": "1c1bb19d448799251e8691a4dbd016653640179cb4af16309a8291a6536506a8",
            "SFFKS": "348cf7a4431ed9cf87b2c21c81589ce86458809b1e6bd1f369eecfdd1bfe11b2", "SKWWS": "8ccd58bd591b4cc337e0971a40ca448f9adf3071042c8e1f4b10060ecd0725c9",
            "SWKWS": "b16f76920cb43a9583d8b8124a9da9237bb23b4fd34143777ab4472327593147", "SWWKS": "362804600995c64b88ee40d2a8a118c43fcf7462ead933ed099e320b1e827536",
            "SWDFS": "b13901619772e80c1e79d691121eb4a565e7867fec42b2951164d59f164220dc", "SWFDS": "4b51ee77405a613e76c8338ada7cef91335dfa53eb911b87a266a07f594ee44b"}
#            E PEP_0.itp of the three topology receipts (P8 §4 :117-126)
M2_ITP_PREDICTED = {"SKFFS": "307319c0bc60a494347a40d638064866081afd98e9d38cdac3adfb3dd450c1c9", "SFKFS": "8b54ce9d14574b5fd2e354081765444b43c576bfc4c8a96311dad47840fece85",
                    "SFFKS": "f28b9e5157e6eee3803c27b0427b5697033225bc21cf74b4cd7545dd5ca44494", "SKWWS": "f63af2470bd3b45c00e079aced49f73a601e618cada56c5e5f6c30e9880099f6",
                    "SWKWS": "237ff9006ca954912692094f213b5201f55cd89fe4ca260cf30eb26893369377", "SWWKS": "069b9b5fed130b465b687c63e28b9f8f763b655570a5d3cbd4d9759c29e54bf0",
                    "SWDFS": "c8bedcfaf15a728a4222005ab255474d730f1ac07bded946f5985e2a8ad095ea", "SWFDS": "abd49431e3a57ca9a9fc9dbf5a9f7b0517a802a5ed8a039625407c07a7a25412"}
#            in-run PEP_A.itp (P8 §4 :104-113); reported only
BEADS = {"M2": {s: {"G1": 15, "G4": 17, "G6": 15}[GROUP[s]] for s in SEQS}, "M3": {s: {"G1": 15, "G4": 19, "G6": 16}[GROUP[s]] for s in SEQS}}   # P8 §1 :32
MASS_EXPECTED = {"M2": {s: {"G1": 918.0, "G4": 1008.0, "G6": 891.0}[GROUP[s]] for s in SEQS},
                 "M3": {s: {"G1": 864.0, "G4": 828.0, "G6": 792.0}[GROUP[s]] for s in SEQS}}                                             # P8 §1 :33
CHARGE = {s: (-1 if GROUP[s] == "G6" else 1) for s in SEQS}                                                                              # P8 §1 :34
TRI_CORE = {"SKFFS": "KFF", "SFKFS": "FKF", "SFFKS": "FFK", "SKWWS": "KWW", "SWKWS": "WKW", "SWWKS": "WWK", "SWDFS": "WDF", "SWFDS": "WFD"}
N, N_LOW, N_SALT_PAIRS, AVOGADRO_NM3 = 1200, 600, 723, 0.602214076
TPR_SCHEMA, TPR_PASS = "second-paper-penta8h-tpr-check-receipt-v0.1", "PENTA8H_TPR_CHECK_PASS"
NA_NAMES, CL_NAMES = ("NA", "NA+"), ("CL", "CL-")
CAT_ZH = {"same_direction_separated": "same-direction range separation", "reverse_separated": "reverse range separation", "unresolved": "unresolved"}
CROSS_TAG = "·reference is a cross-round low-concentration cell"
SENTENCE = "In the primary window, the joint O, d direction of {fam} under this model in the high-concentration condition package is the same as in the low-concentration pentapeptides"
LISTED = "listed cell by cell (the primary-window O and d cells are not both same-direction range separation in both batches; not recorded as a failure)"
NOT_EVALUABLE = "not evaluable"
LOW_ABSENT = "low-concentration readout absent: not reported"
UNJUDGEABLE = "cannot be judged"
SCALE_WORDING = "magnitude change does not exceed the existing batch scales"
SCALE_ABOVE = "|ΔC_cond| larger than both scale references"
UNRESOLVED_SHIFT = "unresolved shift"
INDEPENDENCE = "cells of the same model share trajectories, not independent validation; SFKFS, SWKWS, SKWWS, SWWKS each enter two families"
PACKAGE_NOTE = "condition-package comparison: N 600→1200, nominal peptide concentration, counterion number and system composition change together; unpaired; not a pure concentration effect"
SHARED_LOW = "the two low-concentration batches are both compared against the same six runs of the 10-03 round (cross-round); the two batches are not two independent replicates"
M3_G1_HIGH_SOURCE = "M3 G1 tripeptide high-concentration: B1 (s1–s3, 09-07 readout) + B2 (s4–s6, 09-27 readout) pooled; for kernel equivalence see the 09-10 kernel regression"
TRI_HIGH_ABSENT = "tripeptide high-concentration readout missing"
WWK_ABSENT = "WWK judge record absent: not reported"
REQUIRED_PHRASES = ("condition-package comparison", "same-direction range separation in both batches", "reverse range separation in both batches", CROSS_TAG, SCALE_WORDING, LOW_ABSENT, SENTENCE.format(fam="<family>"),
                    UNRESOLVED_SHIFT, "not independent validation")
BINDING_STOP_RUN = re.compile(r"binding_stop_before_any_decode:([A-Z]+_r\d+):")
ROW_RE = re.compile(r"^\| (G1a SFKFS−SKFFS|G1b SFKFS−SFFKS|G4 SWKWS−SKWWS|G4-13 SWKWS−SWWKS|G4-adj SKWWS−SWWKS|G6 SWFDS−SWDFS) \| (M2|M3) \| "
                    r"(O|d|U|A) \| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \| ([^|]+) \|$")
PAIR_RE = re.compile(r"^([+−][0-9]+\.[0-9]+)\((\+|−|overlap)\) / ([+−][0-9]+\.[0-9]+)\((\+|−|overlap)\)$")
SYM = {"above": "+", "below": "−", "overlap": "overlap"}
PENDING = "pending penta5x judge record"


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mean(v): return math.fsum(v) / len(v)


def require(cond, msg):
    if not cond: raise ValueError(msg)


def check_pins(pins=None):
    for p, h in (pins or PINS).items(): require(sha(p) == h, "pinned_source_drifted:" + str(p))


def check_final():
    require(NOTE_SHA not in PLACEHOLDERS and PAYLOAD_SHA not in PLACEHOLDERS, "placeholder_sha_refused:NOTE_SHA/PAYLOAD_SHA")
    require(sha(NOTE) == NOTE_SHA, "note_sha_ne_pin")


def sep(f, g):
    if min(f) > max(g): return "above"
    if max(f) < min(g): return "below"
    return "overlap"


def word(q, d): return ({"above": "longer", "below": "shorter"} if q == "d" else {"above": "higher", "below": "lower"})[d]


def sign_rel(a, b):
    if a is None or b is None: return UNJUDGEABLE
    if a == 0 or b == 0: return "has 0"
    return "same sign" if (a > 0) == (b > 0) else "opposite sign"


def num(v, dec): return (("%+." + str(dec) + "f") % v).replace("-", "−")


# ---------------------------------------------------------------- tripeptide layers (pinned): low full table and the high judge record
def tri_low_runs(table=TRI_TABLE):
    with open(table, encoding="utf-8", newline="") as fh:
        rows = [q for q in csv.DictReader(fh, delimiter="\t") if q["sequence"] in ("FKF", "KFF", "FFK", "WKW", "KWW", "WFD", "WDF") and q["block"] == "run"]
    out = {(q["model"].upper(), q["sequence"], q["batch"], q["replicate"], q["window"]): q for q in rows}
    require(len(out) == 2 * 7 * 6 * 2, "tri_table_runs_ne_168:%d" % len(out))
    return out


def tri_low_six(tl, model, seq, w, q):
    return [float(tl[(model, seq, bt, r, w)][TRI_COL[q]]) for bt, reps in TRI_BATCHES.items() for r in reps]


def m3_g1_high_sources():
    """adapted-M3 KFF / FKF / FFK at the high package: B1 s1-s3 (09-07 geometry record) and B2 s4-s6 (09-27 readout), per run {window: values};
    the caliber evidence is checked: frozen kernel and scanner on B2, the 09-07 scanner / reader / kernels on B1, the 09-10 regression PASS."""
    g = json.loads(KERNEL_REGRESSION.read_text(encoding="utf-8"))
    require(g.get("verdict") == "PASS" and g.get("kernel_sha256") == FROZEN_KERNEL_SHA and g.get("worst_frame_level_abs_diff_old_vs_new") == 0.0
            and g.get("worst_run_mean_abs_diff_saved_vs_new") == 0.0, "kernel_regression_ne_pass")
    b1 = json.loads(M3_G1_B1.read_text(encoding="utf-8")); st = b1["start_record"]
    require(b1.get("status") == "NINE_RUNS_COMPLETE_EXPLORATORY" and b1["terminal"].get("n_runs") == 9 and b1["ssh_close"].get("returncode") == 0
            and st.get("scanner_sha256") == SCANNER_SHA and st.get("kernel_module_sha256") == B1_KERNELS["contact"]
            and st["definitions"].get("parent_reader_sha256") == M3_READER_SHA and b1["methods"]["kernel"]["sha256"] == B1_KERNELS["geometry"],
            "m3_g1_b1_record_ne")
    rows = [json.loads(x) for x in M3_G1_B2.read_text(encoding="utf-8").splitlines()]; s2 = [e for e in rows if e["event"] == "READOUT_START"]
    require(len(s2) == 1 and s2[0].get("kernel_sha256") == FROZEN_KERNEL_SHA and s2[0].get("scanner_sha256") == SCANNER_SHA
            and [e.get("n_runs") for e in rows if e["event"] == "ALL_COMPLETE"] == [9] and rows[-1].get("event") == "SSH_CLOSED"
            and rows[-1].get("returncode") == 0, "m3_g1_b2_readout_ne")
    src = {**{x["run"]: ("B1", x) for x in b1["runs"]}, **{e["result"]["run"]: ("B2", e["result"]) for e in rows if e["event"] == "RUN_READOUT_COMPLETE"}}
    require(len(src) == 18, "m3_g1_high_runs_ne_18")
    return src


def tri_high_runs():
    """M2 G1 from S1 (B2 s4-s6, B2' s13-s15), KWW / WKW / WDF / WFD both models from S2 (M2 B2 / B2', M3 B1 / B2); M3 G1 (not in this record)
    from m3_g1_high_sources(): B1 s1-s3 + B2 s4-s6, same keys."""
    j = json.loads(HIGH_RECORD.read_text(encoding="utf-8")); out = {}
    srcs = [("M2", s, j["S1"]["sequences"][s]["per_run"]) for s in ("FKF", "KFF", "FFK")]
    srcs += [(m.upper(), s, j["S2"][m]["sequences"][s]["per_run"]) for m in ("m2", "m3") for s in ("KWW", "WKW", "WDF", "WFD")]
    for model, seq, per in srcs:
        for bt, reps in TRI_HIGH_BATCHES[model].items():
            for r in reps:
                x = per[r]; require(x["status"] == "read" and HIGH_BATCH_NAME[x["batch"]] == bt and x["qc_agreement_within_0_002nm"] is True,
                                    "high_record_run_ne:%s:%s:%s" % (model, seq, r))
                for w in WINDOWS:
                    s = x["windows"][w]; require(s["n_frames"] == 300 and s["O_frames_with_coverage"] == 300, "high_record_window_ne:%s:%s:%s" % (model, seq, r))
                    for q in QUANT: out[(model, seq, r, w, q)] = float(s[HIGH_COL[q]])
                    out[(model, seq, r, w, "c")] = float(s["concentration_frame_mean_mM"])
    m3 = m3_g1_high_sources(); keys = {"O": "O_mean_covered_peptides", "d": "distance_mean_nm", "U": "aromatic_partner_degree_all_peptides",
                                       "A": "residue_contact_degree_all_peptides"}
    for seq in ("FKF", "KFF", "FFK"):
        for bt, reps in TRI_HIGH_BATCHES["M3"].items():
            for r in reps:
                b, x = m3[f"{seq}_{r}"]; require(b == bt and x["sequence"] == seq and x["final_xtc_vs_GRO_qc"]["agreement_within_0_002nm"] is True,
                                                 "m3_g1_high_run_ne:%s:%s" % (seq, r))
                for w, (s0, s1) in WINDOWS.items():
                    lay = x["layers"][w]; rm = lay["run_mean"]
                    require(lay["start_ns"] == s0 and lay["end_ns"] == s1 and rm["n_frames"] == 300 and rm["O_frames_with_coverage"] == 300,
                            "m3_g1_high_window_ne:%s:%s:%s" % (seq, r, w))
                    for q, k in keys.items(): out[("M3", seq, r, w, q)] = float(rm[k])
                    out[("M3", seq, r, w, "c")] = float(rm["concentration_frame_mean_mM"])
    for q, want in B1_DECLARED_MEANS.items():     # the 09-10 declaration printed these B1 main-window means (seen data)
        require(all(round(mean([out[("M3", s, r, "main", q)] for r in TRI_HIGH_BATCHES["M3"]["B1"]]), 3) == v for s, v in zip(("KFF", "FKF", "FFK"), want)),
                "m3_g1_b1_means_ne_declaration:" + q)
    require(len(out) == (3 * 6 + 3 * 6 + 2 * 4 * 6) * 2 * 5, "high_record_values_ne")
    return out


def tri_high_six(th, model, seq, w, q):
    ks = [(model, seq, r, w, q) for reps in TRI_HIGH_BATCHES[model].values() for r in reps]
    return [th[k] for k in ks] if all(k in th for k in ks) else None


def tri_contrast(tl, th, model, focal, ref, w, q, cond):
    if cond == "low":
        f, g = tri_low_six(tl, model, focal, w, q), tri_low_six(tl, model, ref, w, q); names = tuple(TRI_BATCHES)
    else:
        f, g = tri_high_six(th, model, focal, w, q), tri_high_six(th, model, ref, w, q); names = tuple(TRI_HIGH_BATCHES[model])
        if f is None or g is None: return None
    return {"pooled": mean(f) - mean(g), names[0]: mean(f[:3]) - mean(g[:3]), names[1]: mean(f[3:]) - mean(g[3:]), "batches": names}


# ---------------------------------------------------------------- low pentapeptide layers: frozen penta3 / pentag4 records (pinned)
def low_frozen():
    """Per-run full-precision values of SKFFS, SFKFS, SFFKS (penta3) and SKWWS, SWKWS (pentag4) from their judge records, cross-checked with the
    runs tables at six decimals; the records must be complete without holds and bound to their notes."""
    vals, recorded = {}, {}
    for path, note_sha, focal, refs in ((P3_JUDGE, P3_NOTE_SHA, "SFKFS", ("SKFFS", "SFFKS")), (G4_JUDGE, G4_NOTE_SHA, "SWKWS", ("SKWWS",))):
        j = json.loads(path.read_text(encoding="utf-8"))
        require(j.get("status") == "JUDGED_COMPLETE_INPUT" and not j.get("missing") and not j.get("release_hold") and note_sha in j["pins"].values(),
                "low_judge_not_complete_or_held:" + path.name)
        for c in j["cells"]:
            model, w, q, ref = c["model"], c["window"], c["quantity"], c["reference"]; require(ref in refs and not c["release_hold"], "low_cell_ne:" + path.name)
            recorded[(model, w, q, focal, ref)] = c["cross_batch"]
            for bt, reps in BATCHES.items():
                b = c["batch_" + bt]
                for seq, key in ((focal, focal + "_values"), (ref, "ref_values")):
                    require(len(b[key]) == 3, "low_batch_values_ne_3")
                    for rep, v in zip(reps, b[key]):
                        k = (model, seq, rep, w, q)
                        require(k not in vals or vals[k] == float(v), "low_value_disagrees:%s" % (k,)); vals[k] = float(v)
    require(len(vals) == 2 * 5 * 6 * 2 * 4, "low_values_ne_480:%d" % len(vals))
    n = 0
    for path in (P3_RUNS, G4_RUNS):
        with open(path, encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["unit"] != "run": continue
                for q, col in RUNS_COL.items():
                    require("%.6f" % vals[(r["model"], r["sequence"], r["replicate"], r["window"], q)] == r[col],
                            "low_runs_tsv_ne_judge_json:%s:%s:%s:%s:%s" % (r["model"], r["sequence"], r["replicate"], r["window"], q)); n += 1
    require(n == 480, "low_runs_tsv_rows_ne_120")
    return vals, recorded


def low_conc_frozen():
    out = {}
    for path in (P3_RUNS, G4_RUNS):
        with open(path, encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["unit"] == "run":
                    out[(r["model"], r["sequence"], r["replicate"], r["window"])] = {k: float(r[k]) for k in ("conc_molecular_mM", "conc_residue_mM", "conc_bead_mM", "conc_mass_g_per_L")}
    return out


def low_cell_from_values(f, g, fam_shared=False):
    """f, g: {batch: [values]} focal / reference; returns C per batch, separations, pooled C and the direction rule (note §4.2)."""
    out = {"A": mean(f["A"]) - mean(g["A"]), "B": mean(f["B"]) - mean(g["B"]), "sep": {h: sep(f[h], g[h]) for h in BATCHES}}
    fp = f["A"] if fam_shared else f["A"] + f["B"]; out["pooled"] = mean(fp) - mean(g["A"] + g["B"])
    s = set(out["sep"].values()); out["direction"] = s.pop() if len(s) == 1 and "overlap" not in s else None
    return out


def derived_frozen_directions(lv):
    out = {}
    for fam in ("G1a", "G1b", "G4"):
        F = FAM[fam]
        for model in MODELS:
            for w in WINDOWS:
                for q in QUANT:
                    f = {h: [lv[(model, F["focal"], r, w, q)] for r in reps] for h, reps in BATCHES.items()}
                    g = {h: [lv[(model, F["ref"], r, w, q)] for r in reps] for h, reps in BATCHES.items()}
                    out[(fam, model, w, q)] = low_cell_from_values(f, g)
    return out


# ---------------------------------------------------------------- penta5x judge record (optional; families G4-13, G4-adj, G6)
def load_penta5x(spec, lv, runs_spec=None):
    path, want = spec.rsplit("=", 1); require(sha(path) == want, "penta5x_judge_sha_ne")
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    require(doc.get("schema") == PENTA5X_SCHEMA, "penta5x_judge_schema_ne")
    require(not PENTA5X_NOTE_SHA.startswith("__") and (doc.get("note") or {}).get("sha256") == PENTA5X_NOTE_SHA, "penta5x_judge_note_ne")
    status = doc.get("status"); complete = status == "JUDGED_COMPLETE_INPUT" and not doc.get("missing") and not doc.get("release_hold")
    facts = {"path": str(path), "sha256": want, "status": status, "note_sha256": doc["note"]["sha256"], "payload_sha256": (doc.get("payload") or {}).get("sha256"),
             "script_sha256": (doc.get("script") or {}).get("sha256"), "n_missing": len(doc.get("missing") or []), "n_release_hold": len(doc.get("release_hold") or {}),
             "usable": complete}
    if not complete:
        facts["statement"] = f"low-concentration judge record incomplete (status {status}; missing {facts['n_missing']}; release holds {facts['n_release_hold']}): not reported"; return {"facts": facts, "usable": False}
    cells = {(c["family"], c["model"], c["window"], c["quantity"]): c for c in doc["cells"]}
    require(len(cells) == 48 and set(k[0] for k in cells) == set(P5X_FAM), "penta5x_judge_cells_ne_48")
    vals, low, recorded = {}, {}, {}
    for (f5, model, w, q), c in cells.items():
        fam = P5X_FAM[f5]; F = FAM[fam]; shared = F["cross_round_low"]
        f, g = {}, {}
        for h, reps in BATCHES.items():
            b = c["batch_" + h]; fv, gv = [float(x) for x in b["focal_values"]], [float(x) for x in b["ref_values"]]
            require(len(gv) == 3 and len(fv) == (6 if shared else 3), "penta5x_batch_values_ne:%s:%s:%s:%s" % (f5, model, w, q))
            require(abs(b["C"] - (mean(fv) - mean(gv))) <= 1e-12, "penta5x_batch_C_ne:%s:%s:%s:%s:%s" % (f5, model, w, q, h))
            f[h], g[h] = fv, gv
            for rep, v in zip(reps, gv):
                k = (model, F["ref"], rep, w, q); require(k not in vals or vals[k] == v, "penta5x_value_disagrees:%s" % (k,)); vals[k] = v
            if not shared:
                for rep, v in zip(reps, fv):
                    k = (model, F["focal"], rep, w, q); require(k not in vals or vals[k] == v, "penta5x_value_disagrees:%s" % (k,)); vals[k] = v
        if shared:
            require(f["A"] == f["B"] and f["A"] == [lv[(model, F["focal"], r, w, q)] for r in ALL6], "penta5x_g4_round_values_ne_frozen:%s:%s:%s:%s" % (f5, model, w, q))
        cl = low_cell_from_values(f, g, fam_shared=shared)
        require(abs(c["pooled_companion"]["C"] - cl["pooled"]) <= 1e-12, "penta5x_pooled_C_ne:%s:%s:%s:%s" % (f5, model, w, q))
        low[(fam, model, w, q)] = cl; recorded[(fam, model, w, q)] = c.get("cross_batch")
    require(len(vals) == 2 * 3 * 6 * 2 * 4, "penta5x_values_ne_288")
    conc = load_penta5x_runs(runs_spec, vals) if runs_spec else None
    facts["runs_tsv"] = {"path": runs_spec.rsplit("=", 1)[0], "sha256": runs_spec.rsplit("=", 1)[1]} if runs_spec else None
    return {"facts": facts, "usable": True, "low": low, "values": vals, "recorded": recorded, "conc": conc}


def load_penta5x_runs(spec, vals):
    path, want = spec.rsplit("=", 1); require(sha(path) == want, "penta5x_runs_sha_ne")
    out, n = {}, 0
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["unit"] != "run": continue
            for q, col in RUNS_COL.items():
                require("%.6f" % vals[(r["model"], r["sequence"], r["replicate"], r["window"], q)] == r[col],
                        "penta5x_runs_tsv_ne_judge_record:%s:%s:%s:%s:%s" % (r["model"], r["sequence"], r["replicate"], r["window"], q)); n += 1
            out[(r["model"], r["sequence"], r["replicate"], r["window"])] = float(r["conc_molecular_mM"])
    require(n == 288 and len(out) == 72, "penta5x_runs_tsv_rows_ne_72")
    return out


# ---------------------------------------------------------------- WWK judge record (optional; tripeptide layer of G4-13 and G4-adj)
def load_wwk(spec, tl, th):
    path, want = spec.rsplit("=", 1); require(sha(path) == want, "wwk_judge_sha_ne")
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    require(doc.get("schema") == WWK_SCHEMA and doc.get("note_sha256") == WWK_NOTE_SHA, "wwk_judge_schema_or_note_ne")
    cells = {(c["model"], c["condition"], c["window"], c["quantity"], c["contrast"]): c for c in doc["cells"]}
    ctri, vals = {}, {}
    for model in MODELS:
        for cond in ("low", "high"):
            for w in WINDOWS:
                for q in QUANT:
                    got = []
                    for x in ("WKW", "KWW"):
                        c = cells.get((model, cond, w, q, x + "−WWK")); require(c is not None, "wwk_judge_cell_absent:%s:%s:%s:%s:%s" % (model, cond, w, q, x))
                        v = [y for h in ("A", "B") for y in ((c["batches"][h].get("values") or {}).get("WWK") or [None] * 3)]
                        got.append(v); cp = c["C"]["pooled"]; ctri[(model, cond, w, q, x)] = cp
                        six = tri_low_six(tl, model, x, w, q) if cond == "low" else tri_high_six(th, model, x, w, q)
                        if cp is not None and None not in v:
                            require(abs(cp - (mean(six) - mean(v))) <= 1e-6, "wwk_judge_C_ne_rederived:%s:%s:%s:%s:%s" % (model, cond, w, q, x))
                    require(got[0] == got[1] and len(got[0]) == 6, "wwk_judge_wwk_values_ne:%s:%s:%s:%s" % (model, cond, w, q)); vals[(model, cond, w, q)] = got[0]
    facts = {"path": str(path), "sha256": want, "note_sha256": doc["note_sha256"], "payload_sha256": doc.get("payload_sha256"),
             "absent": doc.get("absent") or {}, "release_hold": doc.get("release_hold") or {}}
    return {"C3": ctri, "values": vals, "facts": facts}


# ---------------------------------------------------------------- note §4.2 and phrases
def note_reference_table(text):
    """Note §4.2 rows -> {(family, model, q): {"main": (dir, printed), "late": (dir, printed)}} with dir 'pending' for the penta5x families."""
    out = {}
    for line in text.splitlines():
        m = ROW_RE.match(line)
        if not m: continue
        fam = LABEL_FAM[m.group(1)]; model, q = m.group(2), m.group(3); key = (fam, model, q)
        require(key not in out, "note_ref_table_duplicate:%s:%s:%s" % key); out[key] = {}
        for w, wd, vals in (("main", m.group(4).strip(), m.group(5).strip()), ("late", m.group(6).strip(), m.group(7).strip())):
            if FAM[fam]["low"] == "penta5x":
                require(wd == PENDING and vals == "—", "note_ref_table_pending_row_ne:%s:%s:%s" % key); out[key][w] = ("pending", None); continue
            if wd == "no reference direction": d = None
            else:
                hit = [x for x in ("above", "below") if wd == FAM[fam]["focal"] + " " + word(q, x)]
                require(len(hit) == 1, "note_ref_table_word_ne:%s:%s:%s:%s" % (*key, wd)); d = hit[0]
            p = PAIR_RE.match(vals); require(p is not None, "note_ref_table_values_unparsed:%s:%s:%s:%s" % (*key, w))
            out[key][w] = (d, {"A": (p.group(1), p.group(2)), "B": (p.group(3), p.group(4))})
    require(len(out) == 48, "note_ref_table_rows_ne_48:%d" % len(out))
    return out


def check_note_text(text, frozen):
    rows = note_reference_table(text); n_checked = 0
    for (fam, model, q), ws in rows.items():
        for w, (d, printed) in ws.items():
            if d == "pending": continue
            cl = frozen[(fam, model, w, q)]
            require(d == cl["direction"] == REF_DIR_FROZEN[(fam, model, w, q)], "reference_directions_ne_note_table:%s:%s:%s:%s" % (fam, model, w, q))
            for h in BATCHES:
                s, sym = printed[h]; dec = len(s.split(".")[1]); v = float(s.replace("−", "-"))
                require(dec == (4 if q in "Od" else 3) and abs(v - cl[h]) <= 0.5 * 10 ** -dec + 1e-12 and sym == SYM[cl["sep"][h]],
                        "note_ref_table_value_ne:%s:%s:%s:%s:%s:%s" % (fam, model, q, w, h, s))
            n_checked += 1
    missing = [p for p in REQUIRED_PHRASES if p not in text]; require(not missing, "note_phrases_absent:" + "|".join(missing))
    return {"rows": len(rows), "frozen_cells_value_checked": n_checked, "pending_rows": sum(1 for k in rows if FAM[k[0]]["low"] == "penta5x")}


# ---------------------------------------------------------------- penta8h readouts (program key = arm)
def candidate_arms(cand):
    an = cand.get("arm_node") or {}
    require(set(an) == set(ARMS), "candidate_arm_node_ne_twelve_arms")
    require(cand.get("program_key") == "arm" and set(cand.get("programs", {})) == set(ARMS), "candidate_programs_ne_arms")
    out = {}
    for arm, (model, group, half) in ARMS.items():
        p = cand["programs"][arm]; require(p["model"] == model and p["node"] == an[arm], "candidate_program_ne_arm:" + arm)
        out[arm] = {"model": model, "group": group, "half": half, "node": an[arm], "host": p["host"], "n_runs": p["n_runs"]}
    return out


def load_readouts(paths, cand, csha, note_sha, payload_sha, allow_incomplete=False):
    """Every arm of the candidate is accounted for: read runs, excluded runs (quoted status), missing readouts, stops, holds."""
    require(cand.get("declaration", {}).get("sha256") == note_sha, "candidate_declaration_ne_note")
    require(cand.get("payload", {}).get("sha256") == payload_sha, "candidate_payload_ne_pin")
    arms = candidate_arms(cand); require(set(paths) <= set(arms), "readout_arm_not_in_candidate:" + ",".join(sorted(set(paths) - set(arms))))
    runs, missing, holds, facts = {}, {}, {}, {}
    for arm, ad in arms.items():
        model = ad["model"]; want = {c["run"]: c for c in cand["runs"][arm]}
        require(all(c["arm"] == arm for c in want.values()) and len(want) == ad["n_runs"], "candidate_runs_arm_ne:" + arm)
        for name, status in (cand.get("excluded_not_bound") or {}).get(arm, {}).items():
            seq, rep = name.split("_"); missing[(model, seq, rep)] = {"run": name, "arm": arm, "code": "NOT_READ", "upstream_cause": status}
        path = paths.get(arm); raw = Path(path).read_bytes() if path and Path(path).exists() else b""
        rows = [json.loads(x) for x in raw.decode("utf-8").splitlines()] if raw.strip() else []
        if not rows:
            require(allow_incomplete, "readout_missing_refused_without_allow_incomplete:" + arm)
            for name, c in want.items():
                missing[(model, c["sequence"], c["replicate"])] = {"run": name, "arm": arm, "code": "NOT_READ", "upstream_cause": "readout missing (not executed or readout empty)"}
            facts[arm] = {"node": ad["node"], "path": str(path) if path else None, "complete": False, "n_runs_read": 0, "readout_missing": True,
                          "status": "READOUT_MISSING"}
            continue
        ev = [e["event"] for e in rows]
        require(ev[0] == "PRE_CLAIM_PROBE" and rows[0].get("hostname") == ad["host"], "readout_head_ne:" + arm)
        start = [e for e in rows if e["event"] == "READOUT_START"]
        require(len(start) == 1 and start[0].get("candidate_sha256") == csha and start[0].get("node") == ad["node"] and start[0].get("host") == ad["host"]
                and start[0].get("declaration_sha256") == note_sha, "readout_start_ne_candidate_or_note:" + arm)
        done = [e["result"] for e in rows if e["event"] == "RUN_READOUT_COMPLETE"]; ends = [e.get("n_runs") for e in rows if e["event"] == "ALL_COMPLETE"]
        bad = {"READOUT_STOP_NOT_PRODUCTION_FAILURE", "STREAM_CORRUPT", "LOCAL_STREAM_ERROR", "CLAIMED_NOT_STARTED"} & set(ev)
        closed = ev[-1] == "SSH_CLOSED" and rows[-1].get("returncode") == 0
        complete = not bad and closed and ends == [len(done)] and len(done) == ad["n_runs"]
        require(complete or allow_incomplete, "readout_incomplete_refused_without_allow_incomplete:" + arm)
        got = set()
        for r in done:
            c = want.get(r["run"]); require(c is not None and r["run"] not in got, "result_run_ne_candidate:" + str(r.get("run")))
            require(r["sequence"] == c["sequence"] and r["replicate"] == c["replicate"] and r["arm"] == c["arm"] == arm and r["run_id"] == c["run_id"]
                    and r["site_counts"] == SITE_COUNTS[model][r["sequence"]] and r.get("n_molecules_actual_gro") == N, "result_identity_ne:" + r["run"])
            for w, (s0, s1) in WINDOWS.items():
                lay = r["layers"][w]
                require(lay["start_ns"] == s0 and lay["end_ns"] == s1 and lay["run_mean"]["n_frames"] == 300 and len(lay["blocks"]) == 6, "layer_grid_ne:" + r["run"])
            if model == "M3": require(r["source_identity"]["itp"]["sha256"] == E_ITP_M3[r["sequence"]], "m3_itp_not_E_topology:" + r["run"])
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
                missing[key] = {"run": name, "arm": arm, "code": "TECHNICAL_STOP", "detail": stop["error"]}
            elif name in started: missing[key] = {"run": name, "arm": arm, "code": "NOT_READ", "upstream_cause": "transport interrupted: no completion record after RUN_START"}
            else: missing[key] = {"run": name, "arm": arm, "code": "NOT_READ", "upstream_cause": "read not reached" + (f" (read of this arm stopped: {stop['error']})" if stop else "")}
        anomaly = bool(bad - {"READOUT_STOP_NOT_PRODUCTION_FAILURE"}) or not closed
        if anomaly:
            for name in got: holds.setdefault((model, want[name]["sequence"], want[name]["replicate"]), []).append("TRANSPORT_ANOMALY_CHECK_UNDER_A9")
        facts[arm] = {"node": ad["node"], "path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "complete": complete, "n_runs_read": len(got),
                      "transport_anomaly": anomaly, "status": "TRANSPORT_ANOMALY_CHECK_UNDER_A9" if anomaly else ("COMPLETE" if complete else "INCOMPLETE"),
                      "readout_start_utc": start[0].get("utc")}
    return runs, missing, holds, facts


# ---------------------------------------------------------------- cells
def value(ctx, model, seq, rep, w, q):
    r = ctx["runs"].get((model, seq, rep))
    if r is None: return None, None
    s = r["layers"][w]["run_mean"]
    if q == "O" and s["O_frames_with_coverage"] == 0: return None, "SUPPORT_INSUFFICIENT"
    return s[QUANT[q]], None


def collect(ctx, model, items, w, q):
    vals, miss, held = {}, [], set()
    for seq, reps in items:
        vals[seq] = []
        for rep in reps:
            v, why = value(ctx, model, seq, rep, w, q)
            if v is None: miss.append(ctx["missing"].get((model, seq, rep)) or {"run": f"{seq}_{rep}", "code": why or "NOT_READ"})
            vals[seq].append(v); held |= set(ctx["holds"].get((model, seq, rep), []))
    return vals, miss, sorted(held)


def batch_cell(ctx, fam, model, w, q, batch, basis=None, tag="", categorize=True):
    F = FAM[fam]; reps = ALL6 if batch == "pooled" else BATCHES[batch]
    vals, miss, held = collect(ctx, model, ((F["focal"], reps), (F["ref"], reps)), w, q)
    f, g = vals[F["focal"]], vals[F["ref"]]
    base = {"focal_values": f, "ref_values": g, "release_hold": held}
    if miss: return {**base, "category": None, "missing_codes": sorted({m["code"] for m in miss}), "missing": miss}
    out = {**base, "C": mean(f) - mean(g), "focal_range": [min(f), max(f)], "ref_range": [min(g), max(g)]}
    if categorize:
        s = sep(f, g)
        if s == "overlap": cat, zh = "unresolved", CAT_ZH["unresolved"]
        elif basis is None: cat, zh = "exploratory_" + s, f"separation ({F['focal']} {word(q, s)})·exploratory"
        else: cat = "same_direction_separated" if s == basis else "reverse_separated"; zh = CAT_ZH[cat] + tag
        out.update(category=cat, category_zh=zh, separation=s)
    return out


def cross(a, b, tag=""):
    name = lambda x: x["category_zh"] if x["category"] else "/".join(x["missing_codes"])
    if a["category"] == b["category"] == "same_direction_separated": return "same-direction range separation in both batches" + tag
    if a["category"] == b["category"] == "reverse_separated": return "reverse range separation in both batches" + tag
    return f"A {name(a)} / B {name(b)}"


def support(a, b):
    cats = [x["category"] for x in (a, b)]
    n = {"same_direction": sum(c == "same_direction_separated" for c in cats), "reverse": sum(c == "reverse_separated" for c in cats),
         "unresolved": sum(c == "unresolved" for c in cats), "exploratory_separated": sum(bool(c) and c.startswith("exploratory_") for c in cats),
         "missing": sum(c is None for c in cats), "of": 2}
    return {**n, "text": f"same direction {n['same_direction']}/2; reverse {n['reverse']}/2; unresolved {n['unresolved']}/2; exploratory separation {n['exploratory_separated']}/2; missing {n['missing']}/2"}


def low_layer(ctx, fam, model, w, q):
    """The low cell of the note §4.2 rule, or None with the reason."""
    F = FAM[fam]
    if F["low"] in ("penta3", "pentag4"): return ctx["frozen"][(fam, model, w, q)], F["low"] + " frozen table (after seeing the data)"
    p5 = ctx.get("p5x")
    if p5 is None: return None, LOW_ABSENT
    if not p5["usable"]: return None, p5["facts"]["statement"]
    return p5["low"][(fam, model, w, q)], "penta5x judge record (rules frozen before the data)" + ("; cross-round low-concentration cell" if F["cross_round_low"] else "")


def judge(ctx):
    cells, models = [], {}
    for fam, F in FAM.items():
        for model in MODELS:
            for w in WINDOWS:
                for q in QUANT:
                    lowc, low_src = low_layer(ctx, fam, model, w, q)
                    basis = lowc["direction"] if lowc else None; tag = CROSS_TAG if basis is not None and F["cross_round_low"] else ""
                    per = {bt: batch_cell(ctx, fam, model, w, q, bt, basis, tag) for bt in BATCHES}
                    pooled = batch_cell(ctx, fam, model, w, q, "pooled", categorize=False); cp = pooled.get("C")
                    cA, cB = per["A"].get("C"), per["B"].get("C")
                    held = sorted(set(per["A"]["release_hold"]) | set(per["B"]["release_hold"]) | set(pooled["release_hold"]))
                    if lowc is None: dsrc = low_src
                    elif basis is None: dsrc = "no reference direction (exploratory): the two low-concentration pentapeptide batches do not show same-direction range separation; " + low_src
                    else: dsrc = "the two low-concentration pentapeptide batches show same-direction range separation: " + low_src
                    cell = {"family": fam, "family_label": F["label"], "focal": F["focal"], "reference": F["ref"], "model": model, "window": w,
                            "window_role": "primary" if w == "main" else "reported_separately_not_merged", "quantity": q, "reference_direction": basis,
                            "direction_source": dsrc, "comparison_unit_high": "same batch, three v three (A v A, B v B)",
                            "batch_A": per["A"], "batch_B": per["B"], "cross_batch": cross(per["A"], per["B"], tag),
                            "replicate_support": support(per["A"], per["B"]), "pooled_companion": pooled, "release_hold": held}
                    if lowc is None:
                        cell["low"] = None; cell["condition_package"] = {"statement": low_src,
                                                                          "scale_C_high_A_minus_B_abs": abs(cA - cB) if cA is not None and cB is not None else None}
                    else:
                        cl = {"A": lowc["A"], "B": lowc["B"], "pooled": lowc["pooled"], "separation": dict(lowc["sep"]), "source": low_src,
                              "unit": SHARED_LOW if F["cross_round_low"] else "same batch, three v three"}
                        rec = ctx["low_recorded"].get((fam, model, w, q)); cl["recorded_cross_batch"] = rec
                        rel = sign_rel(cp, cl["pooled"]); same = rel == "same sign"
                        mag = abs(cp) - abs(cl["pooled"]) if same else None
                        scale = {"C_high_A_minus_B_abs": abs(cA - cB) if cA is not None and cB is not None else None, "C_low_A_minus_B_abs": abs(cl["A"] - cl["B"])}
                        dc = None if cp is None else cp - cl["pooled"]
                        if dc is None or scale["C_high_A_minus_B_abs"] is None: dcw = UNJUDGEABLE
                        else: dcw = SCALE_WORDING if abs(dc) <= max(scale.values()) else SCALE_ABOVE
                        cell["low"] = cl
                        cell["condition_package"] = {"dC_cond_pooled_unpaired": dc, "sign_relation_pooled": rel, "abs_C_high_minus_abs_C_low": mag,
                                                     "magnitude_word": None if mag is None else ("larger at high concentration" if mag > 0 else ("smaller at high concentration" if mag < 0 else "equal")),
                                                     "magnitude_rule": ("not_computed" if cp is None else ("same_sign" if same else "sign_differs_or_zero_category_only")),
                                                     "scale_references": scale, "dC_vs_scales": dcw, "note": PACKAGE_NOTE
                                                     + ("; low-concentration scale = absolute value of the SWWKS low-concentration batch offset (both batches against the same six runs)" if F["cross_round_low"] else "")}
                    cells.append(cell)
    get = lambda f, m, w, q: next(c for c in cells if (c["family"], c["model"], c["window"], c["quantity"]) == (f, m, w, q))
    for fam, F in FAM.items():
        for model in MODELS:
            main2 = [get(fam, model, "main", q) for q in ("O", "d")]
            tag = CROSS_TAG if F["cross_round_low"] else ""
            if any(c["low"] is None for c in main2):
                st = "not applicable (" + (main2[0]["condition_package"]["statement"] if main2[0]["low"] is None else main2[1]["condition_package"]["statement"]).replace(": not reported", "") + ")"
            elif any(c["batch_A"]["category"] is None or c["batch_B"]["category"] is None for c in main2): st = NOT_EVALUABLE
            elif all(c["cross_batch"] == "same-direction range separation in both batches" + tag for c in main2): st = SENTENCE.format(fam=F["label"].split(" ")[0]) + tag
            else: st = LISTED
            models.setdefault(fam, {})[model] = {"main_window_statement": st, "release_hold": sorted({h for c in main2 for h in c["release_hold"]}),
                                                 "main_cells": {c["quantity"]: c["cross_batch"] for c in main2},
                                                 "late_cells_reported_beside": {q: get(fam, model, "late", q)["cross_batch"] for q in ("O", "d")}}
    denominators = {}
    for fam in FAM:
        for w in WINDOWS:
            cs = [c for c in cells if c["family"] == fam and c["window"] == w]; cb = {}
            for c in cs: cb[c["cross_batch"]] = cb.get(c["cross_batch"], 0) + 1
            denominators[f"{fam}:{w}"] = {"cells": len(cs), "with_reference_direction": sum(c["reference_direction"] is not None for c in cs),
                                          "with_low_layer": sum(c["low"] is not None for c in cs), "cross_batch_counts": cb, "note": INDEPENDENCE}
    denominators["all"] = {"cells": len(cells), "with_reference_direction": sum(c["reference_direction"] is not None for c in cells),
                           "with_low_layer": sum(c["low"] is not None for c in cells), "note": INDEPENDENCE}
    return {"cells": cells, "models": models, "denominators": denominators,
            "missing": sorted(ctx["missing"].values(), key=lambda m: (m.get("arm", ""), m["run"])),
            "release_hold": {f"{k[0]}:{k[1]}_{k[2]}": v for k, v in sorted(ctx["holds"].items())}}


# ---------------------------------------------------------------- full-process table (note §4.6; description only)
def full_process(j, ctx):
    rows = []
    for c in j["cells"]:
        fam, model, w, q = c["family"], c["model"], c["window"], c["quantity"]; F = FAM[fam]; x, y = F["tri"]
        flags = ""
        if "WWK" in (x, y):
            wk = ctx.get("wwk")
            c3 = {cond: (wk["C3"][(model, cond, w, q, x)] if wk else WWK_ABSENT) for cond in ("low", "high")}
            c3 = {k: (UNJUDGEABLE if v is None else v) for k, v in c3.items()}
            if wk and (wk["facts"]["absent"] or wk["facts"]["release_hold"]): flags = "WWK judge record carries missing entries or release holds (see metadata wwk_record)"
        else:
            lo = tri_contrast(ctx["tl"], ctx["th"], model, x, y, w, q, "low"); hi = tri_contrast(ctx["tl"], ctx["th"], model, x, y, w, q, "high")
            c3 = {"low": lo["pooled"], "high": hi["pooled"] if hi else TRI_HIGH_ABSENT}
            if model == "M3" and fam in ("G1a", "G1b"): flags = M3_G1_HIGH_SOURCE
        c5 = {"low": c["low"]["pooled"] if c["low"] else c["condition_package"]["statement"],
              "high": c["pooled_companion"].get("C") if c["pooled_companion"].get("C") is not None else UNJUDGEABLE}
        isnum = lambda v: isinstance(v, float)
        d = lambda a, b: a - b if isnum(a) and isnum(b) else UNJUDGEABLE
        rows.append({"family": c["family_label"], "model": model, "window": w, "quantity": q, "tri_pair": f"{x}−{y}",
                     "C3_low": c3["low"], "C3_high": c3["high"], "C5_low": c5["low"], "C5_high": c5["high"],
                     "C5_minus_C3_low": d(c5["low"], c3["low"]), "C5_minus_C3_high": d(c5["high"], c3["high"]),
                     "C_high_minus_C_low_tri": d(c3["high"], c3["low"]), "C_high_minus_C_low_penta": d(c5["high"], c5["low"]),
                     "sign_C5_vs_C3_low": sign_rel(*(v if isnum(v) else None for v in (c5["low"], c3["low"]))),
                     "sign_C5_vs_C3_high": sign_rel(*(v if isnum(v) else None for v in (c5["high"], c3["high"]))),
                     "release_hold": ";".join(c["release_hold"]), "tri_record_flags": flags,
                     "note": "pooled values; unpaired; different lengths, different batches, partly across production rounds; description only, no category judged, same sign not written as same cause"})
    return rows


# ---------------------------------------------------------------- concentration inputs (TPR check receipts; local run-receipt copies)
def load_tpr_checks(paths):
    mass, facts = {}, []
    for p in paths:
        doc = json.loads(Path(p).read_text(encoding="utf-8"))
        require(doc.get("schema") == TPR_SCHEMA and doc.get("checker", {}).get("sha256") == PINS[TPR_CHECKER], "tpr_check_schema_or_checker_ne:" + str(p))
        pl, rows = doc.get("pipeline"), doc.get("tprs") or []; require(pl in MODELS, "tpr_check_pipeline_ne:" + str(p))
        used = doc.get("status") == TPR_PASS and bool(rows) and all(r.get("pass") for r in rows)
        f = {"path": str(p), "sha256": sha(p), "pipeline": pl, "status": doc.get("status"), "n_tprs": len(rows), "host": doc.get("host"),
             "utc": doc.get("utc"), "used_for_mass": used}
        if used:
            for r in rows:
                seq = r.get("sequence"); require(seq in SEQS, "tpr_check_sequence_ne:" + str(p))
                m = float(r["facts"]["mass_total"]); require(r["facts"].get("n_atoms") == BEADS[pl][seq], "tpr_check_beads_ne:%s:%s" % (pl, seq))
                require(abs(m - MASS_EXPECTED[pl][seq]) <= 1e-3, "tpr_check_mass_ne_expected:%s:%s" % (pl, seq))
                require((pl, seq) not in mass or mass[(pl, seq)] == m, "tpr_check_masses_disagree:%s:%s" % (pl, seq)); mass[(pl, seq)] = m
        facts.append(f)
    return mass, facts


def index_receipts(dirs):
    idx = {}
    for d in dirs:
        for p in sorted(Path(d).rglob("*.json")): idx.setdefault(sha(p), p)
    return idx


def ions(r, idx):
    p = idx.get(r["source_identity"]["receipt"]["sha256"])
    if p is None: return None, None, "no local receipt copy with matching sha"
    rc = json.loads(p.read_text(encoding="utf-8"))
    if rc.get("run_id") != r["run_id"]: return None, None, "receipt run_id does not match"
    mc = (rc.get("packing") or {}).get("molecule_counts") or {}
    na, cl = [mc[k] for k in NA_NAMES if k in mc], [mc[k] for k in CL_NAMES if k in mc]
    if len(na) != 1 or len(cl) != 1: return None, None, "molecule_counts has no unique NA/CL entry"
    return na[0], cl[0], str(p)


def concentration_table(ctx, arms, cand, mass, idx):
    rows = []
    for arm, ad in arms.items():
        model = ad["model"]
        for c in cand["runs"][arm] + [{"run": k, "sequence": k.split("_")[0], "replicate": k.split("_")[1]}
                                      for k in (cand.get("excluded_not_bound") or {}).get(arm, {})]:
            seq, rep = c["sequence"], c["replicate"]; r = ctx["runs"].get((model, seq, rep)); m = ctx["missing"].get((model, seq, rep))
            for w in WINDOWS:
                row = {"model": model, "arm": arm, "node": ad["node"], "sequence": seq, "replicate": rep, "window": w,
                       "release_hold": ";".join(ctx["holds"].get((model, seq, rep), []))}
                if r is None:
                    row["missing"] = (m["code"] + ":" + (m.get("upstream_cause") or m.get("detail") or "")) if m else "NOT_READ"; rows.append(row); continue
                cc = r["layers"][w]["run_mean"]["concentration_frame_mean_mM"]; n = r["n_molecules_actual_gro"]; M = mass.get((model, seq))
                na, cl, src = ions(r, idx); want = -N * CHARGE[seq]
                row.update({"n_peptides": n, "c_mM": cc, "aromatic_2c_mM": 2 * cc, "residue_5c_mM": 5 * cc, "beads_per_peptide": BEADS[model][seq],
                            "bead_conc_mM": BEADS[model][seq] * cc, "mass_per_peptide_g_per_mol": M, "mass_conc_g_per_L": None if M is None else cc * M / 1000.0,
                            "mass_source": "production TPR check receipt" if M is not None else "no passing production TPR check receipt: this column not produced",
                            "net_charge_per_peptide": CHARGE[seq], "NA_count": na, "CL_count": cl, "NA_minus_CL": None if na is None else na - cl,
                            "NA_minus_CL_expected": want, "ion_direction_ok": None if na is None else (na - cl == want and min(na, cl) >= 1),
                            "salt_pairs_min_NA_CL": None if na is None else min(na, cl), "salt_pairs_expected": N_SALT_PAIRS,
                            "salt_pairs_within_1": None if na is None else abs(min(na, cl) - N_SALT_PAIRS) <= 1, "ion_source": src,
                            "box_edge_equiv_nm": (n * 1000.0 / (AVOGADRO_NM3 * cc)) ** (1.0 / 3.0), "itp_sha256": r["source_identity"]["itp"]["sha256"],
                            "itp_sha_eq_expected": r["source_identity"]["itp"]["sha256"] == (M2_ITP_PREDICTED[seq] if model == "M2" else E_ITP_M3[seq]),
                            "missing": ""})
                rows.append(row)
    return rows


def _summ(cs):
    return {"n_runs": len(cs), "c_min_mM": min(cs), "c_max_mM": max(cs), "c_mean_mM": mean(cs)} if cs else {"n_runs": 0}


def concentration_by_condition(ctx, mass):
    """Side by side in the same units (note §3): high (this round) v low pentapeptide; tripeptide cores (c, 2c, 3c only)."""
    rows, lc, p5 = [], ctx["low_conc"], ctx.get("p5x")
    for model in MODELS:
        for seq in SEQS:
            nb, M = BEADS[model][seq], mass.get((model, seq))
            for w in WINDOWS:
                base = {"model": model, "sequence": seq, "window": w}
                hi = [ctx["runs"][(model, seq, r)]["layers"][w]["run_mean"]["concentration_frame_mean_mM"] for r in ALL6 if (model, seq, r) in ctx["runs"]]
                s = _summ(hi); row = {**base, "layer": "pentapeptide high-concentration (this round, N 1200)", **s}
                if hi: row.update(aromatic_2c_mean_mM=2 * s["c_mean_mM"], residue_5c_mean_mM=5 * s["c_mean_mM"], bead_mean_mM=nb * s["c_mean_mM"],
                                  mass_mean_g_per_L=None if M is None else s["c_mean_mM"] * M / 1000.0,
                                  source="this round's readout; mass taken from the production TPR check receipt" if M is not None else "this round's readout; no passing TPR receipt, mass column empty")
                rows.append(row)
                if seq in ("SWWKS", "SWDFS", "SWFDS"):
                    lo = [p5["conc"][(model, seq, r, w)] for r in ALL6] if p5 and p5.get("usable") and p5.get("conc") else []
                    src = "penta5x per-run table (matches the judge record run by run)" if lo else "low-concentration penta5x per-run concentrations absent: not reported"
                    s = _summ(lo); row = {**base, "layer": "pentapeptide low-concentration (N 600)", **s, "source": src}
                    if lo: row.update(aromatic_2c_mean_mM=2 * s["c_mean_mM"], residue_5c_mean_mM=5 * s["c_mean_mM"], bead_mean_mM=nb * s["c_mean_mM"],
                                      mass_mean_g_per_L=None if M is None else s["c_mean_mM"] * M / 1000.0)
                else:
                    lo = [lc[(model, seq, r, w)] for r in ALL6]; s = _summ([x["conc_molecular_mM"] for x in lo])
                    row = {**base, "layer": "pentapeptide low-concentration (N 600)", **s, "aromatic_2c_mean_mM": 2 * s["c_mean_mM"],
                           "residue_5c_mean_mM": mean([x["conc_residue_mM"] for x in lo]), "bead_mean_mM": mean([x["conc_bead_mM"] for x in lo]),
                           "mass_mean_g_per_L": mean([x["conc_mass_g_per_L"] for x in lo]),
                           "source": ("penta3" if GROUP[seq] == "G1" else "pentag4") + "_runs.tsv (pinned)"}
                rows.append(row)
                core = TRI_CORE[seq]
                for layer, vals in (("tripeptide low-concentration (core " + core + ", N 600)", [float(ctx["tl"][(model, core, bt, r, w)]["concentration_frame_mean_mM"])
                                                                         for bt, reps in TRI_BATCHES.items() for r in reps] if core != "WWK" else []),
                                    ("tripeptide high-concentration (core " + core + ", N 1200)", [ctx["th"][(model, core, r, w, "c")] for reps in TRI_HIGH_BATCHES[model].values()
                                                                          for r in reps if (model, core, r, w, "c") in ctx["th"]])):
                    s = _summ(vals); row = {**base, "layer": layer, **s}
                    if vals: row.update(aromatic_2c_mean_mM=2 * s["c_mean_mM"], residue_3c_mean_mM=3 * s["c_mean_mM"],
                                        source="tripeptide full table (pinned)" if "low-concentration" in layer else "high-concentration judge record judge_S1S2 (pinned); tripeptide bead and mass concentrations not recomputed")
                    else: row["source"] = ("WWK not in the tripeptide full table or the high-concentration judge record (see WWK judge)" if core == "WWK" else TRI_HIGH_ABSENT)
                    if vals and "high-concentration" in layer and model == "M3" and GROUP[seq] == "G1": row["source"] = M3_G1_HIGH_SOURCE + "; tripeptide bead and mass concentrations not recomputed"
                    rows.append(row)
    return rows


# ---------------------------------------------------------------- companion tables
def low_value(ctx, model, seq, rep, w, q):
    if seq in ("SWWKS", "SWDFS", "SWFDS"):
        p5 = ctx.get("p5x"); return p5["values"][(model, seq, rep, w, q)] if p5 and p5.get("usable") else None
    return ctx["low_vals"][(model, seq, rep, w, q)]


def companion_tables(ctx):
    per_run, per_block, offsets, level = [], [], [], []
    for (model, seq, rep), r in sorted(ctx["runs"].items()):
        for w in WINDOWS:
            for unit, s in [("run", r["layers"][w]["run_mean"])] + [(f"block_{b + 1}", x) for b, x in enumerate(r["layers"][w]["blocks"])]:
                row = {"model": model, "sequence": seq, "replicate": rep, "window": w, "unit": unit, "O": s["O_mean_covered_peptides"] if s["O_frames_with_coverage"] else None,
                       "O_coverage_fraction": s["O_coverage_fraction"], "O_frames_with_coverage": s["O_frames_with_coverage"], "d_mean_nm": s["distance_mean_nm"],
                       "d_median_nm": s["distance_median_nm"], "U": s["aromatic_partner_degree_all_peptides"], "A": s["residue_contact_degree_all_peptides"],
                       "conc_molecular_mM": s["concentration_frame_mean_mM"], "release_hold": ";".join(ctx["holds"].get((model, seq, rep), []))}
                (per_run if unit == "run" else per_block).append(row)
    for model in MODELS:
        for w in WINDOWS:
            for q in QUANT:
                for seq in SEQS:
                    bm = {}
                    for bt, reps in BATCHES.items():
                        vs = [value(ctx, model, seq, rep, w, q)[0] for rep in reps]; bm[bt] = None if None in vs else mean(vs)
                    lv = [low_value(ctx, model, seq, rep, w, q) for rep in ALL6]
                    oh = sorted({h for rep in ALL6 for h in ctx["holds"].get((model, seq, rep), [])})
                    offsets.append({"model": model, "window": w, "sequence": seq, "quantity": q,
                                    "high_batch_offset_B_minus_A": UNJUDGEABLE if None in bm.values() else bm["B"] - bm["A"],
                                    "low_batch_offset_B_minus_A": LOW_ABSENT if None in lv else mean(lv[3:]) - mean(lv[:3]),
                                    "note": "batch names of the high and low levels do not correspond; not paired", "release_hold": ";".join(oh)})
                    vals, miss, held = collect(ctx, model, ((seq, ALL6),), w, q); hv = None if miss else vals[seq]
                    row = {"model": model, "window": w, "sequence": seq, "quantity": q, "missing": ";".join(f"{m['run']}:{m['code']}" for m in miss),
                           "release_hold": ";".join(held), "note": "unpaired; condition package (N, nominal concentration, counterion number and system composition change together)"}
                    if None in lv: row.update(shift_high_minus_low=LOW_ABSENT)
                    elif hv is None: row.update(mean_low=mean(lv), shift_high_minus_low=UNJUDGEABLE)
                    else:
                        rel = sep(hv, lv)
                        row.update(mean_high=mean(hv), mean_low=mean(lv), shift_high_minus_low=mean(hv) - mean(lv),
                                   range_relation={"above": "all 6 high-concentration runs above all 6 low-concentration runs", "below": "all 6 high-concentration runs below all 6 low-concentration runs",
                                                   "overlap": UNRESOLVED_SHIFT + " (6 v 6 ranges overlap)"}[rel])
                    level.append(row)
    return per_run, per_block, offsets, level


# ---------------------------------------------------------------- outputs
def fmt(v): return "" if v is None else ("%.6f" % v if isinstance(v, float) else str(v))


def tsv(rows, cols=None):
    cols = cols or (list(dict.fromkeys(k for r in rows for k in r)) if rows else ["model"])
    buf = io.StringIO(); wr = csv.writer(buf, delimiter="\t", lineterminator="\n"); wr.writerow(cols)
    for r in rows: wr.writerow([fmt(r.get(c)) for c in cols])
    return buf.getvalue()


def write_once(path, text):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o444)
    with os.fdopen(fd, "w", encoding="utf-8") as fh: fh.write(text)


MAG_TEXT = {"not_computed": UNJUDGEABLE, "sign_differs_or_zero_category_only": "opposite sign or 0: only category and values reported"}


def cell_rows(j):
    out = []
    u = lambda v: UNJUDGEABLE if v is None else v
    for c in j["cells"]:
        a, b, cp = c["batch_A"], c["batch_B"], c["condition_package"]
        row = {"family": c["family_label"], "model": c["model"], "window": c["window"], "quantity": c["quantity"], "reference_direction": c["reference_direction"] or "none",
               "direction_source": c["direction_source"], "category_A": a.get("category_zh") or "/".join(a["missing_codes"]),
               "category_B": b.get("category_zh") or "/".join(b["missing_codes"]), "cross_batch": c["cross_batch"], "replicate_support": c["replicate_support"]["text"],
               "C_high_A": u(a.get("C")), "C_high_B": u(b.get("C")), "C_high_pooled": u(c["pooled_companion"].get("C"))}
        if c["low"] is None:
            row.update({"C_low_A": cp["statement"], "C_low_B": cp["statement"], "C_low_pooled": cp["statement"], "dC_cond_pooled_unpaired": cp["statement"],
                        "scale_C_high_A_minus_B_abs": u(cp["scale_C_high_A_minus_B_abs"])})
        else:
            sc = cp["scale_references"]
            row.update({"C_low_A": c["low"]["A"], "C_low_B": c["low"]["B"], "C_low_pooled": c["low"]["pooled"],
                        "low_separation_A_B": "/".join(SYM[c["low"]["separation"][h]] for h in BATCHES), "low_unit": c["low"]["unit"],
                        "low_recorded_cross_batch": c["low"]["recorded_cross_batch"] or "",
                        "dC_cond_pooled_unpaired": u(cp["dC_cond_pooled_unpaired"]), "sign_relation_pooled": cp["sign_relation_pooled"],
                        "abs_C_high_minus_abs_C_low": cp["abs_C_high_minus_abs_C_low"] if cp["magnitude_rule"] == "same_sign" else MAG_TEXT[cp["magnitude_rule"]],
                        "magnitude_word": cp["magnitude_word"] or "", "scale_C_high_A_minus_B_abs": u(sc["C_high_A_minus_B_abs"]),
                        "scale_C_low_A_minus_B_abs": sc["C_low_A_minus_B_abs"], "dC_vs_scales": cp["dC_vs_scales"], "note": cp["note"]})
        row["release_hold"] = ";".join(c["release_hold"])
        out.append(row)
    return out


def tabulate(ctx, arms, cand, facts, mass, tfacts, idx, extra):
    j = judge(ctx); fp = full_process(j, ctx); per_run, per_block, offsets, level = companion_tables(ctx)
    conc = concentration_table(ctx, arms, cand, mass, idx); bycond = concentration_by_condition(ctx, mass)
    status = "JUDGED_COMPLETE_INPUT" if all(f.get("status") == "COMPLETE" for f in facts.values()) and not ctx["missing"] else "JUDGED_INCOMPLETE_INPUT_affected_units_cannot_be_judged"
    p5, wk = ctx.get("p5x"), ctx.get("wwk")
    meta = {"schema": "second-paper-penta8h-judge-v0.1", "status": status, "built_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "readouts": facts, "arm_node": {a: ad["node"] for a, ad in arms.items()}, "tpr_checks": tfacts, "run_receipt_copies_indexed": len(idx),
            "penta5x_low_record": p5["facts"] if p5 else {"status": LOW_ABSENT, "families": ["G4-13", "G4-adj", "G6"]},
            "wwk_record": wk["facts"] if wk else {"status": WWK_ABSENT},
            "reference_directions": {f"{c['family_label']}|{c['model']}|{c['window']}|{c['quantity']}": c["reference_direction"] for c in j["cells"]},
            "denominators": j["denominators"], "independence": INDEPENDENCE, "condition_package": PACKAGE_NOTE, **extra}
    texts = {"penta8h_cells.tsv": tsv(cell_rows(j)), "penta8h_full_process.tsv": tsv(fp), "penta8h_runs.tsv": tsv(per_run), "penta8h_blocks.tsv": tsv(per_block),
             "penta8h_concentration.tsv": tsv(conc), "penta8h_concentration_by_condition.tsv": tsv(bycond), "penta8h_batch_offsets.tsv": tsv(offsets),
             "penta8h_level_shifts.tsv": tsv(level), "penta8h_judge.json": json.dumps({**meta, **j, "full_process": fp}, ensure_ascii=False, indent=1, sort_keys=True, allow_nan=False),
             "penta8h_meta.json": json.dumps(meta, ensure_ascii=False, indent=1, sort_keys=True)}
    return meta, j, texts, conc, bycond, fp


def write_outputs(out, texts):
    out = Path(out); out.mkdir(parents=False, exist_ok=False)
    for name, text in texts.items(): write_once(out / name, text)


def context(runs, missing, holds, p5_spec=None, p5_runs_spec=None, wwk_spec=None):
    lv, rec = low_frozen(); frozen = derived_frozen_directions(lv); tl, th = tri_low_runs(), tri_high_runs()
    ctx = {"runs": runs, "missing": missing, "holds": holds, "low_vals": lv, "frozen": frozen, "low_conc": low_conc_frozen(), "tl": tl, "th": th,
           "low_recorded": {}}
    for (model, w, q, focal, ref), name in rec.items():
        fam = {"SKFFS": "G1a", "SFFKS": "G1b", "SKWWS": "G4"}[ref]; ctx["low_recorded"][(fam, model, w, q)] = name + " (original record, direction relative to tripeptide)"
    require(p5_runs_spec is None or p5_spec is not None, "penta5x_runs_needs_penta5x_judge")
    if p5_spec:
        ctx["p5x"] = load_penta5x(p5_spec, lv, p5_runs_spec)
        if ctx["p5x"]["usable"]:
            for k, v in ctx["p5x"]["recorded"].items(): ctx["low_recorded"][k] = (v or "") + " (original record)"
    if wwk_spec: ctx["wwk"] = load_wwk(wwk_spec, tl, th)
    return ctx


def build(paths, candidate, out, allow_incomplete=False, tpr_checks=(), receipt_dirs=(), p5_spec=None, p5_runs_spec=None, wwk_spec=None):
    check_final(); check_pins()
    lv, _ = low_frozen(); frozen = derived_frozen_directions(lv)
    require({k: v["direction"] for k, v in frozen.items()} == REF_DIR_FROZEN, "reference_directions_ne_frozen_tables")
    check_note_text(NOTE.read_text(encoding="utf-8"), frozen)
    cand = json.loads(Path(candidate).read_text(encoding="utf-8")); csha = sha(candidate)
    runs, missing, holds, facts = load_readouts(paths, cand, csha, NOTE_SHA, PAYLOAD_SHA, allow_incomplete)
    mass, tfacts = load_tpr_checks(tpr_checks); idx = index_receipts(receipt_dirs)
    ctx = context(runs, missing, holds, p5_spec, p5_runs_spec, wwk_spec)
    extra = {"script": {"path": str(Path(__file__).resolve()), "sha256": sha(Path(__file__).resolve())}, "pins": {str(k): v for k, v in PINS.items()},
             "note": {"path": str(NOTE), "sha256": NOTE_SHA}, "payload": {"path": str(PAYLOAD), "sha256": PAYLOAD_SHA},
             "candidate": {"path": str(candidate), "sha256": csha}, "run_receipt_dirs": [str(d) for d in receipt_dirs],
             "penta5x_note_sha256_required": PENTA5X_NOTE_SHA, "wwk_note_sha256_required": WWK_NOTE_SHA,
             "tri_high_sources": {"record": {"path": str(HIGH_RECORD), "sha256": PINS[HIGH_RECORD]}, "m3_g1_b1": {"path": str(M3_G1_B1), "sha256": PINS[M3_G1_B1]},
                                  "m3_g1_b2": {"path": str(M3_G1_B2), "sha256": PINS[M3_G1_B2]},
                                  "kernel_regression": {"path": str(KERNEL_REGRESSION), "sha256": PINS[KERNEL_REGRESSION]}, "statement": M3_G1_HIGH_SOURCE}}
    meta, j, texts, *_ = tabulate(ctx, candidate_arms(cand), cand, facts, mass, tfacts, idx, extra)
    write_outputs(out, texts)
    return meta, j


# ---------------------------------------------------------------- self-test (synthetic readouts; real pinned tables and the draft note)
_BASE = {"M2": {"SKFFS": (0.30, 0.70, 6.0, 9.0), "SFKFS": (0.28, 0.78, 7.0, 11.0), "SFFKS": (0.27, 0.68, 7.001, 9.8),
                "SKWWS": (0.25, 0.96, 4.1, 5.6), "SWKWS": (0.30, 0.90, 4.5, 6.3), "SWWKS": (0.27, 0.93, 4.2, 5.9),
                "SWDFS": (0.33, 0.70, 8.0, 13.0), "SWFDS": (0.34, 0.66, 8.0, 13.0)},
         "M3": {"SKFFS": (0.15, 1.15, 7.0, 9.0), "SFKFS": (0.40, 0.78, 8.0, 14.0), "SFFKS": (0.14, 1.13, 6.0, 8.0),
                "SKWWS": (0.15, 1.10, 9.0, 10.0), "SWKWS": (0.44, 0.62, 8.3, 13.8), "SWWKS": (0.16, 1.12, 8.9, 10.2),
                "SWDFS": (0.38, 0.60, 9.5, 14.0), "SWFDS": (0.17, 1.12, 9.0, 12.0)}}       # (O, d, U, A) of the synthetic high runs


def _vals(model, seq, i):
    v = dict(zip(("O", "d", "U", "A"), _BASE[model][seq])); v = {q: x + 0.001 * i for q, x in v.items()}
    if (model, seq) == ("M2", "SFKFS") and i >= 3: v["A"] = 9.0 + 0.001 * i      # batch B overlaps SKFFS (9.003-9.005): G1a M2 A 'A same / B unresolved'
    return v


def _result(model, seq, rep, arm, i, receipt_sha, c=300.0, cov=300, qc=True):
    v = _vals(model, seq, i); lay = {}
    for w, (s0, s1) in WINDOWS.items():
        rm = {"n_frames": 300, "O_frames_with_coverage": cov, "O_mean_covered_peptides": v["O"], "O_coverage_fraction": 0.99, "distance_mean_nm": v["d"],
              "distance_median_nm": v["d"], "aromatic_partner_degree_all_peptides": v["U"], "residue_contact_degree_all_peptides": v["A"], "concentration_frame_mean_mM": c}
        lay[w] = {"start_ns": s0, "end_ns": s1, "run_mean": rm, "blocks": [dict(rm, n_frames=50) for _ in range(6)]}
    itp = E_ITP_M3[seq] if model == "M3" else M2_ITP_PREDICTED[seq]
    return {"run": f"{seq}_{rep}", "run_id": f"rid/{model}/{seq}/{rep}", "sequence": seq, "replicate": rep, "arm": arm, "site_counts": SITE_COUNTS[model][seq],
            "layers": lay, "final_xtc_vs_GRO_qc": {"agreement_within_0_002nm": qc}, "n_molecules_actual_gro": N,
            "source_identity": {"itp": {"sha256": itp}, "receipt": {"sha256": receipt_sha}}}


def _p5x_record(lv, note_sha, status="JUDGED_COMPLETE_INPUT", tamper=False):
    """A synthetic penta5x judge record in the v2 layout: SWWKS / SWDFS / SWFDS low values; the G4-round focal six are the frozen pentag4 values."""
    low = {"M2": {"SWWKS": (0.20, 1.00, 4.0, 5.0), "SWDFS": (0.33, 0.70, 8.0, 13.0), "SWFDS": (0.34, 0.66, 8.0, 13.0)},
           "M3": {"SWWKS": (0.15, 1.16, 7.5, 9.0), "SWDFS": (0.38, 0.60, 9.5, 14.0), "SWFDS": (0.17, 1.12, 9.0, 12.0)}}
    def val(m, s, i, q):
        if (m, s, q) == ("M3", "SWWKS", "O"): return (0.150, 0.151, 0.152, 0.148, 0.149, 0.150)[i]   # B overlaps the real SKWWS six: WADJ M3 O no direction
        return low[m][s][("O", "d", "U", "A").index(q)] + 0.001 * i
    cells = []
    for f5, (focal, ref) in (("G6", ("SWFDS", "SWDFS")), ("W13", ("SWKWS", "SWWKS")), ("WADJ", ("SKWWS", "SWWKS"))):
        for m in MODELS:
            for w in WINDOWS:
                for q in QUANT:
                    g = {h: [val(m, ref, i + (3 if h == "B" else 0), q) for i in range(3)] for h in BATCHES}
                    if f5 == "G6": f = {h: [val(m, focal, i + (3 if h == "B" else 0), q) for i in range(3)] for h in BATCHES}
                    else: f = {h: [lv[(m, focal, r, w, q)] for r in ALL6] for h in BATCHES}
                    if tamper and (f5, m, w, q) == ("W13", "M3", "main", "O"): f = {h: [x + 0.01 for x in f[h]] for h in BATCHES}
                    fp = f["A"] if f5 != "G6" else f["A"] + f["B"]
                    cells.append({"family": f5, "model": m, "window": w, "quantity": q, "cross_batch": "x",
                                  **{"batch_" + h: {"focal_values": f[h], "ref_values": g[h], "C": mean(f[h]) - mean(g[h])} for h in BATCHES},
                                  "pooled_companion": {"C": mean(fp) - mean(g["A"] + g["B"])}})
    return {"schema": PENTA5X_SCHEMA, "status": status, "missing": [], "release_hold": {}, "note": {"sha256": note_sha}, "payload": {"sha256": "5" * 64},
            "script": {"sha256": "6" * 64}, "cells": cells}, (lambda m, s, r, w, q: val(m, s, ALL6.index(r), q))


def self_test(tmp_root):
    checks = []

    def ok(name, cond):
        assert cond, name; checks.append(name)

    def raises(fn, msg):
        try: fn()
        except ValueError as exc: return str(exc).startswith(msg)
        return False
    check_pins(); ok("pins", True)
    lv, rec = low_frozen(); frozen = derived_frozen_directions(lv); tl, th = tri_low_runs(), tri_high_runs()
    final = NOTE_SHA not in PLACEHOLDERS and PAYLOAD_SHA not in PLACEHOLDERS
    want_rows = {"rows": 48, "frozen_cells_value_checked": 48, "pending_rows": 24}
    ok("draft_note_pinned_and_" + ("final_pins_filled_final_note_rows" if final else "placeholders_present"), sha(DRAFT_NOTE) == DRAFT_SHA and (
        (final and sha(NOTE) == NOTE_SHA and check_note_text(NOTE.read_text(encoding="utf-8"), frozen) == want_rows)
        or (not final and NOTE_SHA in PLACEHOLDERS and PAYLOAD_SHA in PLACEHOLDERS)))
    ok("frozen_low_values_eq_runs_tsv_and_reference_directions_44_of_48", len(lv) == 480 and {k: v["direction"] for k, v in frozen.items()} == REF_DIR_FROZEN
       and sum(v is not None for v in REF_DIR_FROZEN.values()) == 44 and abs(frozen[("G1a", "M2", "main", "O")]["A"] - 0.0214) < 5e-5
       and abs(frozen[("G4", "M3", "main", "O")]["pooled"] - 0.2906) < 5e-5 and rec[("M2", "main", "O", "SFKFS", "SKFFS")] == "reverse range separation in both batches")
    text = DRAFT_NOTE.read_text(encoding="utf-8")
    ok("draft_note_section_4_2_rows_values_and_phrases", check_note_text(text, frozen) == want_rows)
    bad1 = text.replace("| G1a SFKFS−SKFFS | M2 | O | SFKFS higher |", "| G1a SFKFS−SKFFS | M2 | O | SFKFS lower |", 1)
    bad2 = text.replace("+0.2527(+) / +0.2539(+)", "+0.2537(+) / +0.2539(+)", 1)
    bad3 = text.replace("| G6 SWFDS−SWDFS | M3 | O | pending penta5x judge record |", "| G6 SWFDS−SWDFS | M3 | O | SWFDS lower |", 1)
    bad4 = text.replace("magnitude change does not exceed the existing batch scales", "magnitude change does not exceed the batch scales")
    ok("note_mutations_refused", len({text, bad1, bad2, bad3, bad4}) == 5 and raises(lambda: check_note_text(bad1, frozen), "reference_directions_ne_note_table:G1a:M2:main:O")
       and raises(lambda: check_note_text(bad2, frozen), "note_ref_table_value_ne:G1a:M3:O:main:A") and raises(lambda: check_note_text(bad3, frozen), "note_ref_table_pending_row_ne")
       and raises(lambda: check_note_text(bad4, frozen), "note_phrases_absent:magnitude change does not exceed the existing batch scales"))
    g4h = tri_contrast(tl, th, "M2", "WKW", "KWW", "main", "O", "high"); g6h = tri_contrast(tl, th, "M3", "WFD", "WDF", "main", "O", "high")
    g4l = tri_contrast(tl, th, "M3", "WKW", "KWW", "main", "O", "low"); g1h = tri_contrast(tl, th, "M2", "FKF", "KFF", "main", "O", "high")
    ok("tripeptide_layers_low_table_and_high_record", abs(g4h["B2"] + 0.0234) < 5e-5 and abs(g4h["B2′"] + 0.0239) < 5e-5 and abs(g6h["B1"] + 0.2054) < 5e-5
       and abs(g6h["B2"] + 0.2062) < 5e-5 and abs(g4l["B3"] - 0.2531) < 5e-5 and abs(g4l["B4"] - 0.2500) < 5e-5 and g1h is not None
       and abs(g1h["B2′"] - (mean([0.20459893218582664, 0.20503712241004945, 0.20578615415225926]) - mean([0.2800366145641717, 0.28015254582915494, 0.28172517577922684]))) < 1e-12
       and tri_contrast(tl, th, "M3", "FKF", "KFF", "main", "O", "high") is not None)
    m3a, m3b = tri_contrast(tl, th, "M3", "FKF", "KFF", "main", "O", "high"), tri_contrast(tl, th, "M3", "FKF", "FFK", "late", "d", "high")
    m3src = m3_g1_high_sources(); kff4 = m3src["KFF_s4"][1]["layers"]["main"]["run_mean"]["O_mean_covered_peptides"]
    ok("m3_g1_tripeptide_high_b1_plus_b2_with_caliber_evidence", m3a["batches"] == ("B1", "B2") and abs(m3a["B1"] - 0.2298) < 5e-5
       and abs(m3a["B2"] - 0.2299) < 5e-5 and abs(m3a["pooled"] - 0.2299) < 5e-5 and abs(m3b["pooled"] + 0.3843) < 5e-5
       and abs(kff4 - 0.12185) < 1e-5 and th[("M3", "KFF", "s4", "main", "O")] == kff4 and m3src["FFK_s2"][0] == "B1" and m3src["FKF_s6"][0] == "B2"
       and 323.8 < mean([th[("M3", "FKF", r, "main", "c")] for r in ("s4", "s5", "s6")]) < 324.6)
    saved_p = (NOTE_SHA, PAYLOAD_SHA)
    try:
        globals().update(NOTE_SHA=PLACEHOLDERS[0], PAYLOAD_SHA=PLACEHOLDERS[1]); refused_ph = raises(lambda: build({}, "x", "y"), "placeholder_sha_refused")
    finally:
        globals()["NOTE_SHA"], globals()["PAYLOAD_SHA"] = saved_p
    ok("build_refuses_placeholders", refused_ph)
    # synthetic candidate (non-default arm -> node table), receipts and streams
    td = Path(tempfile.mkdtemp(prefix="penta8h_tables_selftest_", dir=tmp_root)).resolve(); rdir = td / "receipts"; rdir.mkdir()
    an = {"M2_PENTA8H_G1_HIGH_A": "xb1n", "M2_PENTA8H_G1_HIGH_B": "xb3n", "M2_PENTA8H_G4_HIGH_A": "m2.1", "M2_PENTA8H_G4_HIGH_B": "bj2",
          "M2_PENTA8H_G6_HIGH_A": "m2.1", "M2_PENTA8H_G6_HIGH_B": "bj2", "M3_PENTA8H_G1_HIGH_A": "bj1", "M3_PENTA8H_G1_HIGH_B": "m3",
          "M3_PENTA8H_G4_HIGH_A": "xb1n", "M3_PENTA8H_G4_HIGH_B": "xb3n", "M3_PENTA8H_G6_HIGH_A": "bj1", "M3_PENTA8H_G6_HIGH_B": "m3"}
    note_sha, pay_sha = "f" * 64, "e" * 64
    cand = {"declaration": {"sha256": note_sha}, "payload": {"sha256": pay_sha}, "arm_node": an, "program_key": "arm", "programs": {}, "runs": {}}; rs_by = {}
    for arm, (model, group, half) in ARMS.items():
        rs = []
        for seq in [s for s in SEQS if GROUP[s] == group]:
            for i, rep in enumerate(BATCHES[half]):
                k = i + (3 if half == "B" else 0); q = CHARGE[seq]
                mc = {("PEP_A" if model == "M2" else "PEP_0"): N, "W": 38000, ("NA+" if model == "M2" else "NA"): 723 + (1200 if q < 0 else 0),
                      ("CL-" if model == "M2" else "CL"): 723 + (1200 if q > 0 else 0)}
                if (model, seq, rep) == ("M3", "SWDFS", "r4"): mc["NA"] = 723      # wrong direction: flagged, not a stop
                rc = {"run_id": f"rid/{model}/{seq}/{rep}", "packing": {"molecule_counts": mc}}
                p = rdir / f"{model}_{seq}_{rep}.json"; p.write_text(json.dumps(rc)); rs.append(_result(model, seq, rep, arm, k, sha(p)))
        cand["programs"][arm] = {"host": "h-" + an[arm], "node": an[arm], "model": model, "n_runs": len(rs)}
        cand["runs"][arm] = [{"run": r["run"], "sequence": r["sequence"], "replicate": r["replicate"], "arm": r["arm"], "run_id": r["run_id"]} for r in rs]
        rs_by[arm] = rs
    cpath = td / "candidate.json"; cpath.write_text(json.dumps(cand)); csha = sha(cpath)

    def stream(arm, rs, tail=None, start_sha=note_sha, c=csha, tag=""):
        ev = [{"event": "PRE_CLAIM_PROBE", "hostname": "h-" + an[arm]},
              {"event": "READOUT_START", "candidate_sha256": c, "node": an[arm], "host": "h-" + an[arm], "declaration_sha256": start_sha}]
        for r in rs: ev += [{"event": "RUN_START", "run": r["run"]}, {"event": "RUN_READOUT_COMPLETE", "result": r}]
        ev += tail if tail is not None else [{"event": "ALL_COMPLETE", "n_runs": len(rs)}, {"event": "SSH_CLOSED", "returncode": 0}]
        f = td / f"readout_{arm}_{tag}{len(list(td.iterdir()))}.jsonl"; f.write_text("".join(json.dumps(e) + "\n" for e in ev)); return f
    files = {a: stream(a, rs_by[a]) for a in ARMS}
    lr = lambda fs, cd=cand, cs=csha, **kw: load_readouts(fs, cd, cs, note_sha, pay_sha, **kw)
    r0 = lr(files); ctx = context(r0[0], r0[1], r0[2]); j = judge(ctx)
    cell = lambda jj, f, m, w, q: next(c for c in jj["cells"] if (c["family"], c["model"], c["window"], c["quantity"]) == (f, m, w, q))
    st = lambda jj, f, m: jj["models"][f][m]["main_window_statement"]
    ok("twelve_arm_readouts_from_candidate", set(r0[3]) == set(ARMS) and all(f["status"] == "COMPLETE" for f in r0[3].values()) and len(r0[0]) == 96
       and raises(lambda: load_readouts(files, cand, csha, note_sha, "0" * 64), "candidate_payload_ne_pin")
       and raises(lambda: lr({**files, "M3_PENTA8H_G1_HIGH_B": stream("M3_PENTA8H_G1_HIGH_B", rs_by["M3_PENTA8H_G1_HIGH_B"], start_sha="0" * 64)}),
                  "readout_start_ne_candidate_or_note:M3_PENTA8H_G1_HIGH_B"))
    ok("model_level_statements_without_penta5x", st(j, "G1a", "M3") == SENTENCE.format(fam="G1a") and st(j, "G1b", "M3") == SENTENCE.format(fam="G1b")
       and st(j, "G4", "M3") == SENTENCE.format(fam="G4") and st(j, "G4", "M2") == SENTENCE.format(fam="G4") and st(j, "G1a", "M2") == LISTED
       and st(j, "G1b", "M2") == LISTED and all(st(j, f, m) == "not applicable (low-concentration readout absent)" for f in ("G4_13", "G4_adj", "G6") for m in MODELS))
    a1, a2, a3 = cell(j, "G1a", "M2", "main", "O"), cell(j, "G1a", "M2", "main", "A"), cell(j, "G1b", "M2", "main", "A")
    ok("categories_cross_batch_and_replicate_support", a1["cross_batch"] == "reverse range separation in both batches" and a2["cross_batch"] == "A same-direction range separation / B unresolved"
       and a3["cross_batch"] == "A same-direction range separation / B reverse range separation" and cell(j, "G1b", "M2", "main", "O")["cross_batch"] == "A separation (SFKFS higher)·exploratory / B separation (SFKFS higher)·exploratory"
       and cell(j, "G1b", "M2", "late", "U")["cross_batch"] == "A unresolved / B unresolved" and cell(j, "G4", "M2", "main", "U")["cross_batch"].endswith("separation (SWKWS higher)·exploratory")
       and cell(j, "G4_13", "M3", "main", "d")["cross_batch"] == "A separation (SWKWS shorter)·exploratory / B separation (SWKWS shorter)·exploratory"
       and a2["replicate_support"]["text"] == "same direction 1/2; reverse 0/2; unresolved 1/2; exploratory separation 0/2; missing 0/2" and a1["replicate_support"]["reverse"] == 2)
    m3o = cell(j, "G1a", "M3", "main", "O"); cp = m3o["condition_package"]; g6o = cell(j, "G6", "M3", "main", "O")
    ok("condition_package_magnitude_scales_and_absent_low", cp["magnitude_rule"] == "same_sign"
       and abs(cp["abs_C_high_minus_abs_C_low"] - (abs(m3o["pooled_companion"]["C"]) - abs(frozen[("G1a", "M3", "main", "O")]["pooled"]))) < 1e-12
       and cp["abs_C_high_minus_abs_C_low"] < 0 and cp["magnitude_word"] == "smaller at high concentration" and cp["dC_vs_scales"] == SCALE_ABOVE and abs(cp["scale_references"]["C_high_A_minus_B_abs"]) < 1e-12
       and abs(cp["scale_references"]["C_low_A_minus_B_abs"] - abs(frozen[("G1a", "M3", "main", "O")]["A"] - frozen[("G1a", "M3", "main", "O")]["B"])) < 1e-12
       and a1["condition_package"]["magnitude_rule"] == "sign_differs_or_zero_category_only" and g6o["low"] is None
       and g6o["condition_package"]["statement"] == LOW_ABSENT and g6o["reference_direction"] is None
       and j["denominators"]["all"] == {**j["denominators"]["all"], "cells": 96, "with_reference_direction": 44, "with_low_layer": 48})
    # a synthetic penta5x judge record: SWWKS families with the cross-round tag; G6 from its in-round low cells
    p5doc, p5val = _p5x_record(lv, PENTA5X_NOTE_SHA); p5f = td / "penta5x_judge.json"; p5f.write_text(json.dumps(p5doc)); p5spec = f"{p5f}={sha(p5f)}"
    ctx5 = context(r0[0], r0[1], r0[2], p5spec); j5 = judge(ctx5)
    t13 = cell(j5, "G4_13", "M3", "main", "O")
    ok("penta5x_record_references_with_cross_round_tag", t13["reference_direction"] == "above" and t13["cross_batch"] == "same-direction range separation in both batches" + CROSS_TAG
       and t13["batch_A"]["category_zh"] == "same-direction range separation" + CROSS_TAG and st(j5, "G4_13", "M3") == SENTENCE.format(fam="G4-13") + CROSS_TAG
       and cell(j5, "G4_adj", "M3", "main", "O")["reference_direction"] is None and st(j5, "G4_adj", "M3") == LISTED
       and cell(j5, "G6", "M3", "main", "O")["cross_batch"] == "same-direction range separation in both batches" and st(j5, "G6", "M3") == SENTENCE.format(fam="G6")
       and t13["low"]["unit"] == SHARED_LOW and "SWWKS low-concentration batch offset" in t13["condition_package"]["note"]
       and j5["denominators"]["all"]["with_low_layer"] == 96 and ctx5["p5x"]["facts"]["usable"] is True)
    bad_note, _ = _p5x_record(lv, "0" * 64); f1 = td / "p5_badnote.json"; f1.write_text(json.dumps(bad_note))
    inc, _ = _p5x_record(lv, PENTA5X_NOTE_SHA, status="JUDGED_INCOMPLETE_INPUT_affected_units_cannot_be_judged"); f2 = td / "p5_incomplete.json"; f2.write_text(json.dumps(inc))
    tam, _ = _p5x_record(lv, PENTA5X_NOTE_SHA, tamper=True); f3 = td / "p5_tamper.json"; f3.write_text(json.dumps(tam))
    ctx_inc = context(r0[0], r0[1], r0[2], f"{f2}={sha(f2)}"); j_inc = judge(ctx_inc)
    ok("penta5x_record_refusals_and_incomplete_not_reported", raises(lambda: load_penta5x(f"{p5f}={'0' * 64}", lv), "penta5x_judge_sha_ne")
       and raises(lambda: load_penta5x(f"{f1}={sha(f1)}", lv), "penta5x_judge_note_ne")
       and raises(lambda: load_penta5x(f"{f3}={sha(f3)}", lv), "penta5x_g4_round_values_ne_frozen:W13:M3:main:O")
       and cell(j_inc, "G6", "M3", "main", "O")["low"] is None and cell(j_inc, "G6", "M3", "main", "O")["condition_package"]["statement"].startswith("low-concentration judge record incomplete")
       and st(j_inc, "G6", "M3").startswith("not applicable (low-concentration judge record incomplete"))
    # penta5x per-run table (low concentrations of SWWKS / SWDFS / SWFDS) and the WWK judge record (tripeptide layer of G4-13 / G4-adj)
    p5rows = [{"model": m, "sequence": s, "replicate": r, "window": w, "unit": "run", **{RUNS_COL[q]: "%.6f" % p5val(m, s, r, w, q) for q in QUANT},
               "conc_molecular_mM": "%.6f" % (148.0 + 0.1 * ALL6.index(r))} for m in MODELS for s in ("SWWKS", "SWDFS", "SWFDS") for r in ALL6 for w in WINDOWS]
    p5r = td / "penta5x_runs.tsv"; p5r.write_text(tsv(p5rows)); p5rbad = td / "penta5x_runs_bad.tsv"
    p5rows[0] = dict(p5rows[0], O="0.999999"); p5rbad.write_text(tsv(p5rows))
    wv = [0.12 + 0.001 * i for i in range(6)]; wcells = []
    for m in MODELS:
        for cond in ("low", "high"):
            for w in WINDOWS:
                for q in QUANT:
                    v = wv if q == "O" else [{"d": 1.10, "U": 6.0, "A": 8.0}[q]] * 6
                    for x in ("WKW", "KWW"):
                        six = tri_low_six(tl, m, x, w, q) if cond == "low" else tri_high_six(th, m, x, w, q)
                        wcells.append({"model": m, "condition": cond, "window": w, "quantity": q, "contrast": x + "−WWK", "C": {"A": None, "B": None, "pooled": mean(six) - mean(v)},
                                       "batches": {"A": {"values": {"WWK": v[:3], x: []}}, "B": {"values": {"WWK": v[3:], x: []}}}})
    wj = td / "wwk_judge.json"; wj.write_text(json.dumps({"schema": WWK_SCHEMA, "note_sha256": WWK_NOTE_SHA, "payload_sha256": "9" * 64, "cells": wcells}))
    wc2 = json.loads(json.dumps(wcells)); wc2[0]["C"]["pooled"] += 0.01; wbad = td / "wwk_judge_bad.json"
    wbad.write_text(json.dumps({"schema": WWK_SCHEMA, "note_sha256": WWK_NOTE_SHA, "cells": wc2}))
    ctxw = context(r0[0], r0[1], r0[2], p5spec, f"{p5r}={sha(p5r)}", f"{wj}={sha(wj)}"); jw = judge(ctxw); fp = full_process(jw, ctxw); fp0 = full_process(j, ctx)
    row = lambda rows, f, m, w, q: next(x for x in rows if (x["family"], x["model"], x["window"], x["quantity"]) == (FAM[f]["label"], m, w, q))
    r13 = row(fp, "G4_13", "M3", "main", "O"); rg1 = row(fp, "G1a", "M3", "main", "O"); rg4 = row(fp, "G4", "M2", "main", "O")
    ok("full_process_two_by_two_tri_penta_layers", len(fp) == 96 and abs(r13["C3_low"] - (mean(tri_low_six(tl, "M3", "WKW", "main", "O")) - mean(wv))) < 1e-12
       and abs(r13["C3_high"] - (mean(tri_high_six(th, "M3", "WKW", "main", "O")) - mean(wv))) < 1e-12 and abs(rg1["C3_high"] - m3a["pooled"]) < 1e-12
       and rg1["tri_record_flags"] == M3_G1_HIGH_SOURCE and rg1["sign_C5_vs_C3_high"] == "same sign" and abs(rg1["C5_minus_C3_high"] - (0.25 - m3a["pooled"])) < 1e-9
       and rg1["sign_C5_vs_C3_low"] == "same sign" and rg4["sign_C5_vs_C3_low"] == "opposite sign"
       and abs(rg4["C_high_minus_C_low_tri"] - (g4h["pooled"] - tri_contrast(tl, th, "M2", "WKW", "KWW", "main", "O", "low")["pooled"])) < 1e-12
       and row(fp0, "G4_13", "M2", "main", "O")["C3_low"] == WWK_ABSENT and row(fp0, "G6", "M2", "main", "O")["C5_low"] == LOW_ABSENT
       and raises(lambda: load_wwk(f"{wbad}={sha(wbad)}", tl, th), "wwk_judge_C_ne_rederived:M2:low:main:O:WKW")
       and raises(lambda: context(r0[0], r0[1], r0[2], p5spec, f"{p5rbad}={sha(p5rbad)}"), "penta5x_runs_tsv_ne_judge_record:M2:SWWKS:r1:main:O"))
    # missing arm readout -> its runs NOT_READ; statements not evaluable; transport break; decode stop; QC hold; excluded run quoted
    r2 = lr({a: f for a, f in files.items() if a != "M3_PENTA8H_G1_HIGH_A"}, allow_incomplete=True); j2 = judge(context(r2[0], r2[1], r2[2]))
    ok("missing_arm_readout_all_not_read", sum(1 for m in r2[1].values() if m["arm"] == "M3_PENTA8H_G1_HIGH_A") == 9 and st(j2, "G1a", "M3") == NOT_EVALUABLE
       and cell(j2, "G1a", "M3", "main", "O")["cross_batch"].startswith("A NOT_READ") and cell(j2, "G1a", "M3", "main", "O")["pooled_companion"].get("C") is None
       and st(j2, "G4", "M3") == SENTENCE.format(fam="G4") and raises(lambda: lr({a: f for a, f in files.items() if a != "M3_PENTA8H_G1_HIGH_A"}),
                                                                       "readout_missing_refused_without_allow_incomplete:M3_PENTA8H_G1_HIGH_A"))
    a4 = "M3_PENTA8H_G4_HIGH_B"; rs = rs_by[a4][:4]
    r3 = lr({**files, a4: stream(a4, rs, tail=[{"event": "STREAM_CORRUPT"}, {"event": "SSH_CLOSED", "returncode": 0}])}, allow_incomplete=True)
    stop_tail = [{"event": "RUN_START", "run": rs_by[a4][4]["run"]}, {"event": "READOUT_STOP_NOT_PRODUCTION_FAILURE", "error": "RuntimeError:x"}, {"event": "SSH_CLOSED", "returncode": 0}]
    r3b = lr({**files, a4: stream(a4, rs, tail=stop_tail)}, allow_incomplete=True)
    ok("transport_break_and_decode_stop", sum(1 for v in r3[2].values() if "TRANSPORT_ANOMALY_CHECK_UNDER_A9" in v) == 4
       and sum(1 for m in r3[1].values() if m["arm"] == a4 and m.get("upstream_cause") == "read not reached") == 5
       and [m["run"] for m in r3b[1].values() if m["code"] == "TECHNICAL_STOP"] == [rs_by[a4][4]["run"]] and not r3b[2])
    aq = "M2_PENTA8H_G4_HIGH_A"; rq = [dict(r) for r in rs_by[aq]]; ix = next(i for i, r in enumerate(rq) if r["sequence"] == "SWWKS")
    rq[ix] = dict(rq[ix], final_xtc_vs_GRO_qc={"agreement_within_0_002nm": False})
    j4 = judge(context(*lr({**files, aq: stream(aq, rq)})[:3]))
    ok("qc_hold_propagates_to_both_swwks_families", "A9_qc_600ns" in cell(j4, "G4_13", "M2", "main", "O")["release_hold"]
       and "A9_qc_600ns" in cell(j4, "G4_adj", "M2", "late", "U")["release_hold"] and not cell(j4, "G4", "M2", "main", "O")["release_hold"])
    ax = "M3_PENTA8H_G6_HIGH_B"; cand5 = json.loads(cpath.read_text()); cand5["excluded_not_bound"] = {ax: {"SWFDS_r5": "B3_RUN_TECHNICAL_FAIL"}}
    cand5["runs"][ax] = [c for c in cand5["runs"][ax] if c["run"] != "SWFDS_r5"]; cand5["programs"][ax]["n_runs"] = 5
    c5 = td / "candidate5.json"; c5.write_text(json.dumps(cand5)); c5s = sha(c5)
    f5 = {a: stream(a, [r for r in rs_by[a] if r["run"] != "SWFDS_r5" or a != ax], c=c5s, tag="c5_") for a in ARMS}
    r5 = load_readouts(f5, cand5, c5s, note_sha, pay_sha); j5b = judge(context(r5[0], r5[1], r5[2], p5spec))
    ok("excluded_run_quoted_not_read", r5[1][("M3", "SWFDS", "r5")] == {"run": "SWFDS_r5", "arm": ax, "code": "NOT_READ", "upstream_cause": "B3_RUN_TECHNICAL_FAIL"}
       and cell(j5b, "G6", "M3", "main", "O")["cross_batch"] == "A same-direction range separation / B NOT_READ" and st(j5b, "G6", "M3") == NOT_EVALUABLE)
    # concentration: TPR receipts (mass), receipt copies (ions, direction, salt pairs), side by side with the low packages
    tp = []
    for pl in MODELS:
        doc = {"schema": TPR_SCHEMA, "status": TPR_PASS, "pipeline": pl, "checker": {"sha256": PINS[TPR_CHECKER]},
               "tprs": [{"pass": True, "sequence": s, "facts": {"mass_total": MASS_EXPECTED[pl][s], "n_atoms": BEADS[pl][s]}} for s in SEQS]}
        p = td / f"tpr_{pl}.json"; p.write_text(json.dumps(doc)); tp.append(p)
    pbad = td / "tpr_bad.json"; pbad.write_text(json.dumps({**json.loads(tp[0].read_text()), "status": "PENTA8H_TPR_CHECK_STOP"}))
    pwm = td / "tpr_wrongmass.json"
    pwm.write_text(json.dumps({**json.loads(tp[1].read_text()), "tprs": [{"pass": True, "sequence": "SWWKS", "facts": {"mass_total": 800.0, "n_atoms": 19}}]}))
    mass, tf = load_tpr_checks(tp + [pbad]); arms = candidate_arms(cand); conc = concentration_table(ctx, arms, cand, mass, index_receipts([rdir]))
    crow = lambda m, s, r, w="main": next(x for x in conc if (x["model"], x["sequence"], x["replicate"], x["window"]) == (m, s, r, w))
    bc = concentration_by_condition(ctxw, mass)
    brow = lambda m, s, layer: next(x for x in bc if (x["model"], x["sequence"], x["window"]) == (m, s, "main") and x["layer"].startswith(layer))
    ok("concentration_mass_ions_salt_pairs_and_low_side_by_side", len(conc) == 192 and mass[("M2", "SKWWS")] == 1008.0 and mass[("M3", "SWDFS")] == 792.0
       and [f["used_for_mass"] for f in tf] == [True, True, False] and abs(crow("M2", "SFKFS", "r1")["mass_conc_g_per_L"] - 300.0 * 918.0 / 1000.0) < 1e-9
       and crow("M3", "SWKWS", "r2")["bead_conc_mM"] == 300.0 * 19 and crow("M2", "SKFFS", "r1")["NA_minus_CL"] == -1200 and crow("M2", "SKFFS", "r1")["ion_direction_ok"] is True
       and crow("M3", "SWFDS", "r6")["NA_minus_CL"] == 1200 and crow("M3", "SWDFS", "r4")["ion_direction_ok"] is False and crow("M3", "SWFDS", "r6")["salt_pairs_within_1"] is True
       and crow("M2", "SWDFS", "r2")["itp_sha_eq_expected"] is True and abs(crow("M2", "SKFFS", "r1")["box_edge_equiv_nm"] - (1200000.0 / (AVOGADRO_NM3 * 300.0)) ** (1 / 3)) < 1e-12
       and concentration_table(ctx, arms, cand, {}, {})[0]["mass_conc_g_per_L"] is None and raises(lambda: load_tpr_checks([pwm]), "tpr_check_mass_ne_expected:M3:SWWKS")
       and brow("M2", "SKFFS", "pentapeptide high-concentration")["c_mean_mM"] == 300.0 and 142.0 < brow("M2", "SKFFS", "pentapeptide low-concentration")["c_mean_mM"] < 144.0
       and abs(brow("M3", "SWWKS", "pentapeptide low-concentration")["c_mean_mM"] - mean([148.0 + 0.1 * i for i in range(6)])) < 1e-9
       and brow("M3", "SFKFS", "tripeptide high-concentration")["n_runs"] == 6 and brow("M3", "SFKFS", "tripeptide high-concentration")["source"].startswith(M3_G1_HIGH_SOURCE)
       and brow("M2", "SWKWS", "tripeptide high-concentration")["n_runs"] == 6
       and brow("M2", "SWWKS", "tripeptide low-concentration")["n_runs"] == 0 and len(bc) == 2 * 8 * 2 * 4)
    # companion tables, outputs (O_EXCL 0444)
    per_run, per_block, offsets, level = companion_tables(ctxw)
    lsk = next(x for x in level if (x["model"], x["window"], x["sequence"], x["quantity"]) == ("M3", "main", "SFKFS", "O"))
    lso = next(x for x in offsets if (x["model"], x["window"], x["sequence"], x["quantity"]) == ("M2", "main", "SWDFS", "d"))
    ok("companions_batch_offsets_and_level_shifts", len(per_run) == 192 and len(per_block) == 1152 and len(offsets) == 128 and len(level) == 128
       and lsk["range_relation"] == "all 6 high-concentration runs below all 6 low-concentration runs" and abs(lsk["shift_high_minus_low"] - (0.4025 - mean([lv[("M3", "SFKFS", r, "main", "O")] for r in ALL6]))) < 1e-9
       and abs(lso["high_batch_offset_B_minus_A"] - 0.003) < 1e-9 and abs(lso["low_batch_offset_B_minus_A"] - 0.003) < 1e-9
       and next(x for x in companion_tables(ctx)[3] if x["sequence"] == "SWWKS")["shift_high_minus_low"] == LOW_ABSENT)
    meta, jj, texts, *_ = tabulate(ctxw, arms, cand, r0[3], mass, tf, index_receipts([rdir]), {})
    write_outputs(td / "out", texts); modes = {p.name: oct(p.stat().st_mode & 0o777) for p in (td / "out").iterdir()}
    ok("tabulate_outputs", meta["status"] == "JUDGED_COMPLETE_INPUT" and meta["penta5x_low_record"]["usable"] is True and meta["arm_node"] == an
       and set(modes.values()) == {"0o444"} and len(modes) == 10 and len(texts["penta8h_cells.tsv"].splitlines()) == 97
       and len(texts["penta8h_full_process.tsv"].splitlines()) == 97 and meta["denominators"]["all"]["with_low_layer"] == 96)
    # end-to-end build under a stand-in final note (the pinned draft: same §4.2 rows) and a stand-in payload sha; then a note-pin mismatch
    dsha = sha(DRAFT_NOTE); ce = json.loads(cpath.read_text()); ce["declaration"] = {"sha256": dsha}
    ce_p = td / "candidate_e2e.json"; ce_p.write_text(json.dumps(ce)); ce_s = sha(ce_p)
    fe = {a: stream(a, rs_by[a], start_sha=dsha, c=ce_s, tag="e2e_") for a in ARMS}
    saved = (NOTE, NOTE_SHA, PAYLOAD_SHA)
    try:
        globals().update(NOTE=DRAFT_NOTE, NOTE_SHA=dsha, PAYLOAD_SHA=pay_sha)
        me, je = build(fe, ce_p, td / "out_e2e", False, tp, [rdir], p5spec, f"{p5r}={sha(p5r)}", f"{wj}={sha(wj)}")
        globals()["NOTE_SHA"] = "a" * 64; pin_refused = raises(lambda: build(fe, ce_p, td / "out_e2e_refused"), "note_sha_ne_pin")
    finally:
        globals()["NOTE"], globals()["NOTE_SHA"], globals()["PAYLOAD_SHA"] = saved
    fe_names = sorted(p.name for p in (td / "out_e2e").iterdir()); jx = json.loads((td / "out_e2e" / "penta8h_judge.json").read_text(encoding="utf-8"))
    ok("end_to_end_build_under_standin_final_note", me["status"] == "JUDGED_COMPLETE_INPUT" and me["note"]["sha256"] == dsha and me["payload"]["sha256"] == pay_sha
       and len(fe_names) == 10 and me["wwk_record"]["note_sha256"] == WWK_NOTE_SHA and me["penta5x_low_record"]["note_sha256"] == PENTA5X_NOTE_SHA
       and len(jx["cells"]) == 96 and jx["models"]["G1a"]["M3"]["main_window_statement"] == SENTENCE.format(fam="G1a")
       and all(oct((td / "out_e2e" / n).stat().st_mode & 0o777) == "0o444" for n in fe_names) and pin_refused and not (td / "out_e2e_refused").exists())
    print(json.dumps({"self_test": "PASS", "n_checks": len(checks), "checks": checks, "note_final": final}, ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--build", action="store_true"); ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--readout", action="append", default=[]); ap.add_argument("--candidate"); ap.add_argument("--out")
    ap.add_argument("--allow-incomplete", action="store_true"); ap.add_argument("--tpr-check", action="append", default=[])
    ap.add_argument("--receipts", action="append", default=[]); ap.add_argument("--penta5x-judge"); ap.add_argument("--penta5x-runs"); ap.add_argument("--wwk-judge")
    ap.add_argument("--check-note"); ap.add_argument("--tmp")
    a = ap.parse_args()
    if a.self_test: self_test(a.tmp or tempfile.gettempdir())
    elif a.check_note:
        check_pins(); lv0, _ = low_frozen()
        print(json.dumps(check_note_text(Path(a.check_note).read_text(encoding="utf-8"), derived_frozen_directions(lv0)), ensure_ascii=False))
    elif a.build:
        paths = dict(x.split("=", 1) for x in a.readout); require(a.candidate and a.out, "build_needs_candidate_out")
        m, _ = build(paths, a.candidate, a.out, a.allow_incomplete, a.tpr_check, a.receipts, a.penta5x_judge, a.penta5x_runs, a.wwk_judge)
        print(json.dumps({"status": m["status"], "out": a.out}, ensure_ascii=False))
    else: ap.print_help()
