# Paper 2 low-concentration (0.15 M) readout results (2026-09-28)

Basis: the [low-concentration preread note](paper2_low_concentration_preread_note_2026-09-27.md) (sha `5f559882…`, written 2026-09-27T12:51Z) and the readout definitions of §2 of the [09-10 preread declaration](paper2_preread_statement_2026-09-10.md) (sha `745b124e…`).
Judging script `second_paper_lowconc_prediction_check_20260927.py` (`a32258ec…`), site core sha `c54821fa…` (consistent with the 09-10 site-core regression record).
Machine results: `paper2_derived/LOW_B34_judge_20260928.json` (sha `5f978acf…`). Full per-run, per-block table: `paper2_derived/LOW_B34_full_table_20260928.tsv` (sha `3c129e97…`, 4704 rows = 336 runs × 2 windows × (run endpoint + 6 blocks)); its run endpoints equal those of the judgment file value by value (0 mismatches).
Nature: exploratory description. Three-run range-separation criterion; no significance testing, no equivalence ruling; not a result under formal scientific-derivation authorization.

---

## 0. Summary of results

- **G1 (prespecified direction): two models, two references, two batches, primary and late windows all "retained".** Both models are "model fully retained (both references retained across batches)". The direction proposed by high-concentration B1 and reproduced by B2 still holds in the low-concentration condition package: in Martini 2.1, FKF has lower sharing and a longer ring distance than KFF and FFK; in adapted-M3 the direction is opposite. `partially retained` / `insufficient support` / technical interruption did not occur.
- **G2–G6 (no prespecified direction; 10 comparisons per model per window = 5 groups × O, d):**

  | | Primary window | Late window |
  |---|---|---|
  | Martini 2.1 | 10 items both batches separated in the same direction | 8 items both batches separated in the same direction; G2 O, G6 O neither batch separated |
  | adapted-M3 | 9 items both batches separated in the same direction; G5 O only one batch separated (B4) | 10 items both batches separated in the same direction |

  "Both batches separated in opposite directions" did not occur. All directions are **exploratory findings**, not verification of predictions. Most differences are very small, and several are of the same order as the members' own batch offsets (see §6).
- **Post hoc exploratory finding (not part of the prespecified judgments; see §8):** in adapted-M3, the 10 sequences whose two aromatic residues are separated by one residue (positions 1,3) and the 15 sequences whose two aromatic residues are adjacent (excluding the R/K-flagged KYF, RYF, KYW) are completely separated run by run in O and d (in both the primary and the late window). In M3, G1, G4 and G6 happen all to be "1,3 versus adjacent" comparisons; this is a post hoc observation, and G1 is not reinterpreted on this basis. In Martini 2.1 the ranges of these two classes of sequences overlap. The registered M3 scFix reference-phase competition explanation is still not excluded.

## 1. Execution record

- **Timing:** the preread note was finalized at 2026-09-27T12:51Z; the earliest first read (`READOUT_START`) on the seven nodes was at 2026-09-28T01:27:13Z, later than the finalization of the note. The author's 09-27e GO is archived (`rulings/AUTHOR_INPUT_20260927e_…`, sha `2c9250de…`).
- **Pre-execution check:** payload `580a0f48…`, judgment `a32258ec…`, note `5f559882…`, candidate `d595d910…` all unchanged; none of the 7 nodes had a gmx process or a batch process. Each node executed after its new-12 MD completed, in the order "extraction → B2/B2′ → new-12 readout → this readout" (xb2 has no new-12 arm; its order was "extraction → B2/B2′ → this readout"), one process at a time, read-only.

| Node | Candidate | Runs | READOUT_START (UTC) | ALL_COMPLETE (UTC) | Wall clock s | remote_writes | ssh rc | Readout sha |
|---|---|---:|---|---|---:|---:|---:|---|
| m2.1 | d595d910… | 30 | 09-28 01:27:13 | 01:37:42 | 629 | 0 | 0 | `2fa89019…` |
| xb2 | d595d910… | 30 | 01:27:13 | 01:37:30 | 617 | 0 | 0 | `f7b2c949…` |
| xb3 | d595d910… | 42 | 01:27:13 | 01:43:12 | 959 | 0 | 0 | `cd3be849…` |
| bj2 | d595d910… | 36 | 01:27:13 | 01:38:43 | 690 | 0 | 0 | `ed3a37d3…` |
| bj1 | d595d910… | 66 | 01:27:53 | 01:50:58 | 1385 | 0 | 0 | `e827a7ab…` |
| m3 | d595d910… | 102 | 01:27:13 | 02:04:21 | 2228 | 0 | 0 | `b7c47a2e…` |
| xb1 (third execution) | eb7cddc6… | 30 | 01:52:24 | 02:02:48 | 624 | 0 | 0 | `d2caadf2…` |
| **Total** | | **336** | | | | **0** | | |

- **Disclosure of the three xb1 executions:**
  - First (original candidate `d595d910…`): the probe before writing the execution marker passed; the formal connection was closed during the handshake (ssh 255). The remote program did not start; no `READOUT_START`; zero readouts.
  - Second (same candidate. Original text of note §4: "re-execution of identical content because of a one-off connection fault may keep the original candidate identity and is recorded separately as a second execution. Execution authorization follows the existing arrangements"; "at most one re-execution" comes from the payload rules, i.e., item 4 of the author's review): the author's words "connect xb1" were written verbatim into the authorization file `rulings/AUTHOR_AUTH_p2low_xb1_reexecution_20260928.md` (sha `083207d4…`, containing the candidate sha and the first readout record sha `5dc148b2…`). The result: likewise closed during the handshake, zero readouts.
  - Diagnosis: the local ssh configuration uses connection multiplexing for xb1, and routine probes reused an old connection and therefore appeared stable; the payload explicitly disables multiplexing and performs a new handshake each time, and about 40% of new handshakes at the xb1 entry are closed (retest with the same parameters: 4 failures in 10; m2.1 and xb3 all passed with the same parameters).
  - Third (transport-revision candidate `eb7cddc6…`): payload `…_payload_20260928.py` (`194234b6…`) changes only the local transport. Before the execution marker is written, a dedicated multiplexed master connection is established; this is the only new handshake, and its failure does not consume the execution; both the probe and the formal readout go through this connection. The 7 remote programs are byte-identical to those of the original candidate, and the run list and definitions are the same. The author's words of 09-28: "Agreed; for this kind of basic handling you don't need to wait for my feedback, just proceed on your own" (`rulings/AUTHOR_INPUT_20260928a_…`, sha `db3af729…`). Result: 30/30 completed.
  - The files of the first two attempts are kept as they are in `paper2_derived/LOW_B34_20260927/` (`readout_xb1.jsonl`, `readout_xb1_2.jsonl`, two claims, stderr). The judging script pairs only the first and second executions under the same candidate, and an execution under a new candidate does not count as a second execution, so the two attempts under the original candidate were not input to the judgment. In the judgment file the xb1 input is recorded as execution = first, attempt = 1, with candidate sha `eb7cddc6…`; `superseded_first_executions` is empty. The identity "third execution" is not written into the judgment file and is disclosed only by this document and `paper2_derived/LOW_B34_20260928_mux_notes.md`. Neither of the first two attempts has any run readout.

## 2. Completeness, coverage and actual concentration

- **336/336 runs completed** (168 per model = 28 sequences × 6 runs), all with status `EXPLORATORY_MATCHED_GRID_READOUT_PASS_NOT_FORMAL_SCIENCE_AUTH`. Number of molecules per run: the nominal value, the actual count in the GRO and the actual count in the receipt are all 600. Time grid 0.5–599.5 ns, step 1 ns, 600 analysis frames plus 1 QC frame.
- **Final-frame QC:** minimum-image difference of the peptides between the 600 ns final XTC frame and md.gro, maximum 0.0013 nm, all ≤ 0.002 nm. The final frame is used only for checking and does not enter either window.
- **Site check:** for every run the ITP side-chain bead set equals the site table one by one. The TYR/TRP path passed in a real readout: M2 has TYR 3 and TRP 4 sites; M3 has TYR 4 and TRP 5 sites, of which TRP SC3 is a zero-mass virtual site (ITP masses 36/36/0/36/36). For example, YWK is (3, 4) in M2 and (4, 5) in M3. The site identities of the same sequence are consistent across all runs.
- **Valid frames for O:** 300/300 for every run and every window; 50/50 for every 50 ns block. Whole-window missing O did not occur, so G1's "insufficient support" status does not apply.
- **Fraction of peptides with a partner per frame (frame mean, first coverage level):**

  | Model | Primary window minimum | Late window minimum |
  |---|---|---|
  | Martini 2.1 | 0.966 (QYW s12) | 0.982 (QYW s11) |
  | adapted-M3 | 0.805 (YLY s8) | 0.813 (YLY s12) |

  In M3, all sequences with coverage below 0.90 are Tyr-type background sequences (YLY, YPY, YSY, KYY). The O of these sequences reflects the degree of sharing among the part of the peptides that **have partners**, and cannot be interpreted as all peptides in the box sharing partners.
- **Actual concentration** (per-frame box volume, N = 600, run mean):

  | Model | Primary window | Late window |
  |---|---|---|
  | Martini 2.1 | 137.8–140.9 mM | 137.8–140.9 mM |
  | adapted-M3 | 141.2–148.0 mM | 141.1–148.0 mM |

  The actual concentrations of the two models differ; the nominal value is 0.15 M for both. In cross-model comparisons this difference coexists with differences in topology, parameters and masses, and is not attributed.
- **Batch offset** (B4 three-run mean − B3 three-run mean; the largest absolute value among the 25 sequences without R/K flags. The offsets of KYF, RYF and KYW are listed only in their own rows in §7 and are not used as a yardstick):

  | Model | Window | O | d (nm) |
  |---|---|---|---|
  | Martini 2.1 | Primary | 0.0032 (KFW) | 0.0057 (WQW) |
  | Martini 2.1 | Late | 0.0054 (KYY) | 0.0089 (FKF) |
  | adapted-M3 | Primary | 0.0053 (WWD) | 0.0013 (DWW) |
  | adapted-M3 | Late | 0.0040 (WDF) | 0.0021 (WQW) |

## 3. G1: prespecified-direction test (KFF / FKF / FFK)

The prespecified directions follow §3 of the 09-10 declaration. A reference is "retained" in a batch if the three runs of that batch are strictly separated in the prespecified direction for both O and d; only when it is retained in both batches is it called "retained across batches"; full retention for a model requires both references to be retained across batches.

**Martini 2.1** (prespecified direction: FKF has lower O and longer d than the reference)

| Window | Reference | Batch | O: FKF range / reference range | O | d (nm): FKF range / reference range | d | Status of this batch |
|---|---|---|---|---|---|---|---|
| Primary | KFF | B3 | 0.2206–0.2275 / 0.2914–0.2962 | retained | 0.8854–0.8951 / 0.7130–0.7200 | retained | retained |
| Primary | KFF | B4 | 0.2163–0.2258 / 0.2927–0.2993 | retained | 0.8852–0.8951 / 0.7098–0.7201 | retained | retained |
| Primary | FFK | B3 | 0.2206–0.2275 / 0.3327–0.3343 | retained | 0.8854–0.8951 / 0.6497–0.6515 | retained | retained |
| Primary | FFK | B4 | 0.2163–0.2258 / 0.3346–0.3376 | retained | 0.8852–0.8951 / 0.6489–0.6519 | retained | retained |
| Late | KFF | B3 | 0.1838–0.1904 / 0.2489–0.2565 | retained | 0.9243–0.9336 / 0.7337–0.7472 | retained | retained |
| Late | KFF | B4 | 0.1836–0.1954 / 0.2501–0.2635 | retained | 0.9145–0.9289 / 0.7312–0.7426 | retained | retained |
| Late | FFK | B3 | 0.1838–0.1904 / 0.3157–0.3180 | retained | 0.9243–0.9336 / 0.6399–0.6433 | retained | retained |
| Late | FFK | B4 | 0.1836–0.1954 / 0.3159–0.3178 | retained | 0.9145–0.9289 / 0.6408–0.6433 | retained | retained |

Cross-batch and model status: primary window KFF retained across batches, FFK retained across batches → model fully retained (both references retained across batches); late window KFF retained across batches, FFK retained across batches → model fully retained (both references retained across batches)

**adapted-M3** (prespecified direction: FKF has higher O and shorter d than the reference)

| Window | Reference | Batch | O: FKF range / reference range | O | d (nm): FKF range / reference range | d | Status of this batch |
|---|---|---|---|---|---|---|---|
| Primary | KFF | B3 | 0.3636–0.3692 / 0.1242–0.1259 | retained | 0.6159–0.6166 / 1.0161–1.0169 | retained | retained |
| Primary | KFF | B4 | 0.3656–0.3685 / 0.1238–0.1256 | retained | 0.6161–0.6163 / 1.0151–1.0171 | retained | retained |
| Primary | FFK | B3 | 0.3636–0.3692 / 0.1337–0.1343 | retained | 0.6159–0.6166 / 0.9990–0.9999 | retained | retained |
| Primary | FFK | B4 | 0.3656–0.3685 / 0.1330–0.1341 | retained | 0.6161–0.6163 / 0.9988–1.0000 | retained | retained |
| Late | KFF | B3 | 0.3447–0.3480 / 0.1168–0.1182 | retained | 0.6158–0.6164 / 1.0204–1.0222 | retained | retained |
| Late | KFF | B4 | 0.3450–0.3481 / 0.1172–0.1180 | retained | 0.6161–0.6164 / 1.0207–1.0215 | retained | retained |
| Late | FFK | B3 | 0.3447–0.3480 / 0.1305–0.1313 | retained | 0.6158–0.6164 / 1.0008–1.0014 | retained | retained |
| Late | FFK | B4 | 0.3450–0.3481 / 0.1299–0.1318 | retained | 0.6161–0.6164 / 1.0005–1.0015 | retained | retained |

Cross-batch and model status: primary window KFF retained across batches, FFK retained across batches → model fully retained (both references retained across batches); late window KFF retained across batches, FFK retained across batches → model fully retained (both references retained across batches)

The late window is reported only and does not override the primary window. In both models there is a clear gap between the FKF three-run range and the reference three-run range.

## 4. G1 fixed-order differences (difference of three-run equal-weight means; pooled 6 vs 6 as accompanying)

| Model | Window | Difference | O: B3 / B4 / pooled | d (nm): B3 / B4 / pooled |
|---|---|---|---|---|
| Martini 2.1 | Primary | FKF−KFF | −0.0694 / −0.0737 / −0.0715 | +0.1723 / +0.1736 / +0.1730 |
| Martini 2.1 | Primary | FFK−KFF | +0.0402 / +0.0397 / +0.0400 | −0.0668 / −0.0658 / −0.0663 |
| Martini 2.1 | Primary | FFK−FKF | +0.1096 / +0.1134 / +0.1115 | −0.2391 / −0.2394 / −0.2393 |
| Martini 2.1 | Late | FKF−KFF | −0.0661 / −0.0659 / −0.0660 | +0.1897 / +0.1822 / +0.1859 |
| Martini 2.1 | Late | FFK−KFF | +0.0636 / +0.0601 / +0.0618 | −0.0984 / −0.0966 / −0.0975 |
| Martini 2.1 | Late | FFK−FKF | +0.1297 / +0.1260 / +0.1278 | −0.2881 / −0.2787 / −0.2834 |
| adapted-M3 | Primary | FKF−KFF | +0.2416 / +0.2419 / +0.2418 | −0.4002 / −0.4002 / −0.4002 |
| adapted-M3 | Primary | FFK−KFF | +0.0089 / +0.0090 / +0.0090 | −0.0169 / −0.0171 / −0.0170 |
| adapted-M3 | Primary | FFK−FKF | −0.2326 / −0.2330 / −0.2328 | +0.3833 / +0.3831 / +0.3832 |
| adapted-M3 | Late | FKF−KFF | +0.2284 / +0.2285 / +0.2284 | −0.4050 / −0.4049 / −0.4049 |
| adapted-M3 | Late | FFK−KFF | +0.0133 / +0.0133 / +0.0133 | −0.0201 / −0.0203 / −0.0202 |
| adapted-M3 | Late | FFK−FKF | −0.2151 / −0.2152 / −0.2151 | +0.3849 / +0.3846 / +0.3847 |

## 5. G1 from the high-concentration condition package to the low-concentration condition package (primary window, three-run means)

The high-concentration values of each arm are taken from existing Paper 2 records: B1 takes the three-run means (three decimals) given in the 09-10 and 09-27 documents; B2 of both models is computed from the run endpoints in the six-block tables of the 09-27 document (`paper2_M3-B2_test_results_2026-09-27.md`). The low-concentration values are taken from this judgment file. All values in the table are given to three decimals.

| Model | Arm (primary window) | Actual concentration mM | O: KFF / FKF / FFK | d (nm): KFF / FKF / FFK | FKF−KFF (O / d) | FKF−FFK (O / d) |
|---|---|---|---|---|---|---|
| Martini 2.1 | High-conc. B1 | about 276 | 0.281 / 0.206 / 0.322 | 0.715 / 0.903 / 0.647 | −0.075 / +0.188 | −0.116 / +0.256 |
| Martini 2.1 | High-conc. B2 | 299.2–302.8 | 0.280 / 0.206 / 0.320 | 0.715 / 0.900 / 0.646 | −0.074 / +0.186 | −0.115 / +0.254 |
| Martini 2.1 | Low-conc. B3 | 139.4–140.3 | 0.293 / 0.224 / 0.333 | 0.718 / 0.890 / 0.651 | −0.069 / +0.172 | −0.110 / +0.239 |
| Martini 2.1 | Low-conc. B4 | 139.5–140.2 | 0.296 / 0.223 / 0.336 | 0.716 / 0.890 / 0.650 | −0.074 / +0.174 | −0.113 / +0.239 |
| adapted-M3 | High-conc. B1 | 318.6–324.2 | 0.123 / 0.353 / 0.132 | 1.018 / 0.616 / 0.999 | +0.230 / −0.402 | +0.221 / −0.383 |
| adapted-M3 | High-conc. B2 | 318.2–324.5 | 0.122 / 0.352 / 0.132 | 1.018 / 0.616 / 0.999 | +0.230 / −0.402 | +0.220 / −0.384 |
| adapted-M3 | Low-conc. B3 | 144.0–145.5 | 0.125 / 0.367 / 0.134 | 1.016 / 0.616 / 1.000 | +0.242 / −0.400 | +0.233 / −0.383 |
| adapted-M3 | Low-conc. B4 | 144.1–145.6 | 0.125 / 0.367 / 0.134 | 1.016 / 0.616 / 0.999 | +0.242 / −0.400 | +0.233 / −0.383 |

- In both models the prespecified direction is retained in both low-concentration batches (§3). The magnitudes of the differences FKF−KFF and FKF−FFK are close to those of the high-concentration arms.
- In Martini 2.1, the O of all three sequences at low concentration is slightly higher than in the two high-concentration arms (+0.011 to +0.018), and the d of FKF is slightly shorter (about −0.01 nm).
- In adapted-M3, the low-concentration O of FKF is about 0.014 higher than at high concentration; the changes in the O of KFF and FFK and in the d of the three sequences are all within 0.003.
- These are comparisons between condition packages: high vs low concentration changes concentration and N together, and the high-concentration M2 B1/B2 themselves also carry preparation and concentration differences. The differences are therefore not attributed to concentration.

## 6. G2–G6: fixed-order differences (no prespecified direction)

Cross-batch classification follows note §5: both batches separated in the same direction, only one batch separated, both batches separated in opposite directions, neither batch separated. Pooled 6 vs 6 is accompanying only and does not enter the cross-batch classification.

**Martini 2.1** (difference = later-written − earlier-written; parentheses give whether the 3-vs-3 ranges of that batch are separated; "member batch offset" = the larger of the two members' |B4−B3|)

| Window | Group | Difference | Quantity | B3 | B4 | Cross-batch class | Pooled 6 vs 6 (accompanying) | Member batch offset |
|---|---|---|---|---|---|---|---|---:|
| Primary | G2 | WWD−DWW | O | −0.0118 (separated) | −0.0154 (separated) | both batches separated in the same direction | −0.0136 (separated) | 0.0019 |
| Primary | G2 | WWD−DWW | d | −0.0328 (separated) | −0.0286 (separated) | both batches separated in the same direction | −0.0307 (separated) | 0.0039 |
| Primary | G3 | IYF−FYI | O | −0.0186 (separated) | −0.0170 (separated) | both batches separated in the same direction | −0.0178 (separated) | 0.0010 |
| Primary | G3 | IYF−FYI | d | +0.0587 (separated) | +0.0569 (separated) | both batches separated in the same direction | +0.0578 (separated) | 0.0018 |
| Primary | G4 | WKW−KWW | O | −0.0270 (separated) | −0.0249 (separated) | both batches separated in the same direction | −0.0259 (separated) | 0.0024 |
| Primary | G4 | WKW−KWW | d | +0.1013 (separated) | +0.0970 (separated) | both batches separated in the same direction | +0.0991 (separated) | 0.0041 |
| Primary | G5 | YWK−KWY | O | +0.0409 (separated) | +0.0384 (separated) | both batches separated in the same direction | +0.0396 (separated) | 0.0017 |
| Primary | G5 | YWK−KWY | d | −0.0777 (separated) | −0.0763 (separated) | both batches separated in the same direction | −0.0770 (separated) | 0.0012 |
| Primary | G6 | WFD−WDF | O | +0.0079 (separated) | +0.0091 (separated) | both batches separated in the same direction | +0.0085 (separated) | 0.0007 |
| Primary | G6 | WFD−WDF | d | −0.0278 (separated) | −0.0236 (separated) | both batches separated in the same direction | −0.0257 (separated) | 0.0037 |
| Late | G2 | WWD−DWW | O | −0.0024 (overlap) | −0.0043 (overlap) | neither batch separated | −0.0033 (overlap) | 0.0023 |
| Late | G2 | WWD−DWW | d | −0.0444 (separated) | −0.0372 (separated) | both batches separated in the same direction | −0.0408 (separated) | 0.0038 |
| Late | G3 | IYF−FYI | O | −0.0218 (separated) | −0.0190 (separated) | both batches separated in the same direction | −0.0204 (separated) | 0.0025 |
| Late | G3 | IYF−FYI | d | +0.0588 (separated) | +0.0576 (separated) | both batches separated in the same direction | +0.0582 (separated) | 0.0010 |
| Late | G4 | WKW−KWW | O | −0.0174 (separated) | −0.0180 (separated) | both batches separated in the same direction | −0.0177 (separated) | 0.0019 |
| Late | G4 | WKW−KWW | d | +0.0993 (separated) | +0.0996 (separated) | both batches separated in the same direction | +0.0995 (separated) | 0.0051 |
| Late | G5 | YWK−KWY | O | +0.0451 (separated) | +0.0472 (separated) | both batches separated in the same direction | +0.0462 (separated) | 0.0029 |
| Late | G5 | YWK−KWY | d | −0.0811 (separated) | −0.0805 (separated) | both batches separated in the same direction | −0.0808 (separated) | 0.0012 |
| Late | G6 | WFD−WDF | O | +0.0013 (overlap) | +0.0001 (overlap) | neither batch separated | +0.0007 (overlap) | 0.0007 |
| Late | G6 | WFD−WDF | d | −0.0112 (separated) | −0.0124 (separated) | both batches separated in the same direction | −0.0118 (separated) | 0.0019 |

**adapted-M3** (difference = later-written − earlier-written; parentheses give whether the 3-vs-3 ranges of that batch are separated; "member batch offset" = the larger of the two members' |B4−B3|)

| Window | Group | Difference | Quantity | B3 | B4 | Cross-batch class | Pooled 6 vs 6 (accompanying) | Member batch offset |
|---|---|---|---|---|---|---|---|---:|
| Primary | G2 | WWD−DWW | O | +0.0069 (separated) | +0.0137 (separated) | both batches separated in the same direction | +0.0103 (separated) | 0.0053 |
| Primary | G2 | WWD−DWW | d | +0.0806 (separated) | +0.0804 (separated) | both batches separated in the same direction | +0.0805 (separated) | 0.0013 |
| Primary | G3 | IYF−FYI | O | +0.0058 (separated) | +0.0042 (separated) | both batches separated in the same direction | +0.0050 (separated) | 0.0010 |
| Primary | G3 | IYF−FYI | d | +0.0136 (separated) | +0.0141 (separated) | both batches separated in the same direction | +0.0138 (separated) | 0.0003 |
| Primary | G4 | WKW−KWW | O | +0.2531 (separated) | +0.2500 (separated) | both batches separated in the same direction | +0.2516 (separated) | 0.0033 |
| Primary | G4 | WKW−KWW | d | −0.5444 (separated) | −0.5441 (separated) | both batches separated in the same direction | −0.5442 (separated) | 0.0007 |
| Primary | G5 | YWK−KWY | O | −0.0011 (overlap) | −0.0025 (separated) | only one batch separated | −0.0018 (overlap) | 0.0015 |
| Primary | G5 | YWK−KWY | d | −0.0100 (separated) | −0.0096 (separated) | both batches separated in the same direction | −0.0098 (separated) | 0.0004 |
| Primary | G6 | WFD−WDF | O | −0.2170 (separated) | −0.2165 (separated) | both batches separated in the same direction | −0.2168 (separated) | 0.0006 |
| Primary | G6 | WFD−WDF | d | +0.5246 (separated) | +0.5253 (separated) | both batches separated in the same direction | +0.5249 (separated) | 0.0008 |
| Late | G2 | WWD−DWW | O | +0.0184 (separated) | +0.0213 (separated) | both batches separated in the same direction | +0.0199 (separated) | 0.0018 |
| Late | G2 | WWD−DWW | d | +0.0864 (separated) | +0.0863 (separated) | both batches separated in the same direction | +0.0864 (separated) | 0.0010 |
| Late | G3 | IYF−FYI | O | +0.0042 (separated) | +0.0042 (separated) | both batches separated in the same direction | +0.0042 (separated) | 0.0004 |
| Late | G3 | IYF−FYI | d | +0.0144 (separated) | +0.0152 (separated) | both batches separated in the same direction | +0.0148 (separated) | 0.0006 |
| Late | G4 | WKW−KWW | O | +0.2408 (separated) | +0.2371 (separated) | both batches separated in the same direction | +0.2389 (separated) | 0.0029 |
| Late | G4 | WKW−KWW | d | −0.5575 (separated) | −0.5591 (separated) | both batches separated in the same direction | −0.5583 (separated) | 0.0014 |
| Late | G5 | YWK−KWY | O | +0.0037 (separated) | +0.0029 (separated) | both batches separated in the same direction | +0.0033 (separated) | 0.0006 |
| Late | G5 | YWK−KWY | d | −0.0115 (separated) | −0.0111 (separated) | both batches separated in the same direction | −0.0113 (separated) | 0.0004 |
| Late | G6 | WFD−WDF | O | −0.1842 (separated) | −0.1827 (separated) | both batches separated in the same direction | −0.1835 (separated) | 0.0040 |
| Late | G6 | WFD−WDF | d | +0.5352 (separated) | +0.5360 (separated) | both batches separated in the same direction | +0.5356 (separated) | 0.0009 |

Notes for reading these two tables:

- All directions are exploratory findings. Paper 2 had never before read the O/d of these sequences, but Paper 1's low-concentration morphology readouts had already been seen (note §6), so no direction predictions are written here, and this is not called verification.
- **Items with very small differences.** The following items are separated in range, but the differences are only a few thousandths, of the same order as the O batch offsets listed in §2 (maximum about 0.005):
  - M3 primary-window G2 O: B3 is +0.0069, while the member WWD's own batch offset is 0.0053.
  - M3 G3 O: between +0.004 and +0.006 in both windows.
  - M2 primary-window G6 O: +0.0079 / +0.0091.

  Range separation does not include effect size; for these items only the values are reported.
- **Changes between windows:**
  - The difference for M3 G5 O is −0.0018 in the primary window (only B4 separated) and +0.0033 in the late window (both batches separated in the same direction); the sign flips between the two windows. The primary window carries the primary judgment, and the late window does not override the primary window. The magnitude of the difference for this quantity is close to the batch offset, and it is not interpreted.
  - M2 G2 O and G6 O are separated in the same direction in both batches in the primary window, and neither batch is separated in the late window; the d of the same sequence pairs is still separated in the same direction in both batches in the late window.
- **Comparison of the two models (only directions and statuses, not absolute values):**
  - Primary-window O differences: in all five groups the signs of the two models are opposite. Of these, M3 G5 O is separated in only one batch.
  - Primary-window d differences: G2, G4, G6 have opposite signs in the two models; G3, G5 have the same sign in the two models.
  - This is consistent with the opposite directions of the two models in G1, but G2–G6 are exploratory findings, and "the two models are opposite overall" is not written on this basis.

## 7. Per-sequence means (28 sequences × two models)

Equal-weight mean of the three runs of each batch. Coverage = frame mean of the fraction of peptides with a partner in each frame; valid O frames = number of frames in the window with a nonempty partner union; concentration is the run mean of per-frame actual values. Per-run and per-block values are in the full table.

**Martini 2.1 · primary window 0.5–299.5 ns** (equal-weight mean of three runs per batch; coverage = frame mean of the fraction of peptides with a partner per frame; concentration is the run mean of per-frame actual values)

| Sequence | Role | O B3 | O B4 | d B3 (nm) | d B4 (nm) | Batch offset O / d | Coverage (lowest run) | Valid O frames (lowest run) | Actual concentration mM (range) |
|---|---|---:|---:|---:|---:|---|---:|---:|---|
| KFF | within-group | 0.2931 | 0.2963 | 0.7175 | 0.7160 | +0.0032 / −0.0015 | 0.996 | 300 | 139.9–140.1 |
| FKF | within-group | 0.2237 | 0.2226 | 0.8898 | 0.8897 | −0.0011 / −0.0002 | 0.995 | 300 | 139.4–139.7 |
| FFK | within-group | 0.3333 | 0.3360 | 0.6507 | 0.6502 | +0.0026 / −0.0005 | 0.995 | 300 | 140.1–140.3 |
| DWW | within-group | 0.3232 | 0.3252 | 0.7695 | 0.7692 | +0.0019 / −0.0004 | 0.979 | 300 | 140.2–140.7 |
| WWD | within-group | 0.3115 | 0.3098 | 0.7367 | 0.7406 | −0.0016 / +0.0039 | 0.991 | 300 | 139.9–140.3 |
| FYI | within-group | 0.2112 | 0.2102 | 0.7977 | 0.7977 | −0.0010 / +0.0000 | 0.995 | 300 | 139.6–139.8 |
| IYF | within-group | 0.1926 | 0.1931 | 0.8564 | 0.8546 | +0.0005 / −0.0018 | 0.994 | 300 | 138.9–139.1 |
| KWW | within-group | 0.2206 | 0.2208 | 0.9121 | 0.9123 | +0.0003 / +0.0002 | 0.996 | 300 | 140.7–140.9 |
| WKW | within-group | 0.1936 | 0.1960 | 1.0134 | 1.0093 | +0.0024 / −0.0041 | 0.994 | 300 | 140.1–140.3 |
| KWY | within-group | 0.1928 | 0.1937 | 0.9084 | 0.9081 | +0.0009 / −0.0002 | 0.993 | 300 | 140.3–140.5 |
| KYW | restricted record (R/K) | 0.1950 | 0.1997 | 0.9037 | 0.9020 | +0.0047 / −0.0017 | 0.992 | 300 | 140.1–140.4 |
| YWK | within-group | 0.2337 | 0.2321 | 0.8307 | 0.8318 | −0.0017 / +0.0012 | 0.989 | 300 | 140.3–140.6 |
| WDF | within-group | 0.3391 | 0.3387 | 0.6835 | 0.6799 | −0.0005 / −0.0037 | 0.986 | 300 | 139.2–139.4 |
| WFD | within-group | 0.3470 | 0.3478 | 0.6557 | 0.6562 | +0.0007 / +0.0005 | 0.993 | 300 | 140.0–140.1 |
| FFE | background | 0.3563 | 0.3564 | 0.6233 | 0.6240 | +0.0001 / +0.0006 | 0.994 | 300 | 139.6–139.7 |
| FQF | background | 0.3135 | 0.3133 | 0.7148 | 0.7165 | −0.0002 / +0.0017 | 0.991 | 300 | 138.5–138.8 |
| KFW | background | 0.2706 | 0.2674 | 0.7931 | 0.7961 | −0.0032 / +0.0030 | 0.996 | 300 | 140.2–140.6 |
| KYF | background (R/K) | 0.2100 | 0.2104 | 0.8400 | 0.8402 | +0.0004 / +0.0002 | 0.991 | 300 | 139.8–140.2 |
| KYY | background | 0.1798 | 0.1811 | 0.8835 | 0.8820 | +0.0013 / −0.0015 | 0.984 | 300 | 139.9–140.1 |
| QYW | background | 0.2752 | 0.2751 | 0.8045 | 0.8065 | −0.0001 / +0.0020 | 0.966 | 300 | 139.7–139.9 |
| RYF | background (R/K) | 0.2271 | 0.2269 | 0.8238 | 0.8248 | −0.0002 / +0.0010 | 0.991 | 300 | 139.9–140.1 |
| WFE | background | 0.3524 | 0.3517 | 0.6523 | 0.6522 | −0.0007 / −0.0001 | 0.991 | 300 | 139.9–140.3 |
| WQF | background | 0.2958 | 0.2987 | 0.7708 | 0.7728 | +0.0029 / +0.0020 | 0.990 | 300 | 138.9–139.3 |
| WQW | background | 0.2643 | 0.2628 | 0.8811 | 0.8867 | −0.0015 / +0.0057 | 0.986 | 300 | 139.3–139.5 |
| WTW | background | 0.1969 | 0.2000 | 0.9709 | 0.9676 | +0.0031 / −0.0033 | 0.994 | 300 | 138.6–138.8 |
| YLY | background | 0.1366 | 0.1375 | 1.0294 | 1.0287 | +0.0009 / −0.0007 | 0.984 | 300 | 138.4–138.6 |
| YPY | background | 0.1417 | 0.1408 | 1.0100 | 1.0094 | −0.0010 / −0.0006 | 0.986 | 300 | 137.8–138.0 |
| YSY | background | 0.1631 | 0.1622 | 0.9406 | 0.9405 | −0.0009 / −0.0001 | 0.983 | 300 | 137.9–138.0 |

**adapted-M3 · primary window 0.5–299.5 ns** (equal-weight mean of three runs per batch; coverage = frame mean of the fraction of peptides with a partner per frame; concentration is the run mean of per-frame actual values)

| Sequence | Role | O B3 | O B4 | d B3 (nm) | d B4 (nm) | Batch offset O / d | Coverage (lowest run) | Valid O frames (lowest run) | Actual concentration mM (range) |
|---|---|---:|---:|---:|---:|---|---:|---:|---|
| KFF | within-group | 0.1251 | 0.1247 | 1.0164 | 1.0164 | −0.0004 / +0.0000 | 0.965 | 300 | 144.0–144.4 |
| FKF | within-group | 0.3667 | 0.3667 | 0.6162 | 0.6162 | −0.0001 / −0.0000 | 0.992 | 300 | 145.3–145.6 |
| FFK | within-group | 0.1341 | 0.1337 | 0.9995 | 0.9993 | −0.0004 / −0.0002 | 0.928 | 300 | 145.0–145.5 |
| DWW | within-group | 0.1534 | 0.1519 | 1.0923 | 1.0936 | −0.0015 / +0.0013 | 0.990 | 300 | 146.2–146.5 |
| WWD | within-group | 0.1602 | 0.1655 | 1.1729 | 1.1740 | +0.0053 / +0.0011 | 0.996 | 300 | 147.5–147.8 |
| FYI | within-group | 0.1008 | 0.1014 | 1.0366 | 1.0363 | +0.0006 / −0.0003 | 0.944 | 300 | 143.0–143.2 |
| IYF | within-group | 0.1066 | 0.1056 | 1.0502 | 1.0504 | −0.0010 / +0.0003 | 0.948 | 300 | 142.0–142.3 |
| KWW | within-group | 0.1414 | 0.1447 | 1.1496 | 1.1489 | +0.0033 / −0.0007 | 0.997 | 300 | 146.7–147.1 |
| WKW | within-group | 0.3945 | 0.3947 | 0.6052 | 0.6048 | +0.0002 / −0.0004 | 0.997 | 300 | 147.6–148.0 |
| KWY | within-group | 0.1140 | 0.1156 | 1.1202 | 1.1198 | +0.0015 / −0.0004 | 0.987 | 300 | 146.5–146.8 |
| KYW | restricted record (R/K) | 0.1103 | 0.1096 | 1.1168 | 1.1174 | −0.0006 / +0.0006 | 0.975 | 300 | 146.0–146.4 |
| YWK | within-group | 0.1129 | 0.1131 | 1.1101 | 1.1102 | +0.0002 / +0.0000 | 0.975 | 300 | 147.3–148.0 |
| WDF | within-group | 0.3879 | 0.3873 | 0.5938 | 0.5940 | −0.0006 / +0.0002 | 0.993 | 300 | 144.8–145.0 |
| WFD | within-group | 0.1709 | 0.1707 | 1.1184 | 1.1193 | −0.0001 / +0.0008 | 0.990 | 300 | 145.8–146.0 |
| FFE | background | 0.1510 | 0.1527 | 1.0390 | 1.0387 | +0.0017 / −0.0003 | 0.941 | 300 | 143.6–143.9 |
| FQF | background | 0.3569 | 0.3548 | 0.6172 | 0.6172 | −0.0021 / +0.0001 | 0.993 | 300 | 141.2–141.4 |
| KFW | background | 0.1365 | 0.1356 | 1.0813 | 1.0815 | −0.0009 / +0.0002 | 0.990 | 300 | 145.0–145.3 |
| KYF | background (R/K) | 0.1113 | 0.1104 | 1.0456 | 1.0456 | −0.0009 / +0.0001 | 0.902 | 300 | 145.1–145.3 |
| KYY | background | 0.1256 | 0.1249 | 1.0718 | 1.0715 | −0.0007 / −0.0003 | 0.823 | 300 | 146.1–146.2 |
| QYW | background | 0.1102 | 0.1099 | 1.1143 | 1.1143 | −0.0003 / +0.0000 | 0.959 | 300 | 142.9–143.2 |
| RYF | background (R/K) | 0.1043 | 0.1045 | 1.0475 | 1.0477 | +0.0002 / +0.0002 | 0.926 | 300 | 145.1–145.3 |
| WFE | background | 0.1630 | 0.1635 | 1.1143 | 1.1133 | +0.0004 / −0.0010 | 0.986 | 300 | 145.2–145.5 |
| WQF | background | 0.3659 | 0.3670 | 0.6090 | 0.6092 | +0.0012 / +0.0003 | 0.995 | 300 | 142.2–142.5 |
| WQW | background | 0.3856 | 0.3882 | 0.6092 | 0.6080 | +0.0026 / −0.0012 | 0.997 | 300 | 143.7–143.9 |
| WTW | background | 0.3814 | 0.3792 | 0.5936 | 0.5938 | −0.0022 / +0.0002 | 0.998 | 300 | 143.8–144.0 |
| YLY | background | 0.3651 | 0.3629 | 0.6384 | 0.6389 | −0.0022 / +0.0005 | 0.805 | 300 | 142.8–143.1 |
| YPY | background | 0.3012 | 0.2990 | 0.7037 | 0.7041 | −0.0022 / +0.0004 | 0.861 | 300 | 142.7–142.8 |
| YSY | background | 0.3544 | 0.3558 | 0.6556 | 0.6559 | +0.0014 / +0.0003 | 0.824 | 300 | 142.6–143.0 |

**Late window 300.5–599.5 ns** (reported only; does not override or merge with the primary window; valid O frames all 300/300; M2 coverage minimum 0.982)

| Sequence | M2 O B3 / B4 | M2 d B3 / B4 (nm) | M3 O B3 / B4 | M3 d B3 / B4 (nm) | M3 coverage (lowest run) |
|---|---|---|---|---|---:|
| KFF | 0.2531 / 0.2568 | 0.7399 / 0.7385 | 0.1176 / 0.1177 | 1.0211 / 1.0211 | 0.973 |
| FKF | 0.1870 / 0.1909 | 0.9296 / 0.9207 | 0.3460 / 0.3462 | 0.6161 / 0.6163 | 0.996 |
| FFK | 0.3167 / 0.3169 | 0.6415 / 0.6420 | 0.1309 / 0.1310 | 1.0010 / 1.0009 | 0.936 |
| DWW | 0.2976 / 0.2998 | 0.7601 / 0.7568 | 0.1441 / 0.1429 | 1.0971 / 1.0981 | 0.995 |
| WWD | 0.2952 / 0.2956 | 0.7157 / 0.7195 | 0.1625 / 0.1642 | 1.1835 / 1.1844 | 0.999 |
| FYI | 0.1925 / 0.1921 | 0.8068 / 0.8070 | 0.0969 / 0.0965 | 1.0379 / 1.0377 | 0.961 |
| IYF | 0.1707 / 0.1731 | 0.8656 / 0.8646 | 0.1011 / 0.1007 | 1.0523 / 1.0529 | 0.969 |
| KWW | 0.1862 / 0.1882 | 0.9328 / 0.9277 | 0.1299 / 0.1327 | 1.1603 / 1.1618 | 0.999 |
| WKW | 0.1688 / 0.1702 | 1.0321 / 1.0273 | 0.3707 / 0.3698 | 0.6028 / 0.6026 | 1.000 |
| KWY | 0.1690 / 0.1661 | 0.9178 / 0.9185 | 0.1081 / 0.1083 | 1.1222 / 1.1221 | 0.989 |
| KYW (R/K) | 0.1741 / 0.1740 | 0.9079 / 0.9071 | 0.1008 / 0.1005 | 1.1203 / 1.1207 | 0.981 |
| YWK | 0.2141 / 0.2133 | 0.8367 / 0.8379 | 0.1118 / 0.1112 | 1.1106 / 1.1110 | 0.981 |
| WDF | 0.3285 / 0.3290 | 0.6490 / 0.6482 | 0.3610 / 0.3570 | 0.5949 / 0.5951 | 0.999 |
| WFD | 0.3298 / 0.3290 | 0.6377 / 0.6358 | 0.1768 / 0.1742 | 1.1302 / 1.1311 | 0.996 |
| FFE | 0.3356 / 0.3366 | 0.6132 / 0.6134 | 0.1655 / 0.1663 | 1.0582 / 1.0591 | 0.952 |
| FQF | 0.3006 / 0.2976 | 0.6916 / 0.6976 | 0.3363 / 0.3350 | 0.6155 / 0.6156 | 0.996 |
| KFW | 0.2275 / 0.2269 | 0.8226 / 0.8219 | 0.1245 / 0.1231 | 1.0923 / 1.0928 | 0.995 |
| KYF (R/K) | 0.1854 / 0.1839 | 0.8487 / 0.8511 | 0.1045 / 0.1045 | 1.0463 / 1.0462 | 0.904 |
| KYY | 0.1566 / 0.1620 | 0.8884 / 0.8844 | 0.1231 / 0.1207 | 1.0716 / 1.0714 | 0.831 |
| QYW | 0.2471 / 0.2446 | 0.8104 / 0.8169 | 0.1019 / 0.1009 | 1.1193 / 1.1193 | 0.973 |
| RYF (R/K) | 0.2028 / 0.1996 | 0.8318 / 0.8343 | 0.0966 / 0.0967 | 1.0483 / 1.0486 | 0.939 |
| WFE | 0.3323 / 0.3338 | 0.6350 / 0.6357 | 0.1698 / 0.1718 | 1.1323 / 1.1318 | 0.993 |
| WQF | 0.2913 / 0.2912 | 0.7231 / 0.7264 | 0.3410 / 0.3386 | 0.6094 / 0.6093 | 1.000 |
| WQW | 0.2387 / 0.2351 | 0.8915 / 0.8941 | 0.3560 / 0.3571 | 0.6057 / 0.6078 | 1.000 |
| WTW | 0.1770 / 0.1775 | 0.9858 / 0.9841 | 0.3534 / 0.3528 | 0.5916 / 0.5923 | 1.000 |
| YLY | 0.1245 / 0.1232 | 1.0351 / 1.0367 | 0.3506 / 0.3499 | 0.6397 / 0.6399 | 0.813 |
| YPY | 0.1274 / 0.1264 | 1.0162 / 1.0166 | 0.2822 / 0.2823 | 0.7092 / 0.7092 | 0.895 |
| YSY | 0.1522 / 0.1528 | 0.9420 / 0.9406 | 0.3362 / 0.3383 | 0.6568 / 0.6567 | 0.852 |

**Restricted record KYW (R/K ban):** values listed only; not a focus or a reference; does not enter any within-group comparison. KYF and RYF serve only as background, not as display anchors.

## 8. Post hoc exploratory finding: separation of the "1,3" and "adjacent" classes in adapted-M3 (not part of the prespecified judgments)

This section was compiled after the results were seen; the preread note did not fix it in advance. It does not change any status in §3–§6, and is recorded only as a candidate relation that would need to be tested later with unseen data.

- **Classification (by aromatic-residue positions only; R/K-flagged sequences do not enter the classification):**
  - 1,3 positions, two aromatic residues separated by one residue, 10 sequences: FKF, FQF, WDF, WKW, WQF, WQW, WTW, YLY, YPY, YSY.
  - Adjacent, 15 sequences: DWW, FFE, FFK, FYI, IYF, KFF, KFW, KWW, KWY, KYY, QYW, WFD, WFE, WWD, YWK.
  - The R/K-flagged KYF, RYF (background) and KYW (restricted record) also have adjacent aromatic residues; their values are listed only, and they are not counted in either class above.
- **adapted-M3, per-run extremes (four decimals):**

  | Window | 1,3 positions (60 runs) | Adjacent (90 runs) | KYF, RYF, KYW (18 runs, values only) |
  |---|---|---|---|
  | Primary | O minimum 0.2982, d maximum 0.7044 nm | O maximum 0.1750, d minimum 0.9988 nm | O 0.1035–0.1128, d 1.0455–1.1180 nm |
  | Late | O minimum 0.2817, d maximum 0.7099 nm | O maximum 0.1853, d minimum 1.0005 nm | O 0.0963–0.1058, d 1.0459–1.1213 nm |

  The 1,3 and adjacent classes do not overlap in a single run, in either O or d. Ranges of the primary-window sequence means: 1,3 positions O 0.3001–0.3946, d 0.5937–0.7039 nm; adjacent O 0.1011–0.1708, d 0.9994–1.1734 nm.
- **Martini 2.1: the two classes overlap.** Primary-window sequence means: 1,3 positions O 0.1370–0.3389, d 0.6817–1.0291 nm; adjacent O 0.1804–0.3563, d 0.6236–0.9122 nm. They likewise overlap run by run.
- **Relation to the prespecified comparisons (descriptive only):** in M3, the three groups with large differences (G1 FKF vs KFF/FFK, G4 WKW−KWW, G6 WFD−WDF) happen all to be "1,3 versus adjacent" comparisons; the three groups with small differences (G2, G3, G5) are all "adjacent versus adjacent". This is a post hoc observation; G1 is not reinterpreted on this basis, and it does not explain where the direction comes from.
- **Reading limits:**
  - d is the in-model distance between the equal-weight centres of the side-chain sites of the two aromatic residues of the same peptide, and is not interpreted as a real ring distance. Only values are reported here, and no mechanistic interpretation is given of the relation between O and d.
  - O and d come from the same set of frames of the same run and are not independent samples; their separation cannot be taken as two independent pieces of evidence.
  - The M3 scFix reference-phase competition explanation registered on 09-07 is still not excluded (the A/Z diagnostic has not been run).
  - There is no claim here of any sequence-position "rule" or mechanism. The complete 10-vs-15 separation is a post hoc grouping; the grouping itself was chosen after the data were seen, and the combinatorial probabilities of §10 cannot be applied.
  - Testable form: Paper 2 has never read the O/d of the 25 sequences other than G1 in high-concentration M3 B1/B2. To test it, a relation such as "the O and d of the 10 sequences at positions 1,3 and the 15 adjacent sequences are separated in range run by run" must be written down first, and only then are the high-concentration target quantities read (note §6). High vs low concentration changes concentration and N together, so the result can only be called retention between condition packages.

## 9. Not applicable (10 sequences; O/d recorded as "not applicable", not read, not filled with 0)

| Category | Sequences |
|---|---|
| Zero aromatic | GGG, KTS, SKS |
| Single aromatic | AMF, KWS, KWT, LLW, QYQ, WLL, YQQ |

## 10. Methods note (not part of any judgment; not p values; not measured misclassification rates)

Under the null hypothesis with independent, identically distributed, continuous values without ties and exchangeable labels, the ordering probabilities of complete separation are:

| Event | Probability |
|---|---|
| Single batch 3 vs 3, complete separation in a fixed direction | 1/20 |
| Two independent batches, both separated in the same prespecified direction | 1/400 |
| No prespecified direction, both batches required to be separated in the same direction | 1/200 |
| Each of the two batches separated in either direction, opposite directions allowed | 1/100 |
| Pooled 6 vs 6, complete separation in a fixed direction | 1/924 |
| Pooled 6 vs 6, complete separation in either direction | 1/462 |

The pooled numbers require all 12 runs to be exchangeable, and batch-level shifts break this. The full set of judgments over multiple groups, quantities and references has no known error rate. O and d come from the same set of frames of the same run, so their respective probabilities cannot be multiplied. This study does no significance testing.

## 11. Reading boundaries

- **Can say:** under each model's own fixed protocol, the arrangement response of FKF relative to KFF and FFK is retained in both low-concentration batches in the direction proposed by high-concentration B1; the two models have opposite directions. In the primary window, the within-group differences of G2–G6 are mostly separated in the same direction in both batches, and the directions are exploratory findings.
- **Cannot say:**
  - The "may not write" list of §5 of the 09-10 declaration: binding strength, π stacking, lifetime, free energy, droplets, gels, size-independent spanning, pure force-field causation.
  - Retention from high to low concentration cannot be attributed to concentration alone: the two change concentration and N together, and the high-concentration M2 B1/B2 themselves also carry preparation and concentration differences (about 276 vs 299 mM).
  - Differences between the two models (directions, absolute values, the 1,3 pattern) are not attributed: the two models differ simultaneously in effective topology, parameters, masses, actual concentration and preparation. Differences in absolute values are not interpreted as changes in real distance or interaction strength.
  - Range separation is not an effect size, nor a proof of mechanism. Several G2–G6 differences are of the same order as the members' batch offsets; only the values are reported, without interpretation.
  - Neither the G2–G6 directions nor the §8 pattern can be both discovered and declared verified with the same data.
  - The adapted-M3 scFix reference-phase competition explanation is still not excluded.
  - No extrapolation to other compositions or conditions; a range-separation result does not automatically trigger tetrapeptide production (tetrapeptide plan §6.2: necessary, not sufficient).
  - For sequences with low coverage (YLY, KYY, YSY, YPY in M3), O represents only the part of the peptides that have partners.

## 12. Possible next steps for discussion (not executed by this document; pending discussion with the author)

1. **A second test with the unread high-concentration O/d.** First write down the relation to be tested on the basis of these results, then read the high-concentration target quantities. Candidate relations: the low-concentration directions of G2–G6; the M3 "1,3 versus adjacent" separation of §8. The usable data are the 25 sequences other than G1 in M3 B1/B2 and M2 B2/B2′.
2. **A/Z or scFix reference-phase diagnostic.** The M3 scFix reference-phase competition explanation is still not excluded, and the diagnostic has not yet been run.
3. The remaining options listed in 09-10 §5 (KWW/WKW or WDF/WFD transfer controls, condition cells), to be discussed item by item according to the original plan.

## Files

| File | sha256 |
|---|---|
| `paper2_derived/LOW_B34_judge_20260928.json` | `5f978acfdf7531a3e64325c8646b9763fb9f6bf57889e997d853b606715c3058` |
| `paper2_derived/LOW_B34_full_table_20260928.tsv` | `3c129e97d8e5bcaaaf255adcb5aa926006ce9f86d5ec086c69cd826ec5d51848` |
| `paper2_derived/LOW_B34_20260927/candidate.json` | `d595d9101807198a6add63fa58da68e20e5c49df5246c8e2d2b4bc9702eece76` |
| `paper2_derived/LOW_B34_20260928_mux/candidate.json` | `eb7cddc6a9bc5d36d9fd904c019437c21224a529068115dca0b6d0e4edf7b2d0` |
| Readouts (7 files) | See the §1 table; full sha in the judgment file `models.*.inputs` |

## Revision record

- 2026-09-28: revised after two independent checks (one for values, one for rules and wording); numerical results unchanged.
  - Three corrections according to the rules:
    - Removed the cross-model magnitude comparison.
    - §8 now centres on the 10 vs 15 sequences without R/K.
    - The §2 batch-offset yardstick was changed to the 25 sequences without R/K; the M2 primary-window O maximum therefore changed from 0.0047 (KYW) to 0.0032 (KFW).
  - Corrected the erroneous statement that "O and d come from the same contact records": d is computed separately from coordinates and does not come from contacts.
  - Removed the §8 interpretation of d as a physical ring distance, and the wording "more general pattern".
  - The xb1 disclosure was changed to describe faithfully how the judgment file records it.
  - The §8 extremes were changed to four decimals, to avoid errors in rounding direction.
  - Corrected the source of the §5 values and the range of increments (+0.011 to +0.018).
  - Note §4 is now quoted in its original text; added a note on the execution order of xb2.
  - The pre-revision version is stored in the local draft area.

