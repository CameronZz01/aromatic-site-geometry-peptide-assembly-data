# Paper 2 low-concentration (0.15 M) preread note (2026-09-27)

Status: `PRE_READ_NOTE / FIXED_BEFORE_TARGET_READ / NO_EXECUTION`.
This note was finalized after being rewritten point by point according to the author's revision comments of 2026-09-27; the author's original words: "With these revisions, this note is sufficient to be finalized and to constrain the next analysis step." (verbatim archive: `paper1_batch_derived/rulings/AUTHOR_INPUT_20260927c_paper2_lowread_note_review.md`).
Readout definitions follow §2 of the [09-10 preread declaration](paper2_preread_statement_2026-09-10.md); this note does not change the definitions and only fixes, for the new low-concentration arms, the comparison scope, aggregation, missing-data handling, judgment method and disclosure.
**The evidence of the fixing time is this file's actual write time and sha, and the first read time of the target variables in the readout log (READOUT_START); scheduled times do not count as evidence.**

---

## 1. What is compared, and in which window

- **Readout scope:** the 28 two-aromatic sequences among the 38 × two models (Martini 2.1, adapted-M3) × 6 runs (B3: s7–s9; B4: s10–s12), 336 runs in total.
- **Within-group comparisons (13 sequences; the difference direction is uniformly "later-written minus earlier-written"; figures, differences and direction text all use the same sign):**

  | Group | Members (written order) | Report |
  |---|---|---|
  | G1 | KFF / FKF / FFK | Prespecified-direction test: FKF vs KFF, FKF vs FFK (the two references kept separate); also report fixed-order differences FKF−KFF, FFK−KFF, FFK−FKF |
  | G2 | DWW / WWD | WWD−DWW |
  | G3 | FYI / IYF | IYF−FYI |
  | G4 | KWW / WKW | WKW−KWW |
  | G5 | KWY / KYW / YWK | Compare only YWK−KWY; KYW is subject to the R/K ban, is neither a focus nor a reference, and is listed separately as a "restricted record" |
  | G6 | WDF / WFD | WFD−WDF |

- **Background distribution (14 sequences, descriptive only):** FFE, FQF, KFW, KYF, KYY, QYW, RYF, WFE, WQF, WQW, WTW, YLY, YPY, YSY; of these, KYF and RYF are flagged R/K, serve only as background and are not display anchors.
- **Not applicable (10 sequences; O/d recorded as "not applicable", not filled with 0):** zero aromatic GGG, KTS, SKS; single aromatic AMF, KWS, KWT, LLW, QYQ, WLL, YQQ.
- **Windows:** primary window 0.5–299.5 ns, 1 ns spacing, 300 frames; late window 300.5–599.5 ns, likewise 300 frames. Six 50 ns blocks per window are reported separately. The 600 ns final frame, if used for checking, does not enter the statistics of either window. **The primary window carries the primary judgment; the late window is reported separately and does not override or merge with the primary window.**
- **Frame scope:** all applicable D/F/P frames enter the local readout; frames are not filtered by Paper 1's κ² eligibility gate.

## 2. Metrics and aggregation

- **Definitions (following 09-10 §2):** contact = minimum-image distance between side-chain sites of aromatic residues on different peptides ≤ 0.600 nm; multiple sites are first deduplicated to residue pairs and then to peptide pairs; A = 2R/N; partner number = 2M/N; O = intersection/union of the partner sets of the two aromatic sites of the same peptide; d = minimum-image distance between the equal-weight centres of the side-chain sites of the two aromatic residues of the same peptide. Site table: Martini 2.1 PHE 3, TYR 3, TRP 4; adapted-M3 PHE 3, TYR 4, TRP 5 (SC3 is a zero-mass virtual site, kept in the contact and geometry domains).
- **Missingness and values of O:** O is missing only when the partner union is empty. When only one aromatic site of a peptide contacts partners, the union is nonempty and the intersection empty, and **O = 0 is a legitimate value**.
- **Aggregation (fixed weights):** in each frame, first compute the mean O over peptides with a nonempty partner union; for each block and for the whole window, average over non-missing frames with equal weight. The run endpoint uses the mean over valid frames of the whole window; the six blocks are used to report the time distribution, and the run endpoint is not reweighted by block means. The three runs of each batch are weighted equally, and per-run values and ranges are kept.
- **Coverage reported at two levels:** the fraction of peptides with a partner in each frame (frame mean), and how many valid O frames the whole window has. High O with low coverage indicates a high degree of sharing among the few molecules that have partners, and cannot be interpreted as all peptides in the box sharing partners.
- **Endpoint of d:** the mean distance over all peptides in each frame, then averaged over window frames with equal weight, following the existing `distance_mean_nm`; no ad hoc choice between mean and median (the median is reported alongside only).
- No frame-level confidence intervals are given, and no significance tests are done.

## 3. Unit of independent replication

- **The unit is the run:** one independently packed, independently simulated trajectory. Frames, blocks, and the primary and late windows of the same run do not add independent samples. B3 and B4 keep their batch identity.
- **Actual concentration:** computed from the per-frame box volume for each run and each window and then aggregated, using the actual number of molecules (N = 600); the nominal concentration is recorded separately and does not replace the actual concentration.
- **Applicability of d:** d is defined for peptides with exactly two aromatic residues whose site identity and geometry checks passed; it is not missing because of the absence of contact partners; failures of geometry or readout checks are recorded separately, and bad frames are not skipped to go on forming a complete endpoint.
- **TYR/TRP entering a real readout for the first time:** if the first run is still PHE, the TYR/TRP path cannot be verified. No extra experiment is needed; the corresponding site check is completed the first time each node formally processes a run containing Y/W (every run checks that the ITP side-chain bead set equals the site table one by one). For example, YWK contains both Y and W, covering both site selections and the M3 virtual-site path. A successful smoke test only shows that the readout and the wiring of the definitions work, and does not constitute a physical validation of the force field.

## 4. Missing data, partial retention and technical failure (meanings are not mixed)

- **Whole-window missing O:** the comparison is not cut down to two runs, and no 0 is filled in.
- **G1's combined judgment, interpreted in the following order:**

  | Situation | Reported status |
  |---|---|
  | Data or geometry checks not completed | Technical interruption or geometry check failure |
  | O missing for the whole window in some required run | Insufficient support, while keeping the computable d result |
  | O, d complete, both prespecified directions strictly separated | Retained |
  | O, d complete, only one direction retained | Partially retained |
  | Neither quantity meets the complete criterion | Report the specific reason, such as range overlap or reverse direction |

  **"O missing, d retained" is not merged with "O computable but not retained, d retained" into the same kind of partial retention:** the former is insufficient evidence, the latter is complete data that did not meet the combined prediction.
- **Budget exit not ruled on for now:** whether to move to the SI or stop further study on this account is not ruled on for now; the scientific status is reported as it is, and the undecided exit will not automatically treat missing data as a pass or a failure.
- **Technical failure:** stop the affected readout process and keep the complete output and the failure record; when re-executing, keep the first record. A new candidate is needed only when code, inputs or scope change; re-execution of identical content because of a one-off connection fault may keep the original candidate identity and is recorded separately as a second execution. Execution authorization follows the existing arrangements.

## 5. Primary judgments and accompanying judgments

- **G1 (prespecified direction):** for each model, each reference and each batch, judge separately whether the three-run ranges are strictly separated in the prespecified direction; both O and d must satisfy this. Only when both batches satisfy the same prespecified direction is it called "retained across batches" under that reference. The two references are reported separately; full retention for a model requires both references to be satisfied, and one reference cannot stand in for the other. The prespecified directions follow §3 of the 09-10 declaration (adapted-M3: FKF relative to KFF and relative to FFK has higher O and shorter d; Martini 2.1 the opposite).
- **G2–G6 (no prespecified direction):** per batch, report range separation in either direction; across batches there are four classes: **both batches separated in the same direction; only one batch separated; both batches separated in opposite directions; neither batch separated.** If both batches are separated but in opposite directions, this is not called retention of the relation. Newly appearing directions are labelled exploratory findings.
- **Accompanying judgments:** range separation after pooling 6 vs 6; the batch offset of each sequence (B4 mean − B3 mean).
- **Always reported:** per-run values, differences, both coverage levels, batch offsets. Range separation is not an effect size, nor a proof of mechanism.

> **Methods note (not part of the judgments):** under the idealized conditions of the null hypothesis with independent, identically distributed, continuous values without ties and exchangeable labels, the ordering probabilities of complete separation are: single batch 3 vs 3 in a fixed direction 1/20; two independent batches both in the same prespecified direction 1/400; no prespecified direction but both batches required in the same direction 1/200; each of the two batches in either direction (opposite allowed) 1/100; pooled 6 vs 6 in a fixed direction 1/924; pooled 6 vs 6 in either direction 1/462. The pooled numbers require all 12 runs to satisfy exchangeability, and cannot be applied when batch-level shifts exist. These are combinatorial counts under idealized conditions, not misclassification rates measured in this study; the full set of judgments over multiple groups, quantities and references does not thereby acquire a known error rate. This study does no significance testing, and these numbers are not used as p values.

## 6. Data already seen and full reporting scope

- **Already seen in Paper 2:** A, partner number, O, d of G1 (KFF/FKF/FFK) in the M2-B1 primary window, the M3-B1 primary and late windows, and the M2-B2 primary and late windows. **When this note was fixed, M3-B2 G1 had not yet been read.**
- **Never read in Paper 2:** A, partner number, O, d of any sequence other than G1 in any arm; any low-concentration O/d.
- **Already seen in Paper 1 (drafter and author):** morphology readouts (D/F/P, κ², cluster size, box volume) of the 456 low-concentration runs. They may be correlated with O/d, so no directions are written for G2–G6, and this is disclosed as it is.
- **Meaning of the condition package:** the low-concentration G1 test transfers the direction proposed by high-concentration B1 to a new condition package. If G2–G6 are later tested with unseen high-concentration O/d, the relation to be tested must first be written down on the basis of the low-concentration results, and only then are the high-concentration target quantities read.
- **Historical preparation differences:** M2-B1/B2 cannot be treated as two batches of an identical protocol (about 276 vs 299 mM); if results are available, M2-B2/B2′ is better suited to serve as the same-protocol high-concentration replicate; M3-B1/B2 are disclosed according to their actual conditions. Retention between the low- and high-concentration condition packages cannot be attributed to concentration alone.
- **Across models:** each model gives its own raw values and within-group differences; across models, within-group directions, coverage and retention statuses are compared, and differences in absolute values are not directly interpreted as changes in real distance or interaction strength.
- **Full reporting:** 28 sequences × two models × two batches × two windows all reported, with every run, every block and coverage listed in full, and no sequences picked afterwards; the 10 not-applicable sequences are listed with reasons. A range-separation result does not automatically trigger tetrapeptides. The "may not write" list of §5 of the 09-10 declaration applies (binding strength, π stacking, lifetime, free energy, droplets, gels, size-independent spanning, pure force-field causation).

## 7. Execution constraints (following existing arrangements)

- The sha of this note is bound into the candidate of the low-concentration sibling payload (`--arm-declaration`) and into the sibling judging script.
- Each node executes after all of its new-12 MD has finished, in the order: per-frame extraction → B2/B2′ reread → new-12 readout → this readout; one process at a time per node, read-only, stop at the first failure, no automatic retry, zero remote writes.
- The nine M3-B2 runs are executed separately under the 09-10 frozen payload and candidate, and are unrelated to this note.
