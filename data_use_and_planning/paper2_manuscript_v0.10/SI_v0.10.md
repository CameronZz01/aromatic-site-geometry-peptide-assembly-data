# Supporting Information: draft v0.10

> **Working draft.** Sections S1–S20 retain the v0.8 definitions, controlled results, chain-context data, experimental interface and mixed-system evidence. S21–S25 integrate the WFD-component intervention, state-transfer diagnostics, KWW/WKW state table and matched early-component shape description. Numerical identifiers refer to `SOURCES_v0.9.md`. Original primary labels and source files are unchanged; new table exports transcribe accepted saved outputs without new trajectory analysis.

## S1. Nomenclature

**Peptides and sites.** Sites are numbered along each chain.

| Peptide | Site 1 | Site 2 | Net charge | Relation of the two aromatic residues |
|---|---|---|---:|---|
| KWW | W2 | W3 | +1 | adjacent |
| WKW | W1 | W3 | +1 | separated by one residue |
| WWK | W1 | W2 | +1 | adjacent |
| WFD | W1 | F2 | −1 | adjacent |
| WDF | W1 | F3 | −1 | separated by one residue |
| KFF | F2 | F3 | +1 | adjacent |
| FKF | F1 | F3 | +1 | separated by one residue |
| FFK | F1 | F2 | +1 | adjacent |

**Arms of the designated operation.** The two registered terms of a tripeptide are the SC1–BB–BB–SC1 dihedrals of residues 1–2 and 2–3.

| Name in this manuscript | Terms closed (force constant 75 → 0 kJ mol⁻¹) | Simulated for |
|---|---|---|
| ON | none | all sequences |
| OFF(ar) | only the term between the two aromatic residues (KWW: W2–W3; WFD: W1–F2; KFF: F2–F3; FFK: F1–F2) | KWW, WFD, KFF, FFK |
| OFF(x) | only the other term (KWW: K1–W2; WFD: F2–D3) | KWW, WFD |
| OFF | both | all sequences in the term-by-term sets |

For sequences whose aromatic residues are separated by one residue (WKW, WDF, FKF), neither term joins two aromatic residues; only ON and OFF were simulated.

**Atomistic configurations.** AA-C: CHARMM36m with CHARMM-modified TIP3P. AA-F: ff19SB with OPC. They are interpreted separately and neither is treated as experimental truth.

**Batches, packings, views.** A batch is a set of three independently packed boxes; batches A and B are independent of each other. A *view* is one combination of batch, window and lag computed from the same runs; views are not replicates.

## S2. Systems and conditions

| Set | Model | Molecules | Box and ions | Peptide concentration | Runs × length | Frames used |
|---|---|---|---|---|---|---|
| Term-by-term arms: KWW, WKW, WFD, WDF | CG | 600 | nominal 20-nm cube **[TO FILL: ions]** | **[TO FILL: measured per run]** | 36 × 350 ns | 0.5–349.5 ns every 1 ns; main window 50.5–349.5 ns in six 50-frame blocks |
| Term-by-term arms: KFF, FKF, FFK | CG | 1,200 | nominal 20-nm cube **[TO FILL: ions]** | **[TO FILL]** | 24 × 350 ns | as above |
| Target/partner four-cell: KWW (and WKW all-ON/all-OFF) | CG | 200 (1 target + 199) | initial cube 13.867 nm; 241 Na⁺, 441 Cl⁻ [S29] | target after NPT about 147 mM **[TO FILL: measured range]** | 36 × 600 ns | 0.5–599.5 ns every 1 ns; windows 0.5–299.5 and 300.5–599.5 ns |
| Target/partner four-cell: WFD | CG | 200 (1 target + 199) | initial cube 13.867 nm; 441 Na⁺, 241 Cl⁻ [S29] | **[TO FILL]** | 24 × 600 ns | as above |
| Sequence-substitution four-cell | CG, all ON | 200 (1 target + 199) | as KWW four-cell | 145.95–147.53 mM measured over 24 runs and two windows [S29] | 24 × 600 ns | as above |
| Pure reference at matched size: KWW, WKW; ON and OFF | CG | 32 | initial cube 6.5 nm; 1,295 water beads; 19 Na⁺, 51 Cl⁻ [S30] | nominal 300 mM **[TO FILL: measured]** | 24 × 600 ns | as above |
| Matched mixed arm: 8 + 24 and 24 + 8 | CG, all ON | 32 | as pure reference [S27] | nominal 300 mM | 6 × 600 ns, completed [S45, S48] | as above |
| Pure atomistic: KWW, WKW | AA-C, AA-F | 32 | cube 5.616 nm; 19 Na⁺, 51 Cl⁻ [S27] | nominal 300 mM; measured in the primary window 314.5–317.6 mM (AA-C) and 310.7–312.8 mM (AA-F) **[TO VERIFY against run records; quoted from the design document]** | 24 × 600 ns | 10–300 and 310–600 ns; 10-ps grid for O, U, I, d; 0.1-ns grid for layouts |
| Pure atomistic: WFD, WDF (two concentrations); WWK, KWW, WKW (lower concentration) | AA-C, AA-F | 32 | **[TO FILL]** | **[TO FILL]** | **[TO FILL]** | 10–300 ns primary window |
| Mixed atomistic: 8 + 24 and 24 + 8 | AA-C, AA-F | 32 | cube 5.616 nm; 4,919–4,946 waters; 19 Na⁺, 51 Cl⁻ [S27] | nominal 300 mM | 24 × 600 ns, completed and read [S46, S48] | 10–300 and 310–600 ns; 0.1-ns grid |
| Mixed atomistic WFD/WDF: 8 + 24 and 24 + 8 | AA-C, AA-F | 32 | initial cube 5.616 nm; 51 Na⁺, 19 Cl⁻ | nominal 300 mM; production 312.6–318.4 mM | 24 × 600 ns, completed and read [S64, S66] | 10–300 and 310–600 ns; static earlier endpoints 10.0–299.0 and 310.0–599.0 ns every 0.1 ns |
| Matched mixed WFD/WDF | adapted-M3, all ON | 32 | calibrated water recipe; 51 Na⁺, 19 Cl⁻ | nominal 300 mM; production 299.1–299.3 mM | 6 × 600 ns [S50, S51] | 0.5–299.5 and 300.5–599.5 ns every 1 ns |

Notes.
- In the 200-peptide KWW four-cell set, the reported values come from a uniform re-preparation in which only the energy-minimization protocol was changed (double precision, smaller initial step, restarted in segments); packing, seeds, topologies, equilibration and production settings were unchanged. The earlier runs are kept as a record of protocol sensitivity and do not enter the reported means [S8].
- Added salt in the 200-peptide boxes follows the ratio of 723 ion pairs per 600 peptides used in the larger boxes (241 pairs per 200 peptides); counterions vary with the peptide charge. Concentration, molecule number, peptide-to-water ratio and ionic environment therefore change together between sets; concentration is not treated as an independent experimental axis.
- CG production parameters, equilibration protocol and the atomistic parameters are given in Methods 4.3–4.4 [S28]. GROMACS versions: production on the compute nodes with 2026.0; some inputs were assembled locally with 2026.2 and recompiled on the nodes **[TO VERIFY per set]**.

## S3. Complete definitions

**S3.1 Contact.** Site = all side-chain beads of one aromatic residue. Contact between two sites on different peptides: at least one bead pair at a minimum-image distance ≤ 0.60 nm. Atomistic frames: molecules made whole, heavy atoms projected onto the Martini 3 mapping of each molecule's own sequence, then the same kernel [S28].

**S3.2 Mask.** For an ordered pair (focal F, partner P): m = F1P1·1 + F1P2·2 + F2P1·4 + F2P2·8, where FiPj = 1 if focal site i contacts partner site j.

| Class | Masks | Meaning |
|---|---|---|
| none | 0 | no contact |
| one edge | 1, 2, 4, 8 | a single site–site edge |
| focal-dual | 5, 10 | both focal sites on partner site 1 (5) or 2 (10) |
| partner-dual | 3, 12 | both partner sites on focal site 1 (3) or 2 (12) |
| parallel | 9 | F1–P1 and F2–P2 |
| crossed | 6 | F1–P2 and F2–P1 |
| three edges | 7, 11, 13, 14 | one of the four edges missing |
| four edges | 15 | all four edges |

**S3.3 Role exchange.** π = (0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15) maps a mask to the mask of the same contact seen with roles exchanged. π is an involution, preserves the number of edges, exchanges focal-dual and partner-dual and maps every other class to itself. A 16 × 16 table of end-point transitions is relabelled on rows and columns simultaneously (C*[π(a), π(b)] = C[a, b]); it is not transposed, which would reverse time.

**S3.4 Identities.**
- Homotypic boxes: every unordered pair is recorded from both sides, so the focal-dual and partner-dual counts are equal and every table is invariant under π. This is a property of the construction, not a result.
- Hetero pool (focal X, partner Y): s_X = q(X-dual) + g and s_Y = q(Y-dual) + g on the same records, hence s_Y − s_X = q(Y-dual) − q(X-dual).
- Target-centred counts: U = n1 + n2 − I for every molecule and frame. The mean of O is not the ratio of the means of I and U.

**S3.5 Target-centred readouts.** n1, n2, I, U, O = I/U (U > 0; mean over molecules within a frame, then over frames); d (distance between the equal-weight centres of the two sites of one peptide); entry, keep and layout-resolved entry at lags of 1 and 10 ns within a window; R (retained partners / partners at the earlier end point, over time pairs with at least one partner).

**S3.6 Pair-level readouts and pools.** Record = (time point, focal, partner). Denominator = records with m ≠ 0 of the pair type. q(class); q_dual = q(focal-dual); g = q(parallel) + q(crossed) + q(three edges) + q(four edges); s = q_dual + g. Pair types in mixed boxes: K→K, K→W, W→K, W→W; ordered-pair counts 56, 192, 192, 552 for 8 KWW + 24 WKW and 552, 192, 192, 56 for 24 KWW + 8 WKW. The hetero pool is K→W. Static pool: atomistic 2,891 time points per window (earlier end points of the 1-ns pairs, 0.1-ns grid, 10.0–299.0 and 310.0–599.0 ns); CG 300 frames per window. Successor pool: 2,891 and 2,801 pairs (atomistic), 299 and 290 pairs (CG) for 1- and 10-ns lags [S26].

**S3.7 Readings of the mixed test.**
- Δ = q(WKW-dual) − q(KWW-dual) in the hetero pool.
- C_a = q_dual(W→K) − q_dual(W→W); mirror quantity q_dual(K→W) − q_dual(K→K) reported.
- Three-edge share of the hetero pool, compared between compositions.
- Reported only: g(hetero) − g(W→W); two-on-two share (parallel + crossed) of KWW on WKW partners minus on KWW partners; KWW-dual share of the hetero pool across compositions; end-point successors; O per species; contact-opportunity table (possible ordered pairs, contact records, contact frequency, distinct pairs ever in contact, time points with contact / all time points); ring-centre distance and inter-plane angle of both edges of each dual contact (atomistic only).
- Pure-system reference: B = s(WKW) − s(KWW), six pure runs per sequence with equal weight, per force field and window; Δ − B = −(g_WW − g_KK) + [q(WKW-dual, hetero) − q_dual(WKW, pure)] − [q(KWW-dual, hetero) − q_dual(KWW, pure)]. The three terms are algebraically related and are not three pieces of evidence.

## S4. Results available now, with status and scope limits

"Accepted" means that the result has passed the project's independent review; the checks performed are listed in the provenance record. For the layout and graph analyses of Section 2.2 and for Sections 2.3–2.5 they include recomputation of the underlying integer counts by a code path that does not import the primary analysis, on all runs or on a subset fixed beforehand. "Registered" means filed with hashes by the analysts before any dependent comparison, without independent review so far.

| Result (section) | Status | Scope limit |
|---|---|---|
| Term-by-term arms: d, O, U, I, n1, n2, R, graph layer for ON, OFF, and for OFF(ar), OFF(x) of KWW and WFD (2.2, 2.11) | accepted | 350 ns; three common starts; arms equilibrated separately; one CG model |
| Target/partner four-cell responses of O, d, entry, keep, R (2.2) | accepted | one preselected target per box; the target operation shifts d so far that the two arms do not overlap in d |
| Layout-resolved entry and the standardized keep comparison (2.2) | accepted (post hoc analysis under a frozen note; independent recomputation on preselected configurations) | views from the same runs; standardization covers only the common support (about half of the records lie outside it and are not identified) [S7] |
| Aromatic contact graph of the four-cell boxes (2.2) | accepted (independent graph reconstruction on 16 preselected runs; all 48 summaries recomputed) | not the all-bead association graph; no statement about nucleation history |
| Sequence-substitution four-cell: P1, P2 and the full four cells (2.3) | accepted (all 24 runs rebuilt independently); predictions recorded before production | one CG model; one preselected target; total response to substitution; measured concentrations differ slightly between cells |
| Role-normalized pairing (2.4) | accepted (independent rebuild of six preselected runs); post hoc diagnostic | the two backgrounds differ in everything except the sequence type of the pair; no background-free pair geometry is isolated |
| Pure atomistic and CG orderings of O (2.5) | accepted | sizes, conditions and statistical objects differ between CG at 200 molecules and atomistic boxes; only direction and range separation are compared |
| Pure-system s, q_dual, g and the baseline B (2.5) | accepted (independent recomputation from accepted counts); post hoc read | cannot test direction; run-to-run spread in pure systems is not a detection limit for mixtures |
| WFD/WDF and WWK/KWW atomistic orderings (2.5) | accepted | two force fields disagree; no basis here to prefer one |
| Largest component and spanning for ON and OFF arms at 1,200 peptides (2.11) | accepted | static frame distributions; no tracking of merging events |
| Graph layer of KFF and FFK with only the F–F term closed (2.11) | independently reconstructed from saved edges; source summaries and positive control checked [S68] | not a blind prediction; no arm with only the K–F term closed; spanning checked from saved ranks |
| Organization readout of the 600-peptide term-by-term arms (2.11, S9) | both graphs, cross-component pools and successors, local statistics and block comparisons independently reconstructed for 36 runs and 30,654 saved frames [S68] | winding checked from saved ranks, not re-extracted from coordinates; finite observation horizon; no mediation test |
| Label-exchange diagnostic (2.6, S6) | registered before unblinding | not a threshold, p-value or detection limit |
| Hold-out test of layout as a predictor of a partner's fate beyond d (S8) | accepted (post hoc, frozen predictor) | increment in 4 of 26 cells; applies to this predictor only |
| WFD/WDF mixed atomistic direction and original report-only values (2.7, S14) | independently reconstructed from stored contact keys: static masks, original endpoint matrices, derived fractions and frozen labels [S64] | 32 peptides, nominal 0.3 M; one primary composition has a complete joint judgment, the other a partial one; no sampling-adequacy claim |
| WFD/WDF geometry supplement (2.12, S20) | source binding and stored cells to summaries independently checked [S65] | no re-extraction or rebinning; AA-C sensitivity-layer balance failures retained; descriptive standardization, not mediation |

Sampling adequacy has not been assessed for any set, and formal compatibility between the atomistic and CG ensembles is not established.

## S5. Mixed atomistic test: states, labels and what each outcome adds

**States of a reading in a unit** (checked in this order) [S26].

| State | Condition | Treatment |
|---|---|---|
| plan incomplete | fewer completed and technically accepted packings than planned | available values listed; no three-packing label |
| not estimable | D = 0 in a run | no zero effect is entered |
| low contact opportunity | 0 < D < n_t in a run | values and raw signs listed; no direction label |
| reporting line reached | D ≥ n_t in every run | three-packing label assigned; this is not a statement of sampling adequacy |

n_t = 2,891 (atomistic) or 300 (CG). For L-a both denominators are checked. End-point successors use their own starting-record counts and are not subject to this line.

**Labels.** P-dir and L-a: supports (three values > 0), opposes (three values < 0), unresolved (otherwise). L-d: supports when min(WKW-rich) > max(KWW-rich); opposes for the reverse strict separation; unresolved otherwise; the six run values and the difference of means are always listed.

**What each outcome would add** [S26].

| Outcome | What it adds | What it does not give |
|---|---|---|
| Both force fields retain the direction and the pure-system baseline is repeatable and range-separated in the same direction | for this pair and condition, the direction given beforehand by the pure-system baseline agrees with the mixed result | a general sequence rule; experimental truth; which pure-system property to consult for another pair |
| Direction retained, numerical baseline off in a background-dependent way | the direction is supported in the mixed contact; the pure-system number shifts with background | an environmental mechanism separated from geometry |
| The two force fields differ, or only one is resolved | a concrete boundary of applicability between force fields | a mechanism decided by majority |
| Matched CG supports, resolved atomistic result opposes | the CG picture does not extrapolate across model resolution | that the original CG result was wrong |
| Matched CG opposes, atomistic supports | reported separately: the direction proposed at 200 molecules agrees with the atomistic result, but CG and atomistic differ at matched settings | agreement of matched models; attribution of the difference to resolution |
| Matched CG opposes (any atomistic result) | the earlier CG result did not carry to 32 molecules at 0.3 M for that composition and window; the atomistic predictions stay as fixed | extrapolation to another composition or window |
| Matched CG unresolved or not estimable | only that it is unresolved or not estimable | "the original direction is negated", "not retained", "limited to low concentration" |

A common sign may be only a moderate increment. What carries weight is layout-level information that the naive baseline does not contain and that the atomistic runs can contradict.

### S5.1 Available outputs and table locations

The first-pack outputs already contain the following quantities. Table production and the scope of numerical checks are distinguished here so that an unassembled table is not mistaken for uncomputed data.

| Table | Content | Location and current check |
|---|---|---|
| S5-T1 | Matched CG states and labelled readings | Registered CG results and main-text Table 3; existing independent recount covers 84 values and 24 unit labels [S45, S47] |
| S5-T2 | Atomistic direction contrast per run | Main-text Table 4 and registered AA results; covered by the existing seven-reading recount [S46, S47] |
| S5-T3 | Partner-type contrast and denominators | Main-text Table 5 and registered AA results; covered by the existing recount [S46, S47] |
| S5-T4 | Three-edge shares | Main-text Table 6 and registered AA results; covered by the existing recount [S46, S47] |
| S5-T5 | Contact opportunities and frequency, every run/window/pair type | [Complete 192-row table](tables/s5_existing_readouts.md#s5-t5-contact-opportunities-every-run-window-and-ordered-pair-type); frequency numerator and denominator independently recomputed from archived tables; the two identity-coverage fields have transcription checks only [S55] |
| S5-T6 | Pure-system baseline and three-term decomposition | Main-text Table 7 and registered baseline outputs; existing independent check covers 196 values [S47] |
| S5-T7 | The four registered endpoint-successor readings | [Complete 96-row table](tables/s5_existing_readouts.md); 384 proportions and 768 start/hit counts independently recomputed from the original saved transition tables [S55] |
| S5-T8 | O of each species | Already generated in registered AA results; full SI table assembly and independent check of this quantity remain outstanding |
| S5-T9 | Intermolecular geometry histograms of the two edges of dual contacts | Already generated in registered AA results; full SI table assembly and independent check of this layer remain outstanding; S15 concerns intramolecular geometry and does not replace this check |

T5 and T7 use all 24 first-pack AA runs, both windows and the registered pair types or lags. Static records span 10.0–299.0 and 310.0–599.0 ns, at 0.1-ns intervals. Successor pairs lie within 10.0–300.0 and 310.0–600.0 ns, giving 2,891 earlier times for 1 ns and 2,801 for 10 ns. Each successor proportion uses the count of its specified starting state, rather than the static contact denominator. No new opposite-direction successor reading is included in these tables. The two-direction strict-dual extension is reported separately in S19 and does not change these original quantities.


## S6. Label-exchange diagnostic

Design: on each of the 24 pure atomistic runs, 8 of 32 molecules were labelled at random as the minority species (two pseudo-compositions), labels fixed along the trajectory and across both windows; 200 draws per run and pseudo-composition; seeds fixed beforehand; Δ and C_a computed exactly as for mixed boxes [S25].

| Quantity | Δ | C_a |
|---|---|---|
| Largest absolute mean over the 16 cells (force field × original sequence × pseudo-composition × window) | 0.004 | 0.004 |
| Standard deviation over runs and draws, range over cells | 0.039–0.060 | 0.025–0.063 |
| Standard deviation between run means, range over cells | 0.001–0.005 | 0.001–0.006 |
| 2.5th percentile, range over cells | −0.121 to −0.073 | −0.133 to −0.048 |
| 97.5th percentile, range over cells | +0.075 to +0.125 | +0.052 to +0.118 |
| "Three packings all positive", mean over cells and batches (range) | 0.123 (0.090–0.170) | 0.120 (0.075–0.175) |
| "Three packings all negative", mean (range) | 0.124 (0.080–0.165) | 0.126 (0.090–0.170) |
| Common sign in either direction, mean (range) | 0.247 (0.195–0.305) | 0.247 (0.200–0.330) |

Smallest contact-record denominators over all draws: 26,661 (pseudo-hetero pool) and 3,350 (W→W pool); no draw fell below the reporting line of 2,891 [S25].

Reading. The spread arises almost entirely within a run across draws, that is, from uneven accumulated contact use among the molecules of one box over the window; it does not show that any single contact lasts for the window. The diagnostic describes the statistic and the three-packing rule under exchangeable labels on fixed trajectories. It is not a p-value or false-positive rate of the real mixed experiment, not its minimum detectable effect (a real mixture also changes conformations, contact opportunities and correlation times), and not a threshold. Draws are not independent packings, and the two windows share trajectories.

## S7. Disclosures

1. Arrangement class, inter-site distance and pure-system two-site use all point in the same direction for KWW/WKW. Even full support in the mixed test would not identify which pure-system property to consult for another pair.
2. The pair was selected after the atomistic disagreements for WFD/WDF and WWK were known. It is a selected deep test.
3. The CG model used here and both atomistic force fields give the same pure-system ordering of O for KWW/WKW; the Martini 2.1 pipeline gives the opposite ordering (−0.027 and −0.025 in 600-peptide boxes) [S20]. A reversed pure-system ordering of O does not by itself imply a reversed direction of the dual contact.
4. "Unresolved" has the meaning given in Section S5. The label-exchange diagnostic describes fluctuation and offset of the statistics and gives no detection limit.
5. Timing: the mixed atomistic runs were submitted before the formal freeze of the design document; the rules were fixed, and their hash recorded, before any quantity of those runs was examined (Methods 4.9). **[Dates to be inserted.]**
6. The predictions of Section 2.3 were recorded before the substitution runs. An additional pair of secondary expectations written two days earlier for a 32-molecule variant of the design (three-edge entry not the main change for a WKW target; no consistent rise of focal-dual entry for a KWW target in WKW background) was not part of the locked note and is reported in Section S8 as such.

## S8. Additional comparisons and layout-prediction methods

**S8.1 Secondary expectations for the substitution design** [S11]. For a WKW target in the KWW background, three-edge entry also rose (three positive paired differences in all eight views; batch-mean differences +0.0070 to +0.0264), and the rise in focal-dual entry was about 4.5–16 times larger in the same views. Entry into parallel layouts fell (batch means negative in eight views, −0.0058 to −0.0161; three negative differences in seven; ranges separated in five); entry into crossed layouts was negative in batch means in eight views (−0.0029 to −0.0124) with overlapping ranges throughout. For a KWW target with the background substituted, focal-dual entry was positive in the four batch-A views (+0.0099 to +0.0153) and negative in the batch means of the four batch-B views (−0.0014 to −0.0101): no consistent rise. These expectations were written for a variant with 31 background molecules and had no numerical criterion; absence of a counterexample is not support for the stronger hypothesis.

**S8.2 Hold-out test of layout as a predictor** [S4]. For each configuration, a table built on batch A predicted the fate of shared partners in batch B from d alone or from d plus a shrunken layout offset (multi-class Brier score; 13 configurations × 2 lags = 26 cells; predictor frozen before evaluation; proposed post hoc). The layout term gave an increment in four cells (CG WFD with all terms retained, at 1 and 10 ns; AA-C KWW, at 1 and 10 ns), fell below the increment threshold in thirteen (in eight of which the shrinkage weight was zero and the predictor reduced to the distance table, so that layout was not tested) and was unresolved in nine. The statement is limited to this predictor; it is not that layout carries no information beyond distance.

### S8.2a Method of the completed layout-prediction test

The layout prediction test asked whether the earlier contact layout improved prediction of a shared partner's later state beyond the earlier intramolecular site distance. It covered nine CG configurations and four pure-system atomistic configurations, each with batches A and B of three runs, at the existing 1- and 10-ns lags. The primary fit used only batch A's primary window and starting layouts with exactly two site-contact edges that contacted both focal sites: both focal sites contacting either one of the partner sites, or either of the two one-to-one assignments. The outcome had four categories: shared, site 1 only, site 2 only and no contact. CG records referred to the designated target; atomistic records included all ordered target–partner pairs. The two layers were fitted separately [S4, S63].

For distance bin b, the baseline probability p(j|b) was estimated from pooled batch-A counts. For each layout ℓ, g(j|ℓ) was the observed outcome fraction minus the mean baseline prediction on that layout's supported training records. The extended prediction was p(j|b) + λg(j|ℓ), with negative entries set to zero and the four entries renormalized. One shrinkage coefficient was fitted per configuration and lag:

λ = max[0, 1 − V̂/‖g‖²],

where ‖g‖² = Σℓ wℓΣj g(j|ℓ)², wℓ is the training-record fraction of layout ℓ among records in supported distance bins, and V̂ = Σℓ wℓΣj Var_run[g_run(j|ℓ)]/3, using the sample variance across the three training runs for supported layouts. When the squared residual was zero or the variance estimate was unavailable, λ was zero. At λ = 0 the extended predictor was exactly the distance baseline; this fitted comparison therefore supplied no layout-dependent prediction. The offset averaged over distance within each layout, rather than estimating a full distance-by-layout interaction [S4, S63].

Primary scoring retained test records whose distance bin and layout each had training support. Support required records in all three A runs and a pooled opportunity exposure of at least 30 ns, calculated as record count times sampling interval, not as independent sampling time. At least two layouts had to be supported; each B run had to retain at least 30 ns of opportunity exposure and at least half of its eligible records. Baseline and extended predictions were scored on exactly the same retained records using the multiclass Brier score. The per-run improvement was ΔBS = BS_baseline − BS_extended. Provided these support conditions were met, the frozen improvement criterion required all three B-run improvements to be positive and their mean to be at least 0.005. Otherwise, with support met, the fitted predictor was below the increment threshold when every improvement and V̂ were below 0.005; remaining cases were unresolved. Scores, coverage and class-specific score contributions were reported by run. These were fixed descriptive decision rules, not calibrated significance tests [S4, S63].

The primary distance grid was 0.05 nm. A 0.10-nm full distance-by-layout table was a sensitivity analysis, not a replacement chosen from its results. The trained predictor was also applied without refitting to the later B window and, for each atomistic sequence, from AA-F batch A to AA-C batch B. The question was proposed after the earlier contact and endpoint results had been examined, but the protocol was fixed before any real layout-frequency or layout-conditioned successor statistics were computed. It was an internally held-out analysis, not an external validation. This original predictor used focal distance alone; the later partner-distance supplement and the mixed-pair geometry standardization were separate analyses [S4, S63].

**S8.3 Role-normalized reading of the operation four-cells** [S14]. Composition tables for KWW and WFD (ON/OFF) analogous to Table 2, with mask-level rows for WFD.

### S8.4 Three models, same sequence contrast

These tables compare WKW − KWW separately in the adapted-M3 all-A reference, AA-C and AA-F. The CG reference comprises six KWW and six WKW runs in the low-condition, 200-peptide setting, with one preselected target per box. The AA comparison comprises 24 runs across the two configurations, with six runs per sequence and configuration in the high-condition, 32-peptide setting. Its endpoint-transition counts pool all 32 target molecules. Each sequence has two batches of three independently prepared runs. KWW and WKW boxes are not paired in this comparison.

“Entry” is the fraction of target–partner records contacting exactly one target site at the earlier endpoint that contact both target sites at the later endpoint. “Keep” is the fraction contacting both target sites at both endpoints. Each conditional fraction pools the relevant starting-state records within a run and window. R is the retained fraction of the earlier endpoint's partner union, using the original averaging rule and excluding empty earlier partner sets. These are endpoint readouts, allowing unobserved departure and return between the two times. The condition packages, target populations and windows differ across CG and AA, so the comparison concerns direction and observed run-range separation, not the relative magnitude or speed of the responses.

The CG primary and late windows are 0.5–299.5 and 300.5–599.5 ns. The AA original and shifted primary windows are 10–300 and 310–600 ns. The original and later windows reuse the same trajectories. A numerical lag of 1 or 10 ns is reported within each model; equal numerical lags do not establish dynamically matched CG and AA observations.

### Table S8.4a. Adapted-M3 all-A reference

Each entry is the previously reported WKW − KWW difference between three-run means. **S** denotes nonoverlapping three-run ranges in the direction of the signed difference; **O** denotes overlapping ranges. These are observed ranges, not confidence intervals. All differences retain the source precision and are not recomputed from rounded sequence means.

| Batch | Window | Lag / ns | Entry difference | Keep difference | R difference |
|---|---|---:|---:|---:|---:|
| A | Primary | 1 | +0.083 S | +0.038 S | +0.021 S |
| A | Primary | 10 | +0.131 S | +0.003 O | +0.026 O |
| B | Primary | 1 | +0.101 S | −0.006 O | −0.010 O |
| B | Primary | 10 | +0.133 S | −0.093 S | −0.036 O |
| A | Late | 1 | +0.079 S | +0.010 O | +0.018 O |
| A | Late | 10 | +0.121 S | −0.001 O | +0.010 O |
| B | Late | 1 | +0.082 S | +0.060 O | −0.003 O |
| B | Late | 10 | +0.135 S | −0.015 O | −0.060 O |

### Table S8.4b. AA-C and AA-F

The difference direction and S/O notation are the same as in Table S8.4a. The endpoint fractions and R are transcribed from their respective existing result tables [S62].

| Configuration | Batch | Window | Lag / ns | Entry difference | Keep difference | R difference |
|---|---|---|---:|---:|---:|---:|
| AA-C | A | Original | 1 | +0.012 O | +0.023 O | +0.001 O |
| AA-C | A | Original | 10 | +0.025 S | +0.010 O | −0.001 O |
| AA-C | A | Shifted | 1 | +0.011 O | +0.012 O | +0.022 O |
| AA-C | A | Shifted | 10 | +0.022 O | +0.012 O | +0.061 O |
| AA-C | B | Original | 1 | +0.001 O | +0.073 S | +0.033 O |
| AA-C | B | Original | 10 | +0.007 O | +0.115 S | +0.086 S |
| AA-C | B | Shifted | 1 | +0.001 O | +0.015 O | +0.004 O |
| AA-C | B | Shifted | 10 | −0.001 O | +0.033 O | +0.031 O |
| AA-F | A | Original | 1 | +0.023 S | +0.067 S | +0.063 S |
| AA-F | A | Original | 10 | +0.057 S | +0.118 O | +0.142 S |
| AA-F | A | Shifted | 1 | +0.026 S | −0.002 O | +0.024 O |
| AA-F | A | Shifted | 10 | +0.048 S | −0.026 O | +0.045 O |
| AA-F | B | Original | 1 | +0.037 S | −0.012 O | −0.001 O |
| AA-F | B | Original | 10 | +0.040 S | −0.077 O | −0.022 O |
| AA-F | B | Shifted | 1 | +0.040 S | −0.008 O | +0.003 O |
| AA-F | B | Shifted | 10 | +0.063 S | −0.051 O | −0.004 O |

The sharing order WKW > KWW is accompanied by an entry advantage across both batches and windows in the CG reference and AA-F. AA-C has positive entry differences in all four A-batch views, including one separated comparison, while the B-batch differences are close to zero. Its keep advantage is separated in the original B-batch window but overlaps in the shifted window. AA-F also has a separated keep difference in A at the original 1 ns lag. Thus entry and keep are not mutually exclusive explanations assigned to different configurations. The data establish different, time-dependent endpoint allocations accompanying a common sharing order. The supplied sampling designation remains NOT_ASSESSED and the formal AA–CG compatibility designation UNKNOWN.


## S9. Connectivity

**Definitions.** Qualified association graph: molecules i and j are linked when at least two bead–bead contacts (≤ 0.60 nm) exist between them that share no bead. Largest component: number of molecules in the largest connected component divided by N. Spanning frame: a component connected to its own periodic images. Blocks: 0.5–49.5 ns (early segment, listed separately) and six 50-frame blocks over 50.5–349.5 ns.

**Table S9-1. KFF and FFK, 1,200 peptides: spanning frames per block and largest component (50.5–349.5 ns).** [S22, S68]

| Start | ON: spanning frames per block | OFF(ar): spanning frames per block | First spanning grid point, OFF(ar) | OFF: spanning frames per block | Largest component ON / OFF(ar) / OFF |
|---|---|---|---|---|---|
| KFF 1 | 50 50 50 50 50 50 | 0 0 0 0 0 0 | none within 350 ns | 0 0 5 18 50 50 | 0.982 / 0.343 / 0.621 |
| KFF 2 | 50 50 50 50 50 50 | 0 0 0 34 50 50 | 216.5 ns | 31 50 50 50 50 50 | 0.987 / 0.569 / 0.671 |
| KFF 3 | 50 50 50 50 50 50 | 0 0 0 0 0 1 | 324.5 ns | 0 2 4 1 37 50 | 0.944 / 0.500 / 0.731 |
| FFK 1 | 50 50 50 50 50 50 | 0 0 0 33 50 50 | 217.5 ns | 0 0 0 14 50 50 | 0.970 / 0.405 / 0.483 |
| FFK 2 | 50 50 50 50 50 50 | 0 0 0 0 0 26 | 305.5 ns | 0 11 29 50 50 50 | 0.974 / 0.531 / 0.683 |
| FFK 3 | 50 50 50 50 50 50 | 0 0 35 50 50 50 | 164.5 ns | 22 50 50 50 50 50 | 0.970 / 0.369 / 0.613 |

The "first spanning grid point" is the first sampled frame (1-ns grid) in which spanning is observed. It is a sampling observation: an earlier, shorter spanning episode between grid points cannot be excluded, so the pair of this grid point and the preceding one does not bracket the true first occurrence.

**Table S9-2. G1 local readouts for each original start.** [S23, S62]

All rows use adapted-M3, 1200 peptides and a 350 ns production horizon. The reporting window is 50.5–349.5 ns, comprising 300 frames at 1 ns spacing. A retains both designated intramolecular orientation terms, H removes only the F–F term in KFF or FFK, and OFF removes both designated terms. The same start label connects arms within a sequence. There is no FKF H arm in this table.

d is the intramolecular aromatic-site distance in nm. O is the shared-partner fraction, and U is the number of distinct aromatic partners. R1, R10 and R100 use the union of the two aromatic-site partner sets, not the neighbours of the qualified association graph. Each lag uses the same 200 starting times, 50.5–249.5 ns, whereas d, O and U use all 300 frames of the reporting window. R is averaged first over molecules with nonempty starting partner sets at each time and then equally over those starting times. Values are copied at the precision displayed in the existing per-run table. Every listed local readout is available, so no value is imputed. The H-arm organization data were independently checked in a separate saved-data reconstruction [S68].

| Sequence | Arm | Original start | d / nm | O | U | R1 | R10 | R100 |
|---|---|---|---:|---:|---:|---:|---:|---:|
| FFK | A | FFK_saz1 | 1.000 | 0.132 | 8.13 | 0.604 | 0.280 | 0.036 |
| FFK | A | FFK_saz2 | 0.999 | 0.132 | 8.15 | 0.605 | 0.281 | 0.037 |
| FFK | A | FFK_saz3 | 1.000 | 0.132 | 8.19 | 0.606 | 0.284 | 0.037 |
| FFK | H | FFK_saz1 | 0.604 | 0.346 | 8.66 | 0.676 | 0.350 | 0.090 |
| FFK | H | FFK_saz2 | 0.603 | 0.346 | 8.68 | 0.676 | 0.350 | 0.085 |
| FFK | H | FFK_saz3 | 0.604 | 0.347 | 8.62 | 0.674 | 0.347 | 0.086 |
| FFK | OFF | FFK_saz1 | 0.609 | 0.352 | 8.19 | 0.650 | 0.313 | 0.088 |
| FFK | OFF | FFK_saz2 | 0.610 | 0.347 | 8.36 | 0.649 | 0.305 | 0.073 |
| FFK | OFF | FFK_saz3 | 0.609 | 0.348 | 8.31 | 0.649 | 0.311 | 0.082 |
| FKF | A | FKF_saz1 | 0.616 | 0.346 | 8.69 | 0.695 | 0.395 | 0.107 |
| FKF | A | FKF_saz2 | 0.616 | 0.347 | 8.64 | 0.694 | 0.394 | 0.108 |
| FKF | A | FKF_saz3 | 0.616 | 0.349 | 8.56 | 0.694 | 0.393 | 0.111 |
| FKF | OFF | FKF_saz1 | 0.669 | 0.321 | 8.48 | 0.654 | 0.331 | 0.072 |
| FKF | OFF | FKF_saz2 | 0.670 | 0.320 | 8.52 | 0.653 | 0.327 | 0.065 |
| FKF | OFF | FKF_saz3 | 0.670 | 0.321 | 8.46 | 0.651 | 0.326 | 0.069 |
| KFF | A | KFF_saz1 | 1.020 | 0.120 | 8.83 | 0.623 | 0.319 | 0.052 |
| KFF | A | KFF_saz2 | 1.019 | 0.121 | 8.76 | 0.620 | 0.314 | 0.053 |
| KFF | A | KFF_saz3 | 1.020 | 0.120 | 8.80 | 0.621 | 0.316 | 0.052 |
| KFF | H | KFF_saz1 | 0.608 | 0.341 | 8.56 | 0.688 | 0.380 | 0.103 |
| KFF | H | KFF_saz2 | 0.607 | 0.338 | 8.73 | 0.692 | 0.388 | 0.097 |
| KFF | H | KFF_saz3 | 0.607 | 0.340 | 8.65 | 0.690 | 0.387 | 0.101 |
| KFF | OFF | KFF_saz1 | 0.609 | 0.347 | 8.22 | 0.672 | 0.352 | 0.094 |
| KFF | OFF | KFF_saz2 | 0.610 | 0.346 | 8.23 | 0.669 | 0.345 | 0.089 |
| KFF | OFF | KFF_saz3 | 0.610 | 0.347 | 8.21 | 0.668 | 0.343 | 0.087 |


**Read of the 600-peptide term-by-term arms (registered 12 November 2026; saved-data reconstruction checked independently on 19 November 2026).** The reading note (blocks, graphs, states, labels, pools) was fixed before any quantity beyond the previously verified block values was computed; the question was posed after related arms had been seen. All 36 expected runs entered the read. The independent calculation reproduced both component graphs, cross-component pools and successors, local statistics and block comparisons from 30,654 saved frames. Spanning was checked against saved winding ranks rather than reconstructed from coordinates. [S32, S33, S68]

**Table S9-3. Largest component, spanning and inter-site distance per run (three common starts per arm; 50.5–349.5 ns unless stated).** [S32]

| Sequence | Arm | Largest component at 0 ps | Largest component, qualified association graph | Largest component, aromatic contact graph | Spanning frames (of 300) | First sampled spanning point / ns | d / nm |
|---|---|---|---|---|---|---|---|
| KWW | ON | 0.020 / 0.018 / 0.018 | 0.626 / 0.838 / 0.991 | 0.626 / 0.837 / 0.991 | 0 / 0 / 189 | none / none / 124.5 | 1.151 / 1.152 / 1.155 |
| KWW | OFF(ar) | 0.013 / 0.012 / 0.013 | 0.302 / 0.389 / 0.240 | 0.296 / 0.373 / 0.232 | 0 / 0 / 0 | none / none / none | 0.611 / 0.611 / 0.610 |
| KWW | OFF(x) | 0.022 / 0.017 / 0.025 | 0.832 / 0.944 / 0.960 | 0.832 / 0.944 / 0.960 | 0 / 0 / 0 | none / none / none | 1.153 / 1.155 / 1.154 |
| KWW | OFF | 0.015 / 0.013 / 0.012 | 0.204 / 0.284 / 0.269 | 0.177 / 0.259 / 0.240 | 0 / 0 / 0 | none / none / none | 0.604 / 0.604 / 0.605 |
| WKW | ON | 0.012 / 0.012 / 0.010 | 0.305 / 0.301 / 0.252 | 0.261 / 0.295 / 0.233 | 0 / 0 / 0 | none / none / none | 0.605 / 0.605 / 0.605 |
| WKW | OFF | 0.018 / 0.012 / 0.013 | 0.405 / 0.397 / 0.416 | 0.384 / 0.366 / 0.395 | 0 / 6 / 0 | none / 157.5 / none | 0.671 / 0.671 / 0.672 |
| WFD | ON | 0.013 / 0.008 / 0.015 | 0.715 / 0.809 / 0.889 | 0.717 / 0.812 / 0.890 | 84 / 252 / 194 | 266.5 / 96.5 / 154.5 | 1.123 / 1.124 / 1.125 |
| WFD | OFF(ar) | 0.010 / 0.010 / 0.008 | 0.473 / 0.315 / 0.444 | 0.455 / 0.311 / 0.429 | 0 / 0 / 0 | none / none / none | 0.601 / 0.601 / 0.601 |
| WFD | OFF(x) | 0.010 / 0.017 / 0.010 | 0.824 / 0.745 / 0.675 | 0.825 / 0.749 / 0.675 | 0 / 0 / 281 | none / none / 66.5 | 1.105 / 1.104 / 1.105 |
| WFD | OFF | 0.015 / 0.008 / 0.008 | 0.478 / 0.551 / 0.447 | 0.475 / 0.540 / 0.439 | 0 / 0 / 0 | none / none / none | 0.601 / 0.601 / 0.600 |
| WDF | ON | 0.013 / 0.010 / 0.010 | 0.180 / 0.245 / 0.207 | 0.179 / 0.238 / 0.202 | 0 / 0 / 0 | none / none / none | 0.595 / 0.594 / 0.595 |
| WDF | OFF | 0.013 / 0.010 / 0.013 | 0.480 / 0.250 / 0.524 | 0.459 / 0.246 / 0.510 | 0 / 0 / 0 | none / none / none | 0.624 / 0.627 / 0.625 |

"None" means that no sampled grid point up to 349.5 ns shows a spanning component; shorter episodes between grid points cannot be excluded. The first sampled spanning point does not bound the true first occurrence.

**Table S9-4. Operated arm minus unmodified arm at common starts: largest component per block, and label.** Qualified association graph; the aromatic contact graph gives the same label in every block. [S32]

| Comparison | 0.5–49.5 ns | Block 1 | Block 2 | Block 3 | Block 4 | Block 5 | Block 6 | Label over the seven blocks |
|---|---|---|---|---|---|---|---|---|
| KWW, OFF(ar) − ON | -0.14 / -0.29 / -0.32 | -0.24 / -0.46 / -0.77 | -0.22 / -0.43 / -0.77 | -0.23 / -0.58 / -0.77 | -0.22 / -0.57 / -0.76 | -0.52 / -0.34 / -0.75 | -0.52 / -0.30 / -0.69 | same sign at all starts on both graphs |
| KWW, OFF(x) − ON | +0.05 / -0.12 / -0.10 | +0.15 / +0.17 / -0.14 | +0.20 / +0.30 / -0.01 | +0.23 / +0.10 / -0.02 | +0.45 / +0.02 / -0.00 | +0.15 / +0.03 / -0.00 | +0.06 / +0.03 / -0.00 | no common sign |
| KWW, OFF − ON | -0.16 / -0.32 / -0.32 | -0.30 / -0.47 / -0.79 | -0.34 / -0.40 / -0.79 | -0.23 / -0.53 / -0.76 | -0.27 / -0.65 / -0.72 | -0.65 / -0.65 / -0.61 | -0.74 / -0.63 / -0.67 | same sign at all starts on both graphs |
| WKW, OFF − ON | +0.02 / +0.01 / +0.02 | +0.05 / +0.04 / +0.00 | +0.12 / +0.05 / +0.08 | +0.09 / +0.02 / +0.12 | +0.14 / +0.09 / +0.13 | +0.02 / +0.10 / +0.28 | +0.17 / +0.27 / +0.37 | same sign at all starts on both graphs |
| WFD, OFF(ar) − ON | -0.05 / -0.16 / -0.07 | -0.28 / -0.37 / -0.39 | -0.33 / -0.47 / -0.51 | -0.29 / -0.45 / -0.59 | -0.18 / -0.51 / -0.46 | -0.19 / -0.59 / -0.36 | -0.18 / -0.58 / -0.37 | same sign at all starts on both graphs |
| WFD, OFF(x) − ON | +0.04 / -0.04 / +0.01 | -0.04 / -0.05 / -0.11 | +0.05 / -0.15 / -0.26 | +0.38 / -0.16 / -0.41 | +0.26 / -0.16 / -0.17 | -0.01 / +0.07 / -0.17 | -0.00 / +0.07 / -0.17 | varies between blocks |
| WFD, OFF − ON | -0.03 / -0.19 / -0.02 | -0.06 / -0.37 / -0.23 | -0.02 / -0.36 / -0.35 | -0.11 / -0.23 / -0.56 | -0.23 / -0.17 / -0.51 | -0.50 / -0.23 / -0.50 | -0.50 / -0.19 / -0.50 | same sign at all starts on both graphs |
| WDF, OFF − ON | +0.02 / -0.01 / +0.00 | +0.08 / -0.02 / +0.14 | +0.23 / +0.03 / +0.18 | +0.32 / +0.03 / +0.15 | +0.32 / +0.04 / +0.27 | +0.35 / -0.06 / +0.52 | +0.50 / +0.00 / +0.64 | varies between blocks |

Three starts sharing a sign occur about one time in eight in a given direction, and one in four in either direction, when two arms are exchangeable; the seven blocks share trajectories and are not independent.

**Table S9-5. Cross-component pre-contact pool on the 0.1-ns grid (0–50 ns), per arm (three starts).** Records are pairs in different components that share an aromatic site contact at the earlier end point. [S33]

| Sequence | Arm | Pool records at 0.1-ns lag | of which dual | New cross-component links at 0.1-ns lag | Share preceded by a pre-contact, 0.1-ns lag | Share preceded by a pre-contact, 1-ns lag |
|---|---|---|---|---|---|---|
| KWW | ON | 1175 / 1053 / 1195 | 0 / 1 / 2 | 1899 / 1674 / 1880 | 0.296 / 0.315 / 0.304 | 0.060 / 0.059 / 0.060 |
| KWW | OFF(ar) | 224 / 236 / 221 | 9 / 11 / 12 | 1204 / 1253 / 1153 | 0.107 / 0.107 / 0.115 | 0.018 / 0.019 / 0.020 |
| KWW | OFF(x) | 1081 / 1152 / 994 | 0 / 0 / 2 | 1865 / 1840 / 1786 | 0.272 / 0.299 / 0.272 | 0.058 / 0.061 / 0.053 |
| KWW | OFF | 168 / 187 / 203 | 8 / 11 / 11 | 1053 / 1119 / 1175 | 0.097 / 0.107 / 0.094 | 0.014 / 0.017 / 0.016 |
| WKW | ON | 201 / 238 / 226 | 14 / 18 / 11 | 1371 / 1349 / 1365 | 0.084 / 0.099 / 0.097 | 0.016 / 0.018 / 0.016 |
| WKW | OFF | 298 / 332 / 307 | 14 / 13 / 9 | 1310 / 1304 / 1276 | 0.124 / 0.135 / 0.129 | 0.022 / 0.023 / 0.021 |
| WFD | ON | 3308 / 3583 / 3328 | 1 / 5 / 5 | 3788 / 4151 / 3832 | 0.374 / 0.358 / 0.352 | 0.094 / 0.089 / 0.085 |
| WFD | OFF(ar) | 458 / 400 / 432 | 30 / 23 / 21 | 1471 / 1363 / 1378 | 0.169 / 0.175 / 0.181 | 0.026 / 0.023 / 0.026 |
| WFD | OFF(x) | 3332 / 3166 / 3430 | 5 / 4 / 6 | 3993 / 3905 / 4106 | 0.345 / 0.346 / 0.343 | 0.081 / 0.081 / 0.086 |
| WFD | OFF | 393 / 420 / 399 | 28 / 28 / 30 | 1443 / 1396 / 1492 | 0.156 / 0.170 / 0.158 | 0.023 / 0.024 / 0.024 |
| WDF | ON | 442 / 471 / 493 | 47 / 52 / 43 | 1321 / 1315 / 1369 | 0.207 / 0.198 / 0.210 | 0.028 / 0.026 / 0.027 |
| WDF | OFF | 693 / 628 / 632 | 33 / 35 / 33 | 1604 / 1564 / 1460 | 0.225 / 0.207 / 0.219 | 0.033 / 0.029 / 0.030 |

No record of a parallel, crossed, three-edge or four-edge layout occurs in the pool in any run or time grid (108 of 108 checks), as the definition of a qualified link requires. Layout-resolved outcomes were reportable (at least 1,000 starting records in at least two starts) only for single-edge pre-contacts in the ON and OFF(x) arms of KWW and WFD; they are listed in the registered result tables. Further items of the read (size distribution of components per block, second-largest component, site-partner histograms, joint distributions of d and the two dihedrals, comparisons within common d bins) are in the registered tables and are not discussed here.

### S9.6 Shape of the largest non-spanning component (post hoc organisation-layer description)

*Status.* This readout was proposed after rendered structures of these runs had been viewed. Its reading note was fixed and locked before any shape quantity was computed (12 November 2026), and each of the two families was read once under the same lock. The numerical products were accepted with a corrected interpretation, which this section follows [S40]. It is a post hoc description on a fixed grid; it is not part of the mixed test, it does not enter the abstract, and it is not a morphology classification.

*Definitions.* On the 1-ns grid (350 frames, 0.5–349.5 ns) of each of the 36 runs of the 600-peptide term-by-term arms, the largest component of the qualified association graph is selected (ties: the component with the smallest member index). A frame is read only if this component does not span in that frame and contains n ≥ 4 molecules; when it spans, the frame is not applicable and no smaller component is chosen instead. Molecular centres are mass-weighted (massless virtual sites excluded) and weighted equally; the component is unfolded along its own links by minimum image, and the unfolding is accepted only if every link closes. From the equal-weight gyration tensor with eigenvalues λ1 ≥ λ2 ≥ λ3: Rg² = λ1 + λ2 + λ3; spatial extent = Rg/n^(1/3); κ² = (b² + 3c²/4)/Rg⁴ with b = λ1 − (λ2 + λ3)/2 and c = λ2 − λ3 (0 for an isotropic and 1 for a linear arrangement). The spatial extent is not a density, and neither number identifies branching: a planar three-armed star and the corners of a square both give κ² = 1/4. For anisotropic or porous objects the extent grows with n, so values are compared only within a predefined molecule-number interval; an interval is not a matched size (within 64–127, n can differ by nearly a factor of two).

*Coverage.* Of 12,600 frames, 11,594 are readable (6,105 of 6,300 for KWW/WKW; 5,489 of 6,300 for WFD/WDF). The other 1,006 are frames in which the selected component spans; they are not frames of zero extent. No frame was too small or failed to unfold (Table S9-6). Readable frames are frames in which the selected component does not span *in that frame*, not frames before the first spanning: from the first sampled spanning frame on, 37 frames remain readable for KWW ON start 3, 187 for WKW OFF start 2, 2 each for WFD ON starts 2 and 3, and 3 for WFD OFF(x) start 3. Among KWW and WKW the selection mainly affects KWW ON start 3 (WKW OFF start 2 loses 6 frames); among WFD and WDF it affects the three WFD ON starts and WFD OFF(x) start 3, and in the last block none of the three WFD ON starts has a readable frame. The selected component is the largest one in each frame and can change identity between adjacent frames; it is not a tracked object.

*What can be stated.*
1. *Early window* (0.5–49.5 ns; Table S9-7). In the intervals n = 16–31, 32–63 and 64–127, the median extent was higher on the side that retains the aromatic–aromatic term (ON, OFF(x)) than on the side where it is closed (OFF(ar), OFF), for KWW (smallest retaining-side cell 0.708 nm, largest closed-side cell 0.692 nm; 18 cells per side) and for WFD (0.619 and 0.612 nm). Many retaining-side cells are sparse: 16 of 18 (KWW) and 12 of 18 (WFD) hold fewer than ten readable frames; in the 64–127 interval, 2 of 6 (KWW) and 5 of 6 (WFD) hold at least ten. This is an early descriptive observation repeated in two chemical backgrounds under the same CG model. It is not an effect of the operation separated from formation history, and it is not an equilibrium morphology.
2. *Simulation time.* Within these intervals the retaining-side records occur at earlier simulation times (pooled medians of the readable frames: KWW 1.0, 3.5 and 13.5 ns against 4.5, 18.5 and 37.5 ns; WFD 1.5, 6.5 and 20.0 ns against 7.5, 18.5 and 37.5 ns). Formation history and relaxation are possible explanations; neither was measured. Simulation time is not the age of a cluster—births, mergers and relaxation were not tracked—and a comparison at equal simulation time would not be a comparison at equal age.
3. *Main window* (50.5–349.5 ns; Tables S9-8 and S9-9). No separation between arms was obtained that covers all starts and holds across molecule-number intervals. Some local range differences supported by part of the starts exist: for WFD at n = 512–600 the median κ² is 0.581 and 0.665 for ON (starts 1 and 3; 31 and 15 frames) and 0.709 and 0.858 for OFF(x) (starts 1 and 2; 208 and 102 frames), a gap of 0.043 (dimensionless); for KWW at n = 128–255 the extent of the single ON start with readable frames (0.744 nm) exceeds those of the three OFF(ar) starts (0.619–0.710 nm). These are local descriptions. They are not a test for the absence of an effect or evidence of equivalence, and no predefined threshold marks any difference as negligible.
4. *Counting.* The 18 cells per side in item 1 are six runs × three intervals, not 18 independent replicates. The mark of ten readable frames is a display flag, not a sample size or an adequacy threshold.
5. *Size.* An earlier description that the extent follows the size of the component in one family did not hold in the other and was withdrawn; that does not show that size has no effect. Sharing, local geometry, component size, spatial extent and spanning are different readouts, and no mediation among them has been established.

*Not stated from these numbers:* compact, loose, branched, fibrillar or lamellar morphology; validation of, or prediction for, an experimental morphology (the equal-weight Rg of molecular centres is not a scattering Rg, and κ² is not an imaging observable); an effect of closing a term on the extent or isotropy of aggregates; comparisons of normalised values between sequences.

**Table S9-6. Coverage of the shape readout per run (1-ns grid; 50 frames at 0.5–49.5 ns, 300 frames at 50.5–349.5 ns).** A frame is readable when the selected largest component does not span in that frame and has at least four molecules. [S40]

| Sequence | Arm | Start | Readable, 0.5–49.5 ns | Readable, 50.5–349.5 ns | Frames with a spanning largest component | First sampled spanning frame / ns | Readable frames from that frame on |
|---|---|---|---:|---:|---:|---|---:|
| KWW | ON | 1 | 50 | 300 | 0 | none | — |
| KWW | ON | 2 | 50 | 300 | 0 | none | — |
| KWW | ON | 3 | 50 | 111 | 189 | 124.5 | 37 |
| KWW | OFF(ar) | 1 | 50 | 300 | 0 | none | — |
| KWW | OFF(ar) | 2 | 50 | 300 | 0 | none | — |
| KWW | OFF(ar) | 3 | 50 | 300 | 0 | none | — |
| KWW | OFF(x) | 1 | 50 | 300 | 0 | none | — |
| KWW | OFF(x) | 2 | 50 | 300 | 0 | none | — |
| KWW | OFF(x) | 3 | 50 | 300 | 0 | none | — |
| KWW | OFF | 1 | 50 | 300 | 0 | none | — |
| KWW | OFF | 2 | 50 | 300 | 0 | none | — |
| KWW | OFF | 3 | 50 | 300 | 0 | none | — |
| WKW | ON | 1 | 50 | 300 | 0 | none | — |
| WKW | ON | 2 | 50 | 300 | 0 | none | — |
| WKW | ON | 3 | 50 | 300 | 0 | none | — |
| WKW | OFF | 1 | 50 | 300 | 0 | none | — |
| WKW | OFF | 2 | 50 | 294 | 6 | 157.5 | 187 |
| WKW | OFF | 3 | 50 | 300 | 0 | none | — |
| WFD | ON | 1 | 50 | 216 | 84 | 266.5 | 0 |
| WFD | ON | 2 | 50 | 48 | 252 | 96.5 | 2 |
| WFD | ON | 3 | 50 | 106 | 194 | 154.5 | 2 |
| WFD | OFF(ar) | 1 | 50 | 300 | 0 | none | — |
| WFD | OFF(ar) | 2 | 50 | 300 | 0 | none | — |
| WFD | OFF(ar) | 3 | 50 | 300 | 0 | none | — |
| WFD | OFF(x) | 1 | 50 | 300 | 0 | none | — |
| WFD | OFF(x) | 2 | 50 | 300 | 0 | none | — |
| WFD | OFF(x) | 3 | 50 | 19 | 281 | 66.5 | 3 |
| WFD | OFF | 1 | 50 | 300 | 0 | none | — |
| WFD | OFF | 2 | 50 | 300 | 0 | none | — |
| WFD | OFF | 3 | 50 | 300 | 0 | none | — |
| WDF | ON | 1 | 50 | 300 | 0 | none | — |
| WDF | ON | 2 | 50 | 300 | 0 | none | — |
| WDF | ON | 3 | 50 | 300 | 0 | none | — |
| WDF | OFF | 1 | 50 | 300 | 0 | none | — |
| WDF | OFF | 2 | 50 | 300 | 0 | none | — |
| WDF | OFF | 3 | 50 | 300 | 0 | none | — |

**Table S9-7. Early window (0.5–49.5 ns): spatial extent Rg/n^(1/3) (nm) / κ² of the selected component, medians over readable frames, in three predefined molecule-number intervals.** In parentheses: readable frames; median simulation time of those frames. A dash means no readable frame in that interval. [S40]

| Sequence | Arm | Start | n = 16–31 | n = 32–63 | n = 64–127 |
|---|---|---|---|---|---|
| KWW | ON | 1 | 1.177 / 0.588 (2; 1 ns) | 1.074 / 0.439 (4; 4 ns) | 0.970 / 0.696 (8; 10 ns) |
| KWW | ON | 2 | 0.831 / 0.196 (1; 1.5 ns) | 1.250 / 0.468 (1; 3.5 ns) | 1.013 / 0.271 (9; 7.5 ns) |
| KWW | ON | 3 | 0.974 / 0.374 (2; 1 ns) | 0.933 / 0.461 (3; 3.5 ns) | 1.044 / 0.543 (7; 8.5 ns) |
| KWW | OFF(ar) | 1 | 0.613 / 0.298 (7; 4.5 ns) | 0.615 / 0.292 (11; 13.5 ns) | 0.583 / 0.277 (31; 34.5 ns) |
| KWW | OFF(ar) | 2 | 0.673 / 0.391 (5; 3.5 ns) | 0.572 / 0.147 (1; 5.5 ns) | 0.591 / 0.419 (43; 28.5 ns) |
| KWW | OFF(ar) | 3 | 0.692 / 0.452 (5; 3.5 ns) | 0.555 / 0.156 (22; 18 ns) | 0.612 / 0.419 (22; 39 ns) |
| KWW | OFF(x) | 1 | 0.726 / 0.159 (1; 1.5 ns) | 1.276 / 0.698 (1; 2.5 ns) | 0.708 / 0.138 (28; 17 ns) |
| KWW | OFF(x) | 2 | 1.001 / 0.354 (1; 0.5 ns) | 1.135 / 0.501 (2; 2 ns) | 1.083 / 0.382 (2; 4 ns) |
| KWW | OFF(x) | 3 | 0.875 / 0.171 (1; 0.5 ns) | 0.933 / 0.465 (6; 4 ns) | 0.893 / 0.635 (19; 21.5 ns) |
| KWW | OFF | 1 | 0.580 / 0.316 (5; 4.5 ns) | 0.575 / 0.221 (20; 17 ns) | 0.583 / 0.292 (23; 38.5 ns) |
| KWW | OFF | 2 | 0.684 / 0.251 (5; 3.5 ns) | 0.571 / 0.280 (27; 19.5 ns) | 0.594 / 0.315 (17; 41.5 ns) |
| KWW | OFF | 3 | 0.646 / 0.411 (10; 6 ns) | 0.579 / 0.315 (26; 24 ns) | 0.651 / 0.286 (13; 42.5 ns) |
| WKW | ON | 1 | 0.561 / 0.294 (10; 7 ns) | 0.595 / 0.263 (30; 28 ns) | 0.707 / 0.517 (8; 46 ns) |
| WKW | ON | 2 | 0.582 / 0.316 (6; 5 ns) | 0.598 / 0.308 (19; 17.5 ns) | 0.618 / 0.297 (23; 38.5 ns) |
| WKW | ON | 3 | 0.570 / 0.252 (10; 6 ns) | 0.629 / 0.452 (15; 18.5 ns) | 0.561 / 0.261 (24; 38 ns) |
| WKW | OFF | 1 | 0.652 / 0.298 (6; 3 ns) | 0.607 / 0.302 (19; 15.5 ns) | 0.622 / 0.270 (25; 37.5 ns) |
| WKW | OFF | 2 | 0.683 / 0.470 (4; 3 ns) | 0.654 / 0.469 (17; 13.5 ns) | 0.615 / 0.429 (26; 35 ns) |
| WKW | OFF | 3 | 0.638 / 0.410 (6; 6 ns) | 0.597 / 0.179 (20; 19 ns) | 0.644 / 0.306 (21; 39.5 ns) |
| WFD | ON | 1 | 0.866 / 0.358 (3; 1.5 ns) | 0.981 / 0.420 (4; 6 ns) | 0.619 / 0.266 (34; 24 ns) |
| WFD | ON | 2 | 0.887 / 0.342 (3; 2.5 ns) | 0.806 / 0.393 (4; 6 ns) | 0.833 / 0.399 (7; 11.5 ns) |
| WFD | ON | 3 | 1.039 / 0.487 (1; 1.5 ns) | 0.811 / 0.340 (11; 7.5 ns) | 0.735 / 0.566 (14; 20 ns) |
| WFD | OFF(ar) | 1 | 0.460 / 0.140 (14; 11 ns) | 0.612 / 0.457 (9; 21.5 ns) | 0.536 / 0.332 (24; 38 ns) |
| WFD | OFF(ar) | 2 | 0.547 / 0.254 (5; 3.5 ns) | 0.516 / 0.171 (22; 17 ns) | 0.591 / 0.399 (22; 39 ns) |
| WFD | OFF(ar) | 3 | 0.493 / 0.211 (7; 5.5 ns) | 0.551 / 0.339 (20; 19 ns) | 0.564 / 0.260 (19; 38.5 ns) |
| WFD | OFF(x) | 1 | 0.853 / 0.373 (2; 1 ns) | 0.874 / 0.468 (6; 5 ns) | 0.721 / 0.375 (16; 16 ns) |
| WFD | OFF(x) | 2 | 0.788 / 0.424 (2; 3.5 ns) | 0.865 / 0.438 (4; 7 ns) | 0.790 / 0.304 (26; 21 ns) |
| WFD | OFF(x) | 3 | 0.781 / 0.300 (2; 2 ns) | 0.791 / 0.377 (8; 7 ns) | 0.692 / 0.435 (23; 22.5 ns) |
| WFD | OFF | 1 | 0.583 / 0.409 (11; 8.5 ns) | 0.567 / 0.357 (10; 19 ns) | 0.595 / 0.270 (23; 33.5 ns) |
| WFD | OFF | 2 | 0.476 / 0.151 (5; 5.5 ns) | 0.530 / 0.174 (24; 20 ns) | 0.584 / 0.405 (18; 41 ns) |
| WFD | OFF | 3 | 0.612 / 0.383 (5; 5.5 ns) | 0.591 / 0.426 (10; 12 ns) | 0.544 / 0.253 (12; 23 ns) |
| WDF | ON | 1 | 0.560 / 0.359 (4; 4 ns) | 0.522 / 0.279 (43; 27.5 ns) | 0.606 / 0.413 (1; 49.5 ns) |
| WDF | ON | 2 | 0.473 / 0.153 (15; 11.5 ns) | 0.504 / 0.289 (15; 26.5 ns) | 0.596 / 0.358 (16; 42 ns) |
| WDF | ON | 3 | 0.484 / 0.154 (13; 10.5 ns) | 0.519 / 0.277 (26; 30 ns) | 0.595 / 0.383 (7; 46.5 ns) |
| WDF | OFF | 1 | 0.488 / 0.157 (8; 8 ns) | 0.575 / 0.352 (21; 24.5 ns) | 0.547 / 0.279 (18; 41 ns) |
| WDF | OFF | 2 | 0.484 / 0.178 (10; 8 ns) | 0.524 / 0.302 (32; 29 ns) | 0.579 / 0.306 (5; 47.5 ns) |
| WDF | OFF | 3 | 0.612 / 0.435 (6; 6 ns) | 0.519 / 0.320 (39; 28.5 ns) | 0.611 / 0.301 (2; 47.5 ns) |

**Table S9-8. KWW and WKW, 50.5–349.5 ns: spatial extent (nm) / κ², medians over readable frames, by predefined molecule-number interval (readable frames in parentheses).** [S40]

| Sequence | Arm | Start | n = 64–127 | n = 128–255 | n = 256–511 | n = 512–600 |
|---|---|---|---|---|---|---|
| KWW | ON | 1 | — | 0.744 / 0.533 (22) | 0.790 / 0.457 (188) | 0.763 / 0.245 (90) |
| KWW | ON | 2 | — | — | 0.904 / 0.660 (116) | 0.768 / 0.222 (184) |
| KWW | ON | 3 | — | — | — | 0.884 / 0.386 (111) |
| KWW | OFF(ar) | 1 | 0.566 / 0.331 (40) | 0.710 / 0.549 (256) | 0.755 / 0.288 (4) | — |
| KWW | OFF(ar) | 2 | 0.617 / 0.437 (63) | 0.664 / 0.430 (109) | 0.905 / 0.548 (128) | — |
| KWW | OFF(ar) | 3 | 0.611 / 0.431 (19) | 0.619 / 0.421 (278) | 0.689 / 0.268 (3) | — |
| KWW | OFF(x) | 1 | — | — | 0.755 / 0.256 (157) | 0.686 / 0.323 (143) |
| KWW | OFF(x) | 2 | — | — | 0.744 / 0.248 (19) | 0.751 / 0.494 (281) |
| KWW | OFF(x) | 3 | — | — | 1.031 / 0.698 (21) | 0.935 / 0.543 (279) |
| KWW | OFF | 1 | 0.631 / 0.412 (236) | 0.752 / 0.530 (60) | 0.678 / 0.226 (4) | — |
| KWW | OFF | 2 | 0.618 / 0.311 (58) | 0.706 / 0.476 (236) | 0.754 / 0.229 (6) | — |
| KWW | OFF | 3 | 0.651 / 0.528 (99) | 0.705 / 0.350 (173) | 0.687 / 0.113 (28) | — |
| WKW | ON | 1 | 0.678 / 0.508 (31) | 0.735 / 0.549 (228) | 0.724 / 0.294 (41) | — |
| WKW | ON | 2 | 0.603 / 0.271 (43) | 0.676 / 0.507 (252) | 0.751 / 0.226 (5) | — |
| WKW | ON | 3 | 0.643 / 0.413 (89) | 0.650 / 0.346 (208) | 0.858 / 0.586 (3) | — |
| WKW | OFF | 1 | 0.675 / 0.376 (32) | 0.745 / 0.319 (106) | 0.717 / 0.206 (161) | 0.975 / 0.567 (1) |
| WKW | OFF | 2 | 0.626 / 0.437 (20) | 0.945 / 0.677 (232) | 0.919 / 0.324 (42) | — |
| WKW | OFF | 3 | 0.623 / 0.254 (64) | 0.711 / 0.314 (133) | 0.829 / 0.360 (103) | — |

**Table S9-9. WFD and WDF, 50.5–349.5 ns: spatial extent (nm) / κ², medians over readable frames, by predefined molecule-number interval (readable frames in parentheses).** [S40]

| Sequence | Arm | Start | n = 32–63 | n = 64–127 | n = 128–255 | n = 256–511 | n = 512–600 |
|---|---|---|---|---|---|---|---|
| WFD | ON | 1 | — | — | 0.834 / 0.493 (35) | 0.761 / 0.261 (150) | 0.933 / 0.581 (31) |
| WFD | ON | 2 | — | — | 0.697 / 0.389 (23) | 0.964 / 0.402 (25) | — |
| WFD | ON | 3 | — | — | 0.842 / 0.742 (8) | 0.997 / 0.663 (83) | 1.021 / 0.665 (15) |
| WFD | OFF(ar) | 1 | — | 0.526 / 0.278 (80) | 0.688 / 0.518 (92) | 0.778 / 0.278 (128) | — |
| WFD | OFF(ar) | 2 | — | 0.569 / 0.401 (22) | 0.583 / 0.284 (276) | 0.662 / 0.356 (2) | — |
| WFD | OFF(ar) | 3 | — | 0.529 / 0.213 (58) | 0.664 / 0.457 (82) | 0.810 / 0.671 (160) | — |
| WFD | OFF(x) | 1 | — | — | 0.678 / 0.296 (13) | 0.736 / 0.522 (79) | 0.932 / 0.709 (208) |
| WFD | OFF(x) | 2 | — | — | 0.781 / 0.206 (22) | 0.894 / 0.668 (176) | 1.157 / 0.858 (102) |
| WFD | OFF(x) | 3 | — | — | 0.756 / 0.555 (11) | 0.900 / 0.627 (8) | — |
| WFD | OFF | 1 | — | — | 0.674 / 0.239 (37) | 0.637 / 0.325 (263) | — |
| WFD | OFF | 2 | — | 0.577 / 0.389 (36) | 0.775 / 0.584 (55) | 0.833 / 0.637 (208) | 0.863 / 0.363 (1) |
| WFD | OFF | 3 | — | — | 0.643 / 0.304 (48) | 0.629 / 0.327 (252) | — |
| WDF | ON | 1 | 0.487 / 0.175 (14) | 0.512 / 0.249 (139) | 0.546 / 0.272 (147) | — | — |
| WDF | ON | 2 | — | 0.599 / 0.465 (155) | 0.619 / 0.442 (141) | 0.695 / 0.272 (4) | — |
| WDF | ON | 3 | — | 0.529 / 0.283 (124) | 0.594 / 0.391 (176) | — | — |
| WDF | OFF | 1 | — | 0.630 / 0.392 (22) | 0.716 / 0.464 (96) | 0.667 / 0.358 (146) | 0.746 / 0.329 (36) |
| WDF | OFF | 2 | — | 0.579 / 0.406 (49) | 0.567 / 0.263 (251) | — | — |
| WDF | OFF | 3 | — | 0.653 / 0.325 (13) | 0.617 / 0.317 (152) | 0.752 / 0.374 (66) | 0.730 / 0.183 (69) |

## S10. Representation dependence of the arrangement contrasts (post hoc integration, fixed before unblinding)

*Status.* This section collects results that had all been accepted or registered before 13 November 2026. It was assembled after those results were known and was fixed on 13 November 2026, before any array of the mixed atomistic runs or of the matched CG runs was opened. It is not a hypothesis stated before production, it adds no reading to the mixed test, and it changes none of the locked predictions or decision rules (Section S5). Its purpose is to state, before the outcome is known, what the mixed atomistic test does and does not share with the CG model that proposed its direction. Every number below is listed with its source in `tables_v0.3.1/dtable_data.tsv` and was re-read from that source by an independent reader (146 values, no mismatch). Correction of the same day (v0.3.1, still before unblinding): the caption of Table S10-1 now states the range correctly, and item 1 of S10.1 and Section S10.3 were reworded so that nothing is presupposed about the geometry of the mixed atomistic systems; no value changed, and the record fixed at 08:13 UTC is retained. All arrangement differences are oriented as the member with separated aromatic residues minus the member with adjacent ones (WKW − KWW; WDF − WFD; SWKWS − SKWWS).

### S10.1 Comparisons within one model, in which only designated terms differ

**Table S10-1. Same sequence, designated terms retained or closed: layouts of target–partner contact records (CG model, 200 peptides, lower concentration; primary window 0.5–299.5 ns, start points of 1-ns pairs).** Shares of all contact records between the designated target and its partners; mean of three boxes per batch (batch A / batch B); in parentheses, the range over the six boxes of the two batches. *Dual by the target*: both sites of the target on one site of a partner. *Dual by a partner*: both sites of a partner on one site of the target. Class sums formed here from accepted per-run counts. [S41]

| Sequence | Terms | Dual by the target | Dual by a partner | Target uses both of its sites |
|---|---|---|---|---|
| KWW | target and partners retained | 0.05 / 0.05 (0.02–0.08) | 0.04 / 0.05 (0.03–0.05) | 0.13 / 0.13 (0.11–0.15) |
| KWW | target closed, partners retained | 0.26 / 0.29 (0.24–0.31) | 0.03 / 0.02 (0.01–0.04) | 0.32 / 0.34 (0.29–0.37) |
| KWW | target retained, partners closed | 0.04 / 0.05 (0.03–0.05) | 0.25 / 0.25 (0.22–0.27) | 0.14 / 0.17 (0.13–0.17) |
| KWW | target and partners closed | 0.16 / 0.16 (0.15–0.18) | 0.16 / 0.15 (0.14–0.17) | 0.38 / 0.37 (0.33–0.40) |
| WKW | target and partners retained | 0.14 / 0.14 (0.12–0.15) | 0.15 / 0.15 (0.13–0.17) | 0.35 / 0.35 (0.31–0.39) |
| WFD | target and partners retained | 0.02 / 0.05 (0.02–0.05) | 0.02 / 0.03 (0.02–0.04) | 0.18 / 0.11 (0.10–0.22) |
| WFD | target closed, partners retained | 0.28 / 0.29 (0.27–0.30) | 0.02 / 0.01 (0.01–0.02) | 0.33 / 0.32 (0.29–0.34) |
| WFD | target retained, partners closed | 0.04 / 0.04 (0.03–0.05) | 0.24 / 0.25 (0.22–0.27) | 0.15 / 0.14 (0.10–0.17) |
| WFD | target and partners closed | 0.15 / 0.15 (0.14–0.15) | 0.15 / 0.15 (0.14–0.16) | 0.34 / 0.35 (0.32–0.36) |
| KWW with WKW (all terms retained) | WKW target in KWW background | dual by WKW 0.25 / 0.27 | dual by KWW 0.03 / 0.03 | — |
| KWW with WKW (all terms retained) | KWW target in WKW background | dual by WKW 0.24 / 0.26 | dual by KWW 0.05 / 0.05 | — |

**Table S10-2. Same sequences, designated terms retained or both closed: arrangement differences in pure CG systems of 32 peptides (primary window 0.5–299.5 ns; batch A / batch B).** Differences are oriented as the member with separated aromatic residues minus the member with adjacent ones; for WFD/WDF they are the negatives of the registered WFD − WDF values. O, shared-partner fraction; d, mean distance between the two aromatic sites of a molecule (nm). All differences listed are range-separated in their batch. [S41]

| Comparison | Condition | ΔO, terms retained | ΔO, both closed | Δd, terms retained | Δd, both closed |
|---|---|---|---|---|---|
| WKW − KWW | nominal 0.3 M | +0.218 / +0.228 | -0.019 / -0.025 | -0.55 / -0.54 | +0.061 / +0.070 |
| WKW − KWW | lower concentration | +0.242 / +0.246 | -0.020 / -0.025 | -0.53 / -0.52 | +0.064 / +0.064 |
| WDF − WFD | lower concentration | +0.229 / +0.225 | -0.013 / -0.018 | -0.51 / -0.52 | +0.027 / +0.027 |
| WDF − WFD | nominal 0.3 M | +0.189 / +0.187 | -0.017 / -0.013 | -0.54 / -0.54 | +0.028 / +0.024 |
| SWKWS − SKWWS, Martini 2.1 pentapeptides, 600 peptides, 50.5–349.5 ns; five backbone springs retained or closed (a different operation; listed separately) | lower concentration | +0.052 | -0.043 | -0.045 | +0.102 |

Within the adapted Martini 3 model these comparisons show the following.

1. *A difference in the state of the designated terms is sufficient for a directed dual contact.* With one KWW molecule closed among unmodified KWW partners, the dual contact by the closed molecule makes up 0.26/0.29 of the target–partner contact records and the reverse layout 0.03/0.02; with the partners closed and the target unmodified the shares are 0.25/0.25 and 0.04/0.05. WFD gives 0.28/0.29 against 0.02/0.01, and 0.24/0.25 against 0.04/0.04. These magnitudes are close to those of the sequence substitution with all terms retained (WKW with KWW: 0.24–0.27 against 0.03–0.05); this is a juxtaposition, not a test of equivalence. In this CG setting a pronounced asymmetry of site use can therefore be produced without changing the sequence, by changing only the state of the designated intramolecular terms of the two partners. The similar direction obtained on sequence substitution thus does not by itself identify a chemical origin. It does not follow that the CG result is an artefact.
2. *KWW with both terms closed has nearly the layout composition of unmodified WKW* (target uses both of its sites: 0.38/0.37 against 0.35/0.35; dual by the target: 0.16/0.16 against 0.14/0.14). The resemblance is one of static layout composition. It does not make WKW equivalent to KWW with closed terms, and it says nothing about keep or partner retention.
3. *In pure systems, closing both terms reverses the arrangement difference in O and reduces it about tenfold,* in both families and at both concentrations (Table S10-2). The difference does not vanish: a small, range-separated difference of opposite sign remains. The difference in mean d changes from about −0.5 nm to +0.02 to +0.07 nm.
4. *The pentapeptide row is a different operation in a different model* (five backbone springs of the Martini 2.1 encoding set to zero force constant, bonds and exclusions retained). It is listed because it is a second case in which a conformational term of an encoding reverses an arrangement difference in O; it is not evidence about the orientation terms, and partner retention keeps its ordering in both arms (R at 100 ns: −0.034 with springs, −0.045 without).

### S10.2 Juxtaposition across representations

**Table S10-3. The same arrangement differences across representations (32 peptides; primary windows; batch A / batch B).** Same orientation as Table S10-2. CG: 0.5–299.5 ns. Atomistic: 10–300 ns, trajectories projected onto the bead mapping, 0.60-nm contacts. † three-run ranges of the two sequences overlap; all other differences are range-separated. The rows differ in model, in condition where stated, and for the atomistic rows in window; they are juxtaposed, not attributed. [S41]

| Comparison | Condition | Quantity | Martini 2.1 | Adapted Martini 3, terms retained | AA-C | AA-F |
|---|---|---|---|---|---|---|
| WKW − KWW | lower concentration | O | -0.027 / -0.022 | +0.242 / +0.246 | — | — |
| WKW − KWW | nominal 0.3 M | O | — | +0.218 / +0.228 | +0.062 / +0.084 | +0.134 / +0.110 |
| WKW − KWW | lower concentration | d | +0.086 / +0.080 | -0.53 / -0.52 | — | — |
| WKW − KWW | nominal 0.3 M | d | — | -0.55 / -0.54 | -0.008† / -0.044 | -0.067 / -0.072 |
| WDF − WFD | lower concentration | O | -0.007 / -0.014 | +0.229 / +0.225 | -0.089 / -0.079 | +0.102 / +0.112 |
| WDF − WFD | nominal 0.3 M | O | — | +0.189 / +0.187 | -0.100 / -0.094 | +0.100 / +0.108 |
| WDF − WFD | lower concentration | d | +0.039 / +0.040 | -0.51 / -0.52 | +0.209 / +0.211 | +0.063 / +0.055 |
| WDF − WFD | nominal 0.3 M | d | — | -0.54 / -0.54 | +0.210 / +0.194 | +0.049 / +0.062 |

- *WKW − KWW.* ΔO has the same sign in the adapted Martini 3 model and in both force fields, and the opposite sign in Martini 2.1. The difference in mean d is an order of magnitude smaller in the atomistic models (−0.01 to −0.07 nm) than in the adapted Martini 3 model with terms retained (about −0.5 nm).
- *WDF − WFD.* The two force fields give opposite signs of ΔO: AA-F has the sign of the adapted Martini 3 model with terms retained, AA-C that of Martini 2.1. In both force fields the sign of Δd is opposite to that of the adapted Martini 3 model with terms retained.

What may not be concluded from this juxtaposition:

- that the difference between the two CG models is caused by the orientation terms. The models also differ in mapping, in other bonded terms and in nonbonded interactions, and the resemblance in sign between one model with its terms closed and the other is not an attribution;
- that agreement in the sign of ΔO between a CG model and a force field reflects a common geometric origin;
- that the atomistic and CG descriptions cannot share one. Means of d carry neither the distributions nor the geometry of the contact states, and the registered comparison of free-monomer geometry between the atomistic and CG models remains undetermined (the CG side did not pass a sampling criterion of that protocol).

### S10.3 Consequence for reading the mixed atomistic test

In the CG model a pronounced asymmetry of dual contact can be produced by the designated terms alone (S10.1). The atomistic models do not contain these CG correction terms (the SC1–BB–BB–SC1 dihedrals that are retained or closed here); they have their own torsional terms and are not the CG model with two terms removed. In the pure atomistic systems the mean d of KWW and WKW differ much less than in the CG model with the terms retained. When this comparison was fixed before unblinding, the mixed atomistic geometries were unknown and were not assumed to match the pure-system ones: conformations could change with the partner. The mixed test was therefore a test of direction, not of a presumed geometry. The later population standardization is reported in Section S15. How each original outcome is judged and worded is unchanged (Section S5; main text Section 2.6).

### S10.4 Pentapeptide elastic-bond operation: completed protocol

The spring0 comparison used the Martini 2.1 extended-chain representation of SKWWS and SWKWS. For each sequence, three independently packed systems of 600 peptides were split into an unchanged arm and a spring0 arm. The initial cubic box was 20 nm on each side and contained 723 NaCl pairs and 600 additional chloride ions for neutralization. Each arm underwent energy minimization, 0.5 ns of NVT preparation and 1 ns of NPT preparation, followed by 350 ns of production at 303 K and 1 bar. Seeds were matched within each common-start pair; different sequences were not paired by their packing indices [S56].

The sole topology modification set the force constant of five harmonic elastic bonds from 2500 kJ mol⁻¹ nm⁻² to zero. These bonds joined backbone beads at residue pairs (1,3), (2,4) and (3,5), with equilibrium lengths of 0.64 nm, and at (1,4) and (2,5), with equilibrium lengths of 0.97 nm. The bond records and equilibrium lengths were retained, as were the resulting exclusion relationships and all other effective topology terms, including ordinary backbone and side-chain bonds, ring constraints, angles, dihedrals, bead identities and charges. Thus spring0 removed these elastic restoring forces at a fixed pentapeptide representation; it did not delete the bonds or convert the chain into a tripeptide model. Analysis used the 50.5–349.5-ns primary window on a 1-ns grid and the overlapping 0.5–299.5-ns companion window. Operation responses were paired within sequence; the SWKWS-minus-SKWWS contrast was calculated separately in each arm. Changes under NPT were treated as part of the response to the model operation, rather than separated into independently identified geometry or volume effects [S56].

## S11. Scope across chain contexts: the accepted extension runs (post hoc integration, fixed before unblinding)

This section tabulates coarse-grained runs in which the aromatic cores of the main text are placed between serine residues. They were produced and read between 2 and 18 October 2026, each set under a reading note fixed before its read, and were accepted as a complete assembly of 552 runs on 18 October 2026 [S42]. Acceptance covers the identity of every run, the completeness of the assembly and the arithmetic of the readouts; it is not a statement of sampling adequacy, and none of these sets carries a passed sampling criterion. The juxtaposition across chain contexts made here is post hoc. It was added to the manuscript on 13 November 2026, before the matched CG arm and the mixed atomistic runs were unblinded, and it changes no locked prediction or decision rule.

### S11.1 What was simulated

Every run is 600 ns long. Readouts use the definitions of Section S3 on frames every 1 ns in two windows, 0.5–299.5 ns (primary) and 300.5–599.5 ns (late), 300 frames each. Both CG parameterizations were run: the adapted Martini 3 model used in the main text and the Martini 2.1 pipeline. "Low" and "high" denote boxes of 600 and 1,200 peptides. Each sequence, model and condition has two batches (A, B) of three independently prepared runs.

**Table S11-1. The ten accepted sets.** Concentrations are the range of window means over all runs of the row. [S42]

| Set | Sequences | Condition (peptides per box) | Measured peptide concentration (mM) | Runs |
|---|---|---|---|---|
| WWK tripeptide | WWK | low (600) | 141–148 | 12 |
| WWK tripeptide | WWK | high (1200) | 305–337 | 12 |
| KFF-family tetrapeptides | FFKS, FKFS, KFFS, SFFK, SFKF, SKFF | low (600) | 141–148 | 72 |
| KFF-family tetrapeptides | FFKS, FKFS, KFFS, SFFK, SFKF, SKFF | high (1200) | 305–337 | 72 |
| pentapeptides, three families | SFFKS, SFKFS, SKFFS, SKWWS, SWDFS, SWFDS, SWKWS, SWWKS | low (600) | 142–152 | 96 |
| pentapeptides, three families | SFFKS, SFKFS, SKFFS, SKWWS, SWDFS, SWFDS, SWKWS, SWWKS | high (1200) | 310–355 | 96 |
| KFF-family heptapeptides | SSFFKSS, SSFKFSS, SSKFFSS | low (600) | 146–153 | 36 |
| KFF-family heptapeptides | SSFFKSS, SSFKFSS, SSKFFSS | high (1200) | 328–363 | 36 |
| KWW-family heptapeptides | SSKWWSS, SSWKWSS, SSWWKSS | low (600) | 145–156 | 36 |
| KWW-family heptapeptides | SSKWWSS, SSWKWSS, SSWWKSS | high (1200) | 325–378 | 36 |
| WFD/WDF heptapeptides | SSWDFSS, SSWFDSS | low (600) | 146–154 | 24 |
| WFD/WDF heptapeptides | SSWDFSS, SSWFDSS | high (1200) | 326–367 | 24 |
| **Total** | | | | **552** |

A chain context is a complete condition package, not a length. Relative to a tripeptide, flanking serines move the charged termini away from the aromatic core and add backbone beads; peptides of four or more residues were built with an extended secondary-structure encoding, which at these lengths adds elastic bonds between backbone beads i and i+2 and between i and i+3 that the tripeptide topologies do not contain; in the adapted Martini 3 model the number of side-chain orientation terms grows with the number of adjacent residue pairs; and at a fixed number of molecules the mass and bead concentrations rise with length [S42]. Batches of different chain contexts are separate preparations and do not correspond to one another, so differences between rows are unpaired.

### S11.2 Arrangement contrasts of O, d and U

**Table S11-2. Arrangement contrasts by chain context.** Each entry is the difference between the two sequences of the "Contrast" column, as the mean over six runs of one minus the mean over six runs of the other. The two symbols in parentheses describe batches A and B separately: + the three runs of the first sequence all lie above the three of the second, − all below, o the two three-run ranges overlap. Contrasts are written as the 1,3 arrangement minus an adjacent arrangement, except for WFD/WDF, which keeps the direction used in the main text (WFD − WDF, adjacent minus 1,3). ‡ Low-condition tripeptide rows are recomputed, by the same rule, from the accepted per-run table of the tripeptide read; their two symbols refer to the two batches of that read, which do not correspond to A and B. † The two sequences were run in different rounds; following the accepted comparisons, each batch of three SWWKS runs is compared with all six SWKWS runs, and each batch of three WWK runs with the six WKW runs of two existing tripeptide batches, so the two symbols are not two independent repeats. Generated by `tables_v0.5/scope_table.py` from the accepted per-run tables and checked against the accepted judge tables (3,522 checks, no failure). Each of the 768 batch-level entries recomputed here (672 for the longer peptides, 96 for the low-condition tripeptides) was compared in value with at least one accepted table. The separation symbol was compared with a stored one for all 672 entries of the longer peptides and for 72 of the 96 tripeptide entries; the other 24 are the U entries of the KWW/WKW and KFF/FKF tripeptides, for which the accepted read judged O and d only and stores no separation, so their symbols are computed here from accepted per-run values. The tripeptide WKW − WWK rows are copied from the accepted table and checked against its per-run lists. [S42]

| Chain context | Condition | Contrast | Model | O, primary | O, late | d (nm), primary | d (nm), late | U, primary | U, late |
|---|---|---|---|---|---|---|---|---|---|
| tripeptide‡ | low | WKW − KWW | Martini 2.1 | -0.026 (−−) | -0.018 (−−) | +0.099 (++) | +0.099 (++) | +0.00 (oo) | +0.02 (oo) |
| tripeptide‡ | low | WKW − KWW | adapted-M3 | +0.252 (++) | +0.239 (++) | -0.544 (−−) | -0.558 (−−) | -2.14 (−−) | -2.34 (−−) |
| pentapeptide | low | SWKWS − SKWWS | Martini 2.1 | +0.055 (++) | +0.050 (++) | -0.059 (−−) | -0.044 (−−) | -0.01 (oo) | +0.06 (oo) |
| pentapeptide | low | SWKWS − SKWWS | adapted-M3 | +0.291 (++) | +0.268 (++) | -0.483 (−−) | -0.484 (−−) | -0.59 (−−) | -0.79 (−−) |
| pentapeptide | high | SWKWS − SKWWS | Martini 2.1 | +0.073 (++) | +0.064 (++) | -0.055 (−−) | -0.045 (−−) | -0.21 (−−) | -0.12 (−−) |
| pentapeptide | high | SWKWS − SKWWS | adapted-M3 | +0.297 (++) | +0.275 (++) | -0.486 (−−) | -0.489 (−−) | -0.70 (−−) | -0.93 (−−) |
| heptapeptide | low | SSWKWSS − SSKWWSS | Martini 2.1 | +0.027 (++) | +0.025 (+o) | -0.006 (oo) | +0.011 (o+) | -0.29 (−−) | -0.28 (−−) |
| heptapeptide | low | SSWKWSS − SSKWWSS | adapted-M3 | +0.326 (++) | +0.298 (++) | -0.459 (−−) | -0.461 (−−) | -0.80 (−−) | -1.01 (−−) |
| heptapeptide | high | SSWKWSS − SSKWWSS | Martini 2.1 | +0.051 (++) | +0.040 (++) | -0.041 (−−) | -0.019 (−−) | -0.45 (−−) | -0.43 (−−) |
| heptapeptide | high | SSWKWSS − SSKWWSS | adapted-M3 | +0.351 (++) | +0.318 (++) | -0.461 (−−) | -0.459 (−−) | -1.08 (−−) | -1.23 (−−) |
| tripeptide | low | WKW − WWK | Martini 2.1 | -0.063 (−−)† | -0.059 (−−)† | +0.177 (++)† | +0.178 (++)† | +0.43 (++)† | +0.62 (++)† |
| tripeptide | low | WKW − WWK | adapted-M3 | +0.260 (++)† | +0.241 (++)† | -0.538 (−−)† | -0.549 (−−)† | -2.03 (−−)† | -2.02 (−−)† |
| tripeptide | high | WKW − WWK | Martini 2.1 | -0.058 (−−)† | -0.058 (−−)† | +0.168 (++)† | +0.176 (++)† | +0.50 (++)† | +0.62 (++)† |
| tripeptide | high | WKW − WWK | adapted-M3 | +0.249 (++)† | +0.236 (++)† | -0.545 (−−)† | -0.553 (−−)† | -1.99 (−−)† | -1.97 (−−)† |
| pentapeptide | low | SWKWS − SWWKS | Martini 2.1 | +0.075 (++)† | +0.067 (++)† | -0.032 (−−)† | -0.020 (oo)† | -0.10 (oo)† | -0.05 (oo)† |
| pentapeptide | low | SWKWS − SWWKS | adapted-M3 | +0.297 (++)† | +0.277 (++)† | -0.473 (−−)† | -0.476 (−−)† | -0.52 (−−)† | -0.69 (−−)† |
| pentapeptide | high | SWKWS − SWWKS | Martini 2.1 | +0.084 (++) | +0.078 (++) | -0.044 (−−) | -0.032 (−−) | -0.26 (−−) | -0.20 (−−) |
| pentapeptide | high | SWKWS − SWWKS | adapted-M3 | +0.301 (++) | +0.279 (++) | -0.479 (−−) | -0.482 (−−) | -0.62 (−−) | -0.78 (−−) |
| heptapeptide | low | SSWKWSS − SSWWKSS | Martini 2.1 | +0.041 (++) | +0.041 (++) | -0.007 (−o) | +0.007 (oo) | -0.28 (−−) | -0.26 (−−) |
| heptapeptide | low | SSWKWSS − SSWWKSS | adapted-M3 | +0.331 (++) | +0.304 (++) | -0.450 (−−) | -0.452 (−−) | -0.77 (−−) | -0.99 (−−) |
| heptapeptide | high | SSWKWSS − SSWWKSS | Martini 2.1 | +0.061 (++) | +0.053 (++) | -0.043 (−−) | -0.021 (−−) | -0.43 (−−) | -0.42 (−−) |
| heptapeptide | high | SSWKWSS − SSWWKSS | adapted-M3 | +0.355 (++) | +0.322 (++) | -0.452 (−−) | -0.448 (−−) | -1.00 (−−) | -1.15 (−−) |
| tripeptide‡ | low | FKF − KFF | Martini 2.1 | -0.072 (−−) | -0.066 (−−) | +0.173 (++) | +0.186 (++) | +0.33 (++) | +0.56 (++) |
| tripeptide‡ | low | FKF − KFF | adapted-M3 | +0.242 (++) | +0.228 (++) | -0.400 (−−) | -0.405 (−−) | -0.16 (o−) | +0.04 (oo) |
| tetrapeptide, S at C-terminus | low | FKFS − KFFS | Martini 2.1 | -0.047 (−−) | -0.058 (−−) | +0.141 (++) | +0.161 (++) | +0.78 (++) | +0.85 (++) |
| tetrapeptide, S at C-terminus | low | FKFS − KFFS | adapted-M3 | +0.239 (++) | +0.225 (++) | -0.374 (−−) | -0.376 (−−) | +0.92 (++) | +0.99 (++) |
| tetrapeptide, S at C-terminus | high | FKFS − KFFS | Martini 2.1 | -0.047 (−−) | -0.052 (−−) | +0.137 (++) | +0.151 (++) | +0.77 (++) | +0.83 (++) |
| tetrapeptide, S at C-terminus | high | FKFS − KFFS | adapted-M3 | +0.235 (++) | +0.222 (++) | -0.374 (−−) | -0.375 (−−) | +0.84 (++) | +1.02 (++) |
| tetrapeptide, S at N-terminus | low | SFKF − SKFF | Martini 2.1 | -0.073 (−−) | -0.086 (−−) | +0.257 (++) | +0.272 (++) | +0.67 (++) | +0.81 (++) |
| tetrapeptide, S at N-terminus | low | SFKF − SKFF | adapted-M3 | +0.272 (++) | +0.257 (++) | -0.359 (−−) | -0.360 (−−) | +0.58 (++) | +0.51 (++) |
| tetrapeptide, S at N-terminus | high | SFKF − SKFF | Martini 2.1 | -0.075 (−−) | -0.086 (−−) | +0.254 (++) | +0.271 (++) | +0.67 (++) | +0.78 (++) |
| tetrapeptide, S at N-terminus | high | SFKF − SKFF | adapted-M3 | +0.262 (++) | +0.250 (++) | -0.358 (−−) | -0.357 (−−) | +0.33 (++) | +0.38 (++) |
| pentapeptide | low | SFKFS − SKFFS | Martini 2.1 | +0.025 (++) | +0.019 (++) | +0.083 (++) | +0.084 (++) | +0.99 (++) | +0.93 (++) |
| pentapeptide | low | SFKFS − SKFFS | adapted-M3 | +0.253 (++) | +0.243 (++) | -0.363 (−−) | -0.365 (−−) | +1.40 (++) | +1.28 (++) |
| pentapeptide | high | SFKFS − SKFFS | Martini 2.1 | +0.021 (++) | +0.018 (++) | +0.085 (++) | +0.087 (++) | +0.97 (++) | +1.00 (++) |
| pentapeptide | high | SFKFS − SKFFS | adapted-M3 | +0.259 (++) | +0.247 (++) | -0.363 (−−) | -0.365 (−−) | +1.15 (++) | +1.13 (++) |
| heptapeptide | low | SSFKFSS − SSKFFSS | Martini 2.1 | +0.006 (oo) | +0.001 (oo) | +0.099 (++) | +0.095 (++) | +0.27 (o+) | +0.31 (++) |
| heptapeptide | low | SSFKFSS − SSKFFSS | adapted-M3 | +0.282 (++) | +0.263 (++) | -0.356 (−−) | -0.359 (−−) | +0.27 (++) | +0.18 (++) |
| heptapeptide | high | SSFKFSS − SSKFFSS | Martini 2.1 | +0.021 (++) | +0.015 (++) | +0.083 (++) | +0.089 (++) | -0.02 (−o) | +0.09 (o+) |
| heptapeptide | high | SSFKFSS − SSKFFSS | adapted-M3 | +0.296 (++) | +0.273 (++) | -0.357 (−−) | -0.361 (−−) | +0.04 (o+) | -0.05 (−o) |
| tripeptide‡ | low | FKF − FFK | Martini 2.1 | -0.112 (−−) | -0.128 (−−) | +0.239 (++) | +0.283 (++) | +0.33 (++) | +0.20 (++) |
| tripeptide‡ | low | FKF − FFK | adapted-M3 | +0.233 (++) | +0.215 (++) | -0.383 (−−) | -0.385 (−−) | +0.66 (++) | +0.87 (++) |
| tetrapeptide, S at C-terminus | low | FKFS − FFKS | Martini 2.1 | -0.046 (−−) | -0.063 (−−) | +0.195 (++) | +0.210 (++) | +0.52 (++) | +0.50 (++) |
| tetrapeptide, S at C-terminus | low | FKFS − FFKS | adapted-M3 | +0.252 (++) | +0.226 (++) | -0.345 (−−) | -0.342 (−−) | +1.44 (++) | +1.62 (++) |
| tetrapeptide, S at C-terminus | high | FKFS − FFKS | Martini 2.1 | -0.054 (−−) | -0.059 (−−) | +0.198 (++) | +0.204 (++) | +0.55 (++) | +0.56 (++) |
| tetrapeptide, S at C-terminus | high | FKFS − FFKS | adapted-M3 | +0.243 (++) | +0.224 (++) | -0.345 (−−) | -0.343 (−−) | +1.18 (++) | +1.44 (++) |
| tetrapeptide, S at N-terminus | low | SFKF − SFFK | Martini 2.1 | -0.111 (−−) | -0.123 (−−) | +0.248 (++) | +0.273 (++) | +0.77 (++) | +0.91 (++) |
| tetrapeptide, S at N-terminus | low | SFKF − SFFK | adapted-M3 | +0.250 (++) | +0.236 (++) | -0.364 (−−) | -0.365 (−−) | +2.12 (++) | +2.05 (++) |
| tetrapeptide, S at N-terminus | high | SFKF − SFFK | Martini 2.1 | -0.111 (−−) | -0.123 (−−) | +0.248 (++) | +0.272 (++) | +0.80 (++) | +0.90 (++) |
| tetrapeptide, S at N-terminus | high | SFKF − SFFK | adapted-M3 | +0.247 (++) | +0.236 (++) | -0.365 (−−) | -0.365 (−−) | +1.63 (++) | +1.68 (++) |
| pentapeptide | low | SFKFS − SFFKS | Martini 2.1 | +0.008 (o+) | +0.002 (oo) | +0.106 (++) | +0.109 (++) | +0.79 (++) | +0.73 (++) |
| pentapeptide | low | SFKFS − SFFKS | adapted-M3 | +0.260 (++) | +0.246 (++) | -0.352 (−−) | -0.353 (−−) | +2.40 (++) | +2.40 (++) |
| pentapeptide | high | SFKFS − SFFKS | Martini 2.1 | +0.006 (+o) | +0.005 (oo) | +0.105 (++) | +0.107 (++) | +0.75 (++) | +0.81 (++) |
| pentapeptide | high | SFKFS − SFFKS | adapted-M3 | +0.266 (++) | +0.252 (++) | -0.355 (−−) | -0.355 (−−) | +1.88 (++) | +1.98 (++) |
| heptapeptide | low | SSFKFSS − SSFFKSS | Martini 2.1 | +0.017 (++) | +0.010 (+o) | +0.096 (++) | +0.098 (++) | +0.23 (o+) | +0.32 (o+) |
| heptapeptide | low | SSFKFSS − SSFFKSS | adapted-M3 | +0.299 (++) | +0.284 (++) | -0.349 (−−) | -0.352 (−−) | +0.58 (++) | +0.45 (++) |
| heptapeptide | high | SSFKFSS − SSFFKSS | Martini 2.1 | +0.025 (++) | +0.017 (+o) | +0.087 (++) | +0.094 (++) | +0.00 (oo) | +0.08 (o+) |
| heptapeptide | high | SSFKFSS − SSFFKSS | adapted-M3 | +0.310 (++) | +0.290 (++) | -0.350 (−−) | -0.353 (−−) | +0.27 (++) | +0.30 (++) |
| tripeptide‡ | low | WFD − WDF | Martini 2.1 | +0.008 (++) | +0.001 (oo) | -0.026 (−−) | -0.012 (−−) | +0.05 (oo) | -0.01 (oo) |
| tripeptide‡ | low | WFD − WDF | adapted-M3 | -0.217 (−−) | -0.183 (−−) | +0.525 (++) | +0.536 (++) | +1.83 (++) | +1.89 (++) |
| pentapeptide | low | SWFDS − SWDFS | Martini 2.1 | -0.073 (−−) | -0.067 (−−) | +0.040 (++) | +0.038 (++) | -0.80 (−−) | -0.79 (−−) |
| pentapeptide | low | SWFDS − SWDFS | adapted-M3 | -0.276 (−−) | -0.255 (−−) | +0.433 (++) | +0.434 (++) | -0.01 (oo) | +0.23 (+o) |
| pentapeptide | high | SWFDS − SWDFS | Martini 2.1 | -0.071 (−−) | -0.066 (−−) | +0.041 (++) | +0.036 (++) | -0.69 (−−) | -0.76 (−−) |
| pentapeptide | high | SWFDS − SWDFS | adapted-M3 | -0.278 (−−) | -0.257 (−−) | +0.436 (++) | +0.437 (++) | +0.20 (++) | +0.34 (++) |
| heptapeptide | low | SSWFDSS − SSWDFSS | Martini 2.1 | -0.065 (−−) | -0.060 (−−) | +0.017 (+o) | +0.009 (+o) | +0.05 (oo) | -0.02 (oo) |
| heptapeptide | low | SSWFDSS − SSWDFSS | adapted-M3 | -0.320 (−−) | -0.290 (−−) | +0.408 (++) | +0.407 (++) | +0.48 (++) | +0.68 (++) |
| heptapeptide | high | SSWFDSS − SSWDFSS | Martini 2.1 | -0.077 (−−) | -0.070 (−−) | +0.032 (++) | +0.021 (++) | +0.28 (++) | +0.26 (++) |
| heptapeptide | high | SSWFDSS − SSWDFSS | adapted-M3 | -0.341 (−−) | -0.306 (−−) | +0.410 (++) | +0.407 (++) | +0.79 (++) | +0.94 (++) |

*Reading the table.*

1. **Adapted Martini 3.** For all five contrasts, O and d have one sign in every chain context, condition, window and batch (224 batch-level cells), and in none of these cells do the three-run ranges overlap. For the KWW/WKW cores the contrast of O is +0.252 in tripeptides, +0.291 and +0.297 in pentapeptides (low, high) and +0.326 and +0.351 in heptapeptides; the contrast of d is −0.544, −0.483/−0.486 and −0.459/−0.461 nm (primary window). Against the other adjacent arrangement the tripeptide values have the same signs (WKW − WWK: O +0.260 and +0.249, d −0.538 and −0.545 nm; low, high).
2. **Martini 2.1.** The contrast of O is negative in tripeptides and tetrapeptides for the KWW/WKW and KFF/FKF cores (tripeptides −0.026, −0.072 and −0.112, and −0.063 and −0.058 for WKW − WWK; all sixteen tetrapeptide entries negative with both batches separated) and positive in pentapeptides and heptapeptides wherever the ranges separate; for the KFF/FKF cores it is small there and unresolved in several cells (for example +0.006 (oo) for SSFKFSS − SSKFFSS at the low condition). For WFD/WDF it is near zero in tripeptides (+0.008) and negative, as in the adapted Martini 3 model, in pentapeptides and heptapeptides. The contrast of d changes sign between tripeptides and pentapeptides for the KWW/WKW and WFD/WDF cores and does not for the KFF/FKF cores. Section S10.1 lists the one direct test available: with the five backbone elastic bonds of the Martini 2.1 pentapeptides set to zero, the SWKWS − SKWWS contrast of O returns to the tripeptide sign (+0.052 to −0.043).
3. **U does not follow O and d.** In the adapted Martini 3 model the excess of distinct partners of the FKF core over the KFF core is +1.40 and +1.15 in pentapeptides (low, high) and +0.27 and +0.04 in heptapeptides (primary window); at the high condition one batch overlaps in each window and the late-window value is −0.05. Over the same rows the contrasts of O and d keep sign and separation. The sequence across contexts is not monotonic (tripeptides −0.16, tetrapeptides +0.33 to +0.92, pentapeptides, heptapeptides), and against the FFK core the excess shrinks from penta- to heptapeptides but stays separated (+1.88 to +0.27 at the high condition).

### S11.3 Partner-identity retention in pentapeptides

**Table S11-3. Contrasts of partner-identity retention R (adapted Martini 3, 600 peptides).** R is the fraction of a molecule's partners at one time that are again partners after the lag; a partner that leaves and returns counts, so R is not a lifetime. Symbols as in Table S11-2; for the tripeptide reference they refer to the two tripeptide batches. The two KFF-family contrasts share the SFKFS runs. Values and per-run lists are those of the accepted retention tables; batch contrasts were recomputed from the per-run lists and agree (90 checks). [S43]

| Contrast | Window | Lag (ns) | Pentapeptides | Tripeptides (reference) |
|---|---|---|---|---|
| SWKWS − SKWWS | primary | 1 | +0.025 (++) | +0.004 (o+) |
| SWKWS − SKWWS | primary | 3 | +0.032 (++) | -0.001 (oo) |
| SWKWS − SKWWS | primary | 10 | +0.037 (++) | -0.017 (−−) |
| SWKWS − SKWWS | primary | 30 | +0.037 (++) | -0.049 (−−) |
| SWKWS − SKWWS | primary | 100 | +0.035 (++) | -0.069 (−−) |
| SWKWS − SKWWS | late | 1 | +0.014 (++) | -0.002 (oo) |
| SWKWS − SKWWS | late | 3 | +0.016 (++) | -0.009 (−o) |
| SWKWS − SKWWS | late | 10 | +0.016 (++) | -0.024 (−−) |
| SWKWS − SKWWS | late | 30 | +0.012 (+o) | -0.055 (−−) |
| SWKWS − SKWWS | late | 100 | +0.001 (oo) | -0.104 (−−) |
| SFKFS − SKFFS | primary | 1 | +0.063 (++) | +0.075 (++) |
| SFKFS − SKFFS | primary | 3 | +0.089 (++) | +0.084 (++) |
| SFKFS − SKFFS | primary | 10 | +0.128 (++) | +0.087 (++) |
| SFKFS − SKFFS | primary | 30 | +0.168 (++) | +0.088 (++) |
| SFKFS − SKFFS | primary | 100 | +0.184 (++) | +0.078 (++) |
| SFKFS − SKFFS | late | 1 | +0.038 (++) | +0.076 (++) |
| SFKFS − SKFFS | late | 3 | +0.052 (++) | +0.084 (++) |
| SFKFS − SKFFS | late | 10 | +0.077 (++) | +0.078 (++) |
| SFKFS − SKFFS | late | 30 | +0.104 (++) | +0.068 (++) |
| SFKFS − SKFFS | late | 100 | +0.126 (++) | +0.055 (++) |
| SFKFS − SFFKS | primary | 1 | +0.106 (++) | +0.096 (++) |
| SFKFS − SFFKS | primary | 3 | +0.162 (++) | +0.116 (++) |
| SFKFS − SFFKS | primary | 10 | +0.245 (++) | +0.122 (++) |
| SFKFS − SFFKS | primary | 30 | +0.303 (++) | +0.117 (++) |
| SFKFS − SFFKS | primary | 100 | +0.281 (++) | +0.097 (++) |
| SFKFS − SFFKS | late | 1 | +0.081 (++) | +0.095 (++) |
| SFKFS − SFFKS | late | 3 | +0.123 (++) | +0.114 (++) |
| SFKFS − SFFKS | late | 10 | +0.191 (++) | +0.116 (++) |
| SFKFS − SFFKS | late | 30 | +0.253 (++) | +0.096 (++) |
| SFKFS − SFFKS | late | 100 | +0.257 (++) | +0.068 (++) |

For the KWW/WKW cores the ordering of R in pentapeptides is opposite to that in tripeptides at lags of 10 ns and more in the primary window: SWKWS retains more of its partners than SKWWS (+0.035 to +0.037, both batches separated), whereas WKW retains fewer than KWW (−0.017 to −0.069, both tripeptide batches separated). In the late window the pentapeptide contrast is separated in both batches up to 10 ns, in one batch at 30 ns and in neither at 100 ns (+0.001), while the tripeptide contrast is −0.104. For the KFF/FKF cores R has the same sign in tripeptides and pentapeptides at every lag. The contrast of O therefore keeps its sign from tripeptides to pentapeptides in a case where the contrast of R does not. Retention was read in these sets for the adapted Martini 3 model only. In the Martini 2.1 pentapeptides of the backbone-spring comparison (Section S10.1) the contrast of R at 100 ns is negative with the springs retained (−0.034), so the reversal described here is a property of one model and is not a general feature of pentapeptides.

### S11.4 Matching on presented geometry

One comparison, accepted on 21 October 2026, asks whether the difference in O between a tripeptide and its pentapeptide is removed when the two are compared on a common population of presented geometry [S44]. Records of WKW and SWKWS were restricted to their common support and reweighted to a common distribution of the inter-site distance d (0.1-nm bins), and then of d together with one of the two recorded side-chain orientation angles (30° bins). The difference in O (pentapeptide minus tripeptide) is +0.062 after matching d and +0.061 after adding the angle in the adapted Martini 3 model (primary window; late window +0.057 and +0.057), and +0.061 and +0.059 with Martini 2.1 (late +0.051 and +0.050); it is positive in both batches in every case, and at least 99.96% of the records lie in the common support. This estimate weights runs and molecule-frames differently from the O of Table S11-2 and cannot be expressed as a share of that contrast. It shows that, at this resolution, the inter-site distance and one orientation angle do not remove the difference in sharing between the two chain contexts; the complete joint geometry was not examined.

### S11.5 What this section does and does not support

- It supports a statement of scope: in the adapted Martini 3 model the arrangement contrasts of O and d are not confined to tripeptides, and in the Martini 2.1 pipeline their sign depends on the chain context and, for pentapeptides, on the backbone elastic bonds.
- It supports reporting readouts separately: O and d carry into chain contexts in which the contrast of R (KWW/WKW cores, pentapeptides) or of U (KFF/FKF cores, heptapeptides) does not.
- It does not show an isolated effect of chain length, of the termini or of any single term; it does not show that either CG parameterization is closer to a real peptide; and these longer-peptide assembly comparisons have no matched atomistic assembly reference. The SWWKS free-molecule calculation of S17 samples a different population. Directed mixed contacts were not examined for any of these longer sequences.

## S12. Items pending before submission

- Complete source-level acceptance where still outstanding for the first mixed pack; Tables 3–7 are already populated. The C primary result and conditional interpretation are included in this version.
- All **[TO FILL]** and **[TO VERIFY]** entries above; all **[REF NEEDED]** citations.
- Figure 5 and schematic panel d of Figure 4; existing versions of Figures 1, 2, 3, 6 and Figure 4a–c/e–g remain in their recorded directories. New narrative panels and the three-value geometry display are planned, not rendered.
- Data and code availability; statement on automated tools.
- Final rendering and figure integration for the completed C joint outcomes, geometric standardization and direction-resolved successors; the underlying values and methods are reported in this version. The matched CG endpoint-successor counts and per-species O remain outside its scoped static recount.

## S13. Mixed test: complete readout (added in v0.5; content listed, tables to be typeset from the readout files)

The readout of the matched CG arm and of the mixed atomistic runs was written by the registered programs on 14 November 2026 and is held in two machine-readable files with their rendered tables [S45, S46]. Tables 3–7 of the main text reproduce the judged readings and the pure-system reference. The following items of the same files are the complete reported-only inventory. Contact opportunities and the four registered endpoint-successor readings are now supplied as S5-T5/T7; the other full supplementary tables remain to be assembled. None enters a primary judgment.

1. *Reported-only readings, unit by unit:* L-b, L-c, L-e and the mirror of L-a, with the three packing values of every unit (16 units each in the atomistic arm, 8 for L-e; 4 and 2 in the CG arm). In the atomistic arm L-b is unresolved in 10 of 16 units, negative (the recorded sign) in 5 and positive in 1; L-c is unresolved in 11, negative in 3 and positive in 2; L-e is unresolved in all 8; the mirror of L-a is unresolved in 9, negative in 6 and positive in 1.
2. *Contact-opportunity table:* for every run, window and pair type (K→K, K→W, W→K, W→W) the number of possible ordered pairs, contact records, contact frequency, distinct pairs that were ever in contact, and time points with contact. Every denominator used by a reading reaches the reporting line (hetero pool: 28,716–105,004 records per run and window in the atomistic arm; 13,634–17,926 in the CG arm).
3. *Endpoint successors* at 1- and 10-ns lags (one edge to WKW-dual; WKW-dual to three edges; persistence of WKW-dual), with their own start counts.
4. *O of each species* on the grid of the mixed reading (0.1 ns atomistic, 1 ns CG), which is not the 10-ps grid of the pure-system readings.
5. *Geometry of the dual contacts* (atomistic arm): histograms of ring-centre distance and inter-plane angle for both edges of every dual contact, by pair type.
6. *Cross-window table* of the labels of every reading.

The original recount did not cover items 3–5 [S47]. The four registered atomistic readings in item 3 and the contact-frequency numerators and denominators in item 2 have now been independently recomputed from the archived tables and supplied in S5-T5/T7 [S55]. Per-species O and intermolecular dual-contact geometry remain outside those checks.

## S14. WFD/WDF mixed test: matched CG and atomistic results

The design, rules and outcome tables are in main-text Section 2.7 and Methods 4.12 [S49]. The matched CG result was fixed on 15 November before atomistic scientific reading. Both atomistic batches were read together on 19 November after all 24 trajectories and their attempt histories had passed technical checks [S64, S66]. Tables S14-1/S14-2 retain the CG values. The additional atomistic tables are generated directly from the registered output, whose static counts, original endpoint matrices and derived values were independently reconstructed from stored contact keys. This covers the published contact arithmetic, not re-extraction from trajectories or a sampling-adequacy assessment.

**Table S14-1. Per-run readings of the matched CG arm.** Runs are named by composition (X08Y24 = 8 WFD + 24 WDF; X24Y08 = 24 WFD + 8 WDF) and packing; windows "main" 0.5–299.5 ns and "late" 300.5–599.5 ns. D is the number of contact records of the WFD→WDF pool; "on Trp" and "on Phe" are the two landing terms of Δ′ (they sum to Δ′); O is computed on the 1-ns grid of the mixed reading. Only Δ′ enters a label (Table 9).

| Run | Window | D (hetero pool) | Δ′ | on Trp | on Phe | O(WFD) | O(WDF) | contact frequency (WFD→WDF) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| X08Y24__p1 | main | 13,251 | +0.210 | +0.132 | +0.079 | 0.153 | 0.387 | 0.230 |
| X08Y24__p1 | late | 13,852 | +0.214 | +0.125 | +0.089 | 0.152 | 0.380 | 0.240 |
| X08Y24__p2 | main | 12,537 | +0.209 | +0.123 | +0.086 | 0.144 | 0.384 | 0.218 |
| X08Y24__p2 | late | 13,143 | +0.206 | +0.126 | +0.080 | 0.154 | 0.384 | 0.228 |
| X08Y24__p3 | main | 13,104 | +0.203 | +0.127 | +0.076 | 0.153 | 0.384 | 0.228 |
| X08Y24__p3 | late | 12,117 | +0.209 | +0.122 | +0.087 | 0.144 | 0.381 | 0.210 |
| X24Y08__p1 | main | 15,822 | +0.239 | +0.140 | +0.099 | 0.165 | 0.371 | 0.275 |
| X24Y08__p1 | late | 16,042 | +0.257 | +0.128 | +0.129 | 0.180 | 0.366 | 0.279 |
| X24Y08__p2 | main | 16,141 | +0.251 | +0.140 | +0.112 | 0.175 | 0.375 | 0.280 |
| X24Y08__p2 | late | 15,815 | +0.236 | +0.127 | +0.109 | 0.173 | 0.365 | 0.275 |
| X24Y08__p3 | main | 15,835 | +0.229 | +0.135 | +0.093 | 0.164 | 0.367 | 0.275 |
| X24Y08__p3 | late | 16,790 | +0.250 | +0.139 | +0.111 | 0.176 | 0.363 | 0.291 |

**Table S14-2. g of the hetero pool minus g of each homo pool (reported only).** g is the share of the records in which both sites of the focal molecule are used and more than one partner site is involved (classes parallel, crossed, three edges and four edges). It is the same on both sides of the hetero pool.

| Run | Window | g(hetero) − g(WDF→WDF) | g(hetero) − g(WFD→WFD) |
|---|---|---:|---:|
| X08Y24__p1 | main | −0.108 | −0.001 |
| X08Y24__p1 | late | −0.104 | −0.004 |
| X08Y24__p2 | main | −0.116 | −0.003 |
| X08Y24__p2 | late | −0.110 | −0.003 |
| X08Y24__p3 | main | −0.109 | −0.003 |
| X08Y24__p3 | late | −0.111 | +0.003 |
| X24Y08__p1 | main | −0.171 | −0.085 |
| X24Y08__p1 | late | −0.187 | −0.121 |
| X24Y08__p2 | main | −0.167 | −0.094 |
| X24Y08__p2 | late | −0.147 | −0.079 |
| X24Y08__p3 | main | −0.190 | −0.077 |
| X24Y08__p3 | late | −0.159 | −0.103 |

**Technical acceptance** [S51]. Slot level, 15 checks: hashes of the technical package equal in the record, in the completion file and on the cluster; no scientific path in the technical package; every member equal to its manifest; six planned runs and no other; every run passed the driver's MD-level check, validation and the full read; at most 8 threads; no scientific quantity read by the driver; the completing job ended with exit code 0; GPU use within its authorisation; the locks on the cluster byte-identical to the local ones. Per run, 24 checks, among them: 600 ns, 30,000,000 steps and 30,001 frames at 20 ps; production commands as given by the runner and segments joined at their checkpoints; logs without warnings or non-finite values; NVT with a fixed pair-list interval of 20 steps in command and log; concentration within 3%; one production TPR hash everywhere; the registered reader read the completed trajectory, with full receipts, no guard events and no integer mismatches; no repair of any kind. Ranges over the six runs: temperature 302.93–302.98 K, pressure 0.74–1.39 bar, box length 5.6203–5.6217 nm, peptide concentration 299.1–299.3 mM from the mean production box and 299.5–300.1 mM from the NPT volume (−0.18% to +0.02% of the target), conserved-energy drift 1.79–1.82 × 10⁻³ kJ mol⁻¹ ps⁻¹ per atom. One run consists of two segments: its first segment was stopped by a site cancellation at its own checkpoint (step 7,382,125, 147.6425 ns) and the second continued from that step. The acceptance program judges every segment but the last by the runner's own pause rule; its first version, which required a zero return code for every segment, rejected this run on that item alone, and its result is kept [S51].

**Independent recount and scope of acceptance (added in v0.6.1)** [S53]. A second program, which does not import the registered summary code, rebuilt the directed contact masks of all ordered pairs of molecules from the stored site-contact keys of the six runs. The 768 layout counts (four pair types and sixteen masks for each run and window) are identical, and the 108 derived values (nine per run and window: Δ′, its two landing terms, the two partner-type differences, the three-edge share, the two g differences and the contact frequency of the hetero pool) agree to within 5.6 × 10⁻¹⁷; the twelve values of Δ′, the 24 landing terms and the four unit labels are reproduced. On this basis the static readings were accepted with limited scope on 15 November 2026 at 13:40 UTC. The acceptance does not cover the endpoint-successor counts or the per-species O of Table S14-1; it is not a re-derivation of contacts from the trajectories; and it makes no statement about the atomistic arm. Twelve run-windows are six runs read in two windows, not twelve independent packings.

**Table S14-3. Attempts of the six restarted atomistic runs (added in v0.6.1; technical records only).** All six are runs of batch A. First attempts started on 14 November 2026 at 12:53–12:55 UTC and paused at their own checkpoints when the site cancelled the slot jobs (13:49–14:00 UTC); the continuation jobs failed at 16:41–16:43 UTC before any MD step, on a node whose GPU was not detected; the restart jobs began production at step 0 of the same production run input on 15 November at 07:49 UTC. The production files of the first attempt (13 per run) were archived whole with their sizes and digests and are not read. Only the restart attempt of each run is read. This table is generated by `tables_v0.6.1/c_aa_attempts.py` from the decision record and compared there with the table of the admission ruling; all six second attempts subsequently reached 600 ns and passed the per-attempt checks before post-reading [S52, S66].

| Force field | Composition | Packing | Slot | First attempt: job | end step | length (ns) | checkpoint SHA-256 (first 16 hex) | Failed continuation: job | Restart from step 0: job |
|---|---|---:|---|---:|---:|---:|---|---:|---:|
| AA-C | 8 WFD + 24 WDF | 3 | AA_C-D2 | 1811136 | 10,221,100 | 20.442 | a074cb5ba559b7c5 | 1812362 | 1814672 |
| AA-C | 24 WFD + 8 WDF | 3 | AA_C-D2 | 1811136 | 9,950,000 | 19.900 | 5fb15ba0177a5556 | 1812362 | 1814672 |
| AA-F | 8 WFD + 24 WDF | 2 | AA_F-D1 | 1811139 | 11,298,880 | 22.598 | fb816ac5251d490b | 1812348 | 1814670 |
| AA-F | 24 WFD + 8 WDF | 2 | AA_F-D1 | 1811139 | 11,289,920 | 22.580 | 17928ccd7f5676f3 | 1812348 | 1814670 |
| AA-F | 8 WFD + 24 WDF | 3 | AA_F-D2 | 1811140 | 6,943,520 | 13.887 | 33d79f892496748e | 1812346 | 1814668 |
| AA-F | 24 WFD + 8 WDF | 3 | AA_F-D2 | 1811140 | 7,031,680 | 14.063 | 43d1d9f63243dd89 | 1812346 | 1814668 |

### S14.4 Completed atomistic production and exposure record

All 24 planned runs reached 600 ns by 17 November 2026, and formal technical acceptance was completed on 19 November. The six restarted batch-A runs in Table S14-3 contribute only their second attempts; the archived first segments remain excluded and are not concatenated with them. The source and attempt check preceded the post-reader. Production temperatures span 303.00–303.03 K, pressures 0.59–1.78 bar, box edges 5.51–5.54 nm and peptide concentrations 312.6–318.4 mM [S66].

The post-reader dry-run completed normally in 36 s, and the full read completed normally in 884 s. All 24 outputs were bound to the intended production attempts. No atomistic scientific arrays had been generated by the production placeholder readers. Both batches were then read together at 07:15 UTC on 19 November. The matched CG result had already been fixed. Total AA production and recovery consumed 398.13 GPU hours; post-reading used 0.256 GPU hours. Recovery proceeded after the original production-hour ceiling had been lifted, while the separately authorized six-GPU-hour post-reading ceiling remained. The historical 16 November snapshot [S61] is retained as provenance, not as the current state.

### S14.5 Atomistic direction and complete registered values

Main-text Tables 10 and 11 give every unit's directional values and the four composition/window joint outcomes. The two primary-window candidate sets are {3} for 24 WFD + 8 WDF and {1,3} for 8 WFD + 24 WDF. The shifted-window sets are {2,3} and {3}, respectively. The change is in judgment completeness, not a demonstrated sign reversal with composition. A shifted-window result does not fill a primary-window unresolved cell.

The [complete atomistic tables](tables/c_aa_full_tables.md) contain 48 run-window rows of the static heterotypic layout and landing split (S14-4), 48 rows of the original reported-only contrasts (S14-5), 192 contact-opportunity rows (S14-6), 576 rows of the six original successor readings with their own starts/hits (S14-7), and 24 primary-window baseline-decomposition rows (S14-8) [S64]. X is WFD and Y is WDF throughout. Forty-eight run-windows are 24 trajectories observed in two windows, not 48 independent packings. These original six successor quantities do not substitute for the later five-outcome direction-resolved supplement.

The independent C recount reconstructed 3,072 static mask counts and 98,304 endpoint-matrix integers exactly, together with the original fractions and labels. Per-species O and intermolecular dual-contact geometry histograms are not covered by this scientific acceptance and are not added as validated numerical claims here [S64].

**Table S14-9. Pure-system primary-window reference with six runs per species equally weighted.** The mixed baseline B′ equals s(WDF)−s(WFD). Within-batch strict-dual ranges overlap in both AA-F batches, so its small negative mean difference is not a resolved opposite pure-system ordering.

| Configuration | s(WFD) | s(WDF) | q_dual(WFD) | q_dual(WDF) | g(WFD) | g(WDF) | B′ |
|---|---:|---:|---:|---:|---:|---:|---:|
| AA-C | 0.362207 | 0.277960 | 0.166458 | 0.142556 | 0.195749 | 0.135404 | −0.084247 |
| AA-F | 0.293960 | 0.390701 | 0.159658 | 0.154061 | 0.134302 | 0.236640 | +0.096741 |

All twelve AA-F primary-window mixed contrasts lie below B′. This reports the departure from a transparent numerical reference; rule 3 was specified to predict sign, not magnitude.

## S15. First mixed-pack intramolecular-geometry supplement

The first-pack supplement was specified after the KWW/WKW primary results had been seen and computed on 16 November 2026 [S54]. The primary layer uses 0.05-nm bins of the two intramolecular ring-centre distances. Support and reference weights are computed separately for each run and window by pairing each joint cell with its role-swapped cell. Both directions of the same contact receive the same weight. Main-text Methods 4.13 and the source protocol give the full procedure.

**Table S15-1. Three-stage numerical reading, primary distance layer.** Twenty-four runs per window. “Selection” is supported-unweighted minus all-pool contrast; “reweighting” is weighted minus supported-unweighted contrast. Counts describe existing runs and are not independent hypothesis tests.

| Window | Selection > 0 | Reweighting < 0 | Selection > 0 followed by reweighting < 0 | Absolute contrast smaller after reweighting |
|---|---:|---:|---:|---:|
| Primary | 23/24 | 20/24 | 19/24 | 19/24 |
| Shifted | 17/24 | 21/24 | 14/24 | 20/24 |

The signed contrast is lower in 41/48 run-windows, whereas its absolute value is lower in 39/48. These statements must not be interchanged.

**Table S15-2. Weighted contrasts by configuration and window.** Ranges are observed run values, not confidence intervals. A positive count does not imply independence between windows.

| Window | Configuration | Primary-layer weighted range | Primary-layer positive runs | Primary-layer units all positive | Sensitivity-layer units all positive |
|---|---|---|---:|---:|---:|
| Primary | AA-C | +0.016 to +0.101 | 12/12 | 4/4 | 4/4 |
| Primary | AA-F | −0.026 to +0.056 | 10/12 | 2/4 | 2/4 |
| Shifted | AA-C | −0.006 to +0.136 | 10/12 | 2/4 | 4/4 |
| Shifted | AA-F | −0.014 to +0.163 | 11/12 | 3/4 | 3/4 |

**Table S15-3. Landing-site split of the weighted contrast.** Site 1 compares WKW dual contact on KWW W2 with KWW dual contact on WKW W1; site 2 compares contact on partner W3 in both directions. The terms add to the weighted contrast within each run, but positive-sign counts do not quantify a causal contribution or prove amplitude dominance.

| Window | Configuration | Site-1 term positive | Site-1 range | Site-2 term positive | Site-2 range |
|---|---|---:|---|---:|---|
| Primary | AA-C | 11/12 | −0.014 to +0.088 | 8/12 | −0.021 to +0.060 |
| Primary | AA-F | 10/12 | −0.015 to +0.061 | 5/12 | −0.045 to +0.029 |
| Shifted | AA-C | 10/12 | −0.033 to +0.088 | 9/12 | −0.018 to +0.098 |
| Shifted | AA-F | 12/12 | +0.009 to +0.218 | 6/12 | −0.064 to +0.085 |

Full run-level values, coverage, support mass and the sensitivity layer are retained in the source `SUPPLEMENT.json` and `UNITS_TABLE.md` [S54]. The sensitivity layer uses 0.10-nm distance bins and a 45-degree intramolecular ring-plane-angle split. It changes both discretization and variables; its difference from the primary layer is not an isolated angle effect. The primary registered labels are retained alongside these supplementary descriptions. No near-zero/equivalence criterion or causal mediation fraction is defined. C application followed a separate permission recorded before its unblinding; its supplementary outcomes are reported in Section S20.

## S16. Sequence-reversal comparisons and free-CG geometry

### Design and readout

The three composition-matched pairs test sequence reversal in the existing panel. Each simulation contains one sequence throughout the box, so reversal changes the focal molecule and its entire partner population together. Within a model and condition package, the residue inventory, nominal net charge, number of aromatic residues, box population and analysis protocol are held fixed. The terminal residue environment and the intramolecular geometry can change. These comparisons therefore test the transfer of arrangement trends across chemical backgrounds, rather than isolating a target-side or a partner-side effect.

| Group | Difference reported throughout | Sequence change | Features retained | Features changed together |
|---|---|---|---|---|
| G2 | WWD − DWW | Reverse the sequence while retaining W at the middle position | Composition, nominal net charge, two adjacent aromatic residues | D moves from the N-terminal to the C-terminal position; terminal charge context, geometry and all partner sequences change |
| G3 | IYF − FYI | Reverse the sequence while retaining Y at the middle position | Composition, nominally neutral background, two adjacent aromatic residues | F and I exchange terminal positions; hydrophobic presentation, geometry and all partner sequences change |
| G5 | YWK − KWY | Reverse the sequence while retaining W at the middle position | Composition, nominal net charge, the position of W, two adjacent aromatic residues | K and Y exchange terminal positions; terminal context, geometry and all partner sequences change |

The low-condition package contains 600 peptides and the high-condition package 1200. Their reported concentration bands are approximately 138–148 and 300–324 mM, respectively. Concentration, system size, counterion content and parts of the preparation protocol vary between packages. The high/low comparison therefore describes a change of condition package rather than a concentration-only perturbation. Both packages use a primary window of 0.5–299.5 ns and a late window of 300.5–599.5 ns, sampled every 1 ns. Each window contains 300 frames. The independent unit is a run, with three runs per sequence in each of two batches.

An aromatic contact is counted when any retained side-chain site on one aromatic residue is within 0.600 nm, under the minimum-image convention, of a retained site on an aromatic residue of another peptide. Site contacts are first reduced to residue-pair contacts and then to distinct peptide partners. For each peptide, the sharing fraction O is the intersection of its two aromatic-site partner sets divided by their union. O is first averaged within a frame over peptides with a nonempty partner union and then over valid frames. The distance d is the minimum-image distance between the equal-weight centers of the two aromatic side-chain site sets. The table reports differences between six-run equal-weight means; the original batchwise range comparisons remain separate from those descriptive means. The retained site sets follow the corresponding model definitions, including the zero-mass virtual site in adapted-M3 TRP. These distances are model-site measures rather than experimental ring-center distances.

### Table S16-1. All assembly comparisons for G2, G3 and G5

O is dimensionless and d is in nm. The batch-sign column gives the signs of the two batch mean differences, not the signs of every run. “Separated” means that the three run values for one sequence lie entirely above or below the three values for its comparison sequence within that batch. The intervals are observed run ranges, not confidence intervals. Batch order is B3/B4 for the low-condition package, B2/B2′ for high-condition Martini 2.1, and B1/B2 for high-condition adapted-M3. M3-k75 denotes the adapted-M3 configuration with the designated terms retained. All values below are transcribed from the existing integration and its original result tables [S57].

| Group | Model | Package | Window | ΔO | Δd / nm | Signs of batch mean ΔO | Batchwise O range result |
|---|---|---|---|---:|---:|---|---|
| G2 | M2.1 | Low | Primary | −0.013559 | −0.030695 | − / − | Both separated |
| G2 | M2.1 | Low | Late | −0.003326 | −0.040835 | − / − | Both overlap |
| G2 | M2.1 | High | Primary | −0.006828 | −0.029092 | − / − | Both separated |
| G2 | M2.1 | High | Late | −0.000953 | −0.034907 | + / − | Both overlap |
| G2 | M3-k75 | Low | Primary | +0.010285 | +0.080466 | + / + | Both separated |
| G2 | M3-k75 | Low | Late | +0.019854 | +0.086355 | + / + | Both separated |
| G2 | M3-k75 | High | Primary | +0.009353 | +0.081124 | + / + | Both separated |
| G2 | M3-k75 | High | Late | +0.017172 | +0.088880 | + / + | Both separated |
| G3 | M2.1 | Low | Primary | −0.017811 | +0.057819 | − / − | Both separated |
| G3 | M2.1 | Low | Late | −0.020374 | +0.058221 | − / − | Both separated |
| G3 | M2.1 | High | Primary | −0.019167 | +0.056681 | − / − | Both separated |
| G3 | M2.1 | High | Late | −0.018004 | +0.057720 | − / − | Both separated |
| G3 | M3-k75 | Low | Primary | +0.005010 | +0.013848 | + / + | Both separated |
| G3 | M3-k75 | Low | Late | +0.004170 | +0.014782 | + / + | Both separated |
| G3 | M3-k75 | High | Primary | +0.004677 | +0.014498 | + / + | Both separated |
| G3 | M3-k75 | High | Late | +0.005033 | +0.014475 | + / + | Both separated |
| G5 | M2.1 | Low | Primary | +0.039631 | −0.077002 | + / + | Both separated |
| G5 | M2.1 | Low | Late | +0.046177 | −0.080798 | + / + | Both separated |
| G5 | M2.1 | High | Primary | +0.037657 | −0.073875 | + / + | Both separated |
| G5 | M2.1 | High | Late | +0.042215 | −0.073334 | + / + | Both separated |
| G5 | M3-k75 | Low | Primary | −0.001822 | −0.009811 | − / − | B3 overlaps; B4 separated |
| G5 | M3-k75 | Low | Late | +0.003298 | −0.011307 | + / + | Both separated |
| G5 | M3-k75 | High | Primary | −0.001692 | −0.009076 | − / − | Both separated |
| G5 | M3-k75 | High | Late | +0.000370 | −0.009633 | + / + | Both overlap |

G2 illustrates why the mean distance alone cannot supply a cross-sequence sharing rule. Martini 2.1 gives WWD a shorter distance and a lower sharing fraction in the primary window, whereas adapted-M3 gives it both a longer distance and a higher sharing fraction. The adapted-M3 primary-window effect is small: the low-condition batch differences are +0.0069 and +0.0137, compared with a maximum member-specific batch shift of 0.0053. These are a small, repeatable ordering within that model, not a large separation of physical behaviors.

G3 retains the distance ordering across the two models, with IYF having the larger mean distance, but reverses the sharing ordering. The adapted-M3 sharing differences are approximately 0.004–0.005. Range separation establishes the observed ordering in these runs; it does not increase its magnitude. In G5, Martini 2.1 gives YWK a sharing advantage of approximately 0.04 in both packages and windows. Adapted-M3 instead gives a small negative primary-window difference and a small positive late-window difference, with overlap in two condition–window settings (one batch in the low-condition primary window and both batches in the high-condition late window). The result limits a model-independent ranking of KWY and YWK.

The low-condition directions were exploratory observations. The high-condition analysis specified its directional expectations before reading those results, using the low-condition outcomes. The present cross-group consolidation is retrospective. Windows, condition packages and readouts from the same runs do not provide additional independent replicates.

### Table S16-2. Free-CG distance contrasts and the corresponding assembly contrasts

The same difference direction is used in both columns. The free-CG window is 50–200 ns and each free-system member has six starts. Each box contains one peptide at 303 K and 1 bar, with eight added NaCl pairs and the counterions required for neutralization. Its approximately 21 mM formal peptide number density describes one peptide in a periodic box, not an assembly experiment on a 21 mM multi-peptide solution. The assembly interval spans the four package/window values in Table S16-1, rather than an uncertainty interval.

| Group | Model | Δd in free CG / nm | Range of assembly Δd / nm | Relation of the observed mean contrasts |
|---|---|---:|---|---|
| G2 | M2.1 | −0.054262 | −0.040835 to −0.029092 | Smaller contrast magnitude in assembly |
| G2 | M3-k75 | +0.029181 | +0.080466 to +0.088880 | Larger contrast magnitude in assembly |
| G3 | M2.1 | +0.058117 | +0.056681 to +0.058221 | Similar mean contrasts |
| G3 | M3-k75 | +0.012303 | +0.013848 to +0.014782 | Similar mean contrasts, with a small positive sharing difference |
| G5 | M2.1 | −0.053858 | −0.080798 to −0.073334 | Larger shortening contrast in assembly |
| G5 | M3-k75 | −0.007452 | −0.011307 to −0.009076 | Small distance contrasts in both environments |

Free-CG geometry supplies an intramolecular reference for a specified model, while the assembly data measure geometry in a multi-peptide environment. The environment and observation window change together in this comparison. The six rows preserve the sign of the distance contrast, but neither that sign nor its free-system magnitude fixes the sharing ordering across models. These datasets provide distance and sharing comparisons; the original residue contact degree is not a shared-partner count, and the table does not supply G2/G3/G5 layout-successor or partner-retention results.


## S17. Free-AA geometry after recovery of the SWWKS original tail

### Scope and method

The SWWKS free-AA reference contains six physical trajectories in the ff19SB/OPC configuration, each run to the originally assigned 400 ns. The original s2 trajectory was completed after a preparation repair; that preparation identity remains part of its record. M2 and M3 denote two geometric projections of the same six AA trajectories, rather than different atomistic configurations or 12 independent runs. The retained analysis interval is 10–400 ns, containing 39,001 records per run. The distance summaries below use the M3 projection of the two aromatic sites.

The sampling assessment addresses four questions: whether the two three-start subsets give compatible distributions, whether each populated conformational state receives enough sustained entries, whether populations change across four time segments, and whether the populations have the prescribed block-based uncertainty. Major-state entries require arrival directly from another major partition followed by at least 0.1 ns in the destination partition. The analysis separately reports an integrated-autocorrelation-time estimate and whether it supports the prescribed block lengths. Completing the assigned trajectory and establishing sampling sufficiency are distinct outcomes [S58].

### Table S17-1. Data completeness and sampling outcomes

The S1–S4 counts refer to diagnostic quantities, not to additional runs or independent replications. PASS, FAIL and UNKNOWN are the original diagnostic outcomes.

| Assessment | Recorded result | Interpretation |
|---|---|---|
| Original SWWKS–AA-F unit | Six of six physical runs reach 400 ns; s2 completed with its preparation-repair identity retained | The missing original run has been supplied |
| Original AA102 finite-horizon delivery inventory | 102/102, comprising 101 previously delivered entries and the completed original s2 | This closes the original delivery inventory, not a sampling-sufficiency test of all 102 entries |
| Block-length calibration | Not calibrated; longest estimated IAT 54.0537 ns, from original s6 | The prescribed full blocks do not fit within the retained trajectory interval |
| S1: distribution consistency between odd- and even-indexed three-start groups | Seven UNKNOWN | Both subgroup block plans lack calibration, so the prescribed uncertainty bands cannot be formed |
| S2: exchange among major conformational states | 11 PASS and 2 FAIL among 13 quantities | The two W χ2 trans partitions receive five and two sustained entries, below the required ten |
| S3: population changes across four time segments | 5 PASS and 8 FAIL among 13 quantities | Backbone and several side-chain populations remain time dependent within the sampled interval |
| S4: uncertainty of major-state populations | Thirteen UNKNOWN | The block calibration required for this uncertainty calculation is unavailable |
| Overall sampling status | NOT_YET_SUFFICIENT | The finite-horizon empirical populations do not establish equilibrium populations |
| Formal AA–CG population comparison | UNKNOWN | Sampling qualification for the free-AA comparison is unmet; incompatibility has not been established |

The global block parameter is 270.27 ns, giving a full block length of 540.54 ns. No such block fits in a retained record, whereas the frozen rule requires at least five. The two failed W χ2 partitions have populations of 0.0955446 and 0.0686564, and both were visited by every run. Their sustained-entry counts, rather than absence of visits, determine the S2 failures. The S3 failures involve the three core φ/ψ partitions, W1 χ1, W1 χ2, W2 χ1, and the χ1 of both terminal serines. The largest first-to-last-segment population change is 0.317277 for W2 χ1. The population changes are not uniformly monotonic.

### Table S17-2. Six-start free-AA distance summaries

Distances are in nm. The full window is 10–400 ns, the early window is 10–200 ns, and the late window is 200.01–400 ns. IAT refers to the slowest estimated quantity in that run, not necessarily to the distance. Rows preserve the six original start identities.

| Start | Full-window distance | Early-window distance | Late-window distance | Maximum estimated IAT / ns | Quantity associated with that IAT |
|---|---:|---:|---:|---:|---|
| s1 | 0.687837 | 0.677036 | 0.698099 | 42.1675 | W2 χ2 |
| s2, preparation repair | 0.801268 | 0.806922 | 0.795897 | 22.7456 | W1 χ2 |
| s3 | 0.807239 | 0.830500 | 0.785140 | 27.3124 | W2 χ2 |
| s4 | 0.772047 | 0.793967 | 0.751223 | 22.9017 | Cosine of the registered backbone/side-chain angle |
| s5 | 0.763897 | 0.816384 | 0.714032 | 32.4775 | W1 χ2 |
| s6 | 0.771019 | 0.790779 | 0.752246 | 54.0537 | W1 χ2 |

The full-window run-mean ranges are 0.707687–0.832104 nm for the M2 projection and 0.687837–0.807239 nm for M3. The repaired s2 mean lies within the range of the other starts, while the longest estimated IAT belongs to s6. These observations describe the sampled free conformations of this S-flanked pentapeptide; they do not test equivalence of preparation paths. The reference supplies finite-time conformational populations and their time dependence. It does not by itself establish partner sharing, partner retention or assembly behavior. A one-peptide periodic box is not a multi-peptide solution at its formal peptide number density.


## S18. Experimental interface for the K/Y/W peptides

The experiments on KWY, YWK and KYW provide observable consequences of sequence-dependent assembly and local solvation. They constrain the physical questions that simulations can address at matched conditions. The current partner-contact analysis resolves a different object: which aromatic site of one peptide contacts which site of another peptide, and whether those contacts coexist on the same molecular pair. The interface below separates solution state, local environment and molecular-pair layout. References [3] and [4] retain the numbering of the main text. Sources and local evidence records are listed under [S59].

**Preparation in ref [4].** Standard 20 mM solutions were made in 100 mM sodium phosphate initially at pH 8, adjusted to pH 7.5 with 0.5 M HCl, heated for 5 min at 70 °C, and cooled for 1 h at 22–25 °C. The ThT assay specifies this preparation and then adds dye to a final 50 µM. NMR samples were prepared separately at 1, 20 and 50 mM in the same nominal buffer and pH, with the same heating and cooling procedure, and measured at 298.2 K. The reported isotope ratios differ between the NMR methods and individual captions, as recorded below; these preparations are not collapsed into a single solvent recipe.

### S18.1 Experimental observations and estimators

**Table S18-1. Experimental observations, simulation estimators and comparison scope.**

| Peptide and experimental measurement | Sample and measurement conditions | Reported observation | Simulation quantity that addresses the same physical question | Present comparison and missing estimator | Evidence role and supported use |
|---|---|---|---|---|---|
| KWY and YWK: ThT fluorescence [4], Fig. 2a and Source Data Fig. 2 | Standard 20 mM solutions; 50 µM ThT; excitation 440 nm, emission read at 485 nm; three replicates. The dye stock was 5 mM in 100 mM phosphate at pH 7.4 before mixing. | KWY: **322.6 ± 24.5 a.u.**; YWK: **212.2 ± 17.6 a.u.** (mean ± s.d.). KYW, measured in the same assay, was **280.6 ± 2.6 a.u.** The source interprets enhanced ThT emission as consistent with dynamic hydrophobic pockets in soluble dispersions. | A dye-binding or dye-environment calculation would address the measured signal. Peptide solvent exposure and hydrophobic-pocket occupancy can address components of its physical interpretation. | Our sharing fraction and aromatic partner counts contain no ThT molecule or fluorescence response model. The existing G5 sharing difference changes with CG configuration: the low-condition primary-window YWK−KWY difference is +0.039631 in Martini 2.1 and −0.001822 in adapted Martini 3, with the latter resolved in one batch. Neither sign constitutes a reproduction of the ThT ranking. | **Local-environment motivation.** The assay establishes a sequence-dependent dye response. It does not measure the fraction of shared partners, the number of concurrent site contacts, or a unique secondary structure. |
| KWY and YWK: intrinsic fluorescence [4], Fig. 2c and Supplementary Figs. 27 and 30 | Fig. 2c: standard 20 mM solutions; emission spectra discussed at 280-nm excitation. The concentration series used 2, 5, 10, 15 and 20 mM peptide; Fig. S30 states 100 mM phosphate, pH 7.5, excitation 280 nm and emission 357 nm. Its assay-specific methods instead state initial preparation at pH 8; the adjustment for this series is unresolved. | Across the six K/Y/W isomers, emission maxima span **357–370 nm**. The reported extremes are WKY and WYK, not KWY and YWK. YWK is among the sequences with a prominent **318-nm excitation band**. Increasing peptide concentration produces progressive Trp quenching. A numerical KWY−YWK peak-position difference is not extracted here. | Trp solvent exposure, water contacts, local electrostatics and an appropriate photophysical forward model can address the local environment. The emission spectrum depends on the chromophore and its surroundings, rather than on a contact count alone. | No KWY/YWK fluorescence estimator or accepted Trp–water contact comparison is supplied by the existing G5 readout used here. Ref [4]'s own atomistic SASA values are simulated quantities, listed separately below. | **Local physical constraint.** The spectra identify a measurable consequence of sequence-dependent Trp environments. They provide a target for an observable-specific comparison, rather than a measurement of contact-layout direction. |
| KWY, YWK and KYW: concentration-dependent proton NMR [4], Figs. 1f,g and 2d,e; Supplementary Figs. 17, 28 and 29 | Peptide concentrations **1, 20 and 50 mM**; nominal 100 mM sodium phosphate, pH 7.5; separate NMR preparation and 298.2-K measurement. Methods specify 90:10 H₂O/D₂O, whereas Fig. 1g and Fig. S28 specify 99:1 D₂O/H₂O. | The K/Y/W isomers retain unbroadened signals up to 50 mM and show sequence- and concentration-dependent chemical shifts. The source discusses predominantly upfield changes around Trp for KWY and mixed shifts for YWK. KYW shows no line broadening or signal loss across this concentration series. No numerical KWY−YWK shift difference is introduced here. | Atomistic chemical-shift estimators, hydration and hydrogen-bond statistics could be compared to the corresponding nuclei under the specified solvent, protonation and ion conditions. | The CG site-contact definition omits explicit directional hydrogen bonds and electronic shielding. No corresponding chemical-shift calculation is present in the materials used for this table. An unbroadened spectrum is compatible with small, rapidly exchanging soluble assemblies; it is not evidence of zero intermolecular contact. | **State and local physical constraints.** These data constrain solubility, mobility and nuclear environments. Assigning a unique pair layout from the shifts would require additional discriminating evidence. |
| KWY and YWK: water correlations in NOESY [4], Supplementary Fig. 32 | **20 mM** peptide. The Fig. S32 caption specifies “99/1 H₂O/” without completing the solvent name. The general NMR method gives 100 mM phosphate at pH 7.5 and 298.2 K; the assay-specific isotope composition remains unresolved. | The source reports enhanced water correlations at the **Trp proton labels W2 and W1** for YWK and WYK. W1/W2 are proton assignments, not the positions of two Trp residues. KWY is included in the spectra, but no quantitative KWY−YWK water-correlation ratio is reported in this table. | Atomistic proton–water distance distributions and an NMR-specific treatment of cross-relaxation/exchange would address the observable. Trp–water contacts are a simpler hydration descriptor, not a direct NOESY-intensity prediction. | Existing G5 partner sets include peptide aromatic sites, not water. A water-contact readout would therefore be an additional trajectory analysis. Separate water correlations do not identify two peptide-site contacts occurring simultaneously on one external peptide. | **Local hydration constraint.** This provides an experimental question for the hydration layer. It does not validate the core mixed KWW/WKW or WFD/WDF joint contact event. |
| KWY, YWK and KYW: DOSY [4], Supplementary Fig. 31 | **1, 20 and 50 mM** peptide; 100 mM phosphate, pH 7.5. The Fig. S31 caption specifies 99:1 H₂O/D₂O; methods specify 90:10. NMR temperature 298.2 K. | Approximate figure-read diffusion coefficients, in **10⁻¹⁰ m² s⁻¹**, are KWY **3.85 / 3.60 / 3.40**, YWK **2.83 / 2.73 / 2.55**, and KYW **2.85 / 2.69 / 2.54**, in concentration order. The source combines the peptide-to-water diffusion ratio with unbroadened spectra to discuss small soluble aggregates. | Translational self-diffusion, treated with appropriate finite-size, solvent-viscosity and sampling corrections, addresses the transport measurement. Aggregate-size distributions provide structural context. | No matched KWY/YWK diffusion estimate is supplied by the present G5 analysis. Partner-identity retention at a fixed lag measures retention of a contact list, not centre-of-mass translation, and cannot be converted into a DOSY coefficient or FRAP recovery. | **Solution-state and transport constraints.** Concentration-dependent diffusion supplies a route to testing the simulated state, separately from partner sharing and layout. |
| K/Y/W isomers, including KWY, YWK and KYW: solution appearance and microscopy [4], Fig. 1b and text accompanying Fig. 2c | Standard **20 mM** solutions in phosphate at pH 7.5 after the stated heating/cooling. Fig. 1b directly illustrates KYW. The observation age beyond preparation is not specified. | KYW retains the appearance of a clear solution. The six-isomer 20 mM ensembles show no evidence of bulk phase separation by optical microscopy. This observation coexists with the NMR and DOSY evidence for dynamic soluble assemblies. | Spatial density, aggregate-size distributions and coexistence behaviour under matched preparation would address the solution state. A large fraction of molecules having at least one contact does not by itself identify a macroscopic phase. | Our existing K/Y/W CG boxes contain **600 peptides at 303 K**, with NaCl and charge-neutralising counterions. Their measured concentrations across the low-condition panel are **137.8–140.9 mM** in Martini 2.1 and **141.2–148.0 mM** in adapted Martini 3. They neither match 20 mM nor contain the experimental phosphate medium or heating/cooling history. | **State constraint and condition mismatch.** The experiments establish the state in which a local-observable comparison should be made. The current concentration and ion differences prevent a direct agreement test. |
| KYW: macroscopic hydrogel [3], main-text sample preparation and experimental results | **30 mM** peptide in water; sonication and vortexing; pH brought to **7.2 ± 0.1** by dropwise 0.25 M NaOH; characterised **at least 24 h** after preparation. This is the gel-preparation protocol, not the 10 mM scattering/NMR protocol. | KYW is reported among the translucent self-supporting hydrogels. Supplementary Fig. 22 is labelled as TEM images of KYW gel. | Gelation requires a connected material with an appropriate mechanical response. Simulated finite aggregates, molecular contact networks or periodic spanning states describe selected structural aspects, not the macroscopic mechanical measurement. | The existing KYW CG entries provide aromatic sharing and intramolecular site-distance summaries. They do not supply a matched rheological or gelation estimator. KYW is retained here as a literature and condition example, not retroactively added to the historical formal sequence-pair tests. | **Preparation-dependent state constraint.** The hydrogel in [3] and clear buffered solution in [4] concern different concentration, ion, preparation and observation-time packages. Their difference cannot be assigned to phosphate alone. |
| KYW: DOSY and DLS [3], Table 1 and Supplementary Figs. 12 and 26 | Separate **10 mM** samples, diluted from the general preparation. DOSY used D₂O/NaOD, pH 7, **298 K**. DLS used 10 mM peptide at pH 7 and **25 °C**, explicitly below the critical gelation concentration; cumulant analysis of light scattering was used. | DOSY: **3.7 × 10⁻¹⁰ m² s⁻¹**. DLS: reported hydrodynamic radius **1.59 ± 0.086 µm**. These are different measurements on dilute preparations, not dimensions of the 30 mM gel. | A diffusion estimator can address DOSY. DLS requires a scattering/transport model and the measurement's weighting, rather than the equal-weight geometric radius of the largest simulated cluster. | No matched KYW diffusion or intensity-weighted hydrodynamic-radius estimator is present in the current analysis. The two reported sizes/transport descriptions should not be collapsed into a single representative aggregate size. | **Observable-definition constraint.** Each measurement requires its own estimator and sample specification before comparison. |
| KWY, YWK and KYW: particles obtained during drying [4], Fig. 4 and Extended Data Fig. 4 | Standard **20 mM** solutions deposited as **5 µL** drops on glass and evaporated at **22–25 °C**, approximately **40–50% relative humidity**; final residues examined after about **30 min**. TEM of KWY used glutaraldehyde-crosslinked particles. | The K/Y/W isomers yield particulate structures after evaporation. The source reports a porous spherical structure for crosslinked KWY particles. These are drying products, distinct from the initial soluble dispersions. | A solvent-loss calculation with evolving concentration, interfaces and the relevant preparation would address drying-induced assembly. | Our constant-composition, periodic NPT simulations do not reproduce solvent removal, a drying interface or crosslinking. Their contact layouts and cluster shapes are not predictions of the dried particle morphology or encapsulation performance. | **Application motivation.** Drying demonstrates a material consequence worth explaining, but is not a morphology validation for the current solution simulations. |

### S18.2 Relation to the current atomistic evidence

Ref [4] also reports its own atomistic simulations at approximately 200 mM: 60 peptides, OPLS-AA/L with TIP3P water, neutralising Cl⁻ and no added salt, at 298 K. These simulations differ from both its solution experiments and our CG configurations. For KWY and YWK, the published mean total SASA of all 60 Trp side chains is **55.88 and 56.82 nm²**, respectively. The three run values are **52.33, 53.36 and 61.95 nm²** for KWY and **58.33, 52.94 and 59.19 nm²** for YWK. Their ranges overlap. These values are simulation outputs rather than experimental hydration measurements, and do not establish a resolved SASA ordering for this pair. The source's 0.14-nm-probe SASA and explicit hydrogen-bond analyses suggest possible observable-specific comparisons; they contain no published molecular-pair contact keys or concurrent two-site layouts.

The present interface reaches solution-state and local-environment constraints. A test of directional dual contact would additionally need to distinguish the two edges on the **same molecular pair at the same time**, or use a validated forward model that separates concurrent layouts from competing arrangements. Two marginal contacts can each occur frequently while never coexisting. Neither the bulk fluorescence responses nor the cited water NOESY correlations identify that joint event. These K/Y/W observations therefore do not serve as measurements of mixed KWW/WKW or WFD/WDF contacts.


## S19. Direction-resolved strict-dual endpoint successors

This supplement compares the later states of the two strict-dual directions in both mixed atomistic packages. X=KWW and Y=WKW in the first package; X=WFD and Y=WDF in C. With X as rows and Y as columns, Y-dual starts are {3,12} and X-dual starts {5,10}, each with exactly two site-contact edges. The existing 16-by-16 transition matrix of the X→Y pool is used once, preserving both molecular identities between endpoints. The reciprocal table is a role-exchange check, not additional observations [S60, S67].

For either starting direction, endpoint masks are assigned to five mutually exclusive outcomes: the same strict-dual direction; the reverse direction; both molecules using both sites; one edge; or no aromatic contact. Both-multisite masks are {6,9,7,11,13,14,15}, single-edge masks are {1,2,4,8}, and no contact is {0}. The same/reverse strict-dual sets exchange with the starting direction. Within same-direction retention, unchanged versus switched landing site is T[3,3]+T[12,12] versus T[3,12]+T[12,3] for Y-dual, and T[5,5]+T[10,10] versus T[5,10]+T[10,5] for X-dual.

Every outcome and landing-site fraction is divided by all starting records of its own direction, retaining endpoint no-contact records. The two directions need not have equal denominators. Both endpoints lie within 10–300 ns or 310–600 ns on the 0.1-ns grid: 2,891 earlier times at 1 ns and 2,801 at 10 ns. Zero starts give NA, whereas zero hits with a positive denominator give zero. No static-contact threshold, new direction label, significance test or equivalence criterion is applied. A direction difference is defined only when both starting denominators are positive. Counts are not pooled across runs.

The [complete direction-resolved tables](tables/strict_dual_successors.md) contain 384 direction-specific rows (two packages × 24 runs × two windows × two lags × two start directions) and 64 group rows that preserve the three packing differences for each of the five destinations. Each row reports the starting counts as well as proportions, and the same-site and switched-site contributions use the same full starting denominator. All planned runs were included. The five shares sum to one, the two landing shares sum to same-direction retention, and the five direction differences sum to zero; these are composition identities rather than independent findings.

The definition was written and accepted on 16 November before C's primary readout. Implementation, execution permission and both package calculations occurred on 19 November after that readout. Each package was computed once, with unchanged masks, windows, lags and denominator rules. The first package is an exploratory supplement; C applies the earlier definition to a second sequence pair but is not a blind prediction. Before execution, source bindings and the original package gates were checked. After execution, a separate direct-integer calculation reproduced the results, the original four/six successor quantities and the role and partition identities [S67].

The C AA-F panel in main-text Table 15 reports every composition, batch and window rather than selecting one retention contrast. Its static primary-window direction is positive in all twelve runs, while the conditional retention differences depend on lag and window. The starting populations differ in geometry, receiving-site composition and previous contact history, especially where W and F are distinct. Neither those contrasts nor later no-contact outcomes establish a causal effect of adopting a direction, an uninterrupted residence time or a continuous rearrangement path.


## S20. WFD/WDF intramolecular-geometry supplement

The C application permission was fixed on 16 November at 08:47 UTC using the same algorithm and parameters as the first-pack supplement, before C's main scientific readout on 19 November. The application ran after that readout, at 07:23 UTC. This is a pre-specified descriptive application without a recorded direction prediction. Original main-test labels remain unchanged [S65].

The [complete geometry tables](tables/c_geometry_tables.md) give both discretizations, all 32 unit descriptions and all 96 run-window-layer records with coverage and balance. In the primary 0.05-nm distance layer, every run-window reaches the reporting conditions. For AA-F all weighted contrasts are positive in both windows; three of the four primary-window units increase in all three packings relative to the supported-unweighted contrast. AA-C's four primary-window supported pools have mixed signs; after weighting the WDF-rich batch-A unit becomes all positive and the other three remain mixed. In the shifted window the WFD-rich batch-B AA-C unit remains all negative. The primary-window loss of all-negative units therefore does not extend to every window.

In the combined 0.10-nm-distance/45-degree-angle layer, 13 of the 24 AA-C run-windows fail the weighted-distance balance condition. This leaves all four primary-window units and three of four shifted-window units unreportable. These failures are listed alongside the numerical values; they do not support a sign judgment. AA-F remains reportable in this sensitivity layer.

Reported ring-centre means are weighted by observed heterotypic contact records. They are not equal-weight means over all molecules or isolated-molecule ensembles. The source-binding and saved-cell-to-summary calculations were independently checked: 96 row summaries, 192 weighted directional proportions and 32 unit descriptions agree within floating-point summation error. The review did not re-extract geometry, reconstruct distance bins or infer a causal contribution of geometry. Selection into support and reweighting within support remain separate operations, and no near-zero equivalence criterion is introduced.

## S21. WFD-component distance intervention

Twenty-four 600-ns trajectories comprise AA-C and AA-F, each with six paired near/separated starts in the 24 WFD + 8 WDF composition. The operation and inference are specified in Methods 4.18. Every WFD molecule receives the bias, WDF receives none; the measured effect includes the response of the whole environment. The primary static pool is 10.0–299.0 ns, the shifted pool 310.0–599.0 ns, each with 2,891 times. Arm values and intervals are listed independently of the geometry gate [S69].

**Table S21-1. Primary arm means and paired responses.** Individual 95% intervals; six starts per configuration.

| Configuration | Near Δ′ [interval] | Separated Δ′ [interval] | Paired near−separated τ [interval] | Negative paired starts |
|---|---|---|---|---:|
| AA-C | −0.0958 [−0.1356, −0.0559] | +0.0387 [+0.0022, +0.0753] | −0.1345 [−0.2006, −0.0684] | 6/6 |
| AA-F | −0.0638 [−0.1037, −0.0240] | +0.1564 [+0.1349, +0.1780] | −0.2203 [−0.2735, −0.1670] | 6/6 |

**Table S21-2. Configuration contrast G and the two absolute-gap conditions.** G is AA-F minus AA-C; G(U)=+0.1211 [0.0656, 0.1766]. Reduction requires upper(H)<0 and lower(J)>0. A G interval containing zero does not establish equality.

| Arm | G [interval] | H=G−G(U) [interval] | J=G+G(U) [interval] | Reduction criterion |
|---|---|---|---|---|
| Near | +0.0319 [−0.0169, +0.0808] | −0.0892 [−0.1727, −0.0057] | +0.1530 [+0.0907, +0.2154] | met |
| Separated | +0.1177 [+0.0797, +0.1557] | −0.0034 [−0.0655, +0.0587] | +0.2388 [+0.1668, +0.3108] | not met |

**Table S21-3. Primary WFD distance comparability.** Configuration mean difference and histogram overlap; the criteria are absolute difference ≤0.02 nm and overlap ≥0.85. Every run additionally meets the ≤1% severe-excursion condition.

| Arm | All WFD molecule-frames: difference (nm) | Overlap | Heterotypic contact records: difference (nm) | Overlap |
|---|---:|---:|---:|---:|
| Near | −0.00162 | 0.9169 | +0.00033 | 0.9218 |
| Separated | +0.02340 | 0.8676 | +0.02977 | 0.8298 |

Near populations satisfy the gate in all four registered windows. Separated populations stay within their requested range but fail comparability between configurations. WDF geometry and all other coordinates remain unconstrained. Γ=τ(AA-F)−τ(AA-C) is −0.0858 [−0.1598, −0.0118] in the primary window and −0.0913 [−0.1819, −0.0007] in the shifted window; it is a report-only comparison of actual bias responses.

**Table S21-4. Two equivalent static bookkeepings, with both windows retained.** Near-minus-separated differences of six run-level proportions. M is the combined parallel/crossed/three-edge/four-edge share. Rounding can produce a final-digit difference between displayed sums.

| Quantity | AA-C primary | AA-F primary | AA-C shifted | AA-F shifted |
|---|---:|---:|---:|---:|
| WFD strict dual | +0.1101 | +0.1388 | +0.1011 | +0.1122 |
| WDF strict dual | −0.0244 | −0.0815 | −0.0255 | −0.1058 |
| M | −0.0037 | +0.1065 | +0.0070 | +0.0731 |
| WFD total two-site use | +0.1064 | +0.2452 | +0.1081 | +0.1853 |
| WDF total two-site use | −0.0281 | +0.0250 | −0.0185 | −0.0327 |

**Table S21-5. Synchronous deletion of one time block: range of six-start mean τ.** Each proportion is reconstructed from retained integer counts. Blocks and windows are not independent replicates.

| Window | AA-C | AA-F |
|---|---|---|
| Primary | −0.1376 to −0.1319 | −0.2275 to −0.2114 |
| Shifted | −0.1328 to −0.1219 | −0.2260 to −0.2148 |

All primary-window paired starts remain negative under these deletions. Shifted AA-C start A p1 has full-window τ=+0.0048, compared with −0.1248 in the primary window. This diagnostic bounds sensitivity to these deletions, not equilibration or sampling error.

Complete accepted per-run direction, geometry, seven-class/time and companion tables remain at the source: [primary and window results](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/RESULTS.md), [distance-resolved results](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/DISTANCE_RESOLVED.md), [two bookkeepings](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/time/SIDES_TWO_BOOKKEEPINGS.txt), and [Γ with WDF companion geometry](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/gamma/GAMMA.md). Primary recount began at stored site-contact keys; geometry, blocks and distance-cell arithmetic were checked from their saved inputs rather than independently re-extracted from coordinates [S69].

## S22. State-conditioned accuracy and temporal/composition transfer

The [complete English D1 tables](tables/state_prediction_full.md) retain all eight configuration–arm–window groups, both observed targets, all four predictors, six-run error ranges and RMSEs, and every individual error with counts and coverage. Main-text Table 13 selects the reference-supported primary target consistently for all predictors. The prediction is contact-conditioned: the registered calculation uses the realized biased-arm population, whereas the designed-range mean uses the design interval alone. The latter's selection for emphasis and the accuracy comparison are post hoc. Cells supported by 200 records in each parent are computable cells, not independent samples [S70].

**Table S22-1. Shifted-window RMSE on the same supported target.** Row order follows the main-text primary table.

| Configuration and arm | Own parent | Six-parent constant | Designed-range mean | Registered conditional |
|---|---:|---:|---:|---:|
| AA-C, near | 0.0621 | 0.0363 | 0.0378 | 0.0366 |
| AA-C, separated | 0.1316 | 0.1268 | 0.0711 | 0.0839 |
| AA-F, near | 0.0838 | 0.0829 | 0.0419 | 0.0432 |
| AA-F, separated | 0.1470 | 0.1461 | 0.0600 | 0.0478 |

The temporal analysis fixes the source to the natural WFD-rich primary window. It retains changes in support separately from response-table and population changes. All signed errors below are observed minus predicted, on the intersection of the primary and shifted reference supports [S71].

**Table S22-2. Shifted biased-arm mean errors from fixed-primary and shifted references.** Parentheses are the minimum and maximum among six runs, not intervals.

| Configuration and arm | Fixed primary relation | Shifted relation | Reference-response term in prediction change |
|---|---|---|---:|
| AA-C, near | +0.0121 (−0.0210, +0.0846) | +0.0094 (−0.0225, +0.0848) | +0.0028 |
| AA-C, separated | +0.0126 (−0.0450, +0.0836) | +0.0748 (+0.0193, +0.1479) | −0.0622 |
| AA-F, near | +0.0043 (−0.0631, +0.0490) | −0.0258 (−0.0894, +0.0199) | +0.0301 |
| AA-F, separated | −0.0184 (−0.0506, +0.0356) | +0.0371 (+0.0064, +0.0886) | −0.0555 |

The reference-response term changes the prediction, hence has the opposite sign to its contribution to observed-minus-predicted error. It is an arithmetic replacement term, not a mechanistic fraction. AA-C's separated shifted pool is additionally sensitive to source support; the fine-cell predictor covers 81.1–88.3% of its contact records. Individual errors can be large even when the group mean is small.

**Table S22-3. Transfer to the independently packed 8 WFD + 24 WDF composition.** Source: natural 24 WFD + 8 WDF, primary window. The fixed-relation error uses its supported target; the constant error uses the whole-pool target. These columns are not a same-support accuracy ranking.

| Configuration | Target window | Fixed-relation error: mean (range) | Six-parent primary constant: mean error | Fixed-source coverage: mean |
|---|---|---|---:|---:|
| AA-C | Primary | +0.0138 (−0.0393, +0.0904) | +0.0097 | 0.9974 |
| AA-C | Shifted | +0.0134 (−0.0192, +0.0431) | +0.0147 | 0.9976 |
| AA-F | Primary | +0.0253 (+0.0075, +0.0663) | +0.0053 | 0.9964 |
| AA-F | Shifted | +0.0189 (−0.0032, +0.0381) | +0.0033 | 0.9976 |

The [complete temporal/composition report](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/STATE_TRANSFER_20261124/RUN_D2_20261124/FIXED_RELATION.md) and [all run-level values and decompositions](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/STATE_TRANSFER_20261124/RUN_D2_20261124/FIXED_RELATION.json) retain fixed-source and own-window supports, the later natural-parent comparison, four-term forecast changes, and within-parent common-cell/new-cell/disappearing-cell contributions. No missing response is set to zero. D1 and D2 use already exposed results and assign no new primary labels or equivalence decisions.

## S23. KWW/WKW state-conditioned observations

The [complete English state tables](tables/second_pair_state_full.md) report all seven classes, M, total use on each species and Δ, for the full pool and three bands in both configurations, both compositions and both windows. They include six-run means/ranges, positive/negative counts for the short-minus-intermediate contrast, coverage, and every run's four populations and outside-band record count. The source field `delta_prime` denotes WKW strict dual minus KWW strict dual; it is written as Δ in this manuscript to retain the existing pair-specific notation [S72].

KWW ring-centre bands are [0.50,0.65), [0.85,1.00) and [1.05,1.20) nm. Geometry was inspected before these bands were fixed, and directions were then read; the previous whole-pool mixed results were already known. Band occupancy reaches 200 records in every run-window-band. The union covers 40.81–80.03% of contact records; band values do not replace the complete pool. The [geometry output](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/STATE_TRANSFER_20261124/RUN_D3A_20261124/GEOMETRY.json) retains both species' populations and angle composition.

All 24 primary short-minus-intermediate direction contrasts are negative. In the shifted window all four group means remain negative but one AA-F WKW-rich run reverses. Primary short-minus-intermediate WKW total-use means are −0.0032 and −0.0149 in AA-C (mixed signs), and +0.0911 and +0.0657 in AA-F (five positive and one negative run in each group). In both windows and compositions the AA-F total-use mean contrasts span +0.0561 to +0.0911, even though WKW strict-dual means decrease. This is a state association with distinct partner/multi-edge composition, not a second intervention or an identical function transferred from WFD/WDF.

## S24. Matched early-component shape supplement

This supplement differs from S9.6's largest-non-spanning-component description: it includes all non-spanning components with at least four molecules and matches exact molecule number within the same start and time slice. The input contains 36 CG trajectories and 117,757 component-frame records, with no unfolding failures [S73]. The primary display comprises the combined first two 10-frame slices (0.5–19.5 ns), the 4–15 and 16–63 size bands, eight operation contrasts and three starts. All 48 primary cells reach the display line; cells are not independent statistical tests.

Within each exact size and time slice, each arm's records are summarized by medians of ln Rg, κ², ln(Rg/ℓ) and ln ℓ. The operated-minus-unmodified difference is weighted across sizes by the smaller record count of the two arms. Here ℓ is the mean minimum-image distance between linked molecular centres in the component, not an independent molecular-size measurement. The combined first-20-ns cell aggregates the two slices by matched weight. Medians are not additive, so these four summaries are not an additive scale-versus-shape decomposition. A matched weight below 30 or fewer than three shared sizes marks limited display support without suppressing the values.

For KWW and WFD, closing the aromatic term alone or closing both terms gives negative ln Rg and κ² differences at all three starts in both primary size bands. Other contrast families include mixed directions and remain in the [complete results](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ORGANIZATION_INTEGRATION_20261111/analysis_shape_followup_20261123/RUN_SHAPE_MATCHED_v0.3.1/RESULTS.md). The 16–63 band retains 42.3–83.2% of unmodified and 36.1–86.6% of operated records on common-size support. Record weights favour components observed at more sampled times and times with more components; they do not count independently identified clusters.

The [matched table](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ORGANIZATION_INTEGRATION_20261111/analysis_shape_followup_20261123/RUN_SHAPE_MATCHED_v0.3.1/MATCHED.tsv) and [within-run time table](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ORGANIZATION_INTEGRATION_20261111/analysis_shape_followup_20261123/RUN_SHAPE_MATCHED_v0.3.1/WITHIN_RUN_TIME.tsv) retain later/sparser cells and coverage. Independent reconstruction checked 1,152 matched and 288 within-run rows from saved rounded records, not original molecular-centre geometry. The comparison describes finite early populations; it identifies neither a cluster lineage nor an equilibrium morphology or a layout-to-material mechanism.
## S25. Contact-conditioned and opportunity-normalized outcomes

This post hoc description uses the saved intervention counts, with no new trajectory or contact extraction. Each row below is the equal mean of six within-parent near-minus-separated differences; parentheses show their minimum and maximum, not confidence intervals. X=WFD and Y=WDF. The contact-conditioned denominator is the run's D heterotypic contact records. The all-opportunity denominator is T=192×2,891, including times at which a possible pair is not in contact. The conditional ratio r_Y=PARTNER2/(E1+PARTNER2) restricts to records in which WFD uses one site [S74].

**Table S25-1. Complete denominator comparison, both configurations and windows.**

| Window / configuration | Contact frequency | Partner strict dual / contacts | Partner total use / contacts | Partner total use / all opportunities | M / all opportunities | Conditional ratio r_Y |
|---|---|---|---|---|---|---|
| Primary / AA-C | +0.02659 (−0.00585, +0.04828) | −0.02443 (−0.09260, +0.03686) | −0.02810 (−0.10713, +0.05831) | +0.00432 (−0.01460, +0.02320) | +0.00390 (−0.00137, +0.01078) | −0.00346 (−0.10448, +0.08940) |
| Shifted / AA-C | +0.02340 (−0.03624, +0.09161) | −0.02554 (−0.07493, +0.03444) | −0.01852 (−0.08665, +0.05266) | +0.00369 (−0.01999, +0.03681) | +0.00505 (−0.01489, +0.03875) | −0.00812 (−0.04299, +0.04603) |
| Primary / AA-F | +0.03807 (+0.02742, +0.04990) | −0.08147 (−0.11553, −0.02476) | +0.02499 (−0.05476, +0.06707) | +0.01497 (+0.00865, +0.02085) | +0.01411 (+0.01031, +0.02048) | −0.02712 (−0.09585, +0.04413) |
| Shifted / AA-F | +0.04220 (−0.00350, +0.07190) | −0.10577 (−0.17089, −0.05211) | −0.03267 (−0.09468, +0.00187) | +0.01179 (−0.00276, +0.02004) | +0.01383 (+0.00383, +0.02106) | −0.08447 (−0.15313, −0.02654) |

The [complete saved-count output](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/GEOMETRIC_OPPORTUNITY_20261124/RUN_DENOMINATOR/DENOMINATORS.json) includes all 48 run-windows, eight arm groups, seven-class and zero-contact counts, both species' strict and total-use proportions, and paired contrasts. [Independent recount](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/GEOMETRIC_OPPORTUNITY_20261124/DENOMINATOR_RECOUNT.json) reproduced 336 integer class counts, 1,248 run metrics, 24 paired rows and 2,496 summary fields, with maximum floating-point difference 1.11×10⁻¹⁶.

The AA-F primary partner strict-dual/contact contrast is negative at all six starts, while partner total-use/all-opportunity is positive at all six. The shifted total-use/all-opportunity contrast and both AA-C total-use/all-opportunity contrasts have mixed signs. M/all-opportunity is positive at all six AA-F starts in both windows. Neither denominator is privileged as the true partner behaviour: q describes composition among contacts and p describes occurrence among potential pairs in these simulations. The component operation is still the assigned intervention. These normalizations identify neither a direct/indirect split nor an affinity, kinetic rate or causal remainder after geometry.

**Table S25-2. Frequency and composition terms for the primary-window comparison in Figure 7.** All values are percentage points per possible heterotypic pair–time. Each term is evaluated on the two arms within a matched start; means give equal weight to the six starts. Rounding can affect the last digit of the sum.

| Configuration | Layout | Frequency term | Composition term | Total |
|---|---|---:|---:|---:|
| AA-C | WDF total two-site use | +0.851 | −0.419 | +0.432 |
| AA-C | Both peptides use two sites | +0.449 | −0.059 | +0.390 |
| AA-C | One edge | +1.361 | −1.269 | +0.092 |
| AA-F | WDF total two-site use | +1.335 | +0.162 | +1.497 |
| AA-F | Both peptides use two sites | +0.651 | +0.760 | +1.411 |
| AA-F | One edge | +1.966 | −1.154 | +0.811 |

## S26. Illustrative views of the intervention boxes

![Six atomistic intervention box snapshots](../../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/CI_RENDER_20261125/sheets/boxes_six_runs_160ns.png)

**Figure S26-1. Unbiased, separated and near box views in both atomistic configurations.** Each image is one frame from start A/p1 at 160 ns, the saved time nearest the centre of the primary window. All views use the same camera and scaling. WFD is purple and WDF is green. The rendering groups molecules using a 0.45-nm heavy-atom proximity criterion solely for display across periodic images; that criterion is not the mapped-bead contact used to count layouts or the qualified association graph. The snapshots illustrate the geometry and periodic packing of the 24 WFD + 8 WDF simulation boxes. They do not estimate an equilibrium morphology, a cluster-size distribution or an experimental morphology.

