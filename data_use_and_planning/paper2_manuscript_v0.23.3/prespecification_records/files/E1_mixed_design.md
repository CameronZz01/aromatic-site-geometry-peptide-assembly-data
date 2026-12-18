# WFD/WDF heterotypic all-atom mixed boxes and matched CG: design draft v0.3.1 (2026-11-14, drafting side)

Intended for: review and freezing by the ROOT line; archived by the author, who approves scope and budget. v0.1 (7248164b) and v0.2 (36e528c1) are retained unchanged; the differences between v0.2 and v0.1 are in Section 15, and those between v0.3 and v0.2 in Section 16. v0.3 (6579249c) is retained unchanged; the differences between this version and v0.3 are in Section 17 and are factual updates only (AA submitted, completion status of the engineering items, water count of the matched CG); predictions, readouts, interpretation rules, scale and caps are unchanged.

**This version was written after unblinding of the first package (KWW|WKW).** Predictions, readouts, labelling rules, scale and budget caps were not changed because of seeing the first package's results; the changes are factual updates, an accurate statement of the reason for launch, and two notes (end of Section 2, Sections 5.4–5.5).

## 0. Status

- **Draft, not frozen.** This document does not approve a budget and does not approve any job submission.
- **The 24 AA runs were submitted at 2026-11-14T09:12:22Z on the author's instruction** (Paratera jobs 1811133–1811140, package `../PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/`). The author's own words on 11-14: "If it is for advancing the MD, then the core is to send the jobs, keep the jobs running persistently, and receive and analyse the jobs, rather than over-engineering"; after submission, at 09:16:39Z: "I agree to your submitting; just push ahead directly." This precedes the freeze and the reader registration of this design. The matched CG has not been submitted.
- **Origin**: the author's instruction of 2026-11-13, "Start the preparation of C now; once the preparation is complete, queue it." The expert line gave two opinions the same day: that C has priority can be settled, automatic launch cannot; the draft cannot be frozen as is, and passing the pre-checks does not mean production can be scheduled; the matched CG read of the first package and the unblinding of the heterotypic AA take priority. This version is revised point by point according to the six points of the second opinion.
- **Relation to the KWW|WKW first package**: a parallel second package. Records, masks, contact definition, denominators, weighting and lock order follow the frozen [design v2.1](../HETERO_AA_MIXED_DESIGN_20261110/DESIGN_v2.1_2026-11-10.md) (sha 0553c74b…e19ff). **Everything concerning predictions, interpretation and the duties of the matched CG is written out in full in this document and is no longer brought in by "same as v2.1 Section X"**: the first package had three directional readouts; this package has only one.
- **Time identity of the predictions**: the directions of rows 1 and 2 were locked at 2026-11-10T15:17:43Z ([candidate predictions](../HETERO_AA_MIXED_DESIGN_20261110/WFD_WDF_CANDIDATE_PREDICTIONS_2026-11-10.md), sha 7cb703a9); row 3 was filled in after the supplementary read of 2026-11-11 and is not a blind prediction ([addendum](../HETERO_AA_MIXED_DESIGN_20261110/WFD_WDF_CANDIDATE_ADDENDUM_2026-11-11.md)). The split note for row 3 must be read together with its correction ([split addendum](../HETERO_AA_MIXED_DESIGN_20261110/ROW3_SPLIT_ADDENDUM_20261112/ADDENDUM.md) and [correction](../HETERO_AA_MIXED_DESIGN_20261110/ROW3_SPLIT_CORRECTION_20261112/CORRECTION.md)): row 3 is only an extrapolation rule and implies no compensation or conservation. This document does not change these three rows.
- **Blind status when v0.2 was written** (2026-11-13 10:15Z, recorded verbatim): no WFD|WDF heterotypic data of any kind existed; the matched CG jobs of the KWW|WKW first package were in production, and neither the CG nor the heterotypic AA scientific arrays had been collected or opened.
- **What had already been seen when this version was written** (2026-11-14): all registered readouts of the matched CG and the heterotypic AA of the KWW|WKW first package (CG result lock 06:47:13Z, AA readout 07:52:19Z; notes `../PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/READ_20261114/CG_READ_NOTE_20261114.md` and `AA_READ_NOTE_20261114_r2.md`, executed by the drafting side, not yet signed off by ROOT). There was still no WFD|WDF heterotypic data of any kind.
- **Order of freeze and production** (v0.3 wrote here "the design freeze precedes production, for both AA and CG", which no longer holds for AA): the AA production submission preceded the freeze; the matched CG production comes after the freeze and the registration, and the submission entry checks the locks. What preserves blinding is the reading side: the reader in the AA package on the cluster is a placeholder (exit code 42), and no scientific arrays for any new run are formed on the nodes; the registered reader runs on the finished trajectories only after the design freeze, the reader registration and the CG result lock. The lock times of the three prediction rows are unchanged (see above).

## 1. Question to answer

> Which kind of pure-system information can anticipate the direction of heterotypic pairing: the arrangement class, the mean spacing between the two intramolecular sites, or the pure-system two-site use fraction?

On KWW|WKW these three bases give the same direction, so even if that package were fully supported it could not separate them. On WFD|WDF the three give different joint directions (Section 4).

**Reason for launch** (based on Section 3 of the [addendum](../HETERO_AA_MIXED_DESIGN_20261110/WFD_WDF_CANDIDATE_ADDENDUM_2026-11-11.md): whether this package can change the central interpretation, not whether the first package succeeded). The first package read out the strict-dual direction in some atomistic conditions (AA-C, WKW-rich box, original primary window, positive in both batches); in the other conditions one batch was positive and the other unresolved; the ratio response did not receive positive support. The question it leaves is exactly the question of this section: where the direction can be read out now has a concrete answer, but which kind of pure-system information can anticipate it, the first package cannot answer. This package is not meant to make the first package's results tidier, nor does it bear the task of repairing them; "the first package had no reversed unit" is not a reason for launch.

The value of this package is **distinguishing extrapolation rules**. It does not test three mechanisms, does not adjudicate which atomistic configuration is closer to real peptides, and does not prove that the quantity that is hit is the cause. It and the chain-context scope evidence in the manuscript (English draft v0.4, SI S11) answer different questions and do not substitute for each other.

## 2. Scope (proposed; fixed at freeze)

| Item | Heterotypic AA arm | Matched CG arm |
|---|---|---|
| Number of runs | 24 runs: 2 configurations × 2 ratios × 3 packings × 2 batches (A, B) | 6 runs: 2 ratios × 3 packings |
| Composition | 32 per box: 8 WFD plus 24 WDF, or 24 WFD plus 8 WDF | Same as left |
| Model | AA-C and AA-F, interpreted separately | adapted-M3, both designated terms retained |
| Conditions and preparation | Follow the preparation of pure-system E12: N32, nominal 300 mM, 19 salt pairs, Na⁺ 51, Cl⁻ 19, 303 K, 1 bar; charged termini, Asp deprotonated, −1 per peptide; parent conformation, topology, potential and preparation protocol same as E12 | Follow E11's N32 recipe and production commands (with the one exception in Section 6) |
| Duration | 600 ns each | 600 ns each |

- **The meaning of "same conditions".** What is identical to the first package: number of molecules per box, nominal peptide concentration, temperature, pressure, number of salt pairs and preparation workflow. **The chemical environment differs**: in this package each peptide is −1 and the counterion is Na⁺ (Na⁺ 51, Cl⁻ 19); in the first package each peptide is +1 and the counterion is Cl⁻ (Na⁺ 19, Cl⁻ 51); the side chains also differ. The results of the two packages can be placed side by side, are not subtracted, and their difference is not read as the separate effect of sequence.
- Reason for choosing this condition: the pure-system reference (E12) is complete for both configurations and both batches; there are more contact records. At the low condition (E4) the three prediction rows have the same signs; this package does not run it.
- **The pure systems are not extended.** E12 has only 300 ns; this package does not continue the pure systems to make up a baseline for the shifted primary window. The shifted primary window (310–600 ns) serves only as a time-horizon check for Δ′ and is not compared with the baseline. This differs from the first package (the first package had pure-system references for both windows), and the manuscript states it as it is.
- Batches A and B are fixed in one go; B does not depend on A's results. Packings are mutually independent and are not paired across ratios or across batches.
- The two peptides are sequence isomers with the same net charge; the two ratios have the same total molecule count, residue composition and net charge as the pure systems.
- **The scale is fixed at 24 AA plus 6 matched CG and is not changed after seeing the first package's results.** The first package's results do not change the readouts or the judgment method of this design.
- **No packings are added because the first package had unresolved units.** The current labelling rule requires all packings of a unit to have the same sign. Under this rule, one more packing does not raise the chance of obtaining a direction label: a unit whose three runs already have mixed signs remains mixed with a fourth, and a unit whose three runs have the same sign could instead lose its label with a fourth. More packings could improve knowledge of the mean difference and of between-packing differences, but that is a different statistical goal. To change this package into "estimating the mean direction difference to a specified precision", the estimator, precision target and interpretation rule would have to be defined separately before production, and only then the scale and budget set; this version does not do so, and does not call adding just one trajectory while keeping the old labels an improvement in resolution.
- So this package is a rule test with a definite time horizon and an unresolved exit, not a design proven to have sufficient detection power. The fixed scale may not yield a sufficiently strong conclusion (see the replay in Section 5.4); approving the machine time means accepting this exit.
- Not done: a third batch; automatic extension; the low condition; an M2.1 mixed arm; a concentration or salt matrix; adding any run according to results.

## 3. Reading method

Records, the static and successor record pools, the mask m = F1P1·1 + F1P2·2 + F2P1·4 + F2P2·8, the contact definition (M3 projection, 0.60 nm), denominators and weighting are as in v2.1 Sections 3.1, 3.2 and 3.7. What follows is this package's own content.

### 3.1 Species, sites and roles

- **Species labels use only X and Y**: X = WFD (the two aromatic residues adjacent), Y = WDF (separated by one residue). **W and F refer only to the residue type of a site** and are not used as species names.
- Sites are numbered by each peptide's own chain order: X's site 1 is W1 and its site 2 is F2; Y's site 1 is W1 and its site 2 is F3. For both peptides, site 1 is Trp and site 2 is Phe.
- Role correspondence with the first package: X corresponds to KWW (the adjacent one), Y corresponds to WKW (the one separated by one position). In the reader and downstream tables, the first package's "K, W" species slots are replaced by X and Y respectively; the site slots are unchanged.
- Pair types by (focal, partner): X→X, X→Y, Y→X, Y→Y. In a box of 8 X plus 24 Y there are 56, 192, 192 and 552 ordered pairs; in a box of 24 X plus 8 Y the two like-type entries swap.

### 3.2 Heterotypic record pool and primary read

- The heterotypic record pool takes the X→Y side: X as focal, Y as partner. The Y→X side is a role permutation of the same records (bits 2 and 3 of the mask swapped) and is not counted separately; the reader must output both sides and check that they are equal.
- In this pool, the **X strict dual** is the focal strict dual {5, 10} and the **Y strict dual** is the partner strict dual {3, 12}.
- **Primary read (the only readout with a directional prediction)**: Δ′ = q(Y strict dual) − q(X strict dual) = [n(3) + n(12) − n(5) − n(10)] / D, where D is the number of records with contact in this pool. It is identically equal to the difference, on the same records, between the two kinds of peptide in "both sites used simultaneously". One value per run and per window.

### 3.3 Breakdown by landing site (must be reported; not used in determination)

The W and F sites are not equivalent, and the combined direction difference may mask differences in landing site. The four strict-dual masks are reported separately per run, per ratio and per window:

| Mask | Meaning |
|---|---|
| 3 | Both sites of Y attached to X's W1 |
| 12 | Both sites of Y attached to X's F2 |
| 5 | Both sites of X attached to Y's W1 |
| 10 | Both sites of X attached to Y's F3 |

Alongside, give the direction difference landing on W, Δ′_W = q(3) − q(5), and the direction difference landing on F, Δ′_F = q(12) − q(10); their sum equals Δ′. The locked prediction concerns only the combined Δ′; the two landing terms have no direction set and receive no label. If the two terms have opposite signs, this is written as it is, and the determination of Δ′ is not revised on that basis.

### 3.4 Readouts reported only, not determined (written in full for this package)

In the first package, L-a and L-d had directions given by the coarse-grained model and took part in interpretation. **This package has no corresponding locked predictions; the following items are all reported only as values, status and raw sign, receive no direction label, and do not enter the joint outcome table**:

1. Partner-type comparison within the same box, one item for each kind of peptide: q_dual(Y→X) − q_dual(Y→Y) and q_dual(X→Y) − q_dual(X→X).
2. The difference in the three-edge share of the heterotypic pool between the two ratios.
3. g of heterotypic pairs and of like-type pairs; the two-to-two component of each kind of peptide.
4. Specified endpoint successors (1 ns, 10 ns).
5. O of both kinds of molecule by the original definition.
6. Contact-opportunity table (number of records with contact and contact frequency for the four pair types).
7. AA arm: intramolecular two-site distance d; intermolecular ring-centroid distance and ring-plane angle of strict-dual records.

### 3.5 Pure-system numerical reference

- B′ = pure-system s_Y − s_X, taken from the E12 values of the [row-3 supplementary read](../HETERO_AA_MIXED_DESIGN_20261110/ROW3_READ_20261111/RESULTS.md): AA-C −0.088 / −0.081, AA-F +0.099 / +0.095 (batch A / B; the ranges of both batches separated). The numerical reference is obtained by weighting the six pure-system runs of each sequence equally and then subtracting.
- The three-term split is reported item by item as in v2.1 Section 3.8. The baseline does not expect s to be conserved; "the strict-dual part carried over unchanged" and "the remaining multi-edge part made up by one-sided strict duals" are two numerical references, not upper and lower bounds, and not premises of any prediction row.
- Only the original primary window (10–299 ns) has a pure-system reference.

## 4. Predictions (locked; not changed in this document)

The direction of Δ′, by three extrapolation rules:

| # | Basis for extrapolation | AA-C | AA-F |
|---|---|---|---|
| 1 | Arrangement class: the one separated by one position forms strict duals more often | Positive | Positive |
| 2 | Pure-system mean site spacing: the one with the shorter spacing forms strict duals more often | Negative | Negative |
| 3 | Pure-system two-site use s: the one with the higher s forms strict duals more often | Negative | Positive |

- A hit on any row supports that extrapolation rule, not a causal role of the corresponding physical quantity; failure of a row refutes that rule, not the role of that quantity.
- When row 3 has opposite directions in the two configurations and is supported in each, it is a conditional prediction that holds per configuration, not a ruling on which configuration is more real.
- **Expectation for the matched CG arm**: Δ′ > 0. This is **an analogical expectation newly registered this time**, written before any WFD|WDF mixed CG data. Its basis is that in the adapted-M3 high-condition pure systems Y's O is higher than X's (+0.189 / +0.187), and that in the KWW|WKW coarse-grained mixed four cells the one separated by one position forms more strict duals. **The project has no old WFD|WDF coarse-grained mixed four cells**, so it is neither a reproduction of an existing result nor an independent fourth rule.

## 5. Interpretation rules

### 5.1 Units and status

- One unit = configuration × ratio × window × batch, containing three packings.
- Run by run, first look at the denominator D of the heterotypic pool, then at the unit:

| Status code | Condition | Handling |
|---|---|---|
| Plan incomplete | Fewer than three runs in the unit completed and passed technical acceptance | Values of the existing runs listed as they are; no direction |
| Not estimable | D = 0 for some run | Do not fill in a 0 effect; no direction |
| Low contact opportunity | 0 < D < n_t for some run (2891 for AA, 300 for CG) | Report the values and raw sign; no direction |
| All positive / all negative | All three runs reach the reporting line and Δ′ has the same sign | Give this unit a direction |
| Unresolved | All three runs reach the reporting line; signs not all the same | No direction |

- The reporting line indicates only that the prespecified reporting minimum is reached, not that sampling is sufficient.
- No voting, no overall pass score, and multiple windows or multiple readouts are not treated as independent replicates.

### 5.2 From units to "the label of this configuration at this ratio"

Use only the original primary window, each ratio separately. **Keep the reason codes; do not merge them into a single "unresolved"**:

| Label | Condition |
|---|---|
| Positive | The units of both batches A and B are all positive |
| Negative | The units of both batches A and B are all negative |
| Batch directions inconsistent | One batch all positive, the other all negative |
| Unresolved | At least one batch is "unresolved", and not covered by the previous row |
| Low contact opportunity / not estimable / plan incomplete | At least one batch has that status; when several coexist, list all of them |

- Only "positive" and "negative" enter the first four rows of the joint outcome table; the other labels are reported as they are together with their codes and fall into the two "not discriminable" rows.
- The same set of labels for the shifted primary window is listed separately, only as a time-horizon check: whether it agrees or disagrees with the original primary window is written as it is, and it does not change the label of the original primary window.

### 5.3 Joint outcome table (one for each ratio)

| Δ′ of AA-C | Δ′ of AA-F | Rules compatible with both configurations |
|---|---|---|
| Positive | Positive | Only row 1 (arrangement class) |
| Negative | Negative | Only row 2 (site spacing) |
| Negative | Positive | Only row 3 (pure-system two-site use) |
| Positive | Negative | None of the three rows is compatible |
| One configuration has a direction, the other is not discriminable | | Keep the judgment of the one with a direction and state the reason code of the other; the other counts neither as support nor as opposition |
| Both not discriminable | | It can only be said that the result is not discriminable, with the respective reason codes listed |

- **Each of the two ratios gets its own table; they are not merged, and neither is picked.** If the two tables fall in the same row, this is written as it is; if they fall in different rows, the conclusion is "the discrimination of the rules varies with ratio", and the two tables are reported side by side, without taking a majority or the stronger one.
- "No unified rule can be established" (fourth row) and "result not discriminable" (last two rows) are written separately.
- Looking at only one configuration, row 3 always points in the same direction as one of the other rows and cannot be separated from it; the discriminating power comes from the combination of the two configurations.
- A direction hit does not confirm compensation, conservation or conversion.

### 5.4 Replaying the rules of this section on the first package's results (calibration example, not a re-judgment of the first package)

The first package is interpreted by its own frozen design (v2.1), and its conclusions are as stated in its notes. Here its primary read Δ is only put through the rules of Sections 5.2 and 5.3 of this document, to see where the same data would fall under this package's judgment method:

| Ratio | AA-C original primary window (batch A; batch B) | AA-F original primary window (batch A; batch B) | Configuration label by 5.2 | Row by 5.3 |
|---|---|---|---|---|
| First package's WKW-rich box (8 KWW + 24 WKW) | All positive; all positive | All positive; unresolved | AA-C positive, AA-F unresolved | One has a direction, the other is not discriminable |
| First package's KWW-rich box (24 KWW + 8 WKW) | All positive; unresolved | Unresolved; all positive | Both unresolved | Both not discriminable |

- In the first package, the standard deviation of Δ among the three packings of the same unit is 0.031–0.110, and the unit means are +0.031 to +0.132. This is the actual range over 16 units, not a noise parameter common to all conditions, and not the detection power of this package.
- There is only one implication: if this package shows direction differences of the same size and the same between-packing variation, both joint outcome tables may fall in the last two rows, so that only some rules can be excluded or the result is not discriminable. This is the exit registered in advance, not a remedial reason after a failure.
- The replay does not change any label or conclusion of the first package, nor does it constitute an expectation for the WFD|WDF results.

### 5.5 Supplementary side-by-side listing (report only, not determined; proposed item, for ROOT to decide)

- For each configuration, each ratio and each window, additionally list Δ′ of the six runs: mean, minimum, maximum and number of positive runs. Section 5.4 of the first package's design allowed this kind of "pooled value as a supplement"; this package writes it out in advance to avoid it becoming a post hoc addition.
- It produces no label, does not enter the joint outcome table and is not written as a success rate; the two windows are not treated as independent replicates.

## 6. Matched CG arm (written in full for this package; not following v2.1 Section 6)

- **What is read**: the same reading method as for AA. Only Δ′ has a direction, labelled according to 5.1 and 5.2 (CG has only one batch, so the label is the status of that one unit); the items of 3.3 and 3.4 are only reported.
- **What it tests**: whether the analogical expectation newly registered in Section 4 (Δ′ > 0) appears at N32 under this condition. **It is not a reproduction**: there is no old WFD|WDF coarse-grained mixed result to compare with.
- **What its result changes**: only how the manuscript writes the sentence "what direction the coarse-grained model gives at the same size and under the same condition", and the wording when the atomistic results are placed beside it. It is not a gate for the AA interpretation: the joint outcome table uses only the labels of the two atomistic configurations. A matched CG result that is unresolved, not estimable or negative neither cancels the three rows of Section 4 nor triggers any addition.
- **Order**: it is read out and locked first, before the scientific results of the new AA are opened.
- **The preparation environment check** follows E11's current practice: the concentration is computed from the mean volume over NPT 500–1000 ps; a deviation from 0.300 M of more than ±3% is flagged, the state is preserved, production is not started, and it is reported. The inputs use the calibrated water counts actually used in E11 production (1387 before adding salt, 1317 after adding salt; E11's unified calibration on 2026-10-25), not its first estimates 1437 / 1367.
- **Neighbour-list interval for NVT: the NVT commands of all six runs add `-nstlist 20`** (the original mdp value), in this segment only; the NPT and production commands are unchanged. The interval actually used is checked in the log run by run and recorded in the technical acceptance. Reason: in the first package, mdrun on the GPU automatically set the interval for this segment to 50, one run diverged in the first 1 ps, and the same input passed with the interval fixed at 20. All that can be said is: **this kind of input is sensitive to the execution setting of the neighbour list, and the one time it was fixed at 20 it passed**; it is not said that 50 is generally wrong. All six runs are treated the same, so there will not be one run fixed and five not. This is one literal difference from E11's "identical commands", and it is stated in the methods of the manuscript.
- The six runs are formal production, count against the CG allowance, and require the author's authorization.

## 7. Locks and order

1. Science design lock (ROOT freezes the final version of this design).
2. Reader registration: the sha of the reader, the downstream programs and the tests is registered together with the design sha and accepted by ROOT.
3. The matched CG production is submitted after steps 1 and 2; before submission the submission entry checks that the science lock and the reader registration exist and contain the sha of the CG package manifest. **The AA production was already submitted before step 1 (Section 0); what is constrained by steps 1, 2 and 4 is the AA reading**: the registered AA reader runs only after these three steps are complete and all 24 runs have reached a terminal state. This package did no separate cluster engineering rehearsal: the driver and the slot arrangement are the same ones with which the first package ran its 24 runs; the CG runner and reader completed one short end-to-end run locally on a set of real mixed inputs.
4. CG result lock.
5. Unblinding of the new AA: after all 24 runs have reached a terminal state, A and B are read together.

The division between technical and scientific quantities, and the whitelist that collects only small files, are as in v2.1 Section 7.

## 8. Release of batch B and fault triage

As in v2.1 Section 8.

## 9. Budget and stopping conditions (proposed caps, to be approved by the author)

- **This package's own numbers replace the 60 / 480 / 500 in the first package's design and are not added to them**:

| Item | Cap (GPU·h) | Note |
|---|---:|---|
| Per AA slot | 80 | Actual scheduler usage **cumulative across resumes**, not the requested duration of a single job |
| Eight AA slots in total | 520 | 8 × 80 = 640 is greater than 520, so both are in effect simultaneously: stop at whichever is reached first |
| Matched CG | 12 | |
| Engineering rehearsal | 6 | |
| Whole package | 540 | |

- Reference: the actual usage of the first package's eight AA slots was 36.2–56.7, 362.9 GPU·h in total; the matched CG actually used 4.49 GPU·h (production jobs 4.44, plus one failed submission and one NVT fix). The actual usage of the rehearsal was not checked in this version. These numbers are only references and do not change the caps in the table above.
- The table above and the guard numbers correspond only to 24 AA runs. Changing to 32 runs is not simply about 120 GPU·h more: the staggered arrangement of three runs in each of eight slots, the cumulative allowance per slot, the single-job time limit and the resume margin would all need to be redefined. This version does not change the scale, so they are not redefined.
- The guard numbers in the driver and the submission entry (per-slot cumulative, eight-slot total, CG, whole package) are checked item by item against the table above at the freeze and written into the reader registration.
- 8 cards concurrently, 8 logical CPUs per card, no oversubscription.
- Factual update (v0.3.1): the AA submission wrote the two numbers in the table above (80 per slot, 520 for the eight slots in total) into the authorization file `AUTHORIZATION_AA.json`, citing the author's words of 11-14; the single-job time limit is 65 h. The "engineering rehearsal" row was not used. The 12 for the matched CG does not yet have an authorization file.
- Stopping conditions: stop on reaching the per-slot cap, the eight-slot total cap or the whole-package cap; no automatic resubmission; a failure only isolates that run, with no change of seed, no replacement run and no extension; the sign of the scientific results does not trigger any increase or decrease.
- Pre-authorized fallbacks are the three in v2.1 Section 9; other situations wait for the author.

## 10. Companion item: label-swap diagnostic on pure X and Y trajectories (zero MD, done)

- Pre-read note locked at 2026-11-13 08:54:46Z, registered at 08:55:22Z ([directory](PSEUDO_LABEL_G6_20261113/)). **This is the drafting side's own registration and has not been signed off by ROOT.**
- Results: 173,188 technical checks passed. When labels are interchangeable, the centre of Δ′ lies within ±0.0008; the per-run standard deviation is 0.028–0.035 for AA-C and 0.031–0.044 for AA-F; "all positive" or "all negative" across the three packings of the same batch each account for 0.085–0.170. After grouping by 8:24, the minimum number of records with contact in the pseudo-heterotypic pool is 23,390 (AA-F) and 44,036 (AA-C), none below the reporting line of 2891.
- **It is not a power calculation, nor does it show that "it can be read out".** It only shows individual differences on fixed old trajectories and the sensitivity of the statistic. Real mixing changes conformations, contact opportunities and correlation times. It changes no rule and is not a gate for whether to launch.

## 11. Engineering items that must pass before production (minimal port, not a rewrite of the first package)

The first package's production package hard-coded KWW/WKW in about 7,800 lines. The approach is to abstract the "sequence pair" into a parameter table and change only the places that read this table, leaving the rest of the logic unchanged; every step is replayed on old data:

1. **Rules and templates**: Sections 3–6 of this document have rewritten clearly the three interpretation items that would be brought in from the first package; the downstream aggregation gives a label only to Δ′.
2. **Species and site mapping**: species slots K, W replaced by X, Y; site residues relaxed from "all Trp" to being given by the sequence table (W, F); the landing-site breakdown of 3.3 added. Replay: on the first package's KWW|WKW inputs, the output of the new program is identical, value for value, to the registered output.
3. **Ions and charge**: the build script takes the atom count per peptide, net charge and ion counts (Na⁺ 51, Cl⁻ 19) from the sequence table. After preparation, check composition, termini, Asp protonation state, ion counts and net charge.
4. **Role permutation**: the counts on the X→Y and Y→X sides are equal after mask permutation; checked on pseudo-label data of pure E12.
5. **AA reader**: derive a per-molecule version from the signed-off adapter of pure G6 (two mappings, production quality, virtual sites, AA-F terminal naming); first reproduce, value for value, the signed-off keys and counts on signed-off pure E12 data, then check the species mapping and W/F landing sites with mixed frames.
6. **CG reader**: follow the version and guards signed off for E11; first reproduce the signed-off scalars on existing E11 runs.
7. The driver, slot arrangement, packaging and submission entry follow the first package; guard numbers as in Section 9; the submission entry checks the locks.
8. Readers are accepted before production; data stays on the compute nodes, only small files are collected, and technical and scientific files are kept separate.

**Completion status (v0.3.1, 2026-11-14; numbers and files in the reader-registration candidate files)**

- Item 2: the two downstream programs were derived from the first package's programs by text substitution. On the first package's data, the 144 arrays of the count table, 420 readouts and 20 unit labels are identical, value for value, to the registered output; every branch of the labelling rule and the replay of 5.4 passed; the pure-system reference B′ agrees with the numbers in Section 3.5.
- Item 3: the 24 AA input sets have been built. The peptide topologies are taken from the parent template of the E12 pure system, with only the molecule-type name changed (termini and Asp protonation state follow the parent template); per box, 59 atoms per peptide, Na⁺ 51, Cl⁻ 19, net charge 0; box length the same as E12 (5.616 nm).
- Item 4: the identity check for role permutation is written into the counting program and runs on every table; it passed on the first package's data and on the local CG short run. It was not rerun with the new program on pseudo-label data of pure E12 (the diagnostic of Section 10 used the program of that time).
- Item 5: the per-molecule adapter of the AA reader is newly written. Full-length replay of two signed-off pure runs (WFD in AA-C, WDF in AA-F, 2901 sampled time points each, 10–300 ns): contact key values and order fully identical; 32 single frames cover both sequences and both configurations; the species mapping and site-layout readout of the 24 mixed initial boxes are correct, and 48 erroneous species tables were rejected. WFD in AA-F and WDF in AA-C have single-frame coverage only.
- Item 6: full-length replay of the CG reader on two signed-off E11 runs (600 frames × 32 peptides each): integer fields fully identical, floating-point differences no more than 5.7e-14.
- Item 7: the AA driver, slot arrangement and packaging are byte-identical to the first package's; the CG package has been set up locally, not uploaded and not submitted. The CG runner, reader and count tables completed one 3 ns short run locally with a set of real mixed inputs (CPU version, checking only status, topology identity, NPT concentration and integer identities, forming no proportion of any kind). This step caught an input error: the first build used E11's first-estimate water counts, and the NPT concentration of 0.290 M was rejected by the check; after rebuilding with the calibrated water counts it passed (0.2998 M).
- For AA, item 8 was not achieved as "readers accepted before production": the AA production went first, and the reader was accepted before reading. Data stays on the compute nodes.

## 12. What the manuscript must state truthfully

1. This pair was chosen after the pure-system divergence between the two configurations was known; the directions of rows 1 and 2 were locked on 11-10, and row 3 was filled in after the supplementary read of 11-11 and is not a blind prediction.
2. Preparation began on 2026-11-13, before the unblinding of the KWW|WKW first package; v0.3 of the design was written after the unblinding (2026-11-14) and states the results already seen; predictions and judgment method were not changed. The AA production was submitted at 2026-11-14T09:12:22Z on the author's instruction, before the design freeze and the reader registration; its reading comes after the freeze, the registration and the CG result lock. The matched CG production comes after the freeze.
3. A rule hit supports an extrapolation rule, not a mechanism, and does not adjudicate between force fields.
4. The limitation of 32 peptides at nominal 0.3 M is the same as in the first package; the chemical environment differs from the first package (Section 2). The W and F sites are not equivalent; the combined direction difference is given together with the landing-site breakdown.
5. The direction for the matched CG is a newly registered analogical expectation, not a reproduction.
6. The pure-system reference covers only the original primary window.

## 13. Data already seen when this document was written

- All signed-off WFD/WDF pure-system results of both AA configurations (E4, E12) and the row-3 supplementary read and its split; the adapted-M3 and M2.1 WFD/WDF pure systems, pentapeptides and heptapeptides; the WFD potential-term four cells and layout reads; all KWW|WKW pure systems, the coarse-grained mixed four cells and the role diagnostic; the results of this package's label-swap diagnostic (Section 10).
- When v0.2 was written, the scientific results of the heterotypic AA and matched CG of the KWW|WKW first package had not been seen; **when this version was written they had been seen** (the registered readouts of 2026-11-14; see Section 0).
- **Not seen**: any WFD|WDF heterotypic data. When v0.3.1 was written, the AA jobs had been submitted and there were no scientific arrays of the new runs on the nodes; locally there is only one 3 ns CG engineering short run (Section 11), and no proportion of any kind was formed or printed.

## 14. Items for ROOT and the author to decide

| # | Item | Wording in this version | Who decides |
|---|---|---|---|
| 1 | Condition and ratios; the meaning of "same conditions"; pure systems not extended | Section 2 | Author, ROOT |
| 2 | Labels and reason codes; a separate table for each of the two ratios, no picking | Sections 5.2, 5.3 | ROOT |
| 3 | List of report-only readouts; landing-site breakdown must be reported, not determined | Sections 3.3, 3.4 | ROOT |
| 4 | Duties of the matched CG and the NVT interval | Section 6 | ROOT |
| 5 | Budget caps and guard numbers | Section 9 | Author |
| 6 | Submission timing | AA already submitted on 2026-11-14 on the author's instruction (before the freeze); the matched CG is submitted after ROOT freezes this design, accepts the reader registration and the author authorizes; other candidates are not scheduled for production in parallel | Author |
| 7 | Whether to keep the supplementary side-by-side table (Section 5.5) | Report only, not determined | ROOT |
| 8 | Whether to define a statistical goal separately and reset the scale | Not done in this version; the scale stays at 24 + 6 (Section 2) | ROOT, author |

## 15. Differences from v0.1

Revised according to the six points of the expert line's second opinion of 11-13; in addition, two places I changed myself after checking.

| # | v0.1 | v0.2 |
|---|---|---|
| 1 | "Same condition as the KWW|WKW first package; the two sequence pairs can be placed side by side" | States that what is identical is the size, nominal concentration, temperature and pressure, and workflow; the charge sign, counterion and side chains differ; side by side, not subtracted. States that the pure systems are not extended |
| 2 | Batches of different sign, unresolved and low contact all merged into "unresolved" | Keep the reason codes (batch directions inconsistent, unresolved, low contact opportunity, not estimable, plan incomplete); a separate table for each of the two ratios; when they fall in different rows, report them side by side, no picking |
| 3 | 3.4 and Section 6 wrote "same as v2.1 Section X, with K, W replaced by X, Y" | The report-only readouts are written out item by item; species use only X and Y; W and F refer only to site types |
| 4 | Section 6: "reading method and reporting same as v2.1 Section 6", which would bring in the first package's three directional interpretations | Section 6 written in full: only Δ′ has a direction; the expectation is a newly registered analogy, not a reproduction; it is not a gate for the AA interpretation |
| 5 | NVT interval: option I or option II, to be decided | Option I taken, with the wording limited to "this kind of input is sensitive to the execution setting; the one time it was fixed at 20 it passed" |
| 6 | Budget in one sentence | A table stating that 80 per slot is cumulative across resumes, is in effect simultaneously with 520, replaces rather than adds to the first package's numbers, that 363 is only the eight AA slots, and that the guard numbers must be synchronized |
| 7 (self-check) | Section 0 cited only the row-3 addendum | Added citations of the split addendum and its 11-12 correction (the correction had long existed; v0.1 failed to cite it) |
| 8 (self-check) | Section 11 listed the changes file by file | Changed to a minimal port of "parameter table plus replay on old data", stating the replay target of each step |

## 16. Differences from v0.2 (2026-11-14, after unblinding)

| # | Change | Location |
|---|---|---|
| 1 | Registered "the first package's matched CG and heterotypic AA readouts have already been seen"; the blind-status record of v0.2 copied verbatim, unchanged | Header, Sections 0, 12, 13 |
| 2 | The reason for launch stated accurately according to Section 3 of the addendum: to test which extrapolation rule holds on another sequence pair, not because the first package had "no reversal" | Section 1 |
| 3 | The scale stays at 24 + 6, stating that under the "all same sign" rule adding packings does not raise the chance of obtaining a label; changing to estimating the mean difference would require a separately defined statistical goal | Section 2 |
| 4 | Added a replay of the first package's data under this package's rules (calibration example) | Section 5.4 |
| 5 | Added a report-only supplementary side-by-side table (proposed item) | Section 5.5, Section 14 item 7 |
| 6 | Budget reference adds the actual usage of the matched CG; states that the caps correspond only to 24 runs | Section 9 |
| 7 | Section 14 adds two pending items; item 6 updated | Section 14 |

Not changed: the reading method of Section 3, the three prediction rows and the matched CG expectation of Section 4, the status codes and joint outcome table of Sections 5.1–5.3, the matched CG duties and NVT setting of Section 6, the locks and fault triage of Sections 7–8, the cap numbers of Section 9, and Sections 10–11.

Of the expert line's opinion of 2026-11-14, the three points "absence of reversal should not be the reason for launch", "adding up to four packings while still requiring all same sign is not recommended" and "32 runs is not simply 120 GPU·h more" I checked against the design text and the first package's numbers and accepted all of them; I withdraw the sentence I gave the author on 11-14, "before the freeze, first fix the number of packings per unit; adding one packing per unit costs about 120 GPU·h more".

## 17. Differences from v0.3 (2026-11-14, after the AA submission)

| # | Change | Location |
|---|---|---|
| 1 | States that the 24 AA runs were submitted on the author's instruction, before the freeze and the registration; deleted "the design freeze precedes production, for both AA and CG" and rewrote it as the actual order and what preserves blinding | Sections 0, 7, 12, 13; Section 14 item 6 |
| 2 | Completion status of the engineering items written item by item, including the two places not achieved (item 4 not rerun on pseudo-label data; item 8 not holding for AA) | Section 11 |
| 3 | The matched CG inputs use E11's calibrated water counts | Section 6 |
| 4 | The budget section adds facts: the numbers used in the AA authorization file, the single-job time limit, the rehearsal row unused | Section 9 |

Not changed: Sections 1–5 (question, scope, reading method, the three prediction rows and the matched CG expectation, interpretation rules and joint outcome table, the 5.4 replay and the 5.5 proposed item), the matched CG duties and NVT setting of Section 6, Section 8, the cap numbers of Section 9, and Section 10.
