# Atomistic conformational intervention (WFD two-ring distance): design v0.4.1

ROOT, 2026-11-21. Readers: execution line (freezing and execution), the author (scope and compute time). **Status: a minimal revision of the reporting conventions of v0.4; the effective status is governed by `production/locks/SCIENCE_LOCK.json` and the formal reader registration. At the time of writing there was no production, and no contact results of any restrained run had been read.** v0.4 and v0.3 are kept unchanged. This round does not change the intervention, the sample, the counting, the windows, the geometry gate, the τ/H/J primary judgments or the reference cell table; it only tightens the objects of the conditional comparison in Section 8, the use of the leave-one-out error and the corresponding text, and records the explicit resource authorization for this package.

## 0. What this package adds to the paper

The registered result of C is: for the same pair of sequences, the two force fields give opposite contact directions, and of the three extrapolation rules only "two-site use in pure systems" is compatible with both force fields. This is a conditional prediction. On top of it, this package adds one atomistic-level intervention test, which asks:

> Do two models that give opposite predictions for the unrestrained system still have a common, operable response; which disagreements can this operation narrow, and which differences does it leave that cannot be carried by the distance population?

It gives the paper three things:

1. **A controlled intervention response.** Within the same model, when the two WFD rings are pushed closer together or pulled apart, does the bias of the contact direction move accordingly (first question)? If it holds in both force fields, one can write: the strict-dual bias can be tuned by an explicit intramolecular operation, and the two force fields respond in the same direction. This refers to a shift of the bias, not to "which side more often forms the strict dual" having already swapped; the latter depends on the separate values of the near and separated arms.
2. **The effect of the intervention on the model disagreement.** Whether the difference between the two force fields narrows under the same intervention (second question), with a distance-resolved table showing in which distance cells the difference is concentrated and how the values change after the statistical weights are unified (Section 8).
3. **A conditional prediction fixed in advance.** Fix the direction in each distance cell from the unrestrained C data, substitute the distance population actually obtained under restraint, compute a predicted value for each restrained run, and compare it with the observed value. It reports: with the actual post-operation contact-record population as input, how large a prediction residual the conditional relation of the old natural trajectories produces for the post-operation readings that have reference support; the mismatch itself does not identify a specific mechanism.

This package mainly serves the combination of C (from pure systems to unlike contacts) and D (model representation and chain environment); B (local use and global organization) remains an independently measured organizational consequence and is not linked into a mediation chain.

Boundaries (stated only this once): this package does not rule on which force field is closer to the real peptides, does not expand the sequence scope, and does not establish consequences at the organizational or materials level; if the intervention narrows the difference, this shows that this coordinate can tune the disagreement, which is not the same as identifying the mediated share of the natural population difference.

## 1. Scope (set by ROOT, unchanged)

- 24 formal mixed trajectories: 24 WFD + 8 WDF; two configurations, AA-C and AA-F × two arms, near and separated × six common starts. 600 ns each.
- No other mixing ratio, no restrained pure WFD, no added seeds, no additional packings added according to results, no parameter tuning based on new contact directions.

## 2. Geometric operation (unchanged)

- Near arm: upper wall 0.60 nm. Separated arm: lower wall 0.70 nm, upper wall 0.95 nm. These are empirical geometric target ranges, not two established natural conformational states.
- Reference points: geometric centres of the ring heavy atoms (nine for Trp, six for Phe), consistent with the registered reader; pull-group weights are 12.011/m (12.01/m for AA-F).
- The walls are flat-bottomed: no force inside the range, a harmonic restoring force outside the wall.

## 3. Gradual application (unchanged; measured on the cluster)

| Period | Near-arm upper wall | Separated-arm upper wall | Separated-arm lower wall |
|---|---|---|---|
| 0–1 ns | moved linearly from 1.25 nm to 0.60 | moved linearly from 1.25 nm to 0.95 | 0.70 (below all start distances; exerts no force) |
| 1–10 ns | 0.60, adaptation | 0.95, adaptation | 0.70 |
| 10–300 ns | primary window | primary window | — |
| 310–600 ns | time-horizon check | time-horizon check | — |

- Implementation: for each molecule, one distance coordinate x with zero force constant and one `transformation` coordinate y = x − A·max(0, 1 − t/1000), with the wall placed on y; A = 0.65 (near) or 0.30 (separated). A single TPR; the clock counts continuously from the production start of the parent run.
- r2 pilot (cluster, GROMACS 2026.0, GPU): maximum deviation of the transformation column from the formula 5.0×10⁻⁶ nm; maximum excursion beyond the moving wall during wall contraction 0.018–0.022 nm (at the 50000 setting).

## 4. Force constant: 50000 kJ mol⁻¹ nm⁻² (set by ROOT)

r2 pilot, 10–15 ns, per case 24 WFD × 501 time points:

| Configuration, arm | 5000: beyond target by more than 0.02 nm | 50000: beyond target by more than 0.02 nm | 50000: strictly within range | 50000: pull energy per WFD / kJ mol⁻¹ |
|---|---:|---:|---:|---:|
| AA-C near | 3.410% | 0.033% | 96.07% | 0.044 |
| AA-C separated | 4.375% | 0.017% | 94.91% | 0.072 |
| AA-F near | 9.681% | 0.017% | 95.08% | 0.061 |
| AA-F separated | 3.061% | 0.033% | 94.27% | 0.068 |

- The setting was chosen only on boundary excursions, pull energy and numerical health; no contact direction was read. What 50000 holds is the wall, not the position within the range.
- Speed (single lane, 8 threads): wall-free reference 1072 (AA-C), 959 (AA-F) ns/day; near arm 863, 896; separated arm 760, 816.

## 5. Geometry gate on the WFD distance (unchanged); passing the gate is not a production condition for the separated arm (set by ROOT)

**The gate checks only one intramolecular distance distribution of WFD**; it does not unify WDF conformations, the ring-plane orientations of the two partners or the surrounding environment; it is operational comparability, not conformational equivalence of the two systems.

- Three items: within an arm, mean difference between the two configurations ≤ 0.02 nm; 0.05 nm histogram overlap coefficient ≥ 0.85; fraction beyond the target by more than 0.02 nm ≤ 1%, judged run by run (if any one of the 12 runs exceeds it, that item fails).
- Two populations computed separately: all WFD molecule-frames, and unlike contact records; each run is normalized first, then the six runs are weighted equally.
- The complete primary window determines the conclusion; the two half-windows (the registered 2891 static time points split into the first 1445 and the last 1446) and the shifted window are reported alongside, not merged.
- These two implementation readings, run-by-run judgment and the half-window split, have been confirmed as acceptable by ROOT.

**Decided**: keep the original intervention and the original gate; the separated arm does not need to pass the gate before production. If the gate is not passed, tighten the interpretation, do not delete results: still report the response and the configuration gap under that bias, only do not write "under the same conformational conditions the two models have converged". Do not repeatedly change the intervention in order to obtain the strongest interpretation for the second question.

**Known risk to be accepted before production**: a clear intervention response may be obtained without obtaining evidence that the separated-arm populations are comparable.

| Source | Mean difference between the two configurations / nm | Overlap coefficient | Against the first two gate items |
|---|---:|---:|---|
| r2 pilot separated arm, 10–15 ns, one parent run each | 0.036 | 0.809 | both fail |
| Same, 5–10 ns | 0.041 | 0.760 | both fail |
| Unrestrained C data, conditional distribution within the far range, six runs equally weighted (molecule-frames) | 0.022 | 0.858 | mean difference slightly over the line, overlap just passes |
| r2 pilot near arm, 10–15 ns | 0.010 | 0.919 | both pass |
| Unrestrained C data, within the near range (molecule-frames) | −0.001 | 0.907 | both pass |

- The first two rows and the fourth row are only single-parent-run previews; single-molecule means correlate 0.54–0.79 between two adjacent 5 ns windows, and 15 ns is not enough to show equilibration.
- In the pilot, the AA-C separated arm leans toward the lower side and AA-F more toward the upper side; unrestrained AA-F has 8.8% of molecule-frames beyond 0.95 nm (AA-C 0.5%). This marginal-distribution difference is compatible with the pilot observation, but it cannot be used to assert that those molecules were pushed to the inner side of the upper wall; its origin, and whether it persists in the formal long window, have not been determined.

## 6. Readings (registered functions called unchanged)

- The raw arrays of each run are produced by the registered raw reader `reader_c/aa/read_hetaa.py` (unchanged; the digests of the three files enter the registration, and each array is checked one by one).
- Counting and readings call the functions registered in the C package: `hetero_tables.build`, `hetero_readout.window_readings/successor/species_O` (e902cfbe, ad32e333). X = WFD, Y = WDF; Δ′ = WDF strict-dual share − WFD strict-dual share in the unlike pool.
- All report-only items of the registered readings are kept per run and per window.
- Local replay: for the registered arrays of the 12 parent runs, the Δ′, WFD strict-dual share and g computed by this entry have a maximum difference of 0 from the registered readings.

## 7. Judgments (formulas unchanged)

The sample unit is the six common starts of each configuration; the number of frames does not add degrees of freedom.

**First question (judged once per configuration, original primary window)**: τ_i = Δ′_near(i) − Δ′_far(i); two-sided 95% t interval of the six τ (5 degrees of freedom).
- Interval entirely negative and at least 5/6 negative: expected response supported; entirely positive and at least 5/6 positive: reversed response; contains 0: unresolved; excludes 0 but fewer than 5/6 with the same sign: listed separately as "mean direction and start consistency not jointly satisfied".
- The mean and interval of each arm are given alongside. Support for τ only shows that the bias moves with the operation; the Δ′ of the two arms can both be positive or both be negative.

**Second question (judged once per arm, original primary window)**: G(a) = mean[AA-F] − mean[AA-C].
- For each start, first compute z₋ = Δ′_a − Δ′_U and z₊ = Δ′_a + Δ′_U; H = G(a) − G(U) and J = G(a) + G(U), each with the Welch 95% interval of the two groups of six z.
- Only if the upper bound of H < 0 and the lower bound of J > 0 is it labelled "absolute configuration gap reduced"; otherwise it is recorded as "no support obtained for absolute gap reduction". The latter may come from insufficient precision and does not mean that the difference persists; the G(a) of that arm and its interval are given separately.
- The unrestrained reference takes the per-run values of the registered readings: G(U) = +0.1211, Welch 95% interval +0.0656 to +0.1766. The program does not automatically flip the direction.
- Each arm's conclusion carries that arm's geometry-gate conclusion: only if the gate is "comparable" is "gap reduced" written as "under this intervention, with the WFD distance populations meeting the prespecified comparability standard"; otherwise write "under the bias actually applied".

**Report only, no conclusion**: same-start paired differences near − U and far − U; the two batches listed separately; the shifted window (with its own registered reference); τ of the first and second halves of the original primary window.

**Reading order**: at the end of the geometry stage, the sha256 of the output is fixed; the direction stage must supply this digest and check it before opening anything.

## 8. Distance-resolved direction table (added with ROOT's agreement; report only, no conclusions, no intervals; cannot replace the geometry gate)

It is a re-comparison of existing records, not a conversion of the two systems into the same conformational population.

**Record pool and cells**: the full pool of registered unlike contact records (one time point of the primary or shifted window, one WFD, one WDF, nonzero contact mask). Records are assigned, by the ring-centroid distance of the WFD in that record, to the gate's 26 fixed cells: 24 cells of 0.05 nm over 0.30–1.50 nm, plus one cell each below 0.30 nm and above 1.50 nm. Out-of-range records stay in their respective cells. Per run, per cell, three integers: number of records, number of WDF strict duals (masks 3, 12), number of WFD strict duals (masks 5, 10). The sum over all cells must equal the registered denominator and the two strict-dual counts; the program checks this run by run.

**Three steps side by side (per arm, per window)**:
1. *All records*: Δ′ and the configuration gap of the registered readings, as is.
2. *Keep only common-support cells, no reweighting*: common support = cells in which each of the 12 runs of that arm has no fewer than 200 records. 200 is a computability line; it does not represent 200 independent samples.
3. *Common distance weights on the same set of retained records*: weights = the average of the 12 runs' record fractions within common support.

Each run reports three values and the record coverage; each configuration gives the mean and range; the configuration gap gives three point values plus two items, "change from deleting some records" and "change from reweighting". The common weights are estimated from these 12 runs themselves, so no Welch interval is given for the weighted values and no label is assigned; if an interval is needed later, how to propagate the uncertainty of the weights must be written down first.

**Conditional prediction (fixed before reading the new directions)**:
- Reference: the 12 registered, unblinded unrestrained C parent runs. In each configuration and each window, cells in which all six parent runs have no fewer than 200 records count as "referenced"; the within-cell direction is the mean of the six.
- Prediction: predicted value of each restrained run = the reference within-cell directions weighted by that run's own within-cell record counts (using only referenced cells), and report how many of that run's records these cells cover.
- It takes as input the distance population of the unlike contact records actually formed under restraint (not only the whole-box molecular conformational population); it is computed in the geometry stage and fixed together with the geometry output; it is not a complete pre-production numerical prediction, nor does it predict whether contact occurs or the total amount of contact.
- Comparison: observed − predicted on the same set of cells, run by run; for each configuration and each arm, give the mean and range. Predicted/observed contrasts between configurations and near − far are all explicitly labelled “conditional contrasts within the respective reference support”, with the referenced cells, the per-run coverage and the coverage range listed beside the same table. The reference supports of the two configurations differ, so the configuration contrast is not a comparison on a common distance domain; none of these conditional contrasts can replace the full-pool G or τ of Section 7.
- Reference scale: using the other five parent runs of the same configuration to predict the sixth (leave-one-out), the range of observed − predicted is, in the original primary window, AA-C −0.0528 to +0.0803 and AA-F −0.0282 to +0.0295; in the shifted window, AA-C −0.0693 to +0.0963 and AA-F −0.0574 to +0.0286. The six leave-one-out residuals share training data; they are only an empirical error magnitude among existing natural trajectories, not a prediction interval with guaranteed coverage, an equivalence band or a decision gate. Residuals and this empirical range are reported side by side; no compatible/incompatible or relation-changed label is assigned according to whether a value is inside or outside the range.

**Current status**: implemented and tested (Section 12). The reference cell table `readout/reference/C_REFERENCE_CELLS.json` (5306b2a7) is generated from the registered arrays and checked run by run against the registered denominators; the maximum deviation of Δ′ is 2.8×10⁻¹⁷; it is a candidate item, and ROOT is asked to fix it into the science lock. Referenced cells: AA-C primary window 0.35–0.95 nm, shifted window 0.35–0.85 nm; AA-F primary window 0.40–1.20 nm, shifted window 0.40–1.05 nm. Therefore the AA-C separated arm has no reference for records above 0.85 nm in the shifted window, and its coverage will then be clearly below 1.

## 9. Parent-run binding and initial states

- Source binding of the 12 parent runs passed 12/12 (`parents/PARENT_BINDING.json`, f1b00448); ROOT separately checked the particle initial states of the checkpoints and the original production TPRs.
- The 24 production inputs have been built. Locally, TPRs were built one by one with GROMACS 2026.2 using the runner's commands: zero NOTEs, zero WARNINGs; the coordinates, velocities and boxes of the 24, 2,837,592 numbers in total, are all identical to the parent checkpoints and parent production TPRs at export precision; the start is step 0; `ld-seed` is a new value. The processed mdp differs only in `ld-seed` and the pull options (`gen-seed` is redrawn by every grompp and is not used under `gen-vel = no`, so it is not counted), and the processed topology is byte-identical; locally, these two items were compared against a copy rebuilt from the parent inputs, because the parent runs' processed files exist only on the cluster.
- The cluster rebuilds the TPRs with 2026.0. The same check is written into the slot driver: before production of each run starts, it is repeated on the node against the originals in the parent-run directory; if it does not pass, the run is not started.
- A common initial state does not mean identical thermostat and barostat internal variables or random streams; trajectories are not guaranteed to be reproducible.

## 10. Interpretive limits

1. An intervention response is not a direction reversal: when τ is supported, the Δ′ of the near and separated arms can have the same sign.
2. A positive separated arm only describes the direction of that arm; it cannot by itself prove that the direction reversed relative to the unrestrained system, nor can it by itself explain the configuration disagreement.
3. "No support obtained for absolute gap reduction" is not equivalence, not evidence that the difference is unchanged, and not the same as the difference persisting.
4. In the unrestrained system there is still mass in the transition band and above 0.95 nm; the WDF distance and the angle between the two partners are not controlled. The natural system cannot be written as a proportional mixture of near and far states, nor can the entire disagreement be attributed to the proportions.
5. Applying the bias to all WFD simultaneously is a component-level operation, not a direct single-molecule effect.
6. If the operated value and the natural observed value in the same cell are close, this indicates compatibility under the measured conditions and is not sufficient to confirm a natural mechanism; if they are not close, this also cannot be attributed to any single item alone (WDF geometry, orientation, environment and contact membership may all change at the same time).
7. The intervals, the definitions of Section 8 and the tabulations of Section 15 all came after the existing C contact results were exposed; they are disclosed as design development and are not called blind selection.
8. Passing the gate does not attribute the remaining difference to intermolecular interactions; failing the gate does not mean that the arm has no information.

## 11. Correspondence between results and paper sentences

| Result | May write | Do not write |
|---|---|---|
| First question supported in both configurations | Pushing the two WFD rings closer together or pulling them apart moves the contact-direction bias toward the same side in both force fields: the strict-dual bias can be tuned by this intramolecular operation, and the two force fields respond in the same direction | Which side more often forms the strict dual has swapped; direct single-molecule effect; the direction for real peptides |
| In one configuration the near-arm Δ′ interval is entirely negative and the separated-arm interval entirely positive | In that configuration the direction reverses with the operation | Extrapolating from this to the other configuration |
| An arm has "absolute configuration gap reduced" and that arm's gate is comparable | Under this intervention, with the WFD distance populations meeting the prespecified comparability standard, the direction difference between the two configurations is smaller than when unrestrained; this supports that this distance intervention can tune the configuration disagreement (ROOT-set sentence) | Under the same conformational conditions the two models have converged; the natural conformational population has been identified as the mediator |
| An arm has "absolute configuration gap reduced" but that arm's gate is not comparable | Under the bias actually applied, the direction difference between the two configurations is smaller than when unrestrained | "Under conditions of comparable distance populations" |
| Near-arm gap reduced, no support obtained for reduction in the separated arm | Near arm: write according to one of the two rows above; separated arm: write "no support obtained for configuration-gap reduction" and give the value and interval of the separated-arm configuration gap | The separated-arm difference persists (unless the interval of the separated-arm configuration gap excludes zero); the disagreement comes only from the far state; the remaining difference is attributed to intermolecular parameters |
| Both configurations show an intervention response, but no arm shows gap reduction | Both configurations show an intervention response, but the current data have not obtained support for configuration-gap reduction (ROOT-set sentence) | Conformation is insufficient to explain |
| An arm has "consistent sign" | Under that arm's bias the two configurations have the same direction | The configuration gap has been reduced |
| The two configurations respond in opposite directions | The conformation-to-contact response itself depends on the model representation | Attributing everything to the proportion difference |
| Unresolved, manipulation not achieved, or plan incomplete | Unresolved by the current design | Any attribution |
| Section 8 three steps | The values, ranges and coverage of the three steps; how much change deleting records and reweighting each bring | Writing the statistical correction as the two systems' populations already being comparable; using it in place of the geometry gate |
| Section 8 comparison of conditional prediction and observation | Report the prediction, observation, residual and coverage within reference support, alongside the leave-one-out error magnitude of the natural parent runs | Giving pass/equivalent/compatible labels from the range of the six leave-one-out residuals; substituting the conditional contrast for the full-pool G or τ |
| A large conditional-prediction residual appears in Section 8 | Report the size of the mismatch of this conditional prediction in the post-operation records and the support range | Confirming, solely on the basis of exceeding the empirical range, that the within-cell relation or the molecular mechanism has changed; identifying which item changed |

## 12. Engineering status

| Item | Content | Evidence |
|---|---|---|
| Statistics entry `readout/intervention_entry.py` (6f506dc9, unchanged this round) | τ, H, J; rejection checks ST1–ST5; two batches listed separately, paired differences, shifted window with its own reference; carries the geometry gate | Self-tests 44/44; all eight kinds of deliberate breakage were caught by the corresponding tests |
| Two-stage reading `readout/read_intervention.py` (r3; digest and this round's tests in the formal registration) | Geometry stage: gate, per-cell record counts, common support and common weights, conditional prediction; output digest fixed at the end of the stage. Direction stage: check the digest first, then read; registered functions unchanged; the Section 8 three-step table and the prediction comparison. Arrays must be written by the registered raw reader | Existing evidence from v0.4/r2: self-tests 32/32 (including replay of the 12 parent runs); command-line end-to-end 28/28, including eleven rejection cases (no lock, contract not in the package manifest, entry or reference table not the registered version, geometry not done, no digest given, digest mismatch, geometry output altered afterwards, geometry output from other arrays, arrays not written by the registered raw reader, arrays not matching the receipt, output directory already exists); maximum differences of the three-step table and the conditional prediction from an independent recomputation 2.8×10⁻¹⁷ and 0 |
| Reference cell table `readout/reference/C_REFERENCE_CELLS.json` (5306b2a7, candidate) | Full-pool per-cell counts of the 12 unrestrained parent runs and the reference direction of each cell | Generated by `make_reference_cells.py`; the replay test re-derives it from the arrays and it is equal item by item |
| Production package `production/package/` (manifest ac8af010, 462 files; local only) | The runner is byte-identical to that of the C package; the slot driver in turn takes the parent preparation, passes the frozen validator, builds the TPR, checks the initial state, runs production, and on completion writes the pull-output digest | 24/24 TPRs built locally with parent initial states checked; mechanism tests 23/23 (pause, continuation, pull-output continuity, three rejections, five checks of the pull-output digest) |
| Submission script `package/driver/submit_lanes.sh` | Requires this package's own authorization file, stating the cumulative quota (an integer, or explicitly no upper limit) and the per-slot time limit; authorizations of other packages are not carried over | Mock-scheduler tests 11/11 |
| Technical collection and acceptance `production/accept/` | One snapshot, packed retrieval, acceptance run by run according to the runner's verdict; runs with a failure or interruption in their segment records are not automatically accepted | 27/27: real local production TPRs plus synthetic completion receipts, each deliberate breakage caught by the corresponding rule; including one case, "all digests consistent but the TPR comes from another parent run", detected by local re-checking |
| Raw post-read `production/postread/` | Calls the registered raw reader run by run on compute nodes; first checks the package, the lock, the final states of the 24 runs and the whole-file digests of the five production files; reading results are bound to the accepted production files | 18/18 (gates and bookkeeping, synthetic files); the registered reader fails as expected on stand-in trajectories and makes the entry stop. The step of reading real trajectories cannot be tested locally |

r3 changes only report fields and text, not the primary judgments or raw counts; the archived r2 sources remain in `readout/archive_r2_reviewed_20261121/`. The r3 tests and digests are registered separately; the r2 test counts in the row above are not claimed as r3 results.

Cannot be tested locally and count as tested only on the cluster: the real EM/NVT files of the parent runs passing the frozen validator; production with pull launched through the runner under 2026.0; the real transfer of the collection script; post-read reading of real trajectories.

## 13. Differences from v0.3

- Section 8 rewritten: the record pool is the full registered pool, and out-of-range cells are kept; the three steps all records, common support and common weights are shown side by side with coverage reported; no intervals, no labels; added the conditional prediction fixed before reading and the leave-one-out reference scale; changed from "not yet implemented" to implemented.
- Removed three premature conclusions: a response is not a reversal (Sections 0, 7, 10, 11); "no support obtained for reduction" is not "the difference persists" (Sections 7, 10, 11); closeness within the same cell is not confirmation of a natural mechanism (Sections 8, 10, 11).
- Section 5: passing the gate is not a production condition for the separated arm (set by ROOT); the wording "physically comparable" is no longer used.
- Section 7: the digest of the geometry output is fixed at the end of the stage, and the direction stage checks it first.
- Section 15 switched to tabulation of the full registered pool, stating that it is a post hoc descriptive decomposition that depends on conventions; the v0.3 numbers came from an old cell table containing only records within the 0.30–1.50 nm range and were not filtered by the 200-record rule.
- Sections 12, 14: authorization must be given separately for this package; added the technical collection, acceptance and raw post-read entries.

## 14. Freezing, authorization and submission order

1. **ROOT**: re-check the definitions and implementation of Section 8 of this version; fix the reference cell table into the science lock; freeze the design, and issue the science lock and the reader registration (fields are written in the file headers of `readout/read_intervention.py` and `production/postread/postread_ci.py`).
2. **The author explicitly authorized this package on 2026-11-21** (original reply: “Agreed, authorized within the above scope”; for the complete scope and manifest binding see `production/locks/AUTHORIZATION_CI.json`):
   - Fixed at 24 runs of 600 ns each, no hard upper limit on cumulative GPU·h; no expansion of sequences, ratios, seeds or endpoints.
   - At most 8 GPUs in parallel, each slot 1 GPU + 8 CPUs; 96 hours per single slot job. A normal pause may be continued from the run's own checkpoint; failure or a restart from zero requires separate approval.
   - Post-read dry-run 1 hour, formal 2 hours; the post-read uses only the CPU resources of a 1-GPU quota, at most 4 single-core readers, still counted toward this package's cumulative usage.
   - Submission only after the science lock and the formal registration have passed. No automatic unlimited resubmission; before each submission verify identity, existing state and cumulative usage. No cumulative upper limit does not mean unlimited scope or holding GPUs idle.
   - The pilot extrapolation of about 416 GPU·h and about 50–55 hours per slot is still only an estimate, not a guarantee, and does not constitute authorization for additional experiments.
3. **On-site execution order** (interactive login via the official client; no credentials stored in the project):
   - read-only check of the real preparation files of the 12 parent runs, the binding digests and `md.effective.mdp/top`;
   - upload and check the package digest and per-file manifest; place this package's science lock, reader registration and authorization; trial-submit slot by slot with the actual 96-hour parameters; submit after checking for same-named jobs and the account's GPU occupancy;
   - after the jobs start, check the real parent-preparation validation, the initial states of the new TPRs and one technical collection; queued is not reported as running;
   - after the 24 runs complete technically, perform acceptance, then post-read according to the registration, fix the geometry output, and only at the end open the direction statistics;
   - the recovery of the two monomer runs does not constitute a new authorization for scientific analysis in this package.

## 15. Planning tabulations of existing data (post hoc, unregistered; descriptive, not results, not causal shares)

Source: the full registered pool of the 12 unblinded unrestrained C parent runs (24 WFD + 8 WDF, six runs per force field), binned by WFD ring-centroid distance (reference cell table, 5306b2a7). Program and output: `existing_data/planning_from_reference_cells.py` (0ead12b6), `.txt` (7104e890). By WFD distance, no records fall outside 0.30–1.50 nm in either window; what the old cell table used in v0.3 missed were records whose WDF distance was out of range (at most 73 per run per window).

**Direction per cell** (original primary window; cells in which all six parent runs have no fewer than 200 records; mean of the six):

| WFD ring-centroid distance cell / nm | 0.40–0.45 | 0.45–0.50 | 0.50–0.55 | 0.55–0.60 | 0.60–0.65 | 0.65–0.70 | 0.70–0.75 | 0.75–0.80 | 0.80–0.85 | 0.85–0.90 | 0.90–0.95 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AA-C | −0.130 | −0.110 | −0.093 | −0.066 | −0.045 | −0.036 | −0.004 | +0.041 | +0.077 | +0.098 | +0.113 |
| AA-F | −0.085 | −0.096 | −0.081 | −0.002 | +0.023 | +0.059 | +0.124 | +0.168 | +0.204 | +0.225 | +0.217 |
| AA-F − AA-C | +0.045 | +0.015 | +0.013 | +0.064 | +0.068 | +0.095 | +0.128 | +0.127 | +0.127 | +0.128 | +0.104 |

- In both force fields, the within-cell direction overall turns from negative to positive as the ring distance increases; within the same cell the two force fields do not coincide: the difference is 0.013–0.015 in the two cells where the main peak lies and 0.10–0.13 in the five cells of the far range. The shifted window has the same trend.

**Two levels must be kept apart**:
- *The proportions entering each distance region differ.* The fraction of unlike records falling in the far range (0.70–0.95 nm) is AA-C 7.8%, AA-F 30.6%; in the near range (< 0.60 nm), 75.1% vs 49.5%.
- *The direction also differs within the same distance cell.* See the last row of the table above.

**Descriptive split of the unrestrained configuration gap G(U)** (an identity; the "population part" varies with the convention):

| Window | G(U) | Population part: symmetric form | Population swapped first (using AA-C within-cell directions) | Population swapped last (using AA-F within-cell directions) |
|---|---:|---:|---:|---:|
| Original primary window, four classes | +0.1211 | +0.0591 (49%) | +0.0405 (33%) | +0.0776 (64%) |
| Original primary window, 26 cells | +0.1211 | +0.0635 (52%) | +0.0504 (42%) | +0.0765 (63%) |
| Shifted window, four classes | +0.1021 | +0.0317 (31%) | +0.0265 (26%) | +0.0369 (36%) |
| Shifted window, 26 cells | +0.1021 | +0.0351 (34%) | +0.0300 (29%) | +0.0402 (39%) |

- Wording that may be kept: about half in the original primary window and about one third in the shifted window, as a post hoc descriptive decomposition. It depends on the binning, the record pool and the decomposition convention (between 33% and 64% in the original primary window depending on the order); it is not a causal share produced by geometry.
- Swap table (within-cell direction × population weights, four classes): original primary window AA-C×AA-C −0.0765, AA-C×AA-F −0.0360, AA-F×AA-C −0.0330, AA-F×AA-F +0.0446; shifted window −0.0865, −0.0600, −0.0213, +0.0156. In both windows the only positive entry is the one cell "AA-F directions with AA-F population".

**What the three steps side by side look like on the unrestrained data** (12 parent runs; a method demonstration, with no guarantee of the magnitudes on the restrained data):

| Window and range | Common-support cells | Configuration gap: all records | Common support only | Common weights | Coverage (AA-C; AA-F) |
|---|---|---:|---:|---:|---|
| Original primary window, within the far range | five cells, 0.70–0.95 nm | +0.1397 | +0.1397 | +0.1255 | 1.000; 1.000 |
| Original primary window, within the near range | four cells, 0.40–0.60 nm | +0.0243 | +0.0233 | +0.0263 | 0.982–0.990; 0.990–0.995 |
| Original primary window, full distance range | 0.40–0.95 nm | +0.1211 | +0.1031 | +0.0546 | 0.977–0.990; 0.885–0.955 |
| Shifted window, within the far range | three cells, 0.70–0.85 nm | +0.1340 | +0.1284 | +0.1228 | 0.844–0.945; 0.712–0.901 |
| Shifted window, within the near range | four cells, 0.40–0.60 nm | +0.0587 | +0.0579 | +0.0565 | 0.981–0.991; 0.966–0.995 |
| Shifted window, full distance range | 0.40–0.85 nm | +0.1021 | +0.0842 | +0.0650 | 0.978–0.987; 0.846–0.961 |

- Reweighting within the far range moves the value by only about one tenth (original primary window −0.0142); this does not show that the conformational population has little effect on the overall difference: reweighting over the full distance range moves it by −0.0485. The former only changes the position weights within the far range; the latter simultaneously changes the weights of the distance regions within common support and the weights within the ranges, and cannot be attributed solely to a change in the proportions entering the near and far ranges.
- In the far range of the shifted window, the two AA-C cells above 0.85 nm have fewer than 200 records, so only three cells can be kept and coverage drops to 0.71–0.95; the shifted-window numbers given in v0.3 were not computed by this rule.

**Magnitude check (conditional, not a prediction, does not enter any criterion)**: if the restrained arms reproduce the within-class means of the four classes, τ is about −0.13 (AA-C) and −0.26 (AA-F); near-arm Δ′ is negative in both, separated-arm Δ′ positive in both; the near-arm configuration gap is about +0.02 and the separated-arm one about +0.15. The between-run standard deviations of the registered readings are 0.050 and 0.034. Whether the restrained arms reproduce these values is exactly what is to be tested.

## 16. v0.4.1 minimal revision record

- The original v0.4 bytes are preserved; the production manifest, intervention inputs, sample and the Section 7 primary judgments are unchanged.
- Section 8 and the automatic output synchronized: LOO serves only as a descriptive error magnitude; prediction contrasts are bound to their respective reference support and coverage and are not mixed into a full-pool comparison.
- Sections 0, 5, 10, 11, 15: premature mechanistic conclusions withdrawn; Section 14 records the author's authorization specific to this package; the old C authorization was not carried over.
- The reference cell table remains fixed as SHA256 `7f5f3d33cfe8f7ee223a946d312563f6263da0a1dfee37752c2a3e486a7fd5c7`; the formal freeze time and all program digests are governed by the lock files.

