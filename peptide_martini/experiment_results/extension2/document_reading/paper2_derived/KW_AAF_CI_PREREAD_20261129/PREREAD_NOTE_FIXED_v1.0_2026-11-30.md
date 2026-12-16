# KWW/WKW two-configuration component intervention | Primary preread note (final v1.0)

Status: frozen. ROOT (Codex /root) independently reviewed and approved it before formal submission. Source: execution line master draft v0.3, §19.343–19.347; the original is retained. Companion final documents: in the same directory, `PREREAD_SUPPLEMENT_BRIDGE_FIXED_v1.0_2026-11-30.md` and `PREREAD_ADDENDUM_TWO_CONFIG_FIXED_v1.0_2026-11-30.md`; the technical acceptance rule is in `../KW_PRODUCTION_20261130/TECH_ACCEPTANCE_RULE_FIXED_v1.0_2026-11-30.md`. This document is not a compute-time authorization or a production acceptance.

## 1. The three questions to be answered

| Question | Readout that can support a judgment | Where it is written |
|---|---|---|
| 1. Can the joint interface of the second pair be changed by the operation | Within each configuration, ΔM, the short-arm minus middle-arm joint-layout share among contacting KWW–WKW molecule pair–times, paired within the same parent start | Sections 4–7 of this document |
| 2. Does the model divergence of the first pair recur in the second pair | D = ΔM(AA-F)−ΔM(AA-C) and its interval; "similar own-occupancy increments" must be judged separately on the denominator of all pairing opportunities | Finalized two-configuration document |
| 3. When the joint interface becomes more frequent, is it accompanied by the partner more often using its second ring | Second-ring participation given a bridge R, strict one-sided dual, three-edge, four-edge | Finalized topology document; descriptive items designated before reading, not promoted to primary decision; shown whether or not they have the same sign as the first pair |

**Each of the three numbers answers one question; write them item by item.** ΔM answers whether the joint interface changes, D answers whether the two configurations differ, R answers how the interface is allocated internally. If D is clear and R unresolved, or the reverse, write each as it is; do not judge the two questions together as unresolved, and do not use one of them to draw a conclusion for the other.

Origin: in the natural boxes of the same system, the joint-layout share is higher when the KWW ring distance is in the short band (AA-F all six starts positive; AA-C three positive, three negative). However the same set of natural trajectories is stratified, it cannot separate "KWW's conformation changed the interface" from "some encounter environments simultaneously favor short ring distance and joint layout"; the component bias tests the total response of interface composition to this operation and cannot identify the direct effect of a single molecule. In the first pair, the joint share in AA-F rose while the proportion of second-ring participation given a bridge fell, and the joint-share responses of the two configurations differed; the second pair tests how far these understandings carry into another sequence composition.

This pack does **not answer**:
- Which force field is closer to the real peptide.
- **The direct difference between the two force fields at identical conformation.** The two configurations apply the same nominal bias, and the realized ring-distance distributions differ (in the pilot, 55.1% of the contacting records of the AA-C short arm were at 0.70–0.75 nm; for AA-F, 31.3%). What is compared is "each configuration's total response after the same nominal bias is applied".
- Sequence rules or predictions for unseen sequences. The natural data of the second pair have already been seen and are used as references; this is not a blind prediction starting from sequence; its controlled layouts have not yet been read, so the interpretation established for the first pair is still a prospective test.
- Robustness to concentration, ratio and system size.

## 2. System and operation (the pack has been built accordingly; production pack manifest digest bc1f6bf2…b16a)

- Two configurations: AA-F (ff19SB/OPC) and AA-C (CHARMM36/the TIP3P supplied with that force field); each 24 KWW + 8 WKW, 32 peptides, nominal 300 mM, 303 K.
- Twelve parent states: the NPT final states used as production starts of the natural pack `hetaa__K24W08__{AA_F,AA_C}__N32__HIGH__{A,B}__p{1,2,3}`. Each parent state generates two arms, short and middle, and the two arms share the same initial state. The file digests of the twelve parent states are identical, one by one, to those on the cluster and to those registered in the accepted readout; coordinates, velocities, box are identical value by value to the parent production input; starting ring distance 1.11–1.21 nm, and the walls exert no force at time zero.
- Short arm: zero-wall-potential interval 0.51–0.74 nm; middle arm: 0.86–0.99 nm. Flat-bottom walls, force constant 50,000 kJ mol⁻¹ nm⁻²; the two walls start from 0.00 and 1.40 nm, move linearly to the target within 1 ns and are then held. Only the ring-centroid separation between Trp2 and Trp3 of the 24 KWW is restrained; the 8 WKW and any intermolecular distance are not restrained.
- **Force application and acceptance are separate**: each wall was moved 0.01 nm inward into the band; acceptance still follows the original target bands [0.50, 0.75) and [0.85, 1.00) nm. The inset is part of the design.
- The setup is the same as in the two technical pilots that passed (jobs 1897815, 1897819): the production inputs of the two A/p1 parent states differ from the pilot inputs only in step count and random seed, and the indices are byte-identical.
- Each run is 600 ns (300 million steps), with the same output intervals as the parent run (peptide coordinates, ring distance, wall force every 10 ps). Each run uses a new random seed (same rule as the first-pair production pack, written in the pack's `contract/DESIGN.json`); the processed parameters differ from the parent run only in seed and pull terms, and the processed topology is byte-identical to the parent run (all 24 checked on the cluster target version).
- Pilot trajectories do not enter the production statistics; A/p1 is restarted in production from the same parent state.
- No parent starts, sequences, ratios or duration are added; 600 ns is the endpoint.

## 3. Three things accepted separately: setup health, geometric coverage, whether the numerical references still apply

For each trajectory and each window, before any layout readout, only technical quantities are read:

1. **Setup health**: endpoint, energy and temperature/pressure, constraints and wall forces, no fatal errors; ring distance checked by two routes, the pull coordinate and an independent recalculation from coordinates.
2. **Geometric coverage**: checked separately for all KWW molecule–times and for contacting unlike molecule pair–times: ≥90% strictly within the original acceptance band, ≤1% beyond the band edge by over 0.02 nm; listed side by side per time block. Contact is judged only as "whether the pair is in contact", using each configuration's own mapping.
3. **Whether the numerical references still apply**: from the KWW ring-distance histogram of contacting molecule pairs (layouts not read), reweight by the population of each arm's actual contact records on the valid bins of the common natural reference domain [0.50,1.00) nm (not limited to that arm's own acceptance band); report, per the finalized technical document, the share of all contacts carried by the valid weights; this gives the “reference by actual population”, listed alongside the fixed natural-band reference. In the pilot this item was +13.5 (AA-F) and +4.4 (AA-C); these are references on natural-box data, not intervention results, and not predetermined answers.

Consequences fixed in advance:
- Item 1 fails: that run is unusable. If a purely technical failure requires restarting from step 0 with the same input: first put the cause on record, submit separately for approval (expert line ruling, author consent), and do so before any layout is read; insufficient geometric coverage is not rerun.
- **Primary-decision condition**: both arms complete for all six parent starts of a configuration, and item 2 passes in the primary window. If either configuration does not satisfy this, that configuration's ΔM and the between-configuration D are recorded as "uninterpretable (operation not realized as designed or starts incomplete)", with each number reported as it is; a table of five parent starts is not substituted, and starts are not removed to make up a complete set.
- Reference drift is only reported, with no separate gate: when item 2 passes and the references of item 3 drift, the interpretation rule is unchanged (it looks only at the position of the response relative to zero); references are not called "targets"; only state the values of the "natural-band reference" and the "reference by actual population", and do not write hit or miss.

## 4. Primary readout

- Contact: between the aromatic sites of two peptides, any pair of mapped beads at a distance ≤0.60 nm (each configuration's M3 mapping; the same as the registered readout of the natural boxes).
- Joint layout: the seven masks in which each side uses both of its two sites (two edges without a shared endpoint, any three edges, four edges).
- **Primary quantity ΔM** (one per configuration): the share of joint layouts among all contacting KWW–WKW molecule pair–times in the primary window, short arm minus middle arm. The denominator is all contacting records, **not limited to records whose ring distance falls within the band**.
- Each of the six parent starts gives one paired difference; equal-weight mean, 95% paired t interval [L, U].

## 5. Time windows

- **Primary window 10.0–299.0 ns** (one time point per 100 ps, 2,891 in total). Its meaning is fixed as: **the total response over a finite time window after the operation is applied from the given starts**. Relaxation of the within-band distribution and of the surrounding environment will fall in the early part of the primary window (in the AA-F pilot the short arm had fewer contacts in the first 25 ns). Coverage and ΔM are therefore listed side by side per block (six blocks); labels are given only for the whole window.
- The shifted window 310.0–599.0 ns and the six time blocks are used only to look at time stability: they are side-by-side views on the same set of trajectories, not independent replicates; no labels are given, and they do not replace the primary window; the shifted window uses the references of the same window.
- No separate "after the setup is in place" window is set. If that question is to be asked later, a separate preread note must be written and the references recalibrated with natural data from the same window; one does not pick the better of the two questions after the readout.

## 6. References (fixed numbers; not a choice among several)

| Reference | AA-F primary window | AA-C primary window | AA-F shifted window | AA-C shifted window |
|---|---:|---:|---:|---:|
| No change | 0 | 0 | 0 | 0 |
| Controlled response of the first pair (near minus far) | +10.65 [+7.11, +14.19] | −0.37 [−3.37, +2.64] | +7.31 [+4.07, +10.55] | +0.70 [−7.04, +8.44] |
| Natural-band difference of this system (wide short band minus middle band) | +14.09 [+8.74, +19.44], six positive | +4.35 [−9.17, +17.88], three positive, three negative | +14.43 [+6.19, +22.67], six positive | +4.24 [−6.90, +15.39], three positive, three negative |
| Only KWW's own two-site use allowed to vary with the band | +15.77 [+11.59, +19.95] | +10.92 [+3.61, +18.23], six positive | +14.71 [+8.62, +20.80] | +9.21 [+0.98, +17.45], six positive |

- The bias intervals of the first pair differ from those of this pair (WFD: <0.60 vs 0.70–0.95 nm); that row is only a reference for magnitude.
- The four AA-C natural references are taken from the per-start values already stored in the 11-29 planning results (`../KW_AAF_PACK_PLANNING_20261129/RESULTS.json`, digest b31bf88c…3824), with the same interval algorithm as for AA-F; this time they are only listed, nothing was newly computed.
- The AA-C natural-band difference is itself unresolved, and the scatter lies almost entirely in the short band (per start 28.3, 8.4, 7.4, 26.8, 3.9, 17.3%). All 24 KWW are biased; coverage is given by measurement; the scatter between starts is unknown.
- Reporting: state which references [L, U] contains and which it does not. Do not declare which nonzero reference wins.

## 7. Interpretation rule (only for each configuration's primary quantity; take the first condition satisfied, in order)

| Order | Label | Condition |
|---|---|---|
| 0 | Uninterpretable | The primary-decision condition of Section 3 is not satisfied |
| 1 | Within tolerance | −δ < L and U < +δ |
| 2 | Positive response | L > 0 |
| 3 | Reverse | U < 0 |
| 4 | Unresolved | Otherwise |

- **Fixed tolerance δ = 5.0 percentage points**, used only for single-configuration ΔM: "within tolerance" is written only if the entire interval falls within ±5.0 points, meaning "far smaller than the AA-F natural-band difference", and "no response" is not written. It, together with Δ* = 5.5 (between-configuration response difference D) and ε = 1.0 (difference in own-occupancy increments) in the two-configuration clauses, makes three operational tolerances, each governing its own quantity, not applied to one another. **An interval that excludes zero shows only that the direction is resolved, which is not the same as the response or difference exceeding the tolerance**; when writing values give the effect and the interval, and do not write "exceeds 5.0 points" or "exceeds 5.5 points" merely because the interval excludes zero. All labels are decided on unrounded intervals, in the listed order and with strict inequalities.
- The two configurations each receive one label, and **the two labels are not compared with each other**: "one positive response, the other unresolved" does not show that the two differ; whether the two differ is judged only by D in the two-configuration clauses.
- No starts are added after seeing the results; the time window, ring-distance bands, denominator, cutoff or tolerance are not changed because of the results.
- For the properties of the rule under assumed scenarios, see the table in Section 7 of v0.1 (with six paired differences and standard deviation 3.4–5.1: a true response of the same magnitude as the AA-F reference almost always gives "positive response"; with a true response of zero, "within tolerance" occurs in only 20–67%). The scatter of AA-C under bias is unknown; under the two scenarios of the first-pair AA-C (2.87 and 7.37), the half-width of the between-configuration comparison is about 4.5–7.6 points; this is scenario arithmetic, not a guarantee of precision. **This pack is suited to detecting larger responses and larger model differences, and is not good at confirming a zero response or convergence of the two configurations.**

## 8. Side-by-side reporting (descriptive; does not change labels)

Each configuration is reported separately, and the between-configuration difference is given (Welch interval, descriptive only). The two denominators, the four-cell table and the six topology classes are shown side by side as a complete set, without picking for display those with the expected sign:

1. **Two denominators**: contact frequency and its arm difference; joint occupancy counted over all possible pair–times and its arm difference.
2. **Who used two sites**: four-cell table, a_K, a_W, b_W|K, b_K|W, association between the two sides (log odds ratio from the four-cell counts per parent; not estimable if any cell is zero, no pseudocounts added); the three statements are kept separate (the joint share changed / when KWW already uses two sites, WKW follows more or less often / two-site use on the WKW side within contacts changed), each holding only on its corresponding quantity.
3. **Six topology classes and conditional proportions**: strict one-sided dual, three-edge, four-edge, two edges without a shared endpoint, R, b, as defined in the finalized topology document; this is the readout for the third question.
4. **Crowding**: crowding distributions of the contact records of the two arms; ΔM within each stratum; ΔM after unifying the crowding populations. Reuse the crowding stratification (≥12 merged), support rule, and weights (after matching the two arms by parent, take the smaller value per stratum and normalize) of the existing plan `../KW_AAF_PACK_PLANNING_20261129/planning.py:q5`; this pack replaces the natural-band counts with the full contact counts of the same-parent short and middle arms, and does not re-filter by band on realized distance. Report three columns, full pool, common support and standardized, plus coverage; with no common support, record as not estimable; this does not affect the primary decision.
5. **Time blocks**: coverage, contact frequency and ΔM for the six blocks.
6. **Actual geometry**: distributions of KWW ring distance in the two arms, ring-distance histograms of contacting molecule pairs, the reweighted reference of Section 3 item 3; the two configurations side by side.
7. **Cutoff sensitivity**: intermolecular cutoffs of 0.55 and 0.65 nm, computed and listed only for ΔM, not used for the other readouts, not changing labels.

## 9. What may and may not be written for each outcome

| Outcome (AA-F; AA-C uses the table below) | May write | May not write |
|---|---|---|
| Positive response | In this configuration's second-pair sequences, biasing the KWW component to the short band, relative to biasing it to the middle band, raises the joint-layout share of contacting molecule pairs by X [L, U] points; the association in the natural state appears, after the operation, as an interface response in the same direction | The partner is recruited (unless the third statement of Section 8 item 2 holds, and then only that sentence); some nonzero reference is more accurate; this is a cross-sequence prediction; this configuration is closer to reality |
| Within tolerance | The response is within ±δ (give [L, U]) | No response; the natural association is an artifact |
| Reverse | The operation gives a change opposite to the natural association (give [L, U]) | Any attribution of mechanism |
| Unresolved | Actual effect and interval; six starts are insufficient to decide | Trend-type wording; adding starts afterwards |
| Uninterpretable | In which run and which item the setup was not realized; all numbers listed as they are | Substituting the passing subset for the whole pack |

**The outcome sentences for AA-C are listed separately.** The AA-C natural-band difference is itself unresolved (primary window +4.35 [−9.17, +17.88], three positive and three negative across six starts), so AA-C has no established natural direction to compare with:

| AA-C outcome | May write | May not write |
|---|---|---|
| Positive response | In AA-C, the controlled response is positive, X [L, U] points | "Confirmed the direction in the natural state"; comparing it with the AA-F label in size |
| Reverse | In AA-C, the controlled response is negative, X [L, U] points | "Overturned the direction in the natural state"; attribution of mechanism |
| Within tolerance | The response is within ±δ (give [L, U]) | No response; different from AA-F (that depends on D) |
| Unresolved | Actual effect and interval | Trend-type wording |
| Uninterpretable | State the technical or geometric reason and the reportable denominator | No substitution by the passing subset |

Between-configuration wording follows the labels of the two-configuration clauses. Two readings fixed in advance:
- Write per-configuration ΔM, between-configuration D, per-configuration ΔR (short minus middle) and the descriptive intervals item by item; whichever item is unresolved, only that item stays unresolved. The between-configuration difference of ΔR is listed separately.
- If the joint share of the second pair rises while ΔR is unresolved, one may only write that the joint layout is tunable; the signs, values and intervals of each of the two pairs may be described, but "one pair has a direction, the other is unresolved" is not used to prove a difference or a failure to transfer. Claiming that the responses of the two pairs differ requires a direct comparison on the same basis; the bias bands also differ, so the difference cannot be attributed to sequence alone.

## 10. Practices excluded in advance

- Readable layouts are opened together in one batch only after all scheduled entries of both configurations have a terminal state and a written technical disposition; unusable entries are not force-read; while entries are still awaiting acceptance or recovery, the other set is not read first; one set is not read first with a decision afterwards on whether to read the other. Neither the production nor the readout of AA-C is conditioned on the sign of the AA-F result.
- The pilots do not read joint layouts; pilot trajectories do not enter the production statistics.
- The reverse-ratio pack and the isolated two-peptide production are not run in parallel.
- The results of this pack are not used to go back and modify the readout or references of the first pair.

## Basis of registration and timing

The references from the same set of natural boxes are already-exposed planning values. The natural-band difference of this pair and the fixed self reference in the table were checked against the K24W08 two windows in `../KW_AAF_PACK_PLANNING_20261129/TABLES.txt` and `RESULTS.json`; the first pair's are existing controlled readouts. The composition of the first pair, the old natural boxes, and the geometry and Boolean contacts in the two technical pilots were known at freezing; this pack has no reportable controlled layouts yet. The identities of the three documents and of the manifest and compiled index are as given by this pack's verification receipt and SCIENCE_LOCK.json.
