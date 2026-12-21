## S34. WFD connectivity responds in opposite directions under two bead assignments

Figure 1 compares the same change in the Trp1–Phe2 orientation term under the original and adapted bead assignments. We used three solvated packings of 600 WFD peptides. In each packing we either retained the term (*k* = 75 kJ mol⁻¹) or removed it (*k* = 0), keeping the Phe2–Asp3 term at 75 kJ mol⁻¹. In Sections S34–S39, *k* refers to the coefficient in kJ mol⁻¹. The prediction for the original assignment, specified after the adapted results were known but before the new simulations, required greater partner sharing and a lower largest component fraction in all three pairs.

**Bead assignments and preparation.** The original assignment used the martini3001 topology from martinize2 (vermouth 0.15.0, EEE). Adaptation changed both terminal backbone beads from Q5 to Q4 and five ring beads (Trp SC3–SC5 and Phe SC2–SC3) from TC5 to SC4. Phe SC1 remained SC4. The peptide charge stayed at −1 *e*, but the mass changed from 540 to 576 u. This comparison varies bead sizes, interactions and masses together.

The six new runs with the original assignment reused the pre-minimization coordinates and random seeds of the adapted runs in Section S33. Each system underwent separate minimization, 0.5 ns NVT, 1 ns NPT and 350 ns of production (303 K, 1 bar, 20 fs production step). Four minimizations gave 14 LINCS warnings in total. Final maximum forces ranged from 119.97 to 276.47 kJ mol⁻¹ nm⁻¹, above the target of 10 but below the acceptance limit of 500. Equilibration and production gave no LINCS warnings. Both sets used GROMACS 2026.0 (four threads for the original assignment, eight for the adapted assignment). We compared the same unscaled time window, 50.5–349.5 ns at 1 ns intervals. This matches the observation schedule across models, not their relaxation times.

**Counting partners and connections.** For each focal peptide we recorded the distinct other peptides contacting each of its two aromatic sites through at least one aromatic bead pair within 0.60 nm, using minimum-image distances. The intersection count *I* gives partners contacting both sites, the union count *U* gives all aromatic partners and *U*−*I* counts partners contacting just one focal site. A partner in either class may use one or both of its own sites. These counts include zeros. For partner sharing *O* we averaged *I*/*U* over peptides with *U* > 0 within each frame, then over frames and equally over packings. The largest component fraction *G* uses the separate all-bead graph (Section S7): a peptide pair needs two contacts at or below 0.60 nm that share no bead. Aromatic partner counts do not require this graph edge.

**Table S66. WFD before and after removal of the orientation term.** Each row averages three runs. *d* is the intramolecular aromatic-site separation. The percentage with *U* = 0 gives the population omitted from *O*. All peptides enter *G* and the partner counts.

| Assignment | *k* | *d* (nm) | *U* = 0 (%) | *O* (%) | *G* (%) | *I* | *U* |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original | 75 | 1.132 | 35.59 | 6.91 | 2.69 | 0.0735 | 1.0923 |
| Original | 0 | 0.700 | 31.16 | 33.37 | 14.04 | 1.1817 | 3.2955 |
| Adapted | 75 | 1.124 | 0.30 | 17.12 | 80.43 | 1.8172 | 10.4113 |
| Adapted | 0 | 0.601 | 0.03 | 36.06 | 41.07 | 3.1007 | 8.9304 |

**Table S67. Paired responses to term removal.** Changes are removed minus retained. Δ*O* and Δ*G* are in percentage points (pp); the other columns give changes in partners per peptide. We calculated all differences before rounding.

| Assignment | Packing | Δ*O* | Δ*G* | Δ*I* | Δ(*U*−*I*) | Δ*U* |
|---|---|---:|---:|---:|---:|---:|
| Original | 1 | +26.35 | +14.52 | +1.139 | +1.182 | +2.321 |
| Original | 2 | +26.26 | +8.93 | +1.059 | +1.002 | +2.061 |
| Original | 3 | +26.79 | +10.60 | +1.126 | +1.102 | +2.228 |
| Original | Mean | +26.46 | +11.35 | +1.108 | +1.095 | +2.203 |
| Adapted | 1 | +18.82 | −24.20 | +1.273 | −2.677 | −1.404 |
| Adapted | 2 | +18.78 | −49.39 | +1.260 | −2.720 | −1.460 |
| Adapted | 3 | +19.21 | −44.48 | +1.317 | −2.896 | −1.579 |
| Adapted | Mean | +18.94 | −39.36 | +1.283 | −2.764 | −1.481 |

The original assignment reproduced the increase in *O* but reversed the predicted change in *G* in every packing. The paired difference in Δ*G* (original minus adapted) was +50.71 pp. Under the original assignment, Δ*G* remained positive at contact cutoffs of 0.55 and 0.65 nm (+10.68 and +11.93 pp). At 0.60 nm the mean increased from +5.71 to +16.32 pp between the first and last 50 ns blocks. The [run and block means](revision/new_si/data/assignments.tsv) include the two additional cutoffs for the original assignment only. The large difference at *k* = 75 places the two responses in different regimes of connectivity.

## S35. Partner counts across adjacent aromatic sequences

**Table S68. Removal of the adjacent aromatic orientation term under the adapted bead assignment.** This post hoc comparison uses the same 300-frame window and three paired packings per sequence. Changes in *O*, *G* and triangle closure are in pp. Degree refers to the all-bead graph, including isolates. The WFD row repeats Table S67 for comparison.

| Sequence | Peptides | Δ*O* | Δ*I* | Δ(*U*−*I*) | Δ*U* | Δ*G* | ΔDegree | ΔClosure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| KWW | 600 | +22.89 | +1.646 | −3.724 | −2.078 | −50.82 | −1.399 | +3.87 |
| WFD | 600 | +18.94 | +1.283 | −2.764 | −1.481 | −39.36 | −0.075 | +5.04 |
| KFF | 1,200 | +21.94 | ≥+1.355 | ≤−1.505 | −0.150 | −50.07 | +0.137 | +4.12 |
| FFK | 1,200 | +21.44 | ≥+1.228 | ≤−0.731 | +0.497 | −53.65 | +0.615 | +2.91 |

For KFF and FFK the retained-term summaries lacked *I*. Let *R* count distinct intermolecular aromatic residue pairs involving the focal peptide. Each partner contributes at least one such pair and each shared partner at least two, so *R* ≥ *U* + *I*. We therefore bounded *I* in the retained arm from above by *R* − *U*. Subtracting that upper bound from the observed *I* in the removal arm gives a lower bound on Δ*I*. Subtracting this lower bound from Δ*U* gives an upper bound on Δ(*U*−*I*). Both inequalities hold after averaging over all peptides, frames and packings. We truncated the bounds towards zero; they are counting limits, not confidence intervals.

All [three packings per sequence](revision/new_si/data/sequences.tsv) gave the directions shown. FFK gained aromatic partners overall despite losing partners that contacted just one focal site. KFF and FFK also gained all-bead neighbours while *G* fell. The count differences describe composition, not transitions of particular peptide pairs.

## S36. Crossing aromatic-site separation with orientation strength in WFD

**Design.** Six new packings of 600 WFD peptides (adapted bead assignment, initial box edge 20 nm) each supplied four runs. We crossed *k* = 5 and 25 with two target separations *d*₀ = 0.80 and 0.95 nm. Every peptide carried the bias ½*K*(*d* − *d*₀)² with *K* = 8,000 kJ mol⁻¹ nm⁻². Both separations were biased. We coupled the existing Trp centre (bead 4) to a massless, noninteracting virtual site at the centre of Phe beads 8–10. The added site did not alter exclusions among the original beads. We omitted it from all structural counts and measured *d* from the equal-weight centres of the five Trp and three Phe side-chain beads.

Eight 25 ns pilot runs on two earlier packings tested the geometry and were excluded from inference. In the 24 production runs we applied the bias from minimization onwards. Each quartet shared a solvated packing and random seeds but equilibrated separately under its assigned potential. We used the schedule in Section S34, a minimization step size of 0.0001 nm and LINCS order 6 with two iterations. Eighteen minimizations gave 54 LINCS warnings in total; final maximum forces spanned 34.14–246.67 kJ mol⁻¹ nm⁻¹. No LINCS warnings occurred during equilibration or production. We saved peptide coordinates every 20 ps and full-system coordinates every 0.5 ns.

**Geometric checks.** Across the 300 samples per run, at least 99.40% of peptide observations lay within 0.05 nm of the assigned target (required ≥90%). None deviated by more than 0.10 nm (limit 0.1%). The largest run mean and 99th percentile of the bias energy per peptide were 1.31 and 8.75 kJ mol⁻¹ (limits 3 and 15). At fixed target, changing *k* shifted mean *d* by at most 0.00509 nm (limit 0.012). The minimum histogram overlap for *d* was 0.884 (0.01 nm bins, required ≥0.75), and the minimum total variation distance between orientation distributions was 0.674 (15° periodic bins, required ≥0.10). At fixed *k*, mean separations differed by at least 0.146 nm (required ≥0.12). These criteria test the realized distributions, not equality of individual conformations.

**Table S69. Geometry and outcomes in the four settings.** Means of six packings. Angle is the percentage within 30° of −167.7°. *W* and *C* are secondary measures defined in Section S37.

| *k* | Target (nm) | Mean *d* (nm) | Angle (%) | *O* (%) | *G* (%) | *W* (%) | *C* (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.80 | 0.7993 | 2.26 | 27.96 | 62.53 | 53.38 | 52.18 |
| 5 | 0.95 | 0.9487 | 8.70 | 22.47 | 66.97 | 59.44 | 79.42 |
| 25 | 0.80 | 0.8043 | 44.44 | 27.67 | 70.10 | 66.19 | 61.54 |
| 25 | 0.95 | 0.9509 | 62.90 | 20.19 | 76.00 | 68.05 | 96.15 |

**Co-primary comparison.** Within each packing we subtracted the 0.95 nm result from the 0.80 nm result at each *k* and averaged the two differences equally. We required both individual 95% paired *t* intervals to support the predicted directions (*O* up, *G* down) and both coefficient-specific means to agree for each endpoint. Unless otherwise indicated, intervals in Sections S36–S39 are individual two-sided 95% *t* intervals across the six independent packing differences (5 degrees of freedom), with no multiplicity adjustment.

**Table S70. Paired differences in partner sharing and largest component fraction (pp).** The interaction subtracts the distance response at *k* = 25 from that at *k* = 5. Brackets show intervals. Only the first row tests the co-primary prediction.

| Contrast | Δ*O* | Δ*G* |
|---|---:|---:|
| 0.80 − 0.95 nm, equal weights | +6.49 [6.30, 6.67] | −5.17 [−17.20, +6.86] |
| 0.80 − 0.95 nm, *k* = 5 | +5.49 [5.29, 5.68] | −4.44 [−22.49, +13.60] |
| 0.80 − 0.95 nm, *k* = 25 | +7.48 [7.08, 7.89] | −5.90 [−16.20, +4.40] |
| *k* = 5 − 25, 0.80 nm | +0.29 [−0.16, +0.73] | −7.58 [−22.14, +6.98] |
| *k* = 5 − 25, 0.95 nm | +2.28 [2.13, 2.44] | −9.03 [−15.57, −2.50] |
| Interaction | −2.00 [−2.52, −1.47] | +1.46 [−15.41, +18.32] |

The shorter target increased *O* in all twelve within-coefficient comparisons. The six packing differences in *G* averaged over *k* were −15.99, +3.14, −8.56, −8.85, −14.54 and +13.76 pp. The interval for *G* spanned zero, so the joint criterion was not met. The post hoc count decomposition gave +0.452 shared partners and −0.670 total aromatic partners per peptide. Mean *G* across the four settings ranged from 25.70% to 40.67% in the first 50 ns block of the analysis window and from 79.65% to 96.50% in the last. Thus these averages describe assembly in progress.

[Run means](revision/new_si/data/crossed.tsv), [paired differences and leave-one-packing-out means](revision/new_si/data/contrasts.tsv), [50 ns blocks](revision/new_si/data/blocks.tsv) and [distribution checks](revision/new_si/data/distributions.tsv) accompany the comparison.

## S37. Water proximity, new connections and persistence

We added the following analyses after the simulations began and treat them as exploratory. Water proximity *W* is the percentage of the 4,800 aromatic beads per frame (Trp beads 2–6 including bead 4, Phe beads 8–10) with at least one water bead within 0.60 nm. We averaged 30 full-system frames per run, every 10 ns from 50.5 to 340.5 ns. Ions did not count as water.

For each of 299 consecutive 1 ns intervals we enumerated unordered pairs of distinct components with at least eight peptides each. We kept the two membership lists fixed and checked for any direct edge between them in the next frame. Each newly connected component pair counted once, irrespective of the number of edges or indirect paths. *C* is the percentage of these connections in which at least one direct edge included an aromatic–aromatic bead contact within 0.60 nm. We calculated *C* within runs and gave the six packings equal weight.

**Table S71. Differences at fixed target separation, *k* = 5 minus 25 (pp).** The four intervals use a Bonferroni correction (98.75% each; family coverage target 95%). Counts give connections with an aromatic contact divided by all new connections, pooled for inspection only.

| Target (nm) | Δ*W* | Δ*C* | Counts, *k* = 5 | Counts, *k* = 25 |
|---|---:|---:|---:|---:|
| 0.80 | −12.80 [−14.12, −11.49] | −9.36 [−23.52, +4.80] | 99/196 | 118/196 |
| 0.95 | −8.61 [−9.85, −7.37] | −16.73 [−29.13, −4.32] | 97/122 | 99/103 |

**Magnitude criterion.** We used the absolute mean *k* = 5 minus 25 difference in the three earlier packings without a distance bias as a fixed scale (22.49 pp for *W*, 52.17 pp for *C*). We called a difference small if its entire interval lay strictly inside ±one quarter of this scale, and large if the interval lay wholly beyond either limit. Otherwise its magnitude remained unresolved. For *C*, each run needed at least eight connections at two or more times, so reclassifying one connection would shift the percentage by less than the limit. Runs supplied 11–55 connections at 11–43 times. The historical runs contributed no replicates to these intervals.

Both *W* differences exceeded the 5.62 pp limit in the negative direction. Neither *C* interval resolved magnitude relative to 13.04 pp, even though the 0.95 nm interval excluded zero. A one-fifth limit gave the same classifications. At one third, the *W* difference at 0.95 nm also became unresolved. For the separate distance comparison averaged over *k*, the shorter target reduced *W* by 3.96 pp (95% interval for the signed change, −4.52 to −3.39) and *C* by 30.92 pp (−38.24 to −23.61).

At *k* = 5 the shorter target supplied 29,314 eligible component pair–times versus 19,219 at the longer target. New connections with an aromatic contact numbered 99 versus 97, whereas those without one numbered 97 versus 25. Thus the change in *C* reflects the composition of connections among different sets of available groups.

**Encounters and persistence.** At the 30 water-sampling times, 418 of 10,386 eligible component pair–times had a minimum intergroup bead distance ≤0.80 nm. One nanosecond later, 360 had no direct edge, 15 had direct edges without an aromatic contact and 43 had at least one edge with an aromatic contact. Only 9 of 24 runs supplied both types of direct connection, limiting comparisons of prior local water proximity. Of the 58 connected pairs, 30 had a single edge, 17 had multiple edges sharing a peptide and 11 had two or more edges with at least two disjoint peptide pairs.

**Table S72. Follow-up of the 30 encounters with one direct edge at the next sample.** Time zero here is the sample with that edge. Entries count encounters with any direct edge between the original groups; parentheses require the original peptide pair. The two sampled series include both endpoints.

| Aromatic contact at time zero | Encounters | At 5 ns | All 6 samples, 1 ns apart | All 251 samples, 20 ps apart |
|---|---:|---:|---:|---:|
| Present | 16 | 12 (7) | 12 (6) | 2 (0) |
| Absent | 14 | 5 (2) | 3 (1) | 0 (0) |
| All | 30 | 17 (9) | 15 (7) | 2 (0) |

The two encounters with a direct edge at every 20 ps sample both involved replacement of the original pair. The 5 ns endpoint allows intervening gaps. These counts describe sampled connections, not continuous lifetimes.

A graph bridge tests a different property: deleting that edge must split its component into two groups, here with at least eight peptides each. Of 710 qualifying bridge–frame observations, 125 remained qualifying bridges 1 ns later, 232 retained the edge but lost that status and 353 lost the edge. An edge can thus persist after it ceases to provide the only route.

[Historical scales](revision/new_si/data/residual.tsv), [encounter counts](revision/new_si/data/outcomes.tsv), [20 ps series](revision/new_si/data/encounters.tsv) and [bridge transitions](revision/new_si/data/bridges.tsv) give the denominators and sensitivity analyses.

## S38. Geometric access to a frozen aromatic site

We tested whether the direction of the *k* response depended on including neighbouring peptides as obstacles. This post hoc calculation used the same 30 frames per run as *W*. For each target aromatic bead, a probe bead moved along a straight segment from 1.05 to 0.55 nm from the target centre. We tested that bead alone and as an anchor on a rigid copy of WFD. A path passed if every probe bead stayed at least 0.40 nm from every obstacle bead along the entire segment under periodic boundary conditions. Obstacles comprised the 12 original beads of the target peptide alone or those of all 600 peptides. We omitted water and ions and left all peptide coordinates fixed.

Each target bead received 48 directions on a Fibonacci sphere, rotated together for each frame. The 48 rigid probes were the first two peptides from each run at 50.5 ns. We assigned each conformation once per set of directions in random order, with equal use of the eight anchor positions and independent uniform rotations. All runs used the same trial sets (seed 261219), giving 165,888,000 placements per probe type. We counted a path as additionally blocked by neighbours only if it passed with the target alone. All fractions use all placements as denominator.

**Table S73. Probe passage at fixed target separation.** Absolute percentages include all peptide obstacles. Changes are *k* = 5 minus 25 in pp. The last column equals the change with only the target present minus the change in additional blocking, before rounding. Intervals condition on the chosen probes and paths.

| Probe | Target (nm) | Passage at *k* = 25 / 5 (%) | ΔTarget alone | ΔAdditional blocking | ΔAll peptides |
|---|---:|---:|---:|---:|---:|
| Bead | 0.80 | 6.646 / 4.296 | +1.506 | +3.856 | −2.350 [−2.625, −2.075] |
| Bead | 0.95 | 6.946 / 5.586 | +0.813 | +2.173 | −1.360 [−1.507, −1.213] |
| WFD | 0.80 | 0.932 / 0.519 | +0.188 | +0.601 | −0.414 [−0.469, −0.358] |
| WFD | 0.95 | 1.037 / 0.788 | +0.061 | +0.309 | −0.248 [−0.277, −0.219] |

Lowering *k* increased passage with the target alone but decreased it with neighbours present in all six packings. The reversal also held at 0.35 and 0.45 nm exclusion distances and with the third and fourth peptides at 340.5 ns as probes (seed 261220). Shortening the target separation produced a different pattern for WFD. Averaging over *k*, passage decreased by 0.962 pp with the target alone. Additional blocking decreased by 0.775 pp, leaving a net change of −0.187 pp [−0.234, −0.140].

The target retains its conformation from the assembled system in both calculations. The test measures local straight-line clearance; a starting point can lie inside a pocket disconnected from bulk solution. [Run means](revision/new_si/data/access.tsv) and [alternative probes](revision/new_si/data/placement.tsv) include all three exclusion distances.

## S39. Paired branches from the same two approaching groups

**Selection and initialization.** We designed this experiment after inspecting the aggregate results in Sections S36–S37. In each of the 24 trajectories we searched the 1 ns grid from 50.5 to 324.5 ns for the first frame in which the two largest components each held at least 60 peptides and lay within 0.80 nm by minimum bead distance. They had no direct edge. Before launching branches, we required both compressed and full-precision coordinates to satisfy the criteria and give identical ranked memberships. A discrepancy at 92.5 ns in packing 3 (*k* = 25, 0.95 nm) prompted this rule for all trajectories. It changed that selection to 98.5 ns and left the other 23 unchanged. [Selected times and sizes](revision/new_si/data/starts.tsv) span 50.5–177.5 ns. Selection used no subsequent connection outcomes.

We retained the full-system coordinates, box, solvent, ions and distance bias. For each selected frame we generated two new sets of velocities at 303 K. Each initialization produced two 25 ns branches, one at *k* = 5 and one at 25, with identical starting coordinates, velocities and stochastic seeds within the pair. One branch thus kept the source coefficient while the other changed it on all peptides. We did not minimize or re-equilibrate before branching. Both the velocity and dynamics seeds differed between initializations.

**Primary endpoint.** We fixed the two initial membership lists even if a group later split. Direct connection occupancy was the fraction of 1,250 samples from 20 ps through 25 ns with any direct edge between the lists. Branches that never connected contributed zero. We took *k* = 5 minus 25 within each initialization, averaged the two differences per starting frame and weighted the two source coefficients and both separations equally within each packing. The six source packings, not 96 branches, determined the intervals. We specified a decrease before branching, requiring a negative interval and agreement in direction between source means.

**Table S74. Direct connection occupancy and water proximity.** Rows give percentages by branch coefficient and differences in pp. The first row is primary. Water proximity averages the two original groups equally after computing *W* within each group every 0.5 ns.

| Measure or subset | *k* = 5 (%) | *k* = 25 (%) | Difference [95% interval] |
|---|---:|---:|---:|
| Occupancy, all | 28.38 | 42.58 | −14.20 [−34.88, +6.48] |
| Source *k* = 5 | 27.45 | 42.90 | −15.45 [−35.05, +4.15] |
| Source *k* = 25 | 29.31 | 42.27 | −12.96 [−40.07, +14.16] |
| Target 0.80 nm | 21.37 | 27.24 | −5.87 [−35.58, +23.83] |
| Target 0.95 nm | 35.39 | 57.92 | −22.53 [−45.89, +0.83] |
| First 1 ns | 4.63 | 4.67 | −0.04 [−7.46, +7.38] |
| Remaining 24 ns | 29.37 | 44.16 | −14.79 [−36.10, +6.51] |
| Water proximity, all | 60.01 | 65.91 | −5.89 [−6.41, −5.38] |

The six occupancy changes were −10.37, −35.73, +8.29, +5.84, −37.74 and −15.51 pp. Both source means were negative, but the overall interval left the direction unresolved. In a post hoc check, 13 of 24 starting frames gave opposite signs across the two initializations; nine gave two negative differences and two gave two positive differences. Water proximity decreased in all 48 matched pairs. This measurement covers both original groups, including peptides far from the eventual contact.

**Table S75. First connection, aromatic contacts and follow-up.** Counts describe 48 branches per coefficient. A direct edge can involve different peptides at different times. Five-nanosecond follow-up requires first detection by 20 ns; one and two late arrivals, respectively, lacked this follow-up.

| Observation | *k* = 5 | *k* = 25 |
|---|---:|---:|
| Ever connected | 39/48 | 47/48 |
| Ever had two edges with no shared peptide | 26/48 | 29/48 |
| Median time to first connection among arrivals (ns) | 4.18 | 4.40 |
| Aromatic contact at first connection | 16/39 | 26/47 |
| Aromatic contact on a direct edge among connected samples | 15,465/17,028 | 24,980/25,550 |
| Same numerator among all samples | 15,465/60,000 | 24,980/60,000 |
| Direct edge 5 ns after first connection | 17/38 | 20/45 |
| Direct edge at every 20 ps sample over those 5 ns | 0/38 | 2/45 |

Each arrival contributes once to the first-contact composition. A long or recurrent connection contributes many times to the composition of connected samples. Using all samples, the occupancy difference for direct connections with an aromatic contact was −15.86 pp [−36.43, +4.71]. These conditional starts test the short response of already adjacent groups. They do not estimate how often such groups meet or whether water exclusion causes a change in connectivity.

[Branch measurements](revision/new_si/data/branches.tsv) and [time windows](revision/new_si/data/intervals.tsv) retain the pairing and all non-arrivals. The [data guide](revision/new_si/data/README.md) and [calculation check](revision/new_si/check.py) cover Tables S66–S75.
