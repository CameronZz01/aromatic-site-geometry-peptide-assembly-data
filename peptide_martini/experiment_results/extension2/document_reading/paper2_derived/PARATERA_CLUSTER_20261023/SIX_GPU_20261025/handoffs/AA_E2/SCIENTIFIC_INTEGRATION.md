# AA_E2: same-definition scientific integration of G6 free AA-F12 and accepted AA-C12

The original six starts of AA-F WDF/WFD, 400 ns each, form two complete physical units, and all four projection views have formal diagnostics. The scientific result is **NOT_YET_SUFFICIENT, AA–CG compatibility UNKNOWN**. After a same-definition comparison with the accepted AA-C, the group means of both configurations retain a smaller WFD distance, but the per-start ranges of AA-F overlap and its changes over time segments are larger; the complete range-separation conclusion of AA-C cannot be extended into a start-robust relation common to both AA.

This round is a descriptive integration made after seeing the existing summaries, diagnostics and accepted results; no new acceptance thresholds were set. `integrate_science.py` rechecked, from the saved ARRAYS of the 24 original runs of the two configurations, the d means and all seven distributions, two grids and three windows, normalizing each run first and then weighting the six starts equally; 2,896 checks against the existing summaries were completed, all passed. Source SHAs, full-precision results and all window comparisons are in [SCIENTIFIC_INTEGRATION.json](SCIENTIFIC_INTEGRATION.json). This round did not decode trajectories, re-estimate IAT or rerun bootstrap.

## Same-definition scope

Following the original [pre-read definition](../../../../M3_E2_G6_AA_MONOMER24_20261024/READ_BEFORE.md), EARLY is 10≤t≤200 ns (19,001 frames), LATE is 200<t≤400 ns (20,000 frames), FULL is 10≤t≤400 ns (39,001 frames). The two members each use their own original s1–s6; WDF/WFD with the same number are not treated as pairs; the 36 cross differences still come from the original 12 physical runs, and the range is not a confidence interval. C/F use the same 12 prebuilt heavy-atom PDB starts, with SHA identical file by file; the independent dynamics seeds and subsequent atomistic trajectories are kept.

The two configurations have byte-identical SHA for MAPPING_RULES, CG_TEMPLATES, the seven-item binning kernel, the sampling-diagnostic kernel and the original v2 consumer, and the same ASP state-contract SHA `8d2b5b69ef01b12f4f844df442519f98a64d93454be22498ec4811044f358ff0`. Empirical distributions are therefore compared only within the same M2 or M3 projection, same window and same grid. The two projections reuse the same AA trajectory and cannot increase the number of atomistic replicates.

“Same definition” refers to the reading and statistical definitions. AA-C is CHARMM36m, modified TIP3P, the corresponding CHARMM ions and a 1.0–1.2 nm LJ force-switch; AA-F follows the [actual native protocol](../../../MONOMER_AAF30/README.md): ff19SB, OPC, OPC ions, PME/1.0 nm, Potential-shift and EnerPres. Both are single peptide, 303 K, 1 bar, initial 4.5 nm, Na9/Cl8, 400 ns; differences between configurations cannot be attributed to a single force-field term, nor can the whole dynamics protocol be claimed to be identical. The FULL mean volume is 89.403807/91.018227 nm³ for WDF and 89.387777/90.990105 nm³ for WFD (C/F); the actual box environments also differ, and the monomers are not added to the assembly high/low concentration axis.

## Specific results for the fixed duration

|Configuration/member/projection|EARLY d/nm|LATE d/nm|FULL d/nm|Early–late d population TVD|FULL odd/even-start d population TVD|
|---|---:|---:|---:|---:|---:|
|AA-C/WDF/M2|0.765251|0.777100|0.771327|0.027485|0.051417|
|AA-C/WDF/M3|0.752322|0.764660|0.758649|0.034341|0.053605|
|AA-C/WFD/M2|0.577913|0.578577|0.578253|0.016037|0.024623|
|AA-C/WFD/M3|0.568544|0.569479|0.569023|0.015970|0.025085|
|AA-F/WDF/M2|0.739192|0.735356|0.737225|0.076169|0.094980|
|AA-F/WDF/M3|0.729392|0.728664|0.729019|0.081655|0.099827|
|AA-F/WFD/M2|0.657774|0.695200|0.676966|0.155344|0.178312|
|AA-F/WFD/M3|0.647479|0.681380|0.664864|0.155935|0.174346|

|Configuration/projection, FULL|WFD−WDF six-run mean difference/nm|36 cross-start difference range/nm|
|---|---:|---:|
|AA-C/M2|−0.193074|[−0.248186,−0.161387]|
|AA-C/M3|−0.189626|[−0.244048,−0.158035]|
|AA-F/M2|−0.060258|[−0.158006,+0.013428]|
|AA-F/M3|−0.064155|[−0.159366,+0.009643]|

For AA-F the WFD−WDF group-mean differences in EARLY, LATE and FULL and in M2/M3 are all negative, but in every window the full cross range spans 0. In M3 the WFD group-mean distance increases by 0.033901 nm from early to late, with a per-run change range of [−0.098381,+0.199910] nm; the WDF group-mean change is only −0.000727 nm, but per run it still spans [−0.088767,+0.055953] nm. A small change in the pooled mean cannot replace per-start sampling diagnostics.

For the same member and the same M3/FULL definition, the AA-F−AA-C distance difference for WDF is −0.029630 nm, cross range [−0.115270,+0.038724] nm; for WFD it is +0.095840 nm, cross range [+0.037394,+0.138421] nm. The corresponding d-TVD is 0.226067/0.311287, and the (φa,φb) joint TVD is 0.377572/0.362192. Both show that the empirical distributions at different information layers differ; they do not constitute significance of an equilibrium difference or a new compatibility criterion; all seven items on the original grid, the sensitivity grid and the three windows are retained in the JSON.

The FULL mean atomistic ring-centroid distance for WDF in C/F is 0.771690/0.740604 nm, and for WFD 0.583030/0.689701 nm; WFD−WDF is −0.188660/−0.050903 nm respectively, and the differences in direction and magnitude echo the projected distance. The FULL mean W/F ring-plane angle is 60.737069°/55.028231° for WDF and 55.827029°/55.661860° for WFD. Distance and ring-plane angle are different geometric quantities, and the same-named positions φa/φb are not the relative orientation of the ring planes either; it cannot be declared on this basis that all local conformations are consistent.

## Actual sampling retained as undecided

|Configuration/member (two projections)|Saved maximum τ/ns|Original b/ns|Minimum complete 2b blocks|Original S4|
|---|---:|---:|---:|---|
|AA-C/WDF|26.588903|132.95|1|UNKNOWN|
|AA-C/WFD|7.182057|35.92|5|five items PASS|
|AA-F/WDF|31.155807|155.78|1|UNKNOWN|
|AA-F/WFD|57.916310|289.59|0|UNKNOWN|

The original block plans of the four AA-F views are all BLOCK_APPROX_UNCALIBRATED; S1/S4 cannot be upgraded on the strength of point values. The TRP χ2 operational state 2 populations for WDF/WFD are 0.062037/0.119407 respectively; all six starts have visited this state, but the registered count of entries from the other main state persisting for the original 0.1 ns is 0 in both, short of the original requirement of 10; this cannot be written as the state not being visited at all.

The original S3 of AA-F/WDF failed on TRP χ1, PHE χ1 and TRP χ2, with maximum population differences between the first and last quarter blocks of 0.056917, 0.053322 and 0.108918 respectively. AA-F/WFD failed on backbone φ2/ψ2, TRP χ1, PHE χ1 and TRP χ2, with corresponding maximum differences of 0.212173, 0.200617, 0.116426 and 0.127650. None of the original fields met “monotonic drift >0.05”, so the accurate conclusion is a failure on early-versus-late population change, which cannot uniformly be called monotonic drift. The original S2/S3 insufficiency of AA-C still stands, and the S4 PASS of WFD does not substitute for whole-unit eligibility.

These are empirical results over the complete original duration and can be delivered as a formal UNKNOWN; they are not equilibrium populations. IAT and block plans only cite the bound original records; the independent S2/S3 replay is recorded by [this pack's independent audit](INDEPENDENT_AUDIT.json) and the existing [array audit](../../AUDIT_20261101/NEW_SCIENCE_AUDIT.json); no duration was added, no threshold relaxed and no starts supplemented.

## Practical constraints on the current paper

It can be written: within the original six starts and 400 ns, the group means of both atomistic configurations show a smaller distance for WFD than for WDF, but in AA-F the difference is weaker and the start ranges overlap, and the time/start dependence of WFD is more pronounced. The atomistic free-conformation reference therefore supports a bounded description of local presentation, and cannot serve as a quantitative benchmark on which the two AA have converged to agreement.

Free monomers have no external partners, so they cannot supply the O, shared/unique partners or networks of E4/E12, nor can the free distance direction be used to vote for a CG model or to identify environmental causation. When the next explanation uses accepted assembly evidence, local geometry, partner participation counts and partner identity must be tracked separately, and the differences between the two AA, the windows and the actual environments must be retained. Completion of this pack's scientific delivery does not require UNKNOWN to turn into PASS, and creates no new MD task or health-task waiting gate.
