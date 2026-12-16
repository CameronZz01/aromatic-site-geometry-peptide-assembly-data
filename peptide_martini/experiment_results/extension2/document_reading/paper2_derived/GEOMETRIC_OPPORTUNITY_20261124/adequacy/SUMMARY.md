# Adequacy check complete: the current reference does not proceed to full scientific computation

ROOT, 2026-11-24. For the conclusion and source bindings see the [decision record](ROOT_ADEQUACY_DECISION.json). This round had no new MD, cluster jobs or GPU spending; the v0.9 scientific results are not changed.

## Checks completed

Following identities fixed before reading, one unrestrained, one near-arm and one separated-arm A/p1 trajectory was taken from each of the two configurations, with 12 specified time points per trajectory. Five trajectories, about 2.21 GB, were newly downloaded, and one more was reused. The value-by-value replay of the original contacts passed for all 72 frames; they are technical samples, not six new independent replicates. [Sources and execution](SOURCE_EXECUTION.md)

The native geometry check covered 13,824 unlike pair-frames. The 0.80 hard-core scale did not reject this set of real poses and passed the prespecified screen, but was not thereby physically calibrated. The 1.00 scale rejected 653/1688 existing contacts, 29.4%–46.3% per run-window; among all-opportunity records only 749/13824 were rejected, showing that reporting only the all-opportunity proportion would mask the problem in the contact subset. 1.00 cannot be treated as an equally applicable physical reference. [Native results](NATIVE.json)

Then 96 technical records, stratified by centre-of-mass distance and independent of contact direction, were fixed. Two independent streams, two scales and 256/1024/4096 cumulative proposals completed 1,572,864 scaled pose evaluations (786,432 sets of random poses) in about 119 seconds. Nothing was rerun to look for results. [MC results](MC.json)

| 0.80 scale, 4096 proposals/stream | Contact probability | Partner total two-site use | Multi-edge layout on both sides |
|---|---:|---:|---:|
| Of all 96 records, number reaching the prespecified numerical precision target | 61 | 68 | 70 |
| Of the 24 records with centre-of-mass distance below 0.75 nm, number reaching the target | 0 | 0 | 0 |

The target is a nominal Wilson 95% interval width ≤0.04 for each of the two streams and a between-stream difference ≤0.03. It only checks orientation sampling error and is not a significance line for the paper's effects. Although the 0.80 scale has no whole record with zero valid poses, the minimum is only 4/4096 usable poses; at the 1.00 scale 4 records have zero valid poses in at least one stream, kept as UNKNOWN and not filled in as zero contact.

The 96 records are a technical sample deliberately stratified by distance; the counts in the table are not success proportions over complete trajectory populations. Insufficient per-record precision also does not prove that a future overall mean would be inaccurate; it shows that the current computational budget and estimation method have not yet given a reference sufficient to explain short-distance joint behaviour.

Independent verification: the native check recomputed all 13,824 from the full heavy-atom coordinates; the MC verification recomputed, from the saved counts, the nested counts, Wilson intervals, the relations between the two streams and the scales, full support and the precision summaries, without redrawing random orientations. Both passed, with maximum errors of 1.78×10⁻¹⁵ and 4.44×10⁻¹⁶ respectively. [Native recount](NATIVE_RECOUNT.json), [MC recount](MC_RECOUNT.json)

## Decision for the paper

Stop extending the current rejection-sampling scheme to the 36 complete trajectories; radii, thresholds or samples are not changed to obtain favourable residuals, and no MD is added on this account. This round forms no new chemistry results paragraph, and does not treat the method's inapplicability as evidence that “a specific interaction exists”.

The existing controlled response, the near-arm change in the configuration difference, partner joint use, conditional prediction and their boundaries are retained. Next, priority goes to organizing compact main figures and the main-text argument around these accepted results; B's finite formation process, chain environment and spring0 are retained along their original branches. The geometric reference remains an unfinished explanatory question, not a table that must be filled for JACS. [Value and presentation link](../ANALYSIS_VALUE_BRIDGE.md)

If the reference is redesigned later, first make clear which chemical explanation it is meant to distinguish, then argue for different feasible sampling/physical models. This decision is not a default new phase, nor does it allow this round's small-sample diagnostic to be promoted into a complete physical null model.
