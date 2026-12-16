# bj1 free pentapeptide CG36: completion acceptance and scientific judgement

Verification date 2026-10-24 UTC. Conclusion: **the original 36×200ns production, 36 scientific readouts, 6 six-start units and 4 same-model arrangement controls are all complete, and the saved arrays and source files passed verification. Acceptable as fixed-duration empirical results, not as certification of equilibrium sampling.** This round added no MD, started no old queue, and did not change the paused Paper 1 work.

## 1. Actual final state, resources and budget

- The original finite queue naturally entered COMPLETE at 10-23 11:47:48Z, failure empty, 36 runs of 200ns each. After 10-24 03:23 the live check found RTX5090, 25 cores, 90GiB quota, GPU 0%, no MD or scientific reader, about 1.01TiB of disk remaining. The idleness is completion of the approved finite scope, not a missed pickup of work.
- The separate 1 GPU·day account actually used 34258.198 seconds, about **0.396507 GPU·day**; active_since is empty, and 52141.802 seconds remain unused. This is not automatic authorization or budget for another new pack.
- The original local collector ended naturally after collecting all 36 runs and six units; the new acceptance adds no resident scheduling or timer.

## 2. What the acceptance did

| Scope | Verification in this round |
|---|---|
| 255 deployed files, 36 parent ITP/effective production TPR | Live SHAs all match the registered sources |
| 324 files of the 36 production receipts | In-place byte-by-byte SHA and sizes all passed, including XTC, CPT, TPR, GRO, logs, EDR and source files, 1,952,383,477 bytes in total; XDR not decoded |
| 192 local small scientific/technical files and arrays | Live SHAs fully match the local cache; sources not re-transferred or modified |
| 36 saved geometry arrays | 360,036 complete frames, 270,036 analysis frames; time grid, finite values, B+S and squared identities, per-window means, seven distributions on two grids, and block TVD independently recomputed and consistent |
| Six units, four controls | Start identity/source SHA, equal-weight aggregation, prespecified 3-vs-3 TVD, three-block TVD, unpaired full-cross ranges and between-group TVD recomputed and consistent |

The original 26-image check on all production frames already passed during reading; its minimum distance of 2.280007nm is larger than each run's actual cutoff. This round's recheck corresponds to the complete receipts and current bytes, and does not falsely claim to have rebuilt all geometry from XTC again. The new array audit does not replace the existing actual coordinate reading, but closes the chain from sources to saved statistics. The two existing records of numerical-preparation recovery history are kept as they are; old warnings are not changed to PASS.

Evidence: `LIVE_STATUS.json`, `SOURCE_SNAPSHOT.json`, `NATIVE_SOURCE_BYTE_RECHECK.json`, `INDEPENDENT_ARRAY_REVIEW.json`. Scientific sampling PASS=False and AA–CG=NOT_ASSESSED are kept.

## 3. New scientific information obtained

Free monomer primary window 50–200ns; for each sequence the six starts are first normalized individually, then weighted equally; C=SWKWS−adjacent reference.

| Model | Reference | Free Δd (nm) | Six-start full-cross difference range (not a confidence interval) |
|---|---|---:|---|
| M2.1-E | SKWWS | −0.107355 | −0.125836 to −0.087701 |
| M2.1-E | SWWKS | −0.088078 | −0.121389 to −0.060348 |
| adapted-M3-k75 | SKWWS | −0.597592 | −0.600479 to −0.593402 |
| adapted-M3-k75 | SWWKS | −0.584411 | −0.589162 to −0.579300 |

**The most direct new information is: the negative-distance arrangement control of the M2 pentapeptides already appears under this free-monomer protocol, and is not observed only in assembly boxes.** This holds for both adjacent references. This moves the question from “whether a multi-partner environment is required for this distance direction to appear” to “how the existing monomer geometry is changed by the assembly environment, and how it corresponds to partner recruitment and reuse”. But free monomers have no O/U/graph/R, so the assembly ordering cannot be inferred from this, nor can the cause be assigned to any single one of the springs, the S flanks or the end groups.

The same parent ITP and aromatic site definitions are aligned: TRP in M2 is SC1–SC4, in M3 SC1–SC5 including the zero-mass SC3, each site an equal-weight centre. The free reader reconstructs virtual sites, while the assembly reader uses native coordinates; this round did not separately run a same-frame cross-reader coordinate test, so “definitions and topology consistent” is not written as a proof of frame-by-frame equivalence of the two implementations.

## 4. Free→assembly: high and low condition packs, primary and late windows now joined cell by cell

The full 16 cells are in [FREE_ASSEMBLY_TRANSFER.md](FREE_ASSEMBLY_TRANSFER.md) and the JSON. The four primary low-concentration cells:

| Model | Reference | C_free | C_assembly | T=assembly−free |
|---|---|---:|---:|---:|
| M2 | SKWWS | −0.107355 | −0.058544 | +0.048811 |
| M2 | SWWKS | −0.088078 | −0.032371 | +0.055707 |
| M3 | SKWWS | −0.597592 | −0.483442 | +0.114150 |
| M3 | SWWKS | −0.584411 | −0.472868 | +0.111543 |

For the same model, in both the high and the low condition pack and in both the primary and the late window, the T point values are all positive: the absolute magnitude of the negative-distance control in the assembled state is in every case smaller than this free value. This is only a continuous difference of environment-pack transfer, not a pure concentration, neighbour or causal effect. The free observation window is 50–200ns, the assembly primary/late windows are 0.5–299.5/300.5–599.5ns, and salt and counterions also differ. The added salt in the free boxes actually averages about 170.54–174.38mM per run window; the nominal 0.146M cannot simply replace the measured value.

These 16 rows reuse **four free controls and six sequence×model units**; the two references share SWKWS and are not counted as 16 independent predictions. The original assembly categories are fully retained: in particular, low-concentration M2 against SWWKS in the late window was originally unresolved in both batches, and the negative point estimate does not override this category; for this reference the low-concentration runs share the old SWKWS across rounds, which is also not upgraded to two independent replicates. Across models only direction and status are shown side by side; the absolute size of Δd is not compared to rank the models.

## 5. What this pack still does not resolve, and next steps

The saved data allow inspection of distributions, not only of means. The fixed 3-vs-3 TVD of the seven distributions and the three-block drift are all listed in the JSON; these are empirical diagnostics, no new 0.10 pass line was added, and v2 sampling eligibility is not borrowed. Individual runs still show shifts over time segments, for example the difference in d mean between the two halves of SWWKS/M2/s4 is +0.049463nm; that the direction of a mean difference is reportable does not mean the full distribution is equilibrated.

The original 36 runs have no MD pending completion and no missing scientific files. The next step should consume these full distributions and the existing assembly-level readouts, and advance the already planned new packs around specific competing explanations: pentapeptide AA examines the atomistic conformational reference for the same chain environment, M2 spring0 examines the conditional response to the designated spring operation; neither replaces the other, and neither is automatically authorized or extended in time by this result. The full-distribution results do not require all PASS before follow-up research is allowed, but this pack cannot directly validate assembly O/partner organization, still less on its own support a general rule for longer peptides.

## 6. Paper 1's own scope

The old 1392 scalars and the final scientific replay acceptance SHA are both kept. The latest bj1 grid export is **234/234 PASS, 140,400 frames**, last receipt 10-23 09:32:08Z; this round checked the identity of the current manifest, the 234 receipt SHAs, source paths and the actual sizes of the exported XTC, with no missing items/duplicates. The full grid payload was not re-hashed and coordinates were not decoded, so this is an export/receipt-level recheck and does not falsely claim a new full-coordinate analysis.

Paper 1's paused unified reread 150/228 and the new background reinforcement are a different scope, and were not resumed or re-judged by this acceptance. See `PAPER1_SCOPE_CHECK.json`. This report does not change the manuscript, the master ledger or node shared state; it is for ROOT's central acceptance and arrangement of successors.
