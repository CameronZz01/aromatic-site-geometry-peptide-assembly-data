# Main mixture figures: evidence and release check

**Scope.** Figures 3 and 4, primary 10–299 ns window. Python/Matplotlib; 180 × 74 mm and 180 × 80 mm, respectively. The SVG and PDF have editable text; PNG is the 400 dpi manuscript preview. These are data plots, not illustrative or manipulated images. The inherited five-panel candidate is not a main figure in this revision.

## Evidence contract

Figure 3 asks whether the component brought to shorter ring spacing gains total two-ring participation to the same extent as its partner. The two marginal responses use the same contact denominator (a, b), their directly paired difference supplies the main comparison (c), and joint use distinguishes interfaces that engage both components twice (d). The bridge-conditioned ratio R is not a fifth estimate of the same quantity; its four observed intervals remain in SI §S22 and in the source summary.

Figure 4 asks where the unrestrained 24-WFD + 8-WDF system samples its contacting pairs and how each of two strict layouts varies with the measured WFD distance. It is not a pure-box openness measurement, a transition analysis, a predictor, or an intervention. Force-field labels denote configurations, not independent replicates of a force-field type.

| Panel | Observation / statistic | Denominator and uncertainty |
|---|---|---|
| 3a | Change in total biased-side two-ring use, X₂ | Per-arm contacting unlike pair-times; six equal-weight start-matched differences and a 95% paired t interval |
| 3b | Change in total partner-side two-ring use, Y₂ | Same denominator and interval; a straddling interval does not demonstrate a zero effect |
| 3c | Difference of the two changes, ΔX₂ − ΔY₂ | Computed within each start before averaging; same units and interval. Joint interfaces cancel |
| 3d | Change in interfaces that engage both rings on both sides, M | Same denominator and interval; a share, not an interface count or lifetime |
| 4a | Natural contact population across four WFD distance bins | All contacting unlike pair-times in that start. The four shares sum to 100%. All six start estimates and their unweighted mean are drawn |
| 4b | Strict WFD-only two-ring layout | Within-bin contacting unlike pair-times in that same start. Open symbols: six observed proportions; filled: mean; no inferential interval |
| 4c | Strict WDF-only two-ring layout | Same within-bin denominator as 4b. Other layouts exist; 4b and 4c do not sum to 100% |

Both are quantitative grids. In Fig. 3, within each pair/configuration, start A1, A2, A3, B1, B2 or B3 has two matched arms: WFD near minus separated, or KWW short minus middle. Six matched differences (not frames) are the uncertainty units; t intervals use 5 df, without multiple-testing correction. In Fig. 4 each start contributes its own share; no contact pair-time is treated as an independent replicate. The two configurations use blue circles (AA-C) and orange squares (AA-F) consistently. Open marks are displaced only in the categorical direction to show start variation. Symbols can overlap for very similar starts. There are no fitted curves, p-values, selected runs, or extrapolations.

## Sources and reproduction

The extraction uses the archived WFD/WDF seven-class integer recount (SHA-256 `23015e8490f5b68f317320dbaaf62544a9cc8cb0c8c857bc82e9143ede6350e4`) and KWW/WKW frozen 16-mask readout (`11bedb6d796b5d1197d73baafb8af5315d919d01464bceff595bb0621e426c0c`). Within WFD/WDF the two two-edge disjoint layouts are added; nevertheless all seven original categories enter the denominator. For KWW/WKW the nonzero masks are partitioned into six groups and checked against the contact and joint counts. No integer counts are inferred by rounding fractions.

- `../tables/figure3_arm_counts.tsv`: 48 actual arms = 2 sequence pairs × 2 configurations × 6 starts × 2 arms. `figure3_effect_summary.tsv` includes the four plotted measures, both strict layouts, and R (conditional on a bridge).
- `../tables/figure4_natural_bin_counts.tsv`: 48 measured natural bins = 2 configurations × 6 starts × 4 bins; numerators and both denominator levels are explicit. `figure4_bin_summary.tsv` reports equal-start percentages and count support.
- Restrained full-arm and unrestrained distance-bin results are never combined. For each unrestrained start the four bins exactly recover all seven original layout counts. All bins are populated; the sparsest is AA-C ≥0.95 nm with 199–1,043 contacting pair-times per start (2,263 total; mean share of all contacts 0.405%). There was no approximation for this fourth stratum.
- `python -B mixture_figures.py` reproduces the plotted marks from the two packaged count tables. `python -B mixture_counts.py --archive /path/to/derived-data` checks parent SHA-256s, integer-count closure, matched starts, identities, KWW/WKW readout intervals, and all four packaged tables byte-for-byte. The optional `--refresh` flag is for regeneration, not verification. Both procedures were executed successfully.

## Graphical checks

Static source preflight: 19 passes, 0 failures. Its two raster advisories apply to final TIFFs; vector PDF/SVG are supplied and the 400 dpi PNG is a preview. The same-row render-time alignment check passed for all four Fig. 3 and all three Fig. 4 panels, including letter anchors, plot areas and gutters at 1.5 pt tolerance. Each final PDF passed the selectable-text floor (minimum 7.5 pt, no spacing issues) and collision audit (0 warnings, 0 failures). Alignment and collision JSONs are adjacent to the plotting source. Visual inspection of all seven panels and both assembled figures found no clipped rows, interval ends, headings or tick labels. Figures 3a–d use identical horizontal scales; 4b–c use identical scales, while 4a has an explicitly different population axis.
