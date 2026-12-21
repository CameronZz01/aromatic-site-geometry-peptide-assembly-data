# WFD | Sharing and collective connectivity

**Question.** Does an increase in the fraction of shared aromatic partners imply a particular change in the largest cluster?

**Claim.** For 600 WFD peptides, removing the Trp–Phe dihedral term raises sharing under both bead assignments, but the largest cluster grows with the original beads and shrinks with the adapted beads. This is a within-packing contrast in a finite observation window. The models differ in several parameters. Partner counts do not identify a causal path to cluster size.

**Figure contract.** Two-column quantitative grid for an A4 JACS Au manuscript, Python/Matplotlib only, 178 × 108 mm, white background, editable PDF and SVG, 600 dpi PNG. Rendered type must be at least 8 pt, including at 174 mm width. Top row: paired absolute levels; bottom row: descriptive decomposition. No microscopy, snapshots, fitted curves, interpolated measurements or tests.

| Panel | Question | Role | Comparison and inference |
| --- | --- | --- | --- |
| a | Do two sites share a greater fraction of partners? | Local response | Compare 0 to 75 kJ/mol within packing and bead assignment; sharing increases in both. |
| b | Does the largest cluster change in the same direction? | Decisive counterexample | Same contrast with absolute baselines; the directions differ despite the common local response. |
| c | Does the number of shared partners rise as well? | Denominator check | Count shared partners per peptide including zeroes. Increases persist in both assignments. |
| d | What distinguishes the two sets of partners? | Composition contrast | Count partners contacting only one focal site. Their number rises with original beads and falls with adapted beads. |

A reversal of any matched direction would qualify the stated pattern. All three packings must remain visible, even when the three run averages almost coincide. Simulations reused the same three initial packings across bead assignments and underwent separate preparation. Pairings are not six independent samples. Time frames are not replicates.

## Reading and redrawing

Run `python3 -B reversal.py` in this directory using Python 3 and Matplotlib (rendered with Python 3.13, Matplotlib 3.10.8 and DejaVu Sans). The alignment helper is bundled. The script checks the input tables, blocks export on alignment failure, recreates the three reversal files in the manuscript figures directory and prints the underlying means. Run without optimization so that the input checks remain enabled.

Circles in blue denote the original assignment. Squares in orange denote the adapted assignment. The shared packing order is 1, 3, 2, left to right within each group at 75 or 0 kJ/mol and top to bottom within each lower row. The small fixed offsets avoid hiding observations; they encode no additional coefficient or value. In a,b, each segment pairs two runs; segments do not describe a time course. In c,d, horizontal stems extend from zero to the individual changes; none are confidence intervals. Printed numbers are arithmetic means over the three packings; they are not additional observations. No p-values, corrections, inferred sampling intervals or independent biological or technical replicates are implied.

WFD, 600 peptides. A and H respectively retain and remove the Trp–Phe dihedral (75 and 0 kJ/mol); both retain the Phe–Asp term at 75 kJ/mol. Per trajectory: 300 equally spaced frames at 50.5–349.5 ns, inclusive, every 1 ns. All plots use 0.60 nm. Per frame, the two sets of aromatic partners are defined by the two aromatic sites of the focal peptide. I and U count their intersection and union. O averages I/U only for focal peptides with U > 0, then averages over frames. It is not a ratio of counts averaged over peptides. G is the largest connected component of the all-bead graph divided by 600, averaged over frames. I and U − I include all 600 focal peptides, including zero-partner cases. The second count restricts only the focal peptide, not the partner. Neither count measures links between clusters. Lower panels are descriptive, post hoc, and use H minus A.

## Source extracts and cross-checks

All available packings and both assignments retained. No imputation or frame-level resampling. The source tables were not modified. The extracts retain the decimal strings and normalize line endings.

| Bundled table | Parent rows → retained | Rule and use | Parent SHA-256 |
| --- | ---: | --- | --- |
| levels.tsv | 192 → 12 | Main cutoff and window only, two arms × two assignments × three packings, columns 1–17. Read O and G directly; recompute all four contrasts from the unrounded arm values. | `841a2a76807484a9368901298febf5d26f1405269febe03fa096a02e2c02e126` |
| differences.tsv | 120 → 6 | Same window and cutoff, within-assignment differences only, columns 1–13. Cross-check each packing, not differences of differences. | `5521cfd0fba1d345dae4f14f617f334778c072bd963ed0868b8e0e379267286b` |
| composition.tsv | 8 → 8 | All rows and columns. Check each packing and the equal-weight means, including Δ(U − I) = ΔU − ΔI. | `d61c9cf585da0644e36a014aa110f79be1ccaad1d5c500222c9d81ed44cc96f4` |

Only the common 0.60 nm cutoff and primary window are comparable in both assignments. Early windows, 50 ns blocks, other cutoffs, model contrasts and unrelated observables are outside this comparison. O, G, I, U, U − I and the zero-partner fractions were cross-checked to absolute tolerance 10⁻¹⁰ wherever available. The zero-partner fraction is checked as denominator context, not plotted.

## Final audit

| Panel | Estimand and reading at final size | Three-packing spread and salience | Geometry / collisions |
| --- | --- | --- | --- |
| a | O, percentage; 6.9 → 33.4 and 17.1 → 36.1 | Six separate paired segments; the offsets resolve the nearly coincident values. | Top row / left column pass. No text or mark clashes. |
| b | G, percentage; 2.7 → 14.0 and 80.4 → 41.1 | All six pairs visible; differing baselines and opposite directions remain apparent. Axis runs 0–100, versus 0–40 in a. | Top row / right column pass. Lower circles clear zero; adapted segments separated. |
| c | ΔI, partners/peptide; +1.108 and +1.283 | Every packing above zero in each assignment. | Bottom row / left column pass. Text clear of triplets. |
| d | Δ(U − I), partners/peptide; +1.095 and −2.764 | Negative as well as positive changes visible at the same horizontal scale as c. | Bottom row / right column pass. Most negative square clear of mean text. |

The plots and all four panel letters align across both rows and columns at 1.5 pt tolerance, no exemptions. Source preflight: 20 pass, 0 failures, one warning for no TIFF; the requested raster is a 600 dpi PNG (4204 × 2551), backed by the primary editable vectors. PDF: two embedded TrueType faces, selectable text, minimum 8.25 pt (8.06 pt if placed at 174 mm width). SVG uses text nodes. Strict PDF collision audit: 0 failures, 0 warnings, 60 visible text boxes and 99 stroke paths. The 12 contained overlays are numbers on the white axes backgrounds. The QA overlay has no flagged regions. Whole-figure, per-panel and monochrome previews were inspected; direct labels and marker shapes remain distinguishable without colour. This audit covers standalone artwork, not the final placement in another document or journal acceptance.

PDF SHA-256: `51940a8f2c9bfbd5937f15d6a6b625df488ac5206ee3886b518ab756eb69fa1d`.
