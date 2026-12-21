# Rank trajectories for individual runs

Does the full-window contrast conceal packing-specific assembly histories? The main display reports window averages. This quantitative grid shows where the timing and ordering of ranks vary. Each individual view pairs the largest and second-largest component of one actual trajectory in the same set of sampling blocks. Comparable columns identify packings within each peptide, not paired starts across sequences. The original traces are split without changing the numerical values, sequence selection, rank definition or time grid.

| Panels | System | Evidence role |
|---|---|---|
| a–c | Adapted WFD, retained | Time course for the larger-cluster treatment, three separate packings. |
| d–f | Adapted WFD, removed | Within-packing alternative; no common rate of growth imposed. |
| g–i | Adapted FFK, retained | Does one cluster already dominate in the first block? |
| j–l | Adapted FFK, removed | Are the two largest clusters distinguishable throughout this period? |

Contract: 178 × 184 mm, Python/Matplotlib, 600 dpi PNG and TIFF; selectable text in SVG and PDF (5 pt floor). Comparable plot bounds within 1.5 pt. Use all 72 records from the two requested sequence series in the adapted model, 6 windows per run, 3 matched packings per sequence, 2 treatments. Check 144 rank percentages against the source block table and the run means against the full-window source. No error bands or statistical tests: each time course is one run, not an estimate across packings. No rank identity tracked over time.

## Final QA

Run `python3.13 -B blocks254.py` with Matplotlib and NumPy. All 144 values matched the adapted WFD and FFK records of the independent full block table exactly. The plotted lines matched those arrays and the six-block averages matched the 24 full-window values to within 0.00000002 percentage points. The retained arm had the larger first-ranked fraction in each block and packing of both sequences. For WFD packing 1, the second rank was also larger on average with the term retained (21.11% versus 16.71%). Blocks are repeated measures, not replicates.

All 21 source checks passed. The alignment report gives 11 comparisons and no exemptions. PDF text minimum 7.5 pt. The final collision audit found 65 text boxes, 388 strokes and no warnings or failures. The SVG has 65 text elements; PNG and TIFF agree in RGB at 4204 × 4346 pixels. Each panel was checked in the assembled colour and monochrome renderings. The ranks approach one another in e and l; smaller square markers, distinct line styles and white marker outlines preserve both series at their true coordinates.

| Panel | Check at final size |
|---|---|
| a | Largest rank approaches 100%; second falls to the zero line without clipping. |
| b | Separation of ranks visible through the last block. |
| c | Near-full largest rank clear of the column label. |
| d | Early close ranks distinguishable, with separate symbols at the final block. |
| e | Near-coincident ranks share a narrow range late in the run. No artificial offset. |
| f | Low second-ranked plateau distinguishable from the rise of the largest. |
| g | Small second rank near zero, visible above the bottom spine. |
| h | Retained FFK remains near the full scale. |
| i | Both ranks have visible symbols at all six block centres. |
| j | Second rank near largest in the fourth block; dashed style retained. |
| k | Plateau of the largest contrasts with the lower second rank. |
| l | Near tie at 275 ns (40.29%, 39.23%); square and circle overlap as expected. |
