# WFD neighbours and assembly in time

Question: What can a change in the composition of direct neighbours tell us about collective assembly over the sampled interval?
Claim: In WFD, a gain of direct neighbours contacting both focal sites accompanies a gain of one-site neighbours with the original beads but is nearly offset by their loss with adapted beads. Cluster sizes in the adapted systems continue to vary over the observation window. The comparison does not describe equilibrium or follow the identities of individual clusters.

Python/Matplotlib quantitative grid; top row paired decomposition and bottom row temporal context. Target width 178 mm, height about 120 mm, editable vector PDF and SVG, 600 dpi raster, glyph floor 5 pt. Strict 1.5 pt alignment with panel labels and mandatory rendered collision audit. The original/adapted colour and marker conventions match the companion WFD plot. Plot the two preparations separately below, with a distinct colour key.

| Panel | Question | Unique contrast | Role |
|---|---|---|---|
| a | How do direct neighbours change in original WFD? | Decompose H − A into three mutually exclusive focal classes; all three may contribute to a larger total. | Composition |
| b | Is that composition response shared? | Opposing changes in both-site and one-site contributions could leave the adapted total nearly unchanged. | Counterexample |
| c | Is the adapted WFD population static? | Six blocks of largest and second-largest cluster fractions, two preparations. | Time dependence |
| d | Does a second sequence show continued growth? | Adapted FFK, same time windows and preparation contrast, different peptide count. | Scope |

Data: 36/36 records from ../edge_overlap/by_packing.tsv, full 50.5–349.5 ns window. For each WFD model, packing, arm and focal class, divide class_and_edge by 600 × 300. Sum the three classes within each arm and packing and check against directed_edges / 180000. Take H − A separately for each packing. Read all 72 adapted WFD and FFK records from the 144 rows of the block table. The other 72 rows are original WFD and adapted KFF, outside this comparison. Use only model, seq, start, arm, block, first, second; no reference-network variables. First and second are already percentages. Each x coordinate is the start of a nonoverlapping 50 ns interval plus 25 ns. All three packings are shown in every comparison, with an unweighted arithmetic mean. Blocks are repeated observations, not extra independent replicates. No uncertainty intervals, hypothesis tests, multiple-comparison corrections, p-values or image processing.

## Rendered audit

Reproduce with `python -B organisation252.py` in an environment with NumPy and Matplotlib. The script uses the manuscript alignment helper and the retained seven-column observational extract, observed_blocks.tsv. Verify the source, PDF text and collisions anew after any change. The alignment SVG and collision-overlay PDF are for QA only.

Checked every one of the 72 selected records against degree_blocks.tsv. The 144 rank-specific percentages were unchanged, and the plot array preserved the three separate temporal sequences per arm. In the upper row, all 24 paired differences agreed within 10⁻¹² with values recomputed using the tabulated degree_contribution and the independently tabulated total degree. All eight decimal labels extracted from the PDF matched those means. The total comes from the full-precision data; sums of rounded class labels can differ by 0.01.

Source preflight passed all 21 checks. The final 178 × 125 mm PDF has a minimum font size of 8 pt and no glyph or spacing exceptions. All four alignment comparisons passed with no exemptions. Collision audit: 71 visible text boxes, 107 paths, no warnings or failures. The SVG has 71 editable text elements. TIFF and PNG agree in all RGB pixels at 4204 × 2952, 600 dpi. Reviewed in colour and grayscale at nominal print scale and enlarged; check final placement separately if the manuscript build rescales the image.

| Panel | Evidence and replicate display | Label, alignment and clearance |
|---|---|---|
| a | Blue circles: three open differences in order 1–3, filled mean below. Original WFD total +1.803. | Mean labels clear even near zero. Top left, pass. |
| b | Orange squares: same ordering and axis. Adapted WFD total −0.075. | Both-site gain and one-site loss legible on opposite sides of zero. Top right, pass. |
| c | WFD: grey circles retained, teal triangles removed; three thin traces per preparation and rank, thick means. | Some curves cross as expected. Solid largest and dashed second largest; axis extends below zero to keep near-zero ranks visible. Bottom left, pass. |
| d | FFK: same encodings. Removal shifts the mean largest fraction from 20.96% in the first block to 58.13% in the last. | Nearly coincident retained traces overlap as expected; second-largest mean is visible above the lower spine. Bottom right, pass. |
