# WFD • One Trp–Phe term, two bead assignments

Question: If removal raises the fraction of partners shared by the two aromatic sites, does that determine the direction of the largest-cluster response?
Claim: Sharing rises for both assignments, but the all-bead largest-cluster fraction rises for the original beads and falls for the adapted beads. Distinct and one-site-only partner counts also change in opposite directions between assignments. This locates a difference in the counts, not its cause or a causal path to clustering.

Quantitative 2 × 2 grid, Python/Matplotlib only. The palette, marker shapes and typography follow the manuscript collection. This is a new plot: the previous upper-left shared count and lower-row contrasts are not appropriate substitutes for the requested absolute levels. Output: 178 mm wide at 600 dpi, at most 135 mm tall, editable vector PDF and SVG, minimum rendered type 5 pt, strict 1.5 pt alignment check including panel letters. Compare the two preparations within packing over the same observation window, not as time points. Different starting levels make a plot of changes alone inadequate.

| Panel | Question and role | Decisive comparison and potential falsifier | Destination |
|---|---|---|---|
| a | Is the local sharing response common? | O must increase in both assignments across all three packings. | Main, primary |
| b | Does that response predict collective connectivity? | G must increase in one assignment and decrease in the other for each packing. | Main, primary |
| c | Does the divergence extend to the number of distinct aromatic partners? | U changes in opposite directions despite the rise in O. | Main, descriptive |
| d | Which part of U differs in sign? | For U = I + (U − I), the shared count I increases in both but U − I changes in opposing directions. | Main, descriptive |

Data: all 12/12 rows of ../edge_overlap/figure1_checks_and_box.tsv. The key is model (native → Original, adapted → Adapted), packing (1–3) and arm (A → retained, 75; H → removed, 0 kJ/mol). The 300 frames span 50.5–349.5 ns, 600 peptides, 0.60 nm cutoff. Multiply O and G by 100. O is the run average of within-frame means of I/U over focal peptides with U > 0, not the ratio of run-mean counts. G uses all peptides and all-bead links. U and U − I count partners per focal peptide including zeros. Model, packing, arm, coefficient, frames, I, U, O and G are used; other columns concern different estimands or box composition. No row filtering, pooling of frames across packings or rescaling to a common baseline.

Open marks and thin lines show the three paired simulations per assignment; the packing is the replicate unit. Filled marks, bold lines and labels show arithmetic means across those three packings. All three observations per arm are shown instead of error bars. No significance test, correction, p-value, image panel or image manipulation.

## Rendered review

Rebuild with `python -B transfer252.py` (Matplotlib and NumPy, with the existing alignment helper in the manuscript collection). Re-run static preflight on the script and both PDF audits after any change. The alignment SVG and collision PDF are QA diagnostics, not manuscript panels.

Checked all 12 runs against the matching 0.60 nm, [50, 350) ns records in ../wfd25/readout/by_run.tsv, matching by model, packing and arm. Maximum absolute discrepancy across O_pct, G_all_pct, U, one_only and I was 1.43 × 10⁻¹⁴ or less. All 16 displayed means extracted from the PDF agreed with recomputation from the second table to two decimal places. Differences must be taken before rounding: original U − I increases by 1.095, even though its rounded endpoints read 1.02 and 2.11. The plot script checks all six paired signs for each displayed outcome and for I.

The static source audit passed 21 checks without warnings. PDF text audit: 8 pt minimum, no undersized glyph runs, no spacing issues. SVG has 58 editable text elements. The 178 × 118 mm PDF passed all four alignment comparisons without exemptions. The final collision audit of 58 visible text boxes and 108 stroked paths reported no warnings or failures. PNG and TIFF have identical RGB content at 4204 × 2787 pixels, 600 dpi. Inspected the PDF at nominal print scale and enlarged, in colour and grayscale. Check final placement separately if the manuscript build scales the image.

| Panel | Paired evidence (Original; Adapted) | Labels and visible variation | Alignment and clearance |
|---|---|---|---|
| a | O: 6.91 → 33.37%; 17.12 → 36.06% | Three pairs each. Labels at H separated vertically to preserve the true point heights. | Top left, pass |
| b | G: 2.69 → 14.04%; 80.43 → 41.07% | The low original A baseline and crossing trajectories of adapted packings are visible. | Top right, pass |
| c | U: 1.09 → 3.30; 10.41 → 8.93 | All endpoints shown; some paths coincide in part. Same count scale as d. | Bottom left, pass |
| d | U − I: 1.02 → 2.11; 8.59 → 5.83 | Both groups of three open endpoints separate from filled means; narrow spread remains visible. | Bottom right, pass |
