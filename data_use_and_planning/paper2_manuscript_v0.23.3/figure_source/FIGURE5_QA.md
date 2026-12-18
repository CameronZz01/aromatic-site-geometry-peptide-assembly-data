# Figure 5. What intramolecular geometry carries across representations

## Evidence and encodings

Two comparisons test distinct proxies for aromatic contacts. In the first, releasing backbone constraints does not predict the direction in which the aromatic endpoints move. In the second, agreeing on occupancy of one local orientation range does not establish agreement on the frequency of a shared neighbour.

| Panel | Comparison and data | Summary and spread |
|---|---|---|
| a | 600-peptide Martini 2.1 boxes; paired SPRING0 minus retained changes in the **mean** BB–BB span and mapped Trp aromatic-site distance over 50.5–349.5 ns. Distances here are in nm, not square roots of the mean-square geometry ledger. | Three paired starts per sequence. All twelve metric-specific paired observations and four equal-start means are shown. No interval or formal significance test. |
| b | Pure KWW, 32 peptides at nominal 147 mM; fraction of peptide–frames with the mapped Trp2–Trp3 dihedral within ±30° of −163.5°. | All six starts/model, equal-start means. The two CG arms share six starts; the two atomistic configurations are separate starts (18 distinct in the 24 boxes). |
| c | Same KWW boxes and mapped contact definition; percentage of all peptide–frames in which both Trp sites simultaneously touched at least one common molecule. Frames without a partner count as zero. Unlike-pair joint participation is a separate metric. | Same as b, with 290 frames × 32 peptides (9,280 peptide–frames/box) on the 10.5–299.5 ns, 1 ns grid. Counts of frames are not independent repeats. |

Small open markers represent starts; filled markers are their equal-weight means. Vertical offsets separate markers only; horizontal positions carry every value. Colors and shapes redundantly distinguish readouts or models. This is a quantitative grid, with identical horizontal percentage scales in b–c and a clearly different axis in a. This plot does not equate the five backbone springs in a with the two orientation terms in b–c, or infer an independent torsion effect. The four-way matched-angle comparison at fixed distance had zero balanced common support in both held-batch analyses (SI S25).

## Reproducibility and provenance

- Portable inputs: `tables/figure5_spring_distances.tsv` (six sequence/start rows with both original arm values and paired differences); `tables/figure5_kww_common_coordinates.tsv` (24 model/packing rows, parent identities, numerators, denominators).
- Render from tables alone with `python -B figure_source/figure5_physical.py`. The optional `--rebind <archive-root>` checks the frozen E7 moment file, original E7 paired-table arm means, and the KWW lock plus completion receipt and nested result digest, then regenerates the TSVs. No trajectories are opened; no simulation or reclassification is performed.
- The six E7 pairs contain all 12 archived arm means for each of the two mean-distance readouts. The KWW box summaries contain all 24 boxes, with no added frame or packing exclusions. The program checks all four angle and same-partner means against SI Table S31, exact 9,280 record denominators, and the 18-parent design.

## Release checks

SVG positions independently verified against the portable source tables: 60 individual marks plus 12 mean marks. All three panels passed the 1.5 pt render-time alignment gate with no exemptions. The final native PDF (180 × 68 mm) has editable text, minimum 7 pt and no spacing issues; the rendered collision check returned 0 warnings and 0 failures. All three final panels were inspected, including the near-zero and near-100% points, the sign change in a and all shared model rows. The static validator's two raster advisories concern TIFF and its 600 dpi default. The editable PDF/SVG are the vector deliverables; the 400 dpi PNG is for embedding in the current manuscript build.
