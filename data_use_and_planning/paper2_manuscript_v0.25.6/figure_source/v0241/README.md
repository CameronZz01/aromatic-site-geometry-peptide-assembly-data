# Figures 7 and 8 | comparison contract

One question per figure. Adopt the previous quantitative plates' type and colours, not the structure of sample gallery charts. No human preference recorded. Build anew from the three archived tables, no exclusions. Equal-weight start means and observed minima and maxima (not confidence intervals); tabulate each individual observation in the export. No synthetic data, smoothing, fitted relationship or cross-model pairing. Python, 178 mm width, editable vectors and 600 dpi PNG, type at least 8 pt, alignment tolerance 1.5 pt.

| Panel | Question and field mapping | What the reader can compare |
|---|---|---|
| 7a | WFD distance band: bin_contacts/all_contacts | What fraction of all unlike contacts enters each band? |
| 7b,c | strict_X_count or strict_Y_count over bin_contacts | Which side alone uses two sites in that band? Same axes, common rows, excluded layouts still in denominator. |
| 8a,b | reference_angle_count and common_partner_count over all peptide_frames | Are similar angular populations accompanied by similar shared-neighbour frequencies? All four models, each six starts; not a conditional fraction. |
| 8c | B and d, removed minus retained per packing (nm) | Do backbone and side-chain separations move in the same direction? Two pentapeptides, three pairs each, separate from KWW. |

## Render and data checks

- Rebuilt from the three original tables with 204 start-level values grouped in 36 rows (7a–c: 24; 8a–b: 8; 8c: 4). All row means, sample counts and observed extrema agree with the source and the exported values. See [means_and_starts.tsv](means_and_starts.tsv).
- At final article width (178 mm) the two plates occupy 86.8 and 120.1 mm in height. Panel alignment and label-collision checks passed; see the QA files. PNGs are 600 dpi; PDF and SVG are vector outputs. TIFF was not requested.
- Read panels 7a–c on the same four distance rows. The within-band panels use identical scales, not the full-contact scale in 7a. The separate lower panel of 8 uses signed shifts from zero, not percentages. The KWW angles and shared-neighbour counts have the same denominator but are not conditional on one another.
- Article PDF and the LibreOffice-rendered Word proof both place the figures with their captions on pages 13 and 14. SI Table S42 and the extended figure notes identify the correct panel, statistical unit and denominator.
