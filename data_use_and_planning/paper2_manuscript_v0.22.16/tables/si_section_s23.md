## S23. Chain-context panel and single-peptide references

This section tabulates the coarse-grained chain-context panel summarized in Section S8 and the single-peptide references listed in Section S1. Each set of runs was read under a note fixed before its read. The panel was then accepted as a complete set of 552 runs. Acceptance covers the identity of every run, the completeness of the set and the arithmetic of the readouts; it does not certify sampling adequacy. Placing the chain contexts side by side, and writing every contrast in one direction, are post hoc. The 552 runs are 528 longer-chain runs and 24 WWK tripeptide runs. The other tripeptide systems that enter the contrasts are earlier pure-system runs and are not counted in the 552; the spring operation of Table S4c is a further, separate set of 12 runs.

**What was simulated.** Every run is 600 ns long. Readouts use frames every 1 ns in 0.5–299.5 ns (primary) and 300.5–599.5 ns (late), 300 frames each. Each sequence, model and box size has two batches of three independently prepared runs. Boxes of 600 and 1,200 peptides start from the same 20-nm cubic cell, so peptide concentration, system size and counterion number change together. The two box sizes are condition packages, not a dilution series. Peptides of four or more residues were built with an extended secondary-structure assignment. At these lengths it adds elastic bonds between backbone beads i and i+2 and between i and i+3, which the tripeptide topologies lack. In adapted Martini 3 the number of side-chain orientation terms also grows with the number of adjacent residue pairs. A chain context is therefore a complete condition package rather than a length, and batches of different contexts are separate preparations.

**Table S22. Composition of the chain-context panel.** Concentrations are the range of window means over all runs of the row.

| Set | Sequences | Peptides per box | Measured peptide concentration (mM) | Runs |
|---|---|---:|---:|---:|
| WWK tripeptide | WWK | 600 | 141–148 | 12 |
| WWK tripeptide | WWK | 1,200 | 305–337 | 12 |
| KFF-family tetrapeptides | FFKS, FKFS, KFFS, SFFK, SFKF, SKFF | 600 | 141–148 | 72 |
| KFF-family tetrapeptides | FFKS, FKFS, KFFS, SFFK, SFKF, SKFF | 1,200 | 305–337 | 72 |
| pentapeptides, three families | SFFKS, SFKFS, SKFFS, SKWWS, SWDFS, SWFDS, SWKWS, SWWKS | 600 | 142–152 | 96 |
| pentapeptides, three families | SFFKS, SFKFS, SKFFS, SKWWS, SWDFS, SWFDS, SWKWS, SWWKS | 1,200 | 310–355 | 96 |
| KFF-family heptapeptides | SSFFKSS, SSFKFSS, SSKFFSS | 600 | 146–153 | 36 |
| KFF-family heptapeptides | SSFFKSS, SSFKFSS, SSKFFSS | 1,200 | 328–363 | 36 |
| KWW-family heptapeptides | SSKWWSS, SSWKWSS, SSWWKSS | 600 | 145–156 | 36 |
| KWW-family heptapeptides | SSKWWSS, SSWKWSS, SSWWKSS | 1,200 | 325–378 | 36 |
| WFD/WDF heptapeptides | SSWDFSS, SSWFDSS | 600 | 146–154 | 24 |
| WFD/WDF heptapeptides | SSWDFSS, SSWFDSS | 1,200 | 326–367 | 24 |
| **Total** | | | | **552** |

**Isomer contrasts.** Tables S23 and S24 list all 68 contrasts between sequence isomers. O is the sharing fraction of a molecule, d the separation between its two mapped aromatic sites and U its number of distinct aromatic partners (Section S2 and the Experimental Section). Every entry is the six-run mean for the 1,3 arrangement minus that for an adjacent arrangement. Here 1,3 and adjacent describe the positions of the two aromatic residues within the three-residue core, not residue numbers in the longer peptide. The WFD-family rows are therefore WDF minus WFD. The mixtures of the main text are written in the same sequence order (Δ′), but Δ′ compares the two sides of one mixed system, whereas the entries here compare two pure systems; the two sets of values should not be compared. The two symbols in parentheses describe the two batches separately: + when the three runs of the 1,3 isomer all lie above the three of the adjacent isomer, − when all lie below, and o when the two ranges overlap. The last column states whether the isomer with the shorter mean site separation is also the one with the higher sharing. ‡ The two batches from the earlier 600-peptide tripeptide read do not correspond to those of the other rows. † The two sequences were run in different rounds: each batch of three WWK or SWWKS runs is compared with all six runs of the 1,3 isomer, so the two symbols are not two independent repeats.

Of the 68 contrast rows, eight use earlier tripeptide trajectories for both isomers, four compare earlier WKW with newly simulated WWK, and 56 draw both isomers from the 552-run panel. Rows can share a reference (WKW, for example), both windows use the same runs, and box sizes repeat sequences. Row counts therefore describe the panel rather than independent tests.

![Primary-window isomer contrasts and the separate pentapeptide spring comparison](figures/figureS4_chain_scope.png)

**Figure S4. Isomer order across chain contexts and under a controlled change in backbone restraints.** (A) Adapted Martini 3 and Martini 2.1 are shown on the same axes, with 34 contrasts per model (Tables S23 and S24). The horizontal axis gives the difference in site separation (nm); the vertical axis gives the difference in the fraction of partners shared. Each point compares the 1,3 arrangement with an adjacent arrangement in the primary window (1,3 minus adjacent). Opposite signs mean that the closer isomer shared more. The enlarged view shows all eight Martini 2.1 exceptions: the more distant KFF-family penta- or heptapeptide shared more. (B) A separate Martini 2.1 experiment compares the same two pentapeptides in both arms (SWKWS minus SKWWS; Table S4c). The five backbone springs were retained or their force constants set to zero (12 runs of 350 ns; analysis, 50.5–349.5 ns). The readouts are site separation (nm), partner sharing (percentage points) and 100-ns partner retention (percentage points). Each estimate subtracts the two three-start means. Bars span all nine observed between-sequence differences (three starts against three), not confidence intervals. Starts were matched across spring conditions within each sequence, not between sequences.

**Table S23. Isomer contrasts in adapted Martini 3.** Definitions and symbols as in the preceding paragraphs.

| Adapted Martini 3 (Table S23): 1,3 minus adjacent | Residues | Peptides per box | ΔO, primary | ΔO, late | Δd (nm), primary | Δd (nm), late | ΔU, primary | ΔU, late | Closer isomer shares more, primary / late |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| WKW − KWW‡ | 3 | 600 | +0.252 (++) | +0.239 (++) | −0.544 (−−) | −0.558 (−−) | −2.14 (−−) | −2.34 (−−) | yes / yes |
| SWKWS − SKWWS | 5 | 600 | +0.291 (++) | +0.268 (++) | −0.483 (−−) | −0.484 (−−) | −0.59 (−−) | −0.79 (−−) | yes / yes |
| SWKWS − SKWWS | 5 | 1,200 | +0.297 (++) | +0.275 (++) | −0.486 (−−) | −0.489 (−−) | −0.70 (−−) | −0.93 (−−) | yes / yes |
| SSWKWSS − SSKWWSS | 7 | 600 | +0.326 (++) | +0.298 (++) | −0.459 (−−) | −0.461 (−−) | −0.80 (−−) | −1.01 (−−) | yes / yes |
| SSWKWSS − SSKWWSS | 7 | 1,200 | +0.351 (++) | +0.318 (++) | −0.461 (−−) | −0.459 (−−) | −1.08 (−−) | −1.23 (−−) | yes / yes |
| WKW − WWK† | 3 | 600 | +0.260 (++) | +0.241 (++) | −0.538 (−−) | −0.549 (−−) | −2.03 (−−) | −2.02 (−−) | yes / yes |
| WKW − WWK† | 3 | 1,200 | +0.249 (++) | +0.236 (++) | −0.545 (−−) | −0.553 (−−) | −1.99 (−−) | −1.97 (−−) | yes / yes |
| SWKWS − SWWKS† | 5 | 600 | +0.297 (++) | +0.277 (++) | −0.473 (−−) | −0.476 (−−) | −0.52 (−−) | −0.69 (−−) | yes / yes |
| SWKWS − SWWKS | 5 | 1,200 | +0.301 (++) | +0.279 (++) | −0.479 (−−) | −0.482 (−−) | −0.62 (−−) | −0.78 (−−) | yes / yes |
| SSWKWSS − SSWWKSS | 7 | 600 | +0.331 (++) | +0.304 (++) | −0.450 (−−) | −0.452 (−−) | −0.77 (−−) | −0.99 (−−) | yes / yes |
| SSWKWSS − SSWWKSS | 7 | 1,200 | +0.355 (++) | +0.322 (++) | −0.452 (−−) | −0.448 (−−) | −1.00 (−−) | −1.15 (−−) | yes / yes |
| FKF − FFK‡ | 3 | 600 | +0.233 (++) | +0.215 (++) | −0.383 (−−) | −0.385 (−−) | +0.66 (++) | +0.87 (++) | yes / yes |
| FKFS − FFKS | 4 | 600 | +0.252 (++) | +0.226 (++) | −0.345 (−−) | −0.342 (−−) | +1.44 (++) | +1.62 (++) | yes / yes |
| FKFS − FFKS | 4 | 1,200 | +0.243 (++) | +0.224 (++) | −0.345 (−−) | −0.343 (−−) | +1.18 (++) | +1.44 (++) | yes / yes |
| SFKF − SFFK | 4 | 600 | +0.250 (++) | +0.236 (++) | −0.364 (−−) | −0.365 (−−) | +2.12 (++) | +2.05 (++) | yes / yes |
| SFKF − SFFK | 4 | 1,200 | +0.247 (++) | +0.236 (++) | −0.365 (−−) | −0.365 (−−) | +1.63 (++) | +1.68 (++) | yes / yes |
| SFKFS − SFFKS | 5 | 600 | +0.260 (++) | +0.246 (++) | −0.352 (−−) | −0.353 (−−) | +2.40 (++) | +2.40 (++) | yes / yes |
| SFKFS − SFFKS | 5 | 1,200 | +0.266 (++) | +0.252 (++) | −0.355 (−−) | −0.355 (−−) | +1.88 (++) | +1.98 (++) | yes / yes |
| SSFKFSS − SSFFKSS | 7 | 600 | +0.299 (++) | +0.284 (++) | −0.349 (−−) | −0.352 (−−) | +0.58 (++) | +0.45 (++) | yes / yes |
| SSFKFSS − SSFFKSS | 7 | 1,200 | +0.310 (++) | +0.290 (++) | −0.350 (−−) | −0.353 (−−) | +0.27 (++) | +0.30 (++) | yes / yes |
| FKF − KFF‡ | 3 | 600 | +0.242 (++) | +0.228 (++) | −0.400 (−−) | −0.405 (−−) | −0.16 (o−) | +0.04 (oo) | yes / yes |
| FKFS − KFFS | 4 | 600 | +0.239 (++) | +0.225 (++) | −0.374 (−−) | −0.376 (−−) | +0.92 (++) | +0.99 (++) | yes / yes |
| FKFS − KFFS | 4 | 1,200 | +0.235 (++) | +0.222 (++) | −0.374 (−−) | −0.375 (−−) | +0.84 (++) | +1.02 (++) | yes / yes |
| SFKF − SKFF | 4 | 600 | +0.272 (++) | +0.257 (++) | −0.359 (−−) | −0.360 (−−) | +0.58 (++) | +0.51 (++) | yes / yes |
| SFKF − SKFF | 4 | 1,200 | +0.262 (++) | +0.250 (++) | −0.358 (−−) | −0.357 (−−) | +0.33 (++) | +0.38 (++) | yes / yes |
| SFKFS − SKFFS | 5 | 600 | +0.253 (++) | +0.243 (++) | −0.363 (−−) | −0.365 (−−) | +1.40 (++) | +1.28 (++) | yes / yes |
| SFKFS − SKFFS | 5 | 1,200 | +0.259 (++) | +0.247 (++) | −0.363 (−−) | −0.365 (−−) | +1.15 (++) | +1.13 (++) | yes / yes |
| SSFKFSS − SSKFFSS | 7 | 600 | +0.282 (++) | +0.263 (++) | −0.356 (−−) | −0.359 (−−) | +0.27 (++) | +0.18 (++) | yes / yes |
| SSFKFSS − SSKFFSS | 7 | 1,200 | +0.296 (++) | +0.273 (++) | −0.357 (−−) | −0.361 (−−) | +0.04 (o+) | −0.05 (−o) | yes / yes |
| WDF − WFD‡ | 3 | 600 | +0.217 (++) | +0.183 (++) | −0.525 (−−) | −0.536 (−−) | −1.83 (−−) | −1.89 (−−) | yes / yes |
| SWDFS − SWFDS | 5 | 600 | +0.276 (++) | +0.255 (++) | −0.433 (−−) | −0.434 (−−) | +0.01 (oo) | −0.23 (−o) | yes / yes |
| SWDFS − SWFDS | 5 | 1,200 | +0.278 (++) | +0.257 (++) | −0.436 (−−) | −0.437 (−−) | −0.20 (−−) | −0.34 (−−) | yes / yes |
| SSWDFSS − SSWFDSS | 7 | 600 | +0.320 (++) | +0.290 (++) | −0.408 (−−) | −0.407 (−−) | −0.48 (−−) | −0.68 (−−) | yes / yes |
| SSWDFSS − SSWFDSS | 7 | 1,200 | +0.341 (++) | +0.306 (++) | −0.410 (−−) | −0.407 (−−) | −0.79 (−−) | −0.94 (−−) | yes / yes |

**Table S24. Isomer contrasts in Martini 2.1.** Definitions and symbols as for Table S23.

| Martini 2.1 (Table S24): 1,3 minus adjacent | Residues | Peptides per box | ΔO, primary | ΔO, late | Δd (nm), primary | Δd (nm), late | ΔU, primary | ΔU, late | Closer isomer shares more, primary / late |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| WKW − KWW‡ | 3 | 600 | −0.026 (−−) | −0.018 (−−) | +0.099 (++) | +0.099 (++) | +0.00 (oo) | +0.02 (oo) | yes / yes |
| SWKWS − SKWWS | 5 | 600 | +0.055 (++) | +0.050 (++) | −0.059 (−−) | −0.044 (−−) | −0.01 (oo) | +0.06 (oo) | yes / yes |
| SWKWS − SKWWS | 5 | 1,200 | +0.073 (++) | +0.064 (++) | −0.055 (−−) | −0.045 (−−) | −0.21 (−−) | −0.12 (−−) | yes / yes |
| SSWKWSS − SSKWWSS | 7 | 600 | +0.027 (++) | +0.025 (+o) | −0.006 (oo) | +0.011 (o+) | −0.29 (−−) | −0.28 (−−) | yes / no |
| SSWKWSS − SSKWWSS | 7 | 1,200 | +0.051 (++) | +0.040 (++) | −0.041 (−−) | −0.019 (−−) | −0.45 (−−) | −0.43 (−−) | yes / yes |
| WKW − WWK† | 3 | 600 | −0.063 (−−) | −0.059 (−−) | +0.177 (++) | +0.178 (++) | +0.43 (++) | +0.62 (++) | yes / yes |
| WKW − WWK† | 3 | 1,200 | −0.058 (−−) | −0.058 (−−) | +0.168 (++) | +0.176 (++) | +0.50 (++) | +0.62 (++) | yes / yes |
| SWKWS − SWWKS† | 5 | 600 | +0.075 (++) | +0.067 (++) | −0.032 (−−) | −0.020 (oo) | −0.10 (oo) | −0.05 (oo) | yes / yes |
| SWKWS − SWWKS | 5 | 1,200 | +0.084 (++) | +0.078 (++) | −0.044 (−−) | −0.032 (−−) | −0.26 (−−) | −0.20 (−−) | yes / yes |
| SSWKWSS − SSWWKSS | 7 | 600 | +0.041 (++) | +0.041 (++) | −0.007 (−o) | +0.007 (oo) | −0.28 (−−) | −0.26 (−−) | yes / no |
| SSWKWSS − SSWWKSS | 7 | 1,200 | +0.061 (++) | +0.053 (++) | −0.043 (−−) | −0.021 (−−) | −0.43 (−−) | −0.42 (−−) | yes / yes |
| FKF − FFK‡ | 3 | 600 | −0.112 (−−) | −0.128 (−−) | +0.239 (++) | +0.283 (++) | +0.33 (++) | +0.20 (++) | yes / yes |
| FKFS − FFKS | 4 | 600 | −0.046 (−−) | −0.063 (−−) | +0.195 (++) | +0.210 (++) | +0.52 (++) | +0.50 (++) | yes / yes |
| FKFS − FFKS | 4 | 1,200 | −0.054 (−−) | −0.059 (−−) | +0.198 (++) | +0.204 (++) | +0.55 (++) | +0.56 (++) | yes / yes |
| SFKF − SFFK | 4 | 600 | −0.111 (−−) | −0.123 (−−) | +0.248 (++) | +0.273 (++) | +0.77 (++) | +0.91 (++) | yes / yes |
| SFKF − SFFK | 4 | 1,200 | −0.111 (−−) | −0.123 (−−) | +0.248 (++) | +0.272 (++) | +0.80 (++) | +0.90 (++) | yes / yes |
| SFKFS − SFFKS | 5 | 600 | +0.008 (o+) | +0.002 (oo) | +0.106 (++) | +0.109 (++) | +0.79 (++) | +0.73 (++) | no / no |
| SFKFS − SFFKS | 5 | 1,200 | +0.006 (+o) | +0.005 (oo) | +0.105 (++) | +0.107 (++) | +0.75 (++) | +0.81 (++) | no / no |
| SSFKFSS − SSFFKSS | 7 | 600 | +0.017 (++) | +0.010 (+o) | +0.096 (++) | +0.098 (++) | +0.23 (o+) | +0.32 (o+) | no / no |
| SSFKFSS − SSFFKSS | 7 | 1,200 | +0.025 (++) | +0.017 (+o) | +0.087 (++) | +0.094 (++) | +0.00 (oo) | +0.08 (o+) | no / no |
| FKF − KFF‡ | 3 | 600 | −0.072 (−−) | −0.066 (−−) | +0.173 (++) | +0.186 (++) | +0.33 (++) | +0.56 (++) | yes / yes |
| FKFS − KFFS | 4 | 600 | −0.047 (−−) | −0.058 (−−) | +0.141 (++) | +0.161 (++) | +0.78 (++) | +0.85 (++) | yes / yes |
| FKFS − KFFS | 4 | 1,200 | −0.047 (−−) | −0.052 (−−) | +0.137 (++) | +0.151 (++) | +0.77 (++) | +0.83 (++) | yes / yes |
| SFKF − SKFF | 4 | 600 | −0.073 (−−) | −0.086 (−−) | +0.257 (++) | +0.272 (++) | +0.67 (++) | +0.81 (++) | yes / yes |
| SFKF − SKFF | 4 | 1,200 | −0.075 (−−) | −0.086 (−−) | +0.254 (++) | +0.271 (++) | +0.67 (++) | +0.78 (++) | yes / yes |
| SFKFS − SKFFS | 5 | 600 | +0.025 (++) | +0.019 (++) | +0.083 (++) | +0.084 (++) | +0.99 (++) | +0.93 (++) | no / no |
| SFKFS − SKFFS | 5 | 1,200 | +0.021 (++) | +0.018 (++) | +0.085 (++) | +0.087 (++) | +0.97 (++) | +1.00 (++) | no / no |
| SSFKFSS − SSKFFSS | 7 | 600 | +0.006 (oo) | +0.001 (oo) | +0.099 (++) | +0.095 (++) | +0.27 (o+) | +0.31 (++) | no / no |
| SSFKFSS − SSKFFSS | 7 | 1,200 | +0.021 (++) | +0.015 (++) | +0.083 (++) | +0.089 (++) | −0.02 (−o) | +0.09 (o+) | no / no |
| WDF − WFD‡ | 3 | 600 | −0.008 (−−) | −0.001 (oo) | +0.026 (++) | +0.012 (++) | −0.05 (oo) | +0.01 (oo) | yes / yes |
| SWDFS − SWFDS | 5 | 600 | +0.073 (++) | +0.067 (++) | −0.040 (−−) | −0.038 (−−) | +0.80 (++) | +0.79 (++) | yes / yes |
| SWDFS − SWFDS | 5 | 1,200 | +0.071 (++) | +0.066 (++) | −0.041 (−−) | −0.036 (−−) | +0.69 (++) | +0.76 (++) | yes / yes |
| SSWDFSS − SSWFDSS | 7 | 600 | +0.065 (++) | +0.060 (++) | −0.017 (−o) | −0.009 (−o) | −0.05 (oo) | +0.02 (oo) | yes / yes |
| SSWDFSS − SSWFDSS | 7 | 1,200 | +0.077 (++) | +0.070 (++) | −0.032 (−−) | −0.021 (−−) | −0.28 (−−) | −0.26 (−−) | yes / yes |

*Adapted Martini 3.* The 1,3 isomer is closer by 0.345–0.545 nm and shares more by 0.217–0.355 in all 34 primary-window contrasts. The late window gives the same signs, and no three-run range overlaps for O or d in any batch. Site spacing and arrangement therefore coincide throughout this model. The rows establish an ordering, not a graded dependence on distance: within the KWW family the separation contrast narrows from −0.544 nm in the tripeptide to −0.459 nm in the 600-peptide heptapeptide, while the sharing contrast widens from +0.252 to +0.326.

*Martini 2.1.* Here spacing and arrangement come apart. In the primary window the 1,3 isomer is the closer one in 12 contrasts (KWW- and WFD-family penta- and heptapeptides) and shares more in all 12. Nine of these 12 separation contrasts are separated in both batches; the other three are heptapeptides at 600 peptides (−0.006, −0.007 and −0.017 nm). It is the more distant one in 22. Of these it shares less in 14 (every tri- and tetrapeptide contrast) and slightly more in eight (KFF-family penta- and heptapeptides: +0.006 to +0.025, against separation contrasts of +0.083 to +0.106 nm; five of the eight sharing contrasts are separated in both batches). The closer isomer thus shares more in 26 of 34 contrasts, whereas the 1,3 arrangement shares more in 20 of 34. Among the 28 contrasts in which both differences are separated in both batches, the closer isomer shares more in 23. In the late window the first count is 24 of 34 (21 of the 24 separated in both batches). The two additional rows are KWW-family heptapeptides at 600 peptides whose separation contrasts are unresolved (+0.011 and +0.007 nm). The opposite sharing contrasts of the two models in tri- and tetrapeptides accompany opposite separation contrasts. For FKFS minus KFFS at 600 peptides, the sharing and separation contrasts are −0.047 and +0.141 nm in Martini 2.1, versus +0.239 and −0.374 nm in adapted Martini 3.

*Box size.* Thirty contrasts are available at both box sizes. In the primary window the sharing and separation contrasts keep their sign in all 30 pairs, and the largest differences between the two box sizes are 0.025 and 0.036 nm. Twenty-eight of the sharing contrasts are separated in both batches at both sizes. In the late window the sharing contrasts keep their sign in all 30 pairs and the separation contrasts in 28. The two exceptions are the Martini 2.1 contrasts of SSWKWSS with SSKWWSS and with SSWWKSS, whose 600-peptide separation contrasts are +0.011 and +0.007 nm with overlapping ranges. In the primary window ΔU keeps its sign in 28 pairs (largest difference 0.52). The two box sizes do not isolate an effect of concentration.

*Distinct partners.* ΔU has the sign of ΔO in 18 of 34 primary-window rows in adapted Martini 3 and in 10 of 34 in Martini 2.1. An isomer that shares more does not consistently have more, or fewer, distinct partners.

**Table S25. Partner retention in pentapeptides and tripeptides (adapted Martini 3, 600 peptides).** Retention is the fraction of a molecule's partners at one time that are again partners after the lag; it is not the conditional fraction R of the main text. A partner that leaves and returns counts, so retention is not a lifetime. Symbols as in Table S23; for the tripeptide reference they refer to the two tripeptide batches. The two KFF-family contrasts share the SFKFS runs.

| Contrast, 1,3 minus adjacent | Window | Lag (ns) | Pentapeptides | Tripeptides (reference) |
|---|---|---:|---:|---:|
| SWKWS − SKWWS | primary | 1 | +0.025 (++) | +0.004 (o+) |
| SWKWS − SKWWS | primary | 3 | +0.032 (++) | −0.001 (oo) |
| SWKWS − SKWWS | primary | 10 | +0.037 (++) | −0.017 (−−) |
| SWKWS − SKWWS | primary | 30 | +0.037 (++) | −0.049 (−−) |
| SWKWS − SKWWS | primary | 100 | +0.035 (++) | −0.069 (−−) |
| SWKWS − SKWWS | late | 1 | +0.014 (++) | −0.002 (oo) |
| SWKWS − SKWWS | late | 3 | +0.016 (++) | −0.009 (−o) |
| SWKWS − SKWWS | late | 10 | +0.016 (++) | −0.024 (−−) |
| SWKWS − SKWWS | late | 30 | +0.012 (+o) | −0.055 (−−) |
| SWKWS − SKWWS | late | 100 | +0.001 (oo) | −0.104 (−−) |
| SFKFS − SKFFS | primary | 1 | +0.063 (++) | +0.075 (++) |
| SFKFS − SKFFS | primary | 3 | +0.089 (++) | +0.084 (++) |
| SFKFS − SKFFS | primary | 10 | +0.128 (++) | +0.087 (++) |
| SFKFS − SKFFS | primary | 30 | +0.168 (++) | +0.088 (++) |
| SFKFS − SKFFS | primary | 100 | +0.184 (++) | +0.078 (++) |
| SFKFS − SKFFS | late | 1 | +0.038 (++) | +0.076 (++) |
| SFKFS − SKFFS | late | 3 | +0.052 (++) | +0.084 (++) |
| SFKFS − SKFFS | late | 10 | +0.077 (++) | +0.078 (++) |
| SFKFS − SKFFS | late | 30 | +0.104 (++) | +0.068 (++) |
| SFKFS − SKFFS | late | 100 | +0.126 (++) | +0.055 (++) |
| SFKFS − SFFKS | primary | 1 | +0.106 (++) | +0.096 (++) |
| SFKFS − SFFKS | primary | 3 | +0.162 (++) | +0.116 (++) |
| SFKFS − SFFKS | primary | 10 | +0.245 (++) | +0.122 (++) |
| SFKFS − SFFKS | primary | 30 | +0.303 (++) | +0.117 (++) |
| SFKFS − SFFKS | primary | 100 | +0.281 (++) | +0.097 (++) |
| SFKFS − SFFKS | late | 1 | +0.081 (++) | +0.095 (++) |
| SFKFS − SFFKS | late | 3 | +0.123 (++) | +0.114 (++) |
| SFKFS − SFFKS | late | 10 | +0.191 (++) | +0.116 (++) |
| SFKFS − SFFKS | late | 30 | +0.253 (++) | +0.096 (++) |
| SFKFS − SFFKS | late | 100 | +0.257 (++) | +0.068 (++) |

For the KWW/WKW cores, the order of retention in pentapeptides is opposite to that in tripeptides at lags of 10 ns and longer in the primary window. SWKWS retains more of its partners than SKWWS (+0.035 to +0.037, both batches separated), whereas WKW retains fewer than KWW (−0.017 to −0.069). In the late window the pentapeptide contrast is separated in both batches up to 10 ns, in one batch at 30 ns and in neither at 100 ns (+0.001), while the tripeptide contrast is −0.104. For the KFF/FKF cores, retention has the same sign in tri- and pentapeptides at every lag. The sharing contrast therefore keeps its sign from tri- to pentapeptide in a case where the retention contrast does not. Retention was read in the panel for adapted Martini 3 only. In the Martini 2.1 pentapeptides of Table S4c the 100-ns contrast is negative with the springs retained (−0.034). The reversal thus belongs to one model and is not a general property of pentapeptides.

**Matching on presented geometry.** One comparison asks whether the difference in sharing between a tripeptide and its pentapeptide disappears when the two are compared on a common population of presented geometry. Records of WKW and SWKWS were restricted to their common support and reweighted to a common distribution of d (0.1-nm bins), and then of d together with one recorded side-chain orientation angle (30° bins). The pentapeptide-minus-tripeptide difference in sharing is +0.062 after matching d and +0.061 after adding the angle in adapted Martini 3 (late window, +0.057 and +0.057). In Martini 2.1 the values are +0.061 and +0.059 (late, +0.051 and +0.050). The difference is positive in both batches in every case, and at least 99.96% of the records lie in the common support. This comparison is between two chain contexts; it is not the spring operation of Table S4c. The estimate weights runs and molecule–frames differently from Tables S23 and S24 and cannot be expressed as a share of those contrasts. At this resolution, the site separation and one orientation angle do not remove the difference in sharing between the two contexts. The complete joint geometry was not examined. The partner counts show what the higher fraction consists of. After matching d and the angle in the primary window, each site of the pentapeptide had fewer partners than in the tripeptide (adapted Martini 3, −0.71 and −0.58; Martini 2.1, −1.24 and −1.49). The number of partners common to both sites changed little (−0.05 and −0.26), and the number of distinct partners fell (−1.24 and −2.46). The pentapeptide therefore shares a larger fraction of fewer partners; it does not have more common partners. The four counts obey ΔU = Δn₁ + Δn₂ − ΔI and are not four independent results.

**Single-peptide references.** Boxes containing one peptide supply conformational references without any partner. Atomistic references were run for SKWWS, SWKWS and SWWKS (36 trajectories, of which the SWKWS-minus-SKWWS comparison uses 24) and for WFD and WDF (24 trajectories), each sequence in both configurations from six prebuilt starting conformations, for 400 ns. Runs whose first preparation failed were prepared again before production; the archive records their identities. Single-peptide CG references for the three pentapeptides used both CG models with the default elastic terms (36 runs of 200 ns).

**Table S26. Aromatic-site separation in single pentapeptides.** Mean over six starts of the separation between the two mapped aromatic sites (nm), with the range of the six run means in parentheses; atomistic trajectories, 10–400 ns. Each set of six atomistic trajectories is projected onto both CG mappings; the two projections are not independent and add no repeats. The 36 start-to-start differences (each SWKWS start against each SKWWS start) describe spread; they are neither 36 independent repeats nor a confidence interval. The single-peptide CG rows (six starts per sequence, 50–200 ns) give the contrast only.

| Configuration | SKWWS | SWKWS | SWWKS | SWKWS minus SKWWS | Range of the 36 start-to-start differences |
|---|---:|---:|---:|---:|---|
| AA-C, adapted Martini 3 mapping | 0.713 (0.676–0.747) | 0.827 (0.769–0.872) | 0.780 (0.700–0.826) | +0.114 | +0.022 to +0.196 |
| AA-C, Martini 2.1 mapping | 0.733 (0.694–0.767) | 0.841 (0.780–0.886) | 0.801 (0.716–0.850) | +0.108 | +0.012 to +0.192 |
| AA-F, adapted Martini 3 mapping | 0.763 (0.710–0.823) | 0.792 (0.720–0.881) | 0.767 (0.688–0.807) | +0.029 | −0.104 to +0.171 |
| AA-F, Martini 2.1 mapping | 0.787 (0.734–0.852) | 0.801 (0.721–0.895) | 0.790 (0.708–0.832) | +0.013 | −0.131 to +0.161 |
| Single-peptide CG, Martini 2.1 | | | | −0.107 | −0.126 to −0.088 |
| Single-peptide CG, adapted Martini 3 | | | | −0.598 | −0.600 to −0.593 |

In AA-C the six SWKWS means all lie above the six SKWWS means. In AA-F the two ranges overlap. In the single-peptide CG runs the contrast is negative in both models. None of the six atomistic units met the preset sampling criteria, which test exchange among the major conformational states, the stability of populations across four time segments and block-based uncertainties. The atomistic values therefore describe 400-ns trajectories from prebuilt starts, not equilibrium populations. We do not use them to rank the two CG presentations or to judge the spring operation of Table S4c. A single peptide and a 600-peptide box are also different environments, so the separations in Table S26 should not be subtracted from those of assembled boxes.

**Table S27. Single WFD and WDF peptides in the two atomistic configurations.** Six starts per sequence and configuration, 10–400 ns. Ring-centre distances are between the Trp and Phe ring centres; mapped-site separations use the adapted Martini 3 mapping.

| Configuration | WFD ring-centre distance (nm) | WDF ring-centre distance (nm) | Mapped-site separation, WFD minus WDF (nm) | Range of the 36 start-to-start differences |
|---|---:|---:|---:|---|
| AA-C | 0.583 | 0.772 | −0.190 | −0.244 to −0.158 |
| AA-F | 0.690 | 0.741 | −0.064 | −0.159 to +0.010 |

The Trp–Phe ring-centre distance is the kind of coordinate biased in the WFD intervention. For single WFD peptides its mean over 10–400 ns is 0.583 nm in AA-C and 0.690 nm in AA-F. On a different coordinate, the mapped-site separation, the AA-F minus AA-C difference for WFD is +0.096 nm, positive in all 36 start-to-start comparisons (+0.037 to +0.138 nm). Within these finite windows the two configurations thus differ in how the single peptide populates both coordinates. The WFD unit in AA-F also shows the largest change between the two halves of the trajectories (+0.034 nm in the mapped separation). None of the four units met all preset sampling criteria. The values are window means, not equilibrium populations; we do not use them to explain the difference between configurations in the mixtures or to judge either force field.

**What this section does and does not support.**

- An ordering: where one isomer presents its two aromatic sites closer together, it usually also shares more of its partners. This held in all 34 contrasts of adapted Martini 3 in both windows, and in the primary window of Martini 2.1 in 26 of 34 (23 of the 28 separated in both batches); the late-window counts and the exceptions are given above. The restricted count is a post hoc selection from the same table, not a second test and not a prediction accuracy for new sequences.
- A designated operation exchanged which isomer is closer and shares more, without breaking that correspondence (Table S4c). The readouts are separate: the sharing contrast persists into chain contexts in which the retention contrast (Table S25) or the contrast in distinct partners does not, and the spring operation did not exchange the order of retention.
- It does not show an isolated effect of chain length, of the termini or of any single term other than the springs of one pentapeptide pair. It does not show that either CG model is closer to a real peptide, and the longer-peptide boxes have no atomistic assembly reference.
- It does not give a mixed direction or a joint-use response for longer peptides. In a pure box the two members of a contacting pair are the same species, so the side-resolved comparison of the main text is not defined there.
