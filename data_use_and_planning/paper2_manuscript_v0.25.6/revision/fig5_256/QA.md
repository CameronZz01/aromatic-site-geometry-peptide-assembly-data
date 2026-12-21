# Figures 5 and S13 — figure contract

Python, 178 mm wide, fixed-page PDF and SVG with live type, PNG at 600 dpi.
Structural adaptation of the existing two studies in one plate. Use the same
verified observations, labels and endpoints; do not interpret the 600-peptide
experiment as measuring the partner response of a designated target.

## Question, role and readout

| Panel | Question and evidence role | Data mapping / decision boundary |
|---|---|---|
| 5, neither | How often is each contact layout seen before modifying either side? Reference. | WFD, X/X. |
| 5, neighbours only | Does removing the two orientation terms on the surrounding 199 molecules favour the partner's exclusive use of both sites? Reciprocal control. | WFD, X/Y. |
| 5, target only | Can the target's exclusive use of both sites increase while joint use falls? Primary contrast with neither. | WFD, Y/X, transposed into the designated-target direction. |
| 5, both | Is the same shift seen when the neighbours are already modified? Conditional contrast with neighbours only. | WFD, Y/Y. |
| S13a | How does the KWW largest-component fraction evolve in the three uniform treatments? | 600 peptides; preserve the full three-start curves and their pointwise means. |
| S13b | Is the KWW time course representative of WFD? Sequence contrast. | Same quantity, grid and arm definitions as a. |
| S13c | Can one matched frame stand in for the window? Counterexample. | Six unchanged frames (start 2 at 150.5 ns). KWW H < OFF at this time, despite H > OFF over this run's window. |

**Figure 5, quantitative grid.** The side modified changes how the two
molecules use their sites. Total joint use need not track its three- and
four-edge subset. Use the primary 1-ns endpoints; each mark represents the
unweighted mean of the three run-specific percentages within one preparation
batch. Denominator: target–partner contacts within each run, not all 199
neighbours. Use the original ROW2/COL2 conversion into target- and partner-only
shares. Row 3 = E3 + E4, row 4 = row 3 + SAME + CROSS. Compare both batches
on identical scales. No confidence intervals, significance test or pooled
contact-level inference. Check all eight cell/batch combinations against Table
S4a, including two disjoint edges and the two total-use shares.

**Figure S13, image plate + quant.** Identical observation times give
illustrative configurations, not a time-averaged rank. Plot the qualified
largest-component fraction in A, H and OFF on the existing 0.5–349.5 ns
common grid (1 ns stride); preserve the original exclusion of KWW's extra
time-zero point. The three thin traces show start variation; thick lines are
unweighted means, not fitted trajectories. Match every open circle to its
saved image and peptide count. Use the original common crop, camera, scale
and colours; no new rendering or local adjustments. The periodic box, about
19 nm across, is the scale reference; WFD A spans the box. No new trajectory
access, graph reconstruction, inference test or equilibrium interpretation.

## Export checks

The old plate is retained for regression only. The two new plates were
drawn from the original inputs, not cropped out of an old plate. Run
`python3 -B split.py` in the intact project tree with NumPy, Matplotlib,
Pillow and pypdf; the common-grid loader is supplied by the companion
project, not bundled separately here. The render-time alignment audit is
available in the existing figure tools. Use the Python figure QA tools
for source, PDF type and collision checks, then run
`python3 -B check_exports.py` with PyMuPDF installed. The regression
reads the legacy SVG by digest and checks the actual exported markers
and paths, not just in-memory inputs.

| Audit | Figure 5 | Figure S13 |
|---|---|---|
| Physical size; PNG | 178 × 90.424 mm; 4204 × 2136, 600 dpi | 178 × 102.336 mm; 4204 × 2417, 600 dpi |
| PDF/SVG text | Selectable; PDF minimum 7.5 pt; no spacing issues | Selectable; PDF minimum 7.5 pt; no spacing issues |
| Alignment, 1.5 pt tolerance | 4 comparisons, pass | 2 labelled and 8 grid comparisons, pass; intentional wider trace plots and intervening gutter only |
| PDF collisions | 25 visible text boxes; 0 failures, 0 warnings | 24 visible text boxes; 0 failures, 0 warnings |
| Numerical regression | 32/32 old and new SVG markers agree with the primary data to within 0.000001 percentage point; 56 table values checked at displayed precision | 18/18 traces, 6/6 means and both reference lines match the archived paths after vertical translation; 18 input arrays, 18 metadata files and 126 block means checked |

Source preflight: 19 pass, zero failures, two warnings. The width is
inherited from the shared plate builder and measured above, not statically
inferred. TIFF was not requested; the PDF, SVG and PNG are the deliverables.
The alignment overlays are QA only. Collision checks produced no flagged
regions. No journal acceptance or final manuscript placement is inferred.

## Panel inspection

| Panel | Visual check at 178 mm | Result |
|---|---|---|
| 5, neither | A/B markers separate even at the near-coincident third row. The between-batch difference for M remains visible. | Pass |
| 5, neighbours only | Strong 1 : 2 signal lies within the 0–30 tick range. Top-row scales align with the lower row. | Pass |
| 5, target only | Both 2 : 1 estimates remain fully inside the right frame. Row icons distinguish strict, three/four-edge and all joint layouts. | Pass |
| 5, both | The closest pair on row 2 still separates by shape and vertical offset. Pale shading consistently marks the nested joint-use rows, not a confidence band. | Pass |
| S13a | Dashed and dotted means are distinct from the solid mean. The thin starts overlap where the values agree. All three frame markers remain visible. | Pass |
| S13b | Same limits and line key as a. Open circles agree with the lower row of images. | Pass |
| S13c | KWW 375/142/198 and WFD 472/203/333, in A/H/OFF order. All six image and six display-coordinate digests checked; common original crop [183, 170, 1313, 1330] px. Counts verified against the curves; image labels clear the boxes. | Pass |

These two displays retain all four original target conditions and all
18 original uniform-treatment runs (350 time points per run). No new
filter, extrapolation, recolouring, camera change or frame substitution.
As before, removing only the other orientation term is outside the plotted
three-arm series; the separate results are tabulated in the supplement.
