# Figures 4 and S12: coefficient response and observation window

These quantitative grids ask whether WFD requires complete removal of the
aromatic dihedral for a response and whether the A/H cluster gap persists.
The 25-to-5 comparison already changes sharing and largest-cluster fraction
in opposite directions. In both sequences the mean H−A gap is less negative
in the final window, although it is more negative for KWW packing 1.
This is descriptive evidence, not a threshold or convergence test.

## Data and reproduction

Run `python3 -B render.py` with Python 3.11+, NumPy, Matplotlib, Pillow and
the panel alignment module available. The plotting script is independent of
the earlier figure generator. It preserves that generator's discrete x
categories, measurement definitions, three-packing order and arm colours.
All panels are drawn from numerical records; no image manipulation, curve
smoothing, interpolation or imputation. PNGs, PDFs and SVGs are generated
from one set of axes. QA overlays and colour/grayscale previews are for
inspection only.

The source is `tables/p1` in the manuscript package. All 10,500 frame
records (18 trajectories with 600 peptides each) have been checked for
sampling time, identity and largest-cluster denominator. For d, share and
lcc, the frame averages reproduce all 276 rows of run_windows.tsv. The
same fields reproduce 92 mean rows, 234 paired contrasts and 78 average
contrasts, each within 2e−10 in original units. Each trajectory is sampled
at 1 ns intervals from 0.5 ns. The 350 ns continuation does not create
additional replicates. Pairing is by packing within a sequence only.

- 4a–c use 12 WFD rows: four coefficients × three starts, 50.5–349.5 ns.
  Data are d in nm, 100 × share and 100 × lcc, respectively. Offsets
  separate starts 1–3 at each coefficient; the orange bar is the equal-weight
  mean, not an additional observation.
- 4d,e and S12 use the same 168 nonoverlapping 50 ns blocks: two sequences
  × A and H × three packings × fourteen blocks. Each point is a 50-frame
  average placed at 25, 75, …, 675 ns. In 4d,e the mean is over the three
  packing values; S12 exposes all twelve individual traces instead of
  adding confidence bands. A retains both terms (75 kJ/mol for the aromatic
  pair); H removes only the aromatic–aromatic term (0 kJ/mol).
- 4f,g use 24 window records for H−A, of which six WFD records are reused
  from 4a–c. The points show 100 × (lcc in H − lcc in A) for each packing;
  lines connect that packing's two windows. The arithmetic mean is shown
  as a short orange bar and signed value. Window means agree with averages
  over six and four blocks, respectively. The initial 0–50 ns block is in
  the trajectories but not the window summaries.
- In total 198 of the 276 window rows supply plotted values. The other 78
  are 42 intermediate-strength blocks (not continued) and 36 overlapping
  summaries (350–700, 500–600 and 600–700 ns) outside the two specified
  windows. No packing exclusions, degree conditioning, inferential tests,
  multiplicity corrections or model-based intervals.

## Render checks

The source validator passed 20 checks. The only advisory is the absence
of a TIFF; the specified deliverables are vector PDF and SVG plus 600 dpi
PNG, not a TIFF submission package. The two alignment audits passed 6 and
7 comparisons with 1.5 pt tolerance, no exemptions. Both PDFs passed text
and collision checks with zero spacing issues, failures or warnings.
The four contained fill overlays in Figure 4 are the mean annotations
inside the plotting areas, with no intersecting strokes.

| Output | PDF size | Minimum glyph | SVG text nodes | PNG pixels |
|---|---|---|---|---|
| Figure 4 | 178 × 159 mm | 7 pt | 112 | 4204 × 3755 |
| Figure S12 | 178 × 106 mm | 6.8 pt | 100 | 4204 × 2503 |

Colour and grayscale review at export dimensions:

| Panel | Visual check and evidence role | Alignment / collision |
|---|---|---|
| 4a | Fixed offsets separate all three spacing measurements at each coefficient. | pass / pass |
| 4b | Shared-partner increase from 25 to 5 is visible on the common packing order. | pass / pass |
| 4c | The spread of the cluster fractions at 5 remains visible. | pass / pass |
| 4d | WFD A/H line ends, 350 ns rule and both shaded windows are distinct. | pass / pass |
| 4e | KWW uses the same axes; 14 points per arm, including the initial block. | pass / pass |
| 4f | WFD means −39.36 to −27.43 pp clear the axis. Square and triangle are distinct. | pass / pass |
| 4g | KWW means −50.82 to −45.49 pp. Packing 1 widens from −32.43 to −58.97 pp. | pass / pass |
| S12a | WFD 1: H levels near 80%; A remains distinguishable at the ceiling. | pass / pass |
| S12b | WFD 2: the late H rise and decline are visible. | pass / pass |
| S12c | WFD 3: the last two H blocks are above the preceding plateau. | pass / pass |
| S12d | KWW 1: the A rise outpaces H, consistent with the paired exception. | pass / pass |
| S12e | KWW 2: the higher H plateau remains distinct from A. | pass / pass |
| S12f | KWW 3: the rise in H continues into the final block. | pass / pass |
