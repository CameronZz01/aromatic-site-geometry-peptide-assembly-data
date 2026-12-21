# Display revisions, Figures 2, 6 and 7

Scope: same Python/Matplotlib sources, panel order, input observations, uncertainty definitions, chemistry and illustrations. No new simulations, tests or sampling. Manuscript-width exports (178 mm, PDF and SVG with live text; PNG at the original 600 dpi for Fig. 2 or 400 dpi for Figs. 6–7). Minimum PDF glyph 5 pt. Require rendered panel alignment within 1.5 pt, collision and text checks and individual visual inspection.

## Evidence and data contract

- **2 — quantitative grid.** How does losing the torsional term change direct links and the distribution among clusters? The two models gain both-site neighbours but differ in the total gain. a,b: paired H−A contrasts in all-bead neighbours (three packings, individual and mean); directed links by focal class / 180,000 peptide–frames, using all 36 source rows. c,d: 50 ns blocks of largest and second-largest frame-ranked shares in adapted H; means over three packings, six blocks per sequence (36 H observations displayed out of 72 A/H as before; individual series and A controls remain in S11). e: all 24 full-window observations; three-packing means of largest, other (100 − largest − isolated), isolated. Percentages at right must match S88, without enlarging the isolated category. The last block and full window have different denominators.
- **6 — schematic-led composite.** Which contacting layouts contribute to joint use or conditional second-site use? a,b identify the aromatic sites and distance restraints; c,d and e,f illustrate two geometries and two contacts, not population estimates. g enumerates all 15 nonempty masks; disjoint edges qualify for M but not R. Reuse all four original molecular renderings and mask annotations with unchanged pairwise crop, scale, colours and interpolation. No local editing. Reserve chemical ring wording in the description of the restraint.
- **7 — quantitative grid.** Does two-site use change equally on both sides? The gain on X exceeds that on Y in the displayed matched starts; joint use is a separate quantity. a,b compare X₂ and Y₂, c is the within-start difference, d is joint use. Input: all 48 arm records for the two mixtures × two models × six starts × two arms. The paired changes use contact fractions in percentage points and 95% paired t intervals (df = 5), unchanged from the original. No multiplicity adjustment or new inference.

Reuse: exact source adaptation (labels, output location, placement of the isolated percentage column only). All three unmodified sources first reproduced their corresponding manuscript PNGs pixel-for-pixel at the original resolution.

## Rendered checks

Python 3 with Matplotlib 3.10.8. Run `figure2.py` and `figures67.py` in the manuscript workspace; use the original Python dependencies, including the archived chemistry inputs. Re-run the source validator, PDF text audit with a 5 pt floor, and PDF collision audit producing the adjacent JSONs before running `verify.py`. The latter compares the changed displays with the original figures and source fractions.

| Plate | Physical width × height (mm) | PNG (px) | Min. PDF text (pt) | Aligned | PDF collisions (fail/warn) |
|---|---|---|---|---|---|
| 2 | 178 × 185 | 4204 × 4370 | 7.8 | PASS | 0/0 |
| 6 | 178 × 165.1 | 2803 × 2600 | 7 | PASS | 0/0 |
| 7 | 178 × 110.744 | 2803 × 1744 | 7.5 | PASS | 0/0 |

Static preflight: no failures. Both scripts warn about no TIFF; the requested manuscript bundle is PNG, PDF and SVG. The second script also flags the original 400 dpi PNG setting (above 300 dpi, below 600) and a width defined through a variable; the exported PDF widths were measured. Figure 6's PDF contains the four original molecular illustrations at about 100 dpi, unchanged; use the 400 dpi PNG for placement. This is a manuscript revision, not certification of final press assets.

### Panel review at 178 mm width

| Panel | Summary or illustration | Visual and integrity check | Alignment / result |
|---|---|---|---|
| 2a | Original WFD, three matched differences + mean | Shared title clear of legend; open circles and mean legible | a/b, a/c PASS |
| 2b | Adapted WFD, same design | Squares and small negative values clear of zero line | a/b, b/d PASS |
| 2c | WFD, three-packing H means | Last block 60.0% / 23.1%; raw series in S11 | c/d, a/c PASS |
| 2d | FFK, three-packing H means | Last block 58.1% / 29.9%; raw series in S11 | c/d, b/d PASS |
| 2e | Full-window means, descriptive partition | All 24 bar widths match source to 0.00003 pp. Eight isolated labels match S88; ≥9.23 pt gap. Small shares remain to scale. | Full-span outer edges PASS |
| 6a | Four sequences and side chains | Chemistry validation passed, labels intact | a/b PASS |
| 6b | 24 biased + 8 unrestrained | Distance bands and units intact | a/b PASS |
| 6c | Separated conformer | 0.79 nm, original crop | c–f PASS |
| 6d | Near conformer | 0.53 nm, same crop as c | c–f PASS |
| 6e | Partner-only interface | Mask 12, original crop | c–f PASS |
| 6f | Joint interface | Mask 14, same crop as e | c–f PASS |
| 6g | Fifteen masks and counting rules | Five text substitutions only, symbols and denominator bands intact | Full span PASS |
| 7a | ΔX₂, six matched starts and mean with 95% paired t interval | Positive effects, no clipped points | a/b, a/c PASS |
| 7b | ΔY₂, same design | All four intervals cross zero | a/b, b/d PASS |
| 7c | Within-start difference, same design | All starts positive; axis title below ticks | c/d, a/c PASS |
| 7d | ΔM, same design | Joint use on the same scale; no clipping | c/d, b/d PASS |

The inherited Fig. 6 unequal-span exemption covers single-tile versus double-tile column widths; their left anchors coincide. The 61 contained text/fill overlays are intentional, including residue blocks and sign bars; no partial overlaps were flagged. The original and revised SVGs for 6 and 7 are byte-identical after the five and one explicit text replacements, respectively. Fig. 2 panels a–d below the shared title and above e are pixel-identical. No scientific or uncertainty definitions were modified.
