# WFD: what accompanies a shared partner?

Post hoc descriptive analysis of the same twelve 600-peptide trajectories used in Figure 1. Each of three packings contributes both W1–F2 coefficients (75, 0 kJ/mol) under both assignments. Shared packings do not imply identical production coordinates. Each primary window contains 300 frames at 50.5, 51.5, …, 349.5 ns. Intervals are in ns, [lo, hi); the six 50 ns blocks partition the same data. No new simulations or independent replicates. All results here use 0.60 nm.

## Denominators

For one focal peptide in one frame, I and U count the intersection and union of its two aromatic-site partner sets. Partners are other peptides with an aromatic contact, regardless of whether their all-bead edges qualify. Within each packing, arm and window:

- p_Ipos = n_Ipos / n_peptide_frames. The denominator is 180,000 for a primary window, 30,000 for a block. noarom is the fraction of the same denominator with U = 0.
- p_Uge2_given_Ipos = n_Ipos_Uge2 / n_Ipos. The complement counts shared-only cases with I = U = 1. mean_Uminus1_given_Ipos = sum_Uminus1_Ipos / n_Ipos. Each qualifying peptide-frame counts once, even with multiple shared partners. Setting aside one shared partner can leave other shared partners; U − 1 is not U − I.
- U, I and one_site_only (U − I) are unconditional means. O retains the Figure 1 convention: average I/U among U > 0 within each frame, then average frames equally. Neither the ratio of means nor a pooled ratio replaces O.
- G and second are the time averages of the two largest all-bead component sizes divided by 600. Singletons count, and second is zero if only one component exists.

[By packing](by_packing.tsv) and [paired changes](by_packing_delta.tsv) include count numerators and denominators. [Levels](levels.tsv) average the three packing-level statistics equally; total_* columns sum counts for audit, not as weights for averaging conditional means. [Changes](deltas.tsv) average within-packing differences, 0 minus 75. Proportions use 0–1; multiply changes by 100 for percentage points. Blocks, peptides and frames are repeated observations; no significance tests or independent-frame intervals.

## Reading the conditional results

| Assignment | k | I ≥ 1 (%) | U ≥ 2 given I ≥ 1 (%) | Mean U − 1 given I ≥ 1 | Cases with I = U = 1 / cases with I ≥ 1, summed counts |
|---|---:|---:|---:|---:|---:|
| Original | 75 | 7.132 | 64.928 | 1.115 | 13,505 / 38,512 |
| Original | 0 | 47.206 | 89.842 | 5.125 | 25,863 / 254,912 |
| Adapted | 75 | 85.457 | 99.99155 | 9.909 | 39 / 461,470 |
| Adapted | 0 | 99.814 | 99.99926 | 7.939 | 4 / 538,998 |

The binary indicator is nearly saturated under the adapted assignment. The number of remaining partners decreases there and increases under the original assignment, in each packing and each of its six blocks. Conditioning selects different peptide-frames across arms. This describes simultaneous contacts, not partner replacement, a bridge between components, or a causal route to G.

For adapted p_Uge2_given_Ipos, two block contrasts are zero (packing 3, 250–300 ns; packing 1, 300–350 ns); both arms reach 1. The other 16 contrasts are positive. The adapted second-component change varies across packings (−4.40, +15.06, +12.47 percentage points), with negative changes in all three first blocks and in packing 1 for 100–150, 150–200 and 200–250 ns. All remaining packing-by-block changes for that metric are positive. O increases in every packing and block for each assignment; G increases in each for the original and decreases in each for the adapted assignment. These are descriptions of a finite observation window.

## Reproduction within this project

Run `python3 -B counts.py` with Python ≥3.11 and NumPy. [Audit](audit.json) lists the input SHA-256 values checked against the extraction record and the historical sources table. Original arrays supply per-peptide I, U and component fractions. For the adapted assignment, I = n_shared and U = n_site0 + n_site1 − n_shared; component sizes are sorted per frame. The adapted 350.5–699.5 ns continuation is excluded. No full trajectory is decoded here. The input arrays are local project dependencies, not bundled in this folder.

The script validates the absolute grid, partitions all integer counts across blocks, checks all 84 matching [SI rows](../new_si/data/assignments.tsv) for frames, O, G, U, I, noarom and second, and checks the corresponding Figure 1 [source levels and contrasts](../../figure_source/v024/). Maximum absolute difference from these reference fields is less than 4 × 10⁻¹¹. This is numerical consistency, not independent replication.
