**Table S113. First sustained large cluster and mean largest-cluster fraction in restrained WFD.** Parentheses give k in kJ/mol. T (ns) marks the first of 20 consecutive snapshots, 1 ns apart, each with at least 570 of 600 peptides in the largest cluster. Confirmation came 19 ns later, making 330.5 ns the last observable start. A dash indicates right censoring: no qualifying stretch was complete by 349.5 ns. G (%) averages all 300 snapshots from 50.5 to 349.5 ns in each run, including those without a qualifying stretch. ΔG is G(5) minus G(25) before rounding.

| Target (nm) | Pack | T(25) | T(5) | G(25) | G(5) | ΔG (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.95 | 1 | 111.5 | 204.5 | 88.71 | 83.65 | −5.06 |
| 0.95 | 2 | — | — | 68.57 | 53.28 | −15.29 |
| 0.95 | 3 | 231.5 | 275.5 | 83.48 | 65.80 | −17.68 |
| 0.95 | 4 | 163.5 | 228.5 | 85.75 | 76.37 | −9.38 |
| 0.95 | 5 | 276.5 | 166.5 | 82.16 | 79.39 | −2.77 |
| 0.95 | 6 | 327.5 | — | 47.36 | 43.33 | −4.03 |
| 0.80 | 1 | 190.5 | — | 75.65 | 64.74 | −10.90 |
| 0.80 | 2 | 196.5 | — | 66.94 | 61.19 | −5.75 |
| 0.80 | 3 | — | — | 72.11 | 60.05 | −12.06 |
| 0.80 | 4 | — | — | 68.22 | 76.19 | +7.97 |
| 0.80 | 5 | 225.5 | — | 81.36 | 51.11 | −30.25 |
| 0.80 | 6 | 272.5 | — | 56.33 | 61.87 | +5.55 |

**Table S114. Location of direct links at first detection and over the full 25 ns in WFD.** Counts classify 48 branches per k (kJ/mol) by their first directly linked frame or by absence of a link (Never). Percentages use all 1,250 samples per branch (20 ps to 25 ns, every 20 ps), including branches that never linked. We classified each frame anew. The three linked categories sum to total direct-link occupancy (Any) before rounding. Both selections use the same branches.

| Selection | k | Both | One | Neither | Never | Both (%) | One (%) | Neither (%) | Any (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Nearest | 25 | 6 | 11 | 30 | 1 | 8.1 | 22.8 | 11.6 | 42.6 |
| Nearest | 5 | 9 | 7 | 23 | 9 | 9.5 | 11.3 | 7.6 | 28.4 |
| Patch | 25 | 13 | 16 | 18 | 1 | 19.9 | 15.7 | 7.0 | 42.6 |
| Patch | 5 | 16 | 7 | 16 | 9 | 17.8 | 7.0 | 3.6 | 28.4 |

**Table S115. Changes in partner coexistence and coordination.** The first two responses are changes in the percentage of all X peptide–frames (percentage points, pp). ΔU is the change in the mean number of distinct partners per X peptide, including zeros.

| X | Model | Window (ns) | Shared + other (pp) | Sole shared (pp) | ΔU |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFD | AA-C | 10–299 | +28.01 [19.04, 36.98] | −0.12 [−1.21, 0.97] | +0.84 [0.28, 1.39] |
| WFD | AA-F | 10–299 | +41.34 [36.12, 46.55] | +2.05 [1.05, 3.06] | +1.38 [1.07, 1.70] |
| KWW | AA-C | 10–299 | +31.90 [21.10, 42.71] | +1.17 [0.55, 1.78] | +0.24 [−0.30, 0.79] |
| KWW | AA-F | 10–299 | +44.59 [37.09, 52.08] | +3.13 [1.74, 4.53] | +1.12 [0.78, 1.46] |
| WFD | AA-C | 310–599 | +21.05 [14.43, 27.68] | −0.17 [−0.64, 0.30] | +0.72 [0.29, 1.15] |
| WFD | AA-F | 310–599 | +37.43 [22.31, 52.55] | +1.45 [−0.74, 3.63] | +1.51 [0.47, 2.56] |
| KWW | AA-C | 310–599 | +44.67 [33.95, 55.39] | +0.28 [−0.42, 0.98] | +1.07 [0.53, 1.60] |
| KWW | AA-F | 310–599 | +57.16 [52.11, 62.21] | +1.13 [−1.42, 3.69] | +2.01 [1.64, 2.38] |

**Table S116. Difference between the changes on X and Y.** Contact gives ΔX₂ − ΔY₂ using D. Possible gives the change in (C_X − C_Y)/T (both in pp). Per peptide gives the change in the difference in shared unlike partners per molecule (X minus Y; Table S83).

| X | Model | Window (ns) | Contact (pp) | Possible (pp) | Per peptide |
| --- | ---: | ---: | ---: | ---: | ---: |
| WFD | AA-C | 10–299 | +12.13 [7.00, 17.25] | +1.68 [1.01, 2.35] | +0.086 [−0.086, 0.258] |
| WFD | AA-F | 10–299 | +19.26 [14.35, 24.17] | +1.10 [0.67, 1.54] | −0.087 [−0.180, 0.006] |
| KWW | AA-C | 10–299 | +14.71 [6.34, 23.08] | +1.71 [0.87, 2.55] | +0.132 [−0.052, 0.317] |
| KWW | AA-F | 10–299 | +18.12 [13.93, 22.30] | +1.04 [0.67, 1.41] | −0.102 [−0.254, 0.051] |
| WFD | AA-C | 310–599 | +11.53 [5.67, 17.39] | +1.75 [0.83, 2.67] | +0.096 [−0.107, 0.299] |
| WFD | AA-F | 310–599 | +18.67 [10.02, 27.32] | +1.35 [0.85, 1.84] | −0.019 [−0.100, 0.061] |
| KWW | AA-C | 310–599 | +13.67 [7.29, 20.04] | +1.77 [0.98, 2.56] | +0.071 [−0.092, 0.233] |
| KWW | AA-F | 310–599 | +22.94 [18.04, 27.83] | +1.51 [0.96, 2.06] | −0.094 [−0.256, 0.069] |

**Table S117. Joint two-site use among contacting unlike pairs.** Changes in M (pp) and their direct between-model contrast (AA-F minus AA-C, Welch interval).

| Mixture | Window (ns) | ΔM, AA-C | ΔM, AA-F | Difference |
| --- | ---: | ---: | ---: | ---: |
| WFD/WDF | 10–299 | −0.36 [−2.87, 2.14] | +7.98 [5.25, 10.71] | +8.34 [5.13, 11.56] |
| KWW/WKW | 10–299 | +5.40 [2.81, 7.98] | +11.92 [7.69, 16.14] | +6.52 [2.10, 10.94] |
| WFD/WDF | 310–599 | +0.78 [−4.47, 6.04] | +5.58 [2.79, 8.37] | +4.79 [−0.59, 10.18] |
| KWW/WKW | 310–599 | +3.42 [−0.86, 7.70] | +11.32 [7.90, 14.74] | +7.90 [3.12, 12.69] |

**Table S118. Reclassification of unlike pair–frames relative to 0.60 nm mapped beads.** Counts pool 48 runs within a window. Lost and gained are contacts unique to the mapped and ring-atom definitions, respectively. Among mapped contacts with at least two edges (Multi), Changed counts those assigned to another class, including no contact. The last column divides Changed by Multi.

| Window (ns) | Cutoff (nm) | Mapped | Lost | Gained | Multi | Changed | Changed (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10–299 | 0.40 | 2,950,423 | 808,944 | 0 | 1,301,609 | 801,207 | 61.56 |
| 10–299 | 0.45 | 2,950,423 | 363,882 | 102 | 1,301,609 | 435,736 | 33.48 |
| 10–299 | 0.50 | 2,950,423 | 165,900 | 3,121 | 1,301,609 | 220,581 | 16.95 |
| 10–299 | 0.55 | 2,950,423 | 54,795 | 29,545 | 1,301,609 | 90,868 | 6.98 |
| 310–599 | 0.40 | 3,375,098 | 922,274 | 0 | 1,486,708 | 918,226 | 61.76 |
| 310–599 | 0.45 | 3,375,098 | 413,511 | 130 | 1,486,708 | 503,212 | 33.85 |
| 310–599 | 0.50 | 3,375,098 | 188,217 | 3,596 | 1,486,708 | 256,556 | 17.26 |
| 310–599 | 0.55 | 3,375,098 | 62,222 | 33,839 | 1,486,708 | 106,172 | 7.14 |

**Table S119. Isomer rankings in four-, five-, and seven-residue peptides.** For each window we counted how often the isomer with closer sites had a higher sharing fraction (O) and how often the isomer with higher O had more distinct partners (U). Denominators count isomer comparisons. M3 and M2.1 denote Martini 3 and 2.1.

| Model | Core | Closer, higher O (primary) | Higher O and U (primary) | Closer, higher O (late) | Higher O and U (late) |
| --- | --- | ---: | ---: | ---: | ---: |
| Adapted M3 | All | 28/28 | 17/28 | 28/28 | 15/28 |
| Adapted M3 | KFF | 16/16 | 16/16 | 16/16 | 15/16 |
| Adapted M3 | KWW | 8/8 | 0/8 | 8/8 | 0/8 |
| Adapted M3 | WFD | 4/4 | 1/4 | 4/4 | 0/4 |
| M2.1 | All | 20/28 | 9/28 | 18/28 | 12/28 |
| M2.1 | KFF | 8/16 | 7/16 | 8/16 | 8/16 |
| M2.1 | KWW | 8/8 | 0/8 | 6/8 | 1/8 |
| M2.1 | WFD | 4/4 | 2/4 | 4/4 | 3/4 |

**Table S120. Within-sequence effects of removing backbone springs in Martini 2.1.** On and Off are means with the original and zero spring constants, respectively. Δ is the mean of three paired differences (Off minus On); Min and Max are their extremes. Differences in O are in percentage points. Values are rounded after subtraction.

| Sequence | Measure | On | Off | Δ | Min | Max |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| SKWWS | N₁ | 2.707 | 3.147 | +0.441 | +0.391 | +0.486 |
| SKWWS | N₂ | 2.650 | 2.947 | +0.297 | +0.161 | +0.398 |
| SKWWS | L | 5.356 | 6.094 | +0.738 | +0.552 | +0.884 |
| SKWWS | I | 0.913 | 1.077 | +0.164 | +0.123 | +0.198 |
| SKWWS | U | 4.443 | 5.017 | +0.574 | +0.429 | +0.713 |
| SKWWS | B (nm) | 0.350 | 0.325 | −0.025 | −0.025 | −0.024 |
| SKWWS | d (nm) | 0.957 | 0.922 | −0.035 | −0.045 | −0.026 |
| SKWWS | O (%) | 23.21 | 23.84 | +0.63 | +0.03 | +1.38 |
| SWKWS | N₁ | 2.753 | 3.045 | +0.292 | +0.269 | +0.327 |
| SWKWS | N₂ | 2.813 | 3.147 | +0.334 | +0.254 | +0.448 |
| SWKWS | L | 5.566 | 6.192 | +0.625 | +0.533 | +0.775 |
| SWKWS | I | 1.102 | 0.906 | −0.195 | −0.237 | −0.143 |
| SWKWS | U | 4.465 | 5.285 | +0.820 | +0.769 | +0.918 |
| SWKWS | B (nm) | 0.651 | 0.573 | −0.078 | −0.079 | −0.077 |
| SWKWS | d (nm) | 0.912 | 1.024 | +0.112 | +0.106 | +0.116 |
| SWKWS | O (%) | 28.37 | 19.52 | −8.84 | −9.67 | −8.22 |

**Table S121. Peptide concentrations during production (mM).** Mean, Min, and Max summarize 120 run means over 50.5–349.5 ns. Torsions, intermediate k, and distance × k used adapted Martini 3; the other WFD rows identify the terminal/ring bead assignments. The spring runs used Martini 2.1. Table S22 reports the separate chain-context series.

| Series | Peptide | Per box | Runs | Mean | Min | Max |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Torsions | KWW | 600 | 12 | 146.85 | 146.66 | 147.11 |
| Torsions | WDF | 600 | 6 | 144.78 | 144.58 | 144.91 |
| Torsions | WFD | 600 | 12 | 145.93 | 145.70 | 146.13 |
| Torsions | WKW | 600 | 6 | 147.70 | 147.65 | 147.78 |
| Torsions | FFK | 1,200 | 9 | 322.85 | 322.64 | 323.00 |
| Torsions | FKF | 1,200 | 6 | 324.11 | 323.79 | 324.34 |
| Torsions | KFF | 1,200 | 9 | 318.93 | 318.69 | 319.21 |
| Intermediate k | WFD | 600 | 6 | 145.93 | 145.72 | 146.11 |
| Q5/TC5 | WFD | 600 | 6 | 147.34 | 147.08 | 147.59 |
| Q4/TC5 | WFD | 600 | 6 | 147.15 | 146.81 | 147.47 |
| Q5/SC4 | WFD | 600 | 6 | 145.97 | 145.77 | 146.14 |
| Distance × k | WFD | 600 | 24 | 145.86 | 145.67 | 146.00 |
| Springs | SKWWS | 600 | 6 | 143.86 | 143.51 | 144.10 |
| Springs | SWKWS | 600 | 6 | 143.05 | 142.90 | 143.23 |
