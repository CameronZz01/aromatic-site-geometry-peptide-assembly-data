# Tables S66–S88 as printed in the Supporting Information (v0.25.6)

Caption lines and table rows copied verbatim. The check scripts in this folder compare their recomputed rows with
this file; nothing else of the SI is read.

**Table S66. WFD with the orientation term retained or removed.** Each row averages three runs. *d* is the intramolecular aromatic-site separation. The percentage with *U* = 0 gives the population omitted from *O* and the conditional means in Table S84. All peptides enter *G* and the partner counts.

| Assignment | *k* | *d* (nm) | *U* = 0 (%) | *O* (%) | *G* (%) | *I* | *U* |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original | 75 | 1.132 | 35.59 | 6.91 | 2.69 | 0.0735 | 1.0923 |
| Original | 0 | 0.700 | 31.16 | 33.37 | 14.04 | 1.1817 | 3.2955 |
| Adapted | 75 | 1.124 | 0.30 | 17.12 | 80.43 | 1.8172 | 10.4113 |
| Adapted | 0 | 0.601 | 0.03 | 36.06 | 41.07 | 3.1007 | 8.9304 |

**Table S67. Paired responses to term removal.** Changes are removed minus retained. Δ*O* and Δ*G* are in percentage points (pp); the other columns give changes in partners per peptide. We calculated all differences before rounding.

| Assignment | Packing | Δ*O* | Δ*G* | Δ*I* | Δ(*U*−*I*) | Δ*U* |
|---|---|---:|---:|---:|---:|---:|
| Original | 1 | +26.35 | +14.52 | +1.139 | +1.182 | +2.321 |
| Original | 2 | +26.26 | +8.93 | +1.059 | +1.002 | +2.061 |
| Original | 3 | +26.79 | +10.60 | +1.126 | +1.102 | +2.228 |
| Original | Mean | +26.46 | +11.35 | +1.108 | +1.095 | +2.203 |
| Adapted | 1 | +18.82 | −24.20 | +1.273 | −2.677 | −1.404 |
| Adapted | 2 | +18.78 | −49.39 | +1.260 | −2.720 | −1.460 |
| Adapted | 3 | +19.21 | −44.48 | +1.317 | −2.896 | −1.579 |
| Adapted | Mean | +18.94 | −39.36 | +1.283 | −2.764 | −1.481 |

**Table S68. Removal of the adjacent aromatic orientation term under the adapted bead assignment.** This post hoc comparison uses the same 300-frame window and three paired packings per sequence. Changes in *O*, *G* and triangle closure are in pp. Degree refers to the all-bead graph, including isolates. The WFD row repeats Table S67 for comparison.

| Sequence | Peptides | Δ*O* | Δ*I* | Δ(*U*−*I*) | Δ*U* | Δ*G* | ΔDegree | ΔClosure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| KWW | 600 | +22.89 | +1.646 | −3.724 | −2.078 | −50.82 | −1.399 | +3.87 |
| WFD | 600 | +18.94 | +1.283 | −2.764 | −1.481 | −39.36 | −0.075 | +5.04 |
| KFF | 1,200 | +21.94 | ≥+1.355 | ≤−1.505 | −0.150 | −50.07 | +0.137 | +4.12 |
| FFK | 1,200 | +21.44 | ≥+1.228 | ≤−0.731 | +0.497 | −53.65 | +0.615 | +2.91 |

**Table S68a. Paired responses by packing for the adapted models in Table S68.** Each row compares removal with retention of the adjacent aromatic orientation term (50.5–349.5 ns). Partner counts include all peptides, including those without aromatic contacts. For KFF and FFK, ≥ denotes a lower bound on the gain in shared partners and ≤ an upper bound on the change in partners touching just one focal site. Δ*G* uses the all-bead graph. WFD repeats the adapted rows of Table S67.

| Sequence | Packing | Δ*I* | Δ(*U*−*I*) | Δ*G* (pp) |
|---|---:|---:|---:|---:|
| KWW | 1 | +1.634 | −3.596 | −32.43 |
| KWW | 2 | +1.678 | −3.749 | −44.91 |
| KWW | 3 | +1.626 | −3.828 | −75.11 |
| WFD | 1 | +1.273 | −2.677 | −24.20 |
| WFD | 2 | +1.260 | −2.720 | −49.39 |
| WFD | 3 | +1.317 | −2.896 | −44.48 |
| KFF | 1 | ≥+1.342 | ≤−1.612 | −63.94 |
| KFF | 2 | ≥+1.370 | ≤−1.402 | −41.83 |
| KFF | 3 | ≥+1.352 | ≤−1.502 | −44.44 |
| FFK | 1 | ≥+1.236 | ≤−0.707 | −56.53 |
| FFK | 2 | ≥+1.230 | ≤−0.701 | −44.24 |
| FFK | 3 | ≥+1.219 | ≤−0.785 | −60.17 |

**Table S69. Geometry and outcomes in the four settings.** Means of six packings. Angle is the percentage within 30° of −167.7°. *W* and *C* are secondary measures defined in Section S37.

| *k* | Target (nm) | Mean *d* (nm) | Angle (%) | *O* (%) | *G* (%) | *W* (%) | *C* (%) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.80 | 0.7993 | 2.26 | 27.96 | 62.53 | 53.38 | 52.18 |
| 5 | 0.95 | 0.9487 | 8.70 | 22.47 | 66.97 | 59.44 | 79.42 |
| 25 | 0.80 | 0.8043 | 44.44 | 27.67 | 70.10 | 66.19 | 61.54 |
| 25 | 0.95 | 0.9509 | 62.90 | 20.19 | 76.00 | 68.05 | 96.15 |

**Table S70. Paired differences in partner sharing and largest component fraction (pp).** The interaction subtracts the distance response at *k* = 25 from that at *k* = 5. Brackets show intervals. Only the first row tests the co-primary prediction.

| Contrast | Δ*O* | Δ*G* |
|---|---:|---:|
| 0.80 − 0.95 nm, equal weights | +6.49 [6.30, 6.67] | −5.17 [−17.20, +6.86] |
| 0.80 − 0.95 nm, *k* = 5 | +5.49 [5.29, 5.68] | −4.44 [−22.49, +13.60] |
| 0.80 − 0.95 nm, *k* = 25 | +7.48 [7.08, 7.89] | −5.90 [−16.20, +4.40] |
| *k* = 5 − 25, 0.80 nm | +0.29 [−0.16, +0.73] | −7.58 [−22.14, +6.98] |
| *k* = 5 − 25, 0.95 nm | +2.28 [2.13, 2.44] | −9.03 [−15.57, −2.50] |
| Interaction | −2.00 [−2.52, −1.47] | +1.46 [−15.41, +18.32] |

**Table S71. Differences at fixed target separation, *k* = 5 minus 25 (pp).** The four intervals use a Bonferroni correction (98.75% each; family coverage target 95%). Counts give connections with an aromatic contact divided by all new connections, pooled for inspection only.

| Target (nm) | Δ*W* | Δ*C* | Counts, *k* = 5 | Counts, *k* = 25 |
|---|---:|---:|---:|---:|
| 0.80 | −12.80 [−14.12, −11.49] | −9.36 [−23.52, +4.80] | 99/196 | 118/196 |
| 0.95 | −8.61 [−9.85, −7.37] | −16.73 [−29.13, −4.32] | 97/122 | 99/103 |

**Table S72. Follow-up of the 30 encounters with one direct edge at the next sample.** Time zero here is the sample with that edge. Entries count encounters with any direct edge between the original groups; parentheses require the original peptide pair. The two sampled series include both endpoints.

| Aromatic contact at time zero | Encounters | At 5 ns | All 6 samples, 1 ns apart | All 251 samples, 20 ps apart |
|---|---:|---:|---:|---:|
| Present | 16 | 12 (7) | 12 (6) | 2 (0) |
| Absent | 14 | 5 (2) | 3 (1) | 0 (0) |
| All | 30 | 17 (9) | 15 (7) | 2 (0) |

**Table S73. Probe passage at fixed target separation.** Absolute percentages include all peptide obstacles. Changes are *k* = 5 minus 25 in pp. The last column equals the change with only the target present minus the change in additional blocking, before rounding. Intervals condition on the chosen probes and paths.

| Probe | Target (nm) | Passage at *k* = 25 / 5 (%) | ΔTarget alone | ΔAdditional blocking | ΔAll peptides |
|---|---:|---:|---:|---:|---:|
| Bead | 0.80 | 6.646 / 4.296 | +1.506 | +3.856 | −2.350 [−2.625, −2.075] |
| Bead | 0.95 | 6.946 / 5.586 | +0.813 | +2.173 | −1.360 [−1.507, −1.213] |
| WFD | 0.80 | 0.932 / 0.519 | +0.188 | +0.601 | −0.414 [−0.469, −0.358] |
| WFD | 0.95 | 1.037 / 0.788 | +0.061 | +0.309 | −0.248 [−0.277, −0.219] |

**Table S74. Direct connection occupancy and water proximity.** Rows give percentages by branch coefficient and differences in pp. The first row is primary. Water proximity averages the two original groups equally after computing *W* within each group every 0.5 ns.

| Measure or subset | *k* = 5 (%) | *k* = 25 (%) | Difference [95% interval] |
|---|---:|---:|---:|
| Occupancy, all | 28.38 | 42.58 | −14.20 [−34.88, +6.48] |
| Source *k* = 5 | 27.45 | 42.90 | −15.45 [−35.05, +4.15] |
| Source *k* = 25 | 29.31 | 42.27 | −12.96 [−40.07, +14.16] |
| Target 0.80 nm | 21.37 | 27.24 | −5.87 [−35.58, +23.83] |
| Target 0.95 nm | 35.39 | 57.92 | −22.53 [−45.89, +0.83] |
| First 1 ns | 4.63 | 4.67 | −0.04 [−7.46, +7.38] |
| Remaining 24 ns | 29.37 | 44.16 | −14.79 [−36.10, +6.51] |
| Water proximity, all | 60.01 | 65.91 | −5.89 [−6.41, −5.38] |

**Table S75. First connection, aromatic contacts and follow-up.** Counts describe 48 branches per coefficient. A direct edge can involve different peptides at different times. Five-nanosecond follow-up requires first detection by 20 ns; one and two late arrivals, respectively, lacked this follow-up.

| Observation | *k* = 5 | *k* = 25 |
|---|---:|---:|
| Ever connected | 39/48 | 47/48 |
| Ever had two edges with no shared peptide | 26/48 | 29/48 |
| Median time to first connection among arrivals (ns) | 4.18 | 4.40 |
| Aromatic contact at first connection | 16/39 | 26/47 |
| Aromatic contact on a direct edge among connected samples | 15,465/17,028 | 24,980/25,550 |
| Same numerator among all samples | 15,465/60,000 | 24,980/60,000 |
| Direct edge 5 ns after first connection | 17/38 | 20/45 |
| Direct edge at every 20 ps sample over those 5 ns | 0/38 | 2/45 |

**Table S76. Neighbours present alongside one shared partner.** Eligible is the number of peptide–frames with *I* ≥ 1. Alone counts those with *U* = 1. The first percentage is eligible divided by 180,000 per run. The next percentage is the fraction of eligible records with at least one more neighbour. The last column gives their mean number of other neighbours over **all** eligible records, including zeros. In each Mean row the two count columns are totals; all other entries are unweighted means of the three run estimates.

| Beads | *k* | Packing | Eligible | Alone | Eligible (%) | Another (%) | Mean others |
|---|---:|---|---:|---:|---:|---:|---:|
| Original | 75 | 1 | 12,758 | 4,588 | 7.09 | 64.0383 | 1.080 |
| Original | 75 | 2 | 12,997 | 4,463 | 7.22 | 65.6613 | 1.145 |
| Original | 75 | 3 | 12,757 | 4,454 | 7.09 | 65.0858 | 1.120 |
| Original | 75 | Mean | 38,512 | 13,505 | 7.13 | 64.9285 | 1.115 |
| Original | 0 | 1 | 86,165 | 8,508 | 47.87 | 90.1259 | 5.276 |
| Original | 0 | 2 | 82,269 | 8,982 | 45.70 | 89.0822 | 5.031 |
| Original | 0 | 3 | 86,478 | 8,373 | 48.04 | 90.3178 | 5.066 |
| Original | 0 | Mean | 254,912 | 25,863 | 47.21 | 89.8419 | 5.125 |
| Adapted | 75 | 1 | 153,973 | 10 | 85.54 | 99.9935 | 9.779 |
| Adapted | 75 | 2 | 153,766 | 20 | 85.43 | 99.9870 | 9.889 |
| Adapted | 75 | 3 | 153,731 | 9 | 85.41 | 99.9941 | 10.059 |
| Adapted | 75 | Mean | 461,470 | 39 | 85.46 | 99.9915 | 9.909 |
| Adapted | 0 | 1 | 179,645 | 0 | 99.80 | 100.0000 | 7.885 |
| Adapted | 0 | 2 | 179,657 | 4 | 99.81 | 99.9978 | 7.926 |
| Adapted | 0 | 3 | 179,696 | 0 | 99.83 | 100.0000 | 8.007 |
| Adapted | 0 | Mean | 538,998 | 4 | 99.81 | 99.9993 | 7.939 |

**Table S77. Partner counts and cluster sizes in consecutive 50 ns blocks.** A block starting at *t* contains frames from *t* + 0.5 to *t* + 49.5 ns. No partner is the percentage of all peptide–frames with *U* = 0. The means of *U* and *I* include zeros. Others is the conditional mean in Table S76, recomputed within each block. G and Second are the percentages of the 600 peptides in the largest and second-largest connected components. A missing second component contributes zero.

| Beads | *t* (ns) | *k* | No partner (%) | *U* | *I* | Others | G (%) | Second (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Original | 50 | 75 | 35.536 | 1.09 | 0.07 | 1.09 | 2.71 | 1.97 |
| Original | 50 | 0 | 32.597 | 2.82 | 1.01 | 4.49 | 8.41 | 5.62 |
| Original | 100 | 75 | 35.538 | 1.10 | 0.07 | 1.14 | 2.60 | 1.98 |
| Original | 100 | 0 | 31.678 | 3.15 | 1.13 | 4.92 | 12.43 | 6.86 |
| Original | 150 | 75 | 35.353 | 1.10 | 0.07 | 1.12 | 2.97 | 2.07 |
| Original | 150 | 0 | 30.361 | 3.35 | 1.20 | 5.10 | 14.45 | 7.39 |
| Original | 200 | 75 | 35.556 | 1.10 | 0.08 | 1.10 | 2.62 | 2.04 |
| Original | 200 | 0 | 31.067 | 3.38 | 1.21 | 5.27 | 14.27 | 8.35 |
| Original | 250 | 75 | 35.682 | 1.09 | 0.07 | 1.11 | 2.72 | 2.06 |
| Original | 250 | 0 | 30.690 | 3.51 | 1.26 | 5.40 | 15.83 | 9.47 |
| Original | 300 | 75 | 35.883 | 1.08 | 0.07 | 1.12 | 2.52 | 1.93 |
| Original | 300 | 0 | 30.553 | 3.55 | 1.27 | 5.45 | 18.85 | 9.65 |
| Adapted | 50 | 75 | 0.829 | 9.55 | 1.61 | 9.16 | 52.62 | 22.32 |
| Adapted | 50 | 0 | 0.101 | 8.22 | 2.96 | 7.24 | 18.01 | 15.33 |
| Adapted | 100 | 75 | 0.406 | 10.14 | 1.74 | 9.65 | 69.22 | 22.40 |
| Adapted | 100 | 0 | 0.042 | 8.64 | 3.04 | 7.65 | 25.63 | 19.72 |
| Adapted | 150 | 75 | 0.236 | 10.47 | 1.81 | 9.95 | 79.88 | 17.59 |
| Adapted | 150 | 0 | 0.000 | 8.93 | 3.10 | 7.93 | 35.61 | 21.37 |
| Adapted | 200 | 75 | 0.146 | 10.62 | 1.86 | 10.11 | 85.73 | 12.70 |
| Adapted | 200 | 0 | 0.017 | 9.13 | 3.14 | 8.13 | 47.64 | 23.37 |
| Adapted | 250 | 75 | 0.107 | 10.79 | 1.91 | 10.22 | 97.55 | 2.40 |
| Adapted | 250 | 0 | 0.000 | 9.31 | 3.17 | 8.31 | 59.56 | 23.11 |
| Adapted | 300 | 75 | 0.076 | 10.90 | 1.96 | 10.31 | 97.59 | 2.38 |
| Adapted | 300 | 0 | 0.002 | 9.36 | 3.19 | 8.36 | 59.99 | 23.14 |

**Table S78. Overlap of aromatic contacts and network links.** We summed counts over frames within each run. For each class, the first percentage divides its linked records by all records of that class. The second divides the same numerator by all linked records. The third divides it by all 180,000 peptide–frames and gives the class contribution to mean degree. The three contributions sum to the mean degree, including isolated peptides. Two directed records represent each undirected link. The three packing estimates are averaged equally.

| Beads | *k* | Focal sites used | Linked within class (%) | Class among links (%) | Neighbours per peptide |
|---|---:|---|---:|---:|---:|
| Original | 75 | Both | 99.64 | 7.76 | 0.073 |
| Original | 75 | One | 76.04 | 82.13 | 0.775 |
| Original | 75 | Neither | 0.0159 | 10.11 | 0.095 |
| Original | 0 | Both | 97.85 | 42.10 | 1.156 |
| Original | 0 | One | 68.95 | 53.07 | 1.458 |
| Original | 0 | Neither | 0.0223 | 4.83 | 0.133 |
| Adapted | 75 | Both | 99.91 | 26.34 | 1.816 |
| Adapted | 75 | One | 56.96 | 71.00 | 4.895 |
| Adapted | 75 | Neither | 0.0312 | 2.66 | 0.184 |
| Adapted | 0 | Both | 97.00 | 44.11 | 3.008 |
| Adapted | 0 | One | 63.31 | 54.12 | 3.691 |
| Adapted | 0 | Neither | 0.0205 | 1.77 | 0.121 |

**Table S79. Partners per peptide at the two WFD sites.** Sum = *N_W* + *N_F*. Trp only and Phe only subtract *I* from the respective site counts. Each Δ row gives the mean of three paired differences. We rounded only after averaging and subtraction.

| Window | Beads | *k* | *N_W* | *N_F* | Sum | *I* | *U* | Trp only | Phe only |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Main | Original | 75 | 0.601 | 0.565 | 1.166 | 0.073 | 1.092 | 0.528 | 0.491 |
| Main | Original | 0 | 2.351 | 2.126 | 4.477 | 1.182 | 3.296 | 1.169 | 0.945 |
| Main | Original | Δ | +1.750 | +1.562 | +3.312 | +1.108 | +2.203 | +0.642 | +0.453 |
| Main | Adapted | 75 | 6.393 | 5.835 | 12.228 | 1.817 | 10.411 | 4.576 | 4.018 |
| Main | Adapted | 0 | 6.433 | 5.598 | 12.031 | 3.101 | 8.930 | 3.333 | 2.497 |
| Main | Adapted | Δ | +0.040 | −0.238 | −0.197 | +1.283 | −1.481 | −1.243 | −1.521 |
| First | Original | 75 | 0.575 | 0.535 | 1.110 | 0.070 | 1.040 | 0.505 | 0.465 |
| First | Original | 0 | 1.192 | 1.091 | 2.283 | 0.587 | 1.696 | 0.605 | 0.504 |
| First | Original | Δ | +0.616 | +0.556 | +1.172 | +0.517 | +0.656 | +0.100 | +0.039 |
| First | Adapted | 75 | 4.605 | 3.828 | 8.433 | 1.200 | 7.232 | 3.405 | 2.627 |
| First | Adapted | 0 | 4.937 | 4.149 | 9.086 | 2.565 | 6.521 | 2.372 | 1.584 |
| First | Adapted | Δ | +0.331 | +0.322 | +0.653 | +1.365 | −0.712 | −1.033 | −1.043 |

**Table S80. Within-packing differences at 0.60 nm.** The four counts are in partners per peptide. The last two columns give changes in the largest-component fraction in percentage points (pp) for the aromatic (*G_ar*) and all-bead (*G*) graphs.

| Window | Beads | Packing | Δ*N_W* | Δ*N_F* | Δ*I* | Δ*U* | Δ*G_ar* | Δ*G* |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Main | Original | 1 | +1.831 | +1.629 | +1.139 | +2.321 | +10.90 | +14.52 |
| Main | Original | 2 | +1.648 | +1.473 | +1.059 | +2.061 | +6.88 | +8.93 |
| Main | Original | 3 | +1.771 | +1.584 | +1.126 | +2.228 | +7.66 | +10.60 |
| Main | Adapted | 1 | +0.111 | −0.241 | +1.273 | −1.404 | −26.23 | −24.20 |
| Main | Adapted | 2 | +0.014 | −0.213 | +1.260 | −1.460 | −50.02 | −49.39 |
| Main | Adapted | 3 | −0.004 | −0.258 | +1.317 | −1.579 | −46.13 | −44.48 |
| First | Original | 1 | +0.581 | +0.529 | +0.501 | +0.609 | +0.76 | +1.68 |
| First | Original | 2 | +0.499 | +0.445 | +0.461 | +0.483 | +0.26 | +0.94 |
| First | Original | 3 | +0.769 | +0.694 | +0.588 | +0.874 | +0.98 | +1.64 |
| First | Adapted | 1 | +0.235 | +0.211 | +1.317 | −0.871 | −6.80 | −5.42 |
| First | Adapted | 2 | +0.391 | +0.341 | +1.384 | −0.653 | −16.82 | −16.01 |
| First | Adapted | 3 | +0.369 | +0.413 | +1.393 | −0.611 | −9.85 | −7.34 |

**Table S81. Largest components and overlap of the two graphs at 0.60 nm.** Size is the percentage of peptides in the largest component of the graph named in each row. Overlap is the percentage of that graph’s edges also present in the other graph in the same frame. We summed edge counts over frames within each run before dividing, then averaged the three percentages. A and H denote retention and removal.

| Window | Beads | Graph | Size A (%) | Size H (%) | ΔSize (pp) | Overlap A (%) | Overlap H (%) |
|---|---|---|---:|---:|---:|---:|---:|
| Main | Original | Aromatic | 3.25 | 11.73 | +8.48 | 77.62 | 79.31 |
| Main | Original | All-bead | 2.69 | 14.04 | +11.35 | 89.89 | 95.17 |
| Main | Adapted | Aromatic | 80.63 | 39.84 | −40.79 | 64.46 | 75.01 |
| Main | Adapted | All-bead | 80.43 | 41.07 | −39.36 | 97.34 | 98.23 |
| First | Original | Aromatic | 2.87 | 3.54 | +0.67 | 77.55 | 81.52 |
| First | Original | All-bead | 2.35 | 3.77 | +1.42 | 89.62 | 91.37 |
| First | Adapted | Aromatic | 20.56 | 9.40 | −11.16 | 68.59 | 76.69 |
| First | Adapted | All-bead | 19.76 | 10.17 | −9.59 | 98.00 | 98.83 |

**Table S82. Sensitivity to contact cutoff in the primary window.** The same cutoff applied to both graph definitions and the site counts. Units are as in Table S80. Each entry is a mean paired change over three packings. NA means the cutoff could not be evaluated.

| Beads | Cutoff (nm) | Δ*N_W* | Δ*N_F* | Δ*I* | Δ*U* | Δ*G_ar* | Δ*G* |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original | 0.55 | +1.613 | +1.434 | +0.966 | +2.081 | +8.51 | +10.68 |
| Original | 0.60 | +1.750 | +1.562 | +1.108 | +2.203 | +8.48 | +11.35 |
| Original | 0.65 | +1.932 | +1.734 | +1.298 | +2.368 | +8.50 | +11.93 |
| Adapted | 0.55 | NA | NA | NA | NA | NA | NA |
| Adapted | 0.60 | +0.040 | −0.238 | +1.283 | −1.481 | −40.79 | −39.36 |
| Adapted | 0.65 | NA | NA | NA | NA | NA | NA |

**Table S83. Changes in two-site use per unlike pair and in shared partners per peptide.** Δ denotes near minus separated (WFD/WDF) or short minus middle (KWW/WKW). Contact and Possible give ΔX₂ − ΔY₂ and Δ((*C_X* − *C_Y*)/*T*) in percentage points (pp). The next three columns give changes in shared partners per peptide. Each row averages six matched starts. Brackets give individual two-sided 95% paired *t* intervals for the per-peptide difference (5 degrees of freedom, no multiplicity adjustment). The last column counts starts with a larger gain per X than per Y. We calculated all contrasts before rounding.

| Mixture | Model | Contact (pp) | Possible (pp) | Δ per X | Δ per Y | Per peptide (X − Y) | X > Y |
|---|---|---:|---:|---:|---:|---:|---:|
| WFD/WDF | AA-C | +13.45 | +2.09 | +0.202 | +0.104 | +0.098 [−0.164, +0.361] | 5/6 |
| WFD/WDF | AA-F | +22.03 | +1.41 | +0.233 | +0.359 | −0.127 [−0.220, −0.033] | 1/6 |
| KWW/WKW | AA-C | +16.15 | +2.19 | +0.161 | −0.042 | +0.203 [−0.076, +0.482] | 3/6 |
| KWW/WKW | AA-F | +17.37 | +1.12 | +0.204 | +0.343 | −0.139 [−0.326, +0.049] | 2/6 |

**Table S84. WFD peptide–frames with aromatic partners and their partner counts.** Main window, 50.5–349.5 ns, 180,000 peptide–frames per run. A retains the Trp–Phe term; H removes it. A, H and Δ = H − A give equal-weight means across the three common packings. The last three columns give each packing’s change. Changes in α are in pp; *u* and *i* count partners per qualifying peptide. Differences use unrounded values.

| Beads | Quantity | A | H | Δ | Δ, packing 1 | Δ, packing 2 | Δ, packing 3 |
|---|---|---:|---:|---:|---:|---:|---:|
| Original | α (%) | 64.41 | 68.84 | +4.43 | +4.80 | +3.45 | +5.05 |
| Original | *u* | 1.696 | 4.786 | +3.091 | +3.242 | +2.943 | +3.086 |
| Original | *i* | 0.114 | 1.716 | +1.602 | +1.641 | +1.552 | +1.614 |
| Adapted | α (%) | 99.70 | 99.97 | +0.27 | +0.31 | +0.26 | +0.25 |
| Adapted | *u* | 10.443 | 8.933 | −1.510 | −1.436 | −1.488 | −1.606 |
| Adapted | *i* | 1.823 | 3.102 | +1.279 | +1.268 | +1.256 | +1.313 |

**Table S85. Contributions to Δ*U* and paired differences between bead assignments.** The α and *u* terms sum to Δ*U* for each assignment before rounding. ΔΔ denotes the H − A change with original beads minus that with adapted beads in the same packing. *U* and *I* include all peptides. The largest-component changes refer to the aromatic (*G_ar*) and all-bead (*G*) graphs. First denotes the exploratory 0.5–49.5 ns window (30,000 peptide–frames per run). Both windows reuse the same three packings.

| Window | Packing | Original α term | Original *u* term | Adapted α term | Adapted *u* term | ΔΔ*U* | ΔΔ*I* | ΔΔ*G_ar* (pp) | ΔΔ*G* (pp) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Main | 1 | +0.159 | +2.162 | +0.029 | −1.433 | +3.724 | −0.134 | +37.13 | +38.72 |
| Main | 2 | +0.110 | +1.951 | +0.025 | −1.485 | +3.521 | −0.201 | +56.90 | +58.32 |
| Main | 3 | +0.163 | +2.065 | +0.024 | −1.603 | +3.807 | −0.190 | +53.79 | +55.08 |
| Main | Mean | +0.144 | +2.059 | +0.026 | −1.507 | +3.684 | −0.175 | +49.27 | +50.71 |
| First | 1 | −0.014 | +0.623 | +0.094 | −0.965 | +1.481 | −0.817 | +7.56 | +7.11 |
| First | 2 | −0.034 | +0.517 | +0.137 | −0.790 | +1.136 | −0.923 | +17.08 | +16.95 |
| First | 3 | +0.045 | +0.829 | +0.151 | −0.761 | +1.485 | −0.805 | +10.83 | +8.98 |
| First | Mean | −0.001 | +0.657 | +0.127 | −0.839 | +1.367 | −0.848 | +11.82 | +11.01 |

**Table S86. Size and composition of the observed networks.** Three-packing means of frame averages. G and Second are the percentages of molecules in the two largest components ranked anew at each time, not the trajectories of particular clusters. Count includes isolates. The last four columns are percentages of molecules by size of their component, including singletons. Class boundaries are counts of peptides, not fitted size thresholds.

| Model | Arm | G | Second | Count | 1 | 2–7 | 8–59 | ≥60 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| WFD original | A | 2.69 | 2.01 | 347.01 | 39.59 | 49.86 | 10.55 | 0.00 |
| WFD original | H | 14.04 | 7.89 | 245.20 | 30.44 | 23.64 | 31.80 | 14.12 |
| WFD adapted | A | 80.43 | 13.30 | 4.23 | 0.32 | 0.01 | 3.81 | 95.87 |
| WFD adapted | H | 41.07 | 21.01 | 6.85 | 0.03 | 0.04 | 14.15 | 85.79 |
| KFF | A | 97.12 | 1.71 | 13.06 | 0.94 | 0.10 | 0.20 | 98.76 |
| KFF | H | 47.06 | 21.33 | 7.51 | 0.08 | 0.01 | 4.75 | 95.16 |
| FFK | A | 97.14 | 0.24 | 31.60 | 2.32 | 0.51 | 0.03 | 97.14 |
| FFK | H | 43.49 | 24.44 | 8.99 | 0.14 | 0.03 | 8.23 | 91.60 |

**Table S87. Largest-cluster response in observed and rewired graphs.** Means across the same three matched packings. The first two numeric columns show reference levels (%); Δ denotes H minus A in percentage points. The last three columns give ΔG observed minus ΔG reference, separately for each packing. Degree and Class denote the first and second schemes.

| Model | Scheme | A | H | ΔG obs. | ΔG ref. | 1 | 2 | 3 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| WFD original | Degree | 10.09 | 68.03 | 11.35 | 57.94 | -44.30 | -47.31 | -48.16 |
| WFD original | Class | 10.33 | 66.96 | 11.35 | 56.64 | -43.13 | -45.75 | -46.98 |
| WFD adapted | Degree | 99.68 | 99.97 | -39.36 | 0.29 | -24.53 | -49.67 | -44.74 |
| WFD adapted | Class | 99.68 | 99.97 | -39.36 | 0.29 | -24.53 | -49.67 | -44.74 |
| KFF | Degree | 99.06 | 99.92 | -50.07 | 0.86 | -64.80 | -42.68 | -45.31 |
| FFK | Degree | 97.67 | 99.86 | -53.65 | 2.19 | -58.79 | -46.32 | -62.40 |

**Table S88. Where were the peptides outside the largest cluster?** Figure 2e uses the same all-bead graphs as Table S86. The first three numeric columns partition the whole box (%). Isolates have no all-bead link; “Other” counts peptides in clusters of at least two outside the largest. Its value in each frame is 100% minus the isolated fraction and *G*. The last three columns give this remainder by packing. We averaged over 300 frames per packing and weighted the three packings equally before rounding.

| Model | Arm | Isolated | Largest | Other | Other, 1 | Other, 2 | Other, 3 |
|---|---|---:|---:|---:|---:|---:|---:|
| WFD original | A | 39.59 | 2.69 | 57.72 | 57.63 | 57.74 | 57.77 |
| WFD original | H | 30.44 | 14.04 | 55.52 | 52.70 | 56.97 | 56.89 |
| WFD adapted | A | 0.32 | 80.43 | 19.25 | 28.13 | 18.78 | 10.85 |
| WFD adapted | H | 0.03 | 41.07 | 58.90 | 52.66 | 68.45 | 55.59 |
| KFF adapted | A | 0.94 | 97.12 | 1.93 | 0.83 | 0.36 | 4.61 |
| KFF adapted | H | 0.08 | 47.06 | 52.86 | 65.63 | 43.04 | 49.92 |
| FFK adapted | A | 2.32 | 97.14 | 0.54 | 0.60 | 0.44 | 0.58 |
| FFK adapted | H | 0.14 | 43.49 | 56.37 | 59.38 | 46.75 | 62.98 |
