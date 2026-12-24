# v0.28.5 | Retrospective checks and Figure 8 index verification
Run python3 -B verify284.py from the extracted directory (standard library, Python 3.10+).
Inputs are derived records, not trajectories. This package cannot reconstruct bonds from coordinates, or validate a force field.
S113: counts reconstructed from observed largest-cluster percentages; temporal sensitivity checks are included.
S114: 0 = no link, 1 = marked peptides absent, 2 = one end only, 3 = at least one direct link between marked sets. index = nearest; neighborhood = 1 nm. Nearest Both multi-edge coexistence (97.2% at k = 25; 97.8% at k = 5) uses Nearest Both frames as its denominator, not all connected frames. The water files contain group means from each frame; 0 ps is excluded.
Figure 8: the 34 sequence columns and explicit 1-34 index mapping are checked from archived per-isomer means. Some comparisons share controls. No claim that the two models use the same mapping.
For internal review, not a public release.
