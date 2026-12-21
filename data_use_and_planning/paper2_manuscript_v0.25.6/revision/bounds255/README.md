# Table S68a | Packing-level numerical verification

Source: `../new_si/data/sequences.tsv`, SHA-256 `a3be45b31cef8dcae6ac66d2cacdd71f72064584926343790c8568e96e522a6b`. The calculation uses retained (A) and removed (H) run summaries, not the printed group means. No frames were reread and no trajectories were added. The comparison remains post hoc.

For each arm the denominator is the number of peptides multiplied by 300 sampled frames (180,000 or 360,000). All mean counts and largest-component fractions used in the calculation were within 0.000008 counts of the nearest integer numerator. The script restores these unique numerators before taking differences. `counts.tsv` records the recovered values, not an independently observed trajectory. `change_G_num` needs the factor 100 when converted to percentage points.

Where the retained-arm shared count was unavailable (KFF and FFK), its upper bound is the number of aromatic residue pairs per peptide minus the number of aromatic partners. This gives a positive lower bound on ΔI and a negative upper bound on Δ(U−I). The displayed inequalities truncate towards zero to three decimals. Group bounds come from untruncated numerators, not averages of the printed bounds. Point estimates are rounded to the nearest value with ties away from zero: FFK packing 1 gives −203490 × 100 / 360000 = −56.525, displayed as −56.53 pp.

The 36 changes or bounds agreed with the frozen delta fields to better than 9 × 10⁻¹¹ partners per peptide or percentage points. The 12 aggregate entries (three columns by four sequences) reproduced Table S68 exactly at its displayed precision. Adapted WFD repeats the same three packings as Table S67.

From the version root, `python3 -B revision/bounds255/check.py` checks both supplied files; add `--merged` to check the integrated SI. `--table` and `--audit` print the respective records to standard output.
