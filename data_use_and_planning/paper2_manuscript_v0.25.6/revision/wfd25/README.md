# v0.25 Fig. 1 and Section S41

All inputs are snapshots of [the original analysis](../../../paper2_WFD_site_and_dual_network_check_20261220/REPRODUCE.md). The scripts here preserve the historical paths and configuration as provenance; run trajectory-level reconstruction from the original analysis directory with its archived dependencies, not from this copy. No trajectory is bundled. The PNG for Figure S10 is copied from that analysis. The current Figure 1 uses readout/by_run.tsv and the corresponding within-packing differences.

For a portable numerical check from stored frame counts, run `python3 -B revision/check_S41.py` from the new article directory. Tables S79–S82 are recalculated and overlap fractions checked against the separate S78 source tables. The three 600-peptide packings, not blocks or frames, serve as repeats. Original / native denotes bead assignments, not an experimental reference.
