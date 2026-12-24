# Aromatic contact data for Section S53, Figures 7 and S27

These are repeated measurements on 48 existing trajectories. One matched start is one comparison unit. The same runs supply both windows and all five contact definitions. Each run has 24 restrained X peptides and 8 unrestrained Y peptides. Within each start, subtract far from near for WFD/WDF and mid from short for KWW/WKW.

Run `python verify.py` in this directory with NumPy and SciPy installed to check the stored run summaries, matrix margins, differences and intervals against the supplied counts. The script does not load trajectory coordinates, test individual atom distances or rerender the figures. It compares unrounded floating-point summaries to an absolute tolerance of 1e-8 and checks integer margins exactly. From the manuscript root, `python aa_si.py` prints Section S53 using Python's standard library.

All data files are UTF-8 tab-separated tables. `main` and `shift` denote 10–299 and 310–599 ns, respectively, both sampled at 0.1 ns intervals. In `criterion`, atom refers to the shortest ring heavy-atom distance and map to the shortest mapped aromatic bead distance; the number is the inclusive cutoff in nm. Atom 0.45 is the primary direct criterion and map 0.60 is the reference for comparing resolutions.

- `ATOM_SELECTION.tsv` lists the zero-based atom indices within a peptide. Site and sequence positions are one-based.
- `counts.tsv` gives 480 run × window × definition records. The first five counts partition 69,384 X peptide–frames using all 31 possible partners. N1, N2, I, and U are sums over those frames. Sum_O is the sum of I/U for records with a nonzero denominator; n_U_positive counts those records. Columns mask_0 through mask_15 partition 555,072 unlike pair–frames. Bits 1, 2, 4, and 8 correspond to X1–Y1, X1–Y2, X2–Y1, and X2–Y2.
- `layout_matrix.tsv` gives one row per mapped mask for each run, window and atomic cutoff. Columns atomic_0 through atomic_15 give the counts under that cutoff. The pooled classes use masks 0 (none), 1/2/4/8 (one edge), 5/10 (X only), 3/12 (Y only), and 6/7/9/11/13/14/15 (joint).
- `per_run_metrics.tsv` gives 480 rows. D counts unlike contacts and T counts all possible unlike pair–frames. Measures ending in cont use D; all uses T. SX_mol and SY_mol count shared unlike partners per X and per Y peptide, respectively.
- `paired_start_diffs.tsv` gives 240 within-start changes in the same units (a change in percent is in percentage points). The Possible contrast in Table S116 uses d_X2_all_pct minus d_Y2_all_pct within each start.
- `summary_responses.tsv` gives 1,000 six-start summaries. `cross_model_welch.tsv` gives 120 AA-F minus AA-C contrasts and their Welch degrees of freedom.
- `concordance_summary.tsv` compares atomic and mapped contacts within each window, cutoff, mixture, model and restraint setting. Edge agreement includes all intermolecular site pairs, while pair agreement and layout agreement concern only unlike peptides.
