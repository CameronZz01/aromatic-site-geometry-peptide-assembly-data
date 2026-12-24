# Numerical supplement | Aromatic partners and assembly

## Offline check

Extract this ZIP into an empty directory. With Python 3.11 or later, NumPy and SciPy
already installed, run from that directory:

    python3 -I -B verify.py

Keep assertions enabled. No network, trajectory software, plotting libraries or
external files are required. Temporary files for the surface-area comparison are
created outside this directory. Use the top-level command instead of running
individual historical scripts, some of which would write intermediate files.
An exception or nonzero exit indicates a failed check. SHA256SUMS covers every
other member. The command checks these hashes before loading the data.

## What the check covers

- Tables_S113-S121.md contains the nine reference tables extracted from the SI.
  The verifier compares all table headers and rows with separately assembled
  tables. The SI text, figure files and molecular graphics are not part of this ZIP.
- source/aa29 contains counts and paired results for 48 existing atomistic runs
  (Section S53, Tables S115–S118, Figures 7 and S27). Its README defines the
  masks and units. The verifier reconstructs the responses and intervals,
  checks both margins of all 384 reclassification matrices, and compares the
  mapped primary-window changes with the earlier per-start observations.
  It recomputes unlike-pair agreement from the matrices. For all-peptide edge
  agreement only the ratio is checked against the three supplied counts.
- source/aux29/chain.tsv gives unrounded six-run isomer contrasts for each model,
  sequence pair, box size and window. It covers Figure 8 columns 7–34 (Table S119).
  Deltas are 1,3 minus adjacent within the three-residue core: O in percentage
  points, d in nm and U in partners per peptide. Sharing requires at least one
  partner; U includes zeros. The same simulations supply the two windows.
- source/aux29/springs.tsv supplies separate records for 12 pentapeptide runs
  in two overlapping windows. A retains the springs; SPRING0 sets their five
  force constants to zero. Counts are integer sums over 180,000 peptide–frames.
  Table S120 subtracts A from SPRING0 within start, then averages the differences.
  The paired geometry and primary-window sharing values are checked against
  earlier tables. Table S4c compares sequences instead of spring settings.
- source/aux29/concentration.tsv contains 120 run means (Table S121, 50.5–349.5 ns).
  There are 108 means from instantaneous trajectory volumes and 12 means from
  archived block summaries. Ion counts describe the formulations; see Section S54
  for their provenance. These records do not cover the chain-context panel.
- source/aux29/examples.json identifies the illustrations in Figures 1a, 4a and
  7b. The whole-frame open-path counts in Figure 4a are compared with the archived
  probe table. Example coordinates and per-molecule probe paths are not recomputed.

## Earlier analyses

The two subdirectories under earlier/ preserve every file of the corresponding
numerical packages, including their original notes and checksums. Their internal
version labels and distribution statements refer to those earlier packages.
See earlier/packages.tsv for source archive digests.

- series282: paired interventions, mixed bead settings, probe trials, water,
  surface areas, event support, connection histories, windows and contextual
  comparisons. See its README for the specific checks and their starting tables.
  Its Figure 4a–c correspond to the quantitative panels 4b–d here. Its
  Figure 7 results use mapped contacts; the new ring-atom analysis is separate.
- followup285: threshold times and direct links (Tables S113–S114), and the
  34-column isomer index for Figure 8. The retained verifier is named verify284.py.
  Earlier tables and new checks of the same runs are not independent replicates.

## Scope

This is a check of selected reported values from derived data. It does not
reconstruct contacts, surfaces, parent selection or concentrations from coordinates,
repeat the simulations, or validate image selection or force fields. The deposited
inputs and trajectories are identified in the manuscript's Data and Code Availability
statement. This package includes neither those archives nor a coordinate-analysis pipeline.
