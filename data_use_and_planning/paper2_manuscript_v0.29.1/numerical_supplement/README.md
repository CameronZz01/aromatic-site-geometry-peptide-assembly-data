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

- Table_1.md reproduces the main WFD comparison. For each spacing condition
  the verifier computes the 5 minus 25 kJ/mol contrast within each packing,
  then averages across the matched packings (three free, six per distance).
  The free series has no spacing restraint. Its packings are separate from
  the six shared by the two distance targets. In source/rev291/sites/per_run.tsv,
  condition F indicates a 0.95 nm target and N indicates 0.80 nm; the columns
  W and F are instead the site-specific numbers of Trp and Phe partners.
  L = W + F and U = L − I. Counts include zeros. Each denominator is 180,000
  peptide–frames (600 molecules × 300 snapshots; 50.5–349.5 ns). Only the
  angular population and largest-cluster fraction are expressed as percentages.
  Angle is the population within 30° of the reference torsion (−167.7°),
  not a mean angle. The mean separation d is a run-level input in nm.
  The verifier prints both
  site-specific changes with their packing ranges and checks each U, I and G
  against an earlier 0.60 nm recount (source/rev291/site_reference.tsv).
  Changes are computed before rounding, so displayed values need not add exactly.
- Tables_S101-S101b.md includes the original S101 and the two additional tables.
  S101 uses partner and cluster counts and probe changes. The verifier calls
  rev291.blocks() to rebuild S101a and S101b and compare all column headers and rows.
  These are further analyses of the same 24 WFD trajectories, not new simulations.
- source/rev291/frames.tsv records 30 snapshots per run at 10 ns intervals
  (50.5–340.5 ns), two probe types and three clearance distances. Each trial
  set contains 600 peptides × 8 aromatic beads × 48 trials. Every row counts
  paths clearing the target alone, all peptides, and the difference. The
  corresponding percentages are S, A and E = S − A. The conditional fraction
  blocked, B = 100 E/S, uses only the paths that clear the target. The
  verifier reconstructs arms.tsv for the full, even and odd snapshot
  grids, then checks the four paired contrasts per packing in crossed.tsv.
  The archived 0.40 nm rigid-probe subset, paired comparisons and event
  summaries are checked against the earlier files. The late-entry subset in
  S89c.tsv restricts the time of contact while preserving the 20-frame follow-up.
- Rounding note: for 0.80 nm, packing 4, the change in largest-cluster fraction
  is +7.965 percentage points. Table S89c in v0.29 displayed +7.96;
  Tables S89c and S113 in v0.29.1 both show +7.97. The difference is rounding
  at the midpoint, not a different observation. The original derived inputs
  have not been changed.
- Tables_S113-S121.md contains the nine reference tables extracted from the SI.
  The verifier compares all table headers and rows with separately assembled
  tables. The full SI, figure files and molecular graphics are not part of this ZIP.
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

The series282 and followup285 subdirectories under earlier/ preserve every file of the corresponding
numerical packages, including their original notes and checksums. Their internal
version labels and distribution statements refer to those earlier packages.
See earlier/packages.tsv for source archive digests.

- release029: the original v0.29 manifest and byte-exact copies of superseded
  files. The verifier checks each original payload against that manifest using
  the preserved copy when present and the identical current file otherwise.
  Use the main verifier, not the archived copy.
- series282: paired interventions, mixed bead settings, probe trials, water,
  surface areas, event support, connection histories, windows and contextual
  comparisons. See its README for the specific checks and their starting tables.
  Its Figure 4a–c correspond to the quantitative panels 4b–d here. Its
  Figure 7 results use mapped contacts; the new ring-atom analysis is separate.
- followup285: threshold times and direct links (Tables S113–S114), and the
  34-column isomer index for Figure 8. The retained verifier is named verify284.py.
  Earlier tables and new checks of the same runs are not independent replicates.

## Scope

The main command checks selected reported values from derived data. It does not
reconstruct contacts, surfaces, parent selection or concentrations from coordinates,
repeat the simulations, or validate image selection or force fields. For a separate
coordinate-level check of the WFD site counts see source/rev291/sites/README.md.
The top-level verifier runs recount.py in its numerical mode only. Its optional
trajectory mode requires external files. The deposited inputs and trajectories
are identified in the manuscript's Data and Code Availability
statement. This package does not include those archives.
