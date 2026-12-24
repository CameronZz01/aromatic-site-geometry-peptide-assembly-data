# WFD partner counts at two Trp–Phe torsion strengths

Post hoc reanalysis of 30 existing adapted Martini 3 WFD runs. No additional simulations. Each run contributes 300 snapshots (50.5–349.5 ns, 1 ns spacing) and 180,000 peptide–frames including zeros.

## Reproduce the contrasts

Run `python recount.py` in this directory. The standard-library check validates the 30 rows in `per_run.tsv` and prints both condition means, the mean paired difference (5 minus 25 kJ/mol) and the number of positive differences for every measure. No coordinate files are needed for that step.

The free series has three packings without a distance restraint. F and N denote target distances of 0.95 and 0.80 nm, respectively, in a separate set of six packings. The two restrained comparisons reuse those six packings. Pair the two strengths within each series and packing; do not treat the 15 contrasts as independent starts. The measured separation is not exactly the target.

## Reproduce a run from coordinates

Use Python with NumPy, SciPy and MDAnalysis. Place each XTC under its run ID as specified in `manifest.tsv`, or copy the manifest and change its trajectory column to the relative paths under your input directory. The identifiers correspond to the WFD intermediate-strength and distance-restraint runs (CG archive parts 12 and 13). For example:

    python recount.py --root TRAJECTORIES --run WFD_r1_k25 --run s1_k5_F
    python recount.py --root TRAJECTORIES --manifest my_manifest.tsv

Without `--run`, the second command checks all 30 trajectories. The first 7,200 coordinates must be the 600 peptides, in production order, with 12 beads each. Use original nanometer XTC coordinates and box vectors; the grid must contain the exact requested times. The reader infers a uniform time step from the first two frames, or lists all times of a file with fewer than 1,000 frames. A re-encoded trajectory need not reproduce contacts at the cutoff. For the 1 ns grids of the Zenodo archives use `../../../../checks/deposited_manifest.tsv` with `--deposited`, which accepts a difference of at most 2 per summed count and 1e-7 nm in the mean distance. The optional `--hash` check uses **original production** XTC digests from the accepted records, not hashes of reduced or repackaged files. The optional `--cache DIRECTORY` additionally checks U and I on every peptide–frame against prior per-run NPZ files named by run ID (not bundled). All output goes to standard output.

## Quantities and provenance

- W and F are the mean numbers of different peptides contacting the Trp and Phe sites, respectively. For every focal aromatic bead, search the other peptides' aromatic beads using periodic minimum images and a 0.60 nm inclusive cutoff. Trp is beads 2–6, Phe beads 8–10 (one-based). Deduplicate by focal peptide, focal residue and partner peptide. A partner can appear once on each list. L = W + F; I counts the intersection and U the union.
- d_nm is the mean separation of the two unweighted aromatic bead centers after whole-site reconstruction. angle_pct is the percentage of peptide–frames with the 2–1–7–8 torsion within 30° of −167.7° (circular distance), **not** a mean angle. As in the earlier analysis, the free-series per-peptide distances and dihedrals were stored as single precision before aggregation; the restrained series used double precision.
- G_pct is the mean percentage of molecules in the largest component. Here two peptides are linked if two bead pairs within 0.60 nm have no bead in common, counting all 12 beads. This is a separate graph from aromatic contacts.
- Each *_count is an integer sum over all 180,000 peptide–frames. G_count sums largest-component sizes, and angle_count sums occurrences inside the reference window. Percentages use 100 times the corresponding count divided by 180,000. Paired percentage changes are in percentage points.
- W_count and F_count were measured directly from all 30 original XTC files. Both U and I reconstructed from those site lists matched the previously saved U and I for every peptide at every sampled time. The accompanying d, angle, U, I and G values were taken from the earlier run-level geometry and graph measurements. For the restrained runs, the reference-window count was recovered by multiplying the unrounded fraction by 180,000 and checking that the result was an integer within 0.00001. The optional trajectory check recomputes these quantities and compares the integer sums exactly and mean distance to 1e−10 nm.
