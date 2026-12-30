# Rigid WFD probe, 0.40 nm (WFD half of Figure 3c)

This folder reproduces the **eight plotted means and their six-packing ranges** of the WFD runs from the sampled peptide coordinates. It does not run dynamics, infer solvent access or binding, reproduce the sensitivity panels, or redraw the figure. No water, ions, full trajectories or precompiled libraries are included.

## Replay in this directory

- Snapshots: unpack the two archives `cg_reduced__cg_distance_and_orientation__part13_01.tar` and `_02.tar` (see `docs/ARCHIVES.tsv`) into one folder and run `python3 -B extract.py FOLDER snapshots` (MDAnalysis 2.10.0).
- Full coordinate replay, after the snapshots: `python3 -B replay.py`. Requires Python 3.11+, NumPy, SciPy and a C++17 compiler named `c++` (or set `CXX` to the compiler executable). The directory must be writable: the script builds the included source into a temporary library, uses three workers, then cleans up automatically. Use a trusted local copy. No network or project files are required.
- Arithmetic check only: `python3 -B replay.py --counts-only`. Uses the Python standard library and starts at the reference counts. This does not test the geometric calculation.
- Tested on macOS with Python 3.11.8, NumPy 2.3.5, SciPy 1.15.3 and Apple clang 21.0.0. For a mismatch, check versions, input hashes, floating-point settings and trial sequence before interpreting the discrepancy. Do not replace the reference files.

Both modes passed locally. The coordinate replay agreed exactly for **720 frame-level integer triples** (165,888,000 paths). The 24 packing-specific differences for each of S, A and E and the 8 means and min/max endpoints for S and A matched the figure-source values to an absolute tolerance of 10⁻¹⁰ percentage points. The original geometric kernel is reused, not independently reimplemented.

## Inputs and trial construction

`runs.tsv` maps group-19 run identifiers to original XTC SHA-256 values. Names in the other files omit the prefix `WFD_`. The six starting packings s1–s6 each have two target distances (F = 0.95 nm, N = 0.80 nm) at two Trp–Phe torsion coefficients (k25 and k5 in kJ/mol). `snapshots/<arm>.npz` contains only `xyz` (30 × 7,200 × 3, decoded float32 nm), `box` (30 × 3 × 3 orthorhombic box vectors in nm) and `ps` (50,500 to 340,500 ps at 10,000 ps intervals). Coordinates are in the original compressed-trajectory order, 600 peptides × 12 beads, retaining the Trp virtual centre and excluding the extra restraint centre. Within each peptide, one-based bead order is Trp BB, SC1–SC5; Phe BB, SC1–SC3; Asp BB, SC1.

`extract.py` checks each public trajectory against its SHA-256 in `docs/RUNS.tsv` and takes 30 of its 352 frames. The coordinates equal those of the original 17,501-frame trajectories. In 86 of the 720 frames the public files round a box length in the last digit (at most 2 × 10⁻⁶ nm), so the script takes the original box lengths from `boxes.tsv`. The arrays are then identical to those used for the article, and all integer counts are reproduced exactly.

Each frame tests 600 × 8 aromatic targets (beads 2–6, 8–10) × 48 shared directions. `replay.py` uses NumPy seed 261219. The first two peptides in the first sampled frame of each run in sorted arm order form the 48-conformer library. Per frame, the same random rotation of a Fibonacci sphere, permutations of the balanced aromatic anchors and conformers, and independent rigid rotations are used across all runs. The added virtual probe does not replace any molecule. Its anchor travels in a straight line from 1.05 to 0.55 nm from the target bead. Every probe bead must stay at least 0.40 nm from every included obstacle bead along the entire path. `sweep.cpp` uses orthorhombic minimum images and exact point-to-segment distances; only the rigid probe and 0.40 nm threshold are compared here.

## Arithmetic

`counts.tsv`: j is the zero-based frame index, n = 230,400 trials per frame. The target peptide alone gives self_open (S); all 600 peptides give all_open (A). Extra blocking E = S − A. Percentages use **all trials**, not just paths that pass the target. Average frames equally within runs. `deltas.tsv` gives second minus first in percentage points within each packing. RF and RN are k5 minus k25 at fixed F or N. D25 and D5 are N minus F at fixed coefficient. `figure4b.tsv` gives the mean, minimum and maximum over six paired differences, not confidence intervals. The probe tests geometric clearance in frozen configurations, not whether paths connect to bulk solution.
