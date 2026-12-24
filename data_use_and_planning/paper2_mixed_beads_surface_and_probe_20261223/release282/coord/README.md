# v0.28.2 | Coordinate replay of selected WFD graph results

This source-only supplement is used with the numerical ZIP and the indicated original local archives. It is **not** another copy of the trajectories. The two readers use the project's original C++ periodic graph routines and independently compare their output with the tables shipped for review. Input files are identified by SHA-256. Use a trusted copy and Python 3.11 with NumPy, MDAnalysis and a C++17 compiler. The tests compile only in a temporary directory. Four local processes are used. No network requests or simulations.

### Branches (Fig. 6e, direct links only)

    python3 -I -B trace.py WFD_20_trajectories.tar wfd_v0282_numerical.zip

Use paths to the actual files. The archive holds the 96 peptide-only XTC files listed under group 20 of legacy126.tsv. Only group membership at the saved starting configuration is used. Every XTC has 7,200 beads, 1,251 frames at 20 ps spacing. Compare all eight graph fields against the frame records, including t = 0. Exclude t = 0 from occupancy summaries. The numerical ZIP separately checks paired differences, averaging within each of six packings. This check does not select parent states again and cannot test water counts, thermostat data or energy from a peptide trajectory.

### Main contrasts (Figs. 2 and 4, Table S112)

    python3 -I -B contrast.py WFD_19_trajectories.tar ORIGINAL_GRID MIXED_GRID wfd_v0282_numerical.zip

ORIGINAL_GRID contains r1_A.xtc through r3_H.xtc (six unmodified-system grid files for Q5/TC5, with both endpoints retained; see original_grid.tsv). MIXED_GRID contains the 12 crossed WFD_Q4_TC5 and WFD_Q5_SC4 grid trajectories, as identified in mixed/source_frames.tsv in the numerical ZIP. Each grid has 350 half-ns-offset samples, plus the two endpoints in ORIGINAL_GRID. Group 19 contains 24 distance-restrained XTCs. This script reads 300 sampled frames per run at 50.5 to 349.5 ns and checks U, I and G at 0.60 nm. It compares each grid frame and all six 50-frame block means for the restrained trajectories; the numerical ZIP checks the paired contrasts. The six adapted Q4/SC4 unrestrained controls enter the numerical ZIP through their previously accepted frame tables, not through this coordinate replay. The original data release identifies these controls as WFD_r1_A through WFD_r3_H (A and H only) in group 12.

The readers do not recompute all panels. In particular, pooled geometric clearance is reproduced using the separate snapshot ZIP. The SHA checks in the readers require the specific reviewed numerical ZIP, not an edited copy.
