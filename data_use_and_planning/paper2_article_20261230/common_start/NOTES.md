# Q4 KWW: single points with four potentials

Twelve final production frames of the solvated systems, each evaluated with the four production TPR files of the same
packing: 48 combinations with one energy record each. GROMACS 2026.2, mixed precision, one CPU thread. The TPR files were
written by GROMACS 2026.0. No minimisation, no integration, no rebuilt TPR file, no sample replaced after seeing a result.

## Readout

Every difference is taken at the same coordinates of the whole system. With A or H unchanged and only the ring potential
exchanged, target minus source, the short-range LJ energy rises in all 12 frames. Values in kJ per mole of simulation boxes,
water and ions included, from engine_checks.tsv:

| Source → target | r1 | r2 | r3 |
| --- | ---: | ---: | ---: |
| SC4 A → TC5 A | 32461.000 | 32595.625 | 32925.750 |
| SC4 H → TC5 H | 34880.125 | 34918.625 | 34889.875 |
| TC5 A → SC4 A | 29687.750 | 25641.750 | 31185.125 |
| TC5 H → SC4 H | 47295.125 | 53330.625 | 49101.625 |

The largest absolute value of (H - A)SC4 - (H - A)TC5 in the potential energy is 0 kJ/mol, below the 2 kJ/mol line of the
protocol. LJ does not change between A and H at a fixed ring type, the proper-dihedral energy does not change with the ring
type at fixed A or H, and the short-range Coulomb energy is the same for all four potentials of a frame. When only the rings
are exchanged, the changes in the potential energy and in LJ (SR) differ by at most 0.125 kJ/mol, the floating-point
precision of a box-level energy. These checks verify static additivity only. The rise in total LJ does not tell how many
peptides gain a strongly repulsive pair, and it is not a free-energy difference.

Extra description, not a screening criterion: for each source, (proper-dihedral energy with A minus H)/600 at one target
ring type gives the mean of the 5-4-10-11 term per peptide. Turning the term on again for the final states of H adds
101.51-127.09 kJ/mol per peptide. Removing it from the final states of A releases only 1.26-1.52. The asymmetry comes from
the different source configurations. It does not imply a relaxation, a real temperature rise, an instability or a dynamic
response.

## Checks

- engine.py checks the coordinates, velocities, box and order of each final frame. The four systems of a packing share
  system.gro, the index file, the molecule table, the force-field files, the seed of the stochastic dynamics and the peptide
  topology apart from the exchanged ring types and the torsion. For each TPR file it checks bead types, masses and charges,
  the 9 x 9 LJ coefficients, the exclusions, the bonded terms and the virtual sites. Sites 7 and 13 are massless virtual
  sites with nonbonded interactions; each peptide has a total mass of 612 u.
- Each point runs `gmx mdrun -s TARGET/md.tpr -rerun SOURCE/md.gro -nt 1 -deffnm point`. `gmx energy -dp` extracts four terms by
  legend; no value is copied from the low-precision log. The 0 ps label of the single frame is not a production time.
- engine_audit.json records the SHA-256 of the inputs before and after the run, the digests of the program and protocol, and
  the energy record, values and log messages of each point. The engine printed no warning. A rerun ignores velocities, does
  not recompute constraints and reports no temperature or pressure. The LJ cutoff is 1.1 nm with a potential shift, so this LJ
  total differs from the unshifted LJ of selected pairs that screen.py computes from the GRO coordinates.
- The production logs of the 12 runs record 17,500,000 steps and an end time of 350,000 ps. The logs are not redistributed.
