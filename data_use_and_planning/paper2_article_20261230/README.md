# Figures 1–10, S28 and S29 and the analyses of Sections S55–S60

| Folder | Content |
|---|---|
| `figures/`, `figure_source/` | Figures 1–10, S28 and S29; their scripts and data |
| `kww/` | Section S58: 24 KWW runs at two distances and two torsional coefficients. `frames.tsv` and `paths.tsv` hold the counts per snapshot; `tables.py` computes the other tables, except `torsion.tsv` and `clusters.tsv` (histograms) |
| `kww_beads/` | Section S59: KWW with four bead assignments. `frames.tsv`, `events.tsv` and `contact_history.tsv` hold the counts; `tables.py`, `check_tables.py` and `across_sequences.py` compute and check the others |
| `common_start/` | Section S59: static check of two ring models on the same configurations |
| `n200/` | Figure 5 and Section S60: joint use of both sites in the N200 runs |
| `section_S55/`, `section_S56/`, `section_S57/`, `table_S90b/` | Sections S55–S57 and Table S90b. `section_S56/runs.tsv` collects the per-run values of 528 runs with serine flanks from the result tables of the chain-context analyses |
| `common_probe/` | Figures 4c, 4d and S28: a common rigid probe in 60 unrestrained runs, and surface areas on the same frames |
| `trajectory_recount/` | Recounts the tables per snapshot, the histograms and the concentrations of `kww/` and `kww_beads/` from the public trajectories |
| `prespecification_records/` | Plans fixed before these readouts |

`section_S55/replay_joint.py`, `section_S57/measure.py` and `section_S57/verify.py` need the snapshots that
`paper2_mixed_beads_surface_and_probe_20261223/reproduce/probe/extract.py` takes from the public trajectories. The command lines
are in the `README.md` of the repository.

Columns: `U` distinct aromatic partners per peptide, `I` partners shared by both sites, `L = U + I`, `O` percentage of partners
that are shared, among peptides with partners, `G` percentage of peptides in the largest cluster, `S`, `A` percentage of paths
that clear the target alone and the full assembly, `E = S − A`. In `kww/`, `F` and `N` denote target distances of 0.95 and
0.80 nm and `k5`, `k25` the Trp–Trp coefficient in kJ/mol. In `kww_beads/`, `A` and `H` denote the Trp–Trp term retained and removed.
