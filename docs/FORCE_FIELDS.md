# Force fields

Third-party force-field files are not redistributed in this repository or in the Zenodo records. Each run's
`md.tpr` (in the inputs record) contains every parameter that GROMACS used; `gmx dump -s md.tpr` shows them. To rerun
`gmx grompp` from the released `.top`/`.itp`/`.mdp` files, obtain the force fields below and check them against
[`FORCE_FIELD_FILES.tsv`](FORCE_FIELD_FILES.tsv), which lists the size and SHA-256 of every file used in production.

| Force field | Used for | Source | Files |
|---|---|---|---|
| CHARMM36m with modified (CHARMM) TIP3P water, from the February 2026 GROMACS port of CHARMM36 (`charmm36-feb2026.ff`) | Atomistic configuration AA-C | MacKerell laboratory GROMACS port, generated with charmm2gmx v1.0.4 (Wacha and Lemkul, *J. Chem. Inf. Model.* 2023, 63, 4246–4252) | 63 |
| Amber ff19SB with OPC water (`amber19sb.ff`) | Atomistic configuration AA-F | Port by Miletić et al. distributed with GROMACS; production used GROMACS 2026.0. Three files (`forcefield.itp`, `spc.itp`, `spce.itp`) differ from the copy shipped with GROMACS 2026.2; the parameters of the protein, OPC water and ions used here are those listed | 24 |
| Martini 3.0.0 (`martini_v3.0.0.itp`, `martini_v3.0.0_solvents_v1.itp`, `martini_v3.0.0_ions_v1.itp`) | Martini 3 runs | Martini force field distribution, version 3.0.0 (files dated 2021-03-29) | 3 |
| Martini 2.1 (`martini_v2.1.itp`, `martini_v2.0_ions.itp`) | Martini 2 runs | Martini force field distribution, version 2.1 | 2 |

Peptide topologies (`PEP_*.itp`, `peptide_*.itp`, and the coarse-grained `*_A.itp`, `*_SPRING0.itp`) were generated
for this study and are included in the inputs record. In the atomistic inputs, `topol.top` includes the force field as
`../../forcefields/<name>.ff/...`; place the two folders in a `forcefields/` directory two levels above the run
directory, or edit the include lines.
