# Data and code for: Aromatic Side-Chain Geometry, Molecular Packing, and Connectivity in Peptide Self-Assembly
Zhang, Zhi; Zhu, Chunrui

Version 1.3 (release [`v1.3`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.3), 2026-12-24), for manuscript version 0.29.1 (2026-12-24).
Earlier releases remain at their tags:
[`v1.2`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.2) (manuscript version 0.25.6),
[`v1.1`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.1) (0.23.3) and
[`v1.0`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.0) (0.22.16).
Their manuscripts had other titles, the last one "Aromatic Partner Sharing and the Distribution of Peptides among
Clusters".

Figure images and the scripts that draw them, tables and the scripts that compute or check them, the result files
these scripts read, the programs that wrote those result files, the records that fixed the prespecified comparisons,
and a table locating the inputs and trajectories of all 1,284 simulations of Supporting Information (SI) Section S1.

## Contents

Folders without a prefix are in `data_use_and_planning/`.

| Path | Content |
|---|---|
| `MANUSCRIPT_MAP.md` | Each printed figure and table with the file and script that make it |
| `reproduce.py`, `requirements.txt` | Re-run the scripts and compare their outputs with this repository |
| `paper2_manuscript_v0.29.1/` | Figures and tables new or redrawn in this version: `figures/`, `source/`, `assets/data/`, `numerical_supplement/` (the numerical supplement of the article, unpacked), `checks/` |
| `paper2_ring_atom_and_context_analyses_20261224/` | Scripts of Figures 1, 4, 7 and S27; ring-atom contacts of the atomistic runs, chain context, pentapeptide springs and coarse-grained concentrations (SI Tables S115–S121) |
| `paper2_manuscript_v0.26/` | Scripts and data of Figures 3 and S14 |
| `paper2_cluster_contact_reanalysis_20261222/`, `paper2_partner_recount_20261222/` | Programs that wrote `paper2_manuscript_v0.29.1/assets/data/` (partner counts, cluster contacts, directions across comparisons) |
| `paper2_mixed_beads_surface_and_probe_20261223/`, `paper2_encounter_interface_20261224/` | WFD with mixed bead assignments, solvent-accessible surface, probe and branch analyses; contact interface of close encounters |
| `paper2_manuscript_v0.25.6/` | Figures, scripts, tables and checks carried over from manuscript version 0.25.6 (Figures S1, S2, S4–S8, S10–S13 and S18–S26; most SI tables), with `prespecification_records/` (see its `INDEX.md`) |
| `paper2_P0_network_organization_and_P1_plan_20261217/`, `paper2_P1_science_readout_20261218/`, `paper2_P0_connection_mechanism_20261218/`, `paper2_P2_WFD_20261218/`, `paper2_P0P1_WFD_20261219/`, `paper2_v0.25.2_network_reference_20261221/` | Programs of the network, time-window, distance–orientation and branch analyses |
| `paper2_core_figures/source/`, `paper2_figure6a_target_response_audit_20261208/`, `paper2_manuscript_v0.10/`, `paper2_manuscript_v0.18/` | Modules, tables and files that the scripts of version 0.25.6 use |
| `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` | Result files of the trajectory readouts, the programs that wrote them, and their locks, registrations and acceptance records |
| `docs/RUNS.tsv` | One row per simulation (1,284 rows, 21 groups): archives of its inputs and trajectory, SHA-256 of its main trajectory file and `md.tpr` |
| `docs/ARCHIVES.tsv`, `docs/zenodo_manifests/` | The 185 Zenodo archives (size, MD5) and their member lists (size, SHA-256) |
| `docs/READER_INDEX.tsv` | The program that wrote, aggregated or checked each result file |
| `docs/FORCE_FIELDS.md`, `docs/FORCE_FIELD_FILES.tsv`, `docs/READER_THIRD_PARTY_FILES.tsv` | Sources and checksums of force-field files (not redistributed) |
| `third_party/nature_figure_scripts/` | Four layout-check scripts used by the figure scripts (Apache License 2.0) |
| `IDENTITY_MAP.tsv`, `SHA256SUMS.txt` | Original and released SHA-256 of every changed file; SHA-256 of every file |

## Simulation data on Zenodo

| Record | DOI | Content | Archives | Size |
|---|---|---|---|---|
| Inputs | [10.5281/zenodo.25586417](https://doi.org/10.5281/zenodo.25586417) | Run inputs (`md.tpr`, parameter files, topologies, index files, starting structures); result tables of the network analyses and per-frame contact graphs of 18 runs | 45 | 3.72 GB |
| Atomistic trajectories | [10.5281/zenodo.25194110](https://doi.org/10.5281/zenodo.25194110) | Peptide atoms every 10 ps; full-system frames | 51 | 81.70 GB |
| Coarse-grained trajectories | [10.5281/zenodo.25586423](https://doi.org/10.5281/zenodo.25586423) | Peptide beads every 1 ns and the full system every 10 ns; for the 96 close-encounter branches, peptide beads every 20 ps | 89 | 41.58 GB |

The three records hold the inputs and trajectories of all 1,284 simulations and are public under CC BY 4.0.
`path_in_archive` in `docs/RUNS.tsv` is the run folder inside the archives. The records of inputs and coarse-grained
trajectories are new versions; [10.5281/zenodo.25194100](https://doi.org/10.5281/zenodo.25194100) and
[10.5281/zenodo.25194114](https://doi.org/10.5281/zenodo.25194114), cited in older files of this repository, are the
previous versions and lack the 138 runs of the archives named part13. Full 20-ps coarse-grained trajectories
(about 6 TB) are not included. Force-field files are not redistributed; each `md.tpr` contains all parameters used.

## Reproduction

```
python3.13 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py --out ../paper2_reproduce_run
```

`reproduce.py` copies the data folders, runs 53 jobs listed in `MANUSCRIPT_MAP.md`, and compares every file.
On macOS with Python 3.13.7, all 2,064 files compare equal (18 are PDF or SVG files with run-time
differences only, as defined at the top of `reproduce.py`). `--with-pymol` runs two further jobs, which re-render the
molecular panels of Figures S13 and S23 (PyMOL 3.1.8). Programs that read trajectories are not run by `reproduce.py`.

Table 1 can be recounted from the public trajectories: unpack the coarse-grained archives named in
`paper2_manuscript_v0.29.1/checks/deposited_manifest.tsv` into one folder and run, in
`paper2_manuscript_v0.29.1/numerical_supplement/source/rev291/sites/`,

```
python recount.py --deposited --root FOLDER --manifest ../../../../checks/deposited_manifest.tsv
```

All 30 runs pass. In one of them the recount differs from the printed count by one contact among 1.2 million, because
the public files store the coordinates re-encoded on the 1-ns grid.

## Notes

Records of the study were kept largely in Chinese; text, file names and comments were translated into English and
code, numbers and data are unchanged except for the edits marked `code_edit` in `IDENTITY_MAP.tsv` (file paths, one
font-size limit, one unused table and the reading of public trajectories in `recount.py`). Machine paths are replaced
by placeholders (`<project>` is the root of this repository). The manuscript and SI texts are not included; the printed
rows that scripts compare with are in `tables/si_table_S4a_wfd_rows.md` and `revision/si_tables_S66_S88.md` of
`paper2_manuscript_v0.25.6/`. Where a released file differs from its original, SHA-256 digests written inside released
files refer to the released file; `IDENTITY_MAP.tsv` lists both digests (576 files). Numbers and figure names
inside older records follow the manuscript version current when they were written.

## Licenses

Code: MIT License. Data, records and documentation: CC BY 4.0. Copyright (c) 2026 Zhi Zhang and Chunrui Zhu.
Third-party layout-check scripts: Apache License 2.0. See `LICENSES_README.md`.

## Citation

Zhang, Z.; Zhu, C. Data and code for: Aromatic Side-Chain Geometry, Molecular Packing, and Connectivity in Peptide
Self-Assembly, version 1.3. https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.3
