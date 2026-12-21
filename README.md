# Data and code for: Aromatic Partner Sharing and the Distribution of Peptides among Clusters
Zhang, Zhi; Zhu, Chunrui

Version 1.2 (release [`v1.2`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.2), 2026-12-21), for manuscript version 0.25.6 (2026-12-21).
Versions 1.1 (manuscript version 0.23.3) and 1.0 (manuscript version 0.22.16) remain at tags
[`v1.1`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.1) and
[`v1.0`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.0).

Figure images and the scripts that draw them, tables and the scripts that compute or check them, the result files
these scripts read, the programs that wrote those result files, the records that fixed the prespecified comparisons,
and a table locating the inputs and trajectories of all 1,272 simulations of Supporting Information (SI) Section S1.

## Contents

| Path | Content |
|---|---|
| `MANUSCRIPT_MAP.md` | Each printed figure and table with the file and script that make it |
| `reproduce.py`, `requirements.txt` | Re-run the scripts and compare their outputs with this repository |
| `data_use_and_planning/paper2_manuscript_v0.25.6/` | `figures/`, `figure_source/`, `tables/` (with `p1/` and `edge_test/`), `revision/` (scripts of Figures 1, 2, 4–7 and S10–S13, data and checks of SI Sections S34–S43), `prespecification_records/` (with `INDEX.md`) |
| `data_use_and_planning/paper2_P0_network_organization_and_P1_plan_20261217/`, `.../paper2_P1_science_readout_20261218/` | Programs that wrote `tables/network_*.tsv` and `tables/p1/` |
| `data_use_and_planning/paper2_P0_connection_mechanism_20261218/`, `.../paper2_P2_WFD_20261218/`, `.../paper2_P0P1_WFD_20261219/`, `.../paper2_v0.25.2_network_reference_20261221/` | Programs (code only) of the analyses added after manuscript version 0.23.3 |
| `data_use_and_planning/paper2_core_figures/source/` | Modules imported by the plotting scripts |
| `data_use_and_planning/paper2_figure6a_target_response_audit_20261208/` | Tables used by `v02210_target_response.py --cross-check` |
| `data_use_and_planning/paper2_manuscript_v0.10/`, `.../paper2_manuscript_v0.18/` | Files of two earlier manuscript versions that the SI links to |
| `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` | Result files of the trajectory readouts, the programs that wrote them, and their locks, registrations and acceptance records |
| `docs/RUNS.tsv` | One row per simulation (1,272 rows, 20 groups): archives of its inputs and trajectory, SHA-256 of its main trajectory file and `md.tpr` |
| `docs/ARCHIVES.tsv`, `docs/zenodo_manifests/` | The 171 Zenodo archives (size, MD5) and their member lists (size, SHA-256) |
| `docs/READER_INDEX.tsv` | The program that wrote, aggregated or checked each result file |
| `docs/FORCE_FIELDS.md`, `docs/FORCE_FIELD_FILES.tsv`, `docs/READER_THIRD_PARTY_FILES.tsv` | Sources and checksums of third-party files (not redistributed) |
| `IDENTITY_MAP.tsv`, `SHA256SUMS.txt` | Original and released SHA-256 of every changed file; SHA-256 of every file |

## Data and Code Availability statement

Paths are relative to `data_use_and_planning/paper2_manuscript_v0.25.6/`.

| Item | Location |
|---|---|
| Site-pair counts | `tables/figure3_arm_counts.tsv` |
| Contact example and replay code | `tables/figure1e_pair_fixture.pdb`, `tables/replay_figure1e_contact.py` |
| Paired network measurements; time-window data | `tables/network_paired.tsv`; `tables/p1/run_windows.tsv` |
| Figure 1 data; Figure 2 data; block means | `revision/edge_overlap/figure1_checks_and_box.tsv`; `revision/network252/degree_arms.tsv`; `revision/plate252/observed_blocks.tsv` |
| Additional numerical results (SI Sections S34–S39) | `revision/new_si/data/` (described in its `README.md`) |
| Plotting scripts | Figure 1 `revision/plate252/transfer252.py`; Figure 2 `revision/fig26_256/figure2.py`; Figures 4 and S12 `revision/fig4_256/render.py`; Figures 5 and S13 `revision/fig5_256/split.py`; Figures 6 and 7 `revision/fig26_256/figures67.py`; Figure S11 `revision/si254/blocks254.py` |
| Prespecification records | `prespecification_records/INDEX.md` |
| Simulation inputs | Zenodo Part 1 for groups 1–17; `docs/RUNS.tsv` names the archive of each run |
| Trajectory extraction | `E_meta.json` in the archives of Parts 2 and 3; reading programs indexed in `docs/READER_INDEX.tsv` |

## Simulation data on Zenodo

| Record | DOI | Content | Archives | Size |
|---|---|---|---|---|
| Part 1: inputs | [10.5281/zenodo.25194100](https://doi.org/10.5281/zenodo.25194100) | Run inputs (`md.tpr`, parameter files, topologies, index files, starting structures); result tables of the P0 and P1 analyses and per-frame contact graphs of 18 runs added in manuscript version 0.23 | 41 | 3.10 GB |
| Part 2: atomistic trajectories | [10.5281/zenodo.25194110](https://doi.org/10.5281/zenodo.25194110) | Peptide atoms every 10 ps; full-system frames | 51 | 81.70 GB |
| Part 3: coarse-grained trajectories | [10.5281/zenodo.25194114](https://doi.org/10.5281/zenodo.25194114) | Peptide beads on the 1-ns analysis grid; full system every 10 ns | 79 | 36.49 GB |

The records are public under CC BY 4.0. `path_in_archive` in `docs/RUNS.tsv` is the run folder inside the archives.
Groups 18–20 of `docs/RUNS.tsv` are the 126 runs added in manuscript version 0.24 (12.9 μs of
coarse-grained production): WFD with the original Martini 3 bead assignments, WFD distance and orientation, and WFD
close-encounter branches. Their inputs and trajectories are not yet in a public archive; `docs/RUNS.tsv` gives the
SHA-256 of each main trajectory and `md.tpr` and leaves the archive columns empty. Full 20-ps coarse-grained
trajectories (about 6 TB) are not included. Force-field files are not redistributed; each `md.tpr` contains all
parameters used.

## Reproduction

```
python3.13 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py --out ../paper2_reproduce_run
```

`reproduce.py` copies the data folders, runs the 38 jobs listed in it and in `MANUSCRIPT_MAP.md`, and compares
every file. On macOS with Python 3.13.7, all 1,552 files compare equal (4 differ only in the creation date
of a PDF or in SVG element identifiers). `--with-pymol` also re-renders the molecular panels of Figures 6 and S13
(PyMOL 3.1.8). The reading programs read trajectories and intermediate arrays that are not in this repository and
were not re-run.

## Notes

Records of the study were kept largely in Chinese; text, file names and comments were translated into English and
code, numbers and data are unchanged. Machine paths are replaced by placeholders (`<project>` is the root of this
repository). The manuscript and SI texts are not included; `tables/si_table_S4a_wfd_rows.md` and
`revision/si_tables_S66_S88.md` hold the printed rows that the plotting and checking scripts compare with. Where a
released file differs from its original, SHA-256 digests written inside released files refer to the released file;
`IDENTITY_MAP.tsv` lists both digests (538 files). Numbers quoted inside older records follow the manuscript
version current when they were written.

## Licenses

Code: MIT License. Data, records and documentation: CC BY 4.0. Copyright (c) 2026 Zhi Zhang and Chunrui Zhu. See
`LICENSES_README.md`.

## Citation

Zhang, Z.; Zhu, C. Data and code for: Aromatic Partner Sharing and the Distribution of Peptides among Clusters,
version 1.2. https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.2
