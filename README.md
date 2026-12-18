# Data and code for: Aromatic Site Geometry Shapes Partner Sharing and Collective Connectivity in Peptide Self-Assembly
Zhang, Zhi; Zhu, Chunrui

Version 1.1 (release [`v1.1`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.1), 2026-12-18), for manuscript version 0.23.3 (2026-12-18).
Version 1.0, for manuscript version 0.22.16, remains at tag [`v1.0`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.0).

Figure images and the scripts that draw them, tables and the scripts that compute them, the result files these
scripts read, the programs that wrote those result files, the records that fixed the prespecified comparisons, and a
table locating the inputs and trajectories of all 1,146 simulations of Supporting Information (SI) Section S1 in
three Zenodo records.

## Contents

| Path | Content |
|---|---|
| `MANUSCRIPT_MAP.md` | Each printed figure and table with the file and script that make it |
| `reproduce.py`, `requirements.txt` | Re-run the scripts and compare their outputs with this repository |
| `data_use_and_planning/paper2_manuscript_v0.23.3/` | `figures/`, `figure_source/`, `tables/` (with `p1/` and `edge_test/`), `revision/` (edge-deletion programs of SI Section S33), `prespecification_records/` (with `INDEX.md`) |
| `data_use_and_planning/paper2_P0_network_organization_and_P1_plan_20261217/`, `.../paper2_P1_science_readout_20261218/` | Programs that wrote `tables/network_*.tsv` and `tables/p1/` |
| `data_use_and_planning/paper2_core_figures/source/` | Modules imported by the plotting scripts |
| `data_use_and_planning/paper2_figure6a_target_response_audit_20261208/` | Tables used by `v02210_target_response.py --cross-check` |
| `data_use_and_planning/paper2_manuscript_v0.10/`, `.../paper2_manuscript_v0.18/` | Files of two earlier manuscript versions that the SI links to |
| `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` | Result files of the trajectory readouts, the programs that wrote them, and their locks, registrations and acceptance records |
| `docs/RUNS.tsv` | One row per simulation (1,146 rows, 17 groups): Zenodo archives of its inputs and trajectory, SHA-256 of its main trajectory file and `md.tpr` |
| `docs/ARCHIVES.tsv`, `docs/zenodo_manifests/` | The 171 Zenodo archives (size, MD5) and their member lists (size, SHA-256) |
| `docs/READER_INDEX.tsv` | The program that wrote, aggregated or checked each result file |
| `docs/FORCE_FIELDS.md`, `docs/FORCE_FIELD_FILES.tsv`, `docs/READER_THIRD_PARTY_FILES.tsv` | Sources and checksums of third-party files (not redistributed) |
| `IDENTITY_MAP.tsv`, `SHA256SUMS.txt` | Original and released SHA-256 of every changed file; SHA-256 of every file |

## Data and Code Availability statement

Paths are relative to `data_use_and_planning/paper2_manuscript_v0.23.3/`.

| Item | Location |
|---|---|
| Figure 1 pair fixture and contact replay | `tables/figure1e_pair_fixture.pdb`, `tables/replay_figure1e_contact.py` |
| Figure 3 and Figure 7 per-start counts, plotting scripts | `tables/figure3_arm_counts.tsv`, `tables/figure4_natural_bin_counts.tsv`, `figure_source/mixture_figures.py`, `figure_source/mixture_counts.py` |
| Two-denominator plot (SI Figure S7) | `figure_source/figureS7_denominators.py` |
| Script for Figures 1–4, 7, 8 and SI Figures S3, S6 | `figure_source/plates.py` |
| Worked example of Table 5 | `tables/metric_worked_example.py` |
| Network plots (Figure 5) | `figure_source/network.py`, `tables/network_paired.tsv`, `tables/network_matched.tsv` |
| Coefficient and time plots (Figure 6) | `figure_source/p1.py`, `tables/p1/run_windows.tsv` |
| Extended matching table and bridge counts (SI Section S33) | `tables/p1/matched.tsv`, `tables/p1/cuts.tsv` |
| Spring distances, KWW packing counts, Figure 8 plotting script | `tables/figure5_spring_distances.tsv`, `tables/figure5_kww_common_coordinates.tsv`, `figure_source/figure5_physical.py` |
| Pure-box recipe and run data; chain-context table | `tables/aa_pure_box_recipe_runs.tsv`; `tables/chain_context_contrasts_unified.tsv` |
| Table 1, SI Table S8 intervals, SI Section S20 | `tables/v0223_new_numbers.py` |
| Prespecification records | `prespecification_records/INDEX.md` |
| Simulation inputs | Zenodo Part 1; `docs/RUNS.tsv` names the archive of each run |
| Trajectory extraction | `E_meta.json` in the archives of Parts 2 and 3; reading programs indexed in `docs/READER_INDEX.tsv` |

## Simulation data on Zenodo

| Record | DOI | Content | Archives | Size |
|---|---|---|---|---|
| Part 1: inputs | [10.5281/zenodo.25194100](https://doi.org/10.5281/zenodo.25194100) | Run inputs (`md.tpr`, parameter files, topologies, index files, starting structures); result tables of the P0 and P1 analyses and per-frame contact graphs of the 18 added runs | 41 | 3.10 GB |
| Part 2: atomistic trajectories | [10.5281/zenodo.25194110](https://doi.org/10.5281/zenodo.25194110) | Peptide atoms every 10 ps; full-system frames | 51 | 81.70 GB |
| Part 3: coarse-grained trajectories | [10.5281/zenodo.25194114](https://doi.org/10.5281/zenodo.25194114) | Peptide beads on the 1-ns analysis grid; full system every 10 ns | 79 | 36.49 GB |

The DOIs resolve once the records are public (CC BY 4.0). `path_in_archive` in `docs/RUNS.tsv` is the run folder
inside the archives. Groups 16 and 17 are the 18 runs added in manuscript version 0.23 (archives named `part12`).
Full 20-ps coarse-grained trajectories (about 6 TB) are not included. Force-field files are not redistributed; each
`md.tpr` contains all parameters used.

## Reproduction

```
python3.13 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py --out ../paper2_reproduce_run
```

`reproduce.py` copies the data folders, runs the 24 scripts of `MANUSCRIPT_MAP.md` and compares every file.
On macOS with Python 3.13.7, all 1,205 files compare equal (3 differ only in the creation date of a PDF or
SVG). `--with-pymol` also re-renders the molecular panels of Figures 1 and 4 (PyMOL 3.1.8). The reading programs
read trajectories and intermediate arrays that are not in this repository and were not re-run.

## Notes

Records of the study were kept largely in Chinese; text, file names and comments were translated into English and
code, numbers and data are unchanged. Machine paths are replaced by placeholders (`<project>` is the root of this
repository). Where a released file differs from its original, SHA-256 digests written inside released files refer to
the released file; `IDENTITY_MAP.tsv` lists both digests (478 files). Numbers quoted inside older records
follow the manuscript version current when they were written.

## Licenses

Code: MIT License. Data, records and documentation: CC BY 4.0. Copyright (c) 2026 Zhi Zhang and Chunrui Zhu. See
`LICENSES_README.md`.

## Citation

Zhang, Z.; Zhu, C. Data and code for: Aromatic Site Geometry Shapes Partner Sharing and Collective Connectivity in
Peptide Self-Assembly, version 1.1.
https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.1
