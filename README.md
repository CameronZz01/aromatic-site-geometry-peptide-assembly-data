# Data and code for: Two Rings, One Neighbour: Aromatic Site Geometry in Multivalent Peptide Assembly
Zhang, Zhi; Zhu, Chunrui

Version 1.0 (release [`v1.0`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.0) of this repository, 2026-12-16). This release follows the manuscript version of 2026-12-12.

This repository holds the code and the derived records behind the figures and tables of the article named above:
the figure images and the scripts that draw them, the tables and the scripts that compute them, the result files of
the trajectory readouts that these scripts read, the reading programs that produced those result files, the dated
records that fixed the prespecified comparisons, and a run table that locates the simulation inputs and trajectories
of all 1,128 molecular dynamics runs of Supporting Information (SI) Section S1 in three Zenodo records.

## Contents

| Path | Content |
|---|---|
| `MANUSCRIPT_MAP.md` | Each printed figure and table with the file and script that make it, and the files each script reads |
| `reproduce.py`, `requirements.txt` | Re-create the script outputs in a separate folder and compare them with the files of this repository (see Reproduction) |
| `data_use_and_planning/paper2_manuscript_v0.22.16/` | `figures/`: the figure images of the manuscript; `figure_source/`: plotting and panel scripts, scene files and figure quality records; `tables/`: numerical tables, the scripts that compute them and their outputs; `prespecification_records/`: the dated records that fixed the prespecified comparisons, with an index (`INDEX.md`) |
| `data_use_and_planning/paper2_core_figures/source/` | Modules imported by the plotting scripts |
| `data_use_and_planning/paper2_figure6a_target_response_audit_20261208/` | Audit tables used by `v02210_target_response.py --cross-check` |
| `data_use_and_planning/paper2_manuscript_v0.10/`, `.../paper2_manuscript_v0.18/` | Files of two earlier manuscript versions: the SI text and two tables of version 0.10, which the SI links to (`chain_context_unified.py` also reads that SI text), and the plate script and renders of SI Figure S2 (version 0.18) |
| `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` | One folder per analysis package: the result files the scripts read, the reading and aggregation programs that produced them, their locks, registrations and acceptance records, and the sources of SI Figures S1 and S5 |
| `peptide_martini/experiment_results/extension2/document_reading/` (top level) | Two notes of the low-concentration readout that the SI links to, and four table modules imported by one aggregation program |
| `docs/RUNS.tsv` | One row per run (1,128 rows): group, run identifier, design length, Zenodo record and archive of its inputs and trajectory, SHA-256 of its main trajectory file and of its `md.tpr` |
| `docs/ARCHIVES.tsv`, `docs/zenodo_manifests/` | The 167 archives of the three Zenodo records with size and MD5, and the member list of each archive with sizes and SHA-256 |
| `docs/FORCE_FIELDS.md`, `docs/FORCE_FIELD_FILES.tsv` | Sources of the force fields, and size and SHA-256 of every force-field file used in production (not redistributed) |
| `docs/READER_INDEX.tsv` | Which program produced, aggregated or checked each result file read by the figure and table scripts |
| `docs/READER_THIRD_PARTY_FILES.tsv` | Third-party files that some reading programs check at load time (force-field libraries, martinize2/vermouth): size and SHA-256 (not redistributed) |
| `IDENTITY_MAP.tsv` | For every file whose bytes differ from the original record: SHA-256 of the released file and of the original (see Language, placeholders and digests) |
| `SHA256SUMS.txt` | SHA-256 of every file of this repository |
| `LICENSES_README.md`, `LICENSE-CODE-MIT.txt`, `LICENSE-DATA-CC-BY-4.0.md`, `CITATION.cff` | Licenses and citation |

## Where the items of the Data and Code Availability statement are

Paths in the statement are relative to the manuscript folder, `data_use_and_planning/paper2_manuscript_v0.22.16/`.

| Item | Location |
|---|---|
| Figure 1 pair fixture and contact replay | `tables/figure1e_pair_fixture.pdb`, `tables/replay_figure1e_contact.py` |
| Figure 3 per-start arm counts, Figure 5 per-start bin counts, plotting scripts | `tables/figure3_arm_counts.tsv`, `tables/figure4_natural_bin_counts.tsv`, `figure_source/mixture_figures.py` (with `mixture_counts.py`, which checks the count tables against the archived result files) |
| Two-denominator plot (SI Figure S7) | `figure_source/figureS7_denominators.py` |
| Script that assembles the main-text figures and SI Figures S3 and S6 | `figure_source/plates.py` |
| Worked example of the pair-layout quantities of Table 5 | `tables/metric_worked_example.py` |
| Paired spring distances, KWW packing counts, Figure 6 plotting script | `tables/figure5_spring_distances.tsv`, `tables/figure5_kww_common_coordinates.tsv`, `figure_source/figure5_physical.py` |
| Pure-box recipe and run data; chain-context table | `tables/aa_pure_box_recipe_runs.tsv`; `tables/chain_context_contrasts_unified.tsv` |
| Script for Table 1, SI Table S8 intervals and SI Section S20 | `tables/v0223_new_numbers.py` |
| Prespecification records and their digests | `prespecification_records/INDEX.md` |
| Full simulation inputs | Zenodo record Part 1 (below); `docs/RUNS.tsv` gives the archive of each run |
| Trajectory extraction | Extraction records (`E_meta.json`) in the trajectory archives of Parts 2 and 3; the reading programs are in `paper2_derived/` (index: `docs/READER_INDEX.tsv`) |

## Simulation data on Zenodo

| Record | DOI | Content | Archives | Size |
|---|---|---|---|---|
| Part 1: simulation inputs | [10.5281/zenodo.25194100](https://doi.org/10.5281/zenodo.25194100) | For every run: compiled production input (`md.tpr`), parameter files, topology and peptide topologies, index files and starting structures (as built and after equilibration, as kept for each group); compiled inputs of the 300–600 ns continuations; README files | 38 `.tar.gz` | 2.99 GB |
| Part 2: atomistic trajectories | [10.5281/zenodo.25194110](https://doi.org/10.5281/zenodo.25194110) | Production trajectories as written during the simulations (peptide atoms, every 10 ps), full-system frames (every 10 ns or at the end of the trajectory, depending on the group), the peptide topology that gives the atom order, and an extraction record (`E_meta.json`) for the 48 runs whose files were extracted from the written output | 51 `.tar` | 81.70 GB |
| Part 3: coarse-grained trajectories | [10.5281/zenodo.25194114](https://doi.org/10.5281/zenodo.25194114) | For every run: peptide beads on the 1-ns analysis grid that the reading programs use (`E1_peptide_1ns_grid.xtc`), the full system every 10 ns (`E2_system_10ns.xtc`) and an extraction record | 78 `.tar` | 36.05 GB |

The DOIs were reserved when the records were created; they resolve once the records are public. The records are
licensed under CC BY 4.0. Each archive contains a manifest with the size and SHA-256 of each member; the same
manifests are in `docs/zenodo_manifests/`, and `docs/ARCHIVES.tsv` gives the MD5 that Zenodo reports for each archive.

`docs/RUNS.tsv` lists the 1,128 runs in 15 groups. `path_in_archive` is the run folder inside the archives
(the same path in the inputs and in the trajectory archives); `trajectory_archives` and `inputs_archive` name the
archives that hold it. The full 20-ps coarse-grained trajectories (about 6 TB) and the per-frame arrays computed from
the trajectories during the study are not included; the result files that the figures and tables use are in this
repository.

Third-party force-field files are not redistributed; `docs/FORCE_FIELDS.md` gives their sources and how to place them
next to the released topologies, and `docs/FORCE_FIELD_FILES.tsv` their checksums. Each `md.tpr` contains all
parameters that GROMACS used.

## Reproduction

With Python 3.13 and the packages in `requirements.txt`:

```
python3.13 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py --out ../paper2_reproduce_run
```

`reproduce.py` copies the two data folders to the `--out` folder, runs there the 21 figure and table scripts
listed in `MANUSCRIPT_MAP.md` and compares every file of the copy with this repository. PDF and SVG files are compared
without their creation date. The molecular panels of Figures 1 and 4 are re-rendered only with `--with-pymol` (PyMOL
3.1.8, `/Applications/PyMOL.app` on macOS); without it the figures are composed from the panel images in the
repository. On macOS with Python 3.13.7 and the package versions of `requirements.txt`, all scripts finish and all
1,142 files of the two data folders compare equal (3 of them differ only in the creation date of a PDF or SVG); the scripts also
write 10 single-figure layouts and alignment records that are not part of the repository (listed in
`REPORT.txt` of the output folder). No script reads a trajectory.

The reading programs in `paper2_derived/` are included as the record of how the result files were produced. They
read trajectories and intermediate arrays that are not in this repository, several of them ran on the compute nodes
through drivers that copy them there, and many check the SHA-256 of their own code and inputs before running. They
were not re-run for this release. `docs/READER_INDEX.tsv` links each result file to its programs (role
`trajectory_reader`, `aggregation`, `acceptance_check`, `rendering_cache` or `input_static`). One result file,
`MORPHOLOGY_RENDER_20261112/MANIFEST.json`, has no program on record; six records (acceptance notes and one science
lock) were written by hand and are listed with the programs they check.

## Language, placeholders and digests

The working records of the study were kept largely in Chinese. For this release, folder and file names, notes,
records, comments, docstrings and strings in code were translated into English; code itself, numbers, identifiers
and data are unchanged. Translated folder names keep the folder depth, so relative paths in the scripts still
resolve. The original-language files are not distributed.

Machine-specific paths and host names were replaced by placeholders: `<project>` (the project folder on the
authors' workstation, which corresponds to the root of this repository), `<home>` (the home folder of that
workstation), `<ssh-key>` (an SSH key file name), `<node>`, `<node-conda>`, `<node-gromacs>`, `<node-root>` (the
working folder, Python environment, GROMACS installation and home folder on the rented GPU compute nodes),
`<node-host>` (a compute-node host name), and `<cluster-home>`, `<cluster-old>` (folders on the supercomputer
storage). Node labels such as `bj1` or `Gromacs-bj1` that appear in folder names and programs are the labels used in
the study.

SHA-256 digests written inside released files (pins checked by programs at load time, and digests in locks,
registrations, manifests and records) were re-issued: where the file they identify is part of this repository and
its bytes differ from the original, the digest is that of the released file. `IDENTITY_MAP.tsv` gives both digests of
every such file (469 files). Digests of files that are not distributed (trajectories, files on the compute
nodes, original-language records) are the original digests. Abbreviated digests (8–16 hexadecimal characters)
quoted in running text were not re-issued and identify the original files. One folder named by a file digest was
renamed accordingly (`PHYSICAL_VALUE_20261205/runs/kww/<digest>/`; `IDENTITY_MAP.tsv`, column `original_path`).

The records name three working roles of the study: the execution line (prepared inputs, ran the simulations and
wrote the reading programs and drivers), the expert line (reviewed designs, reading programs and readouts and froze
them before reading) and ROOT (fixed criteria and signed off readouts; files named `ROOT_*`). Section, table and
figure numbers quoted inside records and scripts are those of the manuscript version current when each was written;
`MANUSCRIPT_MAP.md` gives the numbers of the version of 2026-12-12.

## Licenses

Code written for this study is released under the MIT License and data, records and documentation under CC BY 4.0
(Copyright (c) 2026 Zhi Zhang and Chunrui Zhu). No third-party files are included; see `LICENSES_README.md`.

## Citation

Please cite the article and this release: Zhang, Z.; Zhu, C. Data and code for: Two Rings, One Neighbour: Aromatic
Site Geometry in Multivalent Peptide Assembly, version 1.0.
https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.0
