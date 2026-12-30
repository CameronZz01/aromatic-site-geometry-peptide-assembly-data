# Data and code for: How Neighboring Peptides Shape Aromatic Contacts and Site Accessibility in Self-Assembly
Zhang, Zhi; Zhu, Chunrui

Version 1.4 (release [`v1.4`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.4), 2026-12-30).
The figures and their scripts are those printed in the article and its Supporting Information (SI). This version adds the
42 KWW simulations of SI Sections S58 and S59, the analyses of Sections S55–S60 and Table S90b, and Figures 1–10, S28 and
S29. The main figures of version 1.3.1 are no longer included; they remain under the tag
[`v1.3.1`](https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/tree/v1.3.1).

Figure images and the scripts that draw them, tables and the scripts that compute or check them, the result files
these scripts read, the programs that wrote those files, the records that fixed the prespecified comparisons, and a
table locating the inputs and trajectories of all 1,326 simulations of SI Section S1.

## Contents

Folders without a prefix are in `data_use_and_planning/`.

| Path | Content |
|---|---|
| `MANUSCRIPT_MAP.md`, `docs/SCRIPT_INPUTS.tsv` | File and script of each printed figure and table; files that each script reads |
| `reproduce.py`, `requirements.txt` | Re-run the scripts and compare their outputs with this repository |
| `paper2_article_20261230/` | `figures/`, `figure_source/`: Figures 1–10, S28 and S29, their scripts and data; `kww/`, `kww_beads/`, `common_start/`: KWW simulations and the static check (S58, S59); `n200/`: Figure 5 and Section S60; `section_S55/`, `section_S56/`, `section_S57/`, `table_S90b/`, `common_probe/`: further analyses; `trajectory_recount/`: counts from the public trajectories; `prespecification_records/`: plans fixed before these readouts |
| `paper2_manuscript_v0.29.1/` | `figures/`: Figures S1–S27; `source/`: their scripts and data; `numerical_supplement/`: the numerical supplement of the article; `assets/data/`: tables |
| `paper2_ring_atom_and_context_analyses_20261224/` | Ring-atom contacts, chain context, pentapeptide springs and concentrations (SI Tables S115–S121) |
| `paper2_cluster_contact_reanalysis_20261222/`, `paper2_partner_recount_20261222/` | Partner counts, cluster contacts and directions across comparisons |
| `paper2_mixed_beads_surface_and_probe_20261223/`, `paper2_encounter_interface_20261224/` | WFD with mixed bead assignments; solvent-accessible surface, probe, branch and close-encounter analyses |
| `paper2_manuscript_v0.25.6/` | Plates of Figures S1, S2, S4–S8, S10–S13 and S18–S26, most SI tables, and `prespecification_records/` |
| `paper2_P0_network_organization_and_P1_plan_20261217/`, `paper2_P1_science_readout_20261218/`, `paper2_P0_connection_mechanism_20261218/`, `paper2_P2_WFD_20261218/`, `paper2_P0P1_WFD_20261219/`, `paper2_v0.25.2_network_reference_20261221/` | Network, time-window, distance–orientation and branch analyses |
| `paper2_core_figures/source/`, `paper2_figure6a_target_response_audit_20261208/`, `paper2_manuscript_v0.10/`, `paper2_manuscript_v0.18/` | Modules, tables and files used by the scripts of version 0.25.6 |
| `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` | Result files of the trajectory analyses, the programs that wrote them, and their records |
| `docs/RUNS.tsv` | One row per simulation (1,326 rows, 23 groups): archives of its inputs and trajectory, SHA-256 of its trajectory and `md.tpr` |
| `docs/ARCHIVES.tsv`, `docs/zenodo_manifests/` | The 191 Zenodo archives and their member lists |
| `docs/READER_INDEX.tsv` | The program that wrote, aggregated or checked each result file |
| `docs/FORCE_FIELDS.md`, `docs/FORCE_FIELD_FILES.tsv`, `docs/READER_THIRD_PARTY_FILES.tsv` | Sources and checksums of force-field files |
| `third_party/nature_figure_scripts/` | Four layout-check scripts used by the figure scripts (Apache License 2.0) |
| `IDENTITY_MAP.tsv`, `SHA256SUMS.txt` | Original and released SHA-256 of every changed file; SHA-256 of every file |

## Simulation data on Zenodo

| Record | DOI | Content | Archives | Size |
|---|---|---|---|---|
| Inputs | [10.5281/zenodo.25784128](https://doi.org/10.5281/zenodo.25784128) | Run inputs (`md.tpr`, parameter files, topologies, index files, starting structures); configurations of the static check in Section S59; result tables of the network analyses and per-frame contact graphs of 18 runs | 48 | 4.06 GB |
| Atomistic trajectories | [10.5281/zenodo.25194110](https://doi.org/10.5281/zenodo.25194110) | Peptide atoms every 10 ps; full-system frames | 51 | 81.70 GB |
| Coarse-grained trajectories | [10.5281/zenodo.25784138](https://doi.org/10.5281/zenodo.25784138) | Peptide beads every 1 ns and the full system every 10 ns; for the 96 close-encounter branches, peptide beads every 20 ps | 92 | 42.92 GB |

The records are public under CC BY 4.0. `path_in_archive` in `docs/RUNS.tsv` is the run folder inside the archives.
Earlier versions of the first and third records ([10.5281/zenodo.25586417](https://doi.org/10.5281/zenodo.25586417),
[10.5281/zenodo.25586423](https://doi.org/10.5281/zenodo.25586423)) lack the 42 runs of the archives named part14, and those
before them ([10.5281/zenodo.25194100](https://doi.org/10.5281/zenodo.25194100),
[10.5281/zenodo.25194114](https://doi.org/10.5281/zenodo.25194114)) also the 138 runs of part13. Full 20-ps coarse-grained
trajectories (about 6 TB) and force-field files are not included; each `md.tpr` or `production.tpr` contains all parameters used.

## Reproduction

```
python3.13 -m venv .venv && .venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py --out ../paper2_reproduce_run
```

`reproduce.py` runs 73 jobs in a copy of the data folders and compares every file. On macOS with Python 3.13.7
all 2,212 files compare equal (33 are PDF, SVG or TSV files that differ in run-time fields or in the last digits
only). `--with-pymol` also re-renders the molecular panels of Figures 1a, 6b, S13 and S23 (PyMOL 3.1.8). The figure scripts
need the Arial font. Programs that read trajectories are not run.

### Recounting from the public trajectories

These programs need MDAnalysis 2.10.0 and, except for Table 1, a C++17 compiler. Unpack the coarse-grained archives into one
folder (`FOLDER`) and run the command in the folder given here (below `data_use_and_planning/`).

| Result | Archives | Folder | Command |
|---|---|---|---|
| Table 1 | listed in `paper2_manuscript_v0.29.1/checks/deposited_manifest.tsv` | `paper2_manuscript_v0.29.1/numerical_supplement/source/rev291/sites/` | `python recount.py --deposited --root FOLDER --manifest ../../../../checks/deposited_manifest.tsv` |
| KWW in Figures 2 and 3; Sections S58, S59 | `cg_reduced__cg_distance_and_orientation_KWW__part14_*`, `cg_reduced__cg_bead_assignment_KWW__part14_01`, `cg_reduced__cg_collective_term_operation__part02_01` and `part04_01` | `paper2_article_20261230/trajectory_recount/` | `python recount.py FOLDER --full` |
| WFD access in Figure 3c; Sections S38, S55, S57 | `cg_reduced__cg_distance_and_orientation__part13_*` | `paper2_mixed_beads_surface_and_probe_20261223/reproduce/probe/` | `python extract.py FOLDER snapshots`, then `python replay.py` |
| Figures 4d, S28 | `cg_reduced__cg_collective_term_operation__part01_*` to `part04_01` | `paper2_article_20261230/common_probe/` | `python probe.py FOLDER` |

All of these agree with the tables. In the KWW runs, 15 of 6,480 path counts differ by one or two paths, because the public
files round some box lengths in the last digit; the 14,400 snapshots of contacts and clusters agree exactly. In Table 1 one of
30 runs differs by one contact among 1.2 million. After `extract.py`, the programs `replay_joint.py` in
`paper2_article_20261230/section_S55/`, and `measure.py OUT` and `verify.py` in `paper2_article_20261230/section_S57/`, repeat
Sections S55 and S57 from the same snapshots.

## Notes

- Text, file names and comments were translated into English; comments and docstrings were shortened. Code, numbers and
  data are unchanged except for the edits marked `code_edit` in `IDENTITY_MAP.tsv` (file paths and names, names of label tables,
  one font-size limit, one unused table, two superseded panels and the reading of public trajectories). Some programs in
  `paper2_article_20261230/` were put together from the functions of several originals; the row in `IDENTITY_MAP.tsv` names the
  main one. Every table and figure they write was compared with the printed version.
- Machine paths are replaced by placeholders; `<project>` is the root of this repository.
- SHA-256 digests written inside released files refer to the released files; `IDENTITY_MAP.tsv` lists the original
  digests of the 1,115 changed files.
- The manuscript and SI texts are not included. The printed rows that scripts compare with are in
  `tables/si_table_S4a_wfd_rows.md` and `revision/si_tables_S66_S88.md` of `paper2_manuscript_v0.25.6/`.
- Folder names, and figure and table numbers inside older records, follow the manuscript version of their time.

## Licenses

Code: MIT License. Data, records and documentation: CC BY 4.0. Copyright (c) 2026 Zhi Zhang and Chunrui Zhu.
Third-party layout-check scripts: Apache License 2.0. See `LICENSES_README.md`.

## Citation

Zhang, Z.; Zhu, C. Data and code for: How Neighboring Peptides Shape Aromatic Contacts and Site Accessibility in
Self-Assembly, version 1.4. https://github.com/CameronZz01/aromatic-site-geometry-peptide-assembly-data/releases/tag/v1.4
