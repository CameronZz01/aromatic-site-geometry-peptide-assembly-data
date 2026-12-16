# Manuscript map

Where the figures and tables of the manuscript (version of 2026-12-12) come from in this repository. `MS` stands for
`data_use_and_planning/paper2_manuscript_v0.22.16/`, `DER` for `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/`. All scripts below are re-run by `reproduce.py` (see `README.md`).

## Figures

The image files keep the names they had while the manuscript was being written; three main-text files carry the number
of an earlier figure order.

| Printed | Image file | Made by |
|---|---|---|
| Figure 1 | `MS/figures/figure1.png` (`.pdf`, `.svg`) | `MS/figure_source/plates.py`; molecular panels from `MS/figure_source/plate_panels.py` (PyMOL) |
| Figure 2 | `MS/figures/figure2.png` | `MS/figure_source/plates.py` |
| Figure 3 | `MS/figures/figure3.png` | `MS/figure_source/plates.py` (loaders of `MS/figure_source/mixture_figures.py` and `mixture_counts.py`) |
| Figure 4 | `MS/figures/figure6.png` | `MS/figure_source/plates.py`; snapshots from `MS/figure_source/snapshot_panels.py` and `render_fig6d.py` (PyMOL) |
| Figure 5 | `MS/figures/figure4.png` | `MS/figure_source/plates.py` (loaders of `mixture_figures.py`) |
| Figure 6 | `MS/figures/figure5.png` | `MS/figure_source/plates.py` (loaders of `MS/figure_source/figure5_physical.py`) |
| Figure S1 | `MS/figures/figure_S1_boxes_six_runs_160ns.png` | `DER/CI_RENDER_20261125/make_sheets.py` (writes `DER/CI_RENDER_20261125/sheets/boxes_six_runs_160ns.png`, byte-identical); single renders from `render_ci.py` and `make_scenes.py` in the same folder (PyMOL) |
| Figure S2 | `MS/figures/figure_S18_kw_pair_layouts.png` (`.pdf`) | `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py` (writes `data_use_and_planning/paper2_manuscript_v0.18/figures/figure_S18_kw_pair_layouts.png`, byte-identical); renders from `render.py` and `select_frame.py` in the same folder (PyMOL) |
| Figure S3 | `MS/figures/figureS3_rmse.png` | `MS/figure_source/plates.py` |
| Figure S4 | `MS/figures/figureS4_chain_scope.png` | `MS/figure_source/figureS4_chain_scope.py` |
| Figure S5 | `MS/figures/figureS5_pure_spacing.png` | `DER/SITE_SPACING_AND_BACKBONE_20261206/figure.py` (writes `figure_O_vs_spacing_WFD_WDF.png` in that folder, byte-identical) |
| Figure S6 | `MS/figures/figureS6_rules.png` | `MS/figure_source/plates.py` |
| Figure S7 | `MS/figures/figureS7_denominators.png` | `MS/figure_source/figureS7_denominators.py` |

Run by themselves, `mixture_figures.py` and `figure5_physical.py` also write single-figure layouts
(`figure3_allocation.*`, `figure4_geometry.*`, `figure5_physical.*`) that were not used in the manuscript and are not
part of this repository. The render steps of Figures S1 and S2 (`make_scenes.py`, `render_ci.py`, `select_frame.py`,
`render.py`) read trajectory coordinates that are not in this repository and are included as a record; their outputs
(scene files and images) are included and are what the sheet and plate scripts read.

## Tables and numbers

Numbers quoted inside the scripts and their outputs (for example "Table 5" in `v0225_term_operation_tables.md`) are
those of the manuscript version for which the script was written. The column "Printed" gives the tables of the
version of 2026-12-12 whose rows the outputs match.

| Script (in `MS/tables/` unless stated) | Writes | Printed |
|---|---|---|
| `replay_figure1e_contact.py` (input `figure1e_pair_fixture.pdb`) | prints the mapped distances and the mask | Figure 1e; worked example of SI Section S2 |
| `metric_worked_example.py` (inputs `figure3_arm_counts.tsv`, `figure3_effect_summary.tsv`) | `metric_worked_example.md` with `--write`; prints and checks otherwise | Table 5; SI Section S29 and Table S41 |
| `v0223_new_numbers.py` | `v0223_new_numbers.tsv` | per-possible-pair entries of Table 1; intervals quoted for SI Table S8; three columns of SI Section S20 |
| `replay_mean_map.py` (input `mean_map_replay_input.tsv`) | prints observed, reconstructed and residual responses | reconstruction entries of SI Tables S18–S21 |
| `v0225_term_operation_numbers.py` | `v0225_term_operation_tables.md`, `v0225_term_operation_numbers.tsv` | Table 2 (the block marked `TABLE5`, laid out differently); SI Tables S46–S49 |
| `v0229_n200_site_use.py` | `v0229_n200_site_use_tables.md`, `v0229_n200_site_use.tsv` | SI Table S4a |
| `v02210_target_response.py` (`--cross-check` compares with `data_use_and_planning/paper2_figure6a_target_response_audit_20261208/`) | `v02210_target_response_tables.md`, `v02210_target_response.tsv` | SI Tables S50–S53 |
| `chain_context_unified.py` | `chain_context_contrasts_unified.tsv`, `chain_context_contrasts_unified_M3.md`, `..._M2.md`, `CHAIN_CONTEXT_UNIFIED_VERIFY.json` | SI Tables S23 and S24 (Table S22 and S25 rows are in `chain_context_inventory_source.md` and `chain_context_retention_source.md`; `si_section_s23.md` is the assembled section) |
| `free_monomer_references.py` | `free_monomer_pentapeptides.md`, `free_monomer_wfd_wdf.md`, `FREE_MONOMER_REFERENCES.json` | SI Tables S26 and S27 |
| `MS/figure_source/mixture_counts.py --archive DER` | verifies `figure3_arm_counts.tsv`, `figure4_natural_bin_counts.tsv` and the summaries against two archived result files | Figures 3 and 5 |
| `MS/figure_source/figure5_physical.py --rebind DER` | `figure5_spring_distances.tsv`, `figure5_kww_common_coordinates.tsv` | Figure 6 |

`aa_pure_box_recipe_runs.tsv` holds the 96 run averages of the pure atomistic boxes cited in SI Section S27; no script
reads it. `spring0_pair_effects.json` is read by `figureS4_chain_scope.py` and `figure5_physical.py`.
`si_table_S4a_wfd_rows.md` holds the eight WFD rows of SI Table S4a as printed, which `plates.py` reads.

## Files read by each script

Recorded by running each script in a copy of this repository under a Python audit hook that logs every file opened
(`reproduce.py` does not log). Code files and the Python installation are omitted.


### `MS/figure_source/plates.py`

- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_C__FAR__A__p1/production.mdp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_C__NEAR__A__p1/peptide_WDF.itp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_C__NEAR__A__p1/peptide_WFD.itp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_C__NEAR__A__p1/production.mdp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_C__NEAR__A__p1/topol.top`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_F__FAR__A__p1/production.mdp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_F__NEAR__A__p1/peptide_WDF.itp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_F__NEAR__A__p1/peptide_WFD.itp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_F__NEAR__A__p1/production.mdp`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_F__NEAR__A__p1/topol.top`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/RESULTS.json`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/VALUES.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/ROOT_ACCEPTANCE_1A_1B_20261119.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/analysis_1b/RESULTS_1B_20261112/RESULTS.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/analysis_1b/ROOT_REVIEW/VERIFICATION.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo1_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo1_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo2_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo2_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo3_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo3_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_OFF.npz`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_C__N32__HIGH__A__p3/peptide_KWW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_C__N32__HIGH__A__p3/peptide_WKW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_F__N32__HIGH__A__p3/peptide_KWW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_F__N32__HIGH__A__p3/peptide_WKW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY/READ_C_AA/readout_AA/RESULTS.json`
- `DER/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json`
- `DER/ROLE_NORMALIZED_PAIR_20261110/ROOT_ACCEPTANCE.json`
- `DER/STATE_TRANSFER_20261124/RUN_D1_20261124/PREDICTOR_TABLE.json`
- `MS/figure_source/panels/cg_KWW_A.png`
- `MS/figure_source/panels/cg_KWW_H.png`
- `MS/figure_source/panels/cg_KWW_OFF.png`
- `MS/figure_source/panels/cg_WFD_A.png`
- `MS/figure_source/panels/cg_WFD_H.png`
- `MS/figure_source/panels/cg_WFD_OFF.png`
- `MS/figure_source/panels/conformer_near.png`
- `MS/figure_source/panels/conformer_separated.png`
- `MS/figure_source/panels/figure1_panels.json`
- `MS/figure_source/panels/figure6_snapshots.json`
- `MS/figure_source/panels/pair_joint_three_edges.png`
- `MS/figure_source/panels/pair_wdf_two_to_one.png`
- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/figure4_natural_bin_counts.tsv`
- `MS/tables/figure5_kww_common_coordinates.tsv`
- `MS/tables/figure5_spring_distances.tsv`
- `MS/tables/si_table_S4a_wfd_rows.md`


### `MS/figure_source/plate_panels.py`

- `DER/CI_RENDER_20261125/png/AAF_separated_pair_WDF_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAF_separated_pair_both_two_site.png`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_pair_WDF_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_pair_both_two_site.json`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/production/package/aa/inputs/ciaa__X24Y08__AA_F__NEAR__A__p1/peptide_WFD.itp`
- `DER/GEOMETRIC_OPPORTUNITY_20261124/adequacy/COORDINATE_SOURCES.json`
- `DER/GEOMETRIC_OPPORTUNITY_20261124/adequacy/coordinates/ciaa__X24Y08__AA_F__FAR__A__p1/COORDINATES.npz`
- `DER/GEOMETRIC_OPPORTUNITY_20261124/adequacy/coordinates/ciaa__X24Y08__AA_F__FAR__A__p1/COORDINATE_MANIFEST.json`
- `DER/GEOMETRIC_OPPORTUNITY_20261124/adequacy/coordinates/ciaa__X24Y08__AA_F__NEAR__A__p1/COORDINATES.npz`
- `DER/GEOMETRIC_OPPORTUNITY_20261124/adequacy/coordinates/ciaa__X24Y08__AA_F__NEAR__A__p1/COORDINATE_MANIFEST.json`


### `MS/figure_source/snapshot_panels.py`

- `DER/MORPHOLOGY_RENDER_20261112/MANIFEST.json`
- `DER/MORPHOLOGY_RENDER_20261112/VALIDATION.json`
- `DER/MORPHOLOGY_RENDER_20261112/frames_nodes/bj1/WFD_r2_A.npz`
- `DER/MORPHOLOGY_RENDER_20261112/frames_nodes/bj1/WFD_r2_H.npz`
- `DER/MORPHOLOGY_RENDER_20261112/frames_nodes/bj1/WFD_r2_OFF.npz`
- `DER/MORPHOLOGY_RENDER_20261112/frames_nodes/m3/KWW_slo2_A.npz`
- `DER/MORPHOLOGY_RENDER_20261112/frames_nodes/m3/KWW_slo2_OFF.npz`
- `DER/MORPHOLOGY_RENDER_20261112/frames_nodes/xb3n/KWW_slo2_H.npz`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/KWW_slo2_A_t0150500.json`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/KWW_slo2_A_t0150500.pdb`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/KWW_slo2_H_t0150500.json`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/KWW_slo2_H_t0150500.pdb`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/KWW_slo2_OFF_t0150500.json`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/KWW_slo2_OFF_t0150500.pdb`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/WFD_r2_A_t0150500.json`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/WFD_r2_A_t0150500.pdb`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/WFD_r2_H_t0150500.json`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/WFD_r2_H_t0150500.pdb`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/WFD_r2_OFF_t0150500.json`
- `DER/MORPHOLOGY_RENDER_20261112/scenes/WFD_r2_OFF_t0150500.pdb`
- `DER/MORPHOLOGY_RENDER_20261112/topology/PEP_KWW.itp`
- `DER/MORPHOLOGY_RENDER_20261112/topology/PEP_WFD.itp`
- `DER/ORGANIZATION_INTEGRATION_20261111/ROOT_ACCEPTANCE_1A_1B_20261119.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/analysis_1b/RESULTS_1B_20261112/RESULTS.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/analysis_1b/ROOT_REVIEW/VERIFICATION.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo1_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo2_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_m3/KWW_slo3_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo1_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo1_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo2_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo2_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo3_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G4/out_xb3n/KWW_slo3_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r1_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r2_OFF.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_A.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_A.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_H.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_H.npz`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_OFF.json`
- `DER/ORGANIZATION_INTEGRATION_20261111/arrays_G6/out_cache_all/WFD_r3_OFF.npz`
- `MS/figure_source/panels/cg_KWW_A.png`
- `MS/figure_source/panels/cg_KWW_H.png`
- `MS/figure_source/panels/cg_KWW_OFF.png`
- `MS/figure_source/panels/cg_WFD_A.png`
- `MS/figure_source/panels/cg_WFD_H.png`
- `MS/figure_source/panels/cg_WFD_OFF.png`
- `MS/figure_source/panels/scenes_fig6d/KWW_slo2_A_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/KWW_slo2_H_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/KWW_slo2_OFF_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/WFD_r2_A_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/WFD_r2_H_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/WFD_r2_OFF_t0150500_display.pdb`


### `MS/figure_source/figureS4_chain_scope.py`

- `MS/tables/chain_context_contrasts_unified.tsv`
- `MS/tables/spring0_pair_effects.json`


### `MS/figure_source/figureS7_denominators.py`

- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/v0223_new_numbers.tsv`


### `MS/figure_source/mixture_figures.py`

- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/figure4_natural_bin_counts.tsv`


### `MS/figure_source/mixture_counts.py --archive DER`

- `DER/CONF_INTERVENTION_WFDWDF_20261119/JOINT_LAYOUT_AUDIT_20261125/RECOUNT.json`
- `DER/KW_PRODUCTION_20261130/readout_preparation/READ_20261202_FROZEN_BATCH/FROZEN_BATCH_READOUT.json`
- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/figure3_effect_summary.tsv`
- `MS/tables/figure4_bin_summary.tsv`
- `MS/tables/figure4_natural_bin_counts.tsv`


### `MS/figure_source/figure5_physical.py --rebind DER`

- `DER/PHYSICAL_VALUE_20261205/approvals/kww/SCIENCE_LOCK.json`
- `DER/PHYSICAL_VALUE_20261205/chain_extension/e7_physical_read/E7_MOMENTS.json`
- `DER/PHYSICAL_VALUE_20261205/runs/kww/13b3e9f3cc1627010efe0d25e5fe6e1040f6c1d31a802e32858d80165b4833da/score/COMPLETE.json`
- `DER/PHYSICAL_VALUE_20261205/runs/kww/13b3e9f3cc1627010efe0d25e5fe6e1040f6c1d31a802e32858d80165b4833da/score/result.json`
- `MS/tables/figure5_kww_common_coordinates.tsv`
- `MS/tables/figure5_spring_distances.tsv`
- `MS/tables/spring0_pair_effects.json`


### `MS/tables/replay_figure1e_contact.py`

- `MS/tables/figure1e_pair_fixture.pdb`


### `MS/tables/replay_mean_map.py`

- `MS/tables/mean_map_replay_input.tsv`


### `MS/tables/metric_worked_example.py`

- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/figure3_effect_summary.tsv`


### `MS/tables/v0223_new_numbers.py`

- `DER/GEOMETRIC_REFERENCE_KW_20261203/release/RESULTS.json`
- `DER/THREE_EDGE_MECHANISM_20261125/COMMON_GEOMETRY.json`
- `MS/tables/figure3_arm_counts.tsv`


### `MS/tables/v02210_target_response.py`

- `DER/BJ5_ORIGINAL_AAF4_20261029/WFD_EXECUTION_20261101/NUMERICAL_RECHECK_20261101/ATOMCOUNT_RECOVERY_20261101/SCIENCE_B12_20261103/TARGET_MEMBER_RUNS.tsv`
- `DER/ROLE_NORMALIZED_PAIR_20261110/DERIVED_SUMS.tsv`
- `DER/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json`
- `DER/THREE_NODE_NEXT_STAGE_20261025/G4_N200_FOURCELL/BJ4_EXECUTION_20261028/UNIFORM_RESET25_20261103/IDENTITY_OPPORTUNITY_20261105/SUMMARY.tsv`
- `DER/THREE_NODE_NEXT_STAGE_20261025/G4_N200_FOURCELL/BJ4_EXECUTION_20261028/UNIFORM_RESET25_20261103/READ_20261104/INTEGRATION/PAIRED_RESPONSE_SUMMARY.tsv`


### `MS/tables/v02210_target_response.py --cross-check`

- `DER/ROLE_NORMALIZED_PAIR_20261110/DERIVED_SUMS.tsv`
- `DER/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json`
- `data_use_and_planning/paper2_figure6a_target_response_audit_20261208/AUDIT_TABLES.tsv`
- `data_use_and_planning/paper2_figure6a_target_response_audit_20261208/FOLLOWUP_TABLES.tsv`


### `MS/tables/v0225_term_operation_numbers.py`

- `DER/G1_HIGH_AOFF_R_READ_20261018/GRAPH_PREPARATION_20261019/G1_LAYER_INTEGRATION_RESULTS.json`
- `DER/G4LOW_AOFF_PREP_20261004/package/itp/KWW_A.itp`
- `DER/G4LOW_AOFF_PREP_20261004/package/itp/WKW_A.itp`
- `DER/G6_AOFF_PREPARATION_20261022/COLLECTED/RESULTS.json`
- `DER/G6_AOFF_PREPARATION_20261022/itp/WDF_A.itp`
- `DER/G6_AOFF_PREPARATION_20261022/itp/WFD_A.itp`
- `DER/G6_SINGLE_TERM6_20261024/COLLECTED/FOUR_ARM_RESULTS.json`
- `DER/PARATERA_CLUSTER_20261023/E3_G6_CG_N32_LOW36/COLLECTED/E3_TABLES.json`
- `DER/SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/G4_H_HPRIME/CURRENT_ACCEPTANCE_20261017/GRAPH_SCIENCE_CAPTURE/output/FOUR_ARM_GRAPH_R_TABLES.json`
- `DER/SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/G4_H_HPRIME/CURRENT_ACCEPTANCE_20261017/SCIENCE_CAPTURE/output/FOUR_ARM_TABLES.json`
- `DER/SMALLBOX_CG32_20261017/SCIENCE_READ_20261018/POOLED_AND_BIGBOX.json`


### `MS/tables/v0229_n200_site_use.py`

- `DER/ROLE_NORMALIZED_PAIR_20261110/DERIVED_SUMS.tsv`
- `DER/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json`


### `MS/tables/chain_context_unified.py`

- `DER/M21_SCIENCE_CLOSE18_20261018/SEVEN_NODE_MERGED366/run_windows366.json`
- `MS/tables/chain_context_contrasts_source.tsv`
- `data_use_and_planning/paper2_manuscript_v0.10/SI_v0.10.md`


### `MS/tables/free_monomer_references.py`

- `DER/G4_FREE_PENTA36_20261022/ACCEPTANCE_20261024/README.md`
- `DER/PARATERA_CLUSTER_20261023/E5_F3_RECOVERY_20261101/ROOT_ACCEPTANCE_20261103/SKWWS__M2__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/E5_F3_RECOVERY_20261101/ROOT_ACCEPTANCE_20261103/SKWWS__M3__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/E5_F3_RECOVERY_20261101/ROOT_ACCEPTANCE_20261103/SWKWS__M2__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/E5_F3_RECOVERY_20261101/ROOT_ACCEPTANCE_20261103/SWKWS__M3__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5/SKWWS__M2__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5/SKWWS__M3__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5/SWKWS__M2__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5/SWKWS__M3__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5/SWWKS__M2__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/RECOVERY_GPU7_20261028/AUDIT_20261101/OLD9_INTEGRATION/E5/SWWKS__M3__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/SIX_GPU_20261025/handoffs/AA_E2/SCIENTIFIC_INTEGRATION.md`
- `DER/PARATERA_CLUSTER_20261023/SWWKS_F_S2_RECOVERY_20261109/SWWKS_SIX_START_CANDIDATE/SWWKS__M2__DIAGNOSIS.json`
- `DER/PARATERA_CLUSTER_20261023/SWWKS_F_S2_RECOVERY_20261109/SWWKS_SIX_START_CANDIDATE/SWWKS__M3__DIAGNOSIS.json`


### `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py`

- `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/SELECTION_RESULT.json`
- `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/strict.png`
- `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/three.png`


### `DER/SITE_SPACING_AND_BACKBONE_20261206/figure.py`

- `DER/SITE_SPACING_AND_BACKBONE_20261206/RESULTS.json`


### `DER/CI_RENDER_20261125/make_sheets.py DER/CI_RENDER_20261125`

- `DER/CI_RENDER_20261125/png/AAC_near_box.png`
- `DER/CI_RENDER_20261125/png/AAC_near_pair_WDF_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAC_near_pair_WFD_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAC_near_pair_both_two_site.png`
- `DER/CI_RENDER_20261125/png/AAC_separated_box.png`
- `DER/CI_RENDER_20261125/png/AAC_separated_pair_WDF_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAC_separated_pair_WFD_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAC_separated_pair_both_two_site.png`
- `DER/CI_RENDER_20261125/png/AAC_unbiased_box.png`
- `DER/CI_RENDER_20261125/png/AAF_near_box.png`
- `DER/CI_RENDER_20261125/png/AAF_near_pair_WDF_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAF_near_pair_WFD_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAF_near_pair_both_two_site.png`
- `DER/CI_RENDER_20261125/png/AAF_separated_box.png`
- `DER/CI_RENDER_20261125/png/AAF_separated_pair_WDF_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAF_separated_pair_WFD_strict_dual.png`
- `DER/CI_RENDER_20261125/png/AAF_separated_pair_both_two_site.png`
- `DER/CI_RENDER_20261125/png/AAF_unbiased_box.png`
- `DER/CI_RENDER_20261125/scenes/AAC_near_box.json`
- `DER/CI_RENDER_20261125/scenes/AAC_near_pair_WDF_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAC_near_pair_WFD_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAC_near_pair_both_two_site.json`
- `DER/CI_RENDER_20261125/scenes/AAC_separated_box.json`
- `DER/CI_RENDER_20261125/scenes/AAC_separated_pair_WDF_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAC_separated_pair_WFD_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAC_separated_pair_both_two_site.json`
- `DER/CI_RENDER_20261125/scenes/AAC_unbiased_box.json`
- `DER/CI_RENDER_20261125/scenes/AAF_near_box.json`
- `DER/CI_RENDER_20261125/scenes/AAF_near_pair_WDF_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAF_near_pair_WFD_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAF_near_pair_both_two_site.json`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_box.json`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_pair_WDF_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_pair_WFD_strict_dual.json`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_pair_both_two_site.json`
- `DER/CI_RENDER_20261125/scenes/AAF_unbiased_box.json`

