# Manuscript map

Sources of the figures and tables of manuscript version 0.29.1 (2026-12-24). Abbreviations:

| Abbreviation | Folder |
|---|---|
| `M29` | `data_use_and_planning/paper2_manuscript_v0.29.1/` |
| `M26` | `data_use_and_planning/paper2_manuscript_v0.26/` |
| `MS` | `data_use_and_planning/paper2_manuscript_v0.25.6/` |
| `DER` | `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` |
| `RING` | `data_use_and_planning/paper2_ring_atom_and_context_analyses_20261224/` |
| `MIX` | `data_use_and_planning/paper2_mixed_beads_surface_and_probe_20261223/` |
| `ENC` | `data_use_and_planning/paper2_encounter_interface_20261224/` |

`reproduce.py` re-runs every script listed under Figures unless marked otherwise. Image file names are working names;
the column "Printed" gives the figure number.

## Figures

| Printed | Image file | Made by |
|---|---|---|
| Figure 1 | `M29/figures/figure1.png` | `RING/08_stage2_figures/build_figure1.py` |
| Figure 2 | `M29/figures/figure2.png` | `M29/source/f2/render.py` |
| Figure 3 | `M29/figures/figure3.png` | `M26/plot23/figures23.py` (same file as `M26/plot23/figure3.png`) |
| Figure 4 | `M29/figures/figure4.png` | `RING/08_stage2_figures/build_figure4.py` |
| Figure 5 | `M29/figures/figure5.png` | `M29/source/fig56/render.py` |
| Figure 6 | `M29/figures/figure6.png` | `M29/source/fig56/render.py` |
| Figure 7 | `M29/figures/figure7.png` | `RING/08_stage2_figures/build_figure7.py` |
| Figure 8 | `M29/figures/figure8.png` | `M29/source/fig48/render.py` |
| Figure 9 | `M29/figures/figure9.png` | `M29/source/fig48/render.py` |
| Figure S1 | `MS/figures/figure_S1_boxes_six_runs_160ns.png` | `MS/figure_source/v0241/s1.py` |
| Figure S2 | `MS/figures/figure_S18_kw_pair_layouts.png` | `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py` |
| Figure S3 | `M29/figures/s3.png` | drawing script not kept; values checked by `M29/checks/check_s3_s9.py` |
| Figure S4 | `MS/figures/figureS4_chain_scope.png` | `MS/figure_source/figureS4_chain_scope.py` |
| Figure S5 | `MS/figures/figureS5_pure_spacing.png` | `DER/SITE_SPACING_AND_BACKBONE_20261206/figure.py` |
| Figure S6 | `MS/figures/figureS6_rules.png` | `MS/figure_source/plates.py` |
| Figure S7 | `MS/figures/figureS7_denominators.png` | `MS/figure_source/figureS7_denominators.py` |
| Figure S8 | `MS/figures/interface.png` | `MS/figure_source/interface.py` (input `MS/tables/edge_test/scene.npz`) |
| Figure S9 | `M29/figures/s9.png` | drawing script not kept; values checked by `M29/checks/check_s3_s9.py` |
| Figure S10 | `MS/figures/figureS10.png` | `MS/revision/wfd25/figure.py` |
| Figure S11 | `MS/figures/blocks254.png` | `MS/revision/si254/blocks254.py` |
| Figure S12 | `MS/revision/fig4_256/figureS12.png` | `MS/revision/fig4_256/render.py` |
| Figure S13 | `MS/revision/fig5_256/figureS13.png` | `MS/revision/fig5_256/split.py`; snapshots: `MS/figure_source/snapshot_panels.py`, `render_fig6d.py` (PyMOL) |
| Figure S14 | `M29/figures/figureS14.png` | `M26/plot4.py` (same file as `M26/figures/figureS14.png`) |
| Figure S15 | `M29/figures/si_s15.png` | `M29/source/s15/render.py` |
| Figure S16 | `M29/figures/figureS_ap.png` | `M29/source/s16/plot.py` |
| Figure S17 | `M29/figures/figureS17.png` | `M29/source/s17/render.py` |
| Figure S18 | `MS/figures/transfer252.png` | `MS/revision/plate252/transfer252.py` |
| Figure S19 | `MS/revision/fig26_256/figure2.png` | `MS/revision/fig26_256/figure2.py` |
| Figure S20 | `MS/figures/network.png` | `MS/figure_source/network.py` |
| Figure S21 | `MS/revision/fig4_256/figure4.png` | `MS/revision/fig4_256/render.py` |
| Figure S22 | `MS/revision/fig5_256/figure5.png` | `MS/revision/fig5_256/split.py` |
| Figure S23 | `MS/revision/fig26_256/figure6.png` | `MS/revision/fig26_256/figures67.py`; molecular panels: `MS/figure_source/plate_panels.py` (PyMOL) |
| Figure S24 | `MS/revision/fig26_256/figure7.png` | `MS/revision/fig26_256/figures67.py` |
| Figure S25 | `MS/figures/model_spacing.png` | `MS/figure_source/v0241/plates.py` |
| Figure S26 | `MS/figures/model_checks.png` | `MS/figure_source/v0241/plates.py` |
| Figure S27 | `M29/figures/figureS27.png` | `RING/08_stage2_figures/build_figureS27.py` |

Molecular panels of Figures 1, 4 and 7 are in `RING/08_stage2_figures/pymol_assets/`, written by
`extract_3d_structures.py` and `render_pymol_scenes.py`; the pictures of Figure 6a are in `M29/source/fig25/data/`. These
scripts and the render steps of Figures S1, S2 and S8 read trajectories and are included as a record. Figure S2 is
written in its own folder and copied unchanged into `MS/figures/`. Other images in `MS/` are earlier layouts or
intermediate panels kept with the scripts that write them.

## Tables and numbers

`verify.py` in `M29/numerical_supplement/` (job `v0291_numerical`) is the unpacked numerical supplement of this version;
its `README.md` states what it checks.

| Printed | Data | Script |
|---|---|---|
| Table 1 | `M29/numerical_supplement/source/rev291/sites/per_run.tsv` | `recount.py` in the same folder; it also recounts the trajectories |
| Table 2 | `M29/assets/data/directions.tsv` | `data_use_and_planning/paper2_cluster_contact_reanalysis_20261222/source/directions.py` |
| Table 3; SI Tables S4a, S50–S53 | `MS/tables/v0229_n200_site_use.tsv`, `MS/tables/v02210_target_response.tsv` | `MS/tables/v0229_n200_site_use.py`, `MS/tables/v02210_target_response.py` |
| SI Section S2 | `MS/tables/figure1e_pair_fixture.pdb` | `MS/tables/replay_figure1e_contact.py` |
| SI Tables S8 (intervals), S33, S33a; SI Section S20 | `MS/tables/v0223_new_numbers.tsv` | `MS/tables/v0223_new_numbers.py` |
| SI Tables S18–S21 | arm counts in `MS/tables/` | `MS/tables/replay_mean_map.py` |
| SI Tables S23, S24 | `MS/tables/chain_context_contrasts_unified.tsv` | `MS/tables/chain_context_unified.py` |
| SI Tables S26, S27 | `MS/tables/free_monomer_*.md` | `MS/tables/free_monomer_references.py` |
| SI Table S41 | `MS/tables/metric_worked_example.md` | `MS/tables/metric_worked_example.py` |
| SI Tables S46–S49 | `MS/tables/v0225_term_operation_numbers.tsv` | `MS/tables/v0225_term_operation_numbers.py` |
| SI Tables S54–S65 | `MS/tables/network_*.tsv`, `MS/tables/p1/`, `MS/tables/edge_test/` | `docs/READER_INDEX.tsv` |
| SI Tables S66–S75 | `MS/revision/new_si/data/` | `MS/revision/new_si/check.py` |
| SI Tables S68, S68a (KFF and FFK rows) | `M29/assets/data/partner_recount.tsv` | `data_use_and_planning/paper2_partner_recount_20261222/source/analysis/recount_partners.py`; direct counts replace the bounds printed in version 0.25.6 |
| SI Tables S76–S88 | `MS/revision/local_counts/`, `MS/revision/edge_overlap/`, `MS/revision/wfd25/readout/`, `MS/revision/s42/`, `MS/revision/network252/` | `MS/revision/check_S40.py`, `check_S41.py`, `check_S42.py` |
| SI Table S82 (adapted beads, 0.55 and 0.65 nm) | `M29/assets/data/table_S82_filled.tsv` | `data_use_and_planning/paper2_partner_recount_20261222/source/analysis/table_S82.py` |
| SI Tables S89a–S95 | `M29/assets/data/` | `docs/READER_INDEX.tsv` |
| SI Table S96 | `MS/tables/v0225_term_operation_numbers.tsv` | `MS/tables/v0225_term_operation_numbers.py` |
| SI Table S97 | `MS/revision/wfd25/readout/`; `M29/source/fig56/figure6_branches.tsv` | `docs/READER_INDEX.tsv`; checked by `M29/numerical_supplement/verify.py` |
| SI Table S98 | `MS/tables/v0223_new_numbers.tsv` | `MS/tables/v0223_new_numbers.py` |
| SI Tables S99, S100 | definitions, no data | |
| SI Tables S101–S101b | `M29/numerical_supplement/source/rev291/` | `M29/numerical_supplement/rev291.py` |
| SI Table S102 | `M29/numerical_supplement/earlier/series282/water/` | `M29/numerical_supplement/earlier/series282/verify.py` |
| SI Table S103 | `M29/numerical_supplement/earlier/series282/aa/paired.tsv` | `M29/numerical_supplement/earlier/series282/verify.py` |
| SI Tables S104–S106 | `M29/source/surface/` | `M29/source/surface/check_tables.py`, `MIX/sasa/summarize.py` |
| SI Tables S107–S111 | `MIX/mixed/accepted_grid/` | `MIX/mixed/grid_read.py`, `readout.py` |
| SI Table S112 | `M29/numerical_supplement/earlier/series282/time/` | `verify.py` in the same folder |
| SI Tables S113, S114 | `M29/numerical_supplement/earlier/followup285/source/`; `ENC/` | `ENC/interface.py`, `ENC/reduce.py` |
| SI Tables S115–S118 | `RING/02_AA_native_contacts/` | `RING/02_AA_native_contacts/scan_p0_aa.py` |
| SI Table S119 | `RING/03_chain_context/long_peptides_28.tsv` | `RING/03_chain_context/compile_chain_context.py` |
| SI Table S120 | `RING/04_pentapeptide_springs/` | `RING/04_pentapeptide_springs/compile_springs.py` |
| SI Table S121 | `RING/05_CG_concentrations/` | `RING/05_CG_concentrations/compile_cg_molarities.py` |

The four checking scripts in `MS/revision/` read the tables printed in version 0.25.6 from
`MS/revision/si_tables_S66_S88.md`. In version 0.29.1 only the entries of Tables S68, S68a and S82 named above differ from
them in value. Programs that read trajectories were not re-run by `reproduce.py`.

## Files read by each script

Recorded under a Python audit hook in a copy of this repository. Code files are omitted.


### `RING/08_stage2_figures/build_figure1.py`

- `M29/figures/figure1.png`
- `RING/08_stage2_figures/pymol_assets/fig1a_compact.png`
- `RING/08_stage2_figures/pymol_assets/fig1a_extended.png`
- `RING/08_stage2_figures/pymol_assets/fig1a_meta.json`
- `RING/08_stage2_figures/pymol_assets/fig1c_boxes_600dpi.png`


### `M29/source/f2/render.py`

- `M29/figures/figure2.png`
- `M29/figures/figure2.svg`
- `M29/source/f2/pairs.tsv`
- `M29/source/f2/runs.tsv`


### `M26/plot23/figures23.py`

- `M26/plot23/data/figure2_packings.tsv`
- `M26/plot23/data/figure3a_packings.tsv`
- `M26/plot23/data/figure3b_packings.tsv`
- `M26/plot23/data/figure3c_packings.tsv`
- `M26/plot23/figure3.png`
- `M26/plot23/figure3.svg`


### `RING/08_stage2_figures/build_figure4.py`

- `M29/assets/data/recount_three_cutoffs.tsv`
- `M29/figures/figure4.png`
- `M29/source/arms.tsv`
- `RING/08_stage2_figures/pymol_assets/fig4a_assembled.png`
- `RING/08_stage2_figures/pymol_assets/fig4a_isolated.png`
- `RING/08_stage2_figures/pymol_assets/fig4a_probe_inset.png`
- `RING/08_stage2_figures/pymol_assets/fig4a_rays.json`
- `data_use_and_planning/paper2_P0P1_WFD_20261219/access/levels.tsv`


### `M29/source/fig56/render.py`

- `M29/figures/figure5.png`
- `M29/figures/figure6.png`
- `M29/source/fig25/data/contact_removed_0.png`
- `M29/source/fig25/data/contact_removed_15.png`
- `M29/source/fig25/data/contact_removed_5.png`
- `M29/source/fig25/data/contact_retained_0.png`
- `M29/source/fig25/data/contact_retained_15.png`
- `M29/source/fig25/data/contact_retained_5.png`
- `M29/source/fig25/data/contacts.json`
- `M29/source/fig25/data/curves.tsv`
- `M29/source/fig25/data/event_counts.tsv`
- `M29/source/fig25/data/pairs.tsv`
- `M29/source/fig25/data/sha256.json`
- `M29/source/matched_branches.tsv`
- `M29/source/sensitivity_pairs.tsv`
- `M29/source/surface/pairs.tsv`


### `RING/08_stage2_figures/build_figure7.py`

- `M29/figures/figure7.png`
- `RING/02_AA_native_contacts/cross_model_welch.tsv`
- `RING/02_AA_native_contacts/paired_start_diffs.tsv`
- `RING/02_AA_native_contacts/summary_responses.tsv`
- `RING/08_stage2_figures/pymol_assets/fig7b_edges.json`
- `RING/08_stage2_figures/pymol_assets/fig7b_triad.png`


### `M29/source/fig48/render.py`

- `M29/figures/figure8.svg`
- `M29/figures/figure9.svg`
- `M29/source/fig48/isomers.tsv`
- `M29/source/fig48/kww_percent.tsv`
- `M29/source/fig48/spring_distance.tsv`
- `M29/source/fig48/spring_order.tsv`
- `M29/source/fig48/wfd_contrasts.tsv`


### `M26/plot4.py`

- `M26/assets/data/cluster_contacts_runs.tsv`
- `M26/assets/data/directions.tsv`
- `M26/assets/data/holding_directions.tsv`


### `M29/source/s15/render.py`

- `M29/assets/data/cluster_contacts_by_size.tsv`
- `M29/assets/data/cluster_contacts_curves.tsv`
- `M29/assets/data/cluster_contacts_pairs.tsv`
- `M29/assets/data/cluster_contacts_runs.tsv`
- `M29/figures/si_s15.png`
- `M29/figures/si_s15.svg`


### `M29/source/s16/plot.py`

- `M29/assets/data/aggregation_propensity.tsv`
- `M29/assets/data/ap_versus_largest.tsv`


### `M29/source/s17/render.py`

- `M29/assets/data/cluster_contacts_pairs.tsv`
- `M29/assets/data/cluster_contacts_runs.tsv`
- `M29/assets/data/conditions.tsv`
- `M29/assets/data/recount_three_cutoffs.tsv`
- `M29/assets/data/small_box_runs.tsv`
- `M29/assets/data/trend_correlations.tsv`


### `RING/08_stage2_figures/build_figureS27.py`

- `M29/figures/figureS27.png`
- `RING/02_AA_native_contacts/raw_counts_48runs.json`
- `RING/02_AA_native_contacts/summary_responses.tsv`


### `M29/checks/check_s3_s9.py`

- `DER/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/RESULTS.json`
- `DER/CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/VALUES.json`
- `DER/PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114/DEPLOY/READ_C_AA/readout_AA/RESULTS.json`
- `DER/STATE_TRANSFER_20261124/RUN_D1_20261124/PREDICTOR_TABLE.json`


### `M29/numerical_supplement/source/rev291/sites/recount.py`

- `M29/numerical_supplement/source/rev291/sites/manifest.tsv`
- `M29/numerical_supplement/source/rev291/sites/per_run.tsv`


### `RING/03_chain_context/compile_chain_context.py`

- `M29/source/fig48/isomers.tsv`


### `M29/source/surface/check_tables.py`

- `M29/source/surface/frames.tsv.gz`
- `M29/source/surface/pairs.tsv`
- `M29/source/surface/runs.tsv`
- `M29/source/surface/summary.tsv`


### `M29/numerical_supplement/verify.py`

- every file of `M29/numerical_supplement/`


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


### `MS/revision/plate252/transfer252.py`

- `MS/revision/edge_overlap/figure1_checks_and_box.tsv`


### `MS/revision/fig26_256/figure2.py`

- `MS/revision/edge_overlap/by_packing.tsv`
- `MS/revision/network252/degree_arms.tsv`
- `MS/revision/plate252/observed_blocks.tsv`


### `MS/figure_source/network.py`

- `MS/tables/network_matched.tsv`
- `MS/tables/network_paired.tsv`


### `MS/revision/fig4_256/render.py`

- `MS/tables/p1/contrast_means.tsv`
- `MS/tables/p1/contrasts.tsv`
- `MS/tables/p1/frames.tsv`
- `MS/tables/p1/means.tsv`
- `MS/tables/p1/run_windows.tsv`


### `MS/revision/fig5_256/split.py`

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
- `DER/ROLE_NORMALIZED_PAIR_20261110/RESULTS.json`
- `DER/ROLE_NORMALIZED_PAIR_20261110/ROOT_ACCEPTANCE.json`
- `MS/figure_source/panels/cg_KWW_A.png`
- `MS/figure_source/panels/cg_KWW_H.png`
- `MS/figure_source/panels/cg_KWW_OFF.png`
- `MS/figure_source/panels/cg_WFD_A.png`
- `MS/figure_source/panels/cg_WFD_H.png`
- `MS/figure_source/panels/cg_WFD_OFF.png`
- `MS/figure_source/panels/figure6_snapshots.json`
- `MS/figure_source/panels/scenes_fig6d/KWW_slo2_A_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/KWW_slo2_H_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/KWW_slo2_OFF_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/WFD_r2_A_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/WFD_r2_H_t0150500_display.pdb`
- `MS/figure_source/panels/scenes_fig6d/WFD_r2_OFF_t0150500_display.pdb`
- `MS/tables/si_table_S4a_wfd_rows.md`


### `MS/revision/fig26_256/figures67.py`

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
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_C__N32__HIGH__A__p3/peptide_KWW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_C__N32__HIGH__A__p3/peptide_WKW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_F__N32__HIGH__A__p3/peptide_KWW.itp`
- `DER/PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/aa/inputs/hetaa__K24W08__AA_F__N32__HIGH__A__p3/peptide_WKW.itp`
- `MS/figure_source/panels/conformer_near.png`
- `MS/figure_source/panels/conformer_separated.png`
- `MS/figure_source/panels/figure1_panels.json`
- `MS/figure_source/panels/pair_joint_three_edges.png`
- `MS/figure_source/panels/pair_wdf_two_to_one.png`
- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/figure4_natural_bin_counts.tsv`


### `MS/figure_source/v0241/plates.py`

- `MS/tables/figure4_natural_bin_counts.tsv`
- `MS/tables/figure5_kww_common_coordinates.tsv`
- `MS/tables/figure5_spring_distances.tsv`


### `MS/figure_source/v0241/s1.py`

- `DER/CI_RENDER_20261125/png/AAC_near_box.png`
- `DER/CI_RENDER_20261125/png/AAC_separated_box.png`
- `DER/CI_RENDER_20261125/png/AAC_unbiased_box.png`
- `DER/CI_RENDER_20261125/png/AAF_near_box.png`
- `DER/CI_RENDER_20261125/png/AAF_separated_box.png`
- `DER/CI_RENDER_20261125/png/AAF_unbiased_box.png`
- `DER/CI_RENDER_20261125/scenes/AAC_near_box.json`
- `DER/CI_RENDER_20261125/scenes/AAC_separated_box.json`
- `DER/CI_RENDER_20261125/scenes/AAC_unbiased_box.json`
- `DER/CI_RENDER_20261125/scenes/AAF_near_box.json`
- `DER/CI_RENDER_20261125/scenes/AAF_separated_box.json`
- `DER/CI_RENDER_20261125/scenes/AAF_unbiased_box.json`


### `MS/revision/wfd25/figure.py`

- `MS/revision/wfd25/readout/by_pair.tsv`


### `MS/revision/si254/blocks254.py`

- `MS/revision/network252/degree_arms.tsv`
- `MS/revision/network252/degree_blocks.tsv`
- `MS/revision/plate252/observed_blocks.tsv`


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


### `MS/figure_source/figureS4_chain_scope.py`

- `MS/tables/chain_context_contrasts_unified.tsv`
- `MS/tables/spring0_pair_effects.json`


### `MS/figure_source/figureS7_denominators.py`

- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/v0223_new_numbers.tsv`


### `MS/figure_source/p1.py`

- `MS/tables/p1/contrasts.tsv`
- `MS/tables/p1/means.tsv`
- `MS/tables/p1/run_windows.tsv`


### `MS/figure_source/interface.py`

- `MS/figures/interface.pdf`
- `MS/figures/interface.png`
- `MS/tables/edge_test/scene.npz`
- `MS/tables/edge_test/scene_contacts.tsv`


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


### `MS/revision/new_si/check.py`

- `MS/revision/new_si/data/access.tsv`
- `MS/revision/new_si/data/assignments.tsv`
- `MS/revision/new_si/data/blocks.tsv`
- `MS/revision/new_si/data/branches.tsv`
- `MS/revision/new_si/data/bridges.tsv`
- `MS/revision/new_si/data/contact_reference.tsv`
- `MS/revision/new_si/data/contrasts.tsv`
- `MS/revision/new_si/data/crossed.tsv`
- `MS/revision/new_si/data/distributions.tsv`
- `MS/revision/new_si/data/encounters.tsv`
- `MS/revision/new_si/data/geometry.tsv`
- `MS/revision/new_si/data/intervals.tsv`
- `MS/revision/new_si/data/minimization.tsv`
- `MS/revision/new_si/data/outcomes.tsv`
- `MS/revision/new_si/data/placement.tsv`
- `MS/revision/new_si/data/residual.tsv`
- `MS/revision/new_si/data/sequences.tsv`
- `MS/revision/new_si/data/starts.tsv`
- `MS/revision/new_si/data/water_reference.tsv`
- `MS/revision/si_tables_S66_S88.md`


### `MS/revision/bounds255/check.py`

- `MS/revision/bounds255/S68a.md`
- `MS/revision/bounds255/counts.tsv`
- `MS/revision/new_si/data/sequences.tsv`
- `MS/revision/si_tables_S66_S88.md`


### `MS/revision/check_S40.py`

- `MS/revision/edge_overlap/by_packing.tsv`
- `MS/revision/edge_overlap/figure1_checks_and_box.tsv`
- `MS/revision/local_counts/by_packing.tsv`
- `MS/revision/new_si/data/assignments.tsv`
- `MS/revision/si_tables_S66_S88.md`


### `MS/revision/check_S41.py`

- `MS/revision/edge_overlap/by_packing.tsv`
- `MS/revision/new_si/data/assignments.tsv`
- `MS/revision/si_tables_S66_S88.md`
- `MS/revision/wfd25/readout/by_pair.tsv`
- `MS/revision/wfd25/readout/by_run.tsv`
- `MS/revision/wfd25/readout/changes.tsv`
- `MS/revision/wfd25/readout/compact.tsv`
- `MS/revision/wfd25/readout/frames.tsv`
- `MS/revision/wfd25/readout/levels.tsv`
- `MS/revision/wfd25/readout/source.json`


### `MS/revision/check_S42.py`

- `MS/revision/quality252/source_map.tsv`
- `MS/revision/s42/aa_by_start.tsv`
- `MS/revision/s42/wfd_by_arm.tsv`
- `MS/revision/s42/wfd_by_packing.tsv`
- `MS/revision/s42/wfd_contrasts.tsv`
- `MS/revision/si_tables_S66_S88.md`
- `MS/revision/wfd25/readout/by_run.tsv`
- `MS/revision/wfd25/readout/frames.tsv`
- `MS/tables/figure3_arm_counts.tsv`
- `MS/tables/mean_map_replay_input.tsv`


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

