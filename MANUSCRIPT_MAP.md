# Manuscript map

Sources of the figures and tables, numbered as in the article and its Supporting Information (SI). Abbreviations:

| Abbreviation | Folder |
|---|---|
| `ART` | `data_use_and_planning/paper2_article_20261230/` |
| `M29` | `data_use_and_planning/paper2_manuscript_v0.29.1/` |
| `MS` | `data_use_and_planning/paper2_manuscript_v0.25.6/` |
| `DER` | `peptide_martini/experiment_results/extension2/document_reading/paper2_derived/` |
| `RING` | `data_use_and_planning/paper2_ring_atom_and_context_analyses_20261224/` |
| `MIX` | `data_use_and_planning/paper2_mixed_beads_surface_and_probe_20261223/` |
| `ENC` | `data_use_and_planning/paper2_encounter_interface_20261224/` |

`reproduce.py` re-runs every script listed under Figures unless marked otherwise; `docs/SCRIPT_INPUTS.tsv` lists the files
that each script reads.

## Figures

Figures 1–10, S28 and S29 are in `ART/figures/` and Figures S1–S27 in `M29/figures/`; the figures in the first table are also
there as PDF and SVG.

| Printed | Made by |
|---|---|
| Figure 1 | `ART/figure_source/figure1.py` |
| Figures 2, 3 | `ART/figure_source/figures2_3.py`; values checked by `observations.py`, the probe in Figure 3a drawn by `trial_panel.py` and `scene4a.py` |
| Figure 4 | `ART/figure_source/figure4.py` |
| Figure 5 | `ART/n200/figure5.py` |
| Figure 6 | `ART/figure_source/figure6.py` |
| Figures 7, S29 | `ART/figure_source/figure7_S29.py` |
| Figure 8 | `ART/figure_source/figure8.py` |
| Figure 9 | `ART/figure_source/figure9.py` |
| Figure 10 | `ART/figure_source/figure10.py` |
| Figure S28 | `ART/figure_source/figureS28.py` |
| Figure S3 | `M29/source/si_vectors/s3.py`; values checked by `M29/checks/check_s3_s9.py` |
| Figure S9 | `M29/source/si_vectors/s9.py`; values checked by `M29/checks/check_s3_s9.py` |
| Figure S14 | `M29/source/si_vectors/s14.py` |
| Figure S15 | `M29/source/s15/render.py` |
| Figure S16 | `M29/source/s16/plot.py` |
| Figure S17 | `M29/source/s17/render.py` |
| Figure S27 | `M29/source/si_vectors/s27.py` |

For the other SI figures `M29/source/si_plates/assemble.py` places the panel labels on a plate drawn by an earlier script:

| Printed | Plate | Plate drawn by |
|---|---|---|
| Figure S1 | `MS/figures/figure_S1_boxes_six_runs_160ns.png` | `MS/figure_source/v0241/s1.py` |
| Figure S2 | `MS/figures/figure_S18_kw_pair_layouts.png` | `data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py` |
| Figure S4 | `MS/figures/figureS4_chain_scope.png` | `MS/figure_source/figureS4_chain_scope.py` |
| Figure S5 | `MS/figures/figureS5_pure_spacing.png` (unchanged) | `DER/SITE_SPACING_AND_BACKBONE_20261206/figure.py` |
| Figure S6 | `MS/figures/figureS6_rules.png` (unchanged) | `MS/figure_source/plates.py` |
| Figure S7 | `MS/figures/figureS7_denominators.png` | `MS/figure_source/figureS7_denominators.py` |
| Figure S8 | `MS/figures/interface.png` | `MS/figure_source/interface.py` (input `MS/tables/edge_test/scene.npz`) |
| Figure S10 | `MS/figures/figureS10.png` | `MS/revision/wfd25/figure.py` |
| Figure S11 | `MS/figures/blocks254.png` | `MS/revision/si254/blocks254.py` |
| Figure S12 | `MS/revision/fig4_256/figureS12.png` | `MS/revision/fig4_256/render.py` |
| Figure S13 | `MS/revision/fig5_256/figureS13.png` | `MS/revision/fig5_256/split.py`; snapshots: `MS/figure_source/snapshot_panels.py`, `render_fig6d.py` (PyMOL) |
| Figure S18 | `MS/figures/transfer252.png` | `MS/revision/plate252/transfer252.py` |
| Figure S19 | `MS/revision/fig26_256/figure2.png` | `MS/revision/fig26_256/figure2.py` |
| Figure S20 | `MS/figures/network.png` | `MS/figure_source/network.py` |
| Figure S21 | `MS/revision/fig4_256/figure4.png` | `MS/revision/fig4_256/render.py` |
| Figure S22 | `MS/revision/fig5_256/figure5.png` | `MS/revision/fig5_256/split.py` |
| Figure S23 | `MS/revision/fig26_256/figure6.png` | `MS/revision/fig26_256/figures67.py`; molecular panels: `MS/figure_source/plate_panels.py` (PyMOL) |
| Figure S24 | `MS/revision/fig26_256/figure7.png` | `MS/revision/fig26_256/figures67.py` |
| Figure S25 | `MS/figures/model_spacing.png` | `MS/figure_source/v0241/plates.py` |
| Figure S26 | `MS/figures/model_checks.png` | `MS/figure_source/v0241/plates.py` |

Molecular panels, in `ART/figure_source/`: `render_pymol_scenes.py` renders Figures 1a and 6b and `render4a.py` renders
Figure 3a (PyMOL) from the coordinates in `pymol_assets/`, which `extract_3d_structures.py` and `extract_trial.py` took from
the trajectories; the file names there keep the panel letters of version 1.3.1. A new rendering of Figure 3a differs from the
image in the figure by at most 13 of 255 brightness levels, in fewer than 0.1% of the pixels. The pictures of Figure 8a are in
`M29/source/fig25/data/`. Scripts that read trajectories (also the render steps of Figures S1, S2 and S8) are included as a
record. Figure S2 is written in its own folder and copied unchanged into `MS/figures/`. Other images in `MS/` are earlier
layouts or intermediate panels kept with the scripts that write them.

## Tables and numbers

`M29/numerical_supplement/` is the unpacked numerical supplement of the article; its `README.md` states what `verify.py`
(job `numerical_supplement`) checks.

| Printed | Data | Script |
|---|---|---|
| Table 1 | `M29/numerical_supplement/source/rev291/sites/per_run.tsv` | `recount.py` in the same folder; it also recounts the trajectories |
| Table 2 | `M29/assets/data/directions.tsv` | `data_use_and_planning/paper2_cluster_contact_reanalysis_20261222/source/directions.py` |
| SI Tables S4a, S50–S53 | `MS/tables/v0229_n200_site_use.tsv`, `MS/tables/v02210_target_response.tsv` | `MS/tables/v0229_n200_site_use.py`, `MS/tables/v02210_target_response.py` |
| SI Section S2 | `MS/tables/figure1e_pair_fixture.pdb` | `MS/tables/replay_figure1e_contact.py` |
| SI Tables S8 (intervals), S33, S33a; SI Section S20 | `MS/tables/v0223_new_numbers.tsv` | `MS/tables/v0223_new_numbers.py` |
| SI Tables S18–S21 | arm counts in `MS/tables/` | `MS/tables/replay_mean_map.py` |
| SI Tables S23, S24 | `MS/tables/chain_context_contrasts_unified.tsv` | `MS/tables/chain_context_unified.py` |
| SI Tables S26, S27 | `MS/tables/free_monomer_*.md` | `MS/tables/free_monomer_references.py` |
| SI Table S26, single-peptide CG rows | `M29/source/table_S26/free_penta_cg.tsv` (36 run means) | `M29/source/table_S26/s26_ref.py` |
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
| SI Table S90b | `ART/table_S90b/` | `ART/table_S90b/audit.py` |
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
| SI Tables S122, S123; Section S55 | `ART/section_S55/` | `ART/section_S55/conditional.py`, `appendix.py`; checked by `verify_effects.py` |
| SI Tables S56A–S56H2 | `ART/section_S56/` | `ART/section_S56/rebuild.py` |
| SI Tables S124, S125 | `ART/section_S57/results/` | `ART/section_S57/tables.py`; counted by `measure.py`, checked by `verify.py` |
| SI Tables S126–S129; Figure 3, KWW | `ART/kww/` | `ART/kww/tables.py`; trajectories: `ART/trajectory_recount/recount.py` |
| SI Tables S130–S135; Figure 2, KWW | `ART/kww_beads/` | `ART/kww_beads/tables.py`, `check_tables.py`, `across_sequences.py`; trajectories: `ART/trajectory_recount/recount.py` |
| SI Section S59, static check | `ART/common_start/` | `ART/common_start/engine.py`, `screen.py`, `verification.py` |
| SI Tables S136–S138; Section S60 | `ART/n200/` | `ART/n200/analyze.py`, `section.py`; checked by `independent.py` |
| Figure 3c, WFD | `MIX/reproduce/probe/` | `MIX/reproduce/probe/replay.py` |
| Figures 4c, 4d, S28 | `ART/common_probe/frames.tsv`; `M29/source/surface/frames.tsv.gz` | `ART/common_probe/tables.py`; trajectories: `ART/common_probe/probe.py` |

The four checking scripts in `MS/revision/` read the tables printed in version 0.25.6 from
`MS/revision/si_tables_S66_S88.md`. In the article only the entries of Tables S68, S68a and S82 named above differ from
them in value. Programs that read trajectories are not re-run by `reproduce.py`. Those listed in the README under *Recounting from the public
trajectories* read the files on Zenodo directly.
