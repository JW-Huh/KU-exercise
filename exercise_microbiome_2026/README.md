# exercise_microbiome_2026 — analysis code and input tables

Gut microbiome (16S rRNA gene amplicons), PICRUSt2-predicted function and
clinical measurements of 43 women randomised to moderate-intensity continuous
training (MICT, n = 15), high-intensity interval training (HIIT, n = 13) or
no training (control, n = 15), sampled before and after 12 weeks
(86 stool samples).

This folder holds the Python scripts, the curated input tables and the result
tables behind **Figures 1–5, Supplementary Figures S1–S2, Table 1 and the
supplementary tables** of the manuscript, together with the statistics quoted
in the text. The files at the top level of the repository (2024) belong to an
earlier R analysis and are not used here.

```
exercise_microbiome_2026/
├── README.md                    this file
├── run_all.sh                   runs the scripts in dependency order
├── requirements.txt             Python packages with the versions used
├── 04_input/                    curated input tables (section 4)
│   ├── kegg/                    KEGG BRITE hierarchies and KO entries used for the functional categories
│   ├── picrust2_maps/           PICRUSt2 pathway -> reaction -> EC map files
│   └── tnt_ko_categories/       KO -> functional-category rule table of another manuscript of the group
├── 05_output/                   result tables (.tsv) of the submitted analysis; overwritten when the scripts run
├── 06_scripts/
│   ├── python/                  53 scripts: pNN_<topic>.py, shared settings in p00_setup.py
│   └── provenance/              how 04_input/ was built (not runnable here; section 4)
├── v9_functional_categories/    scripts and tables of Supplementary Fig. S2B
│   ├── scripts/                 p114, p115, p117
│   └── tables/
├── 03_figure_panels/            created by the scripts (not distributed): one .svg + one .jpg per panel
└── _paper/                      created by run_all.sh (not distributed): supplementary workbooks
```

---

## 1. Quick start

```bash
# Python 3.12 with the packages of requirements.txt
pip install -r requirements.txt

cd exercise_microbiome_2026
bash run_all.sh                  # core chain, about 35 min on a desktop PC
RUN_SLOW=1 bash run_all.sh       # also the slow steps behind Supplementary Tables S6 and S15

# or a single script (always from its own folder):
cd 06_scripts/python
python -X utf8 p01_import.py     # must run first: writes 05_output/_data.pkl
python -X utf8 p02_clinical.py
```

* All paths come from `p00_setup.py`. `ROOT` is derived from the location of
  that file, so the folder can be moved as a whole; the relative layout
  (`04_input/`, `05_output/`, `06_scripts/python/`) must be kept.
* Scripts pass intermediate objects to each other as pickle caches
  (`05_output/_*.pkl`). The caches are not in the repository; `p01_import.py`
  and the upstream scripts of each chain rebuild them (section 2).
* **Set `EXMB_PAPER` before running p55, p82 or p100.** These three scripts
  write Excel workbooks to `$EXMB_PAPER/07_tables`. The default in
  `p00_setup.py` is a folder on the authors' computer; `run_all.sh` sets
  `EXMB_PAPER` to `./_paper`.
* Panels are written as SVG (text kept as text, for Illustrator) and JPG
  (300 dpi) to `03_figure_panels/<figure>/`. A panel that is not routed to a
  figure in `p00_setup.ROUTE` goes to `03_figure_panels/_not_in_figures/`.
  The submitted figures were assembled from the SVG panels in Illustrator;
  panel letters and Fig. 1A (study design) were drawn by hand.
* The scripts draw more panels than the manuscript uses (alternative views of
  the same analysis). Section 2 lists the panels that are in the figures.

---

## 2. Figure panel → script → input → output

Scripts are listed in the order in which they must run. "Cache" is a pickle in
`05_output/` written by an earlier script.

| panel | panel file (`03_figure_panels/…`) | script | reads | result tables (`05_output/…`) |
|---|---|---|---|---|
| – | – | `p01_import.py` | `04_input/01`–`06` | `01_feature_summary`; cache `_data.pkl` (counts at ASV / species / genus / family level, rarefied, CLR, robust CLR, clinical tables) |
| 1A | `Figure1/Fig1A_study_design` (redrawn by hand) | `p02_clinical.py` | `_data.pkl` | – |
| 1B | `Figure1/Fig1B_alt_BMI` | `p02_clinical.py` | `_data.pkl` | `02_clinical_ancova_and_paired` (paired Wilcoxon per arm) |
| 1C | `Figure1/Fig1C_clinical_trajectories` | `p02_clinical.py` | `_data.pkl` | `02_clinical_trajectory_tests` (Gower PCoA, pairwise PERMANOVA) |
| 1D | `Figure1/Fig1_alt_clinical_forest_representative` | `p02_clinical.py` | `_data.pkl` | `02_clinical_ancova_and_paired` (ANCOVA contrasts) |
| 1E | `Figure1/Fig1D_composite_indices_radar` | `p02_clinical.py` | `_data.pkl` | `02_composite_indices_tests`, `02_composite_index_components` |
| Table 1 | – | `p02_clinical.py` | `_data.pkl` | `02_table1_baseline` |
| 2A | `Figure2/FigS3A_rarefaction_observed_6_groups` | `p14_rarefaction.py` | `_data.pkl` | `14_rarefaction_curves` |
| 2B | `Figure2/Fig2_robustAitchison_Genus_A_alt_PCoA_week12_PCo1_PCo2` | `p15_beta_methods.py` (after p02, p03) | `_data.pkl`, `_clinical.pkl`, `_diversity.pkl` | `15_pco_week12_ancova`, `15_pco_representative_species` |
| 2C | `Figure2/Fig2_robustAitchison_Genus_B_PCo_variance_and_P_pooled` | `p15_beta_methods.py` | as 2B | `15_pco_week12_ancova` |
| 2D | `Figure2/Fig2E_annotated_ternary_week12_Species_vertex_edge_red_families` | `p17_ternary.py` | `_data.pkl` | `17_ternary_week12_Species`, `17_ternary_week12_Species_annotated` |
| 2E | `Figure2/Fig3E_alt_LEfSe_rCLR_week12_stacked_merged_species_plus_genus_only` | `p18_lefse.py` | `_data.pkl` | `18_lefse_rclr` |
| 2F | `Figure2/Fig2F_trajectory_change_vectors` | `p121_fig2F_trajectory.py` (after p01, p03) | `_data.pkl`; `03_beta_permanova_all_designs` (the statistics shown are read from this table and the script asserts that its vectors reproduce them) | – |
| 3A | `Figure3/Fig3A_mirror_cochange_annotated_Species` | `p05_networks.py` → `p04_taxa.py` → `p16_networks2.py` → `p24_cochange.py` | `_data.pkl`, `_networks.pkl`, `_clinical.pkl`, `04_differential_abundance_all_levels` | `16_corr_sparcc_Species`, `16_dendrogram_clusters_Species`, `24_cochange_pairs`, `24_cochange_block_tests` |
| 3B | `Figure3/Fig3_sig_cluster_membership` | `p25_signatures.py` (after p16) | `_data.pkl`, `_clusters.pkl` | `25_signature_sets`, `25_signature_cluster_membership`, `25_signature_tests` |
| 3C | `Figure3/Fig3C_cluster_raincloud_week12_3arms_Species` | `p20_clusters.py` (after p16) | `_data.pkl`, `_clusters.pkl` | `20_cluster_members`, `20_cluster_tests`, `20_cluster_scores_per_sample` |
| S1 | `SuppFigure3/Fig3A_dendrogram_annotated_sparcc_Species` | `p16_networks2.py` | as 3A | `16_dendrogram_clusters_Species`, `16_scfa_producer_annotation` |
| 4A–B | `Figure4/Fig4A_screen_signed_plane` (screen with the ranked key of the top 30 pairs) | `p41_concordance_v4.py` → `p41d_arm_adjusted_delta.py` → `p45` → `p46` → `p58` → `p59` → `p41b_concordance_v4_figures.py` | `_data.pkl`, `04_input/06_clinical_dictionary.tsv`; cache `_conc41.pkl` | `41_screen_pairs`, `41_screen_selected`, `41_screen_calibration`, `58_screen_carriers_only`, `59_arrows_union` |
| 4C–D | `Figure4/origin_1021/NN_<taxon>__<variable>` | `p62_origin_and_rank_views.py` | `59_arrows_union`; data through the imported modules p41, p45, p46, p58 (`_data.pkl`, `_conc41.pkl`) | `62_view_checks` |
| 4E | `SuppFigure_Fig4/kleb_copro_1021/Klebsiella_2_delta_insulin_carrier_exercisers`, `Coprobacillus_2_…`, `KlebCopro_3_delta_insulin_3groups` | `p64_kleb_copro_insulin.py` | as 4C–D | `64_kleb_copro_insulin` |
| 5A | `Figure5/network_species/theta_0.47/main_full_signed` (`_main_only`, `_inset_only`, `_legend`) | `p74_network_levels.py species` → `p73_network_variants.py 0.47 --net=_net74_species.pkl --method=spieceasi --root=network_species --signed --pos=12_fig5_node_positions.tsv` | `_data.pkl`, `_clusters.pkl`, `59_arrows_union`, `04_input/12_fig5_node_positions.tsv`; cache `_net74_species.pkl` | `74_node_set_species`, `73_edge_fate/network_species_theta0.47_full`, `73_modules/network_species_theta0.47_full`, `73_layout/network_species_theta0.47_full`, `77_network_species_summary` |
| 5B–D | `Figure5/network_species/theta_0.47/hubs/hub_full_Ruthenibacterium_lactatiformans`, `hub_full_Total_cholesterol`, `hub_full_Monocytes` | `p73_network_variants.py` (same call) | as 5A | as 5A |
| S2A | `Figure6/1_screens/volcano_KO_three` | `p97_picrust_contrasts.py` → `p112_pathway_members.py` → `p103_ko_functional_categories.py` → `p113_draw_figure6_v8.py screens` | `04_input/07`–`09`, `11`, `kegg/`, `picrust2_maps/`, `tnt_ko_categories/` | `97_tests_KO` (also `_EC`, `_pathway`, `_Genus`, `_Species`), `103_*`, `112_pathway_members` |
| S2B | `v9_functional_categories/0_figure6_flow/B_category_sensitivity_EC` (`_KO`) | `v9_functional_categories/scripts/p114_sensitivity_tests.py` → `p117_figure6_flow.py B` | caches `_picrust97.pkl`, `_ko103.pkl` | `v9_functional_categories/tables/sensitivity_tests_EC.tsv`, `_KO.tsv` |

Statistics quoted in the text without a panel:

| statistic | script | table |
|---|---|---|
| alpha diversity, change per arm and ANCOVA | `p03_diversity.py` | `03_alpha_diversity_tests`, `03_alpha_diversity_Ex_vs_C_standardized` |
| PERMANOVA of the trajectories (time within arm, permutations restricted within participant) and of week 12 | `p03_diversity.py` | `03_beta_permanova_all_designs` |
| the two leading taxon–clinical pairs in exercisers versus controls (carrier-only Spearman correlations, Fisher z test of the difference) | `p65_fig5_control_contrast.py` | `65_fig5_control_contrast` |
| differential abundance (paired Wilcoxon and ANCOVA on CLR) | `p04_taxa.py`; four-contrast version: `p97_picrust_contrasts.py` | `04_differential_abundance_all_levels`; `97_tests_Genus`, `97_tests_Species` |
| genus co-abundance modules against clinical changes (fibrinogen, CRP) | `p05_networks.py` | `05_module_tests_Genus`, `05_module_clinical_correlations_Genus` |
| weight loss against community displacement, responder definitions | `p06_associations.py` → `p13_responders.py` | `13_*` |
| nominal KO / EC counts against the label-randomisation null | `p103_ko_functional_categories.py` | `103_global_counts`, `103_ancova_decomposition` |
| split-half reproducibility of the network | `p105_group_networks.py` → `p107_network_reproducibility.py` | `107_reproducibility_summary` |

Supplementary workbooks (written to `$EXMB_PAPER/07_tables`):

| workbook | script | needs |
|---|---|---|
| `Supplementary_Table_S7_predicted_function_v8.xlsx` | `p100_supp_table_S7_predicted_function.py` | `97_*`, `103_global_counts`, `103_ancova_decomposition` |
| `Supplementary_Table_S15_networks_v7.xlsx` | `p82_supp_table_S15_networks.py` | `73_*`, `74_*`, `75_*`, `77_*`, `78_*`, `79_*`, `80_*` (from `p80_network_text_numbers.py`), `83_*`, `107_*` |
| `Supplementary_Table_S6_v5.xlsx` | `p55_supp_table_S6_v5.py` | `41_*`, `45_*`, `46_*`, `49_*`–`52_*`, `53_visual_clarity`, `_conc41.pkl`, and the workbook `Supplementary_Tables.xlsx` in `$EXMB_PAPER/07_tables` (sheets S6d, S6e, S6j*) |

### All scripts

| script | role |
|---|---|
| `p00_setup.py` | paths, palette, fonts, `save_panel`, statistics helpers (ANCOVA contrasts, BH, PCoA, PERMANOVA, Gower distance, partial Spearman) |
| `svg_merge_text.py` | called by `save_panel`: merges multi-style labels into one SVG text object |
| `p01_import.py` | reads the inputs, aggregates ASVs, rarefies, builds CLR / robust CLR; writes `_data.pkl` |
| `p02_clinical.py` | clinical response: ANCOVA, paired tests, Gower trajectories, composite indices; Fig. 1, Table 1 |
| `p03_diversity.py` | alpha diversity, 12 PCoAs, PERMANOVA designs (tables only) |
| `p04_taxa.py` | differential abundance at four taxonomic levels (see section 5) |
| `p05_networks.py` | SparCC co-abundance networks, modules, module tests; helpers for p16 |
| `p06_associations.py` | improvement scores of the exercisers (older association screen; kept because p13 reads `_assoc.pkl`; see section 5) |
| `p13_responders.py` | clinical responders and magnitude of microbial change (see section 5) |
| `p14_rarefaction.py` | rarefaction curves (Fig. 2A) |
| `p15_beta_methods.py` | beta diversity per method: week-12 PCoA, axis-wise tests (Fig. 2B–C) |
| `p16_networks2.py` | correlation matrices, dendrogram clusters C1–C3, annotated dendrogram (S1); writes `_clusters.pkl` |
| `p17_ternary.py` | ternary plot of week-12 abundance (Fig. 2D) |
| `p18_lefse.py` | LEfSe-style discriminant analysis on robust CLR (Fig. 2E) |
| `p121_fig2F_trajectory.py` | within-participant change vectors in genus-level Aitchison space (Fig. 2F) |
| `p20_clusters.py` | cluster scores per sample and their tests (Fig. 3C) |
| `p24_cochange.py` | co-occurrence against co-change heat map (Fig. 3A) |
| `p25_signatures.py` | literature-defined taxon sets per cluster (Fig. 3B) |
| `p41_concordance_v4.py` | taxon × clinical screen in the exercisers: weighted directional agreement C_w, partial Spearman of the changes; writes `_conc41.pkl` |
| `p41d_arm_adjusted_delta.py` | recomputes Δρ with training arm as a covariate and rewrites `_conc41.pkl` and the `41_*` tables (run once after p41) |
| `p41_plot_helpers.py` | text and label helpers of the Fig. 4 / Fig. 5 drawings |
| `p41b_concordance_v4_figures.py` | Fig. 4A–B screen |
| `p45_pi_feedback_1019.py`, `p46_figure4_final.py` | follow-up tests (glucose assays, insulin adjustments, low-prevalence taxa); imported as helpers by p58–p64; write `45_*`, `46_*` |
| `p49_cw_permutation.py` | within-arm permutation P of C_w (Table S6g) |
| `p50_residual_coupling.py`, `p51_two_questions.py` | coupling with and without exercise (Table S6a, S6m) |
| `p52_ci_graph_43.py` | conditional-independence graph of all 43 women with the arms as nodes (Table S6f) |
| `p58_carriers_only_arrows.py`, `p59_carriers_union_arrows.py` | carriers-only statistics; numbered list of the displayed pairs (`59_arrows_union`) |
| `p62_origin_and_rank_views.py` | origin-centred arrow plots (Fig. 4C–D) |
| `p64_kleb_copro_insulin.py` | insulin change by baseline carriage of *Klebsiella* / *Coprobacillus* (Fig. 4E) |
| `p65_fig5_control_contrast.py` | the 30 displayed pairs re-examined in controls: correlation of changes per group and Fisher z contrast (statistics of Results 3.5; its dumbbell and regression panels are not part of the figure set) |
| `p42_spieceasi_leiden.py` | SPIEC-EASI (MB neighbourhood selection + StARS) in numpy; the sign of an edge is its sign in the subsample fits that selected it, and the coefficient of the fit to all participants gives its strength; imported by p71, p73, p74, p79, p84, p105 |
| `p71_network_nodes_fig4.py` | node-set helpers; imported by p73 |
| `p74_network_levels.py` | species- and genus-level change networks of exercisers and controls; writes `_net74_<level>.pkl` |
| `p75_signed_modules.py` | signed modularity, θ scan |
| `p73_network_variants.py` | network drawing with control inset, module panels, ego ("hub") panels, edge-fate tables (Fig. 5) |
| `p77_sbm_partitions.py`, `p78_partition_compare.py` | block-model comparison (Table S15i) |
| `p79_arm_centring.py` | network after centring the changes within arm (Table S15h) |
| `p83_theta_rule_v7.py` | rule for the working θ (Table S15g2) |
| `p84_drho_species.py` | Spearman network on the same nodes (Table S15g) |
| `p80_network_text_numbers.py` | summary tables `80_*` of the network (read by p82) |
| `p105_group_networks.py`, `p107_network_reproducibility.py` | one network per group; split-half reproducibility (Table S15j) |
| `p97_picrust_contrasts.py` | four contrasts for MetaCyc pathways, EC numbers, KOs, genera and species; writes `_picrust97.pkl` |
| `p112_pathway_members.py` | EC numbers and KOs behind each MetaCyc pathway |
| `p103_ko_functional_categories.py` | KO → functional categories, label-randomisation null (2,000 permutations); writes `_ko103.pkl` |
| `p113_draw_figure6_v8.py` | volcano plots (S2A); helper module of p115 / p117 |
| `p55`, `p82`, `p100` | supplementary workbooks (table above) |
| `v9_functional_categories/scripts/p114_sensitivity_tests.py` | excess share of each functional category with its randomisation P |
| `v9_functional_categories/scripts/p115_draw_v9.py` | helper module imported by p117 |
| `v9_functional_categories/scripts/p117_figure6_flow.py` | category lollipop (S2B) |

---

## 3. Software

The result tables were produced, and the verification of section 6 was run,
with **CPython 3.12.10 on Windows 11** and the package versions below
(`pip list` of that interpreter). No R is needed.

| package | version | used for |
|---|---|---|
| numpy | 2.5.4 | all computations; SparCC and SPIEC-EASI are implemented in numpy (`p05`, `p42`) |
| scipy | 1.18.1 | tests, distances, hierarchical clustering |
| pandas | 3.1.0 | tables |
| matplotlib | 3.11.2 | all panels |
| networkx | 3.7 | graphs, layouts, modularity |
| scikit-learn | 1.9.1 | lasso path (MB neighbourhood selection, `p42`), linear discriminant analysis (`p18`), silhouette and adjusted Rand index, k-means / Gaussian mixtures |
| python-igraph, leidenalg | 1.0.0, 0.12.0 | Leiden modules in `p105` |
| openpyxl, xlsxwriter | 3.1.5, 3.3.1 | supplementary workbooks |

Upstream of this folder (not re-run here): QIIME 2 / DADA2 for the ASV table
and taxonomy, PICRUSt2 for the predicted pathway, KO and EC abundances.

---

## 4. Inputs

| file | content |
|---|---|
| `01_asv_counts.tsv` | ASV × sample read counts (5,569 ASVs, 86 samples) |
| `02_asv_taxonomy.tsv` | taxonomy of each ASV with family / genus / species labels |
| `02b_asv_sequences.fasta` | representative sequence of each ASV (not read by the scripts) |
| `03_sample_metadata.tsv` | `SampleID`, `SubjectID`, `Time`, `Group`, `Exercise` |
| `04_subjects.tsv` | `SubjectID`, `Group`, `Age`, `Height`, `Exercise` |
| `05_clinical_wide.tsv` | 78 clinical variables per participant, `<variable>_1` = baseline, `<variable>_2` = week 12 |
| `06_clinical_dictionary.tsv` | name, unit, domain, benefit direction and label of each clinical variable |
| `07`–`09_picrust2_*_abundance.tsv` | PICRUSt2 unstratified MetaCyc pathway, KO and EC abundances per sample |
| `10_picrust2_weighted_nsti.tsv` | weighted NSTI of the 86 samples (not read by the scripts) |
| `11_metacyc_pathway_descriptions.tsv` | pathway names |
| `12_fig5_node_positions.tsv` | geometry of the network drawing of Fig. 5: `node`, `x`, `y` (node positions), `label_dx`, `label_dy` (origin of the label relative to the node centre, points), `ring_group` (order of the neighbours on the ring of Fig. 5B–D); read by `p73_network_variants.py --pos`, so that the drawing is the same on every machine (the layout and the label search depend on library versions and font metrics) |
| `kegg/` | `ko00001.keg`, `ko01000.keg` (BRITE hierarchies), `ko_entries.json` (entries of the tested KOs), `ko_module_link.tsv`, `module_list.tsv`; downloaded from KEGG REST in November 2026 by `06_scripts/provenance/p102_kegg_ko_entries.py` |
| `picrust2_maps/` | `metacyc_path2rxn_struc_filt_pro.txt`, `ec_level4_to_metacyc_rxn.tsv` from the PICRUSt2 repository |
| `tnt_ko_categories/` | KO → functional-category rules (`TNT_02_KO_analysis_v2.R`, the `rules` table is parsed by p103) and the frozen category table of that project |

Sample identifiers are study codes: participants `C1`, `M1`, `H1`, …
(arm letter + running number), samples `B<participant>` (baseline) and
`A<participant>` (week 12). The tables contain no names, dates or hospital
identifiers. `05_clinical_wide.tsv` and `04_subjects.tsv` are
participant-level clinical data (age, height, body composition, laboratory
values).

Raw sequence reads are not part of this folder. The folder starts from the
ASV count table; `06_scripts/provenance/prep_inputs.py` documents how the
input tables were exported from the QIIME 2 artifacts, the laboratory
metadata sheet and the PICRUSt2 output (the paths in that script point to the
original working directory and it is not runnable here).

---

## 5. Reference tables and scripts taken from earlier versions of the analysis

`05_output/` holds the result tables of the submitted analysis. Running a
script overwrites its tables, so `git status 05_output` after a run shows
what changed (section 6).

Three scripts are not part of the last working folder of the analysis and
were recovered from the first-draft script folder, unchanged:

| script | why it is here | reference tables |
|---|---|---|
| `p04_taxa.py` | `p16_networks2.py` reads `04_differential_abundance_all_levels.tsv` and does not run without it | `04_*` |
| `p06_associations.py` | writes `_assoc.pkl` (improvement scores), which p13 reads | none (its own tables belong to a superseded screen) |
| `p13_responders.py` | responder analyses quoted in the text | `13_*` |

Tables in `05_output/` that no script in this folder writes:

| table | origin |
|---|---|
| `53_visual_clarity.tsv` | read by p55 (sheet S6i); written by a superseded Figure 5 script (`p53_figure5.py`) |
| `03_alpha_ASV_pairwise_wilcoxon.tsv`, `16_ring4_wilcoxon_week12_vs_ancova.tsv`, `20_cluster_index_ranking.tsv`, `20_cluster_index_ranking_pairs.tsv`, `20_cluster_test_comparison.tsv`, `103_upper_category_KO.tsv` | left from earlier versions of the analysis; the current scripts do not write them |
| `45_lowprev_groups.tsv` | written by `p45_pi_feedback_1019.item6b()`, which no script calls; `run_all.sh` calls it |

`Supplementary_Tables.xlsx` (Supplementary Tables S1–S5, S8–S14 and the older
S6 / S7 sheets) was assembled by a first-draft script that depends on analyses
no longer in the manuscript; neither that script nor the workbook is in this
folder. The tables behind its current sheets are in `05_output/` (`02_*`,
`03_*`, `04_*`, `05_*`, `13_*`–`18_*`, `20_*`).

---

## 6. Verification (2026-11-19)

The scripts of the core chain of `run_all.sh` were run one by one, in that
order, from a copy of this folder with an **empty** `05_output/` (Python
3.12.10, versions of section 3). The regenerated tables were compared with
the tables in `05_output/`. Sum of the run times: 34 min (p05 5.6 min, p41
5.0 min, p75 4.7 min, p103 3.1 min, p45 2.7 min, p73 2.2 min).

| result | tables | which |
|---|---|---|
| identical files | 73 | – |
| numerically equal (relative tolerance 1e-9; only the text representation of floats differs) | 58 | – |
| same rows in a different order (ties in a sort, set iteration order) | 8 | `05_network_modules_*`, `41_screen_pairs`, `41_screen_selected`, `45_lowprev_presence`, `45_lowprev_screen`, `58_screen_carriers_only` |
| different | 4 | `02_clinical_ancova_and_paired`: 3 label cells of the two glucose variables (the reference table predates the relabelling of the dictionary; all numbers equal). `45_lowprev_groups` (through `item6b()`): 208 label cells, same reason; all numbers equal. `20_cluster_tests`: 2 of 2,303 cells (week-12 Kruskal–Wallis and Mann–Whitney P of the alternative score `log_sum_rel`, cluster C3: 0.184 / 0.241 against 0.180 / 0.236). `75_theta_choice`: one row instead of two, because the genus scan was not re-run |
| not re-run | 74 | `49_*`–`52_*`, `78_*`, `79_*`, `83_*`, `105_*`, `107_*`, the genus and Spearman networks, species networks at θ other than 0.47, `41b_arrow_audit`, and the tables of section 5 that no script writes |

217 tables in total. The `80_*` tables were regenerated from a mixture of
regenerated tables (species network at θ 0.47) and reference tables (all
other inputs of p80) and are counted as identical / numerically equal.

* The v9 tables `sensitivity_tests_KO.tsv` and `_EC.tsv` were regenerated as
  identical files.
* `p04_taxa.py` and `p13_responders.py` reproduced their reference tables
  numerically. `p06_associations.py` did not reproduce
  `06_improvement_score_taxa.tsv` of the first draft (1,019 numeric cells
  differ); that table is not in this folder and is not used by p13.
* Workbooks: S7 was rebuilt from the regenerated tables; 18 of its 20 data
  sheets equal the submitted workbook, and S7s / S7t have more rows (102 / 12
  against 64 / 8) because p103 has included the pathway level since
  2026-11-18. S15 and S6 were rebuilt with the reference tables of the steps
  that were not re-run and equal the submitted workbooks sheet by sheet
  (four S6 sheets in a different row order). p55 additionally needed
  `Supplementary_Tables.xlsx` in `$EXMB_PAPER/07_tables`.

Not verified: `run_all.sh` as a whole, the steps under `RUN_SLOW=1`,
`p41b_concordance_v4_figures.py` without `P41B_SCREEN_ONLY=1`, other
platforms and other package versions. Panels were checked for existence, not
compared with the submitted figures.

Notes for a re-run:

* Row order of tables with tied sort keys is not fixed between runs.
* `p41d_arm_adjusted_delta.py` rewrites `_conc41.pkl` in place and keeps the
  p41 version as `_conc41_v4_ageBMI.pkl`; run p41 → p41d once, in this order.
* `p75_signed_modules.py species` alone rewrites `75_theta_choice.tsv` with
  one row; the reference file has two (species, genus).
* `p73_network_variants.py` appends to `77_network_<root>_summary.tsv`;
  `p80` needs the species rows for θ 0.45, 0.47 and 0.53.
* `p73_network_variants.py` computes the layout and the label positions of
  a drawing unless `--pos` is given, and both differ between machines
  (library versions, font metrics). The Fig. 5 call reads
  `04_input/12_fig5_node_positions.tsv` and reproduces the composed figure.
* Some scripts write panels to folders with a date suffix
  (`Figure4/arrows_carriers_all_1020`, `SuppFigure_Fig4/kleb_copro_1021`).

---

## 7. R reproduction

`R_reproduction/` holds an independent R implementation of the analyses behind
Fig. 1-5 and Supplementary Fig. S1 and S2B (`scripts/00`-`21`, run in five
stages with `run_stage1.R` ... `run_stage5.R`; one R Markdown notebook per main
figure in `notebooks/`). The scripts read the same `04_input/` tables, write to
`R_reproduction/output/` and `R_reproduction/panels/` (not tracked), and
`scripts/90`-`94` compare each stage with the Python tables kept in
`R_reproduction/reference_python/`. See `R_reproduction/README_R.md`.

---

## 8. Citation

Please cite the manuscript when using this code or the input tables.
Third-party resources: QIIME 2, DADA2, PICRUSt2 (Douglas et al. 2020),
MetaCyc, KEGG Orthology and BRITE, SparCC (Friedman & Alm 2012), SPIEC-EASI
(Kurtz et al. 2015), StARS (Liu et al. 2010), LEfSe (Segata et al. 2011).
