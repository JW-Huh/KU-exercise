"""p100_supp_table_S7_predicted_function.py — Supplementary Table S7 for the Figure 6 of 2026-11-11 (tables of p97).
Writes PAPER/07_tables/Supplementary_Table_S7_predicted_function_v8.xlsx; it replaces the S7* sheets of Supplementary_Tables.xlsx
(S7_PICRUSt2_pathways ... S7g_stratified_K01847_genus), which describe the earlier propionate-centred figure."""
from p00_setup import *
rd = lambda n: pd.read_csv(f'{OUT}/97_{n}.tsv', sep='\t')
SHEETS = [
 ('S7a_pathways', rd('tests_pathway'), 'MetaCyc pathways (304 tested): all tests'),
 ('S7b_EC', rd('tests_EC'), 'EC numbers (1,279 tested): all tests'),
 ('S7c_KO', rd('tests_KO'), 'KEGG orthologs (3,157 tested): all tests'),
 ('S7d_genus', rd('tests_Genus'), 'Genera (157; CLR): the same tests'),
 ('S7e_species', rd('tests_Species'), 'Species (215; CLR): the same tests'),
 ('S7f_counts', rd('summary_counts'), 'Features passing per level and contrast (Fig. 6B, Supplementary Fig. S14C)'),
 ('S7g_PERMANOVA', rd('permanova_change_profiles'), 'PERMANOVA of the change profiles (Euclidean distance between the women; 9,999 permutations)'),
 ('S7h_MetaCyc_class_abundance', rd('category_abundance_pathway_class'), 'MetaCyc classes: summed abundance tested like a single feature (Fig. 6C)'),
 ('S7i_MetaCyc_class_enrich', rd('category_enrichment_pathway_class'), 'MetaCyc classes: enrichment of small P values against 10,000 size-matched random sets'),
 ('S7j_KEGG_class_abundance', rd('category_abundance_KO_B'), 'KEGG orthologs by KEGG BRITE class: summed abundance'),
 ('S7k_KEGG_class_enrich', rd('category_enrichment_KO_B'), 'KEGG orthologs by KEGG BRITE class: enrichment'),
 ('S7l_KEGG_map_abundance', rd('category_abundance_KO_C'), 'KEGG orthologs by KEGG pathway map: summed abundance'),
 ('S7m_KEGG_map_enrich', rd('category_enrichment_KO_C'), 'KEGG orthologs by KEGG pathway map: enrichment'),
 ('S7n_EC_class', pd.concat([rd('category_abundance_EC_B').assign(set='EC by KEGG class'), rd('category_abundance_EC_class').assign(set='EC class')]), 'EC numbers by KEGG class and by enzyme class: summed abundance'),
 ('S7o_propionate_routes', rd('propionate_route_tests'), 'Propionate routes at pathway, ortholog and EC level (Supplementary Fig. S14E)'),
 ('S7p_P108_models', rd('P108_sensitivity_grid'), 'P108-PWY under alternative models (Supplementary Fig. S14F)'),
 ('S7q_P108_participants', rd('P108_subject_values'), 'P108-PWY per participant (Fig. 6E)'),
 ('S7r_MetaCyc_classes', rd('metacyc_classes'), 'Assignment of the MetaCyc pathways to classes (rules in p97_picrust_contrasts.py)'),
 # added 2026-11-12 (p103): the number of nominal features against the label-randomisation null, and how the ANCOVA estimates relate to the baseline differences
 ('S7s_nominal_counts', pd.read_csv(f'{OUT}/103_global_counts.tsv', sep='\t'), 'KEGG orthologs and EC numbers with nominal P < 0.05 / 0.01 per contrast for four statistics (baseline, week 12, change, ANCOVA), against 2,000 permutations of the arm labels (Supplementary Fig. S14H)'),
 ('S7t_ANCOVA_vs_baseline', pd.read_csv(f'{OUT}/103_ancova_decomposition.tsv', sep='\t'), 'Relation of the ANCOVA estimates to the baseline differences and to the differences of the changes, per contrast'),
]
COLS = [('est_<c>, lo_<c>, hi_<c>, P_<c>, q_<c>, t_<c>', 'baseline-adjusted ANCOVA (week 12 ~ baseline + arm): estimate, 95% CI, P, BH q across the features of the level, t'),
        ('dD_<c>, dDlo_<c>, dDhi_<c>, PdD_<c>', 'difference of the mean change (week 12 − baseline) between the two arms, 95% CI, t-test P'),
        ('Pmwu_<c>, qmwu_<c>', 'Mann–Whitney test of the changes between the two arms, BH q'),
        ('base_median_<arm>, meanD_<arm>, medianD_<arm>, Pwsr_<arm>, qwsr_<arm>', 'baseline median, mean and median change within the arm, paired Wilcoxon P and BH q'),
        ('Pkw_baseline', 'Kruskal–Wallis test of the three arms at baseline'),
        ('<c>', 'Ex_vs_C (exercise − control), MICT_vs_C, HIIT_vs_C, HIIT_vs_MICT (HIIT − MICT)'),
        ('units', 'PICRUSt2 features: log2(CPM + 1); taxa: CLR'),
        ('S7s: statistic, observed, up, down, expected_independent, null_median, null_q025, null_q975, P_randomisation', 'two-sample t of the baseline values, of the week-12 values and of the changes, and the ANCOVA t; number of features below alpha (first-named arm higher / lower); alpha x features; median and central 95% of that number over 2,000 permutations of the arm labels; (1 + permutations with at least the observed number) / 2,001'),
        ('S7t: median_slope_week12_on_baseline, r_*, nominal_*', 'median regression slope of week 12 on baseline over the features; correlations between the ANCOVA estimate, the baseline difference and the difference of the mean changes over the features; of the features with ANCOVA P < 0.05, the share with the sign of the baseline difference and the numbers also nominal at baseline / in the changes'),
        ('score, null_mean, Z, P_enrich, q_enrich, mean_t', 'enrichment: mean empirical CDF of the member P values over the thresholds 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50; mean of 10,000 random sets of the same size; Z; empirical P; BH q across categories; mean t of the members')]
path = f'{PAPER}/07_tables/Supplementary_Table_S7_predicted_function_v8.xlsx'
with pd.ExcelWriter(path, engine='xlsxwriter') as xw:
    R = pd.DataFrame([dict(sheet=n, rows=len(d), content=t) for n, d, t in SHEETS]); R.to_excel(xw, sheet_name='README', index=False, startrow=1)
    ws = xw.sheets['README']; ws.write(0, 0, 'Supplementary Table S7. Predicted function (PICRUSt2) and taxa under the four contrasts'); ws.set_column(0, 0, 30); ws.set_column(2, 2, 110)
    pd.DataFrame(COLS, columns=['columns', 'meaning']).to_excel(xw, sheet_name='README', index=False, startrow=len(R) + 4); ws.set_column(1, 1, 12)
    for n, d, t in SHEETS:
        d.to_excel(xw, sheet_name=n, index=False); xw.sheets[n].freeze_panes(1, 1); xw.sheets[n].set_column(0, 0, 28)
print('written', path, [(n, len(d)) for n, d, _ in SHEETS])
