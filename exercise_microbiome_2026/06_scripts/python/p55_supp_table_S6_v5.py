"""p55_supp_table_S6_v5.py — Supplementary Table S6 for draft v5 (taxon–phenotype coupling: the two questions), one workbook.

The v2 workbook 07_tables/Supplementary_Tables.xlsx still carries the diagonal-rule S6 sheets of draft 2; the main text has referred to v4/v5 results
since draft 3.  This script writes 07_tables/Supplementary_Table_S6_v5.xlsx with the sheets the v5 text cites (S6a–S6l) from the result tables in
05_output, plus a README sheet.  Nothing is typed by hand; the two improvement-score sheets (S6k, S6l) are copied from the v2 workbook because that
analysis is unchanged (Supplementary Methods S5.6, last paragraph)."""
import os, pickle
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = f'{ROOT}/05_output'; PAPER = os.environ.get('EXMB_PAPER', os.path.join(ROOT, '_paper')); TAB = f'{PAPER}/07_tables'
rd = lambda n: pd.read_csv(f'{OUT}/{n}.tsv', sep='\t')
KEY = ['level', 'taxon', 'variable']
Q = rd('51_two_questions'); CI = rd('52_ci_pair_stability').rename(columns=dict(edge='ci_edge', theta='ci_theta', beta='ci_beta', theta_max_path='ci_theta_max_path'))
T = pickle.load(open(f'{OUT}/_conc41.pkl', 'rb'))['T'][KEY + ['q_C', 'q_delta', 'rank_consensus', 'rho_delta_ageBMI', 'P_delta_ageBMI']]
V = rd('53_visual_clarity')[KEY + ['rho_ex_loo', 'clarity_gm', 'gallery_eligible']] if 'gallery_eligible' in rd('53_visual_clarity').columns else rd('53_visual_clarity')[KEY + ['rho_ex_loo', 'clarity_gm']]
A = Q.merge(CI, on=KEY, how='left').merge(T, on=KEY, how='left')
A = A.rename(columns=dict(P_C='P_C_signflip', E0='E0_perm', rho_ex='rho_delta_ex', P_ex='P_delta_ex', n_ex='n_ex', rho_ctrl='rho_delta_ctrl', P_ctrl='P_delta_ctrl', rho_43='rho_delta_all43_arm', P_43='P_delta_all43_arm',
                          rho_base='rho_baseline_cross', P_base='P_baseline_cross', P_diff='P_ex_vs_ctrl_fisher', clarity='clarity_min'))
order = KEY + ['label', 'domain', 'mean_rel_pct', 'n_used', 'n_same', 'A', 'P_A', 'C_w', 'P_C_signflip', 'q_C', 'E0_perm', 'P_perm', 'rho_delta_ex', 'P_delta_ex', 'q_delta', 'n_ex', 'rho_delta_ageBMI', 'P_delta_ageBMI', 'rank_consensus',
                'assessable', 'consensus', 'rho_delta_ctrl', 'P_delta_ctrl', 'n_ctrl', 'rho_baseline_cross', 'P_baseline_cross', 'rho_delta_all43_arm', 'P_delta_all43_arm', 'P_ex_vs_ctrl_fisher', 'exercise_specific',
                'q1_ctrl', 'q1_base', 'q1_43', 'ci_edge', 'ci_theta', 'ci_beta', 'ci_theta_max_path', 'rho_ex_loo', 'clarity_min']
A = A[[c for c in order if c in A.columns]].sort_values(['consensus', 'rank_consensus'], ascending=[False, True])
B = A[A.consensus].merge(V, on=KEY, how='left').sort_values('rank_consensus')
INS = rd('46_insulin_adjustments')
def lipid_rows():
    """F. prausnitzii with ΔLDL and ΔHDL, each adjusted for the other lipid (partial Spearman | age, BMI, arm, Δother lipid), and the two lipid changes against each other."""
    import p41_concordance_v4 as C, p45_pi_feedback_1019 as P
    from scipy import stats
    D = C.D; W = P.W; Z0 = np.column_stack([P.age, P.bmi, P.arm]); fp = P.tdelta('Species', 'Faecalibacterium prausnitzii_C_71358')
    dl = D['delta'].loc[W, 'LDL'].values.astype(float); dh = D['delta'].loc[W, 'HDL'].values.astype(float); rows = []
    for v, dy, other, od in [('LDL', dl, 'HDL', dh), ('HDL', dh, 'LDL', dl)]:
        r0, p0, n0 = P.prho(fp, dy, Z0); rows.append(dict(species=f'F. prausnitzii – Δ{v}', adjustment='age, BMI, arm', rho=r0, P=p0, n=n0))
        r1, p1, n1 = P.prho(fp, dy, np.column_stack([Z0, od])); rows.append(dict(species=f'F. prausnitzii – Δ{v}', adjustment=f'age, BMI, arm, Δ{other}', rho=r1, P=p1, n=n1))
    ids = list(D['subj'].index); a_, b_ = D['delta'].loc[ids, 'LDL'].astype(float), D['delta'].loc[ids, 'HDL'].astype(float); m = np.isfinite(a_) & np.isfinite(b_)
    r, p = stats.spearmanr(a_[m], b_[m]); rows.append(dict(species='ΔLDL vs ΔHDL, all participants', adjustment='Spearman', rho=r, P=p, n=int(m.sum()))); return pd.DataFrame(rows)
LIP = lipid_rows()
BODY = A[A.consensus & A.variable.isin(['Body_fat_mass', 'Body_fat_pct', 'Weight', 'BMI', 'Waist_circumference', 'Muscle_mass', 'Skeletal_muscle_mass'])].sort_values(['variable', 'rank_consensus'])
PA = rd('45_lowprev_groups'); PA = PA.sort_values('P_cleared_vs_never'); PS = rd('45_lowprev_screen').sort_values('P_C')
E = rd('52_ci_edges_43').sort_values('theta', ascending=False); AR = rd('52_ci_arm_edges'); SP = rd('52_ci_stars_path')
PERM = rd('49_cw_permutation'); CAL = rd('41_screen_calibration'); RC = rd('50_residual_coupling')
old = pd.ExcelFile(f'{TAB}/Supplementary_Tables.xlsx'); S6K = old.parse('S6d_high_improver_thresholds'); S6L = old.parse('S6e_improvement_score_taxa')
README = pd.DataFrame([
    ('S6a_screen_two_questions', 'All 7,059 taxon × variable pairs among the 28 exercisers (181 named taxa × 39 variables). Question 1 (under training): n_used/n_same, A (unweighted agreement), C_w with sign-flip P and BH q, E0_perm and P_perm (within-arm permutation), rho_delta_ex/P_delta_ex (partial Spearman of the changes | age, baseline BMI, arm; rho_delta_ageBMI is the draft-4 version without arm), consensus (both P < 0.05, same sign). Question 2 (without exercise): rho_delta_ctrl (15 controls | age, BMI), rho_baseline_cross (43 women, baseline | age, BMI), rho_delta_all43_arm (43 women | age, BMI, MICT, HIIT), P_ex_vs_ctrl_fisher (Fisher z), exercise_specific (P < 0.05), ci_edge/ci_theta/ci_beta (conditional-independence graph with arm nodes: edge at the StARS penalty, edge stability, symmetrised coefficient), rho_ex_loo (smallest |Δρ| leaving one exerciser out), clarity_min.'),
    ('S6b_concordant_pairs', 'The 91 concordant pairs of Fig. 4A with the Question-2 estimates, the edge stability and the visual-clarity criterion (clarity_gm = sqrt(|C_w| × |LOO rho|); gallery_eligible = n_used ≥ 18).'),
    ('S6c_insulin_and_lipid_adjust', 'Partial Spearman correlations of the three insulin-linked taxa with Δinsulin, each additionally adjusted for the change in the other taxa (Fig. 4B a, Supplementary Fig. S10); and of F. prausnitzii with ΔLDL and ΔHDL, each adjusted for the other lipid.'),
    ('S6d_body_composition', 'Concordant pairs involving body-composition variables (fat mass, body fat %, weight, BMI, waist, muscle mass).'),
    ('S6e_presence_absence', 'Taxa carried by 15–60% of the exercisers: change in each clinical variable by detection status (never, acquired, cleared, persistent), Mann–Whitney P cleared vs never-detected and the clearance coefficient in all 43 women (linear model on clearance, exercise, baseline value, BMI). balanced = ≥ 3 acquired and ≥ 3 cleared.'),
    ('S6e2_presence_absence_screen', 'The agreement screen (C_w, sign-flip P, BH q) over the same low-prevalence taxa, for reference: nothing beyond chance.'),
    ('S6f_CI_pair_stability', 'Conditional-independence graph of the 12-week changes in all 43 women (181 taxa + 39 variables + MICT + HIIT as nodes; SPIEC-EASI MB, OR rule; StARS 50 subsamples of 34, threshold 0.05): for every taxon–variable pair, edge at λ*, edge stability θ at λ*, symmetrised coefficient, and the maximum θ along the penalty path.'),
    ('S6f2_CI_edges_at_lambda', 'All edges selected at λ* (taxon–taxon, taxon–clinical, clinical–clinical, arm) with θ and coefficient.'),
    ('S6f3_CI_arm_edges', 'The two exercise nodes: θ and coefficient to every taxon and variable (edge = selected at λ*).'),
    ('S6f4_CI_StARS_path', 'Penalty path with the StARS instability and the chosen λ*.'),
    ('S6g_Cw_two_nulls', 'For every pair: C_w, sign-flip P, within-arm permutation P, E0 (mean permuted C_w), perm_assessable (≥ 3 women against the majority on both axes), shared_shift (smaller |mean Δ|/SD Δ of the pair), BH q of the permutation P (Supplementary Fig. S12).'),
    ('S6h_calibration', 'Number of pairs with C_w P < 0.05 (C_005), A P < 0.05 (A_005) and Δρ P < 0.05 (delta_005) in the observed clinical table and in 100 tables permuted as whole women within arm (delta_005_ageBMI = draft-4 covariates).'),
    ('S6i_visual_clarity', 'Visual-clarity ranking of the concordant pairs used to choose the Fig. 4B gallery (Supplementary Methods S5.6).'),
    ('S6j_selfimprover_controls (+ S6j2–S6j4)', 'Control women who improved on their own (Results 3.3 / Supplementary Fig. S17): copied unchanged from the v2 workbook so that every S6 citation resolves in this workbook.'),
    ('S6m_residual_coupling', 'Residual coupling of the reciprocal model for every pair: Δρ in exercisers with and without arm, in all 43 with arm, with ΔVO2peak as the exercise dose, and in controls; Fisher-z P exercisers vs controls.'),
    ('S6k_high_improver_thresholds', 'Composite-index improvement scores: two-component mixture vs single Gaussian (BIC) and the z ≥ 1 descriptive cut (copied from the v2 workbook; analysis unchanged).'),
    ('S6l_improvement_score_taxa', 'Spearman correlations of taxon change with the improvement scores (copied from the v2 workbook; analysis unchanged).')], columns=['sheet', 'content'])
path = f'{TAB}/Supplementary_Table_S6_v5.xlsx'
with pd.ExcelWriter(path, engine='openpyxl') as xw:
    README.to_excel(xw, sheet_name='README', index=False)
    A.to_excel(xw, sheet_name='S6a_screen_two_questions', index=False); B.to_excel(xw, sheet_name='S6b_concordant_pairs', index=False)
    C6 = INS.copy(); C6.insert(0, 'block', 'insulin')
    if LIP is not None: L6 = LIP.copy(); L6.insert(0, 'block', 'F. prausnitzii lipids'); C6 = pd.concat([C6, L6], ignore_index=True)
    C6.to_excel(xw, sheet_name='S6c_insulin_and_lipid_adjust', index=False); BODY.to_excel(xw, sheet_name='S6d_body_composition', index=False)
    PA.to_excel(xw, sheet_name='S6e_presence_absence', index=False); PS.to_excel(xw, sheet_name='S6e2_presence_absence_screen', index=False)
    rd('52_ci_pair_stability').sort_values('theta', ascending=False).to_excel(xw, sheet_name='S6f_CI_pair_stability', index=False); E.to_excel(xw, sheet_name='S6f2_CI_edges_at_lambda', index=False)
    AR.to_excel(xw, sheet_name='S6f3_CI_arm_edges', index=False); SP.to_excel(xw, sheet_name='S6f4_CI_StARS_path', index=False)
    PERM.sort_values('P_perm').to_excel(xw, sheet_name='S6g_Cw_two_nulls', index=False); CAL.to_excel(xw, sheet_name='S6h_calibration', index=False)
    V2 = rd('53_visual_clarity').sort_values('clarity_gm', ascending=False); V2.to_excel(xw, sheet_name='S6i_visual_clarity', index=False)
    [old.parse(sh).to_excel(xw, sheet_name=sh, index=False) for sh in old.sheet_names if sh.startswith('S6j')]; RC.to_excel(xw, sheet_name='S6m_residual_coupling', index=False); S6K.to_excel(xw, sheet_name='S6k_high_improver_thresholds', index=False); S6L.to_excel(xw, sheet_name='S6l_improvement_score_taxa', index=False)
print('written', path); print({s: n for s, n in [('S6a', len(A)), ('S6b', len(B)), ('S6c', len(C6)), ('S6d', len(BODY)), ('S6e', len(PA)), ('S6f', len(CI)), ('S6g', len(PERM)), ('S6i', len(V2))]})
