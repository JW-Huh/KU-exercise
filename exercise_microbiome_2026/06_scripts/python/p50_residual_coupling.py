"""p50_residual_coupling.py — PI question 2026-10-20: write Δphenotype = exercise + Δmicrobe + ε1 and Δmicrobe = exercise + Δphenotype + ε2;
is there still microbe–phenotype coupling once the exercise term is in the model?

The two reciprocal equations are not separately identified with two time points and one exogenous variable (exercise enters both; nothing
distinguishes b in the first from d in the second), so the direction cannot be estimated.  What IS estimable is the single quantity both
equations share: the association between the two residuals after exercise is removed from each — the partial correlation of the changes
given the exercise term.  This script computes it on the Spearman scale (ranks residualised on the covariates, as p41's Δρ) in four forms:
  rho_ex        exercisers (n 28) | age, baseline BMI                        — the Δρ already in Fig. 4 (exercise = constant, nothing removed)
  rho_ex_arm    exercisers | age, BMI, arm (HIIT vs MICT)                    — removes the arm-mean response of each variable
  rho_43_arm    all 43 | age, BMI, arm (Control / MICT / HIIT)               — removes each arm's mean response; controls add women without a shift
  rho_ex_dose   exercisers | age, BMI, arm, ΔVO2peak                        — removes an INDIVIDUAL training-response proxy as well (the
                                                                               'exercise term' varying within arm); skipped when y is VO2peak
  rho_ctrl      controls (n 15) | age, BMI                                    — coupling where there is no exercise at all
  P_diff        Fisher-z test of rho_ex_arm against rho_ctrl                  — is the coupling exercise-specific?
Output: 05_output/50_residual_coupling.tsv (all screened pairs) and a printed table for the Figure 4 pairs."""
import os, sys, pickle
from p00_setup import *
import p41_concordance_v4 as C
from scipy import stats

D = C.D; subj = D['subj']; IDS = list(subj.index); GRP = subj.Group.loc[IDS].values; TAXA, VARS = C.TAXA, C.VARS
W = list(C.W); CT = [i for i in IDS if subj.Group[i] == 'Control']
age_all = subj.Age.loc[IDS].values.astype(float); bmi_all = D['before'].BMI.loc[IDS].values.astype(float)

def tdelta_all(level, taxon):
    Cm = D['clr'][level]; cnt = D['counts'][level]; d = Cm.loc[['A' + i for i in IDS], taxon].values - Cm.loc[['B' + i for i in IDS], taxon].values
    d[(cnt.loc[taxon, ['A' + i for i in IDS]].values == 0) & (cnt.loc[taxon, ['B' + i for i in IDS]].values == 0)] = 0.0; return d
DX = np.column_stack([tdelta_all(r.level, r.taxon) for _, r in TAXA.iterrows()]); YD = D['delta'].loc[IDS, VARS].values.astype(float)
ex = np.isin(GRP, ['MICT', 'HIIT']); ct = GRP == 'Control'; hiit = (GRP == 'HIIT').astype(float); mict = (GRP == 'MICT').astype(float)
dvo2 = D['delta'].loc[IDS, 'VO2peak'].values.astype(float)

def block(mask, Z):
    return partial_spearman_block(DX[mask], YD[mask], Z[mask])

R_ex, P_ex, N_ex = block(ex, np.column_stack([age_all, bmi_all]))
R_exa, P_exa, _ = block(ex, np.column_stack([age_all, bmi_all, hiit]))
R_43, P_43, N_43 = block(np.ones(43, bool), np.column_stack([age_all, bmi_all, mict, hiit]))
R_dose, P_dose, N_dose = block(ex, np.column_stack([age_all, bmi_all, hiit, dvo2]))
jv = VARS.index('VO2peak'); R_dose[:, jv] = np.nan; P_dose[:, jv] = np.nan
R_ct, P_ct, N_ct = block(ct, np.column_stack([age_all, bmi_all]))

def fisher_diff(r1, n1, r2, n2, k1=3, k2=2):
    z1, z2 = np.arctanh(np.clip(r1, -0.999, 0.999)), np.arctanh(np.clip(r2, -0.999, 0.999)); se = np.sqrt(1 / (n1 - 3 - k1) + 1 / (n2 - 3 - k2))
    return 2 * stats.norm.sf(np.abs(z1 - z2) / se)
P_diff = fisher_diff(R_exa, N_ex, R_ct, N_ct)

rows = []
for t in range(DX.shape[1]):
    for j, v in enumerate(VARS):
        rows.append(dict(level=TAXA.level[t], taxon=TAXA.taxon[t], variable=v, n_ex=N_ex[t, j], rho_ex=R_ex[t, j], P_ex=P_ex[t, j], rho_ex_arm=R_exa[t, j], P_ex_arm=P_exa[t, j],
                         rho_43_arm=R_43[t, j], P_43_arm=P_43[t, j], rho_ex_dose=R_dose[t, j], P_ex_dose=P_dose[t, j], n_ctrl=N_ct[t, j], rho_ctrl=R_ct[t, j], P_ctrl=P_ct[t, j], P_diff_ex_vs_ctrl=P_diff[t, j]))
T = pd.DataFrame(rows); write_table(T, '50_residual_coupling')

FEAT = [('Ruthenibacterium lactatiformans', 'Insulin'), ('Lachnospira eligens', 'Monocyte'), ('Lachnospira', 'Glucose'), ('Lachnospira eligens', 'Glucose'), ('Faecalibacterium prausnitzii_C_71358', 'LDL'),
        ('Faecalibacterium prausnitzii_C_71358', 'HDL'), ('Blautia_A_141781 obeum', 'TC'), ('Acetatifactor', 'Body_fat_mass'), ('Klebsiella_724518', 'FMD'), ('Alistipes_A_871404', 'Platelet'),
        ('Bacteroides_H caccae', 'TNF_alpha'), ('Mediterraneibacter_A_155507 torques', 'Insulin'), ('Haemophilus_D_735815', 'Insulin'), ('Lachnospira', 'Monocyte'), ('Blautia_A_141781 obeum', 'Weight'),
        ('Parabacteroides_B_862066 merdae', 'Monocyte'), ('Ruminococcus_E', 'FMD'), ('Lachnospira eligens', 'FMD')]
if __name__ == '__main__':
    pd.set_option('display.width', 260)
    F = pd.concat([T[(T.taxon == t) & (T.variable == v)] for t, v in FEAT])
    print(F[['taxon', 'variable', 'rho_ex', 'P_ex', 'rho_ex_arm', 'P_ex_arm', 'rho_43_arm', 'P_43_arm', 'rho_ex_dose', 'P_ex_dose', 'rho_ctrl', 'P_ctrl', 'P_diff_ex_vs_ctrl']].round(3).to_string(index=False))
    A = T.dropna(subset=['rho_ex'])
    print('pairs:', len(A), ' P_ex<0.05:', int((A.P_ex < 0.05).sum()), ' P_ex_arm<0.05:', int((A.P_ex_arm < 0.05).sum()), ' P_43_arm<0.05:', int((A.P_43_arm < 0.05).sum()), ' P_ex_dose<0.05:', int((A.P_ex_dose < 0.05).sum()), ' P_ctrl<0.05:', int((A.P_ctrl < 0.05).sum()))
