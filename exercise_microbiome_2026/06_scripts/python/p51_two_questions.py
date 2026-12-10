"""p51_two_questions.py — draft v5 (PI, 2026-10-20): every taxon–phenotype pair answered on two separate questions.

  Q2  exercise-driven co-movement (the intervention question; exercisers, n = 28)
        C_w         magnitude-weighted sign agreement of the paired changes, sign-flip P (p41)
        rho_ex      partial Spearman of Δx and Δy given age, baseline BMI and arm (HIIT vs MICT)   [= p50 rho_ex_arm; arm added so that the
                    statistic is the residual association of the PI's model Δy = exercise + Δx + ε]
        P_perm      within-arm permutation P of C_w (p49; supplement: 'beyond the arm-level shift')
        consensus   C_w P < 0.05 and rho_ex P < 0.05, same sign
  Q1  association that does not need exercise as the common cause
        rho_ctrl    Δ–Δ partial Spearman in the 15 controls given age, BMI       (spontaneous co-fluctuation over 12 weeks, no intervention)
        rho_43      Δ–Δ partial Spearman in all 43 given age, BMI, arm           (the PI's model on the whole cohort: association conditional on exercise)
        rho_base    cross-sectional partial Spearman of baseline CLR and baseline value in the 43 women given age, BMI (before any intervention)
        edge        taxon–phenotype edge in the sparse conditional-independence graph of the 43 changes with the arm indicators as nodes (p52)
        P_diff      Fisher-z test of rho_ex against rho_ctrl: is the within-woman coupling exercise-specific?
  Visual clarity (for choosing scatter panels): clarity = min(|C_w|, LOO-min |rho_ex|), the leave-one-woman-out minimum of the partial Spearman —
        a pair is 'clear' when the arrows agree AND no single woman carries the rank correlation.
Outputs: 05_output/51_two_questions.tsv (all 7,059 pairs; the statistics above), 51_two_questions_consensus.tsv (Q2 consensus pairs with Q1 columns)."""
import os, sys, pickle
from p00_setup import *
import p41_concordance_v4 as C
from scipy import stats

D = C.D; subj = D['subj']; IDS = list(subj.index); GRP = subj.Group.loc[IDS].values; TAXA, VARS = C.TAXA, C.VARS
age_all = subj.Age.loc[IDS].values.astype(float); bmi_all = D['before'].BMI.loc[IDS].values.astype(float)
ex = np.isin(GRP, ['MICT', 'HIIT']); ct = GRP == 'Control'; hiit = (GRP == 'HIIT').astype(float); mict = (GRP == 'MICT').astype(float)
R = pickle.load(open(f'{OUT}/_conc41.pkl', 'rb')); T41 = R['T'].set_index(['level', 'taxon', 'variable'])
PERM = pd.read_csv(f'{OUT}/49_cw_permutation.tsv', sep='\t').set_index(['level', 'taxon', 'variable'])

def tdelta_all(level, taxon):
    Cm = D['clr'][level]; cnt = D['counts'][level]; d = Cm.loc[['A' + i for i in IDS], taxon].values - Cm.loc[['B' + i for i in IDS], taxon].values
    d[(cnt.loc[taxon, ['A' + i for i in IDS]].values == 0) & (cnt.loc[taxon, ['B' + i for i in IDS]].values == 0)] = 0.0; return d
DX = np.column_stack([tdelta_all(r.level, r.taxon) for _, r in TAXA.iterrows()]); YD = D['delta'].loc[IDS, VARS].values.astype(float)
XB = np.column_stack([D['clr'][r.level].loc[['B' + i for i in IDS], r.taxon].values for _, r in TAXA.iterrows()]); YB = D['before'].loc[IDS, VARS].values.astype(float)

def block(X, Y, mask, Z): return partial_spearman_block(X[mask], Y[mask], Z[mask])
R_ex, P_ex, N_ex = block(DX, YD, ex, np.column_stack([age_all, bmi_all, hiit]))
R_ct, P_ct, N_ct = block(DX, YD, ct, np.column_stack([age_all, bmi_all]))
R_43, P_43, N_43 = block(DX, YD, np.ones(43, bool), np.column_stack([age_all, bmi_all, mict, hiit]))
R_b, P_b, N_b = block(XB, YB, np.ones(43, bool), np.column_stack([age_all, bmi_all]))
def fisher_diff(r1, n1, r2, n2, k1=3, k2=2):
    z1, z2 = np.arctanh(np.clip(r1, -0.999, 0.999)), np.arctanh(np.clip(r2, -0.999, 0.999)); se = np.sqrt(1 / np.maximum(n1 - 3 - k1, 1) + 1 / np.maximum(n2 - 3 - k2, 1))
    return 2 * stats.norm.sf(np.abs(z1 - z2) / se)
P_diff = fisher_diff(R_ex, N_ex, R_ct, N_ct)

def loo_min_rho(t, j):
    """leave-one-woman-out minimum |partial Spearman| among exercisers (sign kept)."""
    idx = np.where(ex & np.isfinite(YD[:, j]))[0]; Z = np.column_stack([age_all, bmi_all, hiit]); best = None
    for drop in idx:
        m = np.array([i for i in idx if i != drop]); r, p, n = partial_spearman_block(DX[m][:, [t]], YD[m][:, [j]], Z[m]); r = float(r[0, 0])
        if best is None or abs(r) < abs(best): best = r
    return best

rows = []
for t in range(DX.shape[1]):
    for j, v in enumerate(VARS):
        k = (TAXA.level[t], TAXA.taxon[t], v); a = T41.loc[k]; q = PERM.loc[k]
        rows.append(dict(level=k[0], taxon=k[1], variable=v, label=a.label, domain=a.domain, mean_rel_pct=a.mean_rel_pct, n_used=a.n_used, n_same=a.n_same, A=a.A, P_A=a.P_A, C_w=a.C_w, P_C=a.P_C,
                         E0=q.E0, P_perm=q.P_perm if q.perm_assessable else np.nan, rho_ex=R_ex[t, j], P_ex=P_ex[t, j], n_ex=N_ex[t, j],
                         rho_ctrl=R_ct[t, j], P_ctrl=P_ct[t, j], n_ctrl=N_ct[t, j], rho_43=R_43[t, j], P_43=P_43[t, j], rho_base=R_b[t, j], P_base=P_b[t, j], P_diff=P_diff[t, j], assessable=a.assessable))
T = pd.DataFrame(rows)
T['consensus'] = T.assessable & (T.P_C < 0.05) & (T.P_ex < 0.05) & (np.sign(T.C_w) == np.sign(T.rho_ex))
T['q1_ctrl'] = (T.P_ctrl < 0.05) & (np.sign(T.rho_ctrl) == np.sign(T.rho_ex)); T['q1_base'] = (T.P_base < 0.05) & (np.sign(T.rho_base) == np.sign(T.rho_ex)); T['q1_43'] = (T.P_43 < 0.05) & (np.sign(T.rho_43) == np.sign(T.rho_ex))
T['exercise_specific'] = T.consensus & (T.P_diff < 0.05)
# visual clarity for the Q2 consensus pairs and for every pair with P_ctrl < 0.05 (the Q1 candidates)
T['rho_ex_loo'] = np.nan
sel = T.index[T.consensus | ((T.P_ctrl < 0.05) & T.assessable)]
tix = {(a, b): i for i, (a, b) in enumerate(zip(TAXA.level, TAXA.taxon))}
for i in sel: T.loc[i, 'rho_ex_loo'] = loo_min_rho(tix[(T.level[i], T.taxon[i])], VARS.index(T.variable[i]))
T['clarity'] = np.minimum(T.C_w.abs(), T.rho_ex_loo.abs()).where(np.sign(T.C_w) == np.sign(T.rho_ex_loo))
write_table(T, '51_two_questions')
CONS = T[T.consensus].sort_values('clarity', ascending=False); write_table(CONS, '51_two_questions_consensus')

if __name__ == '__main__':
    pd.set_option('display.width', 280)
    A = T[T.assessable]
    print(f'assessable {len(A)}; Q2 consensus {int(A.consensus.sum())}; of these: ctrl same-sign P<0.05 {int((A.consensus & A.q1_ctrl).sum())}, baseline same-sign P<0.05 {int((A.consensus & A.q1_base).sum())}, 43|arm P<0.05 {int((A.consensus & A.q1_43).sum())}, exercise-specific (P_diff<0.05) {int(A.exercise_specific.sum())}')
    print(f'Q1 alone: P_ctrl<0.05 {int((A.P_ctrl < 0.05).sum())} (expected ~{0.05 * A.P_ctrl.notna().sum():.0f}); P_base<0.05 {int((A.P_base < 0.05).sum())}; both ctrl and baseline same sign {int(((A.P_ctrl < 0.05) & (A.P_base < 0.05) & (np.sign(A.rho_ctrl) == np.sign(A.rho_base))).sum())}')
    cols = ['taxon', 'variable', 'n_used', 'C_w', 'P_C', 'rho_ex', 'P_ex', 'rho_ex_loo', 'clarity', 'rho_ctrl', 'P_ctrl', 'rho_base', 'P_base', 'rho_43', 'P_43', 'P_diff']
    print('--- Q2 consensus pairs ranked by visual clarity'); print(CONS[cols].round(3).head(40).to_string(index=False))
    Q1 = A[(A.P_ctrl < 0.05) & (A.P_base < 0.05) & (np.sign(A.rho_ctrl) == np.sign(A.rho_base))].sort_values('P_ctrl')
    print('--- Q1: control Δ–Δ and baseline cross-section agree (P<0.05 both, same sign)'); print(Q1[cols].round(3).head(40).to_string(index=False))
