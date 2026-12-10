"""p41d_arm_adjusted_delta.py — draft v5: Δρ becomes the partial Spearman of the changes given age, baseline BMI AND training arm (HIIT vs MICT).

Why: the PI's model Δy = exercise + Δx + ε makes the exercise term explicit; within the exercisers that term is the arm-level response, so the
residual association of the model is the partial correlation given arm.  (Age and BMI stay as before.)  C_w is unchanged.
What this script does: recomputes rho_delta / P_delta for all 7,059 pairs in 05_output/_conc41.pkl (backup _conc41_v4_ageBMI.pkl), the
derived columns (q_delta, rank_delta, rank_consensus, same_sign, consensus, selected), the Δρ column of the within-arm calibration (100
permuted tables, same permutation scheme and seed stream as p41), and rewrites 41_screen_pairs.tsv / 41_screen_selected.tsv /
41_screen_calibration.tsv.  Downstream scripts (p41b, p45/p46, p48, p49, p51) read the pickle or use the same covariates."""
import os, sys, pickle, shutil
from p00_setup import *
import p41_concordance_v4 as C

PK = f'{OUT}/_conc41.pkl'; BK = f'{OUT}/_conc41_v4_ageBMI.pkl'
if not os.path.exists(BK): shutil.copy2(PK, BK)
R = pickle.load(open(BK, 'rb')); T = R['T'].copy(); CAL = R['CAL'].copy()
DX, YD, ZY, ST, age, bmi, VARS, TAXA = C.DX, C.YD, C.ZY, C.ST, C.age, C.bmi, C.VARS, C.TAXA; n = len(ST)
hiit = (ST == 'HIIT').astype(float); Z = np.column_stack([age, bmi, hiit])
RD, PD, _ = partial_spearman_block(DX, YD, Z)
tix = {(a, b): i for i, (a, b) in enumerate(zip(TAXA.level, TAXA.taxon))}; vix = {v: j for j, v in enumerate(VARS)}
ti = np.array([tix[(a, b)] for a, b in zip(T.level, T.taxon)]); vj = np.array([vix[v] for v in T.variable])
T['rho_delta_ageBMI'] = T.rho_delta; T['P_delta_ageBMI'] = T.P_delta
T['rho_delta'] = RD[ti, vj]; T['P_delta'] = PD[ti, vj]
T['q_delta'] = bh(T.P_delta)
T['rank_delta'] = T.P_delta.rank(method='min', na_option='bottom'); T['rank_consensus'] = T[['rank_C', 'rank_delta']].max(1)
T['same_sign'] = np.sign(T.C_w) == np.sign(T.rho_delta); T['consensus'] = (T.P_C < C.SEL_P) & (T.P_delta < C.SEL_P) & T.same_sign
T['selected'] = (T.P_C < C.SEL_P) | (T.P_delta < C.SEL_P)
# calibration: Δρ P < 0.05 count in the within-arm permuted tables (C_w / A columns unchanged)
rng = np.random.default_rng(C.SEED + 41); d005 = [int(np.nansum(PD < C.SEL_P))]
for b in range(1, C.R_NULL + 1):
    p = np.empty(n, int)
    for s_ in np.unique(ST):
        pos = np.where(ST == s_)[0]; p[pos] = rng.permutation(pos)
    _, Pr, _ = partial_spearman_block(DX, YD[p], Z); d005.append(int(np.nansum(Pr < C.SEL_P)))
    if b % 25 == 0: print(f'  null {b}/{C.R_NULL}', flush=True)
CAL['delta_005_ageBMI'] = CAL.delta_005; CAL['delta_005'] = d005
R.update(T=T, CAL=CAL, SEL=T[T.selected].sort_values('rank_consensus').reset_index(drop=True), delta_covariates='age, baseline BMI, arm (HIIT vs MICT)')
pickle.dump(R, open(PK, 'wb'))
write_table(T.sort_values('rank_consensus'), '41_screen_pairs'); write_table(R['SEL'], '41_screen_selected'); write_table(CAL, '41_screen_calibration')
A_ = T[T.assessable]; O, N = CAL.iloc[0], CAL.iloc[1:]
print(f'Δρ (age, BMI, arm): P < 0.05 {int((A_.P_delta < 0.05).sum())} (age, BMI only: {int((A_.P_delta_ageBMI < 0.05).sum())}); consensus {int(T.consensus.sum())}; smallest q_delta {T.q_delta.min():.3f}')
print(f'calibration Δρ: observed {O.delta_005} | null mean {N.delta_005.mean():.1f}, 95th {N.delta_005.quantile(0.95):.0f}')
print(f'rho change |Δ| median {np.nanmedian(np.abs(T.rho_delta - T.rho_delta_ageBMI)):.3f}, max {np.nanmax(np.abs(T.rho_delta - T.rho_delta_ageBMI)):.3f}')
