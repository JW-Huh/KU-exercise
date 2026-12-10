"""p114_sensitivity_tests.py — is a functional category more (or less) responsive than the average category?  (PI 2026-11-18, v9)

The sensitivity panels of v8 show, per category and contrast, the share of its KOs with ANCOVA P < 0.05 and, as a dashed line, the same share over
all categorised KOs.  This script puts a P value on the distance between the two.
  excess         = share of the category - share over all categorised features                       (percentage points)
  P_excess       two-sided label-randomisation test: the arm labels of the 43 women are permuted 2,000 times (the permutations of p103, seed 123),
                 every feature is tested again, and the excess is recomputed.  P = (1 + permutations with |excess - mean| >= observed) / 2,001.
                 Predicted features are correlated, so a plain Fisher / hypergeometric test would be far too optimistic; it is given for reference only.
  q_excess       Benjamini-Hochberg across the categories of a contrast
  up / down      the same for the members higher in the first-named arm and for those lower
Contrasts: Exercise vs control, MICT vs control, HIIT vs control, HIIT vs MICT, and the 2-df test of any difference among the three arms.
Data and category assignments are read from the v8 analysis folder; tables are written to v9/tables/sensitivity_tests_<KO|EC>.tsv."""
import os, pickle, sys
V9 = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); V8 = os.path.dirname(V9)   # repository layout: this folder sits inside the analysis root (was: sibling folder 'exercise_microbiome_v8')
sys.path.insert(0, os.path.join(V8, '06_scripts', 'python'))
from p00_setup import *
from scipy.stats import fisher_exact
N_PERM, SEED = 2000, 123; CONTRASTS = ['Ex_vs_C', 'MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']
P97 = pickle.load(open(f'{OUT}/_picrust97.pkl', 'rb')); LOGS, grp, B, A = P97['LOGS'], np.asarray(P97['grp']), P97['B'], P97['A']
K = pickle.load(open(f'{OUT}/_ko103.pkl', 'rb')); MEMB = {'KO': K['ASSIGN'].rename(columns={'KO': 'feature'})[['feature', 'upper_category', 'assigned_category']], 'EC': K['EM']}

def ancova_batch(Y, X, lab):
    n, F = Y.shape; out = {}
    def fit(G):
        p = 2 + G.shape[1]; Dm = np.empty((F, n, p)); Dm[:, :, 0] = 1.0; Dm[:, :, 1] = X.T; Dm[:, :, 2:] = G[None]
        inv = np.linalg.inv(Dm.transpose(0, 2, 1) @ Dm); be = (inv @ (Dm.transpose(0, 2, 1) @ Y.T[:, :, None]))[:, :, 0]; res = Y.T - (Dm @ be[:, :, None])[:, :, 0]; return be, inv, (res ** 2).sum(1) / (n - p), n - p, (res ** 2).sum(1)
    be, inv, s2, df, r1 = fit(np.column_stack([lab == 'MICT', lab == 'HIIT']).astype(float))
    out['MICT_vs_C'] = (be[:, 2] / np.sqrt(s2 * inv[:, 2, 2]), df); out['HIIT_vs_C'] = (be[:, 3] / np.sqrt(s2 * inv[:, 3, 3]), df)
    out['HIIT_vs_MICT'] = ((be[:, 3] - be[:, 2]) / np.sqrt(s2 * (inv[:, 2, 2] + inv[:, 3, 3] - 2 * inv[:, 2, 3])), df)
    be2, inv2, s22, df2, _ = fit((lab != 'Control').astype(float)[:, None]); out['Ex_vs_C'] = (be2[:, 2] / np.sqrt(s22 * inv2[:, 2, 2]), df2)
    D0 = np.empty((F, n, 2)); D0[:, :, 0] = 1.0; D0[:, :, 1] = X.T; b0 = np.linalg.solve(D0.transpose(0, 2, 1) @ D0, D0.transpose(0, 2, 1) @ Y.T[:, :, None]); r0 = ((Y.T - (D0 @ b0)[:, :, 0]) ** 2).sum(1)
    with np.errstate(divide='ignore', invalid='ignore'): Fs = np.nan_to_num(((r0 - r1) / 2) / (r1 / df))
    return out, stats.f.sf(Fs, 2, df)
def p_of(t, df): return 2 * stats.t.sf(np.abs(t), df)
def two_sided(obs, null): m = null.mean(); return (1 + int((np.abs(null - m) >= abs(obs - m) - 1e-12).sum())) / (len(null) + 1)

rng = np.random.default_rng(SEED); PERMS = [rng.permutation(len(grp)) for _ in range(N_PERM)]
for lv in ['KO', 'EC']:
    L = LOGS[lv]; Y, X = L[A].T.values, L[B].T.values; feats = list(L.index); pos = {f: i for i, f in enumerate(feats)}; F = len(feats)
    M = MEMB[lv][MEMB[lv].feature.isin(pos)].copy(); M['j'] = M.feature.map(pos); cats = [c for c in K['CAT_ORDER'] if (M.assigned_category == c).sum() >= 15]; uniq = np.sort(M.j.unique())
    W = np.zeros((len(cats), F), np.float32)
    for k, c in enumerate(cats): j = M[M.assigned_category == c].j.values; W[k, j] = 1.0 / len(j)
    obs, pom = ancova_batch(Y, X, grp); TN = {c: np.empty((N_PERM, F), np.float32) for c in CONTRASTS}; PN = np.empty((N_PERM, F), np.float32)
    for k, pm in enumerate(PERMS):
        o, po = ancova_batch(Y, X, grp[pm]); PN[k] = po
        for c in CONTRASTS: TN[c][k] = o[c][0]
    rows = []
    for c in CONTRASTS + ['three_arms']:
        if c == 'three_arms': masks = {'all': (pom < 0.05, PN < 0.05)}
        else:
            t, df = obs[c]; p, pn = p_of(t, df), p_of(TN[c], df); masks = {'all': (p < 0.05, pn < 0.05), 'up': ((p < 0.05) & (t > 0), (pn < 0.05) & (TN[c] > 0)), 'down': ((p < 0.05) & (t < 0), (pn < 0.05) & (TN[c] < 0))}
        res = {}
        for key, (so, sn) in masks.items():
            so = so.astype(np.float32); sn = sn.astype(np.float32); share = W @ so; ov = so[uniq].mean(); shn = sn @ W.T; ovn = sn[:, uniq].mean(1)
            res[key] = (100 * share, 100 * ov, [two_sided(share[k] - ov, shn[:, k] - ovn) for k in range(len(cats))])
        so = masks['all'][0]
        for k, c_ in enumerate(cats):
            j = np.unique(M[M.assigned_category == c_].j.values); rest = np.setdiff1d(uniq, j); a_, b_ = int(so[j].sum()), int(so[rest].sum())
            r = dict(contrast=c, assigned_category=c_, upper_category=K['UPPER'][c_], n=int(len(M[M.assigned_category == c_])), share_pct=float(res['all'][0][k]), overall_pct=float(res['all'][1]),
                     excess_pct=float(res['all'][0][k] - res['all'][1]), P_excess=res['all'][2][k], direction='more' if res['all'][0][k] > res['all'][1] else 'less',
                     P_fisher_reference=float(fisher_exact([[a_, len(j) - a_], [b_, len(rest) - b_]])[1]))
            for key in ('up', 'down'):
                if key in res: r.update({f'{key}_pct': float(res[key][0][k]), f'overall_{key}_pct': float(res[key][1]), f'P_excess_{key}': res[key][2][k]})
            rows.append(r)
    R = pd.DataFrame(rows); R['q_excess'] = np.concatenate([bh(d.P_excess.values) for _, d in R.groupby('contrast', sort=False)])
    os.makedirs(f'{V9}/tables', exist_ok=True); R.to_csv(f'{V9}/tables/sensitivity_tests_{lv}.tsv', sep='\t', index=False)
    print(lv); print(R[(R.P_excess < 0.05)][['contrast', 'assigned_category', 'n', 'share_pct', 'overall_pct', 'excess_pct', 'P_excess', 'q_excess', 'P_fisher_reference']].round(3).to_string(index=False)); sys.stdout.flush()
print('done')
