"""p52_ci_graph_43.py — conditional-independence graph of the 12-week CHANGES in all 43 women with the exercise arms as nodes (PI, 2026-10-20).

Question: is any taxon–phenotype pair associated once exercise AND every other measured change are conditioned on?  In a sparse Gaussian
graphical model an absent edge means conditional independence given all other nodes (zero entry of the precision matrix); with the arm
indicators (MICT, HIIT) included as nodes, a taxon–phenotype edge is an association that exercise does not explain.
Method: the p42 machinery (SPIEC-EASI MB neighbourhood selection, OR rule, StARS over 50 subsamples of 34 women, instability threshold 0.05)
on the z-scored changes of the 181 screened taxa (ΔCLR, zero when undetected at both visits) + 39 clinical variables + 2 arm dummies (n = 43).
Beyond the binary graph at λ*, every taxon–phenotype pair gets its StARS selection frequency θ at λ* (edge stability, 0–1) and the sign of the
symmetrised coefficient, so that pairs can be ranked even when nothing passes the sparse threshold.
Outputs: 05_output/52_ci_edges_43.tsv (edges at λ*), 52_ci_pair_stability.tsv (θ and sign for all 7,059 taxon–phenotype pairs), 52_ci_arm_edges.tsv
(what the exercise nodes connect to), 52_ci_stars_path.tsv; cache _ci52.pkl."""
import os, sys, pickle, warnings
from p00_setup import *
import p41_concordance_v4 as C
import p42_spieceasi_leiden as S

D = C.D; subj = D['subj']; IDS = list(subj.index); GRP = subj.Group.loc[IDS].values; TAXA, VARS = C.TAXA, C.VARS
def tdelta_all(level, taxon):
    Cm = D['clr'][level]; cnt = D['counts'][level]; d = Cm.loc[['A' + i for i in IDS], taxon].values - Cm.loc[['B' + i for i in IDS], taxon].values
    d[(cnt.loc[taxon, ['A' + i for i in IDS]].values == 0) & (cnt.loc[taxon, ['B' + i for i in IDS]].values == 0)] = 0.0; return d
X = np.column_stack([tdelta_all(r.level, r.taxon) for _, r in TAXA.iterrows()]); Y = D['delta'].loc[IDS, VARS].values.astype(float)
ARM = np.column_stack([(GRP == 'MICT').astype(float), (GRP == 'HIIT').astype(float)])
M = np.column_stack([X, Y, ARM]).astype(float); names = list(TAXA.taxon) + VARS + ['MICT', 'HIIT']; kind = ['taxon'] * len(TAXA) + ['clinical'] * len(VARS) + ['arm'] * 2
for j in range(M.shape[1]):
    c = M[:, j]; m = np.isfinite(c)
    if (~m).any(): c[~m] = np.median(c[m])
    if kind[j] != 'arm':
        med = np.median(c); mad = 1.4826 * np.median(np.abs(c - med))
        if mad > 0: c = np.clip(c, med - 3 * mad, med + 3 * mad)
    sd = c.std(ddof=1); M[:, j] = (c - c.mean()) / (sd if sd > 0 else 1.0)

if __name__ == '__main__':
    cache = f'{OUT}/_ci52.pkl'
    if os.path.exists(cache): R = pickle.load(open(cache, 'rb'))
    else:
        rng = np.random.default_rng(52); lambdas = S.lambda_path(M); k_star, inst, mono, theta = S.stars(M, lambdas, rng); B = S.mb_path(M, lambdas)
        R = dict(lambdas=lambdas, k_star=k_star, inst=inst, mono=mono, theta=theta, B=B); pickle.dump(R, open(cache, 'wb'))
    lambdas, k, theta, B = R['lambdas'], R['k_star'], R['theta'], R['B']; A = S.adjacency(B[k]); coef = (B[k] + B[k].T) / 2; p = len(names)
    pd.DataFrame(dict(lam=lambdas, instability=R['inst'], monotone=R['mono'], chosen=np.arange(len(lambdas)) == k)).to_csv(f'{OUT}/52_ci_stars_path.tsv', sep='\t', index=False)
    E = [dict(a=names[i], b=names[j], kind=f'{kind[i]}–{kind[j]}', beta=coef[i, j], theta=theta[k][i, j]) for i in range(p) for j in range(i + 1, p) if A[i, j]]
    E = pd.DataFrame(E); write_table(E, '52_ci_edges_43')
    nt, nv = len(TAXA), len(VARS); rows = []
    for t in range(nt):
        for j in range(nv):
            rows.append(dict(level=TAXA.level[t], taxon=TAXA.taxon[t], variable=VARS[j], edge=bool(A[t, nt + j]), theta=theta[k][t, nt + j], beta=coef[t, nt + j],
                             theta_max_path=float(theta[:, t, nt + j].max())))
    write_table(pd.DataFrame(rows), '52_ci_pair_stability')
    arm_rows = [dict(arm=names[a], node=names[i], kind=kind[i], edge=bool(A[a, i]), theta=theta[k][a, i], beta=coef[a, i]) for a in (p - 2, p - 1) for i in range(p - 2)]
    AR = pd.DataFrame(arm_rows).sort_values('theta', ascending=False); write_table(AR, '52_ci_arm_edges')
    print(f'lambda* = {lambdas[k]:.4f} (index {k}/{len(lambdas)}), edges {len(E)}:', E.kind.value_counts().to_dict() if len(E) else {})
    print(E.sort_values('theta', ascending=False).head(30).round(3).to_string(index=False) if len(E) else 'no edges at lambda*')
    print('arm node neighbours (edge at λ*):'); print(AR[AR.edge].round(3).to_string(index=False))
    PS = pd.DataFrame(rows).sort_values('theta', ascending=False); print('top taxon–phenotype stability:'); print(PS.head(20).round(3).to_string(index=False))
