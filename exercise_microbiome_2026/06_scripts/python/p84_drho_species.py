"""p84_drho_species.py — Δ–Δ Spearman network on the species node set (supplementary comparison for the SPIEC-EASI network of Fig. 5A; PI 2026-10-30).

Same nodes as _net74_species.pkl (75 species + 39 clinical), same women, same 50 StARS subsamples (seed 42).  For every pair: W = Spearman ρ of the
two change vectors (ΔCLR NaN when undetected at both visits, i.e. carriers only, as in p72), selected = P < 0.05; θ = share of subsamples in which
the pair is selected.  Saved in the _net74 structure so that p75.scan and p73 (--net=_net74_drho_species.pkl --method=drho) run unchanged.
Then the θ scan with signed modules (75_theta_scan_drho_species.tsv) for the θ rule of p83.
Output 05_output/_net74_drho_species.pkl, 75_theta_scan_drho_species.tsv."""
import pickle, sys
from p00_setup import *
import p42_spieceasi_leiden as N42, p75_signed_modules as S75

N_SUB, MIN_N, SEED = 50, 8, 42
R74 = pickle.load(open(f'{OUT}/_net74_species.pkl', 'rb')); EX74 = R74['R_ex']['own']; NAMES = list(EX74['names']); KIND = list(EX74['kind'])
TAXA = [v for v, k in zip(NAMES, KIND) if k == 'taxon']; VARS = list(R74['VARS']); D = N42.D; subj = N42.subj; P_ = len(NAMES)

def delta_raw(ids):
    ids = list(ids); X = np.full((len(ids), P_), np.nan); C = D['clr']['Species']; cnt = D['counts']['Species']
    A = ['A' + i for i in ids]; B = ['B' + i for i in ids]
    X[:, :len(TAXA)] = (C.loc[A, TAXA].values - C.loc[B, TAXA].values).astype(float)
    both0 = (cnt.loc[TAXA, A].values == 0) & (cnt.loc[TAXA, B].values == 0); X[:, :len(TAXA)][both0.T] = np.nan
    X[:, len(TAXA):] = D['delta'].loc[ids, VARS].values.astype(float); return X
def spearman_all(X, min_n=MIN_N):
    R = pd.DataFrame(X).corr(method='spearman', min_periods=min_n).values.copy(); ok = np.isfinite(X).astype(float); N = ok.T @ ok
    with np.errstate(divide='ignore', invalid='ignore'):
        t = R * np.sqrt((N - 2) / np.maximum(1 - R ** 2, 1e-12)); P = 2 * stats.t.sf(np.abs(t), np.maximum(N - 2, 1))
    P[~np.isfinite(R)] = np.nan; np.fill_diagonal(R, np.nan); np.fill_diagonal(P, np.nan); return R, P, N
def stability(X, rng):
    n = len(X); b = int(np.floor(0.8 * n)); freq = np.zeros((P_, P_))
    for s in range(N_SUB):
        idx = rng.choice(n, b, replace=False); _, P, _ = spearman_all(X[idx]); freq += (np.nan_to_num(P, nan=1.0) < 0.05)
    return freq / N_SUB

if __name__ == '__main__':
    rng = np.random.default_rng(SEED); R = {}
    for key, ids in [('R_ex', subj.index[subj.Group != 'Control']), ('R_co', subj.index[subj.Group == 'Control'])]:
        X = delta_raw(ids); W, P, N = spearman_all(X); th = stability(X, rng); np.fill_diagonal(th, 0.0)
        R[key] = dict(own=dict(theta=th, beta=np.nan_to_num(W, nan=0.0), P=P, n=N, lam=np.nan, names=NAMES, kind=KIND))
        iu = np.triu_indices(P_, 1); print(key, 'n', len(ids), 'edges θ≥0.5', int((th[iu] >= 0.5).sum()), 'θ≥0.7', int((th[iu] >= 0.7).sum()))
    pickle.dump(dict(R_ex=R['R_ex'], R_co=R['R_co'], VARS=VARS, SP_TAXA=TAXA, LEVEL=R74['LEVEL'], NODE_TABLE=R74['NODE_TABLE'], method='drho'), open(f'{OUT}/_net74_drho_species.pkl', 'wb'))
    S = S75.scan('drho_species', thetas=np.round(np.arange(0.40, 0.901, 0.02), 2)); S.to_csv(f'{OUT}/75_theta_scan_drho_species.tsv', sep='\t', index=False); print('done')
