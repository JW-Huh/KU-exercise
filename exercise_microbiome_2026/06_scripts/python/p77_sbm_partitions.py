"""p77_sbm_partitions.py — block-model partitions of the signed change networks (PI 2026-10-23).

Three likelihood-based partitions, compared with the signed-modularity modules of p75:
  bsbm  Balanced stochastic block model (Chen, Tang & Zhu, arXiv:2602.14942, Feb 2026).  Each pair of nodes i<j has an edge with probability
        P[z_i, z_j]; an edge is positive with probability Q[z_i, z_j], where Q = (1 + η ∘ ν νᵀ) / 2, η ∈ [0, 1], ν ∈ {±1}^K.  ν splits the blocks
        into two meta-groups: edges inside a meta-group lean positive and edges between meta-groups lean negative (structural balance).
  ssbm  signed SBM with an unconstrained sign matrix Q (each block pair has its own positive share), the same model without the balance constraint.
  sbm   plain SBM on edge existence only (Amini et al. 2013 profile pseudo-likelihood), signs ignored.
Estimation follows Algorithm 1 of Chen et al.: maximum profile-pseudo-likelihood.  Row labels are latent (EM over τ), column labels e are profiled;
the inner EM updates π, P in closed form and, for bsbm, ν by exhaustive search over {±1}^K (K ≤ 8) and η in closed form; the outer step reassigns e_j.
Initialisation: spectral clustering with perturbation (Amini et al. 2013) on |A|, spectral clustering of the signed A, and random labels (best
pseudo-likelihood kept).  Edges are unweighted (θ only defines the graph), as in the paper.
K: network cross-validation by node-pair splitting (Li, Levina & Zhu 2020): 10 folds of 10 % held-out pairs; the model is fitted on the remaining
pairs (held-out pairs drop out of the likelihood), and the held-out pairs are scored by their predictive log-likelihood
p(A_ij) = Σ_l τ_il p(A_ij | l, e_j).  The smallest K within one standard error of the best mean is chosen (K ∈ 2…8).
Final labels: ẑ_i = argmax_l τ_il."""
import itertools
import numpy as np
from sklearn.cluster import KMeans

EPS = 1e-6

def _spectral(M, K, seed):
    w, V = np.linalg.eigh(M); idx = np.argsort(-np.abs(w))[:K]; X = V[:, idx]
    nr = np.linalg.norm(X, axis=1, keepdims=True); nr[nr == 0] = 1; X = X / nr
    return KMeans(K, n_init=10, random_state=seed).fit_predict(X)

def _init_labels(A, K, rng, n_random=6):
    n = len(A); E = np.abs(A); tau = E.sum() / n ** 2
    inits = [_spectral(E + tau, K, 0), _spectral(A.astype(float), K, 1)]
    inits += [rng.integers(0, K, n) for _ in range(n_random)]
    return inits

def _nu_search(T, S, K):
    """argmax_ν Σ ν_l sign(T−S) U ν_l' (exhaustive; ν and −ν are equivalent, so fix ν_0 = +1)."""
    with np.errstate(divide='ignore', invalid='ignore'):
        TS = T + S; U = np.where(T > 0, T * np.log(2 * T / TS), 0) + np.where(S > 0, S * np.log(2 * S / TS), 0)
    M = np.sign(T - S) * np.nan_to_num(U); best, bv = None, -np.inf
    for rest in itertools.product([1, -1], repeat=K - 1):
        nu = np.array((1,) + rest); v = nu @ M @ nu
        if v > bv: best, bv = nu, v
    return best

def _cell_logp(P, Q, model):
    """log-probabilities of the three outcomes (+1, −1, 0) for every block pair (l, l')."""
    P = np.clip(P, EPS, 1 - EPS)
    if model == 'sbm':                                   # sign ignored: an edge of either sign has prob P (split evenly so the 3-outcome code works)
        return np.log(P), np.log(P), np.log(1 - P)
    Q = np.clip(Q, EPS, 1 - EPS)
    return np.log(P) + np.log(Q), np.log(P) + np.log(1 - Q), np.log(1 - P)

def _counts(tau, A, e, K, mask):
    Ein = np.eye(K)[e]                                    # n × K one-hot of the column labels
    Ip, In, I0 = ((A == 1) & mask).astype(float), ((A == -1) & mask).astype(float), ((A == 0) & mask).astype(float)
    return tau.T @ Ip @ Ein, tau.T @ In @ Ein, tau.T @ I0 @ Ein   # T, S, R  (K × K)

def _mstep(tau, A, e, K, model, mask):
    T, S, R = _counts(tau, A, e, K, mask); pi = tau.mean(0)
    P = (T + S) / np.maximum(T + S + R, EPS); nu = None
    if model == 'bsbm':
        nu = _nu_search(T, S, K); eta = np.maximum((T - S) / np.maximum(T + S, EPS) * np.outer(nu, nu), 0); Q = (1 + eta * np.outer(nu, nu)) / 2
    elif model == 'ssbm':
        Q = (T + 0.5) / (T + S + 1.0)                     # unconstrained positive share (Jeffreys-type smoothing for empty cells)
    else:
        Q = np.full((K, K), 0.5)
    return pi, P, Q, nu

def _estep(A, e, pi, P, Q, model, mask):
    lp, ln, l0 = _cell_logp(P, Q, model)                  # K × K
    Ep, En, E0 = ((A == 1) & mask).astype(float), ((A == -1) & mask).astype(float), ((A == 0) & mask).astype(float)
    Ein = np.eye(len(pi))[e]
    L = Ep @ Ein @ lp.T + En @ Ein @ ln.T + E0 @ Ein @ l0.T + np.log(np.clip(pi, EPS, None))[None, :]   # n × K
    m = L.max(1, keepdims=True); W = np.exp(L - m); ll = float((m[:, 0] + np.log(W.sum(1))).sum())
    return W / W.sum(1, keepdims=True), ll

def _col_update(tau, A, K, P, Q, model, mask):
    lp, ln, l0 = _cell_logp(P, Q, model)
    Ep, En, E0 = ((A == 1) & mask).astype(float), ((A == -1) & mask).astype(float), ((A == 0) & mask).astype(float)
    # score[j, l'] = Σ_i Σ_l τ_il [ Ep_ij lp[l,l'] + En_ij ln[l,l'] + E0_ij l0[l,l'] ]
    score = Ep.T @ tau @ lp + En.T @ tau @ ln + E0.T @ tau @ l0
    return score.argmax(1)

def fit(A, K, model='bsbm', mask=None, seed=0, outer=30, inner=50, tol=1e-6):
    """A: n × n symmetric in {−1, 0, 1}, zero diagonal.  mask: pairs that enter the likelihood (default all off-diagonal)."""
    n = len(A); rng = np.random.default_rng(seed)
    if mask is None: mask = ~np.eye(n, dtype=bool)
    best = None
    for e in _init_labels(A, K, rng):
        e = np.asarray(e).copy(); tau = np.eye(K)[e] * 0.9 + 0.1 / K; prev = -np.inf
        for s in range(outer):
            ll_in = -np.inf
            for t in range(inner):
                pi, P, Q, nu = _mstep(tau, A, e, K, model, mask); tau, ll = _estep(A, e, pi, P, Q, model, mask)
                if ll - ll_in < tol * abs(ll): break
                ll_in = ll
            e_new = _col_update(tau, A, K, P, Q, model, mask)
            if np.array_equal(e_new, e) or ll - prev < tol * abs(ll): e = e_new; prev = ll; break
            e = e_new; prev = ll
        pi, P, Q, nu = _mstep(tau, A, e, K, model, mask); tau, ll = _estep(A, e, pi, P, Q, model, mask)
        if best is None or ll > best['ll']: best = dict(ll=ll, tau=tau, e=e, pi=pi, P=P, Q=Q, nu=nu)
    best['z'] = best['tau'].argmax(1); best['K'] = K; best['model'] = model
    return best

def heldout_ll(A, F, test):
    """predictive log-likelihood of the held-out pairs (i<j in test) under fit F."""
    lp, ln, l0 = _cell_logp(F['P'], F['Q'], F['model']); out = []
    for i, j in zip(*np.where(np.triu(test, 1))):
        l = {1: lp, -1: ln, 0: l0}[int(A[i, j])][:, F['e'][j]]
        out.append(np.log(np.clip(F['tau'][i] @ np.exp(l), 1e-300, None)))
    return float(np.mean(out))

def choose_K(A, model, Ks=range(2, 9), folds=10, frac=0.1, seed=0):
    n = len(A); rng = np.random.default_rng(seed); iu = np.triu_indices(n, 1); rows = []
    splits = []
    for f in range(folds):
        sel = rng.random(len(iu[0])) < frac; test = np.zeros((n, n), bool); test[iu[0][sel], iu[1][sel]] = True; test |= test.T; splits.append(test)
    for K in Ks:
        sc = []
        for f, test in enumerate(splits):
            mask = ~test & ~np.eye(n, dtype=bool); F = fit(A, K, model, mask, seed=f); sc.append(heldout_ll(A, F, test))
        rows.append(dict(model=model, K=K, cv_ll=np.mean(sc), cv_se=np.std(sc, ddof=1) / np.sqrt(folds)))
    best = max(rows, key=lambda r: r['cv_ll']); thr = best['cv_ll'] - best['cv_se']
    Kstar = min(r['K'] for r in rows if r['cv_ll'] >= thr)
    return Kstar, rows

def _esign(d):
    s = d.get('sign', 0); return int(s) if s else (1 if d['beta'] >= 0 else -1)      # sign in the subsample fits when the graph carries it (p42), otherwise the sign of β
def signed_adjacency(H, nodes):
    ix = {v: i for i, v in enumerate(nodes)}; A = np.zeros((len(nodes), len(nodes)), int)
    for u, v, d in H.edges(data=True): A[ix[u], ix[v]] = A[ix[v], ix[u]] = _esign(d)
    return A

_CACHE = {}
def partition(H, model, Ks=range(2, 9)):
    """nodes → block (0-based, ordered by size), with K chosen by network cross-validation.  Cached by edge set."""
    nodes = sorted(H.nodes); key = (model, tuple(nodes), tuple(sorted((min(u, v), max(u, v), _esign(d) > 0) for u, v, d in H.edges(data=True))))
    if key in _CACHE: return _CACHE[key]
    A = signed_adjacency(H, nodes); Kstar, cv = choose_K(A, model, Ks); F = fit(A, Kstar, model, seed=0)
    z = F['z']; sizes = {m: (z == m).sum() for m in set(z)}; order = sorted(sizes, key=lambda m: -sizes[m]); mp = {m: k for k, m in enumerate(order)}
    mem = {v: mp[int(z[i])] for i, v in enumerate(nodes)}
    meta = None
    if F['nu'] is not None: meta = {mp[m]: int(F['nu'][m]) for m in order}
    _CACHE[key] = (mem, Kstar, cv, F, meta)
    return _CACHE[key]
