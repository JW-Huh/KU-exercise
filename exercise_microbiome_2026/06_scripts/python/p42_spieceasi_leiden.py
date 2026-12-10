"""p42_spieceasi_leiden.py — cross-domain conditional-independence network of CHANGES (ΔCLR of species + Δ clinical variables) by
SPIEC-EASI (MB neighbourhood selection + StARS), then Leiden modules — exercisers (MICT + HIIT, n = 28) and, for comparison, controls (n = 15).

Design (PI, 2026-10-14)
  * One value per woman: change = week 12 − baseline.  Taxa: the 71 species of the Figure 3 co-abundance set (prevalence ≥ 50 %, mean ≥ 0.1 %),
    as ΔCLR (both counts zero → Δ = 0).  Clinical: the 39 variables of the p41 screen (29-variable panel + 10 haematology), as Δ.
    Every column is winsorised at ±3 robust SD and z-scored before model fitting, so the clinical units do not matter.
  * SPIEC-EASI, MB method (Meinshausen–Bühlmann, as in SpiecEasi::spiec.easi(method = "mb")): for each node a lasso regression on all other
    nodes along a λ path (N_LAMBDA values, ratio LAMBDA_MIN_RATIO), edges = OR rule of the two neighbourhoods (SPIEC-EASI default).
    Edge sign = sign of the symmetrised regression coefficient in the StARS subsample fits in which the edge was selected ('sign';
    2026-12-07).  An edge selected in about half of the subsamples can have a coefficient of exactly zero in the fit to all participants,
    which carries no sign; that coefficient ('beta') is kept as the strength of the edge only.
  * StARS (Liu 2010): N_SUB subsamples of size b = floor(0.8 n) (n is small, so 10·sqrt(n) > n), instability D(λ) = mean over edges of
    2θ(1−θ); λ* = the smallest λ (the densest graph) whose monotonised instability ≤ STARS_THRESH (0.05, SpiecEasi default).
  * Leiden (Traag 2019; own implementation, modularity quality, resolution 1, 20 restarts, best modularity kept) on the unsigned network
    (edge weight 1, or |β|: both reported; the figures use unweighted).  Compared with networkx Louvain modularity as a sanity check.
  * Controls: the same pipeline (own StARS λ), and also the control λ whose graph has the same number of edges as the exercisers' graph
    ("matched"), so that modularity and cross-domain edges are compared at equal sparsity.
  * Which microbes and clinical variables share a module: module table, cross-domain edge list, and per-module composition.
Outputs: 05_output/42_edges_<group>.tsv, 42_nodes_<group>.tsv, 42_modules_<group>.tsv, 42_summary.tsv, 42_stars_path_<group>.tsv;
panels: 03_figure_panels/Figure4/network/Fig4N_network_<group>, Fig4N_module_composition, Fig4N_stars_path."""
import os, sys, pickle, itertools, warnings
from p00_setup import *
from p41_plot_helpers import *
import networkx as nx
from networkx.algorithms.community import louvain_communities, modularity
from sklearn.linear_model import lasso_path

N_LAMBDA, LAMBDA_MIN_RATIO, N_SUB, STARS_THRESH, SEED = 50, 0.01, 50, 0.05, 42
HEMA = ['WBC', 'RBC', 'Hb', 'Hct', 'Lymphocyte', 'Monocyte', 'Eosinophil', 'Basophil', 'Platelet', 'Erythropoietin']
FOLDER = os.path.join(PANELS, 'Figure4', 'network'); os.makedirs(FOLDER, exist_ok=True)

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); subj = D['subj']; GRP = subj.Group
CL = pickle.load(open(f'{OUT}/_clusters.pkl', 'rb'))['Species']; SP_TAXA = list(CL['table'].taxon); FIG3 = dict(zip(CL['table'].taxon, CL['table'].cluster_dendrogram)); FIG3_COL = CL['colors']
DIC = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t'); LAB = dict(zip(DIC.Variable, DIC.Label)); DOM = dict(zip(DIC.Variable, DIC.Domain))
VARS = list(CLIN_PANEL) + [v for v in HEMA if v in D['delta'].columns]

def delta_table(ids):
    C = D['clr']['Species']; cnt = D['counts']['Species']
    X = C.loc['A' + ids, SP_TAXA].values - C.loc['B' + ids, SP_TAXA].values
    both0 = (cnt.loc[SP_TAXA, 'A' + ids].values == 0) & (cnt.loc[SP_TAXA, 'B' + ids].values == 0); X[both0.T] = 0.0
    Y = D['delta'].loc[ids, VARS].values.astype(float)
    M = np.column_stack([X, Y]); names = SP_TAXA + VARS; kind = ['taxon'] * len(SP_TAXA) + ['clinical'] * len(VARS)
    # missing clinical values: impute the column median (few); z-score by SD after winsorising at ±3 robust SD (median / MAD), so that the
    # heavy-tailed clinical changes do not dominate the lasso path; every column then has mean 0, SD 1
    for j in range(M.shape[1]):
        c = M[:, j]; m = np.isfinite(c)
        if (~m).any(): c[~m] = np.median(c[m])
        med = np.median(c); mad = 1.4826 * np.median(np.abs(c - med))
        if mad > 0: c = np.clip(c, med - 3 * mad, med + 3 * mad)
        sd = c.std(ddof=1); M[:, j] = (c - c.mean()) / (sd if sd > 0 else 1.0)
    return M, names, kind

# ------------------------------------------------------------------ MB neighbourhood selection along a λ path
def mb_path(M, lambdas):
    """for each node j: lasso of M[:, j] on M[:, -j] at every λ; returns B[k] = p x p coefficient matrices (row = response)."""
    n, p = M.shape; B = np.zeros((len(lambdas), p, p))
    for j in range(p):
        Xo = np.delete(M, j, axis=1); y = M[:, j]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore'); _, coefs, _ = lasso_path(Xo, y, alphas=lambdas, max_iter=5000)
        others = [i for i in range(p) if i != j]
        for k in range(len(lambdas)): B[k, j, others] = coefs[:, k]
    return B
def lambda_path(M):
    n, p = M.shape; lmax = np.abs(M.T @ M / n).max() if p > 1 else 1.0
    offd = np.abs(M.T @ M / n); np.fill_diagonal(offd, 0); lmax = offd.max()
    return np.logspace(np.log10(lmax), np.log10(lmax * LAMBDA_MIN_RATIO), N_LAMBDA)
def adjacency(Bk):  # OR rule
    A = (Bk != 0) | (Bk.T != 0); np.fill_diagonal(A, False); return A
def stars(M, lambdas, rng, signs=False):
    """StARS over N_SUB subsamples.  With signs=True the net sign count of every pair is returned as well: net[k][i, j] = number of subsamples
    in which the symmetrised coefficient of the pair is positive minus the number in which it is negative (the random draws are unchanged)."""
    n, p = M.shape; b = int(np.floor(0.8 * n)); freq = np.zeros((len(lambdas), p, p)); net = np.zeros((len(lambdas), p, p))
    for s in range(N_SUB):
        idx = rng.choice(n, b, replace=False); Bs = mb_path(M[idx], lambdas)
        for k in range(len(lambdas)): freq[k] += adjacency(Bs[k]); net[k] += np.sign(Bs[k] + Bs[k].T)
    theta = freq / N_SUB; iu = np.triu_indices(p, 1)
    inst = np.array([(2 * theta[k][iu] * (1 - theta[k][iu])).mean() for k in range(len(lambdas))])
    mono = np.maximum.accumulate(inst)                          # λ decreasing along the path → instability monotone non-decreasing
    ok = np.where(mono <= STARS_THRESH)[0]; k_star = int(ok.max()) if len(ok) else 0
    return (k_star, inst, mono, theta, net) if signs else (k_star, inst, mono, theta)

# ------------------------------------------------------------------ Leiden (modularity, Traag et al. 2019)
def leiden(G, resolution=1.0, seed=0, n_iter=10):
    """Leiden on an undirected weighted graph (weight attribute 'weight').  Returns dict node -> community id."""
    rng = np.random.default_rng(seed); nodes = list(G.nodes); idx = {v: i for i, v in enumerate(nodes)}; N = len(nodes)
    Wm = np.zeros((N, N))
    for u, v, d in G.edges(data=True): Wm[idx[u], idx[v]] = Wm[idx[v], idx[u]] = d.get('weight', 1.0)
    m2 = Wm.sum()                                                         # 2m
    if m2 == 0: return {v: i for i, v in enumerate(nodes)}
    def run(W, deg, part, m2):
        """one Leiden level on aggregated graph W with node strengths deg and initial partition (array); returns refined partition + partition."""
        n_ = len(deg)
        def move_nodes(part):
            queue = list(rng.permutation(n_)); inq = np.ones(n_, bool)
            while queue:
                v = queue.pop(0); inq[v] = False; cv = part[v]
                nb = np.array([u for u in np.where(W[v] > 0)[0] if u != v], int); cands = {}
                for u in nb: cands[part[u]] = cands.get(part[u], 0.0) + W[v, u]
                best_c, best_gain = cv, 0.0
                k_in_old = cands.get(cv, 0.0); base = k_in_old - resolution * deg[v] * (deg[part == cv].sum() - deg[v]) / m2
                for c, k_in in cands.items():
                    if c == cv: continue
                    gain = (k_in - resolution * deg[v] * deg[part == c].sum() / m2) - base
                    if gain > best_gain + 1e-12: best_c, best_gain = c, gain
                if deg[part == cv].sum() - deg[v] > 0 and 0 - base > best_gain + 1e-12:   # move to a new empty community
                    best_c, best_gain = int(part.max()) + 1, -base
                if best_c != cv:
                    part[v] = best_c
                    for u in nb:
                        if part[u] != best_c and not inq[u]: queue.append(u); inq[u] = True
            return part
        part = move_nodes(part.copy())
        # refinement: inside each community, merge singletons into well-connected sub-communities
        ref = np.arange(n_)
        for c in np.unique(part):
            S = np.where(part == c)[0]
            if len(S) == 1: continue
            degS = deg[S].sum()
            for v in rng.permutation(S):
                if (ref == ref[v]).sum() != 1: continue                      # only singletons move
                wv = W[v, S].sum() - W[v, v]
                if wv < resolution * deg[v] * (degS - deg[v]) / m2: continue  # not well connected to S
                cands = {}
                for u in S:
                    if u != v and W[v, u] > 0: cands.setdefault(ref[u], 0.0); cands[ref[u]] += W[v, u]
                opts = []
                for r_, k_in in cands.items():
                    T = S[ref[S] == r_]; dT = deg[T].sum(); wT = W[np.ix_(T, S)].sum() - W[np.ix_(T, T)].sum()
                    if wT < resolution * dT * (degS - dT) / m2: continue
                    gain = k_in - resolution * deg[v] * dT / m2
                    if gain >= 0: opts.append((gain, r_))
                if opts:
                    g = np.array([o[0] for o in opts]); pr = np.exp(np.clip(g / 0.1, -50, 50)); pr /= pr.sum()
                    ref[v] = opts[rng.choice(len(opts), p=pr)][1]
        return ref, part
    part = np.arange(N); W = Wm.copy(); deg = W.sum(1); level_map = np.arange(N)
    for _ in range(n_iter):
        ref, part = run(W, deg, part, m2)
        r_ids, r_inv = np.unique(ref, return_inverse=True)
        if len(r_ids) == len(ref): break                                      # nothing to aggregate
        # aggregate on refined partition; initial partition of aggregate = the (non-refined) partition
        A = np.zeros((len(r_ids), len(r_ids)))
        for i in range(len(ref)):
            for j in range(len(ref)): A[r_inv[i], r_inv[j]] += W[i, j]
        agg_part = np.array([part[np.where(r_inv == k)[0][0]] for k in range(len(r_ids))])
        level_map = r_inv[level_map]; W = A; deg = W.sum(1); part = agg_part
    comm = part[level_map]
    # relabel 0..K-1 by size
    ids, inv = np.unique(comm, return_inverse=True); sizes = np.bincount(inv); order = np.argsort(-sizes); rank = np.empty_like(order); rank[order] = np.arange(len(order))
    return {nodes[i]: int(rank[inv[i]]) for i in range(N)}

def best_leiden(G, restarts=20):
    best, bq = None, -np.inf
    for s in range(restarts):
        c = leiden(G, seed=SEED + s); comms = [set(v for v, k in c.items() if k == q) for q in sorted(set(c.values()))]
        q = modularity(G, comms, weight='weight')
        if q > bq: best, bq = c, q
    return best, bq

# ------------------------------------------------------------------ run per group
def fit_group(name, ids, rng, n_edges_match=None):
    M, names, kind = delta_table(ids); lambdas = lambda_path(M)
    k_star, inst, mono, theta, net = stars(M, lambdas, rng, signs=True)
    B = mb_path(M, lambdas)
    res = {}
    tags = [('own', k_star)]
    if n_edges_match is not None:
        ne = np.array([int(adjacency(B[k])[np.triu_indices(len(names), 1)].sum()) for k in range(len(lambdas))]); tags.append(('matched', int(np.argmin(np.abs(ne - n_edges_match)))))
    for tag, k in tags:
        Bk = B[k]; A = adjacency(Bk); coef = (Bk + Bk.T) / 2; sgn = np.sign(net[k]).astype(int)       # sign of a pair = its sign in the subsample fits
        G = nx.Graph(); G.add_nodes_from(names)
        for i, j in zip(*np.where(np.triu(A, 1))): G.add_edge(names[i], names[j], weight=1.0, beta=float(coef[i, j]), sign=int(sgn[i, j] or np.sign(coef[i, j]) or 1), stability=float(theta[k, i, j]))
        comm, q = best_leiden(G); louv = louvain_communities(G, weight='weight', seed=SEED); q_louv = modularity(G, louv, weight='weight')
        res[tag] = dict(G=G, comm=comm, Q=q, Q_louvain=q_louv, k=k, lam=lambdas[k], names=names, kind=kind, theta=theta[k].copy(), beta=coef.copy(), sign=sgn, sign_net=net[k].copy(), theta_path=theta, lambdas=lambdas)
    return res, dict(lambdas=lambdas, inst=inst, mono=mono, k_star=k_star)

if __name__ == '__main__':
    rng = np.random.default_rng(SEED)
    EX = subj.index[GRP != 'Control']; CO = subj.index[GRP == 'Control']
    print(f'nodes: {len(SP_TAXA)} species + {len(VARS)} clinical = {len(SP_TAXA) + len(VARS)}; exercisers n = {len(EX)}, controls n = {len(CO)}')
    R_ex, P_ex = fit_group('exercise', EX, rng); R_co, P_co = fit_group('control', CO, rng, n_edges_match=R_ex['own']['G'].number_of_edges())
    summary = []
    for grp, R, P in [('exercise', R_ex, P_ex), ('control', R_co, P_co)]:
        for tag, r in R.items():
            G, comm, names, kind = r['G'], r['comm'], r['names'], r['kind']; kd = dict(zip(names, kind))
            E = pd.DataFrame([dict(source=u, target=v, kind=f"{kd[u]}–{kd[v]}", beta=d['beta'], sign=d['sign'], stability=d['stability'], module_u=comm[u], module_v=comm[v], same_module=comm[u] == comm[v]) for u, v, d in G.edges(data=True)])
            Nn = pd.DataFrame([dict(node=v, kind=kd[v], label=LAB.get(v, v), module=comm[v], degree=G.degree(v), cross_degree=sum(1 for u in G[v] if kd[u] != kd[v]), fig3_cluster=FIG3.get(v, '')) for v in names])
            lab = f'{grp}_{tag}'; write_table(E, f'42_edges_{lab}'); write_table(Nn, f'42_nodes_{lab}')
            mods = []
            for m_, g in Nn.groupby('module'):
                mods.append(dict(module=m_, n_nodes=len(g), n_taxa=int((g.kind == 'taxon').sum()), n_clinical=int((g.kind == 'clinical').sum()), taxa='; '.join(g.node[g.kind == 'taxon']), clinical='; '.join(g.label[g.kind == 'clinical']),
                                 n_edges_within=int(((E.module_u == m_) & (E.module_v == m_)).sum()) if len(E) else 0))
            write_table(pd.DataFrame(mods), f'42_modules_{lab}')
            ncross = int((E.kind == 'taxon–clinical').sum()) if len(E) else 0
            summary.append(dict(group=grp, lambda_choice=tag, n=len(EX) if grp == 'exercise' else len(CO), lam=r['lam'], n_edges=G.number_of_edges(), n_taxon_taxon=int((E.kind == 'taxon–taxon').sum()) if len(E) else 0,
                                n_taxon_clinical=ncross, n_clinical_clinical=int((E.kind == 'clinical–clinical').sum()) if len(E) else 0, n_isolated=sum(1 for v in G if G.degree(v) == 0),
                                n_modules_ge3=sum(1 for m_ in mods if m_['n_nodes'] >= 3), n_mixed_modules=sum(1 for m_ in mods if m_['n_taxa'] > 0 and m_['n_clinical'] > 0 and m_['n_nodes'] >= 3),
                                Q_leiden=r['Q'], Q_louvain=r['Q_louvain']))
            print(f"{lab}: λ {r['lam']:.3f}, edges {G.number_of_edges()} (taxon–clinical {ncross}), modules ≥3 {summary[-1]['n_modules_ge3']}, Q_leiden {r['Q']:.3f} (Louvain {r['Q_louvain']:.3f})")
        pd.DataFrame(dict(lam=P['lambdas'], instability=P['inst'], monotone=P['mono'], chosen=np.arange(len(P['lambdas'])) == P['k_star'])).to_csv(f'{OUT}/42_stars_path_{grp}.tsv', sep='\t', index=False)
    S = pd.DataFrame(summary); write_table(S, '42_summary'); print(S.round(3).to_string(index=False))
    pickle.dump(dict(R_ex=R_ex, R_co=R_co, P_ex=P_ex, P_co=P_co, VARS=VARS, SP_TAXA=SP_TAXA), open(f'{OUT}/_net42.pkl', 'wb'))
