"""p105_group_networks.py — one change network per group, compared by topology, centrality and robustness (PI 2026-11-12).

Fig. 5A draws the exercisers' network and asks which of its edges the controls keep.  Here every group gets its OWN network on the same
114 nodes (75 species + 39 clinical variables; the node set of p74) and the networks are compared as networks.

Groups        Exercise (n = 28), Control (15), MICT (15), HIIT (13).
Networks      SE    SPIEC-EASI as in Fig. 5A (MB neighbourhood selection, StARS lambda per group, 50 subsamples): edges with theta >= 0.47
                    ('SE_rule'), and the 176 most stable pairs ('SE_E176'; 176 = the edges of Fig. 5A), so that density is equal
              SP    Spearman correlation of the same input columns; the 176 pairs with the largest |rho| ('SP_E176') and, for the full
                    groups only, |rho| with P < 0.01 ('SP_P01')
              Exercise and Control SE networks are the ones of _net74_species.pkl (identical to Fig. 5A / S15).
Why matched n  The number and the reliability of edges depend on the number of women.  Each group is therefore also fitted on B = 100
              random subsets of n0 = 13 women (the size of the smallest arm; exercisers 7 + 6 or 6 + 7 by arm; HIIT is its own single set).
              These distributions - not the full-n networks - are what the groups are compared on.
Test          label permutation on the Spearman equal-density network: the women's change vectors are centred within arm (so that a mean
              shift of an arm cannot create or remove an edge), group labels are permuted (999 times), and the statistic is the difference
              of the metric between the two groups, each averaged over K = 10 subsets of n0 = 13.  Contrasts: Control vs Exercise, HIIT vs MICT.
Metrics       edges by sign and by kind, active nodes, components, largest-component share, mean path length, diameter, transitivity,
              degree and betweenness centralisation (Freeman), Leiden modularity and modules (>= 3 nodes), degree assortativity,
              natural connectivity  ln(mean(exp(eigenvalues of the 0/1 adjacency matrix)))  on the 114 nodes,
              robustness = natural connectivity (and largest-component share) while nodes are removed, up to half of the nodes:
              at random, by ranked degree, by ranked betweenness (static ranks of the intact graph; Wu et al. 2010; as in
              Wu et al., Nat Commun 2026, Fig. 4D-G).  rob_nc_* = mean natural connectivity over the removal path divided by the intact value.
Node level    degree, betweenness, harmonic closeness, eigenvector centrality, module, within-module degree z and participation coefficient.
Outputs       05_output/105_*.tsv, _net105.pkl.  Figures: p106."""
import sys, pickle, time, os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')      # one BLAS thread per worker process
sys.argv = [sys.argv[0], 'species']
import p74_network_levels as N74
from p00_setup import *
import p42_spieceasi_leiden as N42
import igraph as ig, leidenalg as la
from scipy.sparse.csgraph import connected_components
from scipy.stats import rankdata
from multiprocessing import Pool

THETA, E_FIX, N0, B_SUB, N_PERM, K_PERM, SEED, WORKERS = 0.47, 176, 13, 100, 999, 10, 20261112, 20
subj = N42.subj; IDS = list(subj.index); ARM = subj.Group.loc[IDS].values
NAMES = list(N74.NAMES); KIND = np.array(N74.KIND); P_ = len(NAMES); IU = np.triu_indices(P_, 1)
GRP = {'Control': np.where(ARM == 'Control')[0], 'Exercise': np.where(ARM != 'Control')[0], 'MICT': np.where(ARM == 'MICT')[0], 'HIIT': np.where(ARM == 'HIIT')[0]}
STEPS_FULL = np.arange(0, P_ // 2 + 1, 1); STEPS_FAST = np.arange(0, P_ // 2 + 1, 3)

def raw_delta():
    """43 x 114 changes as in the SPIEC-EASI input before scaling (delta CLR, 0 when undetected at both visits; clinical delta, missing -> median)."""
    C = N42.D['clr']['Species']; cnt = N42.D['counts']['Species']; T = N74.TAXA; A = ['A' + i for i in IDS]; B = ['B' + i for i in IDS]
    X = (C.loc[A, T].values - C.loc[B, T].values).astype(float); X[((cnt.loc[T, A].values == 0) & (cnt.loc[T, B].values == 0)).T] = 0.0
    M = np.column_stack([X, N42.D['delta'].loc[IDS, N74.VARS].values.astype(float)])
    for j in range(M.shape[1]):
        m = np.isfinite(M[:, j]); M[~m, j] = np.median(M[m, j])
    return M
RAW = raw_delta()
CEN = RAW.copy()
for a_ in np.unique(ARM): CEN[ARM == a_] -= CEN[ARM == a_].mean(0)

# ------------------------------------------------------------------ networks (sign matrices, 0 = no edge)
def top_edges(score, sign, E):
    order = np.argsort(-score[IU], kind='stable')[:E]; order = order[score[IU][order] > 0]
    S = np.zeros((P_, P_), np.int8); i, j = IU[0][order], IU[1][order]; s = np.where(sign[i, j] < 0, -1, 1); S[i, j] = s; S[j, i] = s; return S
def spearman_R(M):
    with np.errstate(invalid='ignore', divide='ignore'): R = np.corrcoef(rankdata(M, axis=0), rowvar=False)
    R = np.nan_to_num(R); np.fill_diagonal(R, 0.0); return R
def sp_net(M, E=E_FIX): R = spearman_R(M); return top_edges(np.abs(R), R, E)
def sp_net_p(M, alpha=0.01):
    n = len(M); R = spearman_R(M); tc = stats.t.ppf(1 - alpha / 2, n - 2); rc = tc / np.sqrt(n - 2 + tc ** 2); return top_edges(np.where(np.abs(R) >= rc, np.abs(R), 0.0), R, P_ * P_), rc
def se_fit(task):
    idx, seed = task; rng = np.random.default_rng(seed); M, _, _ = N74.delta_table_level([IDS[i] for i in idx]); lam = N42.lambda_path(M)
    k, inst, mono, theta = N42.stars(M, lam, rng); Bk = N42.mb_path(M, lam)[k]; coef = (Bk + Bk.T) / 2
    return theta[k].astype(np.float32), coef.astype(np.float32), float(lam[k])
def se_nets(theta, coef):
    rule = top_edges(np.where(theta >= THETA - 1e-9, theta, 0.0), coef, P_ * P_)
    return rule, top_edges(theta + 1e-6 * np.abs(coef) / max(np.abs(coef).max(), 1e-12), coef, E_FIX)

# ------------------------------------------------------------------ metrics
def nat_conn(A):
    if A.shape[0] == 0: return 0.0
    lam = np.linalg.eigvalsh(A); m = lam.max(); return float(m + np.log(np.exp(lam - m).mean()))
def removal(A, order, steps):
    keep = np.ones(len(A), bool); nc, lc, prev = [], [], 0
    for k in steps:
        keep[order[prev:k]] = False; prev = k; sub = A[np.ix_(keep, keep)]; nc.append(nat_conn(sub))
        lc.append(np.bincount(connected_components(sub, directed=False)[1]).max() / P_ if sub.shape[0] else 0.0)
    return np.array(nc), np.array(lc)
def graph_metrics(S, steps=STEPS_FAST, n_rand=10, rng=None, curves=False, nodes=False):
    rng = rng or np.random.default_rng(0); A = (S != 0).astype(float); deg = A.sum(1); E = int(A[IU].sum()); act = np.where(deg > 0)[0]; n = len(act); o = {}
    kk = (KIND[IU[0]] == 'taxon').astype(int) + (KIND[IU[1]] == 'taxon').astype(int); e = S[IU] != 0
    o.update(edges=E, nodes_active=n, positive=int((S[IU] > 0).sum()), negative=int((S[IU] < 0).sum()), negative_share=float((S[IU] < 0).sum() / max(E, 1)),
             taxon_taxon=int((e & (kk == 2)).sum()), taxon_clinical=int((e & (kk == 1)).sum()), clinical_clinical=int((e & (kk == 0)).sum()),
             taxon_clinical_share=float((e & (kk == 1)).sum() / max(E, 1)), mean_degree=2 * E / max(n, 1), max_degree=int(deg.max()))
    g = ig.Graph(n=P_, edges=[(int(i), int(j)) for i, j in zip(*np.where(np.triu(A, 1)))]); comp = g.connected_components(); sizes = [s for s in comp.sizes() if s > 1]
    o.update(components=len(sizes), largest_component_share=max(sizes) / P_ if sizes else 0.0)
    gl = comp.giant(); o.update(mean_path_length=gl.average_path_length() if gl.vcount() > 1 else np.nan, diameter=gl.diameter() if gl.vcount() > 1 else np.nan)
    ga = g.induced_subgraph(act.tolist()); d = np.array(ga.degree(), float); b = np.array(ga.betweenness(), float) / max((n - 1) * (n - 2) / 2, 1)
    part = la.find_partition(ga, la.ModularityVertexPartition, seed=1, n_iterations=-1); mem = np.array(part.membership)
    o.update(transitivity=ga.transitivity_undirected(), clustering_local=ga.transitivity_avglocal_undirected(mode='zero'),
             degree_centralisation=float((d.max() - d).sum() / max((n - 1) * (n - 2), 1)), betweenness_centralisation=float((b.max() - b).sum() / max(n - 1, 1)),
             modularity=float(part.modularity), modules=int(sum(1 for s in part.sizes() if s >= 3)), assortativity=float(ga.assortativity_degree()) if E > 1 else np.nan)
    bfull = np.zeros(P_); bfull[act] = b
    order_d = np.lexsort((-bfull, -deg)); order_b = np.lexsort((-deg, -bfull))
    nc_d, lc_d = removal(A, order_d, steps); nc_b, lc_b = removal(A, order_b, steps)
    R = [removal(A, rng.permutation(P_), steps) for _ in range(n_rand)]; nc_r = np.array([r[0] for r in R]); lc_r = np.array([r[1] for r in R])
    nc0 = nc_d[0]; o['natural_connectivity'] = nc0
    o.update(rob_nc_degree=float(nc_d.mean() / nc0) if nc0 > 0 else np.nan, rob_nc_betweenness=float(nc_b.mean() / nc0) if nc0 > 0 else np.nan, rob_nc_random=float(nc_r.mean() / nc0) if nc0 > 0 else np.nan,
             rob_lcc_degree=float(lc_d.mean()), rob_lcc_betweenness=float(lc_b.mean()), rob_lcc_random=float(lc_r.mean()))
    extra = {}
    if curves: extra['curves'] = dict(steps=np.array(steps), nc_degree=nc_d, nc_betweenness=nc_b, nc_random=nc_r, lcc_degree=lc_d, lcc_betweenness=lc_b, lcc_random=lc_r)
    if nodes:
        clo = np.zeros(P_); clo[act] = ga.harmonic_centrality(); eig = np.zeros(P_); eig[act] = ga.eigenvector_centrality(scale=True)
        module = np.full(P_, -1); module[act] = mem; z = np.zeros(P_); pc = np.zeros(P_)
        for v in act:
            nb = np.where(A[v] > 0)[0]; same = module == module[v]; kin = (A[:, same].sum(1))[same]; kv = A[v, same].sum()
            z[v] = (kv - kin.mean()) / kin.std() if kin.std() > 0 else 0.0; pc[v] = 1 - sum((np.sum(module[nb] == m) / len(nb)) ** 2 for m in np.unique(module[nb]))
        extra['nodes'] = pd.DataFrame(dict(node=NAMES, kind=KIND, degree=deg.astype(int), positive=(S > 0).sum(1), negative=(S < 0).sum(1), betweenness=bfull, closeness_harmonic=clo,
                                           eigenvector=eig, module=module, within_module_z=z, participation=pc))
    return o, extra

# ------------------------------------------------------------------ size-matched subsets and the permutation test
def subsets(g, B, rng, pool=None):
    """B subsets of N0 women of group g (index arrays into IDS); exercisers stratified by arm; a group of N0 women is its own single subset."""
    idx = GRP[g] if pool is None else pool
    if len(idx) <= N0: return [np.array(idx)]
    out = []
    for b in range(B):
        if g == 'Exercise' and pool is None:
            m, h = (7, 6) if b % 2 == 0 else (6, 7); out.append(np.sort(np.r_[rng.choice(GRP['MICT'], m, replace=False), rng.choice(GRP['HIIT'], h, replace=False)]))
        else: out.append(np.sort(rng.choice(idx, N0, replace=False)))
    return out
def matched_sp(task):
    g, b, idx, seed = task; rng = np.random.default_rng(seed); o, x = graph_metrics(sp_net(RAW[idx]), steps=STEPS_FULL, n_rand=30, rng=rng, curves=True, nodes=True)
    return g, b, 'SP_E176', o, x['curves'], x['nodes'].degree.values
def matched_se(task):
    g, b, idx, seed = task; theta, coef, lam = se_fit((idx, seed)); rule, e176 = se_nets(theta, coef); out = []
    for v, S in [('SE_rule', rule), ('SE_E176', e176)]:
        o, x = graph_metrics(S, steps=STEPS_FULL, n_rand=30, rng=np.random.default_rng(seed), curves=True, nodes=True); o['lambda'] = lam; out.append((g, b, v, o, x['curves'], x['nodes'].degree.values))
    return out
PERM_METRICS = ['nodes_active', 'negative_share', 'taxon_clinical_share', 'largest_component_share', 'mean_path_length', 'transitivity', 'degree_centralisation', 'betweenness_centralisation',
                'modularity', 'modules', 'assortativity', 'max_degree', 'natural_connectivity', 'rob_nc_degree', 'rob_nc_betweenness', 'rob_nc_random', 'rob_lcc_degree', 'rob_lcc_betweenness', 'rob_lcc_random']
def perm_stat(task):
    a, b, seed, permute = task; rng = np.random.default_rng(seed); ia, ib = GRP[a], GRP[b]
    if permute: allw = rng.permutation(np.r_[ia, ib]); ia, ib = allw[:len(ia)], allw[len(ia):]
    def mean_metrics(pool):
        rows = [graph_metrics(sp_net(CEN[idx]), rng=rng)[0] for idx in subsets('x', K_PERM, rng, pool=pool)]; return pd.DataFrame(rows)[PERM_METRICS].mean()
    ma, mb = mean_metrics(ia), mean_metrics(ib); return (ma - mb).values, ma.values, mb.values

if __name__ == '__main__':
    t0 = time.time(); rng = np.random.default_rng(SEED); R74 = pickle.load(open(f'{OUT}/_net74_species.pkl', 'rb')); assert list(R74['R_ex']['own']['names']) == NAMES
    # ---- full-n networks
    FULL = {}
    with Pool(2) as pool: fits = dict(zip(['MICT', 'HIIT'], pool.map(se_fit, [(GRP['MICT'], N42.SEED), (GRP['HIIT'], N42.SEED)])))
    for g in GRP:
        if g in ('Exercise', 'Control'): r = R74['R_ex' if g == 'Exercise' else 'R_co']['own']; theta, coef, lam = r['theta'], r['beta'], r['lam']
        else: theta, coef, lam = fits[g]
        rule, e176 = se_nets(np.asarray(theta, float), np.asarray(coef, float)); sp = sp_net(RAW[GRP[g]]); spp, rc = sp_net_p(RAW[GRP[g]])
        FULL[g] = dict(SE_rule=rule, SE_E176=e176, SP_E176=sp, SP_P01=spp, lam=lam, rho_crit=rc)
    assert int((FULL['Exercise']['SE_rule'][IU] != 0).sum()) == 176, 'the exercisers network must be the one of Fig. 5A'
    rows, CUR, NODES = [], {}, []
    for g in GRP:
        for v in ['SE_rule', 'SE_E176', 'SP_E176', 'SP_P01']:
            o, x = graph_metrics(FULL[g][v], steps=STEPS_FULL, n_rand=200, rng=np.random.default_rng(SEED), curves=True, nodes=True)
            rows.append(dict(group=g, n=len(GRP[g]), network=v, **o)); CUR[(g, v)] = x['curves']; NODES.append(x['nodes'].assign(group=g, network=v))
    F = pd.DataFrame(rows); write_table(F, '105_network_metrics_full'); ND = pd.concat(NODES); write_table(ND[ND.degree > 0], '105_node_centrality')
    print(F[['group', 'n', 'network', 'edges', 'nodes_active', 'negative_share', 'taxon_clinical', 'largest_component_share', 'mean_path_length', 'transitivity', 'modularity', 'modules', 'natural_connectivity', 'rob_nc_degree', 'rob_nc_random']].round(3).to_string(index=False))
    # edge overlap between the groups' own networks
    rows = []
    for v in ['SE_rule', 'SE_E176', 'SP_E176']:
        for a, b in [('Control', 'Exercise'), ('Control', 'MICT'), ('Control', 'HIIT'), ('MICT', 'HIIT')]:
            ea, eb = FULL[a][v][IU] != 0, FULL[b][v][IU] != 0; both = ea & eb; N = len(ea); k = int(both.sum())
            p = float(stats.hypergeom.sf(k - 1, N, int(ea.sum()), int(eb.sum())))
            rows.append(dict(network=v, a=a, b=b, edges_a=int(ea.sum()), edges_b=int(eb.sum()), shared=k, expected=ea.sum() * eb.sum() / N, jaccard=k / max(int((ea | eb).sum()), 1),
                             same_sign=int((FULL[a][v][IU][both] == FULL[b][v][IU][both]).sum()), P_hypergeom=p))
    write_table(pd.DataFrame(rows), '105_edge_overlap'); print(pd.DataFrame(rows).round(4).to_string(index=False)); sys.stdout.flush()
    # ---- size-matched subsets
    tasks = []
    for g in GRP:
        for b, idx in enumerate(subsets(g, B_SUB, rng)): tasks.append((g, b, idx, int(rng.integers(1 << 31))))
    with Pool(WORKERS) as pool:
        res = pool.map(matched_sp, tasks, chunksize=4); print('Spearman subsets', len(res), round(time.time() - t0), 's'); sys.stdout.flush()
        for r in pool.imap_unordered(matched_se, tasks, chunksize=1): res.extend(r)
    print('SPIEC-EASI subsets done', round(time.time() - t0), 's'); sys.stdout.flush()
    MT = pd.DataFrame([dict(group=g, subset=b, network=v, **o) for g, b, v, o, c, d in res]).sort_values(['network', 'group', 'subset']); write_table(MT, '105_network_metrics_matched')
    MCUR = {}; MDEG = {}
    for g, b, v, o, c, d in res: MCUR.setdefault((g, v), []).append(c); MDEG.setdefault((g, v), []).append(d)
    num = [c for c in MT.columns if c not in ('group', 'subset', 'network')]; rows = []
    for (v, g), d in MT.groupby(['network', 'group']):
        for m in num: rows.append(dict(network=v, group=g, metric=m, subsets=len(d), median=d[m].median(), lo=d[m].quantile(0.025), hi=d[m].quantile(0.975), mean=d[m].mean()))
    MS = pd.DataFrame(rows); write_table(MS, '105_matched_summary')
    rows = []
    for v in ['SE_rule', 'SE_E176', 'SP_E176']:
        for a, b in [('Control', 'Exercise'), ('HIIT', 'MICT'), ('Control', 'MICT'), ('Control', 'HIIT')]:
            da, db = MT[(MT.network == v) & (MT.group == a)], MT[(MT.network == v) & (MT.group == b)]
            for m in num:
                x, y = da[m].dropna().values, db[m].dropna().values
                if len(x) and len(y): rows.append(dict(network=v, a=a, b=b, metric=m, median_a=np.median(x), median_b=np.median(y), share_a_above_b=float((x[:, None] > y[None, :]).mean() + 0.5 * (x[:, None] == y[None, :]).mean())))
    write_table(pd.DataFrame(rows), '105_matched_pairwise')
    # ---- permutation tests (Spearman, equal density, arm-centred, n0 = 13)
    rows, PERM = [], {}
    with Pool(WORKERS) as pool:
        for a, b in [('Control', 'Exercise'), ('HIIT', 'MICT')]:
            obs, ma, mb = perm_stat((a, b, SEED, False)); seeds = rng.integers(1 << 31, size=N_PERM)
            null = np.array([r[0] for r in pool.map(perm_stat, [(a, b, int(s), True) for s in seeds], chunksize=5)]); PERM[(a, b)] = dict(obs=obs, null=null)
            for k, m in enumerate(PERM_METRICS):
                nk = null[:, k]; ok = np.isfinite(nk); p = (1 + np.sum(np.abs(nk[ok] - nk[ok].mean()) >= abs(obs[k] - nk[ok].mean()) - 1e-12)) / (ok.sum() + 1)
                rows.append(dict(a=a, b=b, metric=m, mean_a=ma[k], mean_b=mb[k], difference=obs[k], null_mean=nk[ok].mean(), null_sd=nk[ok].std(ddof=1), z=(obs[k] - nk[ok].mean()) / nk[ok].std(ddof=1) if nk[ok].std() > 0 else np.nan, P_perm=p, permutations=int(ok.sum())))
            print(a, 'vs', b, 'permutations done', round(time.time() - t0), 's'); sys.stdout.flush()
    PT = pd.DataFrame(rows); PT['q_BH'] = np.concatenate([bh(d.P_perm.values) for _, d in PT.groupby(['a', 'b'], sort=False)]); write_table(PT, '105_permutation_tests'); print(PT.round(4).to_string(index=False))
    # ---- robustness curves (full and matched)
    rows = []
    for (g, v), c in CUR.items():
        for att in ['degree', 'betweenness']:
            for k, s in enumerate(c['steps']): rows.append(dict(level='full', group=g, network=v, attack=att, removed=int(s), nc=c[f'nc_{att}'][k], nc_lo=np.nan, nc_hi=np.nan, lcc=c[f'lcc_{att}'][k]))
        for k, s in enumerate(c['steps']): rows.append(dict(level='full', group=g, network=v, attack='random', removed=int(s), nc=c['nc_random'][:, k].mean(), nc_lo=np.quantile(c['nc_random'][:, k], 0.025), nc_hi=np.quantile(c['nc_random'][:, k], 0.975), lcc=c['lcc_random'][:, k].mean()))
    for (g, v), L in MCUR.items():
        for att in ['degree', 'betweenness', 'random']:
            M_ = np.array([c[f'nc_{att}'] if att != 'random' else c['nc_random'].mean(0) for c in L]); Lc = np.array([c[f'lcc_{att}'] if att != 'random' else c['lcc_random'].mean(0) for c in L])
            for k, s in enumerate(L[0]['steps']): rows.append(dict(level='matched', group=g, network=v, attack=att, removed=int(s), nc=np.median(M_[:, k]), nc_lo=np.quantile(M_[:, k], 0.025), nc_hi=np.quantile(M_[:, k], 0.975), lcc=np.median(Lc[:, k])))
    write_table(pd.DataFrame(rows), '105_robustness_curves')
    # ---- hubs: degree in the full network and across the matched subsets
    rows = []
    for (g, v), L in MDEG.items():
        Dg = np.array(L); top = (np.argsort(np.argsort(-Dg, axis=1), axis=1) < 10)
        for j, nm in enumerate(NAMES): rows.append(dict(group=g, network=v, node=nm, kind=KIND[j], degree_full=int((FULL[g][v] != 0).sum(1)[j]), degree_matched_mean=Dg[:, j].mean(), top10_share=float(top[:, j].mean())))
    write_table(pd.DataFrame(rows), '105_hub_stability')
    pickle.dump(dict(FULL=FULL, CUR=CUR, MCUR=MCUR, PERM=PERM, names=NAMES, kind=KIND, GRP={g: [IDS[i] for i in v] for g, v in GRP.items()}), open(f'{OUT}/_net105.pkl', 'wb'))
    print('done', round(time.time() - t0), 's')
