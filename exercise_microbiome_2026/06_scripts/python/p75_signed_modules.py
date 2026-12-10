"""p75_signed_modules.py — signed module detection for the change networks, and a finer stability-threshold scan (PI 2026-10-22 23:11).

Why signed.  The modules so far (p69/p73) came from Leiden on the unsigned graph: a negative edge pulled two nodes together exactly as a
positive one did, so a module could hold variables that move in opposite directions.  Here edges carry a sign (sign of the partial coefficient
β in the subsample fits in which the edge was selected, p42 'sign'; 2026-12-07) and a weight (θ, the edge's StARS stability), and modules maximise the signed modularity of Gómez, Jensen & Arenas (2009) / Traag & Bruggeman
(2009):
    Q = [ 2w⁺·Q⁺ − 2w⁻·Q⁻ ] / (2w⁺ + 2w⁻),   Q± = (1/2w±) Σ_ij [ w±_ij − γ k±_i k±_j / 2w± ] δ(c_i, c_j)
i.e. positive edges are rewarded inside a module and negative edges are rewarded between modules.  Optimiser: Louvain local moving with the
signed gain + aggregation, then a Leiden-type refinement (a module is split into the parts its within-module positive edges connect), 20
restarts, best Q kept.  As before, the resolution γ is lowered from 1.0 until there are at most 5 modules of ≥ 3 nodes; smaller groups are
merged into the module they share the most positive weight with (nodes with only negative ties stay unassigned, grey).

θ scan (0.40–0.66 in steps of 0.01) per network: nodes, edges, largest-component share, signed Q, its Z against a sign- and degree-preserving
null (positive and negative edges rewired separately, 20 rewirings), partition stability (mean pairwise ARI over 10 restarts) and sign
consistency (share of edges that are positive-within or negative-between modules).  θ* = among thresholds that keep ≥ 85 % of the nodes in
the largest component and at least as many edges as nodes, the one with the best mean rank of Z, ARI and sign consistency.
Outputs: 05_output/75_theta_scan_<level>.tsv, 75_theta_choice.tsv; figure 03_figure_panels/Figure5/network/theta_scan_<level> (jpg/svg).
Usage: python3 p75_signed_modules.py species genus"""
import os, sys, pickle
from p00_setup import *
import networkx as nx
from sklearn.metrics import adjusted_rand_score

# ------------------------------------------------------------------ signed Louvain + refinement
def _signed_gain_arrays(Wp, Wn):
    kp, kn = Wp.sum(1), Wn.sum(1); mp, mn = Wp.sum() / 2, Wn.sum() / 2
    return kp, kn, max(mp, 1e-12), max(mn, 1e-12)
def signed_Q(Wp, Wn, comm, gamma=1.0):
    kp, kn, mp, mn = _signed_gain_arrays(Wp, Wn); same = comm[:, None] == comm[None, :]
    qp = ((Wp - gamma * np.outer(kp, kp) / (2 * mp)) * same).sum() if Wp.sum() > 0 else 0.0
    qn = ((Wn - gamma * np.outer(kn, kn) / (2 * mn)) * same).sum() if Wn.sum() > 0 else 0.0
    return float((qp - qn) / (2 * mp + 2 * mn))
def _local_moving(Wp, Wn, comm, gamma, rng):
    n = len(comm); kp, kn, mp, mn = _signed_gain_arrays(Wp, Wn)
    Kp = np.bincount(comm, weights=kp, minlength=n).astype(float); Kn = np.bincount(comm, weights=kn, minlength=n).astype(float)
    improved, moved = True, False
    while improved:
        improved = False
        for i in rng.permutation(n):
            ci = comm[i]; Kp[ci] -= kp[i]; Kn[ci] -= kn[i]
            nb = comm[((Wp[i] > 0) | (Wn[i] > 0)) & (np.arange(n) != i)]
            cands = np.unique(np.concatenate([[ci], nb]))
            def gain(c):
                m = (comm == c) & (np.arange(n) != i)
                return (Wp[i, m].sum() - gamma * kp[i] * Kp[c] / (2 * mp)) - (Wn[i, m].sum() - gamma * kn[i] * Kn[c] / (2 * mn))
            g = np.array([gain(c) for c in cands]); g_cur = g[list(cands).index(ci)]
            empties = np.setdiff1d(np.arange(n), np.delete(comm, i))                       # an empty community has gain 0
            best, bg = ci, g_cur
            if g.max() > bg + 1e-12: best, bg = cands[int(np.argmax(g))], g.max()
            if 0.0 > bg + 1e-12 and len(empties): best, bg = (ci if ci in empties else empties[0]), 0.0
            comm[i] = best; Kp[best] += kp[i]; Kn[best] += kn[i]
            if best != ci: improved = moved = True
    return comm, moved
def _refine(Wp, comm):
    """split every community into the components of its within-community positive edges (Leiden-type well-connectedness)."""
    out = np.full(len(comm), -1); nxt = 0
    for c in np.unique(comm):
        idx = np.where(comm == c)[0]; G = nx.Graph(); G.add_nodes_from(idx)
        G.add_edges_from((a, b) for a in idx for b in idx if a < b and Wp[a, b] > 0)
        for cc in nx.connected_components(G):
            out[list(cc)] = nxt; nxt += 1
    return out
def signed_louvain(Wp, Wn, gamma=1.0, seed=0, levels=10):
    rng = np.random.default_rng(seed); n = len(Wp); node_comm = np.arange(n); Ap, An = Wp.copy(), Wn.copy(); members = [[i] for i in range(n)]
    for _ in range(levels):
        comm = np.arange(len(Ap)); comm, moved = _local_moving(Ap, An, comm, gamma, rng)
        _, comm = np.unique(comm, return_inverse=True)
        for g, mem in enumerate(members): node_comm[mem] = comm[g]
        if not moved: break
        k = comm.max() + 1; P = np.zeros((len(Ap), k)); P[np.arange(len(Ap)), comm] = 1
        Ap, An = P.T @ Ap @ P, P.T @ An @ P; members = [list(np.where(node_comm == c)[0]) for c in range(k)]
    return _refine(Wp, node_comm)
def best_partition(Wp, Wn, gamma, restarts=20, seed0=0):
    best, bq, parts = None, -np.inf, []
    for s in range(restarts):
        c = signed_louvain(Wp, Wn, gamma, seed=seed0 + s); q = signed_Q(Wp, Wn, c, gamma); parts.append(c)
        if q > bq: best, bq = c, q
    return best, bq, parts
def merge_small_signed(Wp, comm, min_size=3):
    comm = comm.copy()
    for _ in range(10):
        sizes = np.bincount(comm); big = np.where(sizes >= min_size)[0]; changed = False
        for i in range(len(comm)):
            if sizes[comm[i]] >= min_size: continue
            w = {b: Wp[i, comm == b].sum() for b in big}; w = {b: x for b, x in w.items() if x > 0}
            if w:
                b = max(w, key=w.get)
                if b != comm[i]: comm[i] = b; changed = True
        if not changed: break
    sizes = np.bincount(comm); order = sorted(np.where(sizes >= min_size)[0], key=lambda b: -sizes[b]); mp = {b: k for k, b in enumerate(order)}
    return np.array([mp.get(c, -1) for c in comm])
def signed_modules(Wp, Wn, max_mod=5, min_size=3, restarts=20):
    for g in [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1]:
        best, _, parts = best_partition(Wp, Wn, g, restarts); mem = merge_small_signed(Wp, best, min_size)
        if len(set(mem[mem >= 0])) <= max_mod: break
    # still more than max_mod modules at the lowest resolution (the graph has fallen apart into pieces): merge the smallest module into the
    # module it shares the largest net positive weight with (positive − negative), while such a module exists
    while len(set(mem[mem >= 0])) > max_mod:
        mods = sorted(set(mem[mem >= 0]), key=lambda m: (mem == m).sum()); merged = False
        for m in mods:
            net = {o: Wp[np.ix_(mem == m, mem == o)].sum() - Wn[np.ix_(mem == m, mem == o)].sum() for o in set(mem[mem >= 0]) if o != m}
            net = {o: x for o, x in net.items() if x > 0}
            if net: mem[mem == m] = max(net, key=net.get); merged = True; break
        if not merged: break
    sizes = {m: (mem == m).sum() for m in set(mem[mem >= 0])}; order = sorted(sizes, key=lambda m: -sizes[m]); mp = {m: k for k, m in enumerate(order)}
    mem = np.array([mp.get(m, -1) for m in mem])
    lab = mem.copy(); lab[lab < 0] = lab.max() + 1 + np.arange((lab < 0).sum())         # unassigned as singletons for Q
    return mem, g, signed_Q(Wp, Wn, lab, 1.0), parts

def esign(d):
    """sign of an edge: its sign in the subsample fits when the graph carries it ('sign', p42), otherwise the sign of β (0 counted as positive)."""
    s = d.get('sign', 0); return int(s) if s else (1 if d['beta'] >= 0 else -1)
def weight_mats(H, nodes):
    ix = {v: i for i, v in enumerate(nodes)}; n = len(nodes); Wp = np.zeros((n, n)); Wn = np.zeros((n, n))
    for u, v, d in H.edges(data=True):
        i, j = ix[u], ix[v]; w = float(d['theta'])
        if esign(d) > 0: Wp[i, j] = Wp[j, i] = w
        else: Wn[i, j] = Wn[j, i] = w
    return Wp, Wn
def sign_consistency(H, mem):
    ok = sum(1 for u, v, d in H.edges(data=True) if (mem[u] == mem[v] and mem[u] >= 0) == (esign(d) > 0)); return ok / max(H.number_of_edges(), 1)

# ------------------------------------------------------------------ θ scan
def scan(level, thetas=np.round(np.arange(0.40, 0.661, 0.01), 2), n_null=20):
    R = pickle.load(open(f'{OUT}/_net74_{level}.pkl', 'rb')); EX = R['R_ex']['own']; names = list(EX['names']); TH, BE = EX['theta'], EX['beta']; iu = np.triu_indices(len(names), 1)
    SG = EX.get('sign'); rows = []                    # sign of every pair in the subsample fits (None with a cache written before 2026-12-07)
    for t in thetas:
        H = nx.Graph()
        for i, j in zip(*iu):
            if TH[i, j] >= t - 1e-9: H.add_edge(names[i], names[j], theta=float(TH[i, j]), beta=float(BE[i, j]), sign=int(SG[i, j]) if SG is not None else 0)
        nodes = sorted(H.nodes); Wp, Wn = weight_mats(H, nodes)
        mem_arr, g, Q, parts = signed_modules(Wp, Wn); mem = dict(zip(nodes, mem_arr))
        ari = np.mean([adjusted_rand_score(parts[a], parts[b]) for a in range(len(parts)) for b in range(a + 1, len(parts))])
        nulls = []
        for s in range(n_null):
            Hp = nx.Graph([(u, v) for u, v, d in H.edges(data=True) if esign(d) > 0]); Hn = nx.Graph([(u, v) for u, v, d in H.edges(data=True) if esign(d) < 0])
            for G_ in (Hp, Hn):
                E = G_.number_of_edges()
                try: nx.double_edge_swap(G_, nswap=2 * E, max_tries=50 * E + 10, seed=s)
                except Exception: pass
            Hr = nx.Graph(); Hr.add_nodes_from(nodes)
            Hr.add_edges_from((u, v, dict(theta=1.0, beta=1.0)) for u, v in Hp.edges()); Hr.add_edges_from((u, v, dict(theta=1.0, beta=-1.0)) for u, v in Hn.edges() if not Hr.has_edge(u, v))
            Wp_, Wn_ = weight_mats(Hr, nodes); b, q, _ = best_partition(Wp_, Wn_, g, 4, seed0=100 + s); nulls.append(q)
        Wp1 = (Wp > 0).astype(float); Wn1 = (Wn > 0).astype(float); bq_obs = best_partition(Wp1, Wn1, g, 8)[1]   # unweighted, comparable with the null
        comps = list(nx.connected_components(H)); lc = max(len(c) for c in comps)
        rows.append(dict(level=level, theta=t, nodes=H.number_of_nodes(), edges=H.number_of_edges(), largest_component_share=lc / H.number_of_nodes(),
                         taxon_clinical=sum(1 for u, v in H.edges() if (u in R['VARS']) != (v in R['VARS'])), negative_share=np.mean([esign(d) < 0 for *_, d in H.edges(data=True)]),
                         n_modules=len(set(mem_arr[mem_arr >= 0])), resolution=g, Q_signed=Q, Q_unweighted=bq_obs, Q_null=np.mean(nulls), Q_null_sd=np.std(nulls, ddof=1),
                         Z_Q=(bq_obs - np.mean(nulls)) / np.std(nulls, ddof=1) if np.std(nulls) > 0 else np.nan, ARI=ari, sign_consistency=sign_consistency(H, mem)))
        print(level, t, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[-1].items() if k not in ('level', 'theta')}, flush=True)
    return pd.DataFrame(rows)
def choose(S):
    ok = S[(S.largest_component_share >= 0.85) & (S.edges >= S.nodes)].copy()
    if ok.empty: ok = S.copy()
    ok['score'] = ok[['Z_Q', 'ARI', 'sign_consistency']].rank(ascending=False).mean(1)
    return float(ok.sort_values(['score', 'theta']).iloc[0].theta), ok

def plot_scan(S, level, t_star):
    fig = new_fig(180, 92); gs = fig.add_gridspec(2, 3, left=0.06, right=0.99, top=0.86, bottom=0.1, wspace=0.38, hspace=0.6)
    panels = [('edges', 'edges kept (nodes dashed)'), ('largest_component_share', 'largest connected share'), ('Z_Q', 'Z of signed Q vs null'),
              ('ARI', 'partition stability (mean ARI)'), ('sign_consistency', '+ within / − between modules'), ('n_modules', 'modules (≤ 5 of ≥ 3)')]
    for k, (col, yl) in enumerate(panels):
        ax = fig.add_subplot(gs[k // 3, k % 3]); ax.plot(S.theta, S[col], color='#2A6F97', lw=0.9, marker='o', ms=2)
        if col == 'edges': ax.plot(S.theta, S.nodes, color='#2A6F97', lw=0.7, ls='--')
        if col == 'Z_Q': ax.axhspan(-2, 2, color='#EEEEEE', zorder=0)
        if col == 'largest_component_share': ax.axhline(0.85, color='#BBBBBB', lw=0.6, ls=':')
        ax.axvline(t_star, color='#C8382C', lw=0.8, ls='--'); ax.set_xlabel('stability threshold θ', fontsize=5.4); ax.set_ylabel(yl, fontsize=5.4); ax.tick_params(labelsize=4.8, length=2)
        for s in ['top', 'right']: ax.spines[s].set_visible(False)
    fig.text(0.06, 0.975, f'{level.capitalize()}-level SPIEC-EASI change network, exercisers: θ scan with signed modules (positive edges within, negative between).  θ* = {t_star:.2f} (red): largest component ≥ 85 % of nodes, edges ≥ nodes, best mean rank of Z, ARI and sign consistency.', fontsize=5.2, va='top', wrap=True)
    save_panel(fig, f'theta_scan_{level}', folder=os.path.join(PANELS, 'Figure5', 'network')); plt.close(fig)

if __name__ == '__main__':
    choice = []
    for level in [a for a in sys.argv[1:] if a in ('species', 'genus')] or ['species', 'genus']:
        S = scan(level); S.to_csv(f'{OUT}/75_theta_scan_{level}.tsv', sep='\t', index=False)
        t_star, ok = choose(S); plot_scan(S, level, t_star); choice.append(dict(level=level, theta_star=t_star)); print(level, 'θ* =', t_star)
        f = f'{OUT}/75_theta_choice.tsv'; old = pd.read_csv(f, sep='\t') if os.path.exists(f) else pd.DataFrame(columns=['level', 'theta_star'])
        pd.concat([old[old.level != level], pd.DataFrame([choice[-1]])]).to_csv(f, sep='\t', index=False)
    print('done')
