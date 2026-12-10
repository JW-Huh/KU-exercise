"""p05_networks.py — SparCC co-abundance networks (Friedman & Alm 2012; pure-numpy implementation), greedy-modularity
modules, module scores (mean CLR of members), module tests and module–clinical correlations. Run at genus (main),
species and ASV level (supplement).  Writes tables and the _networks.pkl cache; the drawing helpers kept here
(draw_network, draw_module_heatmap, draw_module_forest) are used by p16_networks2.py (Fig3B_alt) and p10 / p12 (Fig. S13)."""
import pickle, networkx as nx
from p00_setup import *
from networkx.algorithms.community import greedy_modularity_communities

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb'))
subj, sm = D['subj'], D['sm']; ids = subj.index; grp = subj.Group
PREV_NET, ABUND_NET = 0.5, 0.001          # taxa kept for networks: prevalence >= 50 % and mean relative abundance >= 0.1 %
N_DIR, X_ITER, TH = 20, 10, 0.1            # SparCC: Dirichlet draws, exclusion iterations, exclusion threshold
NPERM_SPARCC = 200                         # permutations for SparCC P values
EDGE_R, EDGE_P = 0.30, 0.05                # edge definition
MIN_MODULE = 4

# ------------------------------------------------------------------ SparCC
def _basis_corr(F, excluded):
    """F: samples x D fractions. excluded: boolean D x D matrix of pairs excluded from basis-variance estimation."""
    L = np.log(F); Dn = L.shape[1]
    T = np.var(L[:, :, None] - L[:, None, :], axis=0, ddof=1)      # variation matrix
    Te = np.where(excluded, 0, T); n_ex = excluded.sum(axis=1)
    M = np.ones((Dn, Dn)) + np.diag(np.full(Dn, Dn - 2.0))
    M = np.where(excluded, 0, M); np.fill_diagonal(M, Dn - 2 - n_ex + 1)  # (D-1) - n_excluded_i ... see Friedman & Alm eq. (12)
    t = Te.sum(axis=1)
    w2 = np.linalg.solve(M, t); w2 = np.clip(w2, 1e-12, None); w = np.sqrt(w2)
    R = (w2[:, None] + w2[None, :] - T) / (2 * np.outer(w, w)); np.fill_diagonal(R, 1); R = np.clip(R, -1, 1)
    return R

def sparcc_once(F):
    Dn = F.shape[1]; excluded = np.zeros((Dn, Dn), bool); R = _basis_corr(F, excluded)
    for _ in range(X_ITER):
        A = np.abs(R).copy(); np.fill_diagonal(A, 0); A[excluded] = 0
        i, j = np.unravel_index(np.argmax(A), A.shape)
        if A[i, j] < TH: break
        excluded[i, j] = excluded[j, i] = True
        if excluded.sum(axis=1).max() >= Dn - 3: break
        R = _basis_corr(F, excluded)
    return R

def sparcc(counts, seed=1):
    """counts: samples x taxa. Returns the median correlation over N_DIR Dirichlet draws."""
    rng = np.random.default_rng(seed); X = counts.values.astype(float); Rs = []
    for _ in range(N_DIR):
        F = np.vstack([rng.dirichlet(x + 1) for x in X]); Rs.append(sparcc_once(F))
    return np.median(Rs, axis=0)

def sparcc_pvalues(counts, R0, nperm=NPERM_SPARCC, seed=2):
    rng = np.random.default_rng(seed); X = counts.values.copy(); cnt = np.zeros_like(R0)
    for k in range(nperm):
        Xp = np.column_stack([rng.permutation(X[:, j]) for j in range(X.shape[1])])
        Rp = sparcc(pd.DataFrame(Xp), seed=1000 + k); cnt += (np.abs(Rp) >= np.abs(R0))
    return (cnt + 1) / (nperm + 1)

def network_taxa(level):
    cnt = D['counts'][level]; rel = (cnt / cnt.sum())
    keep = ((cnt > 0).mean(axis=1) >= PREV_NET) & (rel.mean(axis=1) >= ABUND_NET)
    return list(cnt.index[keep])

def build_network(level, samples=None, nperm=NPERM_SPARCC, seed=1):
    taxa = network_taxa(level); cnt = D['counts'][level].loc[taxa]
    cnt = cnt if samples is None else cnt[samples]
    X = cnt.T; R = sparcc(X, seed=seed); P = sparcc_pvalues(X, R, nperm=nperm, seed=seed + 1)
    R = pd.DataFrame(R, index=taxa, columns=taxa); P = pd.DataFrame(P, index=taxa, columns=taxa)
    edges = []
    for i in range(len(taxa)):
        for j in range(i + 1, len(taxa)):
            if abs(R.iat[i, j]) >= EDGE_R and P.iat[i, j] < EDGE_P: edges.append((taxa[i], taxa[j], R.iat[i, j], P.iat[i, j]))
    E = pd.DataFrame(edges, columns=['taxon1', 'taxon2', 'sparcc_r', 'P'])
    return R, P, E

def modules_from_edges(E, taxa):
    G = nx.Graph(); G.add_nodes_from(taxa)
    for _, e in E.iterrows(): G.add_edge(e.taxon1, e.taxon2, weight=abs(e.sparcc_r), r=e.sparcc_r)
    Gpos = nx.Graph(); Gpos.add_nodes_from(taxa)
    for _, e in E[E.sparcc_r > 0].iterrows(): Gpos.add_edge(e.taxon1, e.taxon2, weight=e.sparcc_r)
    comms = list(greedy_modularity_communities(Gpos, weight='weight'))
    comms = sorted([c for c in comms if len(c) >= MIN_MODULE], key=lambda c: -len(c))
    mod = {}
    for k, c in enumerate(comms):
        for t in c: mod[t] = f'M{k+1}'
    Q = nx.algorithms.community.modularity(Gpos, [c for c in comms] + [{t} for t in taxa if t not in mod]) if len(comms) else np.nan
    return G, mod, Q

def module_scores(level, mod):
    C = D['clr'][level]; S = {}
    for m in sorted(set(mod.values()), key=lambda s: int(s[1:])):
        members = [t for t, mm in mod.items() if mm == m]; S[m] = C[members].mean(axis=1)
    return pd.DataFrame(S)

def module_tests(MS):
    rows = []
    for m in MS.columns:
        b = MS.loc['B' + ids, m].values; a = MS.loc['A' + ids, m].values; d = a - b; r = dict(module=m)
        for g in GROUPS + ['Exercise']:
            mk = ((grp != 'Control') if g == 'Exercise' else (grp == g)).values; pt = paired_test(a[mk], b[mk])
            r[f'd_{g}'] = pt['mean_change']; r[f'Ppaired_{g}'] = pt['p_wilcoxon']; r[f'd_lo_{g}'] = d[mk].mean() - 1.96 * d[mk].std(ddof=1) / np.sqrt(mk.sum()); r[f'd_hi_{g}'] = d[mk].mean() + 1.96 * d[mk].std(ddof=1) / np.sqrt(mk.sum())
        res = ancova_contrasts(a, b, grp)
        for k, (est, se, lo, hi, p) in res.items(): r[f'est_{k}'] = est; r[f'lo_{k}'] = lo; r[f'hi_{k}'] = hi; r[f'P_{k}'] = p
        rows.append(r)
    return pd.DataFrame(rows)

CLIN_FOCUS = ['SBP', 'DBP', 'FMD', 'PWV_mean', 'HR', 'SV', 'VO2peak', 'Time_to_exhaustion', 'Grip_mean', 'Sit_ups', 'BMI', 'Body_fat_pct', 'Skeletal_muscle_mass', 'Waist_circumference',
              'Glucose', 'HbA1c', 'Insulin', 'LDL', 'HDL', 'TG', 'CRP', 'IL_6', 'TNF_alpha', 'Fibrinogen', 'Homocysteine', 'Leptin', 'Adiponectin', 'Hb', 'Hct', 'Monocyte', 'Lymphocyte']
IDX_NAMES = list(CLN['INDEX'])
def module_clinical(MS, subset=None):
    """Spearman correlation between Δ module score and Δ clinical variable / Δ composite index (participants = all or exercisers)."""
    sub = ids if subset is None else ids[grp != 'Control']
    dM = pd.DataFrame(MS.loc['A' + sub].values - MS.loc['B' + sub].values, index=sub, columns=MS.columns)
    dC = pd.concat([CLN['delta'].loc[sub, CLIN_FOCUS], CLN['idx_delta'].loc[sub]], axis=1)
    rho, pv = spearman_matrix(dM.values, dC.values)
    R = pd.DataFrame(rho, index=MS.columns, columns=dC.columns); P = pd.DataFrame(pv, index=MS.columns, columns=dC.columns)
    Q = pd.DataFrame(bh(P.values.ravel()).reshape(P.shape), index=P.index, columns=P.columns)
    return R, P, Q

# ================================================================ drawing helpers (used by p16 / p10 / p12)
MODCOL = ['#1B9E77', '#D95F02', '#7570B3', '#E7298A', '#66A61E', '#E6AB02', '#A6761D', '#666666']

def _repel_labels(ax, texts, nodes_xy, iters=200, pad=0.012):
    """Tiny label-repel: pushes overlapping label boxes apart (data units; axes assumed ~[-1.2,1.2])."""
    fig = ax.figure; fig.canvas.draw(); inv = ax.transData.inverted()
    boxes = [t.get_window_extent().transformed(inv) for t in texts]
    xy = np.array([[(b.x0 + b.x1) / 2, (b.y0 + b.y1) / 2] for b in boxes]); wh = np.array([[b.width + pad, b.height + pad] for b in boxes])
    for _ in range(iters):
        move = np.zeros_like(xy)
        for i in range(len(xy)):
            for j in range(i + 1, len(xy)):
                d = xy[i] - xy[j]; ov = (wh[i] + wh[j]) / 2 - np.abs(d)
                if ov[0] > 0 and ov[1] > 0:
                    if ov[0] < ov[1]: s_ = np.sign(d[0]) or 1; move[i, 0] += s_ * ov[0] / 2; move[j, 0] -= s_ * ov[0] / 2
                    else: s_ = np.sign(d[1]) or 1; move[i, 1] += s_ * ov[1] / 2; move[j, 1] -= s_ * ov[1] / 2
        for i in range(len(xy)):
            d = xy[i] - nodes_xy; dist = np.hypot(d[:, 0], d[:, 1]); close = dist < 0.05
            if close.any(): move[i] += (d[close] / (dist[close][:, None] + 1e-9)).sum(axis=0) * 0.01
        if np.abs(move).max() < 1e-4: break
        xy += move * 0.5
    for t, p in zip(texts, xy): t.set_position(p)

def draw_network(fig, spec, G, mod, R, level, layout='circular', seed=7, label_fs=4.6):
    """Co-abundance network. layout='circular': nodes on a circle grouped by module (labels radial, never overlap);
    layout='spring': force-directed layout started from module centroids, labels repelled. Edge colour: red = positive, blue = negative
    SparCC correlation; width ∝ |r|; node size ∝ mean relative abundance; node colour = module (grey = not in a module ≥ MIN_MODULE)."""
    ax = fig.add_subplot(spec); ax.axis('off'); ax.set_aspect('equal')
    H = G.copy(); H.remove_nodes_from([n for n in G.nodes if G.degree(n) == 0]); nodes = list(H.nodes)
    mods = sorted(set(mod.values()), key=lambda s: int(s[1:])); mcol = dict(zip(mods, MODCOL[:len(mods)]))
    cnt = D['counts'][level]; rel = (cnt / cnt.sum()).loc[nodes].mean(axis=1)
    if layout == 'circular':
        order = sorted(nodes, key=lambda n: (int(mod.get(n, 'M99')[1:]), -H.degree(n)))
        ang = {n: 2 * np.pi * i / len(order) + np.pi / 2 for i, n in enumerate(order)}
        pos = {n: np.array([np.cos(ang[n]), np.sin(ang[n])]) for n in order}
        for u, v, d in sorted(H.edges(data=True), key=lambda e: abs(e[2]['r'])):
            p0, p1 = pos[u], pos[v]; mid = (p0 + p1) / 2 * 0.25        # quadratic Bezier bending towards the centre
            t = np.linspace(0, 1, 30)[:, None]; curve = (1 - t) ** 2 * p0 + 2 * (1 - t) * t * mid + t ** 2 * p1
            ax.plot(curve[:, 0], curve[:, 1], color='#B2182B' if d['r'] > 0 else '#2166AC', lw=0.3 + 1.4 * abs(d['r']), alpha=0.35 if abs(d['r']) < 0.5 else 0.6, zorder=1)
        for n in order:
            ax.scatter(*pos[n], s=10 + 55 * np.sqrt(rel[n] / rel.max()), color=mcol.get(mod.get(n), '#CCCCCC'), edgecolor='white', lw=0.4, zorder=3)
            a = np.degrees(ang[n]); flip = 90 < a % 360 < 270; r0 = 1.07
            rich_text(ax, r0 * np.cos(ang[n]), r0 * np.sin(ang[n]), n, rotation=a - 180 if flip else a, ha='right' if flip else 'left', va='center', fontsize=label_fs, color=mcol.get(mod.get(n), '#777777'))
        ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.75, 1.75)
    else:
        rng = np.random.default_rng(seed); cent = {m: np.array([np.cos(2 * np.pi * i / len(mods)), np.sin(2 * np.pi * i / len(mods))]) for i, m in enumerate(mods)}
        init = {n: cent.get(mod.get(n), np.zeros(2)) * 0.7 + rng.normal(0, 0.12, 2) for n in nodes}
        Hp = nx.Graph(); Hp.add_nodes_from(nodes); Hp.add_weighted_edges_from([(u, v, abs(d['r'])) for u, v, d in H.edges(data=True) if d['r'] > 0])
        pos = nx.spring_layout(Hp, pos=init, weight='weight', k=0.42, iterations=120, seed=seed)
        for u, v, d in H.edges(data=True):
            ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color='#B2182B' if d['r'] > 0 else '#2166AC', lw=0.3 + 1.4 * abs(d['r']), alpha=0.4, zorder=1)
        ax.scatter([pos[n][0] for n in nodes], [pos[n][1] for n in nodes], s=[10 + 55 * np.sqrt(rel[n] / rel.max()) for n in nodes], c=[mcol.get(mod.get(n), '#CCCCCC') for n in nodes], edgecolor='white', lw=0.4, zorder=3)
        texts = [ax.text(pos[n][0], pos[n][1] + 0.03, n, fontsize=label_fs, ha='center', va='bottom', zorder=4) for n in nodes]     # plain proxies for the repel step
        ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); _repel_labels(ax, texts, np.array([pos[n] for n in nodes]))
        for t, n in zip(texts, nodes):
            p = t.get_position()
            if np.hypot(p[0] - pos[n][0], p[1] - pos[n][1]) > 0.08: ax.plot([p[0], pos[n][0]], [p[1], pos[n][1]], color='#999999', lw=0.3, zorder=2)
            rich_text(ax, *p, n, ha='center', va='bottom', fontsize=label_fs, zorder=4); t.remove()          # redraw as rich text (italic runs, Illustrator-safe)
    h = [matplotlib.lines.Line2D([], [], marker='o', color=mcol[m], ls='none', ms=5, label=f'{m} ({sum(1 for t in mod.values() if t == m)} taxa)') for m in mods]
    h += [matplotlib.lines.Line2D([], [], color='#B2182B', lw=1.2, label='positive SparCC r'), matplotlib.lines.Line2D([], [], color='#2166AC', lw=1.2, label='negative SparCC r')]
    ax.legend(handles=h, loc='lower left', fontsize=5.2, handlelength=1, labelspacing=0.3, borderaxespad=0, frameon=False)
    return ax, pos

def draw_module_heatmap(fig, spec, MS, level):
    """Mean module score (z-scored across all 86 samples) per group x time."""
    ax = fig.add_subplot(spec); Z = (MS - MS.mean()) / MS.std(ddof=1); cols = []; vals = []
    for g in GROUPS:
        for t in ['Before', 'After']:
            s = sm.index[(sm.Group == g) & (sm.Time == t)]; cols.append(f'{g}\n{t}'); vals.append(Z.loc[s].mean().values)
    M = np.array(vals).T; im = ax.imshow(M, cmap='RdBu_r', vmin=-0.6, vmax=0.6, aspect='auto')
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, fontsize=5.5); ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(MS.columns, fontsize=6.5)
    for j in (1.5, 3.5): ax.axvline(j, color='white', lw=2)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]): ax.text(j, i, f'{M[i,j]:+.2f}', ha='center', va='center', fontsize=5, color='white' if abs(M[i, j]) > 0.35 else 'black')
    ax.tick_params(length=0); ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03); cb.set_label('Module score (mean z)', fontsize=6); cb.ax.tick_params(labelsize=5.5)
    return ax

def draw_module_forest(fig, spec, MT):
    ax = fig.add_subplot(spec); n = len(MT); y = np.arange(n)[::-1]; off = {'MICT_vs_C': 0.22, 'HIIT_vs_C': 0, 'Ex_vs_C': -0.22}; gl = {'MICT_vs_C': 'MICT', 'HIIT_vs_C': 'HIIT', 'Ex_vs_C': 'Exercise'}
    for i, (_, r) in enumerate(MT.iterrows()):
        for k in off:
            g = gl[k]; yy = y[i] + off[k]; ax.plot([r[f'lo_{k}'], r[f'hi_{k}']], [yy, yy], color=COL[g], lw=0.8)
            ax.scatter([r[f'est_{k}']], [yy], marker=MARK.get(g, 'D'), s=13, facecolor=COL[g] if r[f'P_{k}'] < 0.05 else 'white', edgecolor=COL[g], lw=0.8, zorder=3)
        ax.text(1.02, y[i], f"paired P: Ex {r.Ppaired_Exercise:.3f} | C {r.Ppaired_Control:.2f}", transform=ax.get_yaxis_transform(), fontsize=5, va='center', color='#444444')
    ax.set_yticks(y); ax.set_yticklabels(MT.module, fontsize=6.5); ax.axvline(0, ls='--', lw=0.6, color='black'); ax.tick_params(axis='y', length=0)
    ax.set_xlabel('Module score: difference vs control at week 12\n(baseline-adjusted, 95% CI; filled: P < 0.05)', fontsize=6)
    h = [matplotlib.lines.Line2D([], [], marker=MARK.get(g, 'D'), color=COL[g], ls='none', ms=4, label=f'{g} vs control') for g in ['MICT', 'HIIT', 'Exercise']]
    ax.legend(handles=h, loc='lower left', fontsize=5.2, handlelength=1); ax.set_ylim(-0.7, n - 0.3)
    return ax

import sys, os
if __name__ == '__main__':
    results = {}; FIGS_ONLY = '--figs-only' in sys.argv and os.path.exists(f'{OUT}/_networks.pkl')
    cached = pickle.load(open(f'{OUT}/_networks.pkl', 'rb')) if FIGS_ONLY else {}
    for level in ['Genus', 'Species', 'ASV']:
        taxa = network_taxa(level); print(level, 'network taxa:', len(taxa), flush=True)
        if FIGS_ONLY: R, P, E = cached[level]['R'], cached[level]['P'], cached[level]['E']
        else: R, P, E = build_network(level)
        G, mod, Q = modules_from_edges(E, taxa)
        print(f'  edges {len(E)} (pos {int((E.sparcc_r>0).sum())}), modules {len(set(mod.values()))}, modularity {Q:.2f}', flush=True)
        MS = module_scores(level, mod); MT = module_tests(MS); RC, PC, QC = module_clinical(MS); RCe, PCe, QCe = module_clinical(MS, subset='ex')
        results[level] = dict(R=R, P=P, E=E, mod=mod, Q=Q, MS=MS, MT=MT, RC=RC, PC=PC, QC=QC, RCe=RCe, PCe=PCe, QCe=QCe)
        E.to_csv(f'{OUT}/05_network_edges_{level}.tsv', sep='\t', index=False)
        pd.DataFrame({'taxon': list(mod), 'module': list(mod.values())}).sort_values('module').to_csv(f'{OUT}/05_network_modules_{level}.tsv', sep='\t', index=False)
        MT.to_csv(f'{OUT}/05_module_tests_{level}.tsv', sep='\t', index=False)
        pd.concat([RC.T.add_prefix('rho_'), PC.T.add_prefix('P_'), QC.T.add_prefix('q_')], axis=1).reset_index().rename(columns={'index': 'Variable'}).to_csv(f'{OUT}/05_module_clinical_correlations_{level}.tsv', sep='\t', index=False)
        print(MT[['module', 'd_Exercise', 'Ppaired_Exercise', 'd_Control', 'Ppaired_Control', 'est_Ex_vs_C', 'P_Ex_vs_C', 'P_MICT_vs_C', 'P_HIIT_vs_C']].round(3).to_string())
        print('  module-clinical q<0.1:', int((QC < 0.1).sum().sum()), '| exercisers q<0.1:', int((QCe < 0.1).sum().sum()))
    pickle.dump(results, open(f'{OUT}/_networks.pkl', 'wb'))
    print('network tables written')
