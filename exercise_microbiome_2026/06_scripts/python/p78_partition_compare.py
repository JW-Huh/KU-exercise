"""p78_partition_compare.py — signed modularity (p75) vs Balanced SBM, signed SBM and plain SBM (p77) on the species (θ 0.47) and genus (θ 0.45)
SPIEC-EASI change networks of the exercisers, full and pruned.  Output 05_output/78_partition_compare.tsv (one row per network × method),
78_partition_cv.tsv (network cross-validation curves), 78_partition_ARI.tsv (pairwise agreement) and 78_partition_members.tsv (node → module per method)."""
import sys, pickle
from p00_setup import *
import networkx as nx
from sklearn.metrics import adjusted_rand_score
import p75_signed_modules as S75, p77_sbm_partitions as P77

NETS = [('species', 0.47), ('genus', 0.45)]
def graph(level, t):
    R = pickle.load(open(f'{OUT}/_net74_{level}.pkl', 'rb')); EX = R['R_ex']['own']; names = list(EX['names']); TH, BE, SG = EX['theta'], EX['beta'], EX.get('sign')
    H = nx.Graph(); iu = np.triu_indices(len(names), 1)
    for i, j in zip(*iu):
        if TH[i, j] >= t - 1e-9: H.add_edge(names[i], names[j], theta=float(TH[i, j]), beta=float(BE[i, j]), sign=int(SG[i, j]) if SG is not None else 0)
    return H, set(R['VARS'])
def prune(H, VARS):
    keep = [v for v in H if v not in VARS or any(u not in VARS for u in H[v])]; H2 = H.subgraph(keep).copy()
    return H2.subgraph([v for v in H2 if H2.degree(v) > 0]).copy()
def metrics(H, mem):
    pos = [(u, v) for u, v, d in H.edges(data=True) if S75.esign(d) > 0]; neg = [(u, v) for u, v, d in H.edges(data=True) if S75.esign(d) < 0]
    same = lambda u, v: mem[u] == mem[v] and mem[u] >= 0
    nodes = sorted(H); Wp, Wn = S75.weight_mats(H, nodes); lab = np.array([mem[v] for v in nodes]); lab[lab < 0] = lab.max() + 1 + np.arange((lab < 0).sum())
    sizes = pd.Series([m for m in mem.values() if m >= 0]).value_counts()
    return dict(n_modules=len(sizes), largest=int(sizes.max()), smallest=int(sizes.min()), singletons=int((sizes == 1).sum()),
                pos_within=np.mean([same(u, v) for u, v in pos]), neg_between=np.mean([not same(u, v) for u, v in neg]),
                sign_consistency=S75.sign_consistency(H, mem), Q_signed=S75.signed_Q(Wp, Wn, lab, 1.0),
                within_density=np.mean([nx.density(H.subgraph([v for v in H if mem[v] == m])) for m in sizes.index if sizes[m] > 1]))
if __name__ == '__main__' and '--plot' not in sys.argv:
    rows, cvs, aris, mems = [], [], [], []
    for level, t in NETS:
        H0, VARS = graph(level, t)
        for ver, H in [('full', H0), ('pruned', prune(H0, VARS))]:
            tag = f'{level}_theta{t:.2f}_{ver}'; nodes = sorted(H); Wp, Wn = S75.weight_mats(H, nodes)
            m, g, q, _ = S75.signed_modules(Wp, Wn); P = {'signed_modularity': dict(zip(nodes, [int(x) for x in m]))}; extra = {'signed_modularity': f'resolution {g}'}
            for model in ['bsbm', 'ssbm', 'sbm']:
                mem, K, cv, F, meta = P77.partition(H, model); P[model] = mem
                extra[model] = f'K = {K} (CV)' + (('; meta-groups ' + ' '.join(f"M{k + 1}:{'A' if s > 0 else 'B'}" for k, s in sorted(meta.items()))) if meta else '')
                for r in cv: cvs.append(dict(network=tag, **r))
                print(tag, model, extra[model], flush=True)
            for meth, mem in P.items():
                rows.append(dict(network=tag, method=meth, nodes=H.number_of_nodes(), edges=H.number_of_edges(), note=extra[meth], **metrics(H, mem)))
                for v in nodes: mems.append(dict(network=tag, method=meth, node=v, module=f'M{mem[v] + 1}' if mem[v] >= 0 else 'unassigned'))
            ks = list(P)
            for a in range(len(ks)):
                for b in range(a + 1, len(ks)):
                    aris.append(dict(network=tag, a=ks[a], b=ks[b], ARI=adjusted_rand_score([P[ks[a]][v] for v in nodes], [P[ks[b]][v] for v in nodes])))
    T = pd.DataFrame(rows); T.to_csv(f'{OUT}/78_partition_compare.tsv', sep='\t', index=False)
    pd.DataFrame(cvs).to_csv(f'{OUT}/78_partition_cv.tsv', sep='\t', index=False); pd.DataFrame(aris).to_csv(f'{OUT}/78_partition_ARI.tsv', sep='\t', index=False)
    pd.DataFrame(mems).to_csv(f'{OUT}/78_partition_members.tsv', sep='\t', index=False)
    pd.set_option('display.width', 250); print(T.drop(columns=['nodes']).round(3).to_string(index=False)); print(pd.DataFrame(aris).round(2).to_string(index=False))
    print(pd.DataFrame(cvs).round(4).to_string(index=False))

def plot_compare():
    """Figure5/network_partitions/partition_compare: CV curves (top) and sign metrics per method (bottom), species and genus full networks."""
    T = pd.read_csv(f'{OUT}/78_partition_compare.tsv', sep='\t'); CV = pd.read_csv(f'{OUT}/78_partition_cv.tsv', sep='\t')
    col = {'bsbm': '#2A6F97', 'ssbm': '#8FB4DA', 'sbm': '#B0B0B0', 'signed_modularity': '#C8553D'}
    lab = {'bsbm': 'Balanced SBM', 'ssbm': 'signed SBM', 'sbm': 'SBM (edges only)', 'signed_modularity': 'signed modularity'}
    fig = new_fig(180, 110); gs = fig.add_gridspec(2, 2, left=0.08, right=0.99, top=0.86, bottom=0.1, wspace=0.28, hspace=0.55)
    for k, net in enumerate(['species_theta0.47_full', 'genus_theta0.45_full']):
        ax = fig.add_subplot(gs[0, k])
        for m in ['bsbm', 'ssbm', 'sbm']:
            d = CV[(CV.network == net) & (CV.model == m)]; ax.errorbar(d.K, d.cv_ll, yerr=d.cv_se, color=col[m], lw=0.9, marker='o', ms=2.2, capsize=1.5, label=lab[m])
        ax.set_xlabel('number of blocks K'); ax.set_ylabel('held-out log-likelihood per pair'); ax.set_title(net.replace('_', ' ').replace('theta', 'θ '), fontsize=6, loc='left')
        if k == 0: ax.legend(frameon=False, fontsize=5)
        ax2 = fig.add_subplot(gs[1, k]); d = T[T.network == net].set_index('method').loc[['signed_modularity', 'bsbm', 'ssbm', 'sbm']]
        x = np.arange(3); w = 0.2
        for i, (m, r) in enumerate(d.iterrows()):
            ax2.bar(x + (i - 1.5) * w, r[['pos_within', 'neg_between', 'sign_consistency']].values.astype(float), w, color=col[m], label=f"{lab[m]} ({int(r.n_modules)} modules)")
        ax2.set_xticks(x); ax2.set_xticklabels(['positive edges\nwithin modules', 'negative edges\nbetween modules', 'sign\nconsistency']); ax2.set_ylim(0, 1.45); ax2.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); ax2.set_ylabel('share of edges')
        ax2.legend(frameon=False, fontsize=4.6, loc='upper left', ncol=2)
    fig.suptitle('Signed modularity vs block models (exercisers, SPIEC-EASI change networks). K chosen by node-pair cross-validation (1-SE rule).\nSBM (edges only) predicts edge presence, not sign, so its held-out likelihood is not on the same scale as the signed models.', fontsize=6.2, x=0.01, ha='left')
    save_panel(fig, 'partition_compare', f'{PANELS}/Figure5/network_partitions')

if __name__ == '__main__' and '--plot' in sys.argv: plot_compare()
