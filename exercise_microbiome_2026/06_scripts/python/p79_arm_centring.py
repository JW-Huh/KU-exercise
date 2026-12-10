"""p79_arm_centring.py — sensitivity of the exercisers' SPIEC-EASI change network to pooling the two arms (v7 decision 8, 2026-10-30).

The exercisers combine MICT (n = 15) and HIIT (n = 13).  A mean difference in Δ between the arms that two variables share would appear as
co-variation across the 28 women and could create an edge.  Here every column of the network input (winsorised, z-scored Δ, as p74) is centred
within arm and re-scaled to SD 1, and MB + StARS is re-fitted with the same seed (same subsamples) as p74.  The two graphs are compared at the
working thresholds (species θ 0.47, genus θ 0.45): edges kept, sign agreement, taxon–clinical edges, θ correlation, and the signed modules
(adjusted Rand index on the common nodes).  Arm effect size: Welch t-test HIIT vs MICT on every input column.
Outputs 05_output/79_arm_centring_summary_<level>.tsv, 79_arm_centring_edges_<level>.tsv, _net79_<level>.pkl;
panel SuppFig_arm_centring_<level> (θ original vs θ centred, every pair with θ ≥ 0.2 in either fit).
Usage: python p79_arm_centring.py species|genus"""
import sys, pickle
LEVEL = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in ('species', 'genus') else 'species'
sys.argv = [sys.argv[0], LEVEL]                                     # p74 reads the level from argv at import
import p74_network_levels as N74
from p00_setup import *
import networkx as nx
from sklearn.metrics import adjusted_rand_score
import p42_spieceasi_leiden as N42, p75_signed_modules as S75

THETA = {'species': 0.47, 'genus': 0.45}[LEVEL]
subj = N42.subj; EX = subj.index[subj.Group != 'Control']; ARM = subj.loc[EX, 'Group'].values

def centred_table(ids):
    M, names, kind = N74.delta_table_level(ids); arm = subj.loc[list(ids), 'Group'].values
    for g in np.unique(arm): M[arm == g] -= M[arm == g].mean(0)
    sd = M.std(0, ddof=1); sd[sd == 0] = 1.0
    return M / sd, names, kind

def graph(r, t):
    names = list(r['names']); TH, BE, SG = r['theta'], r['beta'], r.get('sign'); H = nx.Graph(); iu = np.triu_indices(len(names), 1)
    for i, j in zip(*iu):
        if TH[i, j] >= t - 1e-9: H.add_edge(names[i], names[j], theta=float(TH[i, j]), beta=float(BE[i, j]), sign=int(SG[i, j]) if SG is not None else 0)
    return H

def modules(H):
    nodes = sorted(H); Wp, Wn = S75.weight_mats(H, nodes); mem, g, q, _ = S75.signed_modules(Wp, Wn)
    return dict(zip(nodes, mem)), g, q

if __name__ == '__main__':
    orig = pickle.load(open(f'{OUT}/_net74_{LEVEL}.pkl', 'rb'))['R_ex']['own']
    M0, names, kind = N74.delta_table_level(EX)
    tt = [stats.ttest_ind(M0[ARM == 'HIIT', j], M0[ARM == 'MICT', j], equal_var=False).pvalue for j in range(M0.shape[1])]
    N42.delta_table = centred_table
    R_c, P_c = N42.fit_group('exercise', EX, np.random.default_rng(N42.SEED)); cen = R_c['own']
    pickle.dump(dict(R_ex=R_c, P_ex=P_c), open(f'{OUT}/_net79_{LEVEL}.pkl', 'wb'))

    VARS = set(N74.VARS); kd = lambda v: 'clinical' if v in VARS else 'taxon'
    H0, H1 = graph(orig, THETA), graph(cen, THETA)
    e0 = {frozenset(e) for e in H0.edges()}; e1 = {frozenset(e) for e in H1.edges()}; both = e0 & e1
    sign_ok = sum(1 for e in both if S75.esign(H0.edges[tuple(e)]) == S75.esign(H1.edges[tuple(e)]))
    tc = lambda E: {e for e in E if len({kd(v) for v in e}) == 2}
    ix = {v: i for i, v in enumerate(names)}; iu = np.triu_indices(len(names), 1)
    th0, th1 = orig['theta'][iu], cen['theta'][iu]; anyp = (th0 >= 0.2) | (th1 >= 0.2)
    m0, g0, q0 = modules(H0); m1, g1, q1 = modules(H1); common = sorted(set(m0) & set(m1))
    S = pd.DataFrame([dict(level=LEVEL, theta=THETA, n_exercisers=len(EX), lambda_orig=orig['lam'], lambda_centred=cen['lam'],
                           arm_diff_P_lt_0_05=int(np.sum(np.array(tt) < 0.05)), n_columns=len(tt), expected_by_chance=round(0.05 * len(tt), 1),
                           edges_orig=len(e0), edges_centred=len(e1), shared=len(both), shared_same_sign=sign_ok,
                           kept_share=len(both) / max(len(e0), 1), jaccard=len(both) / max(len(e0 | e1), 1),
                           taxon_clinical_orig=len(tc(e0)), taxon_clinical_centred=len(tc(e1)), taxon_clinical_shared=len(tc(both)),
                           theta_spearman_pairs_ge_0_2=stats.spearmanr(th0[anyp], th1[anyp])[0], n_pairs_ge_0_2=int(anyp.sum()),
                           modules_orig=len(set(x for x in m0.values() if x >= 0)), modules_centred=len(set(x for x in m1.values() if x >= 0)),
                           module_ARI_common_nodes=adjusted_rand_score([m0[v] for v in common], [m1[v] for v in common]), n_common_nodes=len(common),
                           sign_consistency_centred=S75.sign_consistency(H1, m1))])
    write_table(S, f'79_arm_centring_summary_{LEVEL}')
    rows = []
    for e in e0 | e1:
        u, v = sorted(e); i, j = ix[u], ix[v]
        rows.append(dict(source=u, target=v, kind='–'.join(sorted({kd(u), kd(v)})), theta_orig=orig['theta'][i, j], beta_orig=orig['beta'][i, j],
                         theta_centred=cen['theta'][i, j], beta_centred=cen['beta'][i, j], in_orig=e in e0, in_centred=e in e1))
    E = pd.DataFrame(rows).sort_values(['in_orig', 'theta_orig'], ascending=False); write_table(E, f'79_arm_centring_edges_{LEVEL}')
    print(S.T.to_string(header=False))
    print(E[E.kind == 'clinical–taxon'].head(15).round(3).to_string(index=False))

    fig = new_fig(80, 75); ax = fig.add_subplot(111)
    ax.plot([0, 1], [0, 1], color='#BBBBBB', lw=0.6, zorder=1)
    for t in (THETA,): ax.axvline(t, color='#999999', lw=0.4, ls='--'); ax.axhline(t, color='#999999', lw=0.4, ls='--')
    tcmask = np.array([kd(names[i]) != kd(names[j]) for i, j in zip(*iu)])[anyp]
    ax.scatter(th0[anyp][~tcmask], th1[anyp][~tcmask], s=5, color='#8C8C8C', lw=0, alpha=0.6, label='taxon–taxon / clinical–clinical')
    ax.scatter(th0[anyp][tcmask], th1[anyp][tcmask], s=7, color='#C8553D', lw=0, alpha=0.8, label='taxon–clinical')
    r = S.iloc[0]
    ax.set_xlabel('edge stability θ, arms pooled (main analysis)'); ax.set_ylabel('edge stability θ, Δ centred within arm')
    ax.set_title(f"{LEVEL}, θ ≥ {THETA}: {r.shared}/{r.edges_orig} edges kept ({r.shared_same_sign} same sign); "
                 f"Spearman {r.theta_spearman_pairs_ge_0_2:.2f}; module ARI {r.module_ARI_common_nodes:.2f}", fontsize=5.5)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.legend(frameon=False, fontsize=5, loc='upper left')
    save_panel(fig, f'SuppFig_arm_centring_{LEVEL}', folder=os.path.join(PANELS, 'SuppFigure_Network', 'arm_centring'))
