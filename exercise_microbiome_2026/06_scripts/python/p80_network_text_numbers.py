"""p80_network_text_numbers.py — every number quoted in the draft v7 network text (Methods 2.5 change networks, Results 3.7, Fig. 5A–B legend,
Supplementary Fig. S13), read from the result tables so that none is typed by hand (v7 decisions, 2026-10-30).

Main network: exercisers, species level, SPIEC-EASI θ ≥ 0.47, full node set, signed modules (p74/p75/p73).  Robustness: genus θ 0.45 (p74/p75),
θ 0.45/0.53 neighbours (77_network_species_summary), θ rule (p83), Δ–Δ Spearman network on the same nodes (p84), arm centring (p79).
Outputs 05_output/80_network_text_numbers.tsv (key, value, source), 80_network_modules_species.tsv (module composition),
80_network_fate_by_kind_species.tsv (control fate of the exercise edges by kind of edge), 80_network_top_taxon_clinical_species.tsv."""
import pickle
from p00_setup import *
import networkx as nx

TS, TG = 0.47, 0.45
DIC = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t'); LAB = dict(zip(DIC.Variable, DIC.Label)); DOM = dict(zip(DIC.Variable, DIC.Domain))
rows = []
def put(key, value, source): rows.append(dict(key=key, value=value, source=source))

def graph(level, t):
    R = pickle.load(open(f'{OUT}/_net74_{level}.pkl', 'rb')); r = R['R_ex']['own']; names = list(r['names']); H = nx.Graph(); H.add_nodes_from(names)
    iu = np.triu_indices(len(names), 1)
    for i, j in zip(*iu):
        if r['theta'][i, j] >= t - 1e-9: H.add_edge(names[i], names[j], theta=float(r['theta'][i, j]), beta=float(r['beta'][i, j]), sign=int(r['sign'][i, j]) if r.get('sign') is not None else 0)
    return H.subgraph([v for v in H if H.degree(v) > 0]).copy(), set(R['VARS'])

# ---------------------------------------------------------------- species main network
H, VARS = graph('species', TS); kd = lambda v: 'clinical' if v in VARS else 'taxon'
ek = lambda u, v: 'taxon–taxon' if kd(u) == kd(v) == 'taxon' else 'clinical–clinical' if kd(u) == kd(v) == 'clinical' else 'taxon–clinical'
S = pd.read_csv(f'{OUT}/77_network_species_summary.tsv', sep='\t'); s = S[(S.theta == TS) & (S.version == 'full')].iloc[0]
src = '77_network_species_summary (θ 0.47, full)'
for k in ['nodes', 'taxa', 'clinical', 'edges', 'taxon_taxon', 'clinical_clinical', 'taxon_clinical', 'negative_share', 'modules', 'Q',
          'maintained_other', 'overlap_k', 'overlap_expected', 'overlap_P']: put(f'species.{k}', s[k], src)
put('species.density', nx.density(H), 'graph from _net74_species.pkl'); put('species.mean_degree', 2 * H.number_of_edges() / H.number_of_nodes(), 'graph')
put('species.components', nx.number_connected_components(H), 'graph')
sp = pd.read_csv(f'{OUT}/75_theta_scan_species.tsv', sep='\t'); r = sp.loc[(sp.theta - TS).abs().idxmin()]
for k in ['Z_Q', 'ARI', 'sign_consistency', 'Q_signed', 'resolution']: put(f'species.scan.{k}', r[k], '75_theta_scan_species (θ 0.47)')
pc = pd.read_csv(f'{OUT}/78_partition_compare.tsv', sep='\t'); r = pc[(pc.network == 'species_theta0.47_full') & (pc.method == 'signed_modularity')].iloc[0]
for k in ['pos_within', 'neg_between', 'sign_consistency']: put(f'species.modules.{k}', r[k], '78_partition_compare')
for t in (0.45, 0.53):
    q = S[(S.theta == t) & (S.version == 'full')].iloc[0]
    for k in ['edges', 'taxon_clinical', 'modules']: put(f'species.theta{t}.{k}', q[k], src.replace('0.47', str(t)))
pr = S[(S.theta == TS) & (S.version == 'pruned')].iloc[0]; put('species.pruned.dropped_clinical', pr.dropped_clinical, src.replace('full', 'pruned'))
put('species.pruned.n_dropped', len(pr.dropped_clinical.split(', ')), src.replace('full', 'pruned'))

M = pd.read_csv(f'{OUT}/73_modules/network_species_theta0.47_full.tsv', sep='\t'); mrows = []
for m, g in M.groupby('module'):
    tx = g[g.kind == 'taxon'].sort_values('degree_clinical', ascending=False); cl = g[g.kind == 'clinical']
    mrows.append(dict(module=m, name=g.module_name.iloc[0], n_taxa=len(tx), n_clinical=len(cl), clinical='; '.join(LAB.get(v, v) for v in cl.node),
                      taxa_with_clinical_edge='; '.join(tx[tx.degree_clinical > 0].node), other_taxa='; '.join(tx[tx.degree_clinical == 0].node)))
write_table(pd.DataFrame(mrows), '80_network_modules_species')
F = pd.read_csv(f'{OUT}/73_edge_fate/network_species_theta0.47_full.tsv', sep='\t')
FK = F.groupby('kind').fate.value_counts().unstack(fill_value=0); FK['all'] = FK.sum(1); FK['maintained'] = F.groupby('kind').maintained.sum()
FK.loc['all'] = FK.sum(); write_table(FK.reset_index(), '80_network_fate_by_kind_species')
for kind, r in FK.iterrows():
    for c in FK.columns: put(f'species.fate.{kind}.{c}', int(r[c]), '73_edge_fate/network_species_theta0.47_full')
TC = pd.DataFrame([dict(taxon=u if kd(u) == 'taxon' else v, clinical=v if kd(u) == 'taxon' else u, theta=d['theta'], beta=d['beta']) for u, v, d in H.edges(data=True) if ek(u, v) == 'taxon–clinical'])
TC['label'] = TC.clinical.map(lambda v: LAB.get(v, v)); TC['domain'] = TC.clinical.map(DOM)
TC['in_controls'] = TC.apply(lambda r: bool(F[((F.u == r.taxon) & (F.v == r.clinical)) | ((F.v == r.taxon) & (F.u == r.clinical))].maintained.any()), axis=1)
TC = TC.sort_values(['theta', 'beta'], ascending=[False, False]); write_table(TC, '80_network_top_taxon_clinical_species')
put('species.tc.theta_ge_0.8', int((TC.theta >= 0.8).sum()), '80_network_top_taxon_clinical_species')
put('species.tc.maintained_in_controls', int(TC.in_controls.sum()), '80_network_top_taxon_clinical_species')
dom = TC.groupby('domain').size().sort_values(ascending=False); clin_dom = pd.Series({v: DOM[v] for v in VARS if v in H}).value_counts()
for d_, n in dom.items(): put(f'species.tc_by_domain.{d_}', f'{n} edges / {clin_dom.get(d_, 0)} variables', 'taxon–clinical edges by clinical domain')
ins = TC[TC.clinical == 'Insulin']; put('species.insulin_partners', '; '.join(f'{r.taxon} (θ {r.theta:.2f}, β {r.beta:+.3f})' for r in ins.itertuples()), 'graph')
put('species.largest_abs_beta_tc', f'{TC.loc[TC.beta.abs().idxmax()].taxon} – {TC.loc[TC.beta.abs().idxmax()].label} (β {TC.beta.abs().max():.3f})', 'graph')
put('species.no_taxon_edge_clinical', '; '.join(LAB.get(v, v) for v in sorted(VARS & set(H)) if all(kd(u) == 'clinical' for u in H[v])), 'graph')

# ---------------------------------------------------------------- genus, SparCC, arm centring
G = pd.read_csv(f'{OUT}/77_network_genus_summary.tsv', sep='\t'); g = G[(G.theta == TG) & (G.version == 'full')].iloc[0]
for k in ['nodes', 'taxa', 'edges', 'taxon_clinical', 'modules', 'maintained_other', 'overlap_k', 'overlap_expected', 'overlap_P']: put(f'genus.{k}', g[k], '77_network_genus_summary (θ 0.45, full)')
gs = pd.read_csv(f'{OUT}/75_theta_scan_genus.tsv', sep='\t'); r = gs.loc[(gs.theta - TG).abs().idxmin()]
for k in ['Z_Q', 'ARI', 'sign_consistency']: put(f'genus.scan.{k}', r[k], '75_theta_scan_genus (θ 0.45)')
HG, VG = graph('genus', TG); e = [d for u, v, d in HG.edges(data=True) if {u, v} == {'Ruthenibacterium', 'Insulin'}]
put('genus.Ruthenibacterium_insulin_theta', e[0]['theta'] if e else 0.0, 'graph from _net74_genus.pkl')
RULE = pd.read_csv(f'{OUT}/83_theta_rule_v7.tsv', sep='\t').set_index('network')
for net in RULE.index:
    for k in ['theta_star', 'admissible_min', 'admissible_max', 'nodes', 'edges', 'taxon_clinical', 'n_modules', 'ARI', 'sign_consistency', 'Z_Q']: put(f'rule.{net}.{k}', RULE.loc[net, k], '83_theta_rule_v7')
# Δ–Δ Spearman network on the same species nodes (p84) at its θ* against the SPIEC-EASI network at θ 0.47
TD = float(RULE.loc['drho_species', 'theta_star']); HD, _ = graph('drho_species', TD)
eS = {frozenset(e) for e in H.edges()}; eD = {frozenset(e) for e in HD.edges()}; both = eS & eD
esg = lambda d: int(d.get('sign') or np.sign(d['beta']))            # sign in the subsample fits when the network carries it (p42), otherwise the sign of the coefficient
same = sum(1 for e in both if esg(H.edges[tuple(e)]) == esg(HD.edges[tuple(e)]))
npairs = len(H.nodes) * (len(H.nodes) - 1) // 2; exp = len(eS) * len(eD) / npairs; pval = stats.hypergeom.sf(len(both) - 1, npairs, len(eS), len(eD))
tcD = sum(1 for u, v in HD.edges() if ek(u, v) == 'taxon–clinical'); tcB = sum(1 for e in both if ek(*tuple(e)) == 'taxon–clinical')
DR = pd.DataFrame([dict(spieceasi_theta=TS, spieceasi_edges=len(eS), spieceasi_taxon_clinical=len(TC), spearman_theta=TD, spearman_nodes=HD.number_of_nodes(), spearman_edges=len(eD), spearman_taxon_clinical=tcD,
                        shared=len(both), shared_same_sign=same, shared_taxon_clinical=tcB, expected_by_chance=exp, hypergeom_P=pval, spearman_modules=int(RULE.loc['drho_species', 'n_modules']), spearman_Z_Q=RULE.loc['drho_species', 'Z_Q'])])
write_table(DR, '80_spearman_vs_spieceasi')
for k in DR.columns: put(f'drho.{k}', DR[k].iloc[0], '80_spearman_vs_spieceasi')
e = [d for u, v, d in HD.edges(data=True) if {u, v} == {'Ruthenibacterium lactatiformans', 'Insulin'}]; put('drho.lactatiformans_insulin_theta', e[0]['theta'] if e else 0.0, 'graph from _net74_drho_species.pkl')
for lv in ('species', 'genus'):
    A = pd.read_csv(f'{OUT}/79_arm_centring_summary_{lv}.tsv', sep='\t').iloc[0]
    for k in ['arm_diff_P_lt_0_05', 'n_columns', 'expected_by_chance', 'edges_orig', 'edges_centred', 'shared', 'shared_same_sign', 'kept_share',
              'taxon_clinical_orig', 'taxon_clinical_shared', 'theta_spearman_pairs_ge_0_2', 'module_ARI_common_nodes']: put(f'centring.{lv}.{k}', A[k], f'79_arm_centring_summary_{lv}')
EC = pd.read_csv(f'{OUT}/79_arm_centring_edges_species.tsv', sep='\t'); r = EC[(EC.source.str.contains('lactatiformans') & (EC.target == 'Insulin')) | (EC.target.str.contains('lactatiformans') & (EC.source == 'Insulin'))].iloc[0]
put('centring.species.lactatiformans_insulin_theta', f'{r.theta_orig:.2f} → {r.theta_centred:.2f}', '79_arm_centring_edges_species')

T = pd.DataFrame(rows); write_table(T, '80_network_text_numbers')
with pd.option_context('display.max_colwidth', 200, 'display.width', 250): print(T[['key', 'value']].to_string(index=False))
