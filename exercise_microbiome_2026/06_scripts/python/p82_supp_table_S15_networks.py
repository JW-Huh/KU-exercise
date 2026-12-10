"""p82_supp_table_S15_networks.py — Supplementary Table S15 (draft v7): the exercisers' change networks of Fig. 5A–B and Supplementary Fig. S13,
one workbook with a README sheet (S13 and S14 are already the ternary and LEfSe tables of Supplementary_Tables.xlsx, so the network table is S15).
Every sheet is read from 05_output (p73–p80); nothing is typed by hand.  Output PAPER/07_tables/Supplementary_Table_S15_networks_v7.xlsx."""
from p00_setup import *

TAB = f'{PAPER}/07_tables'; LEVELS = [('species', 0.47), ('genus', 0.45)]
DIC = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t'); LAB = dict(zip(DIC.Variable, DIC.Label)); DOM = dict(zip(DIC.Variable, DIC.Domain))
VARS = set(DIC.Variable)
def rd(name): return pd.read_csv(f'{OUT}/{name}.tsv', sep='\t')
def lab(v): return LAB.get(v, v)
def kind(v): return 'clinical' if v in VARS else 'taxon'

nodes, edges, mods = [], [], []
for lv, t in LEVELS:
    tag = f'network_{lv}_theta{t}_full'
    NS = rd(f'74_node_set_{lv}').rename(columns={'source': 'reason_included'})
    M = rd(f'73_modules/{tag}')[['node', 'module', 'module_name', 'degree', 'degree_clinical', 'degree_taxon']]
    NS = pd.concat([NS, pd.DataFrame(dict(node=sorted(v for v in VARS if v in set(M.node)), level='clinical', reason_included='clinical panel (39 variables)'))], ignore_index=True)
    N = NS.merge(M, on='node', how='left'); N['in_network'] = N.module.notna()
    N['module'] = N.module.fillna('not connected (no edge at θ)'); N[['degree', 'degree_clinical', 'degree_taxon']] = N[['degree', 'degree_clinical', 'degree_taxon']].fillna(0).astype(int)
    N.insert(0, 'network', f'{lv}, θ ≥ {t}'); N.insert(2, 'label', N.node.map(lab)); N.insert(4, 'clinical_domain', N.node.map(DOM))
    nodes.append(N.sort_values(['level', 'module', 'degree'], ascending=[True, True, False]))

    F = rd(f'73_edge_fate/{tag}').rename(columns={'u': 'node_1', 'v': 'node_2', 'theta_ref': 'theta_exercisers', 'beta_ref': 'beta_exercisers',
                                                  'theta_other': 'theta_controls', 'beta_other': 'beta_controls', 'fate': 'fate_in_controls', 'maintained': 'maintained_in_controls'})
    F = F.drop(columns=['change'])
    mm = dict(zip(M.node, M.module)); F['module_1'] = F.node_1.map(mm); F['module_2'] = F.node_2.map(mm)
    F['sign'] = np.where((F['sign_ref'] if 'sign_ref' in F.columns else np.where(F.beta_exercisers >= 0, 1, -1)) > 0, 'positive', 'negative')      # sign in the subsample fits (p73 edge_fate)
    F = F.drop(columns=[c for c in ['sign_ref'] if c in F.columns]).rename(columns={'sign_other': 'sign_controls'})
    F['within_module'] = (F.module_1 == F.module_2) & (F.module_1 != 'unassigned')
    C = rd(f'79_arm_centring_edges_{lv}'); key = lambda a, b: tuple(sorted((a, b)))
    cen = {key(r.source, r.target): (r.theta_centred, r.beta_centred) for r in C.itertuples()}
    F['theta_arm_centred'] = [cen.get(key(a, b), (np.nan, np.nan))[0] for a, b in zip(F.node_1, F.node_2)]
    F['beta_arm_centred'] = [cen.get(key(a, b), (np.nan, np.nan))[1] for a, b in zip(F.node_1, F.node_2)]
    F['kept_arm_centred'] = F.theta_arm_centred >= t - 1e-9
    F.insert(0, 'network', f'{lv}, θ ≥ {t}'); F.insert(3, 'label_1', F.node_1.map(lab)); F.insert(4, 'label_2', F.node_2.map(lab))
    edges.append(F.sort_values(['kind', 'theta_exercisers'], ascending=[True, False]))

    for m, g in M.groupby('module'):
        cl = g[g.node.isin(VARS)]; tx = g[~g.node.isin(VARS)].sort_values('degree_clinical', ascending=False)
        mods.append(dict(network=f'{lv}, θ ≥ {t}', module=m, name=g.module_name.iloc[0], n_taxa=len(tx), n_clinical=len(cl),
                         within_edges=int(((F.module_1 == m) & (F.module_2 == m)).sum()) if m != 'unassigned' else 0,
                         clinical='; '.join(lab(v) for v in cl.node), taxa_with_clinical_edge='; '.join(tx[tx.degree_clinical > 0].node),
                         other_taxa='; '.join(tx[tx.degree_clinical == 0].node)))
NODES, EDGES, MODS = pd.concat(nodes, ignore_index=True), pd.concat(edges, ignore_index=True), pd.DataFrame(mods)

SUM = pd.concat([rd('77_network_species_summary').assign(level='species'), rd('77_network_genus_summary').assign(level='genus')], ignore_index=True)
SUM = SUM[['level'] + [c for c in SUM.columns if c != 'level']]
SCAN = pd.concat([rd('75_theta_scan_species'), rd('75_theta_scan_genus')], ignore_index=True)
FATE = rd('80_network_fate_by_kind_species')
SPEAR = rd('80_spearman_vs_spieceasi'); RULE = rd('83_theta_rule_v7')
CENT = pd.concat([rd('79_arm_centring_summary_species'), rd('79_arm_centring_summary_genus')], ignore_index=True)
BLOCK = rd('78_partition_compare'); BLOCKCV = rd('78_partition_cv')
REPRO = rd('107_reproducibility_summary'); REPROS = rd('107_reproducibility_splits')        # split-half reproducibility (p105, p107; Supplementary Fig. S13G), added 2026-11-12

README = pd.DataFrame([
    ('S15a_nodes', 'Node sets of the species (θ ≥ 0.47) and genus (θ ≥ 0.45) networks: why each node was included, clinical domain, signed module and degree in the exercisers\' network (Methods 2.5; Supplementary Methods S5.9).'),
    ('S15b_edges', 'Every edge of the two networks in the exercisers (θ, partial coefficient β, sign, modules of the two nodes) with the controls\' θ and β and the fate of the edge in the controls (retained θ ≥ 0.5 same sign; weakened 0.2–0.5 same sign; reversed; lost θ < 0.2), and θ and β after centring the changes within training arm (Fig. 5A–B; Supplementary Fig. S13F).'),
    ('S15c_modules', 'Composition of the signed modules: clinical variables, taxa with a clinical edge, other taxa, within-module edges.'),
    ('S15d_network_summary', 'Network descriptors at every drawn θ (full and pruned versions): nodes, edges by kind, negative share, modules, edges maintained in the controls and the hypergeometric overlap test; dropped_clinical = clinical variables without a taxon edge (removed in the pruned drawing).'),
    ('S15e_theta_scan', 'θ scan 0.40–0.66: nodes, edges, largest-component share, taxon–clinical edges, signed modules, signed and unweighted modularity, modularity of 20 sign- and degree-preserving rewired graphs (Q_null, SD, Z), partition stability (ARI) and sign consistency (Supplementary Fig. S13A).'),
    ('S15f_fate_by_kind', 'Species network: fate of the exercise edges in the controls by kind of edge (Fig. 5B).'),
    ('S15g_spearman', 'Δ–Δ Spearman network on the same species nodes (θ ≥ 0.62) against the SPIEC-EASI network (θ ≥ 0.47): shared edges, same sign, taxon–clinical edges shared, chance expectation and hypergeometric P (Supplementary Fig. S13E).'),
    ('S15g2_theta_rule', 'The θ rule applied to the three networks: θ*, admissible range and the scan values at θ* (Supplementary Fig. S13A).'),
    ('S15h_arm_centring', 'Within-arm centring check: number of inputs differing between MICT and HIIT (Welch P < 0.05), edges kept, sign agreement, taxon–clinical edges kept, Spearman correlation of θ, adjusted Rand index of the signed modules (Supplementary Fig. S13F).'),
    ('S15i_block_models', 'Signed modularity against balanced signed, unconstrained signed and plain stochastic block models (K by node-pair cross-validation) on both networks; S15i2 the cross-validation curves. Not used in the figures (Supplementary Methods S5.9).'),
    ('S15j_split_half', 'Reproducibility of a network of 13 women (Supplementary Fig. S13G): 100 splits of the exercisers into two disjoint halves of 13 (7 MICT + 6 HIIT) and 13 of the 15 controls, each fitted as in Fig. 5A. Per network type (SE_rule = SPIEC-EASI θ ≥ 0.47; SE_E176 = its 176 most stable pairs; SP_E176 = the 176 largest Spearman |ρ| of the same inputs) and pair of sets: median and 2.5th–97.5th percentile of the shared edges, the number expected by chance, Jaccard index, taxon–clinical edges of the first set and shared, same-sign share, Spearman correlation of node degree, correlation of the two θ (SE) or Spearman (SP) matrices; *_within_above_between_share = share of splits in which the two exerciser halves agree more than the controls do with them. S15j2: every split.'),
], columns=['sheet', 'content'])

path = f'{TAB}/Supplementary_Table_S15_networks_v7.xlsx'
with pd.ExcelWriter(path, engine='openpyxl') as xw:
    for df, sh in [(README, 'README'), (NODES, 'S15a_nodes'), (EDGES, 'S15b_edges'), (MODS, 'S15c_modules'), (SUM, 'S15d_network_summary'),
                   (SCAN, 'S15e_theta_scan'), (FATE, 'S15f_fate_by_kind'), (SPEAR, 'S15g_spearman'), (RULE, 'S15g2_theta_rule'), (CENT, 'S15h_arm_centring'),
                   (BLOCK, 'S15i_block_models'), (BLOCKCV, 'S15i2_block_model_cv'), (REPRO, 'S15j_split_half'), (REPROS, 'S15j2_split_half_splits')]:
        df.to_excel(xw, sheet_name=sh, index=False)
        ws = xw.sheets[sh]; ws.freeze_panes = 'A2'
        for k, col in enumerate(df.columns):
            w = max(len(str(col)), int(df[col].astype(str).str.len().quantile(0.9)) if len(df) else 0)
            ws.column_dimensions[ws.cell(1, k + 1).column_letter].width = min(max(w + 2, 8), 80)
print('written', path)
print({'nodes': len(NODES), 'edges': len(EDGES), 'modules': len(MODS), 'summary': len(SUM), 'scan': len(SCAN), 'centring': len(CENT), 'block': len(BLOCK)})
print(EDGES.groupby('network').agg(edges=('kind', 'size'), maintained=('maintained_in_controls', 'sum'), kept_centred=('kept_arm_centred', 'sum')))
print(NODES.groupby(['network', 'level']).in_network.agg(['size', 'sum']))
