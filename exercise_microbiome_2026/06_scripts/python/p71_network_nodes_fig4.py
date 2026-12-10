"""p71_network_nodes_fig4.py — the Figure 5 change network refitted on a node set that contains every taxon of the Fig. 4A key pairs
(PI 2026-10-21 20:36: 'R. lactatiformans must be in; none of the Fig. 4 top-30 taxa may be missing').

Node rule (fixed, stated in Methods)
  * the 71 species of the Fig. 3 co-abundance set (prevalence ≥ 50 %, mean relative abundance ≥ 0.1 %), as before;
  * plus every taxon of the 30 Fig. 4A key pairs (59_arrows_union, key ≤ 30) that is not already a node, at its own level:
      species-level taxa are added as species nodes (the abundance filter is waived for them);
      a genus-level taxon is added as a genus node unless a species node of that genus already carries the same signal
      (Spearman of the two ΔCLR vectors over the 43 women ≥ 0.9), in which case that species represents it;
  * the 39 clinical variables.
Everything else (ΔCLR with both-zero → 0, winsorising, z-scoring, MB + StARS, own λ per group) is p42.  The mixed-level delta table replaces
N42.delta_table when this module is imported (p69 / p68 import it), so the arm refits, the pool refits and the leave-one-out refits all use
the same node set.  Outputs: 05_output/_net71.pkl (same structure as _net42.pkl, plus LEVEL and the node table), 71_network_node_set.tsv."""
import os, re, pickle, sys
from p00_setup import *
import p42_spieceasi_leiden as N42
from scipy.stats import spearmanr

D = N42.D; subj = N42.subj; IDS = list(subj.index)
U = pd.read_csv(f'{OUT}/59_arrows_union.tsv', sep='\t'); U = U[U.key <= 30]
def delta_of(level, t):
    C = D['clr'][level]; cnt = D['counts'][level]
    d = (C.loc[['A' + i for i in IDS], t].values - C.loc[['B' + i for i in IDS], t].values).astype(float)
    ab = (cnt.loc[t, ['A' + i for i in IDS]].values == 0) & (cnt.loc[t, ['B' + i for i in IDS]].values == 0); d[ab] = 0.0; return d
def genus_of(s): toks = s.split(' '); return toks[1] if toks[0] == 'Unclassified' else toks[0]

# ------------------------------------------------------------------ node set
rows = []; SPECIES = list(N42.SP_TAXA); GENERA = []
for s in SPECIES: rows.append(dict(node=s, level='Species', source='Fig. 3 co-abundance set', represents='', note=''))
for r in U.drop_duplicates('taxon').sort_values(['level', 'key'], ascending=[False, True]).itertuples():   # species first, then genera (so a genus is tested against the added species too)
    if r.level == 'Species':
        if r.taxon in SPECIES: rows[[x['node'] for x in rows].index(r.taxon)]['source'] += '; Fig. 4A key pair'; continue
        SPECIES.append(r.taxon); rows.append(dict(node=r.taxon, level='Species', source=f'Fig. 4A key pair (key {r.key}); abundance filter waived', represents='', note=''))
    else:
        g = delta_of('Genus', r.taxon); cands = [(s, abs(spearmanr(g, delta_of('Species', s)).correlation)) for s in SPECIES if genus_of(s) == r.taxon]
        best = max(cands, key=lambda x: x[1]) if cands else None
        if best and best[1] >= 0.9:
            rows[[x['node'] for x in rows].index(best[0])]['represents'] += (('; ' if rows[[x['node'] for x in rows].index(best[0])]['represents'] else '') + f'genus {r.taxon} (Fig. 4A key {r.key}; |ρ| = {best[1]:.2f})')
        else:
            GENERA.append(r.taxon); rows.append(dict(node=r.taxon, level='Genus', source=f'Fig. 4A key pair (key {r.key}), genus node', represents='', note=(f'closest species node {best[0]} |ρ| = {best[1]:.2f}' if best else 'no species node of this genus')))
VARS = list(N42.VARS)
for v in VARS: rows.append(dict(node=v, level='clinical', source='p41 clinical panel + haematology', represents='', note=''))
NODE_TABLE = pd.DataFrame(rows); LEVEL = {r.node: r.level for r in NODE_TABLE.itertuples()}
TAXA = SPECIES + GENERA; NAMES = TAXA + VARS; KIND = ['taxon'] * len(TAXA) + ['clinical'] * len(VARS)

def delta_table_mixed(ids):
    """the p42 delta table on the mixed node set (species ΔCLR, genus ΔCLR, clinical Δ); same winsorising and z-scoring as p42."""
    ids = list(ids)
    X = np.column_stack([(D['clr'][LEVEL[t]].loc[['A' + i for i in ids], t].values - D['clr'][LEVEL[t]].loc[['B' + i for i in ids], t].values).astype(float) for t in TAXA])
    for k, t in enumerate(TAXA):
        cnt = D['counts'][LEVEL[t]]; ab = (cnt.loc[t, ['A' + i for i in ids]].values == 0) & (cnt.loc[t, ['B' + i for i in ids]].values == 0); X[ab, k] = 0.0
    Y = D['delta'].loc[ids, VARS].values.astype(float); M = np.column_stack([X, Y])
    for j in range(M.shape[1]):
        c = M[:, j]; m = np.isfinite(c)
        if (~m).any(): c[~m] = np.median(c[m])
        med = np.median(c); mad = 1.4826 * np.median(np.abs(c - med))
        if mad > 0: c = np.clip(c, med - 3 * mad, med + 3 * mad)
        sd = c.std(ddof=1); M[:, j] = (c - c.mean()) / (sd if sd > 0 else 1.0)
    return M, list(NAMES), list(KIND)
N42.delta_table = delta_table_mixed          # every later N42.fit_group / mb_path caller uses the mixed node set

if __name__ == '__main__':
    write_table(NODE_TABLE, '71_network_node_set')
    print(f'nodes: {len(SPECIES)} species + {len(GENERA)} genus + {len(VARS)} clinical = {len(NAMES)}'); print('genus nodes:', GENERA)
    print(NODE_TABLE[NODE_TABLE.represents != ''][['node', 'represents']].to_string(index=False))
    rng = np.random.default_rng(N42.SEED); EX = subj.index[subj.Group != 'Control']; CO = subj.index[subj.Group == 'Control']
    R_ex, P_ex = N42.fit_group('exercise', EX, rng); R_co, P_co = N42.fit_group('control', CO, rng, n_edges_match=R_ex['own']['G'].number_of_edges())
    for g, R in [('exercisers', R_ex), ('controls', R_co)]:
        r = R['own']; th = r['theta']; iu = np.triu_indices(len(NAMES), 1); print(g, 'λ', round(r['lam'], 3), 'edges at λ', r['G'].number_of_edges(), 'θ≥0.5', int((th[iu] >= 0.5).sum()))
        i = NAMES.index('Insulin'); print('  Insulin partners θ≥0.3:', [(NAMES[j], round(th[i, j], 2), round(r['beta'][i, j], 3)) for j in range(len(NAMES)) if th[i, j] >= 0.3])
        i = NAMES.index('Ruthenibacterium lactatiformans'); print('  R. lactatiformans partners θ≥0.3:', [(NAMES[j], round(th[i, j], 2), round(r['beta'][i, j], 3)) for j in range(len(NAMES)) if th[i, j] >= 0.3])
    pickle.dump(dict(R_ex=R_ex, R_co=R_co, P_ex=P_ex, P_co=P_co, VARS=VARS, SP_TAXA=TAXA, LEVEL=LEVEL, NODE_TABLE=NODE_TABLE), open(f'{OUT}/_net71.pkl', 'wb'))
    print('done')
