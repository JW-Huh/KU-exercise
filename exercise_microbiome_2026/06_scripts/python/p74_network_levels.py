"""p74_network_levels.py — SPIEC-EASI change networks at two taxonomic levels, each on its own node set (PI 2026-10-22 23:11).

  species   the 71 species of the Fig. 3 co-abundance set (prevalence ≥ 50 %, mean relative abundance ≥ 0.1 %) + every species-level taxon of
            the 30 Fig. 4A key pairs (abundance filter waived) — 75 species; no genus nodes.
  genus     genera with prevalence ≥ 50 % and mean relative abundance ≥ 0.1 % (the Fig. 3 rule applied at genus level) + every genus-level
            Fig. 4A key taxon + the genus of every species-level Fig. 4A key taxon (filter waived for those).
  + the 39 clinical variables in both.
Changes, winsorising, z-scoring, MB + StARS (own λ per group), as p42/p71; exercisers and controls fitted separately (controls are needed only
for the inset).  Outputs 05_output/_net74_<level>.pkl (same structure as _net71.pkl) and 74_node_set_<level>.tsv.
Usage: python3 p74_network_levels.py species|genus"""
import os, sys, pickle
from p00_setup import *
import p42_spieceasi_leiden as N42

LEVEL_ARG = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in ('species', 'genus') else 'species'
D = N42.D; subj = N42.subj; IDS = list(subj.index)
U = pd.read_csv(f'{OUT}/59_arrows_union.tsv', sep='\t'); U = U[U.key <= 30].drop_duplicates('taxon')
def genus_of(s): toks = s.split(' '); return toks[1] if toks[0] == 'Unclassified' else toks[0]

def node_set(level):
    rows = []
    if level == 'species':
        taxa = list(N42.SP_TAXA); [rows.append(dict(node=t, level='Species', source='Fig. 3 co-abundance set')) for t in taxa]
        for r in U[U.level == 'Species'].itertuples():
            if r.taxon not in taxa: taxa.append(r.taxon); rows.append(dict(node=r.taxon, level='Species', source=f'Fig. 4A key {r.key}; abundance filter waived'))
        lv = 'Species'
    else:
        c = D['counts']['Genus']; ra = c / c.sum(0); keep = c.index[((c > 0).mean(1) >= 0.5) & (ra.mean(1) >= 0.001)]
        taxa = list(keep); [rows.append(dict(node=t, level='Genus', source='prevalence ≥ 50 %, mean ≥ 0.1 %')) for t in taxa]
        extra = [(r.taxon, f'Fig. 4A key {r.key}') for r in U[U.level == 'Genus'].itertuples()] + [(genus_of(r.taxon), f'genus of Fig. 4A key {r.key} ({r.taxon})') for r in U[U.level == 'Species'].itertuples()]
        for g, src in extra:
            if g in c.index and g not in taxa: taxa.append(g); rows.append(dict(node=g, level='Genus', source=src + '; filter waived'))
            elif g not in c.index: print('not a genus in the table:', g)
        lv = 'Genus'
    return taxa, lv, pd.DataFrame(rows)

TAXA, LV, NODE_TABLE = node_set(LEVEL_ARG)
VARS = list(N42.VARS); NAMES = TAXA + VARS; KIND = ['taxon'] * len(TAXA) + ['clinical'] * len(VARS); LEVEL = {**{t: LV for t in TAXA}, **{v: 'clinical' for v in VARS}}

def delta_table_level(ids):
    ids = list(ids); C = D['clr'][LV]; cnt = D['counts'][LV]
    X = (C.loc[['A' + i for i in ids], TAXA].values - C.loc[['B' + i for i in ids], TAXA].values).astype(float)
    both0 = (cnt.loc[TAXA, ['A' + i for i in ids]].values == 0) & (cnt.loc[TAXA, ['B' + i for i in ids]].values == 0); X[both0.T] = 0.0
    Y = D['delta'].loc[ids, VARS].values.astype(float); M = np.column_stack([X, Y])
    for j in range(M.shape[1]):
        c = M[:, j]; m = np.isfinite(c)
        if (~m).any(): c[~m] = np.median(c[m])
        med = np.median(c); mad = 1.4826 * np.median(np.abs(c - med))
        if mad > 0: c = np.clip(c, med - 3 * mad, med + 3 * mad)
        sd = c.std(ddof=1); M[:, j] = (c - c.mean()) / (sd if sd > 0 else 1.0)
    return M, list(NAMES), list(KIND)
N42.delta_table = delta_table_level

if __name__ == '__main__':
    NODE_TABLE.to_csv(f'{OUT}/74_node_set_{LEVEL_ARG}.tsv', sep='\t', index=False)
    print(LEVEL_ARG, 'taxa', len(TAXA), '+ clinical', len(VARS))
    rng = np.random.default_rng(N42.SEED); EX = subj.index[subj.Group != 'Control']; CO = subj.index[subj.Group == 'Control']
    R_ex, P_ex = N42.fit_group('exercise', EX, rng); R_co, P_co = N42.fit_group('control', CO, rng)
    for g, R in [('exercisers', R_ex), ('controls', R_co)]:
        r = R['own']; iu = np.triu_indices(len(NAMES), 1); print(g, 'λ', round(r['lam'], 3), 'θ≥0.5 edges', int((r['theta'][iu] >= 0.5).sum()))
    pickle.dump(dict(R_ex=R_ex, R_co=R_co, P_ex=P_ex, P_co=P_co, VARS=VARS, SP_TAXA=TAXA, LEVEL=LEVEL, NODE_TABLE=NODE_TABLE), open(f'{OUT}/_net74_{LEVEL_ARG}.pkl', 'wb'))
    print('done')
