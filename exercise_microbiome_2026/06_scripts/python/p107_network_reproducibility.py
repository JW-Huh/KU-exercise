"""p107_network_reproducibility.py — how reproducible is a change network of 13 women?  (reference for every between-group comparison of p105)

Two networks built from different groups share few edges (105_edge_overlap.tsv).  Whether that means 'different wiring' depends on how many
edges two networks share when they come from the SAME group.  The exercisers (n = 28) can be split into two disjoint halves of 13 women
(7 MICT + 6 HIIT each); the controls give a third set of 13.  For B = 100 splits and each network type of p105:
  within   exerciser half A  vs exerciser half B      (same group, different women)
  between  controls (13 of 15) vs exerciser half A / B (different group, different women)
Reported per pair: shared edges, the number expected by chance (E1 E2 / N pairs), Jaccard, same-sign share, the Spearman correlation of
node degree, and - without any threshold - the correlation of the two full Spearman matrices (6,441 pairs).
Output 05_output/107_reproducibility_splits.tsv (one row per split, pair type and network), 107_reproducibility_summary.tsv."""
import sys, time
import p105_group_networks as G
from p00_setup import *
from multiprocessing import Pool
B_SPLIT, SEED, WORKERS = 100, 20261113, 20
IU = G.IU; TC = (G.KIND[IU[0]] == 'taxon') != (G.KIND[IU[1]] == 'taxon')            # taxon-clinical pairs

def one_split(task):
    b, seed = task; rng = np.random.default_rng(seed); m = rng.permutation(G.GRP['MICT']); h = rng.permutation(G.GRP['HIIT'])
    sets = {'ExA': np.sort(np.r_[m[:7], h[:6]]), 'ExB': np.sort(np.r_[m[7:14], h[6:12]]), 'Ctrl': np.sort(rng.choice(G.GRP['Control'], G.N0, replace=False))}
    nets, Rm = {}, {}
    for k, idx in sets.items():
        theta, coef, lam = G.se_fit((idx, int(rng.integers(1 << 31)))); rule, e176 = G.se_nets(theta, coef); Rm[k] = G.spearman_R(G.RAW[idx])
        nets[k] = dict(SE_rule=rule, SE_E176=e176, SP_E176=G.top_edges(np.abs(Rm[k]), Rm[k], G.E_FIX), theta=theta)
    rows = []
    for kind, a, c in [('within exercisers', 'ExA', 'ExB'), ('controls vs exercisers', 'Ctrl', 'ExA'), ('controls vs exercisers', 'Ctrl', 'ExB')]:
        for v in ['SE_rule', 'SE_E176', 'SP_E176']:
            Sa, Sb = nets[a][v], nets[c][v]; ea, eb = Sa[IU] != 0, Sb[IU] != 0; both = ea & eb; k = int(both.sum())
            rows.append(dict(split=b, pair=kind, a=a, b=c, network=v, edges_a=int(ea.sum()), edges_b=int(eb.sum()), shared=k, expected=ea.sum() * eb.sum() / len(ea), jaccard=k / max(int((ea | eb).sum()), 1),
                             taxon_clinical_a=int((ea & TC).sum()), taxon_clinical_b=int((eb & TC).sum()), taxon_clinical_shared=int((both & TC).sum()), same_sign_share=float((Sa[IU][both] == Sb[IU][both]).mean()) if k else np.nan, degree_rho=float(stats.spearmanr((Sa != 0).sum(1), (Sb != 0).sum(1)).correlation),
                             matrix_r=float(np.corrcoef(Rm[a][IU], Rm[c][IU])[0, 1]) if v == 'SP_E176' else float(np.corrcoef(nets[a]['theta'][IU], nets[c]['theta'][IU])[0, 1])))
    return rows

if __name__ == '__main__':
    t0 = time.time(); rng = np.random.default_rng(SEED)
    with Pool(WORKERS) as pool: res = pool.map(one_split, [(b, int(rng.integers(1 << 31))) for b in range(B_SPLIT)], chunksize=1)
    S = pd.DataFrame([r for rr in res for r in rr]); write_table(S, '107_reproducibility_splits')
    rows = []
    for (v, kind), d in S.groupby(['network', 'pair']):
        r = dict(network=v, pair=kind, comparisons=len(d))
        for m in ['shared', 'expected', 'jaccard', 'taxon_clinical_a', 'taxon_clinical_shared', 'same_sign_share', 'degree_rho', 'matrix_r']: r.update({f'{m}_median': d[m].median(), f'{m}_q025': d[m].quantile(0.025), f'{m}_q975': d[m].quantile(0.975)})
        rows.append(r)
    R = pd.DataFrame(rows)
    # within vs between, per split (paired): share of splits in which the two exerciser halves share more edges than controls do with either half
    for v in R.network.unique():
        w = S[(S.network == v) & (S.pair == 'within exercisers')].set_index('split'); bt = S[(S.network == v) & (S.pair == 'controls vs exercisers')].groupby('split')[['shared', 'matrix_r', 'degree_rho']].mean()
        for m in ['shared', 'matrix_r', 'degree_rho']: R.loc[(R.network == v) & (R.pair == 'within exercisers'), f'{m}_within_above_between_share'] = float((w[m] > bt[m]).mean() + 0.5 * (w[m] == bt[m]).mean())
    write_table(R, '107_reproducibility_summary'); print(R.round(3).to_string(index=False)); print('done', round(time.time() - t0), 's')
