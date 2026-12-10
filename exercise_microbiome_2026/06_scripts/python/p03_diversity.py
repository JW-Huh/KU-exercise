"""p03_diversity.py — alpha diversity (4 levels x 4 indices), beta diversity (4 levels x 3 distances = 12 PCoAs),
PERMANOVA designs, axis-wise shifts for the chosen metric, and PCo–clinical / PCo–taxa correlation tables.
Tables only: the diversity figures are drawn by p14_rarefaction.py / p15_beta_methods.py (from the cached _diversity.pkl)."""
import pickle, itertools, sys
from p00_setup import *
from p01_import import LEVELS

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb'))
subj, sm, dic = D['subj'], D['sm'], D['dic']; ids = subj.index; grp = subj.Group
NPERM = 9999   # raised from 999 on 2026-11-30 so that P values are stable to the third decimal; delete 05_output/_diversity.pkl before re-running
METRICS = ['Bray-Curtis', 'Aitchison', 'robust Aitchison']
MAIN_LEVEL, MAIN_METRIC = 'Genus', 'Aitchison'      # <- chosen for the main figure (strongest exercise-specific signal)
LEVEL_LABEL = {'Family': 'family', 'Genus': 'genus', 'Species': 'species', 'ASV': 'ASV'}

import os
_PK = f'{OUT}/_diversity.pkl'
def compute_all():
    # ------------------------------------------------------------------ alpha diversity
    def alpha_indices(counts):
        x = counts.values.astype(float); p = x / x.sum(axis=0); obs = (x > 0).sum(axis=0)
        with np.errstate(divide='ignore', invalid='ignore'):
            sh = -np.nansum(np.where(p > 0, p * np.log(p), 0), axis=0)
        return pd.DataFrame({'Observed': obs, 'Shannon': sh, 'Evenness': sh / np.log(obs), 'InvSimpson': 1 / (p ** 2).sum(axis=0)}, index=counts.columns)
    ALPHA = {lv: alpha_indices(D['rare'][lv]) for lv in LEVELS}
    rows = []
    for lv in LEVELS:
        for idx in ['Observed', 'Shannon', 'Evenness', 'InvSimpson']:
            a = ALPHA[lv][idx]; b = a.loc['B' + ids].values; af = a.loc['A' + ids].values
            r = dict(level=lv, index=idx)
            for g in GROUPS + ['Exercise']:
                m = (grp != 'Control') if g == 'Exercise' else (grp == g)
                pt = paired_test(af[m.values], b[m.values]); r[f'change_{g}'] = pt['mean_change']; r[f'Ppaired_{g}'] = pt['p_wilcoxon']
            res = ancova_contrasts(af, b, grp)
            for k, (est, se, lo, hi, p) in res.items(): r[f'est_{k}'] = est; r[f'P_{k}'] = p
            rows.append(r)
    AL = pd.DataFrame(rows); write_table(AL, '03_alpha_diversity_tests')

    # ------------------------------------------------------------------ beta diversity: distances, PCoA, PERMANOVA designs
    def distances(level):
        rc = D['rare'][level]; rel = (rc / rc.sum()).T
        bc = pd.DataFrame(squareform(pdist(rel.values, 'braycurtis')), index=rel.index, columns=rel.index)
        C = D['clr'][level]; ai = pd.DataFrame(squareform(pdist(C.values)), index=C.index, columns=C.index)
        R = D['rclr'][level].fillna(0.0); ra = pd.DataFrame(squareform(pdist(R.values)), index=R.index, columns=R.index)
        return {'Bray-Curtis': bc, 'Aitchison': ai, 'robust Aitchison': ra}

    DIST = {lv: distances(lv) for lv in LEVELS}
    PCO = {}; BETA = []
    ex_ids = ids[grp != 'Control']
    for lv in LEVELS:
        for mt in METRICS:
            Dm = DIST[lv][mt]; co, expl = pcoa(Dm, 10); PCO[(lv, mt)] = (co, expl)
            r = dict(level=lv, metric=mt)
            def sub(mask): return Dm.loc[mask, mask]
            for g in GROUPS + ['Exercise']:
                m = sm.index[(sm.Exercise == 'Exercise')] if g == 'Exercise' else sm.index[sm.Group == g]
                pr = permanova(sub(m), sm.loc[m, 'Time'], NPERM, strata=sm.loc[m, 'SubjectID']); r[f'P_time_{g}'] = pr['P']; r[f'R2_time_{g}'] = pr['R2']
            mA = sm.index[sm.Time == 'After']; pr = permanova(sub(mA), sm.loc[mA, 'Exercise'], NPERM); r['P_group_week12'] = pr['P']; r['R2_group_week12'] = pr['R2']
            pr = permanova(sub(mA), sm.loc[mA, 'Group'], NPERM); r['P_3groups_week12'] = pr['P']
            mB = sm.index[sm.Time == 'Before']; pr = permanova(sub(mB), sm.loc[mB, 'Exercise'], NPERM); r['P_group_baseline'] = pr['P']
            lab = np.where((sm.Exercise == 'Exercise') & (sm.Time == 'After'), 'ExAfter', 'Rest'); pr = permanova(Dm, lab, NPERM); r['P_exAfter_vs_rest'] = pr['P']
            delta = co.loc['A' + ids].values - co.loc['B' + ids].values
            Dd = pd.DataFrame(squareform(pdist(delta[:, :5])), index=ids, columns=ids)
            pr = permanova(Dd, np.where(grp == 'Control', 'Control', 'Exercise'), NPERM); r['P_deltaPos_ExC'] = pr['P']; r['R2_deltaPos_ExC'] = pr['R2']
            pr = permanova(Dd, grp, NPERM); r['P_deltaPos_3groups'] = pr['P']
            pr = permanova(Dd.loc[ex_ids, ex_ids], grp[ex_ids], NPERM); r['P_deltaPos_HvM'] = pr['P']
            # within-participant distance (before vs after of the same woman)
            wd = pd.Series([Dm.loc['B' + i, 'A' + i] for i in ids], index=ids)
            r['P_withinDist_3groups'] = stats.kruskal(*[wd[grp == g] for g in GROUPS]).pvalue
            r['P_withinDist_ExC'] = stats.mannwhitneyu(wd[grp != 'Control'], wd[grp == 'Control']).pvalue
            r['expl1'] = expl[0]; r['expl2'] = expl[1]
            BETA.append(r); print(lv, mt, {k: round(v, 3) for k, v in r.items() if k.startswith('P_')})
    BETA = pd.DataFrame(BETA); write_table(BETA, '03_beta_permanova_all_designs')

    # axis-wise shifts (chosen metric) -------------------------------------------------------------
    def axis_shift_table(lv, mt, naxes=10):
        co, expl = PCO[(lv, mt)]; rows = []
        for k in range(min(naxes, co.shape[1])):
            ax_ = co.columns[k]; sh = co.loc['A' + ids, ax_].values - co.loc['B' + ids, ax_].values; sd = co[ax_].std(ddof=1)
            r = dict(level=lv, metric=mt, axis=ax_, expl=expl[k], axis_sd=sd)
            for g in GROUPS + ['Exercise']:
                m = (grp != 'Control') if g == 'Exercise' else (grp == g); d = sh[m.values]
                r[f'shift_{g}'] = d.mean() / sd; r[f'se_{g}'] = d.std(ddof=1) / np.sqrt(len(d)) / sd; r[f'P_{g}'] = stats.wilcoxon(d).pvalue
            r['P_ExC'] = stats.mannwhitneyu(sh[(grp != 'Control').values], sh[(grp == 'Control').values]).pvalue
            r['P_HvM'] = stats.mannwhitneyu(sh[(grp == 'HIIT').values], sh[(grp == 'MICT').values]).pvalue
            r['P_MvC'] = stats.mannwhitneyu(sh[(grp == 'MICT').values], sh[(grp == 'Control').values]).pvalue
            r['P_HvC'] = stats.mannwhitneyu(sh[(grp == 'HIIT').values], sh[(grp == 'Control').values]).pvalue
            rows.append(r)
        return pd.DataFrame(rows)
    SHIFT = pd.concat([axis_shift_table(lv, mt) for lv in LEVELS for mt in METRICS]); write_table(SHIFT, '03_pco_axis_shifts_all')

    # PCo correlations with clinical variables (sample level, n = 86) and with taxa ----------------
    clin_long = pd.concat([CLN['before'].set_index('B' + CLN['before'].index), CLN['after'].set_index('A' + CLN['after'].index)])
    LABEL = dict(zip(CLN['dic_all'].Variable, CLN['dic_all'].Label))
    def pco_correlations(lv, mt, axes, clin_vars=None, taxa_level=None):
        co, expl = PCO[(lv, mt)]; clin_vars = clin_vars or list(dic.Variable); taxa_level = taxa_level or lv
        A = co.loc[clin_long.index, axes].values
        rho, pv = spearman_matrix(A, clin_long[clin_vars].values)
        RC = pd.DataFrame(rho, index=axes, columns=clin_vars); PC = pd.DataFrame(pv, index=axes, columns=clin_vars)
        T = D['clr'][taxa_level].loc[co.index]; rho2, pv2 = spearman_matrix(co[axes].values, T.values)
        RT = pd.DataFrame(rho2, index=axes, columns=T.columns); PT = pd.DataFrame(pv2, index=axes, columns=T.columns)
        # participant-level: axis shift vs clinical change
        sh = pd.DataFrame(co.loc['A' + ids, axes].values - co.loc['B' + ids, axes].values, index=ids, columns=axes)
        rho3, pv3 = spearman_matrix(sh.values, CLN['delta'][clin_vars].values)
        RD = pd.DataFrame(rho3, index=axes, columns=clin_vars); PD = pd.DataFrame(pv3, index=axes, columns=clin_vars)
        return dict(RC=RC, PC=PC, RT=RT, PT=PT, RD=RD, PD=PD)


    return dict(ALPHA=ALPHA, AL=AL, DIST=DIST, PCO=PCO, BETA=BETA, SHIFT=SHIFT, alpha_indices=alpha_indices, pco_correlations=pco_correlations, clin_long=clin_long, LABEL=LABEL)

if os.path.exists(_PK) and not os.environ.get('RECOMPUTE'):
    _d = pickle.load(open(_PK, 'rb')); ALPHA, AL, DIST, PCO, BETA, SHIFT = _d['ALPHA'], _d['AL'], _d['DIST'], _d['PCO'], _d['BETA'], _d['SHIFT']
    clin_long = pd.concat([CLN['before'].set_index('B' + CLN['before'].index), CLN['after'].set_index('A' + CLN['after'].index)]); LABEL = dict(zip(CLN['dic_all'].Variable, CLN['dic_all'].Label))
    def pco_correlations(lv, mt, axes, clin_vars=None, taxa_level=None):
        co, expl = PCO[(lv, mt)]; clin_vars = clin_vars or list(dic.Variable); taxa_level = taxa_level or lv
        A = co.loc[clin_long.index, axes].values; rho, pv = spearman_matrix(A, clin_long[clin_vars].values)
        RC = pd.DataFrame(rho, index=axes, columns=clin_vars); PC = pd.DataFrame(pv, index=axes, columns=clin_vars)
        T = D['clr'][taxa_level].loc[co.index]; rho2, pv2 = spearman_matrix(co[axes].values, T.values)
        RT = pd.DataFrame(rho2, index=axes, columns=T.columns); PT = pd.DataFrame(pv2, index=axes, columns=T.columns)
        sh = pd.DataFrame(co.loc['A' + ids, axes].values - co.loc['B' + ids, axes].values, index=ids, columns=axes)
        rho3, pv3 = spearman_matrix(sh.values, CLN['delta'][clin_vars].values)
        RD = pd.DataFrame(rho3, index=axes, columns=clin_vars); PD = pd.DataFrame(pv3, index=axes, columns=clin_vars)
        return dict(RC=RC, PC=PC, RT=RT, PT=PT, RD=RD, PD=PD)
else:
    _d = compute_all(); ALPHA, AL, DIST, PCO, BETA, SHIFT = _d['ALPHA'], _d['AL'], _d['DIST'], _d['PCO'], _d['BETA'], _d['SHIFT']; pco_correlations = _d['pco_correlations']; clin_long = _d['clin_long']; LABEL = _d['LABEL']
    pickle.dump(dict(ALPHA=ALPHA, AL=AL, DIST=DIST, PCO=PCO, BETA=BETA, SHIFT=SHIFT, MAIN=(MAIN_LEVEL, MAIN_METRIC)), open(_PK, 'wb'))

# ================================================================ TABLES DERIVED FOR THE MAIN METRIC ============================
# (The pre-feedback Figure 2 panels — alpha before/after boxes, the 12 PCoAs, PERMANOVA overview, axis-shift and PCo heatmaps —
#  were removed; the diversity figures now come from p14_rarefaction.py / p15_beta_methods.py.  Only the tables remain here.)
def alpha_standardized_table():
    """Baseline-adjusted exercise-vs-control difference (in baseline-SD units, 95% CI) for all 16 level × index combinations
    — the 'no alpha-diversity effect at any level' table (03_alpha_diversity_Ex_vs_C_standardized)."""
    rows = []
    for lv in LEVELS:
        for idx in ['Observed', 'Shannon', 'Evenness', 'InvSimpson']:
            a = ALPHA[lv][idx]; b = a.loc['B' + ids].values; af = a.loc['A' + ids].values; sd = b.std(ddof=1)
            res = ancova_contrasts(af / sd, b / sd, grp)['Ex_vs_C']
            rows.append(dict(level=lv, index=idx, est=res[0], lo=res[2], hi=res[3], P=res[4]))
    return pd.DataFrame(rows)

if __name__ == '__main__':
    # top axes of the chosen metric (strongest exercise shift) and their PCo–clinical / PCo–taxa correlations
    S = SHIFT[(SHIFT.level == MAIN_LEVEL) & (SHIFT.metric == MAIN_METRIC)].sort_values('P_Exercise')
    top_axes = sorted(set(list(S.axis.head(3)) + list(S[S.P_ExC < 0.05].axis)), key=lambda a: int(a[3:]))
    PCc = pco_correlations(MAIN_LEVEL, MAIN_METRIC, top_axes)
    RC, PC = PCc['RC'], PCc['PC']; RT, PT = PCc['RT'], PCc['PT']
    pd.concat([RC.T.add_prefix('rho_'), PC.T.add_prefix('P_')], axis=1).reset_index().rename(columns={'index': 'Variable'}).to_csv(f'{OUT}/03_pco_clinical_correlations_main.tsv', sep='\t', index=False)
    pd.concat([RT.T.add_prefix('rho_'), PT.T.add_prefix('P_')], axis=1).reset_index().rename(columns={'index': 'Taxon'}).to_csv(f'{OUT}/03_pco_taxa_correlations_main.tsv', sep='\t', index=False)
    write_table(alpha_standardized_table(), '03_alpha_diversity_Ex_vs_C_standardized')
    print('Diversity tables written; top axes', top_axes)
