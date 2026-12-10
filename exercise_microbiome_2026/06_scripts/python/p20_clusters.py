"""p20_clusters.py — the dendrogram clusters of Fig. 3A (C1, C2, C3 …) as units of analysis (candidate Fig. 3 panels F–J, S9 E–I).

Builds on the clusters written by p16_networks2.py (09_output/_clusters.pkl; SparCC correlation distance, Ward linkage, best-silhouette cut).
For every cluster three aggregate scores are computed per sample:
    mean_clr   : mean CLR abundance of the member taxa (the same definition as the module scores of p05; PRIMARY, drawn without suffix)
    z_comp     : composite z-score — each member's CLR standardised by the mean and SD of the 43 baseline samples, then averaged
    log_sum_rel: log10 of the summed rarefied relative abundance of the members (%) — the literal 'aggregate abundance'
and the following are produced for each level (Species = Fig. 3A of the current draft, Genus = alternative):
    (1) week-12 box plots by arm (Control / MICT / HIIT, and Control vs Exercise) with baseline-adjusted ANCOVA contrasts    Fig3F
    (2) before → after paired plots within each arm with paired Wilcoxon P                                                   Fig3F_alt
    (3) member-taxon heat maps: Δ CLR (week 12 − baseline) per participant, and arm means in baseline-SD units               Fig3G
    (4) forest plot of the ANCOVA contrasts (MICT−C, HIIT−C, Exercise−C, HIIT−MICT) per cluster score, baseline-SD units      Fig3H
    (5) cluster score × 29 clinical variables (CLIN_PANEL): cross-sectional and change–change partial Spearman (ASSOC_COVARS)   Fig3I
    (6) cluster score × 7 a-priori composite indices: Δ–Δ Spearman (n = 43) and partial Spearman within exercisers (n = 28)    Fig3J
Tables: 09_output/20_*.tsv.   Parameters: SCORES, PRIMARY, LEVELS, RHO_LIM."""
import pickle
from p00_setup import *
from matplotlib.gridspec import GridSpecFromSubplotSpec

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb')); CLU = pickle.load(open(f'{OUT}/_clusters.pkl', 'rb'))
subj, sm = D['subj'], D['sm']; ids = subj.index; grp = subj.Group; EX = ids[grp != 'Control']
before, after, delta, dic_all = CLN['before'], CLN['after'], CLN['delta'], CLN['dic_all']; LAB = dict(zip(dic_all.Variable, dic_all.Label))
IDX_D, IDX_B, IDX_A = CLN['idx_delta'], CLN['idx_before'], CLN['idx_after']; INDEX = list(IDX_D.columns)
LEVELS = ['Species', 'Genus']
SCORES = {'mean_clr': 'mean CLR of members', 'z_comp': 'composite z-score of members', 'log_sum_rel': 'log₁₀ summed relative abundance (%)',
          'median_clr': 'median CLR of members', 'mean_rclr': 'mean robust CLR of members', 'pc1': 'PC1 of member CLR (sign = mean)', 'frac_present': 'fraction of members detected'}
# index families (all defined from the same member list, no group information):  location (mean / median CLR, mean rCLR), standardised
# (z composite), aggregate (log summed relative abundance), latent (PC1 of the member CLR matrix, 86 samples), occupancy (fraction detected)
PRIMARY = 'mean_clr'
RAINCLOUD_SCORE = 'mean_rclr'   # Fig. 3C main raincloud: mean robust CLR (chosen 2026-10-10 as the clearest across the four contrasts; see 20_cluster_index_ranking.tsv)
RHO_LIM = 0.6
ARM_COL = {g: COL[g] for g in GROUPS}; ARM_COL['Exercise'] = COL['Exercise']

# ---------------------------------------------------------------- cluster scores
def members(level):
    lab = CLU[level]['labels']; cl = sorted({c for c in lab.values() if c != 'unassigned'}, key=lambda c: int(c[1:]))
    return {c: [t for t, l in lab.items() if l == c] for c in cl}

def cluster_scores(level):
    C = D['clr'][level]; rel = D['rel'][level]; M = members(level); S = {}
    mu, sd = C.loc['B' + ids].mean(), C.loc['B' + ids].std(ddof=1); Z = (C - mu) / sd
    for c, mem in M.items():
        S[('mean_clr', c)] = C[mem].mean(axis=1); S[('z_comp', c)] = Z[mem].mean(axis=1)
        S[('log_sum_rel', c)] = np.log10(rel[[m for m in mem if m in rel.columns]].sum(axis=1) * 100 + 0.01)
        S[('median_clr', c)] = C[mem].median(axis=1); S[('mean_rclr', c)] = D['rclr'][level][mem].mean(axis=1).fillna(0)
        Xc = (C[mem] - C[mem].mean()).values; u, sv, vt = np.linalg.svd(Xc, full_matrices=False); pc = u[:, 0] * sv[0]; pc = pc * np.sign(np.corrcoef(pc, C[mem].mean(axis=1))[0, 1])
        S[('pc1', c)] = pd.Series(pc / Xc.shape[1] ** 0.5, index=C.index); S[('frac_present', c)] = (rel[[m for m in mem if m in rel.columns]] > 0).mean(axis=1)
    S = pd.DataFrame(S); S.columns = pd.MultiIndex.from_tuples(S.columns, names=['score', 'cluster']); return S, M

CS = {lv: cluster_scores(lv) for lv in LEVELS}
long = pd.concat([CS[lv][0].stack([0, 1], future_stack=True).rename('value').reset_index().assign(level=lv) for lv in LEVELS])
long.columns = ['sample', 'score', 'cluster', 'value', 'level']; long = long.merge(sm[['SubjectID', 'Time', 'Group']], left_on='sample', right_index=True)
write_table(long[['level', 'score', 'cluster', 'sample', 'SubjectID', 'Time', 'Group', 'value']], '20_cluster_scores_per_sample')
write_table(pd.concat([CLU[lv]['table'].assign(level=lv) for lv in LEVELS]), '20_cluster_members')

# ---------------------------------------------------------------- tests: paired within arm, baseline-adjusted ANCOVA contrasts
def cluster_tests(level):
    S, M = CS[level]; rows = []
    for (sc, c) in S.columns:
        b = S.loc['B' + ids, (sc, c)].values; a = S.loc['A' + ids, (sc, c)].values; sd0 = np.nanstd(b, ddof=1); r = dict(level=level, score=sc, cluster=c, n_taxa=len(M[c]), sd_baseline=sd0)
        for g in GROUPS + ['Exercise']:
            mk = ((grp != 'Control') if g == 'Exercise' else (grp == g)).values; pt = paired_test(a[mk], b[mk]); d = (a - b)[mk]
            r[f'd_{g}'] = pt['mean_change']; r[f'dSD_{g}'] = pt['mean_change'] / sd0; r[f'Ppaired_{g}'] = pt['p_wilcoxon']
            r[f'dSD_lo_{g}'] = (d.mean() - 1.96 * d.std(ddof=1) / np.sqrt(mk.sum())) / sd0; r[f'dSD_hi_{g}'] = (d.mean() + 1.96 * d.std(ddof=1) / np.sqrt(mk.sum())) / sd0
        for k, (est, se, lo, hi, p) in ancova_contrasts(a, b, grp).items():
            r[f'est_{k}'] = est; r[f'estSD_{k}'] = est / sd0; r[f'loSD_{k}'] = lo / sd0; r[f'hiSD_{k}'] = hi / sd0; r[f'P_{k}'] = p
        # week-12 group comparisons without baseline adjustment (Kruskal–Wallis, Mann–Whitney) for completeness
        r['P_KW_week12'] = stats.kruskal(*[a[(grp == g).values] for g in GROUPS]).pvalue; r['P_MW_week12_Ex_vs_C'] = stats.mannwhitneyu(a[(grp != 'Control').values], a[(grp == 'Control').values]).pvalue
        rows.append(r)
    return pd.DataFrame(rows)
CT = pd.concat([cluster_tests(lv) for lv in LEVELS]); write_table(CT, '20_cluster_tests')
print(CT[CT.score == PRIMARY][['level', 'cluster', 'n_taxa', 'dSD_Control', 'Ppaired_Control', 'dSD_MICT', 'Ppaired_MICT', 'dSD_HIIT', 'Ppaired_HIIT', 'estSD_Ex_vs_C', 'P_Ex_vs_C', 'estSD_HIIT_vs_MICT', 'P_HIIT_vs_MICT']].round(3).to_string())

# ---------------------------------------------------------------- member-taxon change tables (per taxon Δ in baseline-SD units, per arm)
def member_delta(level):
    C = D['clr'][level]; S, M = CS[level]; rows = []
    for c, mem in M.items():
        for t in mem:
            b = C.loc['B' + ids, t].values; a = C.loc['A' + ids, t].values; sd0 = np.std(b, ddof=1); r = dict(level=level, cluster=c, taxon=t, sd_baseline=sd0)
            for g in GROUPS + ['Exercise']:
                mk = ((grp != 'Control') if g == 'Exercise' else (grp == g)).values; pt = paired_test(a[mk], b[mk]); r[f'dSD_{g}'] = pt['mean_change'] / sd0; r[f'Ppaired_{g}'] = pt['p_wilcoxon']
            for k, (est, se, lo, hi, p) in ancova_contrasts(a, b, grp).items(): r[f'estSD_{k}'] = est / sd0; r[f'P_{k}'] = p
            rows.append(r)
    return pd.DataFrame(rows)
MD = pd.concat([member_delta(lv) for lv in LEVELS]); write_table(MD, '20_cluster_member_delta')

# ---------------------------------------------------------------- cluster × clinical (same estimator as the Fig. 4C screen: partial Spearman, ASSOC_COVARS)
def cluster_clinical(level, score=PRIMARY, variables=CLIN_PANEL, covars=ASSOC_COVARS):
    S, M = CS[level]; cl = list(M); X = S[score]
    covs = {'Age': subj.Age, 'Height': subj.Height, 'BMI': before.BMI}
    Zc = np.column_stack([np.r_[covs[c][EX].values, covs[c][EX].values] for c in covars] + [np.r_[np.zeros(len(EX)), np.ones(len(EX))]])
    Zd = np.column_stack([covs[c][EX].values for c in covars]) if covars else np.zeros((len(EX), 0))
    Xc = pd.concat([X.loc['B' + EX], X.loc['A' + EX]]).values; Yc = pd.concat([before.loc[EX, variables], after.loc[EX, variables]]).values
    Xd = X.loc['A' + EX].values - X.loc['B' + EX].values; Yd = delta.loc[EX, variables].values
    rc, pc, nc = partial_spearman_block(Xc, Yc, Zc); rd, pdl, nd = partial_spearman_block(Xd, Yd, Zd)
    rows = [dict(level=level, score=score, cluster=c, variable=v, rho_cor=rc[i, j], P_cor=pc[i, j], n_cor=nc[i, j], rho_delta=rd[i, j], P_delta=pdl[i, j], n_delta=nd[i, j]) for i, c in enumerate(cl) for j, v in enumerate(variables)]
    R = pd.DataFrame(rows); R['same_sign'] = np.sign(R.rho_cor) == np.sign(R.rho_delta); R['P_combined'] = np.sqrt(R.P_cor * R.P_delta); R['covariates'] = '+'.join(covars); return R
CC = pd.concat([cluster_clinical(lv, sc) for lv in LEVELS for sc in SCORES]); write_table(CC, '20_cluster_clinical_correlations')

def cluster_index(level, score=PRIMARY, covars=ASSOC_COVARS):
    """Cluster change vs composite-index change: Spearman in all 43 participants (as Fig. 4G) and partial Spearman (covars) within the 28 exercisers."""
    S, M = CS[level]; cl = list(M); X = S[score]; rows = []
    dX_all = pd.DataFrame({c: X.loc['A' + ids].values - X.loc['B' + ids].values for c in [None]}) if False else None
    Xd_all = np.column_stack([X.loc['A' + ids, c].values - X.loc['B' + ids, c].values for c in cl]); Xd_ex = np.column_stack([X.loc['A' + EX, c].values - X.loc['B' + EX, c].values for c in cl])
    r1, p1, n1 = corr_block(Xd_all, IDX_D.loc[ids, INDEX].values, 'spearman')
    covs = {'Age': subj.Age, 'Height': subj.Height, 'BMI': before.BMI}; Zd = np.column_stack([covs[c][EX].values for c in covars])
    r2, p2, n2 = partial_spearman_block(Xd_ex, IDX_D.loc[EX, INDEX].values, Zd)
    for i, c in enumerate(cl):
        for j, k in enumerate(INDEX):
            rows.append(dict(level=level, score=score, cluster=c, index=k, rho_all=r1[i, j], P_all=p1[i, j], n_all=n1[i, j], rho_ex_partial=r2[i, j], P_ex_partial=p2[i, j], n_ex=n2[i, j]))
    return pd.DataFrame(rows)
CI = pd.concat([cluster_index(lv, sc) for lv in LEVELS for sc in SCORES]); write_table(CI, '20_cluster_index_correlations')

# ================================================================ figures
def _p_bracket(ax, x0, x1, y, p, fs=5, lw=0.6, italic_p=True):
    ax.plot([x0, x0, x1, x1], [y, y + 0.012, y + 0.012, y], color='black', lw=lw, transform=ax.get_xaxis_transform(), clip_on=False)
    ax.text((x0 + x1) / 2, y + 0.02, fmt_p(p, prefix=r'$\mathit{P}$' if italic_p else 'P'), ha='center', va='bottom', fontsize=fs, transform=ax.get_xaxis_transform())

BOX_TEST = 'wilcoxon'   # P above the week-12 boxes: 'wilcoxon' = unadjusted two-sided Wilcoxon rank-sum on the plotted values (matches what is drawn) |
                        # 'ancova' = baseline-adjusted ANCOVA contrasts (the inferential test, reported in the forest plot / Table and the text)
def draw_cluster_box(fig, spec, level, score=PRIMARY, arms=('Control', 'MICT', 'HIIT'), time='After', title_n=True, fs=6, test=None):
    """(1) Week-12 (time='After') cluster scores by arm; dots = participants; box = median / IQR; P above = BOX_TEST
    (MICT−C, HIIT−MICT, HIIT−C for three arms; Exercise−C for two). Returns the axes (one per cluster)."""
    test = test or BOX_TEST
    S, M = CS[level]; cl = list(M); gs = GridSpecFromSubplotSpec(1, len(cl), subplot_spec=spec, wspace=0.45); axes = []
    pre = 'A' if time == 'After' else 'B'; T = CT[(CT.level == level) & (CT.score == score)].set_index('cluster')
    for k, c in enumerate(cl):
        ax = fig.add_subplot(gs[k]); x = S.loc[pre + ids, (score, c)]; g = grp.values if 'Exercise' not in arms else np.where(grp.values == 'Control', 'Control', 'Exercise')
        data = [x.values[g == a] for a in arms]; rng = np.random.default_rng(k)
        bp = ax.boxplot(data, positions=range(len(arms)), widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color='black', lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6), boxprops=dict(lw=0.6))
        for patch, a in zip(bp['boxes'], arms): patch.set_facecolor(ARM_COL[a]); patch.set_alpha(0.25); patch.set_edgecolor(ARM_COL[a])
        for i, (a, d) in enumerate(zip(arms, data)): ax.scatter(i + rng.uniform(-0.18, 0.18, len(d)), d, s=9, color=ARM_COL[a], alpha=0.85, lw=0, zorder=3)
        ax.set_xticks(range(len(arms))); ax.set_xticklabels([a if a != 'Exercise' else 'Exercise\n(MICT + HIIT)' for a in arms], fontsize=fs - 0.5)
        if test == 'wilcoxon': pw = lambda i, j: stats.mannwhitneyu(data[i], data[j], alternative='two-sided').pvalue
        else: pw = lambda i, j: T.loc[c, {(0, 1): 'P_Ex_vs_C' if 'Exercise' in arms else 'P_MICT_vs_C', (1, 2): 'P_HIIT_vs_MICT', (0, 2): 'P_HIIT_vs_C'}[(i, j)]]
        if 'Exercise' in arms: _p_bracket(ax, 0, 1, 1.02, pw(0, 1), fs=fs - 1)
        else: _p_bracket(ax, 0, 1, 1.02, pw(0, 1), fs=fs - 1); _p_bracket(ax, 1, 2, 1.10, pw(1, 2), fs=fs - 1); _p_bracket(ax, 0, 2, 1.18, pw(0, 2), fs=fs - 1)
        ax.set_title(f'{c} ({len(M[c])} taxa)' if title_n else c, fontsize=fs + 0.5, pad=30 if 'Exercise' not in arms else 14, color=CLU[level]['colors'][c], fontweight='bold')
        if k == 0: ax.set_ylabel(f"Cluster score, {'week 12' if time == 'After' else 'baseline'}\n({SCORES[score]})", fontsize=fs)
        ax.tick_params(axis='y', labelsize=fs - 0.5); axes.append(ax)
    return axes

def draw_cluster_raincloud(fig, spec, level, score=PRIMARY, arms=('Control', 'MICT', 'HIIT'), time='After', title_n=True, fs=6, test=None, bw=0.45, wspace=0.25, y_scale=0.6):
    """Raincloud version of draw_cluster_box: per arm a half-violin (Gaussian KDE, bandwidth = Scott × bw scale, cut at the data range) to the
    right, a narrow box (median / IQR, whiskers 1.5 IQR) in the middle and the participants as jittered dots to the left.  Same P brackets."""
    test = test or BOX_TEST
    S, M = CS[level]; cl = list(M); gs = GridSpecFromSubplotSpec(1, len(cl), subplot_spec=spec, wspace=wspace); axes = []
    pre = 'A' if time == 'After' else 'B'; T = CT[(CT.level == level) & (CT.score == score)].set_index('cluster')
    for k, c in enumerate(cl):
        ax = fig.add_subplot(gs[k]); x = S.loc[pre + ids, (score, c)]; g = grp.values if 'Exercise' not in arms else np.where(grp.values == 'Control', 'Control', 'Exercise')
        data = [x.values[g == a] for a in arms]; rng = np.random.default_rng(k)
        for i, (a, d) in enumerate(zip(arms, data)):
            kde = stats.gaussian_kde(d); kde.set_bandwidth(kde.factor * bw / 0.45 * 0.9); yy = np.linspace(d.min(), d.max(), 200); dens = kde(yy); dens = dens / dens.max() * 0.38
            ax.fill_betweenx(yy, i + 0.06, i + 0.06 + dens, color=ARM_COL[a], alpha=0.35, lw=0); ax.plot(i + 0.06 + dens, yy, color=ARM_COL[a], lw=0.6)
            q1, med, q3 = np.percentile(d, [25, 50, 75]); iqr = q3 - q1; lo = d[d >= q1 - 1.5 * iqr].min(); hi = d[d <= q3 + 1.5 * iqr].max(); bc = ARM_COL[a]
            ax.add_patch(matplotlib.patches.Rectangle((i - 0.04, q1), 0.08, q3 - q1, facecolor='white', edgecolor=bc, lw=0.8, zorder=4))
            ax.plot([i, i], [lo, q1], color=bc, lw=0.7, zorder=3); ax.plot([i, i], [q3, hi], color=bc, lw=0.7, zorder=3); ax.plot([i - 0.04, i + 0.04], [med, med], color=bc, lw=1.3, zorder=5)
            ax.scatter(i - 0.22 + rng.uniform(-0.09, 0.09, len(d)), d, s=8, color=ARM_COL[a], alpha=0.85, lw=0, zorder=3)
        if test == 'wilcoxon': pw = lambda i, j: stats.mannwhitneyu(data[i], data[j], alternative='two-sided').pvalue
        else: pw = lambda i, j: T.loc[c, {(0, 1): 'P_Ex_vs_C' if 'Exercise' in arms else 'P_MICT_vs_C', (1, 2): 'P_HIIT_vs_MICT', (0, 2): 'P_HIIT_vs_C'}[(i, j)]]
        if 'Exercise' in arms: _p_bracket(ax, 0, 1, 1.02, pw(0, 1), fs=fs - 1)
        else: _p_bracket(ax, 0, 1, 1.02, pw(0, 1), fs=fs - 1); _p_bracket(ax, 1, 2, 1.10, pw(1, 2), fs=fs - 1); _p_bracket(ax, 0, 2, 1.18, pw(0, 2), fs=fs - 1)
        ax.set_xlim(-0.45, len(arms) - 0.5); ax.set_xticks(range(len(arms))); ax.set_xticklabels([a if a != 'Exercise' else 'Exercise\n(MICT + HIIT)' for a in arms], fontsize=fs - 0.5)
        ax.set_title(f'{c} ({len(M[c])} taxa)' if title_n else c, fontsize=fs + 0.5, pad=30 if 'Exercise' not in arms else 14, color=CLU[level]['colors'][c], fontweight='bold')
        if k == 0: ax.set_ylabel(f"Cluster score, {'week 12' if time == 'After' else 'baseline'}\n({SCORES[score]})", fontsize=fs * y_scale)
        ax.tick_params(axis='y', labelsize=(fs - 0.5) * y_scale); axes.append(ax)
    return axes

def draw_cluster_paired(fig, spec, level, score=PRIMARY, fs=6):
    """(2) Baseline → week 12 within each arm: one thin line per participant, arm mean ± SE as thick line; paired Wilcoxon P per arm; ANCOVA Ex−C in the title."""
    S, M = CS[level]; cl = list(M); gs = GridSpecFromSubplotSpec(1, len(cl), subplot_spec=spec, wspace=0.4); axes = []; T = CT[(CT.level == level) & (CT.score == score)].set_index('cluster')
    for k, c in enumerate(cl):
        ax = fig.add_subplot(gs[k]); b = S.loc['B' + ids, (score, c)].values; a = S.loc['A' + ids, (score, c)].values; ymax = max(a.max(), b.max()); ymin = min(a.min(), b.min()); span = ymax - ymin
        for i, g in enumerate(GROUPS):
            mk = (grp == g).values; x0, x1 = i * 3, i * 3 + 1
            for bb, aa in zip(b[mk], a[mk]): ax.plot([x0, x1], [bb, aa], color=ARM_COL[g], lw=0.45, alpha=0.45)
            ax.errorbar([x0, x1], [b[mk].mean(), a[mk].mean()], yerr=[b[mk].std(ddof=1) / np.sqrt(mk.sum()), a[mk].std(ddof=1) / np.sqrt(mk.sum())], color=ARM_COL[g], lw=1.6, capsize=2, zorder=4, marker='o', ms=3)
            ax.text(x0 + 0.5, ymax + span * 0.05, fmt_p(T.loc[c, f'Ppaired_{g}']), ha='center', va='bottom', fontsize=fs - 1.2)
        ax.set_xticks([0, 1, 3, 4, 6, 7]); ax.set_xticklabels(['B', '12', 'B', '12', 'B', '12'], fontsize=fs - 0.8)
        for i, g in enumerate(GROUPS): ax.text(i * 3 + 0.5, -0.17, g, ha='center', va='top', fontsize=fs - 0.5, color=ARM_COL[g], transform=ax.get_xaxis_transform())
        ax.set_ylim(ymin - span * 0.05, ymax + span * 0.22); ax.set_title(f"{c} ({len(M[c])} taxa) · Ex−C {fmt_p(T.loc[c, 'P_Ex_vs_C'])}", fontsize=fs, color=CLU[level]['colors'][c], fontweight='bold')
        if k == 0: ax.set_ylabel(f'Cluster score ({SCORES[score]})', fontsize=fs)
        ax.tick_params(axis='y', labelsize=fs - 0.5); axes.append(ax)
    return axes

def draw_member_heatmap_participants(fig, spec, level, what='delta', fs=5):
    """(3a) Member taxa (rows, grouped by cluster) × participants (columns, grouped by arm, ordered within arm by the cluster-score change):
    Δ CLR (week 12 − baseline) when what='delta'; z-scored week-12 CLR (per taxon across all 43 week-12 samples) when what='week12'.
    A bottom strip shows the cluster score of each participant (same quantity)."""
    S, M = CS[level]; cl = list(M); C = D['clr'][level]; taxa = [t for c in cl for t in M[c]]
    if what == 'delta': V = pd.DataFrame(C.loc['A' + ids, taxa].values - C.loc['B' + ids, taxa].values, index=ids, columns=taxa); Sc = pd.DataFrame({c: S.loc['A' + ids, (PRIMARY, c)].values - S.loc['B' + ids, (PRIMARY, c)].values for c in cl}, index=ids); lab = 'Δ CLR (week 12 − baseline)'; vmax = 3
    else: V = C.loc['A' + ids, taxa].set_axis(ids); V = (V - V.mean()) / V.std(ddof=1); Sc = pd.DataFrame({c: S.loc['A' + ids, (PRIMARY, c)].values for c in cl}, index=ids); Sc = (Sc - Sc.mean()) / Sc.std(ddof=1); lab = 'week-12 CLR (z per taxon)'; vmax = 2.5
    order = []
    for g in GROUPS: sub = ids[(grp == g).values]; order += list(sub[np.argsort(-Sc.loc[sub].mean(axis=1).values)])
    V = V.loc[order]; Sc = Sc.loc[order]
    gs = GridSpecFromSubplotSpec(2, 1, subplot_spec=spec, height_ratios=[len(taxa), max(len(cl) * 1.6, 3)], hspace=0.04)
    ax = fig.add_subplot(gs[0]); im = ax.imshow(V.T.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto', interpolation='nearest')
    taxon_ticklabels(ax, range(len(taxa)), taxa, fontsize=fs - 0.6, pad=2, colors=[CLU[level]['colors'][c] for c in cl for _ in M[c]]); ax.set_xticks([]); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    y0 = 0
    for c in cl: ax.axhline(y0 + len(M[c]) - 0.5, color='white', lw=1.2); ax.text(-0.3 if level == 'Species' else -0.26, y0 + len(M[c]) / 2 - 0.5, c, ha='right', va='center', fontsize=fs + 1, fontweight='bold', color=CLU[level]['colors'][c], transform=matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData), rotation=90); y0 += len(M[c])
    x0 = 0
    for g in GROUPS:
        n = int((grp == g).sum()); ax.axvline(x0 + n - 0.5, color='white', lw=1.2); ax.text(x0 + n / 2 - 0.5, -0.8, f'{g} (n = {n})', ha='center', va='bottom', fontsize=fs + 0.5, color=ARM_COL[g], fontweight='bold'); x0 += n
    ax.set_xlim(-0.5, len(order) - 0.5)
    ax2 = fig.add_subplot(gs[1]); ax2.imshow(Sc.T.values, cmap='RdBu_r', vmin=-vmax / 2 if what == 'delta' else -vmax, vmax=vmax / 2 if what == 'delta' else vmax, aspect='auto', interpolation='nearest')
    ax2.set_yticks(range(len(cl))); ax2.set_yticklabels([f'{c} score' for c in cl], fontsize=fs); ax2.set_xticks(range(len(order))); ax2.set_xticklabels(order, fontsize=fs - 2, rotation=90); ax2.tick_params(length=0); ax2.spines[:].set_visible(False)
    x0 = 0
    for g in GROUPS: n = int((grp == g).sum()); ax2.axvline(x0 + n - 0.5, color='white', lw=1.2); x0 += n
    cb = fig.colorbar(im, ax=[ax, ax2], fraction=0.02, pad=0.01, aspect=30); cb.set_label(lab + ('; strip: cluster score, half range' if what == 'delta' else '; strip: cluster score z'), fontsize=fs); cb.ax.tick_params(labelsize=fs - 0.5)
    return ax, ax2

def draw_member_heatmap_arms(fig, spec, level, fs=5.2):
    """(3b) Compact version: member taxa × arm mean Δ CLR in baseline-SD units, with paired Wilcoxon markers (* P < 0.1, ○ P < 0.05, ● P < 0.01);
    right-hand columns: ANCOVA exercise vs control and HIIT vs MICT estimates (SD units) with their P markers."""
    S, M = CS[level]; cl = list(M); T = MD[MD.level == level].set_index('taxon'); taxa = [t for c in cl for t in M[c]]
    cols = [('dSD_Control', 'Ppaired_Control', 'Control'), ('dSD_MICT', 'Ppaired_MICT', 'MICT'), ('dSD_HIIT', 'Ppaired_HIIT', 'HIIT'), ('estSD_Ex_vs_C', 'P_Ex_vs_C', 'Ex − C'), ('estSD_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'HIIT − MICT')]
    V = np.array([[T.loc[t, c[0]] for c in cols] for t in taxa]); P = np.array([[T.loc[t, c[1]] for c in cols] for t in taxa])
    ax = fig.add_subplot(spec); im = ax.imshow(V, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    for i in range(V.shape[0]):
        for j in range(V.shape[1]):
            s = sig_mark(P[i, j])
            if s: ax.text(j, i, s, ha='center', va='center' if s != '*' else 'center_baseline', fontsize=fs if s != '*' else fs + 2, color='white' if abs(V[i, j]) > 0.6 else 'black')
    ax.axvline(2.5, color='black', lw=0.6); taxon_ticklabels(ax, range(len(taxa)), taxa, fontsize=fs - 0.4, pad=2, colors=[CLU[level]['colors'][c] for c in cl for _ in M[c]])
    y0 = 0
    for c in cl: ax.axhline(y0 + len(M[c]) - 0.5, color='white', lw=1.4); ax.text(len(cols) - 0.35, y0 + len(M[c]) / 2 - 0.5, c, ha='left', va='center', fontsize=fs + 1, fontweight='bold', color=CLU[level]['colors'][c]); y0 += len(M[c])
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[2] for c in cols], fontsize=fs, rotation=45, ha='left', rotation_mode='anchor'); ax.xaxis.tick_top(); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    ax.text(1, -4.6, 'paired Δ within arm', ha='center', va='bottom', fontsize=fs, color='#555555', clip_on=False); ax.text(3.5, -4.6, 'ANCOVA, week 12', ha='center', va='bottom', fontsize=fs, color='#555555', clip_on=False)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.1, aspect=25); cb.set_label('Δ CLR, week 12 − baseline (baseline-SD units)\n* P < 0.1, ○ P < 0.05, ● P < 0.01', fontsize=fs); cb.ax.tick_params(labelsize=fs - 0.5); return ax

CONTRASTS = [('MICT_vs_C', 'MICT − Control', COL['MICT']), ('HIIT_vs_C', 'HIIT − Control', COL['HIIT']), ('Ex_vs_C', 'Exercise − Control', COL['Exercise']), ('HIIT_vs_MICT', 'HIIT − MICT', '#555555')]
def draw_cluster_forest(fig, spec, level, scores=None, fs=6):
    """(4) Baseline-adjusted ANCOVA contrasts of the cluster scores (estimate ± 95 % CI in baseline-SD units); one column per score definition."""
    scores = scores or list(SCORES); S, M = CS[level]; cl = list(M); gs = GridSpecFromSubplotSpec(1, len(scores), subplot_spec=spec, wspace=0.12); axes = []
    for k, sc in enumerate(scores):
        ax = fig.add_subplot(gs[k]); T = CT[(CT.level == level) & (CT.score == sc)].set_index('cluster'); y = 0; ticks = []; names = []
        for c in cl:
            for key, lab, col in CONTRASTS:
                est, lo, hi, p = T.loc[c, f'estSD_{key}'], T.loc[c, f'loSD_{key}'], T.loc[c, f'hiSD_{key}'], T.loc[c, f'P_{key}']
                ax.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt='o', color=col, ms=3.2, lw=0.9, capsize=1.5, mfc=col if p < 0.05 else (matplotlib.colors.to_hex(0.45 * np.array(matplotlib.colors.to_rgb(col)) + 0.55) if p < 0.1 else 'white'), mew=0.9)   # filled P < 0.05, tinted P < 0.1, open otherwise
                ax.text(ax.get_xlim()[1] if False else 0, y, '', fontsize=1)
                ticks.append(y); names.append(lab if k == 0 else ''); y += 1
            if k == 0: ax.text(-0.5, y - 2.9, c, transform=matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData), ha='right', va='center', fontsize=fs + 1.5, fontweight='bold', color=CLU[level]['colors'][c])
            y += 0.8
        xmax = max(abs(T[[f'loSD_{k2}' for k2, _, _ in CONTRASTS] + [f'hiSD_{k2}' for k2, _, _ in CONTRASTS]].values).max() * 1.1, 0.5)
        for yy, c in zip(np.cumsum([0] + [len(CONTRASTS) + 0.8] * (len(cl) - 1)), cl):
            for j, (key, lab, col) in enumerate(CONTRASTS): ax.text(xmax * 1.04, yy + j, fmt_p(T.loc[c, f'P_{key}']), fontsize=fs - 1.3, va='center', ha='left', fontweight='bold' if T.loc[c, f'P_{key}'] < 0.1 else 'normal')
        ax.axvline(0, color='black', lw=0.6); ax.set_xlim(-xmax, xmax * 1.55); ax.set_yticks(ticks); ax.set_yticklabels(names, fontsize=fs - 0.5); ax.invert_yaxis(); ax.tick_params(axis='y', length=0)
        if k: ax.spines['left'].set_visible(False)
        ax.set_title(SCORES[sc] + ('  (primary)' if sc == PRIMARY else ''), fontsize=fs - 0.3); ax.set_xlabel('Estimate (baseline-SD units), 95 % CI', fontsize=fs - 0.5)
        if k == len(scores) - 1: ax.legend(handles=[matplotlib.lines.Line2D([], [], marker='o', ls='none', color='#555555', mfc=m, mew=0.9, ms=3.2, label=l) for m, l in [('#555555', 'P < 0.05'), ('#B9B9B9', 'P < 0.1'), ('white', 'P ≥ 0.1')]], loc='upper center', bbox_to_anchor=(0.5 if len(scores) == 1 else 1.0, -0.16), ncol=3, fontsize=fs - 1, frameon=False, handletextpad=0.2, columnspacing=1.2); ax.tick_params(axis='x', labelsize=fs - 0.8); axes.append(ax)
    return axes

def _heat(ax, R, P, xt, yt, fs, vlim=RHO_LIM, cmap='RdBu_r'):
    im = ax.imshow(R, cmap=cmap, vmin=-vlim, vmax=vlim, aspect='auto')
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            s = sig_mark(P[i, j])
            if s: ax.text(j, i, s, ha='center', va='center' if s != '*' else 'center_baseline', fontsize=fs + 0.5 if s != '*' else fs + 3, color='white' if abs(R[i, j]) > 0.6 * vlim else 'black')
    ax.set_xticks(range(R.shape[1])); ax.set_xticklabels(xt, rotation=60, ha='right', fontsize=fs, rotation_mode='anchor'); ax.set_yticks(range(R.shape[0])); ax.set_yticklabels(yt, fontsize=fs + 0.5); ax.tick_params(length=0); ax.spines[:].set_visible(False); return im

def draw_cluster_clinical_heatmap(fig, spec, level, score=PRIMARY, fs=5.2):
    """(5) Cluster score × clinical panel: top = cross-sectional partial Spearman (56 exercise assessments; ASSOC_COVARS + time point),
    bottom = change–change partial Spearman (n = 28 exercisers; ASSOC_COVARS). * P < 0.1, ○ P < 0.05, ● P < 0.01."""
    R = CC[(CC.level == level) & (CC.score == score)]; cl = list(R.cluster.unique()); V = CLIN_PANEL
    Rc = R.pivot(index='cluster', columns='variable', values='rho_cor').loc[cl, V]; Pc = R.pivot(index='cluster', columns='variable', values='P_cor').loc[cl, V]
    Rd = R.pivot(index='cluster', columns='variable', values='rho_delta').loc[cl, V]; Pd = R.pivot(index='cluster', columns='variable', values='P_delta').loc[cl, V]
    gs = GridSpecFromSubplotSpec(2, 1, subplot_spec=spec, hspace=0.08); ax1 = fig.add_subplot(gs[0]); ax2 = fig.add_subplot(gs[1])
    im = _heat(ax1, Rc.values, Pc.values, [''] * len(V), [f'{c}' for c in cl], fs); ax1.set_xticks([]); ax1.set_ylabel('Cross-sectional\n(56 assessments)', fontsize=fs)
    _heat(ax2, Rd.values, Pd.values, [LAB[v] for v in V], [f'Δ {c}' for c in cl], fs); ax2.set_ylabel('Change–change\n(n = 28)', fontsize=fs)
    for ax in (ax1, ax2):
        for t, c in zip(ax.get_yticklabels(), cl): t.set_color(CLU[level]['colors'][c]); t.set_fontweight('bold')
    cb = fig.colorbar(im, ax=[ax1, ax2], fraction=0.025, pad=0.02, aspect=20); cb.set_label(f"Partial Spearman ρ ({', '.join(ASSOC_COVARS)})\n* P < 0.1, ○ P < 0.05, ● P < 0.01", fontsize=fs); cb.ax.tick_params(labelsize=fs - 0.5)
    return ax1, ax2

def draw_cluster_index_heatmap(fig, spec, level, score=PRIMARY, fs=5.5):
    """(6) Cluster change × change of the seven a-priori composite indices: left = Spearman, all 43 participants (as Fig. 4G);
    right = partial Spearman (ASSOC_COVARS) within the 28 exercisers. Index Δ is signed so that + = improvement."""
    R = CI[(CI.level == level) & (CI.score == score)]; cl = list(R.cluster.unique())
    gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=spec, wspace=0.08); ax1 = fig.add_subplot(gs[0]); ax2 = fig.add_subplot(gs[1])
    _heat(ax1, R.pivot(index='cluster', columns='index', values='rho_all').loc[cl, INDEX].values, R.pivot(index='cluster', columns='index', values='P_all').loc[cl, INDEX].values, INDEX, [f'Δ {c}' for c in cl], fs)
    im = _heat(ax2, R.pivot(index='cluster', columns='index', values='rho_ex_partial').loc[cl, INDEX].values, R.pivot(index='cluster', columns='index', values='P_ex_partial').loc[cl, INDEX].values, INDEX, [''] * len(cl), fs); ax2.set_yticks([])
    ax1.set_title('All participants (n = 43), Spearman', fontsize=fs + 0.5); ax2.set_title(f"Exercisers (n = 28), partial Spearman ({', '.join(ASSOC_COVARS)})", fontsize=fs + 0.5)
    for t, c in zip(ax1.get_yticklabels(), cl): t.set_color(CLU[level]['colors'][c]); t.set_fontweight('bold')
    cb = fig.colorbar(im, ax=[ax1, ax2], fraction=0.03, pad=0.02, aspect=15); cb.set_label('ρ, Δ cluster score vs Δ index (+ = improvement)\n* P < 0.1, ○ P < 0.05, ● P < 0.01', fontsize=fs - 0.3); cb.ax.tick_params(labelsize=fs - 0.5)
    return ax1, ax2

if __name__ == '__main__':
    for lv in LEVELS:
        n_cl = len(members(lv)); sfx = f'_{lv}'; W = 32 * n_cl + 20
        for sc in SCORES:
            tag = '' if sc == PRIMARY else f'_alt_{sc}'
            fig = new_fig(W, 55); draw_cluster_box(fig, fig.add_gridspec(1, 1, left=0.1, right=0.98, top=0.78, bottom=0.12)[0], lv, sc); save_panel(fig, f'Fig3F_cluster_box_week12_3arms{tag}{sfx}')
            fig = new_fig(W, 55); draw_cluster_raincloud(fig, fig.add_gridspec(1, 1, left=0.1, right=0.98, top=0.78, bottom=0.12)[0], lv, sc); save_panel(fig, f'Fig3F_alt_cluster_raincloud_week12_3arms{tag}{sfx}')
            fig = new_fig(W, 55); draw_cluster_box(fig, fig.add_gridspec(1, 1, left=0.1, right=0.98, top=0.78, bottom=0.12)[0], lv, sc, time='Before', test='wilcoxon'); save_panel(fig, f'Fig3F_alt_cluster_box_baseline_3arms{tag}{sfx}')
            fig = new_fig(W * 0.85, 48); draw_cluster_box(fig, fig.add_gridspec(1, 1, left=0.1, right=0.98, top=0.84, bottom=0.14)[0], lv, sc, arms=('Control', 'Exercise')); save_panel(fig, f'Fig3F_cluster_box_week12_Ex_vs_C{tag}{sfx}')
            fig = new_fig(W * 1.1, 50); draw_cluster_paired(fig, fig.add_gridspec(1, 1, left=0.1, right=0.98, top=0.88, bottom=0.18)[0], lv, sc); save_panel(fig, f'Fig3F_alt_cluster_before_after{tag}{sfx}')
            fig = new_fig(180, 42); draw_cluster_clinical_heatmap(fig, fig.add_gridspec(1, 1, left=0.08, right=0.9, top=0.95, bottom=0.3)[0], lv, sc); save_panel(fig, f'Fig3I_cluster_clinical_heatmap{tag}{sfx}')
            fig = new_fig(120, 32); draw_cluster_index_heatmap(fig, fig.add_gridspec(1, 1, left=0.08, right=0.86, top=0.85, bottom=0.35)[0], lv, sc); save_panel(fig, f'Fig3J_cluster_index_heatmap{tag}{sfx}')
        n_tax = sum(len(m) for m in members(lv).values())
        fig = new_fig(180, 2.3 * n_tax + 20); draw_member_heatmap_participants(fig, fig.add_gridspec(1, 1, left=0.2, right=0.9, top=0.95, bottom=0.08)[0], lv, 'delta'); save_panel(fig, f'Fig3G_cluster_member_heatmap_delta_participants{sfx}')
        fig = new_fig(180, 2.3 * n_tax + 20); draw_member_heatmap_participants(fig, fig.add_gridspec(1, 1, left=0.2, right=0.9, top=0.95, bottom=0.08)[0], lv, 'week12'); save_panel(fig, f'Fig3G_alt_cluster_member_heatmap_week12_participants{sfx}')
        fig = new_fig(110, 2.4 * n_tax + 22); draw_member_heatmap_arms(fig, fig.add_gridspec(1, 1, left=0.4, right=0.76, top=0.9, bottom=0.03)[0], lv); save_panel(fig, f'Fig3G_cluster_member_heatmap_arms{sfx}')
        fig = new_fig(170, 14 * n_cl + 24); draw_cluster_forest(fig, fig.add_gridspec(1, 1, left=0.17, right=0.98, top=0.88, bottom=0.2)[0], lv); save_panel(fig, f'Fig3H_cluster_forest{sfx}')
        fig = new_fig(W * 0.8, 52); draw_cluster_raincloud(fig, fig.add_gridspec(1, 1, left=0.1, right=0.99, top=0.78, bottom=0.12)[0], lv, RAINCLOUD_SCORE); save_panel(fig, f'Fig3C_cluster_raincloud_week12_3arms{sfx}')
        fig = new_fig(80, 14 * n_cl + 24); draw_cluster_forest(fig, fig.add_gridspec(1, 1, left=0.4, right=0.98, top=0.88, bottom=0.2)[0], lv, scores=['z_comp']); save_panel(fig, f'Fig3H_alt_cluster_forest_z_comp{sfx}')
    print('cluster panels written')
