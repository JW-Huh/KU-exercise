"""p18_lefse.py — LEfSe-style discriminant analysis on robust-CLR (rCLR) abundances: which taxa separate each exercise arm from control?

The recipe is LEfSe (Segata et al. 2011) run on rCLR values instead of per-million relative abundances:
  1. features  taxa of the rCLR set (prevalence >= PREV_CUT over the 86 samples) that are present in >= MIN_PREV of the samples compared;
               rCLR = log count minus the mean log of the non-zero counts of that sample; zeros are missing (left-censored)
  2. screening two-class Kruskal-Wallis (= Mann-Whitney U) on the rCLR values with the zeros ranked lowest; keep P < ALPHA
  3. effect    linear discriminant analysis on the retained features jointly (shrinkage LDA; N_BOOT bootstrap subsamples of
               FRACT of each class, as in LEfSe).  Per feature and bootstrap the LEfSe score is
               (|difference of class means| + |unit LDA coefficient x projected class separation|) / 2, averaged over bootstraps.
               For the LDA the missing (zero) entries are filled by low-rank matrix completion of the rCLR matrix (rank RANK,
               iterative SVD — the DEICODE idea), the rank test in step 2 uses the raw censored values.
               Because the input is already a log-ratio, the score is reported in rCLR units (not log10 of per-million counts)
               and no fixed LDA threshold is applied: every taxon that passes step 2 is shown, sorted by score.
  4. direction class with the higher mean rCLR (bar colour / side)
Designs: week-12 samples (main; cross-sectional, as LEfSe is normally used) and within-participant change (week 12 - baseline rCLR;
alt — removes baseline differences between arms).  Comparisons: Control vs MICT and Control vs HIIT (main), MICT vs HIIT (alt).
Outputs: 09_output/18_lefse_rclr.tsv (+ n_ASV / top_ASV_share / shown per feature);
         panels Fig3E_LEfSe_rCLR_week12_stacked_Species (species only), ..._stacked_Genus_Species (genus block over species block, one axis),
         Fig3E_alt_..._stacked_merged (species rows + the genera that have no species-level hit, labelled '(genus)'),
         the same three for the change design (Fig3E_alt_LEfSe_rCLR_delta_...), and Fig3E_alt_LEfSe_rCLR_week12_MICT_vs_HIIT_Genus_Species.

Figure: stacked bars — for every taxon with screening P < ALPHA and LEfSe score >= MIN_EFFECT in Control vs MICT and/or Control vs HIIT,
one segment per comparison: exercise-higher segments to the right in the arm colour, control-higher segments to the left in grey tinted
with the arm colour; a taxon significant in both comparisons has its two segments stacked, so a taxon that rises in controls relative to
both arms shows as one long left-pointing bar.  P inside each segment.  'Unclassified <taxon>' features are not drawn by default
(UNCLASSIFIED = 'drop'): at species level they pool every unnamed ASV of a genus (or family / order), so two comparisons that hit the
same label need not hit the same organism and stacking them would be misleading; 'single_asv' keeps those that are essentially one ASV
(top ASV >= SINGLE_ASV_SHARE of the reads, e.g. Unclassified Bariatricus 0.99, Intestinibacter 0.97; Christensenellales is 17 ASVs, top 0.32).

GUIDE TO PARAMETERS
  ALPHA     screening P (0.05 as in LEfSe)        MIN_PREV   prevalence among the compared samples (0.25)
  MIN_EFFECT  smallest LEfSe score drawn (0.5 rCLR units; the table keeps every taxon that passed the screen)
  N_BOOT, FRACT   LDA bootstraps and subsample fraction (30, 2/3 as in LEfSe)       RANK   rank of the matrix completion (3)
  COUNTS    'rare' (default): rCLR from the rarefied table, so that presence/absence does not follow sequencing depth (week-12 depth fell by
            ~11,000 reads in HIIT and ~5,000 in controls and rose in MICT); 'counts' = raw counts as in the rest of the pipeline
  LEVELS_RUN  taxonomic levels (Genus, Species)
  UNCLASSIFIED  'drop' (default) | 'keep' | 'single_asv' — handling of 'Unclassified ...' features in the figures (the table keeps them all)
  SINGLE_ASV_SHARE  share of reads of the dominant ASV above which an Unclassified feature counts as one organism (0.9; used by 'single_asv')
  BLOCK_GAP   empty rows between the genus and species blocks of the one-axis figure (1.3)
"""
import pickle, sys
from p00_setup import *
from scipy import stats
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); subj, sm = D['subj'], D['sm']; ids = list(subj.index); grp = subj.Group
ALPHA = 0.05; MIN_PREV = 0.25; MIN_EFFECT = 0.5; N_BOOT = 30; FRACT = 2 / 3; RANK = 3; COUNTS = 'rare'; LEVELS_RUN = ['Genus', 'Species']
UNCLASSIFIED = 'drop'; SINGLE_ASV_SHARE = 0.9; BLOCK_GAP = 1.3
from p01_import import PREV_CUT
COMPARISONS = [('Control', 'MICT'), ('Control', 'HIIT'), ('MICT', 'HIIT')]

# ---------------------------------------------------------------- rCLR with matrix completion (for the LDA step)
def complete(R, rank=RANK, n_iter=200, tol=1e-6):
    """Fill the NaN (zero-count) entries of an rCLR matrix (samples x features) by iterative rank-k SVD (soft matrix completion)."""
    X = R.values.astype(float); M = np.isnan(X); F = X.copy(); F[M] = np.nanmean(X, axis=0)[np.where(M)[1]]
    for _ in range(n_iter):
        U, s, Vt = np.linalg.svd(F, full_matrices=False); low = (U[:, :rank] * s[:rank]) @ Vt[:rank]
        new = F.copy(); new[M] = low[M]; d = np.abs(new - F)[M].max() if M.any() else 0; F = new
        if d < tol: break
    return pd.DataFrame(F, index=R.index, columns=R.columns)
def rclr_of(counts, prev=PREV_CUT):
    keep = (counts > 0).mean(axis=1) >= prev; X = counts[keep].T.astype(float); L = np.log(X.where(X > 0)); return L.sub(L.mean(axis=1, skipna=True), axis=0)
RC = {lv: (rclr_of(D['rare'][lv]) if COUNTS == 'rare' else D['rclr'][lv]) for lv in LEVELS_RUN}; RCF = {lv: complete(RC[lv]) for lv in LEVELS_RUN}

def mwu_censored(a, b):
    """Mann-Whitney U on rCLR values where NaN (zero count) is the lowest value."""
    lo = np.nanmin(np.concatenate([a, b])) - 1; return stats.mannwhitneyu(np.where(np.isnan(a), lo, a), np.where(np.isnan(b), lo, b), alternative='two-sided').pvalue

def lefse_scores(X, y, n_boot=N_BOOT, fract=FRACT, seed=1):
    """LEfSe effect sizes for the columns of X (samples x features, complete) between the two classes in y (0/1)."""
    rng = np.random.default_rng(seed); X = np.asarray(X, float); y = np.asarray(y); i0, i1 = np.where(y == 0)[0], np.where(y == 1)[0]; acc = np.zeros(X.shape[1]); nb = 0
    for _ in range(n_boot):
        s = np.concatenate([rng.choice(i0, max(2, int(round(len(i0) * fract))), replace=False), rng.choice(i1, max(2, int(round(len(i1) * fract))), replace=False)])
        Xs, ys = X[s], y[s]
        if X.shape[1] == 1: w = np.array([1.0])                                        # one feature: the discriminant is the feature itself
        else:
            try: w = LinearDiscriminantAnalysis(solver='lsqr', shrinkage='auto').fit(Xs, ys).coef_[0]
            except Exception: continue
        wu = w / (np.linalg.norm(w) + 1e-12); ld = Xs @ wu; eff = abs(ld[ys == 0].mean() - ld[ys == 1].mean())
        gm = np.abs(Xs[ys == 0].mean(axis=0) - Xs[ys == 1].mean(axis=0)); acc += (gm + np.abs(wu * eff)) / 2; nb += 1
    return acc / max(nb, 1)

def lefse(lv, g1, g2, design='week12'):
    """One LEfSe run: level lv, classes g1 vs g2, on week-12 rCLR (design 'week12') or on week-12 minus baseline rCLR ('delta')."""
    s1, s2 = [i for i in ids if grp[i] == g1], [i for i in ids if grp[i] == g2]
    if design == 'week12':
        raw = RC[lv].loc[['A' + i for i in s1 + s2]]; full = RCF[lv].loc[['A' + i for i in s1 + s2]]
    else:
        raw = RCF[lv].loc[['A' + i for i in s1 + s2]].values - RCF[lv].loc[['B' + i for i in s1 + s2]].values; raw = pd.DataFrame(raw, index=s1 + s2, columns=RC[lv].columns); full = raw
    y = np.array([0] * len(s1) + [1] * len(s2))
    if design == 'week12': prev = RC[lv].loc[['A' + i for i in s1 + s2]].notna().mean(axis=0)
    else: prev = RC[lv].loc[['A' + i for i in s1 + s2] + ['B' + i for i in s1 + s2]].notna().mean(axis=0)
    feats = [f for f in RC[lv].columns if prev[f] >= MIN_PREV]
    P = pd.Series({f: mwu_censored(raw[f].values[y == 0], raw[f].values[y == 1]) for f in feats}); q = pd.Series(bh(P.values), index=P.index)
    sig = list(P.index[P < ALPHA])
    if not sig: return pd.DataFrame()
    score = pd.Series(lefse_scores(full[sig].values, y), index=sig)
    m1, m2 = full[sig].values[y == 0].mean(axis=0), full[sig].values[y == 1].mean(axis=0)
    T = pd.DataFrame(dict(level=lv, design=design, comparison=f'{g1} vs {g2}', feature=sig, n_1=len(s1), n_2=len(s2), prevalence=prev[sig].values,
                          mean_rclr_1=m1, mean_rclr_2=m2, diff_2_minus_1=m2 - m1, P_MWU=P[sig].values, q_BH=q[sig].values, LDA_score_rclr=score.values,
                          enriched_in=[g2 if d > 0 else g1 for d in m2 - m1]))
    return T.sort_values('LDA_score_rclr', ascending=False).reset_index(drop=True)

LE = pd.concat([lefse(lv, g1, g2, ds) for lv in LEVELS_RUN for ds in ['week12', 'delta'] for g1, g2 in COMPARISONS], ignore_index=True)
# how many ASVs stand behind each feature, and whether an 'Unclassified' feature is drawn (see UNCLASSIFIED)
TAX = D['tax'].fillna('NA'); CNT_ASV = D['counts']['ASV']
def asv_share(lv, f):
    asvs = TAX.index[TAX[f'{lv}_label'] == f]; tot = CNT_ASV.loc[asvs].sum(axis=1); return len(asvs), (tot.max() / tot.sum() if tot.sum() > 0 else np.nan)
_share = {(lv, f): asv_share(lv, f) for lv, f in set(zip(LE.level, LE.feature))}
LE['n_ASV'] = [_share[(lv, f)][0] for lv, f in zip(LE.level, LE.feature)]; LE['top_ASV_share'] = [_share[(lv, f)][1] for lv, f in zip(LE.level, LE.feature)]
def shown(f, share): return (not f.startswith('Unclassified ')) or UNCLASSIFIED == 'keep' or (UNCLASSIFIED == 'single_asv' and share >= SINGLE_ASV_SHARE)
LE['shown'] = [shown(f, s) for f, s in zip(LE.feature, LE.top_ASV_share)]
write_table(LE, '18_lefse_rclr')
print(LE.groupby(['level', 'design', 'comparison']).size().to_string())
print('Unclassified features among the drawn candidates (score >= MIN_EFFECT):'); print(LE[(LE.LDA_score_rclr >= MIN_EFFECT) & LE.feature.str.startswith('Unclassified')][['level', 'design', 'comparison', 'feature', 'n_ASV', 'top_ASV_share', 'shown']].drop_duplicates(['level', 'feature']).to_string(index=False))

# ---------------------------------------------------------------- panels
def blend(c1, c2, f):
    a, b = np.array(matplotlib.colors.to_rgb(c1)), np.array(matplotlib.colors.to_rgb(c2)); return tuple((1 - f) * a + f * b)
CTRL_COL = {g: blend(COL['Control'], COL[g], 0.35) for g in ['MICT', 'HIIT']}        # 'higher in control' segments: grey tinted with the arm it was compared with
LEVEL_LABEL = {'Genus': 'Genus', 'Species': 'Species'}
GENUS_OF = {lv: D['tax'].fillna('NA').groupby(f'{lv}_label').Genus_label.agg(lambda x: x.value_counts().index[0]) for lv in LEVELS_RUN}   # feature -> genus label

def p_inside(ax, x0, x1, y, p, fs=4.2):
    """Write the P value inside a bar segment [x0, x1]; falls back to the short form, then to a label just outside the segment."""
    renderer = ax.figure.canvas.get_renderer(); px = abs(ax.transData.transform((x1, 0))[0] - ax.transData.transform((x0, 0))[0])
    for txt in (fmt_p(p), fmt_p(p).replace('P = ', '').replace('P < ', '<')):
        t = ax.text((x0 + x1) / 2, y, txt, fontsize=fs, ha='center', va='center', color='white'); w = t.get_window_extent(renderer).width
        if w <= px * 0.92: return t
        t.remove()
    sgn = 1 if x1 >= x0 else -1; return ax.text(x1 + sgn * 0.01 * abs(ax.get_xlim()[1] - ax.get_xlim()[0]), y, fmt_p(p).replace('P = ', '').replace('P < ', '<'), fontsize=fs, ha='left' if sgn > 0 else 'right', va='center', color='#555555')

def stacked_table(lv, design='week12', min_effect=MIN_EFFECT):
    """Rows = drawn taxa with P < ALPHA and score >= min_effect in Control vs MICT and/or Control vs HIIT; one signed value per comparison
    (positive = higher in the arm, negative = higher in control), sorted by the summed signed score."""
    T = LE[(LE.level == lv) & (LE.design == design) & (LE.LDA_score_rclr >= min_effect) & LE.shown & (LE.comparison.isin(['Control vs MICT', 'Control vs HIIT']))].copy()
    T['arm'] = T.comparison.str.replace('Control vs ', ''); T['signed'] = np.where(T.enriched_in == T.arm, T.LDA_score_rclr, -T.LDA_score_rclr)
    W = T.pivot(index='feature', columns='arm', values='signed').reindex(columns=['MICT', 'HIIT']); Pm = T.pivot(index='feature', columns='arm', values='P_MWU').reindex(columns=['MICT', 'HIIT'])
    order = W.fillna(0).sum(axis=1).sort_values(ascending=False).index; return W.loc[order], Pm.loc[order]

def pair_table(lv, g1, g2, design='week12', min_effect=MIN_EFFECT):
    """Single comparison g1 vs g2 in the same W / Pm layout: one column named 'g1 vs g2', positive = higher in g2."""
    T = LE[(LE.level == lv) & (LE.design == design) & (LE.comparison == f'{g1} vs {g2}') & (LE.LDA_score_rclr >= min_effect) & LE.shown].copy()
    T['signed'] = np.where(T.enriched_in == g2, T.LDA_score_rclr, -T.LDA_score_rclr); T = T.sort_values('signed', ascending=False)
    return pd.DataFrame({f'{g1} vs {g2}': T.signed.values}, index=T.feature), pd.DataFrame({f'{g1} vs {g2}': T.P_MWU.values}, index=T.feature)

def merged_table(design='week12', min_effect=MIN_EFFECT):
    """Species rows plus the genus rows whose genus has no species-level row (labelled '(genus)'): a compact non-redundant list."""
    Ws, Ps = stacked_table('Species', design, min_effect); Wg, Pg = stacked_table('Genus', design, min_effect)
    covered = {GENUS_OF['Species'].get(f, '') for f in Ws.index}; extra = [g for g in Wg.index if g not in covered]
    W = pd.concat([Ws, Wg.loc[extra].rename(index=lambda g: g + ' (genus)')]); Pm = pd.concat([Ps, Pg.loc[extra].rename(index=lambda g: g + ' (genus)')])
    order = W.fillna(0).sum(axis=1).sort_values(ascending=False).index; return W.loc[order], Pm.loc[order]

def seg_colour(arm, v):
    if ' vs ' in arm: g1, g2 = arm.split(' vs '); return COL[g2] if v > 0 else COL[g1]       # single comparison: arm colours on both sides
    return COL[arm] if v > 0 else CTRL_COL[arm]                                                 # vs control: arm colour right, tinted grey left

def label_runs(f):
    if f.endswith(' (genus)'): return taxon_runs(f[:-8]) + [(' (genus)', False)]
    return taxon_runs(f)

def draw_blocks(fig, spec, blocks, xlabel, label_fs=5.6, title=None, gap=BLOCK_GAP):
    """One axis with one or more blocks of stacked bars (e.g. genus block above species block). blocks = [(header or None, W, Pm), ...];
    W / Pm from stacked_table / pair_table / merged_table. Segments of the same sign stack; P inside each segment; row height identical."""
    ax = fig.add_subplot(spec); blocks = [(h, W, Pm) for h, W, Pm in blocks if len(W)]
    if not blocks: ax.text(0.5, 0.5, 'no taxon passed', ha='center', va='center', fontsize=6, transform=ax.transAxes); ax.axis('off'); return ax
    allW = pd.concat([W for _, W, _ in blocks]); tot_pos = allW.clip(lower=0).sum(axis=1).max(); tot_neg = -allW.clip(upper=0).sum(axis=1).min(); xm = max(tot_pos, tot_neg)
    xlo, xhi = -(tot_neg + 0.25 * xm), tot_pos + 0.25 * xm; ax.set_xlim(xlo, xhi)
    n_total = sum(len(W) + (1 if h else 0) for h, W, _ in blocks) + gap * (len(blocks) - 1); y_cur = n_total - 1; ticks, labels, segs = [], [], []
    for b, (h, W, Pm) in enumerate(blocks):
        if h: ax.text(xlo, y_cur, h, fontsize=6, fontweight='bold', ha='left', va='center', color='#333333', clip_on=False); y_cur -= 1
        if b > 0: ax.axhline(y_cur + (1 if h else 0) + 0.5 + gap / 2, color='#BBBBBB', lw=0.5, ls=(0, (3, 2)), xmin=-0.6, clip_on=False)
        for f, r in W.iterrows():
            pos = neg = 0.0
            for arm in W.columns:
                v = r[arm]
                if pd.isna(v): continue
                if v > 0: ax.barh(y_cur, v, left=pos, color=seg_colour(arm, v), height=0.72, lw=0); segs.append((pos, pos + v, y_cur, Pm.loc[f, arm])); pos += v
                else: ax.barh(y_cur, v, left=neg, color=seg_colour(arm, v), height=0.72, lw=0); segs.append((neg, neg + v, y_cur, Pm.loc[f, arm])); neg += v
            ticks.append(y_cur); labels.append(label_runs(f)); y_cur -= 1
        y_cur -= gap
    ax.set_ylim(-0.8, n_total - 0.2)
    for x0, x1, yy, p in segs: p_inside(ax, x0, x1, yy, p)
    ax.axvline(0, color='black', lw=0.6); taxon_ticklabels(ax, ticks, labels, fontsize=label_fs, pad=2); ax.tick_params(axis='y', length=0)
    ax.set_xlabel(xlabel, fontsize=6)
    if title: ax.set_title(title, fontsize=6.5)
    ax.spines[['top', 'right', 'left']].set_visible(False); return ax

def xlabel_of(design): return 'LDA effect size (rCLR units)' if design == 'week12' else 'LDA effect size (Δ rCLR units)'
def design_label(design): return 'week 12' if design == 'week12' else 'change (week 12 − baseline)'
def n_rows_of(blocks, gap=BLOCK_GAP): return sum(len(W) + (1 if h else 0) for h, W, _ in blocks if len(W)) + gap * (sum(1 for _, W, _ in blocks if len(W)) - 1)

def finish_figure(blocks, xlabel, title, legend_handles, ncol):
    n = max(3, n_rows_of(blocks)); H = 30 + 4.4 * n
    fig = new_fig(95, H); gs = GridSpec(1, 1, figure=fig, left=0.42, right=0.97, top=1 - 6 / H, bottom=max(0.08, 16 / H))
    draw_blocks(fig, gs[0], blocks, xlabel, title=title)
    fig.legend(handles=legend_handles, loc='lower center', ncol=ncol, fontsize=5.0, frameon=False, handlelength=1.3, bbox_to_anchor=(0.55, 0.0), columnspacing=1.2); return fig
VS_CONTROL_LEGEND = [matplotlib.patches.Patch(color=COL['MICT'], label='higher in MICT (vs control)'), matplotlib.patches.Patch(color=COL['HIIT'], label='higher in HIIT (vs control)'),
                     matplotlib.patches.Patch(color=CTRL_COL['MICT'], label='higher in control (vs MICT)'), matplotlib.patches.Patch(color=CTRL_COL['HIIT'], label='higher in control (vs HIIT)')]

def figure_lefse_stacked(design='week12', min_effect=MIN_EFFECT, levels=('Genus', 'Species')):
    """One axis: a block per level (genus above species), each with its own bold header; species-only when levels = ('Species',)."""
    blocks = [(f'{LEVEL_LABEL[lv]} level' if len(levels) > 1 else None, *stacked_table(lv, design, min_effect)) for lv in levels]
    title = ('Exercise vs control, ' if len(levels) > 1 else f'{LEVEL_LABEL[levels[0]]} level, exercise vs control, ') + design_label(design)
    return finish_figure(blocks, xlabel_of(design), title, VS_CONTROL_LEGEND, 2)

def figure_lefse_merged(design='week12', min_effect=MIN_EFFECT):
    """Species rows + genera without a species-level hit, in one list."""
    return finish_figure([(None, *merged_table(design, min_effect))], xlabel_of(design), 'Exercise vs control, ' + design_label(design) + '\nspecies, plus genera without a species-level hit', VS_CONTROL_LEGEND, 2)

def figure_lefse_pair(g1, g2, design='week12', min_effect=MIN_EFFECT, levels=('Genus', 'Species')):
    blocks = [(f'{LEVEL_LABEL[lv]} level' if len(levels) > 1 else None, *pair_table(lv, g1, g2, design, min_effect)) for lv in levels]
    h = [matplotlib.patches.Patch(color=COL[g], label=f'higher in {g}') for g in [g2, g1]]
    return finish_figure(blocks, xlabel_of(design), f'{g1} vs {g2}, ' + design_label(design), h, 2)

if __name__ == '__main__':
    for design, pre in [('week12', 'Fig3E_LEfSe_rCLR_week12'), ('delta', 'Fig3E_alt_LEfSe_rCLR_delta')]:
        save_panel(figure_lefse_stacked(design, levels=('Species',)), f'{pre}_stacked_Species')
        save_panel(figure_lefse_stacked(design), f'{pre}_stacked_Genus_Species')
        save_panel(figure_lefse_merged(design), f'{pre.replace("Fig3E_LEfSe", "Fig3E_alt_LEfSe")}_stacked_merged_species_plus_genus_only')
    save_panel(figure_lefse_pair('MICT', 'HIIT', 'week12'), 'Fig3E_alt_LEfSe_rCLR_week12_MICT_vs_HIIT_Genus_Species')
    print('LEfSe panels written')
