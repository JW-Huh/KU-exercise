"""p06_associations.py — microbe–clinical covariation among exercisers (Fig. 4).
(1) Association screen, two complementary partial Spearman correlations per taxon × clinical pair, adjusted for ASSOC_COVARS (age, baseline BMI;
    all participants are women, so sex is constant):
      cross-sectional — CLR abundance vs clinical value across the assessments of CROSS_SET (default: the 56 assessments of the 28
                        exercisers, with time point as an additional covariate), P_cor;
      longitudinal     — within-participant change (week 12 − baseline) of the taxon vs change of the variable, exercisers, P_delta (n = 28).
    Selection rule (SELECT_RULE):
      'diagonal' (default) — a pair is selected when the two correlations have the same sign and their combined P, the geometric mean
                             sqrt(P_cor × P_delta), is < SEL_P; on the −log10 P plane this is the half-plane above the diagonal
                             x + y = 2·(−log10 SEL_P). Selected pairs are classed by which single correlations reach P < P_CUT:
                             'both', 'cross-only', 'Δ-only'. Pairs with opposite signs are never selected.
      'both'               — the earlier rule: both P < P_CUT and the same sign (plus a Δ-only tier with P_delta < DELTA_ONLY_P, |ρ| ≥ DELTA_ONLY_RHO).
    The screen runs on every prevalent taxon (genus and species) and every clinical variable; the figures use the named taxa (no
    'Unclassified', no GTDB placeholder names) and the curated clinical panel CLIN_PANEL (29 variables, p00_setup).
    The direction of the paired changes (same / opposite / no change) is counted exactly as drawn in the consistency plots.
    p21_association_sensitivity.py repeats the screen with other estimators (Pearson, Spearman) and abundance scales (robust CLR, rarefied).
(2) Co-inertia analysis of the clinical-change and species-change matrices (RV coefficient, permutation P), with PERMANOVA of the joint
    co-inertia scores for the four group contrasts.
(3) High improvers: for each a-priori composite index, baseline-adjusted standardized improvement within exercisers,
    split by a data-driven (largest natural break / Otsu) threshold; taxa related to the improvement score."""
import pickle
from p00_setup import *
from p00_setup import _PLACEHOLDER
from matplotlib.gridspec import GridSpecFromSubplotSpec

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb')); TX = pickle.load(open(f'{OUT}/_taxa.pkl', 'rb'))
subj, sm, dic = D['subj'], D['sm'], D['dic']; ids = subj.index; grp = subj.Group
EX = ids[grp != 'Control']; CT = ids[grp == 'Control']
LEVEL = 'Species'                      # level of the co-inertia / improvement-score analyses
before, after, delta, dic_all = CLN['before'], CLN['after'], CLN['delta'], CLN['dic_all']
LAB = dict(zip(dic_all.Variable, dic_all.Label))
CLIN = [v for v in dic_all.Variable if v not in ('Glucose_2nd_assay',)]        # 80 clinical variables
IDX = CLN['idx_delta']; IDXB = CLN['idx_before']; IDXA = CLN['idx_after']
# ---- association-screen parameters (edit here) ---------------------------------------------------------------------
ASSOC_LEVELS = ['Genus', 'Species']
CROSS_SET = 'exercisers'               # 'exercisers' (56 assessments) | 'all' (86 assessments) for the cross-sectional correlation
COVARS = ASSOC_COVARS                  # ['Age', 'BMI'] — shared with p20 / p21 (p00_setup)
MIN_PREV, MIN_REL = 0.50, 0.0002       # taxa: present in >= 50 % of exercise samples and mean relative abundance >= 0.02 %
SELECT_RULE = 'diagonal'               # 'diagonal' (combined P) | 'both' (both P < P_CUT)
SEL_P = 0.02                           # diagonal rule: sqrt(P_cor * P_delta) < SEL_P  <=>  −log10 P_cor − log10 P_delta > 3.4  (0.05 gives 74 named-panel pairs, 0.03 44, 0.02 27, 0.01 6)
P_CUT = 0.05                           # single-correlation threshold used to class selected pairs (and for the 'both' rule)
DELTA_ONLY_P, DELTA_ONLY_RHO = 0.01, 0.5   # 'both' rule only: longitudinal-only tier
PANEL = CLIN_PANEL
MAIN_PAIRS = [('Faecalibacterium', 'LDL'), ('Intestinibacter', 'Grip_strength_R'), ('Vescimonas', 'Muscle_mass'),          # Fig. 4D: None = the selected pairs with the smallest
              ('Ruthenibacterium lactatiformans', 'Insulin'), ('Phocaeicola_A_858004 vulgatus', 'LDL'), ('Lawsonibacter asaccharolyticus', 'Waist_circumference')]   # combined P (one per taxon and variable); here: the selected pairs that are also selected in >= 4 of the 9 sensitivity screens (p21), covering lipids, glycaemia, body composition and fitness
EXTRA_PAIRS = [('Lachnospira eligens', 'FT'), ('Lachnospira eligens', 'Waist_circumference'), ('Lachnospira eligens', 'Monocyte')]   # candidate panels drawn as Fig4D_alt_ (not selected by the rule; L. eligens is the taxon with the clearest exercise response)
FORCE_LABEL = ['Lachnospira eligens', 'Ruthenibacterium lactatiformans', 'Faecalibacterium']   # taxa whose selected pairs are always labelled in Fig. 4C
CLASS_COL = {'both': '#B2182B', 'cross-only': '#E08214', 'Δ-only': '#2166AC'}   # colours of the selected pairs by supporting correlation(s)

def is_named(t):
    toks = str(t).split(' ')
    return toks[0] not in ('Unclassified', 'Uncl.') and not any(_PLACEHOLDER.match(x) for x in toks)

def screen_inputs(cross_set=CROSS_SET, covars=COVARS):
    CS = EX if cross_set == 'exercisers' else ids
    covs = {'Age': subj.Age, 'Height': subj.Height, 'BMI': before.BMI}
    if covars is None:                                                                 # plain Spearman: no covariates, not even the time point
        Zc = np.zeros((2 * len(CS), 0)); Zd = np.zeros((len(EX), 0))
    else:
        Zc = np.column_stack([np.r_[covs[c][CS].values, covs[c][CS].values] for c in covars] + [np.r_[np.zeros(len(CS)), np.ones(len(CS))]])   # + time point
        Zd = np.column_stack([covs[c][EX].values for c in covars]) if covars else np.zeros((len(EX), 0))
    Yc = pd.concat([before.loc[CS, CLIN], after.loc[CS, CLIN]]).values; Yd = delta.loc[EX, CLIN].values
    return CS, Zc, Zd, Yc, Yd

def screen_features(lv, min_prev=MIN_PREV, min_rel=MIN_REL):
    C = D['clr'][lv]; cnt = D['counts'][lv]; rel = D['rel'][lv]; smpE = list('B' + EX) + list('A' + EX)
    return [f for f in C.columns if (cnt.loc[f, smpE] > 0).mean() >= min_prev and rel.loc[smpE, f].mean() >= min_rel]

def classify(A, rule=SELECT_RULE, sel_p=SEL_P, p_cut=P_CUT):
    """Adds same_sign, P_combined, selected, support ('both' | 'cross-only' | 'Δ-only' | ''), and the legacy columns consistent_association / delta_only."""
    A = A.copy(); A['same_sign'] = np.sign(A.rho_cor) == np.sign(A.rho_delta); A['P_combined'] = np.sqrt(A.P_cor * A.P_delta)
    c, d = A.P_cor < p_cut, A.P_delta < p_cut
    A['support'] = np.select([c & d, c & ~d, ~c & d], ['both', 'cross-only', 'Δ-only'], '')
    if rule == 'diagonal': A['selected'] = A.same_sign & (A.P_combined < sel_p)
    else: A['selected'] = A.same_sign & c & d
    A['consistent_association'] = A.same_sign & c & d
    A['delta_only'] = A.same_sign & ~A.consistent_association & (A.P_delta < DELTA_ONLY_P) & (A.rho_delta.abs() >= DELTA_ONLY_RHO)
    A.loc[~A.selected, 'support'] = ''
    return A

def association_screen(levels=ASSOC_LEVELS, cross_set=CROSS_SET, covars=COVARS, min_prev=MIN_PREV, min_rel=MIN_REL):
    CS, Zc, Zd, Yc, Yd = screen_inputs(cross_set, covars); rows = []
    for lv in levels:
        C = D['clr'][lv]; feats = screen_features(lv, min_prev, min_rel); smp = list('B' + CS) + list('A' + CS)
        Xc = C.loc[smp, feats].values; Xd = C.loc['A' + EX, feats].values - C.loc['B' + EX, feats].values
        rho_c, p_c, n_c = partial_spearman_block(Xc, Yc, Zc); rho_d, p_d, n_d = partial_spearman_block(Xd, Yd, Zd)
        sx = np.sign(Xd)
        for i, f in enumerate(feats):
            for j, v in enumerate(CLIN):
                dy = Yd[:, j]; sy = np.sign(dy); m = (sx[:, i] != 0) & (sy != 0) & ~np.isnan(dy)
                same = int((sx[m, i] == sy[m]).sum()); n_nz = int(m.sum())
                rows.append(dict(level=lv, taxon=f, variable=v, rho_cor=rho_c[i, j], P_cor=p_c[i, j], n_cor=n_c[i, j], rho_delta=rho_d[i, j], P_delta=p_d[i, j], n_delta=n_d[i, j],
                                 n_same=same, n_opposite=n_nz - same, n_nochange=int((~np.isnan(dy)).sum()) - n_nz))
    A = classify(pd.DataFrame(rows))
    A['named'] = A.taxon.map(is_named); A['in_panel'] = A.variable.isin(PANEL)
    A['q_cor'] = bh(A.P_cor); A['q_delta'] = bh(A.P_delta); A['domain'] = A.variable.map(dict(zip(dic_all.Variable, dic_all.Domain)))
    A['cross_set'] = cross_set; A['covariates'] = ('+'.join(covars) + '+time' if covars else 'time') if covars is not None else 'none'; A['rule'] = SELECT_RULE
    return A.sort_values('P_combined')
A = association_screen()
write_table(A[(A.P_cor < 0.3) & (A.P_delta < 0.3) | A.selected | A.consistent_association | A.delta_only], '06_microbe_clinical_associations_exercisers')
SEL = A[A.selected & A.named & A.in_panel].sort_values('P_combined').copy()      # the pairs shown in Fig. 4C / D and S10
write_table(SEL, '06_selected_pairs_figure')
CONS = SEL[SEL.support == 'both'].copy(); DONLY = SEL[SEL.support == 'Δ-only'].copy(); CROSS = SEL[SEL.support == 'cross-only'].copy()
print(f'pairs tested {len(A)} ({A.taxon.nunique()} taxa x {A.variable.nunique()} variables) | selected ({SELECT_RULE}, named & panel) {len(SEL)}: both {len(CONS)}, cross-only {len(CROSS)}, Δ-only {len(DONLY)}')
print(SEL[['level', 'taxon', 'variable', 'rho_cor', 'P_cor', 'rho_delta', 'P_delta', 'P_combined', 'support', 'n_same', 'n_opposite']].round(3).to_string())

# ---------------------------------------------------------------- (2) co-inertia analysis
def coinertia(X, Y, nperm=999, seed=1):
    """X (n x p), Y (n x q) column-centred; CIA axes from SVD of X'Y; RV coefficient and permutation P (rows of Y permuted)."""
    X = X - X.mean(axis=0); Y = Y - Y.mean(axis=0)
    def rv(X, Y):
        return np.trace(X.T @ Y @ Y.T @ X) / np.sqrt(np.trace((X.T @ X) @ (X.T @ X)) * np.trace((Y.T @ Y) @ (Y.T @ Y)))
    U, s, Vt = np.linalg.svd(X.T @ Y / X.shape[0], full_matrices=False)
    rv0 = rv(X, Y); rng = np.random.default_rng(seed); cnt = 0
    for _ in range(nperm):
        if rv(X, Y[rng.permutation(len(Y))]) >= rv0: cnt += 1
    return dict(RV=rv0, P=(cnt + 1) / (nperm + 1), U=U, V=Vt.T, s=s, Xs=X @ U, Ys=Y @ Vt.T, expl=s ** 2 / (s ** 2).sum())

def cia_inputs(subjects):
    Xc = delta.loc[subjects, CLIN]; Xc = ((Xc - Xc.mean()) / Xc.std(ddof=1)).fillna(0)
    C = D['clr'][LEVEL]; feats = list(C.columns); Yc = pd.DataFrame(C.loc['A' + subjects, feats].values - C.loc['B' + subjects, feats].values, index=subjects, columns=feats)
    return Xc, Yc

def cia_joint_scores(cia):
    """Joint co-inertia position of each participant: the clinical and microbial row scores, each block scaled to unit total variance,
    concatenated (all axes) — the matrix on which the PERMANOVA contrasts are run; and their mean on the first two axes for display."""
    Xs, Ys = cia['Xs'], cia['Ys']; J = np.hstack([Xs / np.sqrt((Xs ** 2).sum()), Ys / np.sqrt((Ys ** 2).sum())]); return J

CIA_CONTRASTS = [('Control', 'MICT'), ('Control', 'HIIT'), ('Control', 'Exercise'), ('MICT', 'HIIT')]
def cia_permanova(cia, subjects, nperm=999):
    J = cia_joint_scores(cia); Dm = squareform(pdist(J)); g = grp[subjects].astype(str).values; rows = []
    r = permanova(Dm, g, nperm=nperm); rows.append(dict(contrast='three arms', n=r['n'], R2=r['R2'], F=r['F'], P=r['P']))
    for a, b in CIA_CONTRASTS:
        lab = np.where(g == 'Control', 'Control', 'Exercise') if b == 'Exercise' else g
        m = np.isin(lab, [a, b])
        if m.sum() < 4 or len(np.unique(lab[m])) < 2: continue
        r = permanova(Dm[np.ix_(m, m)], lab[m], nperm=nperm); rows.append(dict(contrast=f'{a} vs {b}', n=r['n'], R2=r['R2'], F=r['F'], P=r['P']))
    return pd.DataFrame(rows)
Xall, Yall = cia_inputs(ids); CIA_all = coinertia(Xall.values, Yall.values)
Xex, Yex = cia_inputs(EX); CIA_ex = coinertia(Xex.values, Yex.values)
PERM_all = cia_permanova(CIA_all, ids); PERM_ex = cia_permanova(CIA_ex, EX)
print(f"CIA all: RV={CIA_all['RV']:.3f} P={CIA_all['P']:.3f} | exercisers: RV={CIA_ex['RV']:.3f} P={CIA_ex['P']:.3f}"); print(PERM_all.round(3).to_string())
CIA_tab = pd.DataFrame([dict(set='All participants (n = 43)', RV=CIA_all['RV'], P=CIA_all['P'], axis1_pct=CIA_all['expl'][0] * 100, axis2_pct=CIA_all['expl'][1] * 100),
                        dict(set='Exercisers (n = 28)', RV=CIA_ex['RV'], P=CIA_ex['P'], axis1_pct=CIA_ex['expl'][0] * 100, axis2_pct=CIA_ex['expl'][1] * 100)])
write_table(CIA_tab, '06_coinertia_tests'); write_table(pd.concat([PERM_all.assign(set='All participants'), PERM_ex.assign(set='Exercisers')]), '06_coinertia_permanova')

# ---------------------------------------------------------------- (3) high improvers per composite index
def improvement_scores(index):
    """Baseline-adjusted, standardized improvement among exercisers: residual of Δindex regressed on baseline index, / SD."""
    b = IDXB.loc[EX, index].values; d = IDX.loc[EX, index].values
    beta = np.polyfit(b, d, 1); resid = d - np.polyval(beta, b)
    return pd.Series(resid / resid.std(ddof=1), index=EX)

def natural_break(z, min_n=4):
    """Data-driven high-improver threshold. A two-component Gaussian mixture is compared with a single Gaussian (BIC);
    if two components are supported and the upper component holds >= min_n exercisers, the threshold is the score at which
    the posterior probability of the upper component reaches 0.5. Otherwise (continuous distribution) the threshold falls
    back to +1 SD of the baseline-adjusted improvement score (≈ the top 16 %). Returns (threshold, n_high, rule)."""
    from sklearn.mixture import GaussianMixture
    x = z.values.reshape(-1, 1); g1 = GaussianMixture(1, random_state=0).fit(x); g2 = GaussianMixture(2, random_state=0, n_init=5).fit(x)
    if g2.bic(x) < g1.bic(x) - 2:
        hi = int(np.argmax(g2.means_.ravel())); grid = np.linspace(x.min(), x.max(), 2000)
        post = g2.predict_proba(grid.reshape(-1, 1))[:, hi]; cross = grid[np.argmax(post >= 0.5)] if (post >= 0.5).any() else np.inf
        n_hi = int((z >= cross).sum())
        if min_n <= n_hi <= len(z) // 2: return float(cross), n_hi, 'two-component mixture'
    thr = 1.0; return thr, int((z >= thr).sum()), 'no natural break: z >= 1 SD'

HI = {}; HI_rows = []
for k in IDX.columns:
    z = improvement_scores(k); thr, n_hi, rule = natural_break(z)
    HI[k] = dict(score=z, threshold=thr, high=z.index[z >= thr], rule=rule)
    HI_rows.append(dict(index=k, threshold_z=thr, n_high=n_hi, n_exercisers=len(z), rule=rule, n_high_MICT=int((grp[z.index[z >= thr]] == 'MICT').sum()), n_high_HIIT=int((grp[z.index[z >= thr]] == 'HIIT').sum()),
                        P_group_MICT_vs_HIIT=stats.mannwhitneyu(z[grp[z.index] == 'MICT'], z[grp[z.index] == 'HIIT']).pvalue))
HIT = pd.DataFrame(HI_rows); write_table(HIT, '06_high_improver_thresholds'); print(HIT.round(3))
SCORES = pd.DataFrame({k: HI[k]['score'] for k in IDX.columns}); SCORES.to_csv(f'{OUT}/06_improvement_scores_exercisers.tsv', sep='\t')

# taxa related to each improvement score: Spearman (Δ CLR vs score) and Mann–Whitney (high vs other)
C = D['clr'][LEVEL]; cnt = D['counts'][LEVEL]; smp = list('B' + EX) + list('A' + EX)
feats = [f for f in C.columns if (cnt.loc[f, smp] > 0).mean() >= 0.5]
dX = pd.DataFrame(C.loc['A' + EX, feats].values - C.loc['B' + EX, feats].values, index=EX, columns=feats)
rows = []
for k in IDX.columns:
    z = HI[k]['score']; hi = HI[k]['high']
    for f in feats:
        r, p = stats.spearmanr(dX[f], z); pm = stats.mannwhitneyu(dX.loc[hi, f], dX.drop(hi)[f]).pvalue
        rows.append(dict(index=k, taxon=f, rho=r, P_rho=p, P_high_vs_other=pm, dCLR_high=dX.loc[hi, f].mean(), dCLR_other=dX.drop(hi)[f].mean()))
HT = pd.DataFrame(rows); HT['q_rho'] = bh(HT.P_rho); HT['q_high'] = bh(HT.P_high_vs_other)
write_table(HT.sort_values('P_rho'), '06_improvement_score_taxa')
print(HT.sort_values('P_rho').head(15)[['index', 'taxon', 'rho', 'P_rho', 'P_high_vs_other']].round(3).to_string())
pickle.dump(dict(A=A, SEL=SEL, CONS=CONS, DONLY=DONLY, CROSS=CROSS, CIA_all=CIA_all, CIA_ex=CIA_ex, PERM_all=PERM_all, PERM_ex=PERM_ex, Xall=Xall, Yall=Yall, Xex=Xex, Yex=Yex, HI=HI, HIT=HIT, HT=HT, dX=dX, feats=feats), open(f'{OUT}/_assoc.pkl', 'wb'))

# ================================================================ figures
ARROW_COL = {'same': '#D6604D', 'opposite': '#4393C3', 'none': '#BDBDBD'}   # direction of the paired changes (same / opposite / no change)

def _pair_label(taxon, variable, short=True):
    runs = taxon_runs(taxon); return runs + [(f' – {LAB[variable]}', False)]

def draw_selection_scatter(fig, spec, label_n=10, label_fs=4.5, show_classes=True, data=None, title=None, sel_p=SEL_P, p_cut=P_CUT, xlab=None, ylab=None, legend=True, force=FORCE_LABEL, rule_label=True, filled=True, ms=16):
    """C: every named taxon × panel variable pair on the (−log10 P cross-sectional, −log10 P change–change) plane.
    Pairs whose two correlations disagree in sign are drawn as faint crosses (never selected); same-sign pairs as grey dots.
    Selected pairs (same sign, combined P = sqrt(P_cor·P_delta) < sel_p, i.e. above the diagonal x + y = 2·(−log10 sel_p)) are ringed and
    coloured by the single correlations that reach P < p_cut: both (red), cross-sectional only (orange), change–change only (blue).
    The `label_n` pairs with the smallest combined P plus every selected pair of the `force` taxa are labelled."""
    ax = fig.add_subplot(spec); S = (A if data is None else data); S = S[S.named & S.in_panel]
    x = -np.log10(S.P_cor); y = -np.log10(S.P_delta); same = S.same_sign; sel = S.selected
    ax.scatter(x[~same], y[~same], s=5, marker='x', color='#DDDDDD', lw=0.4, alpha=0.9, label='opposite signs (excluded)', zorder=1)
    ax.scatter(x[same & ~sel], y[same & ~sel], s=4, color='#9E9E9E', lw=0, alpha=0.8, label='same sign', zorder=2)
    lim = -np.log10(sel_p) * 2; xmax = max(x.max() * 1.05, lim * 0.6); ymax = max(y.max() * 1.08, lim * 0.6)
    ax.plot([0, lim], [lim, 0], color='#444444', lw=0.6, ls='-', zorder=0); ax.set_xlim(-0.05, xmax); ax.set_ylim(-0.05, ymax)
    (x0d, y0d), (x1d, y1d) = ax.transData.transform([(0, lim), (lim, 0)]); ang = np.degrees(np.arctan2(y1d - y0d, x1d - x0d))     # slope of the diagonal on paper
    if rule_label: ax.text(lim * 0.14, lim * 0.86 + 0.06, f'selection: √(P₁·P₂) < {sel_p:g}', fontsize=4.3, ha='left', va='bottom', color='#444444', rotation=ang, rotation_mode='anchor')
    ax.axvline(-np.log10(p_cut), ls=':', lw=0.4, color='#BBBBBB', zorder=0); ax.axhline(-np.log10(p_cut), ls=':', lw=0.4, color='#BBBBBB', zorder=0)
    labels = []
    if show_classes:
        for cls, colr in CLASS_COL.items():
            m = sel & (S.support == cls)
            if not m.any(): continue
            ax.scatter(x[m], y[m], s=ms, facecolor=colr if filled else 'none', edgecolor='white' if filled else colr, lw=0.5 if filled else 0.8, label=f'{cls} P < {p_cut:g} (n = {int(m.sum())})', zorder=3)
    else: ax.scatter(x[sel], y[sel], s=ms, facecolor=CLASS_COL['both'] if filled else 'none', edgecolor='white' if filled else CLASS_COL['both'], lw=0.5 if filled else 0.8, label=f'selected (n = {int(sel.sum())})', zorder=3)
    top = S[sel].sort_values('P_combined').head(label_n); forced = S[sel & S.taxon.isin(force or [])]
    lab_df = pd.concat([top, forced]).drop_duplicates(['taxon', 'variable'])
    labels = [(r, CLASS_COL.get(r.support, '#333333') if show_classes else CLASS_COL['both']) for _, r in lab_df.iterrows()]
    ax.set_xlim(-0.05, xmax); ax.set_ylim(-0.05, ymax)
    # label placement: pairs in the dense lower-right region (strong cross-sectional, weak change–change) are listed in a right-aligned column
    # in the empty upper-right part of the plane and connected by leaders; the remaining labels are repelled from each other and from the markers
    fig.canvas.draw(); pt = lambda n: (ax.transData.inverted().transform((0, n * fig.dpi / 72)) - ax.transData.inverted().transform((0, 0)))[1]   # n points -> data units (y)
    col_idx = [k for k, (r, _) in enumerate(labels) if -np.log10(r.P_cor) > 0.2 * xmax]      # everything except the upper-left (change-only) cluster goes into the column
    dy_col = pt(label_fs * 1.45); r_pt = np.sqrt(ms) / 2
    y_top = (0.71 if legend else 0.95) * ymax; y_mid = y_top - dy_col * (len(col_idx) - 1) / 2; x_col = xmax * 0.985
    ang = lambda k: np.arctan2((-np.log10(labels[k][0].P_delta) - y_mid) / max(ymax, 1e-9), (x_col - (-np.log10(labels[k][0].P_cor))) / max(xmax, 1e-9))
    col_idx = sorted(col_idx, key=lambda k: -ang(k))                                 # slots ordered by the leader angle seen from the column -> leaders do not cross
    y_col = y_top; placed = {}
    for k in col_idx:
        placed[k] = (xmax * 0.985, y_col, 'right', 'center'); y_col -= dy_col
    proxies, anchors, rest = [], [], []
    for k, (r, colr) in enumerate(labels):
        px, py = -np.log10(r.P_cor), -np.log10(r.P_delta); anchors.append((px, py))
        if k in placed: continue
        plain = ''.join(t for t, _ in _pair_label(r.taxon, r.variable)); dx = r_pt + 2.5; dyp = 2.5 if (k % 2 == 0) else -2.5
        t = ax.text(px, py, plain, fontsize=label_fs, ha='left', va='bottom' if dyp > 0 else 'top', alpha=0, transform=matplotlib.transforms.offset_copy(ax.transData, fig=fig, x=dx, y=dyp, units='points'))
        t.set_position(ax.transData.inverted().transform(t.get_transform().transform((px, py)))); t.set_transform(ax.transData); proxies.append(t); rest.append(k)
    lcol = lambda c: matplotlib.colors.to_hex(0.7 * np.array(matplotlib.colors.to_rgb(c)) + 0.3)
    obstacles = [(px, py, r_pt + 0.8) for px, py in zip(x[sel], y[sel])]
    for k, (xx, yy, ha, va) in placed.items():                                       # column labels: draw, then register their boxes as obstacles
        r, colr = labels[k]; objs = rich_text(ax, xx, yy, _pair_label(r.taxon, r.variable), fontsize=label_fs, ha=ha, va=va, color=colr, zorder=5, weight='bold' if r.taxon in (force or []) else 'normal')
        fig.canvas.draw(); bb = matplotlib.transforms.Bbox.union([o.get_window_extent() for o in objs]); obstacles.append([bb.x0 - 2, bb.y0 - 1, bb.x1 + 2, bb.y1 + 1])
        ax_, ay_ = anchors[k]; ex_ = ax.transData.inverted().transform((bb.x0 - 2, (bb.y0 + bb.y1) / 2)); d = np.array(ex_) - np.array([ax_, ay_])
        start = np.array(ax.transData.inverted().transform(ax.transData.transform((ax_, ay_)) + (ax.transData.transform(ex_) - ax.transData.transform((ax_, ay_))) / np.linalg.norm(ax.transData.transform(ex_) - ax.transData.transform((ax_, ay_))) * (r_pt + 0.3) * fig.dpi / 72))
        ax.plot([start[0], ex_[0]], [start[1], ex_[1]], color=lcol(colr), lw=0.5, zorder=4.5)
    if proxies:
        col_left = min([ax.transData.inverted().transform((o[0], o[1]))[0] for o in obstacles if len(o) == 4], default=ax.get_xlim()[1])   # repelled labels stay left of the column
        repel_labels(ax, proxies, [anchors[k] for k in rest], obstacles=obstacles, bounds=(ax.get_xlim()[0], ax.get_xlim()[1], ax.get_ylim()[0], ax.get_ylim()[1]), min_line=3, step=1.6, n_iter=700, pad=1.6, anchor_r=r_pt + 0.3, to_box_edge=True, line_lw=0.5, line_colors=[lcol(labels[k][1]) for k in rest])
        for k, pr in zip(rest, proxies):
            r, colr = labels[k]; px, py = pr.get_position(); rich_text(ax, px, py, _pair_label(r.taxon, r.variable), fontsize=label_fs, ha=pr.get_ha(), va=pr.get_va(), color=colr, zorder=5, weight='bold' if r.taxon in (force or []) else 'normal'); pr.remove()
    cov = ', '.join(COVARS) if COVARS else 'none'; n_cs = 56 if CROSS_SET == 'exercisers' else 86
    ax.set_xlabel(xlab or f'Cross-sectional partial ρ, −log$_{{10}}$ P ({n_cs} assessments; {cov}, time point)', fontsize=5.8); ax.set_ylabel(ylab or f'Change–change partial ρ, −log$_{{10}}$ P (n = 28; {cov})', fontsize=5.8)
    ax.set_title(title or f'{S.taxon.nunique()} named taxa × {len(PANEL)} clinical variables, exercisers', fontsize=6.2)
    if legend: ax.legend(fontsize=4.6, loc='upper right', handlelength=1, markerscale=1.2, labelspacing=0.3, handletextpad=0.4)
    return ax

def draw_arrow_scatter(fig, spec, taxon, variable, subjects=EX, level=None, show_r=True, title=None, legend=False, tier=None, label_fs=5.6):
    """D: consistency plot — one arrow per participant from baseline (open) to week 12 (filled) in the (CLR abundance, clinical) plane.
    Arrow colour = direction of the two changes: same direction (red), opposite (blue), no change in either (grey, no arrow).
    The counts in the title are taken from the drawn arrows; the title also gives the two partial correlations."""
    ax = fig.add_subplot(spec); level = level or A[A.taxon == taxon].level.iloc[0]; C = D['clr'][level]
    xb = C.loc['B' + subjects, taxon].values; xa = C.loc['A' + subjects, taxon].values; yb = before.loc[subjects, variable].values; ya = after.loc[subjects, variable].values
    dx, dy = xa - xb, ya - yb; cat = np.where((np.sign(dx) == 0) | (np.sign(dy) == 0) | np.isnan(dy), 'none', np.where(np.sign(dx) == np.sign(dy), 'same', 'opposite'))
    for i in range(len(subjects)):
        if np.isnan(yb[i]) or np.isnan(ya[i]): continue
        if cat[i] == 'none': ax.plot([xb[i], xa[i]], [yb[i], ya[i]], color=ARROW_COL['none'], lw=0.7, alpha=0.9, zorder=1); continue
        ax.annotate('', xy=(xa[i], ya[i]), xytext=(xb[i], yb[i]), arrowprops=dict(arrowstyle='-|>,head_width=0.15,head_length=0.3', lw=0.7, color=ARROW_COL[cat[i]], alpha=0.9, shrinkA=2, shrinkB=2), zorder=2)
    ax.scatter(xb, yb, s=11, facecolor='white', edgecolor='#555555', lw=0.6, zorder=3); ax.scatter(xa, ya, s=11, facecolor='#555555', edgecolor='#555555', lw=0.6, zorder=3)
    r = A[(A.taxon == taxon) & (A.variable == variable)]
    n_same, n_opp = int((cat == 'same').sum()), int((cat == 'opposite').sum()); n_nz = n_same + n_opp
    if show_r and len(r):
        rr = r.iloc[0]; word, k = ('same', n_same) if rr.rho_delta > 0 else ('opposite', n_opp)
        ax.set_title(f"ρ = {rr.rho_cor:.2f} ({fmt_p(rr.P_cor)}); Δρ = {rr.rho_delta:.2f} ({fmt_p(rr.P_delta)})\n{word} direction in {k}/{n_nz}" + (f" ({n_same} same, {n_opp} opposite)" if False else ''), fontsize=5.2, pad=3)
    ax.set_xlabel(' ', fontsize=6); rich_text(ax, 0.5, 0, taxon, suffix=' (CLR)', ha='center', va='top', fontsize=label_fs, transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, x=0, y=-13, units='points')); unit = dic_all.set_index('Variable').loc[variable, 'Unit']
    ax.set_ylabel(f"{LAB[variable]} ({unit})", fontsize=label_fs)
    if title: ax.set_title(title, fontsize=6.5)
    if tier: ax.text(0.02, 0.97, tier, transform=ax.transAxes, fontsize=4.6, va='top', color=CLASS_COL.get(tier, '#555555'))
    if legend:
        h = [matplotlib.lines.Line2D([], [], marker='o', color='#555555', ls='none', ms=3.4, mfc='white', label='baseline'), matplotlib.lines.Line2D([], [], marker='o', color='#555555', ls='none', ms=3.4, label='week 12'),
             matplotlib.lines.Line2D([], [], color=ARROW_COL['same'], lw=1, label='same direction'), matplotlib.lines.Line2D([], [], color=ARROW_COL['opposite'], lw=1, label='opposite direction'), matplotlib.lines.Line2D([], [], color=ARROW_COL['none'], lw=1, label='no change in one')]
        ax.legend(handles=h, fontsize=4.4, loc='best', handlelength=1.3, labelspacing=0.25, handletextpad=0.5, frameon=True, framealpha=0.85, edgecolor='none')
    return ax

def draw_arrow_legend(fig, spec, fontsize=5):
    """Stand-alone legend for the consistency plots (used by the composite figure)."""
    ax = fig.add_subplot(spec); ax.axis('off')
    h = [matplotlib.lines.Line2D([], [], marker='o', color='#555555', ls='none', ms=3.6, mfc='white', label='baseline'), matplotlib.lines.Line2D([], [], marker='o', color='#555555', ls='none', ms=3.6, label='week 12'),
         matplotlib.lines.Line2D([], [], color=ARROW_COL['same'], lw=1.1, label='taxon and variable changed in the same direction'), matplotlib.lines.Line2D([], [], color=ARROW_COL['opposite'], lw=1.1, label='opposite directions'),
         matplotlib.lines.Line2D([], [], color=ARROW_COL['none'], lw=1.1, label='no change in one of the two')]
    ax.legend(handles=h, fontsize=fontsize, loc='center', ncol=5, handlelength=1.4, columnspacing=1.2, handletextpad=0.5, frameon=False); return ax

def main_pairs(n=6):
    """Pairs drawn in Fig. 4D: MAIN_PAIRS if given, else the selected pairs ordered by combined P, at most one per taxon and one per variable
    (so that the panel covers different taxa and markers), FORCE_LABEL taxa first when they have a selected pair; returns [(taxon, variable, tier)]."""
    tier = lambda t, v: SEL[(SEL.taxon == t) & (SEL.variable == v)].support.iloc[0] if ((SEL.taxon == t) & (SEL.variable == v)).any() else 'not selected'
    if MAIN_PAIRS: return [(t, v, tier(t, v)) for t, v in MAIN_PAIRS]
    out, used_t, used_v = [], set(), set()
    cand = pd.concat([SEL[SEL.taxon.isin(FORCE_LABEL)].sort_values('P_combined'), SEL.sort_values('P_combined')])
    for _, r in cand.iterrows():
        if len(out) >= n: break
        if r.taxon in used_t or r.variable in used_v: continue
        out.append((r.taxon, r.variable, r.support)); used_t.add(r.taxon); used_v.add(r.variable)
    return out

def _ellipse(ax, pts, color, conf=0.95, **kw):
    """95 % confidence ellipse of the group centroid (covariance / n, chi-square with 2 df)."""
    if len(pts) < 3: return
    mu = pts.mean(axis=0); cov = np.cov(pts.T) / len(pts); w, v = np.linalg.eigh(cov); o = np.argsort(w)[::-1]; w, v = w[o], v[:, o]
    k = np.sqrt(stats.chi2.ppf(conf, 2)); ang = np.degrees(np.arctan2(v[1, 0], v[0, 0]))
    ax.add_patch(matplotlib.patches.Ellipse(mu, 2 * k * np.sqrt(w[0]), 2 * k * np.sqrt(w[1]), angle=ang, facecolor=color, alpha=0.15, edgecolor=color, lw=0.8, **kw))

def draw_cia(fig, spec, cia, X, title, perm=None, ellipses=True, show_pairs=True, perm_pos='inside'):
    """A: co-inertia ordination (axes 1–2). Each participant at the midpoint of her clinical-Δ and microbial-Δ scores (marker), the two ends joined
    by a faint segment; shaded ellipses = 95 % confidence region of each arm's centroid; RV, its permutation P and the PERMANOVA contrasts of the
    joint scores (all axes) in the panel."""
    ax = fig.add_subplot(spec); Xs, Ys = cia['Xs'], cia['Ys']; sub = X.index; g = grp[sub].astype(str).values
    sx = np.sqrt((Xs ** 2).sum()); sy = np.sqrt((Ys ** 2).sum()); sc = (sx + sy) / 2; Xn = Xs / sx * sc; Yn = Ys / sy * sc     # equal block weights, original scale kept
    M = (Xn + Yn) / 2
    for i, s in enumerate(sub):
        if show_pairs: ax.plot([Xn[i, 0], Yn[i, 0]], [Xn[i, 1], Yn[i, 1]], color=COL[g[i]], lw=0.45, alpha=0.3, zorder=1)
        ax.scatter(M[i, 0], M[i, 1], marker=MARK[g[i]], s=15, color=COL[g[i]], lw=0, zorder=3, alpha=0.95)
    if ellipses:
        for gg in GROUPS:
            m = g == gg
            if m.sum() >= 3: _ellipse(ax, M[m, :2], COL[gg], zorder=2); c = M[m, :2].mean(axis=0); ax.scatter(c[0], c[1], marker=MARK[gg], s=40, facecolor='white', edgecolor=COL[gg], lw=1.2, zorder=4)
    ax.axhline(0, lw=0.4, color='#AAAAAA', ls=':'); ax.axvline(0, lw=0.4, color='#AAAAAA', ls=':')
    ax.set_xlabel(f"Co-inertia axis 1 ({cia['expl'][0]*100:.0f}%)", fontsize=6); ax.set_ylabel(f"Co-inertia axis 2 ({cia['expl'][1]*100:.0f}%)", fontsize=6)
    ax.set_title(title, fontsize=7, pad=3); ax.text(0.02, 0.98, f"RV = {cia['RV']:.2f}, {fmt_p(cia['P'])}", transform=ax.transAxes, fontsize=5.5, va='top')
    if perm is not None:
        items = [f"{r.contrast.replace('Control', 'C').replace('Exercise', 'Ex').replace('MICT', 'M').replace('HIIT', 'H')}: {fmt_p(r.P)}" for _, r in perm.iterrows() if r.contrast != 'three arms']
        if perm_pos == 'inside':
            ax.text(0.98, 0.02, '\n'.join(['PERMANOVA (joint scores)'] + items), transform=ax.transAxes, fontsize=4.8, ha='right', va='bottom', color='#333333', linespacing=1.25, bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.85, edgecolor='none'), zorder=6)
        else:   # one caption line under the x-axis label (composite figure)
            ax.text(0.0, -0.3, 'PERMANOVA of the joint scores: ' + '; '.join(items), transform=ax.transAxes, fontsize=4.8, ha='left', va='top', color='#333333')
    h = [matplotlib.lines.Line2D([], [], marker=MARK[gg], color=COL[gg], ls='none', ms=4, label=gg) for gg in GROUPS if gg in set(g)]
    h += [matplotlib.lines.Line2D([], [], marker='o', color='#777777', ls='none', ms=5, mfc='white', mew=1.1, label='centroid, 95% CI')]
    ax.legend(handles=h, fontsize=5, loc='upper left', bbox_to_anchor=(0.0, 0.93), handlelength=1, labelspacing=0.3, handletextpad=0.4, frameon=True, framealpha=0.85, edgecolor='none'); return ax

def draw_cia_loadings(fig, spec, cia, X, Y, n=8):
    gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=spec, wspace=0.9)
    for k, (M, lab, names, ital) in enumerate([(cia['U'][:, 0], 'Clinical variables', [LAB[v] for v in X.columns], False), (cia['V'][:, 0], 'Taxa', list(Y.columns), True)]):
        ax = fig.add_subplot(gs[k]); o = np.argsort(M); sel = list(o[:n]) + list(o[-n:]); vals = M[sel]; nm = [names[i] for i in sel]
        y = np.arange(len(sel)); ax.barh(y, vals, color=[COL['neg'] if v < 0 else COL['pos'] for v in vals], height=0.7)
        if ital: taxon_ticklabels(ax, y, nm, fontsize=5.5, pad=2)
        else: ax.set_yticks(y); ax.set_yticklabels(nm, fontsize=5.5)
        ax.axvline(0, color='black', lw=0.6); ax.set_xlabel('Axis-1 loading', fontsize=6); ax.set_title(lab, fontsize=6.5); ax.tick_params(axis='y', length=0)
    return gs

def draw_improver_strip(fig, spec, label_fs=5.6):
    """Improvement scores (baseline-adjusted z) per index with the data-driven threshold and MICT/HIIT colours.
    Index names are written on two lines (SHORT); the n above the dashed threshold is printed above each column."""
    ax = fig.add_subplot(spec); names = list(IDX.columns)
    for i, k in enumerate(names):
        z = HI[k]['score']; thr = HI[k]['threshold']; rng = np.random.default_rng(i)
        for s in z.index:
            ax.scatter(i + rng.uniform(-0.18, 0.18), z[s], s=12, color=COL[grp[s]], marker=MARK[grp[s]], alpha=0.85, lw=0, zorder=3)
        ax.plot([i - 0.35, i + 0.35], [thr, thr], color='black', lw=0.9, ls='--')
    ymax = max(HI[k]['score'].max() for k in names)
    for i, k in enumerate(names):
        z = HI[k]['score']; thr = HI[k]['threshold']; ax.text(i, ymax * 1.08, f"{(z >= thr).sum()}/{len(z)}", fontsize=5.2, ha='center', va='bottom')
    ax.set_xticks(range(len(names))); ax.set_xticklabels(names, fontsize=label_fs, rotation=35, ha='right', rotation_mode='anchor'); ax.set_xlim(-0.6, len(names) - 0.4)
    ax.set_ylim(top=ymax * 1.38)
    ax.axhline(0, color='#AAAAAA', lw=0.5); ax.set_ylabel('Improvement score\n(baseline-adjusted z, exercisers)', fontsize=6)
    h = [matplotlib.lines.Line2D([], [], marker=MARK[g], color=COL[g], ls='none', ms=4, label=g) for g in ['MICT', 'HIIT']] + [matplotlib.lines.Line2D([], [], color='black', ls='--', lw=0.9, label='z ≥ 1 (no natural break); n above')]
    ax.legend(handles=h, fontsize=5, loc='upper left', bbox_to_anchor=(0.0, 1.0), ncol=3, handlelength=1.2, columnspacing=0.7, handletextpad=0.4, frameon=False); return ax

def draw_index_taxa_heatmap(fig, spec, n_per_index=4, p_cut=0.05):
    """Heatmap: Spearman ρ between Δ CLR of taxa and the improvement score of each index (taxa = union of top n per index with P < p_cut)."""
    ax = fig.add_subplot(spec); sel = []
    for k in IDX.columns:
        t = HT[(HT['index'] == k) & (HT.P_rho < p_cut)].sort_values('P_rho').head(n_per_index); sel += [x for x in t.taxon if x not in sel]
    R = HT.pivot(index='taxon', columns='index', values='rho').loc[sel, list(IDX.columns)]; P = HT.pivot(index='taxon', columns='index', values='P_rho').loc[sel, list(IDX.columns)]
    im = ax.imshow(R.values, cmap='RdBu_r', vmin=-0.6, vmax=0.6, aspect='auto')
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            p = P.values[i, j]
            if p < 0.01: ax.text(j, i, '●', ha='center', va='center', fontsize=4.5)
            elif p < 0.05: ax.text(j, i, '·', ha='center', va='center', fontsize=8, fontweight='bold')
    ax.set_xticks(range(R.shape[1])); ax.set_xticklabels(list(R.columns), rotation=40, ha='right', fontsize=5.8)
    taxon_ticklabels(ax, range(R.shape[0]), list(R.index), fontsize=5.8, pad=2); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label('Spearman ρ (Δ CLR vs improvement score)', fontsize=5.5); cb.ax.tick_params(labelsize=5)
    return ax, R, P

if __name__ == '__main__':
    fig = new_fig(85, 70); draw_selection_scatter(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig4C_association_selection_scatter')
    fig = new_fig(85, 70); draw_selection_scatter(fig, fig.add_gridspec(1, 1)[0], show_classes=False, label_n=14); save_panel(fig, 'Fig4C_alt_association_selection_scatter_one_colour')
    # gallery of every selected pair (supplement) and the main ones
    gal = [(r.taxon, r.variable, r.support) for _, r in SEL.drop_duplicates(['taxon', 'variable']).iterrows()]
    ncol = 4; nrow = (len(gal) + ncol - 1) // ncol
    fig = new_fig(180, 45 * nrow + 8); gs = fig.add_gridspec(nrow + 1, ncol, hspace=0.6, wspace=0.45, height_ratios=[1] * nrow + [0.15])
    for i, (t, v, tier) in enumerate(gal): draw_arrow_scatter(fig, gs[i // ncol, i % ncol], t, v, tier=tier)
    draw_arrow_legend(fig, gs[nrow, :]); save_panel(fig, 'FigS_selected_associations_gallery', folder=SFIGS)
    for i, (t, v, tier) in enumerate(main_pairs(6)):
        fig = new_fig(50, 48); draw_arrow_scatter(fig, fig.add_gridspec(1, 1)[0], t, v, legend=(i == 0), tier=tier); save_panel(fig, f"Fig4D_arrow_{i+1}_{t.replace(' ', '_').replace('/', '')}_{v}")
    for t, v in EXTRA_PAIRS:
        fig = new_fig(50, 48); draw_arrow_scatter(fig, fig.add_gridspec(1, 1)[0], t, v, tier='candidate (not selected)'); save_panel(fig, f"Fig4D_alt_arrow_{t.replace(' ', '_')}_{v}")
    fig = new_fig(62, 60); draw_cia(fig, fig.add_gridspec(1, 1)[0], CIA_all, Xall, 'All participants', perm=PERM_all); save_panel(fig, 'Fig4A_coinertia_all')
    fig = new_fig(62, 60); draw_cia(fig, fig.add_gridspec(1, 1)[0], CIA_ex, Xex, 'Exercisers', perm=PERM_ex); save_panel(fig, 'Fig4A_alt_coinertia_exercisers')
    fig = new_fig(120, 60); draw_cia_loadings(fig, fig.add_gridspec(1, 1)[0], CIA_all, Xall, Yall); save_panel(fig, 'Fig4B_coinertia_axis1_loadings_all')
    fig = new_fig(120, 60); draw_cia_loadings(fig, fig.add_gridspec(1, 1)[0], CIA_ex, Xex, Yex); save_panel(fig, 'Fig4B_alt_coinertia_axis1_loadings_exercisers')
    fig = new_fig(110, 50); draw_improver_strip(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig4E_high_improver_scores')
    fig = new_fig(80, 80); ax, R, P = draw_index_taxa_heatmap(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig4F_index_taxa_heatmap')
    print('Figure 4 panels written')
