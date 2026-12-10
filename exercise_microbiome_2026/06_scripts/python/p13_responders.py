"""p13_responders.py — clinical responders and the magnitude of microbial change.

Question 1 (responders): who showed the clearest clinical response, under several threshold rules, and did their microbiota
    change more (or differently) than that of the other exercisers and of the controls?
Question 2 (concordance): leaving PCo axes aside, does the *whole-distance* microbial change of a participant (distance
    between her baseline and week-12 sample) track the size of her clinical change — continuously (Spearman) and as a
    binary overlap (2 x 2 tables: high/low microbial change x high/low clinical change; Fisher, odds ratio, Cohen's kappa)?

Per-participant change scores
  clinical  : Gower distance baseline->week 12 over the 78 variables (unsigned); RMS standardized change (unsigned);
              global response score GRS = mean benefit-signed standardized change over the 64 directional variables (+ = better);
              composite response score CRS = mean of the seven a-priori index changes; the seven index changes themselves.
              Baseline-adjusted versions (residual on the baseline score, / SD) are used within exercisers.
  microbial : Δ Shannon (ASV) and |Δ Shannon|; within-participant distance for the 12 metric x level combinations
              (main = Aitchison, genus); change of the four genus co-abundance module scores (M1-M4).
Threshold rules (applied to a score within the set being split): median; upper tertile; 1-D k-means (2 clusters);
  two-component Gaussian mixture (posterior 0.5 crossing); upper quartile.  A rule is reported as 'imbalanced' and not used
  when the minority class holds < 25 % of the set.
Outputs: 09_output/13_*.tsv, panels Fig6*/FigS13* (03_figure_panels, 04_supplementary_figures/panels)."""
import pickle, sys
from p00_setup import *
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from sklearn.cluster import KMeans
from sklearn.mixture import GaussianMixture

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb')); DV = pickle.load(open(f'{OUT}/_diversity.pkl', 'rb'))
NET = pickle.load(open(f'{OUT}/_networks.pkl', 'rb')); AS = pickle.load(open(f'{OUT}/_assoc.pkl', 'rb'))
subj, dic = D['subj'], D['dic']; ids = subj.index; grp = subj.Group; EX = ids[grp != 'Control']; CT = ids[grp == 'Control']
before, after, delta = CLN['before'], CLN['after'], CLN['delta']; IDX, IDXB = CLN['idx_delta'], CLN['idx_before']
V78 = list(dic.Variable); MAIN_LV, MAIN_MT = DV['MAIN']
RULES = ['median', 'tertile', 'kmeans', 'gmm', 'quartile']
RULE_LABEL = {'median': 'Median', 'tertile': 'Upper tertile', 'kmeans': 'k-means (2)', 'gmm': 'Gaussian mixture', 'quartile': 'Upper quartile'}

# ---------------------------------------------------------------- 1. per-participant change scores
def clinical_scores():
    sd0 = before[V78].std(ddof=1); z = delta[V78] / sd0                                             # change in baseline-SD units
    sign = dic.set_index('Variable').Benefit_direction.reindex(V78)
    dirv = [v for v in V78 if sign[v] != 0]
    allv = pd.concat([before[V78], after[V78]]); G = gower(allv.values); n = len(ids)
    S = pd.DataFrame(index=ids)
    S['clin_gower'] = [G[i, n + i] for i in range(n)]                                                 # Gower distance baseline -> week 12
    S['clin_rms_z'] = np.sqrt((z ** 2).mean(axis=1))                                                  # RMS standardized change (unsigned)
    S['GRS'] = (z[dirv] * sign[dirv]).mean(axis=1)                                                    # global response score (+ = better)
    S['CRS'] = IDX.mean(axis=1)                                                                       # composite response score
    for k in IDX.columns: S[k] = IDX[k]
    # baseline levels of the signed scores (for baseline adjustment)
    z0 = (before[V78] - before[V78].mean()) / sd0
    S['GRS_baseline'] = (z0[dirv] * sign[dirv]).mean(axis=1); S['CRS_baseline'] = IDXB.mean(axis=1)
    return S

def microbial_scores():
    M = pd.DataFrame(index=ids)
    a = DV['ALPHA']['ASV']['Shannon']; M['dShannon_ASV'] = a.loc['A' + ids].values - a.loc['B' + ids].values; M['absdShannon_ASV'] = M.dShannon_ASV.abs()
    for lv in DV['DIST']:
        for mt, Dm in DV['DIST'][lv].items():
            M[f'beta_{mt}_{lv}'] = [Dm.loc['B' + i, 'A' + i] for i in ids]                              # within-participant distance
    MS = NET['Genus']['MS']
    for m in MS.columns: M[f'd{m}'] = MS.loc['A' + ids, m].values - MS.loc['B' + ids, m].values        # module-score change
    return M

S = clinical_scores(); M = microbial_scores()
MAIN_BETA = f'beta_{MAIN_MT}_{MAIN_LV}'
def baseline_adjust(score, base, subset):
    """residual of score on its baseline level within subset, standardized (SD = 1)."""
    y = score.loc[subset].values; x = base.loc[subset].values; r = y - np.polyval(np.polyfit(x, y, 1), x)
    return pd.Series(r / r.std(ddof=1), index=subset)

# single intuitive markers (benefit-signed change in baseline-SD units, + = better) and small combinations of them
SD0 = before.std(ddof=1); SIGN = dict(zip(dic.Variable, dic.Benefit_direction)); LABEL = dict(zip(dic.Variable, dic.Label))
SINGLE = ['Weight', 'BMI', 'Waist_circumference', 'Body_fat_pct', 'SBP', 'MAP', 'DBP', 'Glucose', 'HbA1c', 'VO2peak', 'LDL', 'TG', 'CRP', 'Fibrinogen']
COMBO = {'BP + glucose': ['SBP', 'Glucose'], 'BP + glucose + BMI': ['SBP', 'Glucose', 'BMI'], 'BP + glucose + waist': ['SBP', 'Glucose', 'Waist_circumference'],
         'BMI + waist + body fat': ['BMI', 'Waist_circumference', 'Body_fat_pct'], 'BP + glucose + VO2peak': ['SBP', 'Glucose', 'VO2peak']}
def signed_z(v): return delta[v] / SD0[v] * SIGN[v]
def signed_z0(v): return (before[v] - before[v].mean()) / SD0[v] * SIGN[v]
for v in SINGLE: S[f'd_{v}'] = signed_z(v)
for k, vs in COMBO.items(): S[f'combo_{k}'] = sum(signed_z(v) for v in vs) / len(vs)
SC = pd.concat([subj[['Group']], S, M], axis=1); write_table(SC.reset_index().rename(columns={'index': 'SubjectID'}), '13_participant_change_scores')

# response scores used for the responder analysis among exercisers (baseline-adjusted, standardized)
RESP = pd.DataFrame({'GRS': baseline_adjust(S.GRS, S.GRS_baseline, EX), 'CRS': baseline_adjust(S.CRS, S.CRS_baseline, EX)})
for k in IDX.columns: RESP[k] = AS['HI'][k]['score'].loc[EX]
for v in SINGLE: RESP[f'd_{v}'] = baseline_adjust(signed_z(v), signed_z0(v), EX)
for k, vs in COMBO.items(): RESP[f'combo_{k}'] = baseline_adjust(sum(signed_z(v) for v in vs) / len(vs), sum(signed_z0(v) for v in vs) / len(vs), EX)
RESP.to_csv(f'{OUT}/13_response_scores_exercisers_baseline_adjusted.tsv', sep='\t')
COMPOSITE = ['GRS', 'CRS'] + list(IDX.columns)

# ---------------------------------------------------------------- 2. threshold rules
def split(score, rule, min_frac=0.25):
    """Return (high: boolean Series, threshold, n_high, balanced flag). 'high' = above the cut for the given rule."""
    x = score.dropna(); v = x.values
    if rule == 'median': thr = np.median(v); hi = x > thr
    elif rule == 'tertile': thr = np.quantile(v, 2 / 3); hi = x > thr
    elif rule == 'quartile': thr = np.quantile(v, 3 / 4); hi = x > thr
    elif rule == 'kmeans':
        km = KMeans(2, n_init=10, random_state=0).fit(v.reshape(-1, 1)); up = int(np.argmax(km.cluster_centers_.ravel())); hi = pd.Series(km.labels_ == up, index=x.index)
        thr = (v[hi.values].min() + v[~hi.values].max()) / 2
    elif rule == 'gmm':
        g = GaussianMixture(2, random_state=0, n_init=5).fit(v.reshape(-1, 1)); up = int(np.argmax(g.means_.ravel())); grid = np.linspace(v.min(), v.max(), 2000)
        post = g.predict_proba(grid.reshape(-1, 1))[:, up]; thr = grid[np.argmax(post >= 0.5)] if (post >= 0.5).any() else np.inf; hi = x >= thr
    n_hi = int(hi.sum()); frac = min(n_hi, len(x) - n_hi) / len(x)
    return hi.reindex(score.index).fillna(False).astype(bool), float(thr), n_hi, frac >= min_frac

# ---------------------------------------------------------------- 3. responders among exercisers: did their microbiota change more / differently?
C_GEN = D['clr']['Genus']; dG = pd.DataFrame(C_GEN.loc['A' + ids].values - C_GEN.loc['B' + ids].values, index=ids, columns=C_GEN.columns)   # Δ CLR genus
DZG = pd.DataFrame(squareform(pdist(dG.values)), index=ids, columns=ids)                                                               # distance between Δ-profiles
dX = AS['dX']; feats = AS['feats']                                                                                                      # Δ CLR species (exercisers, prevalent taxa)

def cliffs_delta(a, b):
    a, b = np.asarray(a), np.asarray(b); return float((np.sign(a[:, None] - b[None, :])).mean())

MICRO_MAIN = ['dShannon_ASV', 'absdShannon_ASV', MAIN_BETA, 'beta_Bray-Curtis_ASV', 'beta_robust Aitchison_Species', 'dM1', 'dM2', 'dM3', 'dM4']
rows = []; SPLITS = {}
for sc in RESP.columns:
    for rule in RULES:
        hi, thr, n_hi, ok = split(RESP[sc], rule); SPLITS[(sc, rule)] = hi
        H = EX[hi.loc[EX].values]; L = EX[~hi.loc[EX].values]
        r = dict(score=sc, rule=rule, threshold=thr, n_high=len(H), n_low=len(L), balanced=ok, n_high_MICT=int((grp[H] == 'MICT').sum()), n_high_HIIT=int((grp[H] == 'HIIT').sum()))
        for mm in MICRO_MAIN:
            r[f'{mm}_median_high'] = M.loc[H, mm].median(); r[f'{mm}_median_low'] = M.loc[L, mm].median(); r[f'{mm}_median_control'] = M.loc[CT, mm].median()
            r[f'{mm}_P_high_vs_low'] = stats.mannwhitneyu(M.loc[H, mm], M.loc[L, mm]).pvalue if len(H) > 1 and len(L) > 1 else np.nan
            r[f'{mm}_cliff_high_vs_low'] = cliffs_delta(M.loc[H, mm], M.loc[L, mm]) if len(H) and len(L) else np.nan
            r[f'{mm}_P_high_vs_control'] = stats.mannwhitneyu(M.loc[H, mm], M.loc[CT, mm]).pvalue if len(H) > 1 else np.nan
            r[f'{mm}_P_low_vs_control'] = stats.mannwhitneyu(M.loc[L, mm], M.loc[CT, mm]).pvalue if len(L) > 1 else np.nan
        # PERMANOVA on the Δ-profiles (genus Δ CLR): do responders change in a different direction than the other exercisers?
        if ok:
            pm = permanova(DZG.loc[EX, EX], np.where(hi.loc[EX], 'high', 'low'), 999); r['permanova_dCLR_R2'] = pm['R2']; r['permanova_dCLR_P'] = pm['P']
            pm2 = permanova(DZG.loc[list(H) + list(CT), list(H) + list(CT)], ['high'] * len(H) + ['control'] * len(CT), 999); r['permanova_high_vs_control_R2'] = pm2['R2']; r['permanova_high_vs_control_P'] = pm2['P']
        rows.append(r)
RT = pd.DataFrame(rows); write_table(RT, '13_responder_microbial_change_tests')
print(RT[['score', 'rule', 'n_high', 'n_low', 'balanced', f'{MAIN_BETA}_P_high_vs_low', f'{MAIN_BETA}_cliff_high_vs_low', 'dShannon_ASV_P_high_vs_low', 'permanova_dCLR_P']].round(3).to_string())

# taxa (species, prevalent among exercisers) that changed differently in responders vs other exercisers
trows = []
for sc in ['GRS', 'CRS', 'd_Weight', 'd_BMI', 'd_SBP', 'd_Glucose']:
    for rule in ['median', 'tertile', 'quartile']:
        hi = SPLITS[(sc, rule)]; H = EX[hi.loc[EX].values]; L = EX[~hi.loc[EX].values]
        for f in feats:
            p = stats.mannwhitneyu(dX.loc[H, f], dX.loc[L, f]).pvalue
            trows.append(dict(score=sc, rule=rule, taxon=f, dCLR_high=dX.loc[H, f].mean(), dCLR_low=dX.loc[L, f].mean(), dCLR_control=(D['clr']['Species'].loc['A' + CT, f].values - D['clr']['Species'].loc['B' + CT, f].values).mean(),
                              cliff=cliffs_delta(dX.loc[H, f], dX.loc[L, f]), P=p))
RTX = pd.DataFrame(trows); RTX['q'] = RTX.groupby(['score', 'rule']).P.transform(bh); write_table(RTX.sort_values(['score', 'rule', 'P']), '13_responder_taxa')
print(RTX[(RTX.score == 'GRS') & (RTX.rule == 'tertile')].sort_values('P').head(10)[['taxon', 'dCLR_high', 'dCLR_low', 'dCLR_control', 'P', 'q']].round(3).to_string())

# ---------------------------------------------------------------- 4. concordance of microbial and clinical change magnitude
CLIN_MEAS = ['clin_gower', 'clin_rms_z', 'GRS', 'CRS'] + list(IDX.columns) + ['d_Weight', 'd_BMI', 'd_Waist_circumference', 'd_Body_fat_pct', 'd_SBP', 'd_Glucose']
MICRO_ALL = ['dShannon_ASV', 'absdShannon_ASV'] + [c for c in M.columns if c.startswith('beta_')] + ['dM1', 'dM2', 'dM3', 'dM4']
SETS = {'all': ids, 'exercisers': EX, 'controls': CT}
crows = []
for sname, sub in SETS.items():
    for mm in MICRO_ALL:
        for cm in CLIN_MEAS:
            r, p = stats.spearmanr(M.loc[sub, mm], S.loc[sub, cm]); crows.append(dict(set=sname, microbial=mm, clinical=cm, rho=r, P=p, n=len(sub)))
CC = pd.DataFrame(crows); CC['q'] = CC.groupby('set').P.transform(bh); write_table(CC, '13_concordance_spearman')
print(CC[(CC.set == 'exercisers') & (CC.microbial.isin(MICRO_MAIN))].sort_values('P').head(12).round(3).to_string())

def kappa(a, b):
    a = np.asarray(a, bool); b = np.asarray(b, bool); po = (a == b).mean(); pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return (po - pe) / (1 - pe) if pe < 1 else np.nan, po, pe
brows = []
for sname, sub in SETS.items():
    if sname == 'controls': continue
    for rule in RULES:
        for mm in MICRO_MAIN:
            hm, _, nhm, okm = split(M.loc[sub, mm], rule)
            for cm in CLIN_MEAS:
                hc, _, nhc, okc = split(S.loc[sub, cm], rule)
                a = hm.loc[sub].values; b = hc.loc[sub].values; tab = np.array([[(a & b).sum(), (a & ~b).sum()], [(~a & b).sum(), (~a & ~b).sum()]])
                orr, pf = stats.fisher_exact(tab); k, po, pe = kappa(a, b)
                brows.append(dict(set=sname, rule=rule, microbial=mm, clinical=cm, n=len(sub), n_high_micro=int(a.sum()), n_high_clin=int(b.sum()), both_high=int(tab[0, 0]), micro_only=int(tab[0, 1]), clin_only=int(tab[1, 0]), both_low=int(tab[1, 1]),
                                  agreement=po, expected_agreement=pe, kappa=k, odds_ratio=orr, P_fisher=pf, balanced=okm and okc))
CB = pd.DataFrame(brows); write_table(CB, '13_concordance_contingency')
print(CB[(CB.set == 'exercisers') & (CB.microbial == MAIN_BETA)].sort_values('P_fisher').head(10)[['rule', 'clinical', 'both_high', 'micro_only', 'clin_only', 'both_low', 'kappa', 'odds_ratio', 'P_fisher']].round(3).to_string())

# Mantel: are participants with similar clinical changes also similar in their microbial changes? (distance matrices among participants)
def mantel(A, B, nperm=9999, seed=1):
    A = np.asarray(A, float); B = np.asarray(B, float); iu = np.triu_indices_from(A, 1); a = A[iu]; b = B[iu]
    r0 = stats.spearmanr(a, b).correlation; rng = np.random.default_rng(seed); n = A.shape[0]; cnt = 0
    for _ in range(nperm):
        p = rng.permutation(n); Bp = B[np.ix_(p, p)]
        if stats.spearmanr(a, Bp[iu]).correlation >= r0: cnt += 1
    return r0, (cnt + 1) / (nperm + 1)
Zd = (delta[V78] / before[V78].std(ddof=1)); Zd = (Zd - Zd.mean()) / Zd.std(ddof=1); Zd = Zd.fillna(0)
DZC = pd.DataFrame(squareform(pdist(Zd.values)), index=ids, columns=ids)
mrows = []
for sname, sub in SETS.items():
    for lv in ['Genus', 'Species']:
        C = D['clr'][lv]; dd = pd.DataFrame(C.loc['A' + sub].values - C.loc['B' + sub].values, index=sub); Dm = squareform(pdist(dd.values))
        r, p = mantel(DZC.loc[sub, sub].values, Dm, 999 if sname == 'all' else 999); mrows.append(dict(set=sname, level=lv, n=len(sub), mantel_rho=r, P=p))
MT = pd.DataFrame(mrows); write_table(MT, '13_mantel_clinical_vs_microbial_change'); print(MT.round(3))

# ---------------------------------------------------------------- 5. definition scan: which responder definition separates the microbial change best?
# every response score (single markers, combinations, composites) x rule x set (all exercisers / MICT / HIIT): magnitude (Aitchison
# distance, Mann–Whitney), direction (PERMANOVA on Δ-profiles) and the number of species with P < 0.05
SETS2 = {'exercisers': EX, 'MICT': ids[grp == 'MICT'], 'HIIT': ids[grp == 'HIIT']}
def resp_scores(sub):
    out = {'GRS': baseline_adjust(S.GRS, S.GRS_baseline, sub), 'CRS': baseline_adjust(S.CRS, S.CRS_baseline, sub)}
    for k in IDX.columns: out[k] = baseline_adjust(IDX[k], IDXB[k], sub)
    for v in SINGLE: out[f'd_{v}'] = baseline_adjust(signed_z(v), signed_z0(v), sub)
    for k, vs in COMBO.items(): out[f'combo_{k}'] = baseline_adjust(sum(signed_z(v) for v in vs) / len(vs), sum(signed_z0(v) for v in vs) / len(vs), sub)
    return out
srows = []
for sname, sub in SETS2.items():
    for dname, score in resp_scores(sub).items():
        for rule in ['median', 'tertile', 'quartile']:
            hi, thr, n_hi, ok = split(score, rule); H = sub[hi.loc[sub].values]; L = sub[~hi.loc[sub].values]
            if len(H) < 3 or len(L) < 3: continue
            r = dict(set=sname, definition=dname, rule=rule, threshold=thr, n_high=len(H), n_low=len(L), balanced=ok,
                     dist_median_high=M.loc[H, MAIN_BETA].median(), dist_median_low=M.loc[L, MAIN_BETA].median(),
                     dist_P=stats.mannwhitneyu(M.loc[H, MAIN_BETA], M.loc[L, MAIN_BETA]).pvalue, dist_cliff=cliffs_delta(M.loc[H, MAIN_BETA], M.loc[L, MAIN_BETA]),
                     dShannon_P=stats.mannwhitneyu(M.loc[H, 'dShannon_ASV'], M.loc[L, 'dShannon_ASV']).pvalue)
            pm = permanova(DZG.loc[sub, sub], np.where(hi.loc[sub], 'high', 'low'), 999); r['permanova_R2'] = pm['R2']; r['permanova_P'] = pm['P']
            ps = np.array([stats.mannwhitneyu(dX.loc[H, f], dX.loc[L, f]).pvalue for f in feats]); r['n_taxa_P005'] = int((ps < 0.05).sum()); r['min_q_taxa'] = bh(ps).min()
            srows.append(r)
SCAN = pd.DataFrame(srows); write_table(SCAN, '13_responder_definition_scan')
print('definition scan: PERMANOVA P < 0.05 (balanced rows) per set:', SCAN[SCAN.balanced & (SCAN.permanova_P < 0.05)].groupby('set').size().to_dict(), '| rows per set x 0.05:', SCAN[SCAN.balanced].groupby('set').size().mul(0.05).round(1).to_dict())
print(SCAN[(SCAN.set == 'exercisers') & SCAN.balanced].sort_values('permanova_P').head(8)[['definition', 'rule', 'n_high', 'permanova_R2', 'permanova_P', 'dist_P', 'dist_cliff']].round(3).to_string())
# continuous: weight change vs every microbial change measure, per set (the simplest statement of the result)
wrows = []
for sname, sub in {'all': ids, 'exercisers': EX, 'MICT': ids[grp == 'MICT'], 'HIIT': ids[grp == 'HIIT'], 'controls': CT}.items():
    for mm in MICRO_ALL:
        for v in ['Weight', 'BMI', 'Waist_circumference', 'Body_fat_pct', 'SBP', 'Glucose']:
            r_, p_ = stats.spearmanr(delta.loc[sub, v], M.loc[sub, mm]); wrows.append(dict(set=sname, microbial=mm, variable=v, rho=r_, P=p_, n=len(sub)))
WC = pd.DataFrame(wrows); write_table(WC, '13_single_marker_vs_microbial_change_spearman')

pickle.dump(dict(S=S, M=M, RESP=RESP, SPLITS=SPLITS, RT=RT, RTX=RTX, CC=CC, CB=CB, MT=MT, SCAN=SCAN, WC=WC, MAIN_BETA=MAIN_BETA), open(f'{OUT}/_responders.pkl', 'wb'))

# ================================================================ figures (Figure 6 candidates; panels Fig6A–F)
MAIN_SCORE, MAIN_RULE = 'GRS', 'tertile'       # responder definition shown in the panels (all rules are in 13_responder_microbial_change_tests.tsv)
CLIN_LABEL = {'clin_gower': 'Clinical change\n(Gower, 78 var.)', 'clin_rms_z': 'Clinical change\n(RMS z, 78 var.)', 'GRS': 'Global response\nscore', 'CRS': 'Composite response\nscore',
              'Cardiometabolic risk': 'Cardiometabolic\nrisk', 'Vascular function': 'Vascular\nfunction', 'Inflammation': 'Inflammation', 'Adipokines': 'Adipokines',
              'Glycaemic control': 'Glycaemic\ncontrol', 'Fitness': 'Fitness', 'Body composition': 'Body\ncomposition',
              'd_Weight': 'Δ weight (−)', 'd_BMI': 'Δ BMI (−)', 'd_Waist_circumference': 'Δ waist (−)', 'd_Body_fat_pct': 'Δ body fat % (−)', 'd_SBP': 'Δ SBP (−)', 'd_Glucose': 'Δ glucose (−)'}
DEF_LABEL = {**{k: k for k in ['GRS', 'CRS'] + list(IDX.columns)}, 'GRS': 'Global response score', 'CRS': 'Composite response score',
             **{f'd_{v}': LABEL.get(v, v) for v in SINGLE}, **{f'combo_{k}': k for k in COMBO}}
MICRO_LABEL = {'dShannon_ASV': 'Δ Shannon (ASV)', 'absdShannon_ASV': '|Δ Shannon| (ASV)', MAIN_BETA: f'{MAIN_MT} distance ({MAIN_LV.lower()})', 'beta_Bray-Curtis_ASV': 'Bray–Curtis distance (ASV)',
               'beta_robust Aitchison_Species': 'robust Aitchison distance (species)', 'dM1': 'Δ module M1', 'dM2': 'Δ module M2', 'dM3': 'Δ module M3', 'dM4': 'Δ module M4'}
RESP_COL = {'Control': COL['Control'], 'low': '#B7A9E0', 'high': COL['Exercise']}

def _status(score=MAIN_SCORE, rule=MAIN_RULE):
    hi = SPLITS[(score, rule)]; st = pd.Series('Control', index=ids); st[EX] = np.where(hi.loc[EX], 'high', 'low'); return st

def draw_score_distribution(fig, spec, score=MAIN_SCORE):
    """A: the response score among exercisers (baseline-adjusted z; MICT triangles, HIIT squares) with the cut-point of every
    balanced threshold rule drawn as a vertical line labelled with the number of responders it defines."""
    ax = fig.add_subplot(spec); z = RESP[score].sort_values(); rng = np.random.default_rng(0)
    for s in z.index: ax.scatter(z[s], rng.uniform(-0.25, 0.25), s=16, color=COL[grp[s]], marker=MARK[grp[s]], alpha=0.85, lw=0, zorder=3)
    cuts = [(rule, RT[(RT.score == score) & (RT.rule == rule)].iloc[0]) for rule in RULES]; cuts = [(ru, r) for ru, r in cuts if r.balanced]; cuts.sort(key=lambda t: t[1].threshold)
    for k, (rule, r) in enumerate(cuts):
        yy = 0.5 + 0.3 * k
        ax.axvline(r.threshold, color='#444444', lw=0.6, ls='--', ymax=(yy + 0.45) / (0.5 + 0.3 * len(cuts) + 0.55))
        ax.text(r.threshold, yy, f"{RULE_LABEL[rule]} ({int(r.n_high)}/28)", fontsize=5, ha='center', va='bottom', bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.9))
    ax.set_ylim(-0.45, 0.5 + 0.3 * len(cuts) + 0.1); ax.set_yticks([]); ax.spines[['left', 'top', 'right']].set_visible(False)
    ax.set_xlabel({'GRS': 'Global response score (baseline-adjusted z, exercisers)', 'CRS': 'Composite response score (baseline-adjusted z, exercisers)'}.get(score, score), fontsize=6)
    h = [matplotlib.lines.Line2D([], [], marker=MARK[g], color=COL[g], ls='none', ms=4, label=g) for g in ['MICT', 'HIIT']]
    ax.legend(handles=h, fontsize=5.5, loc='upper left', frameon=False, handletextpad=0.3); return ax

def draw_change_by_status(fig, spec, measure=MAIN_BETA, score=MAIN_SCORE, rule=MAIN_RULE, ylabel=None):
    """B: one microbial change measure in controls, other exercisers ('low') and responders ('high'); Mann–Whitney P values."""
    ax = fig.add_subplot(spec); st = _status(score, rule); order = ['Control', 'low', 'high']; r = RT[(RT.score == score) & (RT.rule == rule)].iloc[0]
    for i, s in enumerate(order):
        v = M.loc[st[st == s].index, measure]; rng = np.random.default_rng(i)
        ax.boxplot([v], positions=[i], widths=0.5, showfliers=False, patch_artist=True, medianprops=dict(color='black', lw=0.9), boxprops=dict(facecolor=RESP_COL[s], alpha=0.35, lw=0.6), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
        for sid in v.index: ax.scatter(i + rng.uniform(-0.15, 0.15), v[sid], s=9, color=COL[grp[sid]], marker=MARK[grp[sid]], alpha=0.8, lw=0, zorder=3)
    ax.set_xticks(range(3)); ax.set_xticklabels([f'Control\n({len(CT)})', f'Other\nexercisers\n({int(r.n_low)})', f'Respon-\nders\n({int(r.n_high)})'], fontsize=5.4); ax.set_xlim(-0.6, 2.6)
    ax.set_ylabel(ylabel or MICRO_LABEL.get(measure, measure) + '\nbaseline → week 12', fontsize=6)
    ax.set_title(f"Responders: {DEF_LABEL.get(score, score)}\n({RULE_LABEL[rule].lower()})", fontsize=5.4, pad=12, linespacing=1.1)
    ax.text(0.5, 0.995, f"vs other {fmt_p(r[f'{measure}_P_high_vs_low'])}; vs control {fmt_p(r[f'{measure}_P_high_vs_control'])}", transform=ax.transAxes, ha='center', va='top', fontsize=4.8, color='#333333')
    ax.spines[['top', 'right']].set_visible(False); return ax

def draw_concordance_heatmap(fig, spec, sset='exercisers', micro=MICRO_MAIN, clin=CLIN_MEAS):
    """C: Spearman ρ between each microbial change measure (rows) and each clinical change measure (columns); · P < 0.05, ● P < 0.01."""
    ax = fig.add_subplot(spec); T = CC[CC.set == sset]; R = T.pivot(index='microbial', columns='clinical', values='rho').loc[micro, clin]; P = T.pivot(index='microbial', columns='clinical', values='P').loc[micro, clin]
    im = ax.imshow(R.values, cmap='RdBu_r', vmin=-0.6, vmax=0.6, aspect='auto')
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            if P.values[i, j] < 0.01: ax.text(j, i, '●', ha='center', va='center', fontsize=4.5)
            elif P.values[i, j] < 0.05: ax.text(j, i, '·', ha='center', va='center', fontsize=8, fontweight='bold')
    ax.set_xticks(range(R.shape[1])); ax.set_xticklabels([CLIN_LABEL[c] for c in R.columns], rotation=45, ha='right', fontsize=5.4, rotation_mode='anchor')
    ax.set_yticks(range(R.shape[0])); ax.set_yticklabels([MICRO_LABEL[m] for m in R.index], fontsize=5.6); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    ax.axvline(3.5, color='white', lw=2); ax.axvline(10.5, color='white', lw=2); ax.axhline(1.5, color='white', lw=2); ax.axhline(4.5, color='white', lw=2)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02); cb.set_label(f"Spearman ρ ({'exercisers, n = 28' if sset == 'exercisers' else 'all, n = 43'})", fontsize=5.5); cb.ax.tick_params(labelsize=5)
    return ax

def draw_contingency_heatmap(fig, spec, sset='exercisers', measures=(MAIN_BETA, 'absdShannon_ASV'), clin=CLIN_MEAS):
    """D: agreement between 'large microbial change' and 'large clinical change' when both are split by the same rule.
    Row blocks = microbial measures, rows = balanced rules; colour = Cohen's κ, text = n both-high / n high-microbial; ○ Fisher P < 0.1, ● P < 0.05."""
    ax = fig.add_subplot(spec); blocks = []
    for mm in measures:
        T = CB[(CB.set == sset) & (CB.microbial == mm)]; rules = [r for r in RULES if T[T.rule == r].balanced.all()]
        blocks.append((mm, T.pivot(index='rule', columns='clinical', values='kappa').loc[rules, clin], T.pivot(index='rule', columns='clinical', values='P_fisher').loc[rules, clin],
                       T.pivot(index='rule', columns='clinical', values='both_high').loc[rules, clin], T.pivot(index='rule', columns='clinical', values='n_high_micro').loc[rules, clin]))
    K = pd.concat([b[1] for b in blocks]); P = pd.concat([b[2] for b in blocks]); BH_ = pd.concat([b[3] for b in blocks]); NH = pd.concat([b[4] for b in blocks])
    im = ax.imshow(K.values, cmap='PuOr_r', vmin=-0.6, vmax=0.6, aspect='auto')
    for i in range(K.shape[0]):
        for j in range(K.shape[1]):
            mark = '●' if P.values[i, j] < 0.05 else ('○' if P.values[i, j] < 0.1 else '')
            ax.text(j, i, f"{int(BH_.values[i, j])}/{int(NH.values[i, j])}{mark}", ha='center', va='center', fontsize=4.6, color='black' if abs(K.values[i, j]) < 0.4 else 'white')
    ax.set_xticks(range(K.shape[1])); ax.set_xticklabels([CLIN_LABEL[c] for c in K.columns], rotation=45, ha='right', fontsize=5.4, rotation_mode='anchor')
    short = {MAIN_BETA: f'{MAIN_MT} ({MAIN_LV.lower()})', 'absdShannon_ASV': '|Δ Shannon| (ASV)', 'beta_Bray-Curtis_ASV': 'Bray–Curtis (ASV)'}
    ylab = [f"{short.get(mm, mm)} · {RULE_LABEL[r]}" for mm, Kb, *_ in blocks for r in Kb.index]
    ax.set_yticks(range(K.shape[0])); ax.set_yticklabels(ylab, fontsize=5.4); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    n0 = 0
    for mm, Kb, *_ in blocks:
        n0 += len(Kb)
        if n0 < K.shape[0]: ax.axhline(n0 - 0.5, color='white', lw=2.5)
    ax.axvline(3.5, color='white', lw=2); ax.axvline(10.5, color='white', lw=2)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02); cb.set_label("Cohen's κ (large microbial change × large clinical change)", fontsize=5.5); cb.ax.tick_params(labelsize=5)
    return ax

def draw_delta_pcoa(fig, spec, score=MAIN_SCORE, rule=MAIN_RULE):
    """E: PCoA of the Δ-profiles (Euclidean distance among exercisers' genus Δ CLR vectors) coloured by responder status, with
    centroids and the PERMANOVA R² / P (responders vs other exercisers) and the Mantel test of clinical-vs-microbial change distances."""
    ax = fig.add_subplot(spec); st = _status(score, rule); co, expl = pcoa(DZG.loc[EX, EX], 3); r = RT[(RT.score == score) & (RT.rule == rule)].iloc[0]; mt = MT[(MT.set == 'exercisers') & (MT.level == 'Genus')].iloc[0]
    for s in ['low', 'high']:
        m = st.loc[EX] == s; pts = co.loc[EX[m.values]]
        for sid in pts.index: ax.scatter(pts.loc[sid, 'PCo1'], pts.loc[sid, 'PCo2'], s=14, color=RESP_COL[s], marker=MARK[grp[sid]], alpha=0.85, lw=0, zorder=3)
        c = pts[['PCo1', 'PCo2']].mean(); ax.scatter(c.PCo1, c.PCo2, s=70, marker='X', color=RESP_COL[s], edgecolor='black', lw=0.6, zorder=4)
        for sid in pts.index: ax.plot([c.PCo1, pts.loc[sid, 'PCo1']], [c.PCo2, pts.loc[sid, 'PCo2']], color=RESP_COL[s], lw=0.4, alpha=0.5, zorder=2)
    ax.set_xlabel(f'PCo1 of Δ-profiles ({expl[0] * 100:.0f}%)', fontsize=6); ax.set_ylabel(f'PCo2 ({expl[1] * 100:.0f}%)', fontsize=6)
    ax.text(0.02, 0.98, f"PERMANOVA responders vs other exercisers:\nR² = {r.permanova_dCLR_R2:.2f}, {fmt_p(r.permanova_dCLR_P)}\nMantel (clinical vs microbial Δ-distances):\nρ = {mt.mantel_rho:.2f}, {fmt_p(mt.P)}", transform=ax.transAxes, fontsize=5.2, va='top')
    h = [matplotlib.lines.Line2D([], [], marker='o', color=RESP_COL[s], ls='none', ms=4, label=l) for s, l in [('high', f'Responders (n = {int(r.n_high)})'), ('low', f'Other exercisers (n = {int(r.n_low)})')]]
    ax.legend(handles=h, fontsize=5.2, loc='lower right', frameon=False, handletextpad=0.3); ax.spines[['top', 'right']].set_visible(False); return ax

def draw_responder_taxa(fig, spec, score=MAIN_SCORE, rule=MAIN_RULE, n=10):
    """F: species whose Δ CLR differed most between responders and other exercisers (Mann–Whitney), with the control-arm change for reference."""
    ax = fig.add_subplot(spec); T = RTX[(RTX.score == score) & (RTX.rule == rule)].sort_values('P').head(n); y = np.arange(len(T))[::-1]
    ax.axvline(0, color='black', lw=0.5)
    ax.scatter(T.dCLR_control, y + 0.22, s=12, color=COL['Control'], marker='o', zorder=3, label='Control'); ax.scatter(T.dCLR_low, y, s=12, color=RESP_COL['low'], marker='D', zorder=3, label='Other exercisers')
    ax.scatter(T.dCLR_high, y - 0.22, s=12, color=RESP_COL['high'], marker='D', zorder=3, label='Responders')
    for yi, (_, rr) in zip(y, T.iterrows()): ax.text(1.01, yi, f"{fmt_p(rr.P)}{'*' if rr.q < 0.1 else ''}", transform=ax.get_yaxis_transform(), fontsize=5, va='center')
    taxon_ticklabels(ax, y, list(T.taxon), fontsize=5.6); ax.set_xlabel('Mean Δ CLR (week 12 − baseline)', fontsize=6)
    ax.legend(fontsize=5, loc='lower right', frameon=False, handletextpad=0.3); ax.spines[['top', 'right']].set_visible(False); ax.set_ylim(-0.7, len(T) - 0.3); return ax

def draw_definition_scan(fig, spec, value='permanova_P', title='Responders vs other exercisers: PERMANOVA on genus Δ-profiles', cmap='Purples', rules=('median', 'tertile', 'quartile')):
    """A: for every responder definition (rows: single markers, small combinations, composite scores) and every set x rule (columns),
    −log10 P of the chosen read-out (PERMANOVA on Δ-profiles = direction; or Mann–Whitney on the Aitchison distance = magnitude);
    cell text = number of responders; ○ P < 0.1, ● P < 0.05; blank = imbalanced split."""
    ax = fig.add_subplot(spec); defs = [f'd_{v}' for v in SINGLE] + [f'combo_{k}' for k in COMBO] + COMPOSITE; cols = [(st, r) for st in SETS2 for r in rules]
    Z = np.full((len(defs), len(cols)), np.nan); txt = np.full(Z.shape, '', dtype=object)
    for i, d in enumerate(defs):
        for j, (st, r) in enumerate(cols):
            t = SCAN[(SCAN.set == st) & (SCAN.definition == d) & (SCAN.rule == r)]
            if len(t) and t.balanced.iloc[0]:
                p = t[value].iloc[0]; Z[i, j] = -np.log10(p); txt[i, j] = f"{int(t.n_high.iloc[0])}" + ('●' if p < 0.05 else ('○' if p < 0.1 else ''))
    im = ax.imshow(Z, cmap=cmap, vmin=0, vmax=2.5, aspect='auto')
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]): ax.text(j, i, txt[i, j], ha='center', va='center', fontsize=4.6, color='white' if (not np.isnan(Z[i, j]) and Z[i, j] > 1.5) else 'black')
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([RULE_LABEL[r].replace('Upper ', '') for st, r in cols], fontsize=5, rotation=45, ha='right', rotation_mode='anchor')
    for k, st in enumerate(SETS2): ax.text(k * len(rules) + (len(rules) - 1) / 2, -0.9, {'exercisers': 'All exercisers (28)', 'MICT': 'MICT (15)', 'HIIT': 'HIIT (13)'}[st], ha='center', va='bottom', fontsize=5.6, fontweight='bold')
    ax.set_yticks(range(len(defs))); ax.set_yticklabels([DEF_LABEL[d] for d in defs], fontsize=5.4); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    for j in range(len(rules), len(cols), len(rules)): ax.axvline(j - 0.5, color='white', lw=2.5)
    for k in (len(SINGLE), len(SINGLE) + len(COMBO)): ax.axhline(k - 0.5, color='white', lw=2.5)
    ax.set_title(title, fontsize=6, pad=10)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label('−log10 P', fontsize=5.5); cb.ax.tick_params(labelsize=5); return ax

def draw_weight_scatter(fig, spec, measure=MAIN_BETA, var='Weight'):
    """C: change in body weight against the within-participant microbial distance, every participant (controls grey);
    Spearman ρ among exercisers, within each modality and in controls."""
    ax = fig.add_subplot(spec); x_all = delta[var]; lo = np.percentile(x_all, 2.5) if var == 'Weight' else x_all.min(); lo = max(lo, -8) if var == 'Weight' else lo
    for g in GROUPS:
        sub = ids[grp == g]; x = delta.loc[sub, var].clip(lower=lo); clipped = delta.loc[sub, var] < lo
        ax.scatter(x[~clipped], M.loc[sub, measure][~clipped], s=16, color=COL[g], marker=MARK[g], alpha=0.85, lw=0, label=g, zorder=3)
        ax.scatter(x[clipped], M.loc[sub, measure][clipped], s=22, facecolor='none', edgecolor=COL[g], marker=MARK[g], lw=0.8, zorder=3)
        for sid in sub[clipped.values]: ax.annotate(f"{delta.loc[sid, var]:.1f}", (lo, M.loc[sid, measure]), xytext=(3, 3), textcoords='offset points', fontsize=4.5, color=COL[g])
    txt = []
    for lab, sub in [('exercisers', EX), ('MICT', ids[grp == 'MICT']), ('HIIT', ids[grp == 'HIIT']), ('controls', CT)]:
        r_, p_ = stats.spearmanr(delta.loc[sub, var], M.loc[sub, measure]); txt.append(f"{lab}: ρ = {r_:+.2f}, {fmt_p(p_)}")
    ax.text(0.02, 0.98, '\n'.join(txt), transform=ax.transAxes, fontsize=5.2, va='top')
    ax.set_xlabel(f'Δ {LABEL.get(var, var).lower()} ({dic.set_index("Variable").Unit[var]}), week 12 − baseline', fontsize=6); ax.set_ylabel(MICRO_LABEL.get(measure, measure) + '\nbaseline → week 12', fontsize=6)
    ax.legend(fontsize=5.2, loc='lower right', frameon=False, handletextpad=0.3); ax.spines[['top', 'right']].set_visible(False); return ax

if __name__ == '__main__' and '--no-figs' not in sys.argv:
    fig = new_fig(120, 100); draw_definition_scan(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig6A_responder_definition_scan_direction')
    fig = new_fig(120, 100); draw_definition_scan(fig, fig.add_gridspec(1, 1)[0], value='dist_P', title='Responders vs other exercisers: within-participant Aitchison distance (Mann–Whitney)', cmap='Oranges'); save_panel(fig, 'Fig6A_alt_responder_definition_scan_magnitude')
    fig = new_fig(90, 40); draw_score_distribution(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig6_alt_response_score_thresholds_GRS')
    fig = new_fig(90, 40); draw_score_distribution(fig, fig.add_gridspec(1, 1)[0], score='CRS'); save_panel(fig, 'Fig6_alt_response_score_thresholds_CRS')
    for sc, nm in [('GRS', 'GRS'), ('CRS', 'CRS'), ('d_Weight', 'weight_loss'), ('d_BMI', 'BMI_loss'), ('d_SBP', 'SBP'), ('d_Glucose', 'glucose')]:
        fig = new_fig(48, 48); draw_change_by_status(fig, fig.add_gridspec(1, 1)[0], MAIN_BETA, score=sc); save_panel(fig, f'Fig6B_Aitchison_genus_distance_by_{nm}_responders')
    for mm, nm in [('beta_Bray-Curtis_ASV', 'BrayCurtis_ASV_distance'), ('dShannon_ASV', 'dShannon_ASV'), ('dM4', 'dModule_M4'), ('dM2', 'dModule_M2')]:
        fig = new_fig(48, 48); draw_change_by_status(fig, fig.add_gridspec(1, 1)[0], mm, score='d_Weight'); save_panel(fig, f'Fig6B_alt_{nm}_by_weight_loss_responders')
    fig = new_fig(60, 55); draw_weight_scatter(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig6C_weight_change_vs_Aitchison_distance')
    fig = new_fig(60, 55); draw_weight_scatter(fig, fig.add_gridspec(1, 1)[0], var='BMI'); save_panel(fig, 'Fig6C_alt_BMI_change_vs_Aitchison_distance')
    fig = new_fig(60, 55); draw_weight_scatter(fig, fig.add_gridspec(1, 1)[0], measure='beta_robust Aitchison_Species'); save_panel(fig, 'Fig6C_alt_weight_change_vs_robustAitchison_species')
    fig = new_fig(60, 55); draw_weight_scatter(fig, fig.add_gridspec(1, 1)[0], measure='dM2'); save_panel(fig, 'Fig6C_alt_weight_change_vs_module_M2')
    fig = new_fig(130, 62); draw_concordance_heatmap(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig6E_concordance_spearman_exercisers')
    fig = new_fig(130, 62); draw_concordance_heatmap(fig, fig.add_gridspec(1, 1)[0], sset='all'); save_panel(fig, 'Fig6E_alt_concordance_spearman_all')
    fig = new_fig(130, 62); draw_contingency_heatmap(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig6F_contingency_kappa')
    fig = new_fig(130, 62); draw_contingency_heatmap(fig, fig.add_gridspec(1, 1)[0], sset='all'); save_panel(fig, 'Fig6F_alt_contingency_kappa_all')
    fig = new_fig(85, 60); draw_responder_taxa(fig, fig.add_gridspec(1, 1)[0], score='d_Weight'); save_panel(fig, 'Fig6D_responder_taxa_weight_loss_tertile')
    fig = new_fig(85, 60); draw_responder_taxa(fig, fig.add_gridspec(1, 1)[0], score='GRS'); save_panel(fig, 'Fig6D_alt_responder_taxa_GRS_tertile')
    fig = new_fig(85, 60); draw_responder_taxa(fig, fig.add_gridspec(1, 1)[0], score='CRS'); save_panel(fig, 'Fig6D_alt_responder_taxa_CRS_tertile')
    fig = new_fig(70, 60); draw_delta_pcoa(fig, fig.add_gridspec(1, 1)[0], score='d_Weight'); save_panel(fig, 'Fig6_alt_delta_profile_PCoA_weight_loss_responders')
    fig = new_fig(70, 60); draw_delta_pcoa(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig6_alt_delta_profile_PCoA_GRS_responders')
    print('Figure 6 panels written')
