"""p103_ko_functional_categories.py — which functions carry the KO / EC differences between each exercise arm and the controls (PI 2026-11-12).

1  Categories     The KO -> functional category rules of the TNT manuscript (Fig. 2A-B) are read from that project's script
                  (04_input/tnt_ko_categories/TNT_02_KO_analysis_v2.R, the `rules` table: 19 categories in 5 upper categories) and applied to
                  the KEGG entries of the 3,157 tested KOs (p102).  Scores, thresholds and the duplicate rule are those of the script; the
                  result is checked against the frozen TNT table for the KOs the two studies share.  EC numbers inherit the categories of
                  the tested KOs that carry them.
2  Four statistics per KO / EC and contrast: the difference at baseline, at week 12 and of the change (two-sample t), and the baseline-adjusted
                  ANCOVA of p97 (week 12 ~ baseline + arm; asserted equal to p97).  A baseline difference precedes the intervention and can
                  only be chance; it is the reference for reading the others
                  (ANCOVA estimate = difference of the changes + (1 - slope) x baseline difference).
3  Two nulls      (a) competitive, as TNT Fig. 2B: mean ECDF of the member P values over eight thresholds against 10,000 random sets of the
                      same size drawn from the annotated rows -> 'robust perturbation score' Z and its empirical P;
                  (b) randomisation: the arm labels of the 43 women are permuted 2,000 times and every feature is tested again.  PICRUSt2 KOs
                      are copies of the same taxa and are strongly correlated, so the number of nominal hits and a category score vary far
                      more between permutations than independent features would; (b) gives the P value that respects this.  It is reported
                      for the number of features with P < 0.05 / 0.01, for every category score, and for the mean t of a category (direction).
4  Modules        KEGG modules with >= 4 tested KOs: mean t and score with the randomisation P; the summed CPM of a category / module
                  tested like one feature, with the baseline difference and the within-arm changes.
Outputs 05_output/103_*.tsv and _ko103.pkl (drawn by p104)."""
import json, pickle, re, sys
from p00_setup import *
from scipy.stats import wilcoxon, mannwhitneyu

N_PERM, N_RANDOM_SETS, SEED = 2000, 10000, 123
THRESHOLDS = np.array([0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50]); CONTRASTS = ['Ex_vs_C', 'MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']
KDIR = f'{IN}/kegg'; TNT = f'{IN}/tnt_ko_categories'
P97 = pickle.load(open(f'{OUT}/_picrust97.pkl', 'rb')); LOGS, ids, grp, B, A = P97['LOGS'], P97['ids'], np.asarray(P97['grp']), P97['B'], P97['A']
LEVELS = ['KO', 'EC', 'pathway']          # v8: the MetaCyc pathways go through the same four statistics
TESTS = {lv: pd.read_csv(f'{OUT}/97_tests_{lv}.tsv', sep='\t') for lv in LEVELS}
ENT = json.load(open(f'{KDIR}/ko_entries.json', encoding='utf-8'))

# ------------------------------------------------------------------ 1. the TNT rules, read from the R script
def r_tokens(block):
    """string literals (R escapes decoded: \\\\ -> backslash, \\b -> backspace, as R reads them) and integers of an R tribble body, in order."""
    toks, i = [], 0
    while i < len(block):
        ch = block[i]
        if ch == '#': i = block.index('\n', i); continue
        if ch == '"':
            j, buf = i + 1, []
            while block[j] != '"':
                if block[j] == '\\': buf.append({'\\': '\\', 'b': '\x08', 'n': '\n', 't': '\t', '"': '"'}.get(block[j + 1], block[j + 1])); j += 2
                else: buf.append(block[j]); j += 1
            toks.append(''.join(buf)); i = j + 1; continue
        m = re.match(r'\d+', block[i:])
        if m and not (block[i - 1].isalnum() or block[i - 1] in '~_'): toks.append(int(m.group())); i += m.end(); continue
        i += 1
    return toks
src = open(f'{TNT}/TNT_02_KO_analysis_v2.R', encoding='utf-8').read(); blk = src[src.index('rules <- tribble('):src.index('# Score matrix')]
tok = r_tokens(blk[blk.index('~guard_penalty,') + len('~guard_penalty,'):]); assert len(tok) % 9 == 0, len(tok)
RULES = [dict(zip(['category', 'ko_rx', 'pathway_rx', 'brite_rx', 'brite_hier_rx', 'strong_rx', 'medium_rx', 'guard_rx', 'guard_penalty'], tok[i:i + 9])) for i in range(0, len(tok), 9)]
assert len(RULES) == 19 and all(isinstance(r['guard_penalty'], int) for r in RULES), [r['category'] for r in RULES]
RX = {(k, r[k]): re.compile(r[k], re.I) for r in RULES for k in r if k.endswith('_rx') and r[k]}
def hit(text, key, rule): rx = rule[key]; return int(bool(rx) and RX[(key, rx)].search(text or '') is not None)
UPPER = {**{c: 'Ecological interaction' for c in ['Xenobiotic metabolism/AMR', 'Antimicrobial peptide', 'Motility/adhesion', 'Quorum sensing/biofilm/colonization', 'Virulence/Secretion systems']},
         **{c: 'Biomolecule metabolism' for c in ['Amino acid', 'Carbohydrate/glycan', 'Cofactor/vitamin', 'Nucleotide', 'Lipid']},
         **{c: 'Energy metabolism' for c in ['Energy', 'Energy-coupled ion transport', 'Fiber fermentation and SCFA']},
         **{c: 'Information processing' for c in ['Transcription/Translation/RNA processing', 'DNA replication/repair']},
         **{c: 'Cellular processes' for c in ['Ion and metal homeostasis', 'Cell envelope/structure/stress response', 'Signal transduction/regulation', 'General transport']}}
CAT_ORDER = ['Quorum sensing/biofilm/colonization', 'Motility/adhesion', 'Xenobiotic metabolism/AMR', 'Virulence/Secretion systems', 'Antimicrobial peptide', 'Amino acid', 'Carbohydrate/glycan',
             'Nucleotide', 'Cofactor/vitamin', 'Lipid', 'Energy', 'Fiber fermentation and SCFA', 'Energy-coupled ion transport', 'Transcription/Translation/RNA processing', 'DNA replication/repair',
             'Signal transduction/regulation', 'General transport', 'Cell envelope/structure/stress response', 'Ion and metal homeostasis']          # the order of TNT Fig. 2A
UP_ORDER = ['Ecological interaction', 'Biomolecule metabolism', 'Energy metabolism', 'Information processing', 'Cellular processes']
def classify(ko):
    e = ENT.get(ko, {}); ok = e.get('fetch_status') == 'ok'
    name, de, pw, md, br = (e.get(k, '') for k in ['name', 'definition', 'pathway_text', 'module_text', 'brite_text'])
    search = '|'.join([name, de, pw, md, br]).lower(); primary = '|'.join([name, de]).lower(); brl = br.lower(); sc = []
    for r in RULES:
        s = (12 * hit(ko, 'ko_rx', r) + 8 * hit(pw, 'pathway_rx', r) + 7 * hit(md, 'pathway_rx', r) + 8 * hit(br, 'brite_rx', r) + 4 * hit(brl, 'brite_hier_rx', r)
             + 7 * hit(primary, 'strong_rx', r) + 3 * hit(search, 'strong_rx', r) + 1 * hit(search, 'medium_rx', r))
        sc.append(max(s - r['guard_penalty'], 0) if hit(search, 'guard_rx', r) else s)
    o = np.argsort(-np.array(sc), kind='stable'); top, sec = int(sc[o[0]]), int(sc[o[1]]); mg = top - sec; tc, sc2 = RULES[o[0]]['category'], RULES[o[1]]['category']
    if not ok: conf = 'none'
    elif top < 10: conf = 'low_or_none'
    elif top >= 24 and mg >= 3: conf = 'high'
    elif top >= 14 and mg >= 3: conf = 'medium'
    elif top >= 24 and sec >= 24: conf = 'duplicate_high'
    elif top >= 14 and sec >= 14: conf = 'duplicate_med'
    else: conf = 'ambiguous'
    return dict(KO=ko, name=name, symbol=e.get('symbol', ''), top_category=tc, top_score=top, second_category=sc2, second_score=sec, score_margin=mg, confidence=conf)
KOS = list(TESTS['KO'].feature); AUTO = pd.DataFrame([classify(k) for k in KOS])
keep = AUTO[AUTO.confidence.isin(['high', 'medium'])].assign(assigned_category=lambda d: d.top_category)
dup = AUTO[AUTO.confidence.isin(['duplicate_high', 'duplicate_med'])]
ASSIGN = pd.concat([keep, dup.assign(assigned_category=dup.top_category), dup.assign(assigned_category=dup.second_category)], ignore_index=True)
ASSIGN['upper_category'] = ASSIGN.assigned_category.map(UPPER); ASSIGN['order'] = ASSIGN.assigned_category.map({c: i for i, c in enumerate(CAT_ORDER)})
ASSIGN = ASSIGN.sort_values(['order', 'KO']).reset_index(drop=True)
AUTO.to_csv(f'{OUT}/103_ko_rule_scores.tsv', sep='\t', index=False)
print('tested KOs', len(KOS), '| confidence', AUTO.confidence.value_counts().to_dict()); print('assignment rows', len(ASSIGN), 'unique KOs', ASSIGN.KO.nunique())
# check against the frozen TNT table
FZ = pd.read_csv(f'{TNT}/TNT_ko_functional_categories.csv'); fz = FZ.groupby('KO').assigned_category.apply(frozenset); mine = ASSIGN.groupby('KO').assigned_category.apply(frozenset)
common = sorted(set(fz.index) & set(KOS)); same = sum(1 for k in common if k in mine.index and mine[k] == fz[k]); notin = sum(1 for k in common if k not in mine.index)
extra = sorted(set(mine.index) & (set(KOS) - set(fz.index)))
CONC = pd.DataFrame([dict(KOs_in_TNT_table=FZ.KO.nunique(), KOs_tested_here=len(KOS), shared=len(common), identical_assignment=same, share_identical=same / len(common), shared_not_assigned_here=notin,
                          assigned_here_not_in_TNT_table=len(extra))]); CONC.to_csv(f'{OUT}/103_tnt_concordance.tsv', sep='\t', index=False); print(CONC.to_string(index=False))
diff = [(k, sorted(fz[k]), sorted(mine[k]) if k in mine.index else None) for k in common if not (k in mine.index and mine[k] == fz[k])]; print('first differences', diff[:8])

# ------------------------------------------------------------------ 2. feature-wise statistics for all features at once: ANCOVA and the three plain comparisons
ARMSEL = {'Ex_vs_C': (lambda l: l != 'Control', lambda l: l == 'Control'), 'MICT_vs_C': (lambda l: l == 'MICT', lambda l: l == 'Control'),
          'HIIT_vs_C': (lambda l: l == 'HIIT', lambda l: l == 'Control'), 'HIIT_vs_MICT': (lambda l: l == 'HIIT', lambda l: l == 'MICT')}
def ancova_batch(Y, X, lab):
    """Y, X: women x features (week 12, baseline).  {contrast: (t, df)} of week 12 ~ baseline + arm under the arm labels `lab`."""
    n, F = Y.shape; out = {}
    def fit(G):
        p = 2 + G.shape[1]; Dm = np.empty((F, n, p)); Dm[:, :, 0] = 1.0; Dm[:, :, 1] = X.T; Dm[:, :, 2:] = G[None]
        XtX = Dm.transpose(0, 2, 1) @ Dm; inv = np.linalg.inv(XtX); be = (inv @ (Dm.transpose(0, 2, 1) @ Y.T[:, :, None]))[:, :, 0]
        res = Y.T - (Dm @ be[:, :, None])[:, :, 0]; s2 = (res ** 2).sum(1) / (n - p); return be, inv, s2, n - p
    be, inv, s2, df = fit(np.column_stack([lab == 'MICT', lab == 'HIIT']).astype(float))
    out['MICT_vs_C'] = (be[:, 2] / np.sqrt(s2 * inv[:, 2, 2]), df); out['HIIT_vs_C'] = (be[:, 3] / np.sqrt(s2 * inv[:, 3, 3]), df)
    out['HIIT_vs_MICT'] = ((be[:, 3] - be[:, 2]) / np.sqrt(s2 * (inv[:, 2, 2] + inv[:, 3, 3] - 2 * inv[:, 2, 3])), df)
    be, inv, s2, df2 = fit((lab != 'Control').astype(float)[:, None]); out['Ex_vs_C'] = (be[:, 2] / np.sqrt(s2 * inv[:, 2, 2]), df2); return out
def two_sample(M, lab):
    """pooled-variance t of the columns of M between the arms of each contrast: {contrast: (t, df, difference of means)}."""
    out = {}
    for c, (fx, fy) in ARMSEL.items():
        u, v = M[fx(lab)], M[fy(lab)]; n1, n2 = len(u), len(v); sp = np.sqrt(((n1 - 1) * u.var(0, ddof=1) + (n2 - 1) * v.var(0, ddof=1)) / (n1 + n2 - 2))
        with np.errstate(divide='ignore', invalid='ignore'): out[c] = (np.nan_to_num((u.mean(0) - v.mean(0)) / (sp * np.sqrt(1 / n1 + 1 / n2))), n1 + n2 - 2, u.mean(0) - v.mean(0))
    return out
def p_of(t, df): return 2 * stats.t.sf(np.abs(t), df)
def omnibus_p(Y, X, lab):
    """P of the 2-df F test 'any difference among the three arms' in week 12 ~ baseline + arm, for every feature."""
    n, F = Y.shape
    def rss(G):
        p = 2 + (0 if G is None else G.shape[1]); Dm = np.empty((F, n, p)); Dm[:, :, 0] = 1.0; Dm[:, :, 1] = X.T
        if G is not None: Dm[:, :, 2:] = G[None]
        be = np.linalg.solve(Dm.transpose(0, 2, 1) @ Dm, Dm.transpose(0, 2, 1) @ Y.T[:, :, None]); return ((Y.T - (Dm @ be)[:, :, 0]) ** 2).sum(1), p
    r0, p0 = rss(None); r1, p1 = rss(np.column_stack([lab == 'MICT', lab == 'HIIT']).astype(float))
    with np.errstate(divide='ignore', invalid='ignore'): Fs = np.nan_to_num(((r0 - r1) / (p1 - p0)) / (r1 / (n - p1)))
    return stats.f.sf(Fs, p1 - p0, n - p1)
P_OMNI, PN_OMNI = {}, {}
STATS = ['baseline', 'week 12', 'change', 'ANCOVA']          # baseline differences can only be chance (they precede the intervention): the reference for the others
DATA, OBS, NULL, DIFF = {}, {}, {}, {}
rng = np.random.default_rng(SEED); PERMS = [rng.permutation(len(grp)) for _ in range(N_PERM)]
def all_stats(Y, X, lab):
    r = {'ANCOVA': ancova_batch(Y, X, lab)}
    for name, M in [('baseline', X), ('week 12', Y), ('change', Y - X)]: r[name] = two_sample(M, lab)
    return r
for lv in LEVELS:
    L = LOGS[lv]; Y, X = L[A].T.values, L[B].T.values; DATA[lv] = (Y, X, list(L.index)); R = all_stats(Y, X, grp); Tt = TESTS[lv].set_index('feature').loc[L.index]
    for c in CONTRASTS:
        assert np.allclose(R['ANCOVA'][c][0], Tt[f't_{c}'].values, atol=1e-6) and np.allclose(p_of(*R['ANCOVA'][c][:2]), Tt[f'P_{c}'].values, atol=1e-8), (lv, c)
        assert np.allclose(p_of(*R['change'][c][:2]), Tt[f'PdD_{c}'].values, atol=1e-8), (lv, c)
    OBS[lv] = {s: {c: R[s][c][:2] for c in CONTRASTS} for s in STATS}; DIFF[lv] = {s: {c: R[s][c][2] for c in CONTRASTS} for s in STATS if s != 'ANCOVA'}
    NULL[lv] = {s: {c: np.empty((N_PERM, Y.shape[1]), np.float32) for c in CONTRASTS} for s in STATS}
    P_OMNI[lv] = omnibus_p(Y, X, grp); PN_OMNI[lv] = np.empty((N_PERM, Y.shape[1]), np.float32)
    for k, pm in enumerate(PERMS):
        Rk = all_stats(Y, X, grp[pm]); PN_OMNI[lv][k] = omnibus_p(Y, X, grp[pm])
        for s in STATS:
            for c in CONTRASTS: NULL[lv][s][c][k] = Rk[s][c][0]
    print(lv, 'randomisation null done'); sys.stdout.flush()

# ------------------------------------------------------------------ 3. numbers of nominal features against the randomisation null, for the four statistics
rows, CNULL = [], {}
for lv in LEVELS:
    F = len(DATA[lv][2])
    for s in STATS:
        for c in CONTRASTS:
            t, df = OBS[lv][s][c]; p = p_of(t, df); pn = p_of(NULL[lv][s][c], df)
            for a in [0.05, 0.01]:
                k = int((p < a).sum()); kn = (pn < a).sum(1); CNULL[(lv, s, c, a)] = kn
                rows.append(dict(level=lv, statistic=s, contrast=c, alpha=a, features=F, observed=k, up=int(((p < a) & (t > 0)).sum()), down=int(((p < a) & (t < 0)).sum()), expected_independent=a * F,
                                 null_median=float(np.median(kn)), null_q025=float(np.quantile(kn, 0.025)), null_q975=float(np.quantile(kn, 0.975)), P_randomisation=(1 + int((kn >= k).sum())) / (N_PERM + 1)))
for lv in LEVELS:                                     # the omnibus test: any difference among the three arms
    for a in [0.05, 0.01]:
        k = int((P_OMNI[lv] < a).sum()); kn = (PN_OMNI[lv] < a).sum(1); CNULL[(lv, 'ANCOVA', 'three_arms', a)] = kn
        rows.append(dict(level=lv, statistic='ANCOVA', contrast='three_arms', alpha=a, features=len(DATA[lv][2]), observed=k, up=np.nan, down=np.nan, expected_independent=a * len(DATA[lv][2]),
                         null_median=float(np.median(kn)), null_q025=float(np.quantile(kn, 0.025)), null_q975=float(np.quantile(kn, 0.975)), P_randomisation=(1 + int((kn >= k).sum())) / (N_PERM + 1)))
GC = pd.DataFrame(rows); write_table(GC, '103_global_counts'); print(GC[GC.alpha == 0.05].round(4).to_string(index=False)); sys.stdout.flush()
# how the ANCOVA estimate relates to the baseline difference and to the difference of the changes
rows = []
for lv in LEVELS:
    Y, X, feats = DATA[lv]; Tt = TESTS[lv].set_index('feature').loc[feats]; slope = np.array([np.polyfit(X[:, j], Y[:, j], 1)[0] for j in range(X.shape[1])])
    for c in CONTRASTS:
        est = Tt[f'est_{c}'].values; bd, dd = DIFF[lv]['baseline'][c], DIFF[lv]['change'][c]; sig = Tt[f'P_{c}'].values < 0.05
        rows.append(dict(level=lv, contrast=c, median_slope_week12_on_baseline=float(np.median(slope)), r_ANCOVA_vs_baseline_difference=float(np.corrcoef(est, bd)[0, 1]), r_ANCOVA_vs_change_difference=float(np.corrcoef(est, dd)[0, 1]),
                         r_baseline_vs_change_difference=float(np.corrcoef(bd, dd)[0, 1]), nominal_ANCOVA=int(sig.sum()), nominal_same_sign_as_baseline_difference=float((np.sign(est[sig]) == np.sign(bd[sig])).mean()),
                         nominal_also_nominal_at_baseline=int((sig & (p_of(*OBS[lv]['baseline'][c]) < 0.05)).sum()), nominal_also_nominal_in_change=int((sig & (p_of(*OBS[lv]['change'][c]) < 0.05)).sum())))
DEC = pd.DataFrame(rows); write_table(DEC, '103_ancova_decomposition'); print(DEC.round(3).to_string(index=False))

# ------------------------------------------------------------------ 3b. features that hold under both ways of taking the baseline into account (v8, PI 2026-11-18)
# 'consistent' = nominal P < 0.05 under ANCOVA AND for the change scores, same direction;  'consistent and balanced' = in addition no nominal difference at baseline.
rows, feat_rows = [], []
for lv in LEVELS:
    feats = DATA[lv][2]; Tt = TESTS[lv].set_index('feature').loc[feats]
    for c in CONTRASTS:
        (ta, dfa), (tc, dfc), (tb, dfb) = OBS[lv]['ANCOVA'][c], OBS[lv]['change'][c], OBS[lv]['baseline'][c]
        def joint(ta_, tc_, tb_):
            both_ = (p_of(ta_, dfa) < 0.05) & (p_of(tc_, dfc) < 0.05) & (np.sign(ta_) == np.sign(tc_)); return both_, both_ & (p_of(tb_, dfb) >= 0.05)
        o1, o2 = joint(ta, tc, tb); n1, n2 = joint(NULL[lv]['ANCOVA'][c], NULL[lv]['change'][c], NULL[lv]['baseline'][c]); n1, n2 = n1.sum(1), n2.sum(1)
        for name, o, nn in [('consistent', o1, n1), ('consistent and balanced', o2, n2)]:
            rows.append(dict(level=lv, contrast=c, criterion=name, features=len(feats), observed=int(o.sum()), up=int((o & (ta > 0)).sum()), down=int((o & (ta < 0)).sum()), null_median=float(np.median(nn)),
                             null_q975=float(np.quantile(nn, 0.975)), P_randomisation=(1 + int((nn >= o.sum()).sum())) / (N_PERM + 1), ancova_nominal=int((p_of(ta, dfa) < 0.05).sum()), min_q_ANCOVA=float(Tt[f'q_{c}'].min())))
        for j in np.where(o1)[0]:
            r = Tt.iloc[j]; feat_rows.append(dict(level=lv, contrast=c, feature=feats[j], description=r.description, mean_cpm=r.mean_cpm, balanced_at_baseline=bool(o2[j]), est_ANCOVA=r[f'est_{c}'], P_ANCOVA=r[f'P_{c}'], q_ANCOVA=r[f'q_{c}'],
                                                  diff_change=r[f'dD_{c}'], P_change=r[f'PdD_{c}'], diff_baseline=DIFF[lv]['baseline'][c][j], P_baseline=p_of(tb, dfb)[j],
                                                  meanD_Control=r.meanD_Control, Pwsr_Control=r.Pwsr_Control, meanD_MICT=r.meanD_MICT, Pwsr_MICT=r.Pwsr_MICT, meanD_HIIT=r.meanD_HIIT, Pwsr_HIIT=r.Pwsr_HIIT))
ROBC = pd.DataFrame(rows); write_table(ROBC, '103_consistent_counts'); ROBF = pd.DataFrame(feat_rows); write_table(ROBF, '103_consistent_features'); print(ROBC.round(3).to_string(index=False)); sys.stdout.flush()
# every feature with all four statistics (for the model-agreement plots)
for lv in LEVELS:
    feats = DATA[lv][2]; A4 = pd.DataFrame({'feature': feats})
    for c in CONTRASTS:
        for s_, tag in [('ANCOVA', 'ancova'), ('change', 'change'), ('baseline', 'baseline'), ('week 12', 'week12')]: A4[f't_{tag}_{c}'] = OBS[lv][s_][c][0]; A4[f'P_{tag}_{c}'] = p_of(*OBS[lv][s_][c])
    A4['P_three_arms'] = P_OMNI[lv]; A4['q_three_arms'] = bh(P_OMNI[lv]); write_table(A4, f'103_four_statistics_{lv}')

# ------------------------------------------------------------------ 4. categories (TNT Fig. 2A-B) with both nulls, for the ANCOVA, the change scores and the baseline
def set_stats(lv, members, label_cols, min_n, stat, seed=SEED):
    """members: DataFrame with columns feature + label_cols (one row per assignment).  Competitive null over the assignment rows (as TNT), randomisation null over labels."""
    feats = DATA[lv][2]; pos = {f: i for i, f in enumerate(feats)}; M = members[members.feature.isin(pos)].copy(); M['j'] = M.feature.map(pos); rs = np.random.default_rng(seed); rows = []
    for c in CONTRASTS:
        t, df = OBS[lv][stat][c]; tn = NULL[lv][stat][c]; p = p_of(t, df); s = (p[:, None] < THRESHOLDS[None]).mean(1); sn = (p_of(tn, df)[:, :, None] < THRESHOLDS[None, None]).mean(2).astype(np.float32)
        bg = s[M.j.values].astype(np.float32); cum = np.cumsum(rs.permuted(np.tile(bg, (N_RANDOM_SETS, 1)), axis=1), axis=1)
        for key, d in M.groupby(label_cols, sort=False):
            j = d.j.values; n = len(j)
            if n < min_n: continue
            sc = float(s[j].mean()); nullc = cum[:, n - 1] / n; nr = sn[:, j].mean(1); mt = float(t[j].mean()); mtn = tn[:, j].mean(1)
            rows.append(dict(statistic=stat, contrast=c, **dict(zip(label_cols, key if isinstance(key, tuple) else (key,))), n=n, n_P05=int((p[j] < 0.05).sum()), up_P05=int(((p[j] < 0.05) & (t[j] > 0)).sum()), down_P05=int(((p[j] < 0.05) & (t[j] < 0)).sum()),
                             score=sc, null_mean_competitive=float(nullc.mean()), Z_competitive=float((sc - nullc.mean()) / nullc.std(ddof=1)), P_competitive=(1 + int((nullc >= sc).sum())) / (N_RANDOM_SETS + 1),
                             null_mean_randomisation=float(nr.mean()), P_randomisation=(1 + int((nr >= sc).sum())) / (N_PERM + 1), mean_t=mt,
                             P_direction=(1 + int((np.abs(mtn - mtn.mean()) >= abs(mt - mtn.mean())).sum())) / (N_PERM + 1)))
    R = pd.DataFrame(rows)
    for col in ['P_competitive', 'P_randomisation', 'P_direction']: R[col.replace('P_', 'q_')] = np.concatenate([bh(d[col].values) for _, d in R.groupby('contrast', sort=False)])
    return R
def both(lv, members, label_cols, min_n): return pd.concat([set_stats(lv, members, label_cols, min_n, s) for s in ['ANCOVA', 'change', 'baseline']], ignore_index=True)
def omni_sets(lv, members, label_cols, min_n, seed=SEED):
    """the same two nulls for the omnibus P (any difference among the three arms); no direction."""
    feats = DATA[lv][2]; pos = {f: i for i, f in enumerate(feats)}; M = members[members.feature.isin(pos)].copy(); M['j'] = M.feature.map(pos); rs = np.random.default_rng(seed); rows = []
    p = P_OMNI[lv]; s = (p[:, None] < THRESHOLDS[None]).mean(1); sn = (PN_OMNI[lv][:, :, None] < THRESHOLDS[None, None]).mean(2).astype(np.float32)
    bg = s[M.j.values].astype(np.float32); cum = np.cumsum(rs.permuted(np.tile(bg, (N_RANDOM_SETS, 1)), axis=1), axis=1)
    for key, d in M.groupby(label_cols, sort=False):
        j = d.j.values; n = len(j)
        if n < min_n: continue
        sc = float(s[j].mean()); nullc = cum[:, n - 1] / n; nr = sn[:, j].mean(1)
        rows.append(dict(statistic='ANCOVA', contrast='three_arms', **dict(zip(label_cols, key if isinstance(key, tuple) else (key,))), n=n, n_P05=int((p[j] < 0.05).sum()), up_P05=np.nan, down_P05=np.nan, score=sc,
                         null_mean_competitive=float(nullc.mean()), Z_competitive=float((sc - nullc.mean()) / nullc.std(ddof=1)), P_competitive=(1 + int((nullc >= sc).sum())) / (N_RANDOM_SETS + 1),
                         null_mean_randomisation=float(nr.mean()), P_randomisation=(1 + int((nr >= sc).sum())) / (N_PERM + 1), mean_t=np.nan, P_direction=np.nan))
    R = pd.DataFrame(rows)
    for col in ['P_competitive', 'P_randomisation']: R[col.replace('P_', 'q_')] = bh(R[col].values)
    R['q_direction'] = np.nan; return R
def cdf_curves(lv, members, col, grid=np.r_[0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0]):
    """share of the members of every category with ANCOVA P below each threshold, per contrast, with the same share over all annotated features (the TNT cumulative curves)."""
    feats = DATA[lv][2]; pos = {f: i for i, f in enumerate(feats)}; M = members[members.feature.isin(pos)].copy(); M['j'] = M.feature.map(pos); rows = []
    for c in CONTRASTS + ['three_arms']:
        p = P_OMNI[lv] if c == 'three_arms' else p_of(*OBS[lv]['ANCOVA'][c]); allj = M.j.unique()
        for g in grid:
            rows.append(dict(contrast=c, category='all annotated', n=len(allj), threshold=g, share=float((p[allj] < g).mean())))
            for key, d in M.groupby(col, sort=False): rows.append(dict(contrast=c, category=key, n=len(d), threshold=g, share=float((p[d.j.values] < g).mean())))
    return pd.DataFrame(rows)
KM = ASSIGN.rename(columns={'KO': 'feature'})[['feature', 'upper_category', 'assigned_category']]
CAT_KO = pd.concat([both('KO', KM, ['upper_category', 'assigned_category'], 15), omni_sets('KO', KM, ['upper_category', 'assigned_category'], 15)], ignore_index=True); write_table(CAT_KO, '103_category_KO')
write_table(cdf_curves('KO', KM, 'assigned_category'), '103_category_curves_KO')
# EC numbers inherit the categories of the tested KOs that carry them
ecs = AUTO.assign(ec=AUTO.name.str.findall(r'(?<=[:\s])(\d+\.\d+\.\d+\.\d+)')).explode('ec').dropna(subset=['ec']); ecs['feature'] = 'EC:' + ecs.ec
EM = ecs[['KO', 'feature']].merge(ASSIGN[['KO', 'upper_category', 'assigned_category']], on='KO')[['feature', 'upper_category', 'assigned_category']].drop_duplicates()
EM = EM[EM.feature.isin(DATA['EC'][2])]; print('EC numbers with a category', EM.feature.nunique(), 'of', len(DATA['EC'][2]))
CAT_EC = pd.concat([both('EC', EM, ['upper_category', 'assigned_category'], 15), omni_sets('EC', EM, ['upper_category', 'assigned_category'], 15)], ignore_index=True); write_table(CAT_EC, '103_category_EC')
write_table(cdf_curves('EC', EM, 'assigned_category'), '103_category_curves_EC')
show = ['statistic', 'contrast', 'assigned_category', 'n', 'n_P05', 'up_P05', 'down_P05', 'Z_competitive', 'P_competitive', 'q_competitive', 'P_randomisation', 'mean_t', 'P_direction']
for s in ['ANCOVA', 'change']:
    for c in ['MICT_vs_C', 'HIIT_vs_C', 'Ex_vs_C']: print(CAT_KO[(CAT_KO.contrast == c) & (CAT_KO.statistic == s)].sort_values('Z_competitive', ascending=False).head(7)[show].round(3).to_string(index=False))
sys.stdout.flush()

# ------------------------------------------------------------------ 5. KEGG modules
ML = pd.read_csv(f'{KDIR}/ko_module_link.tsv', sep='\t', header=None, names=['KO', 'module']); ML['KO'] = ML.KO.str.replace('ko:', ''); ML['module'] = ML.module.str.replace('md:', '')
MN = pd.read_csv(f'{KDIR}/module_list.tsv', sep='\t', header=None, names=['module', 'module_name']).set_index('module').module_name.to_dict()
MM = ML[ML.KO.isin(KOS)].rename(columns={'KO': 'feature'}); MM['module_name'] = MM.module.map(MN)
MOD = both('KO', MM, ['module', 'module_name'], 4); write_table(MOD, '103_modules_KO')
# the EC numbers and orthologs behind every MetaCyc pathway (p112): do they shift like the pathway?
if os.path.exists(f'{OUT}/112_pathway_members.tsv'):
    PMEM = pd.read_csv(f'{OUT}/112_pathway_members.tsv', sep='\t')
    for lv in ['EC', 'KO']: write_table(both(lv, PMEM[(PMEM.level == lv) & PMEM.tested][['pathway', 'feature']].drop_duplicates(), ['pathway'], 3), f'103_pathway_sets_{lv}')
for s in ['ANCOVA', 'change']:
    for c in ['MICT_vs_C', 'HIIT_vs_C', 'Ex_vs_C']: print(MOD[(MOD.contrast == c) & (MOD.statistic == s)].sort_values('P_direction').head(10)[['statistic', 'contrast', 'module', 'module_name', 'n', 'n_P05', 'up_P05', 'down_P05', 'mean_t', 'P_direction', 'q_direction']].round(3).to_string(index=False))

# ------------------------------------------------------------------ 6. summed abundance of a category / module, tested like one feature (with the baseline difference and the within-arm changes)
RAWK = pd.read_csv(f'{IN}/08_picrust2_KO_abundance.tsv', sep='\t', index_col=0); CPM = RAWK / RAWK.sum() * 1e6
def wsr(d):
    try: return float(wilcoxon(d).pvalue)
    except ValueError: return np.nan
def summed(sets):
    rows = []
    for name, kos in sets.items():
        kos = [k for k in kos if k in CPM.index]; v = np.log2(CPM.loc[kos].sum() + 1); a, b = v[A].values, v[B].values; d = a - b; r = dict(set=name, n_KO=len(kos), mean_cpm=float(CPM.loc[kos].sum().mean()))
        for c, (est, se, lo, hi, p) in ancova_contrasts(a, b, grp).items(): r.update({f'est_{c}': est, f'lo_{c}': lo, f'hi_{c}': hi, f'P_{c}': p})
        for arm, m in [('Control', grp == 'Control'), ('MICT', grp == 'MICT'), ('HIIT', grp == 'HIIT')]: r.update({f'base_{arm}': b[m].mean(), f'meanD_{arm}': d[m].mean(), f'medianD_{arm}': np.median(d[m]), f'Pwsr_{arm}': wsr(d[m])})
        for c, (fx, fy) in ARMSEL.items():
            r[f'Pmwu_{c}'] = float(mannwhitneyu(d[fx(grp)], d[fy(grp)]).pvalue); r[f'dD_{c}'] = d[fx(grp)].mean() - d[fy(grp)].mean()
            r[f'baseDiff_{c}'] = b[fx(grp)].mean() - b[fy(grp)].mean(); r[f'Pbase_{c}'] = float(mannwhitneyu(b[fx(grp)], b[fy(grp)]).pvalue)
        rows.append(r)
    return pd.DataFrame(rows)
SUMC = summed({c: list(d.KO) for c, d in ASSIGN.groupby('assigned_category', sort=False)}); write_table(SUMC, '103_category_summed_abundance')
SUMM = summed({m: list(d.feature) for m, d in MM.groupby('module') if len(d) >= 4}); SUMM.insert(1, 'module_name', SUMM.set.map(MN)); write_table(SUMM, '103_module_summed_abundance')

# per-KO table (all tested KOs) with every estimate, and the per-assignment table for the strips (TNT Fig. 2A)
feats = DATA['KO'][2]; PER = TESTS['KO'].set_index('feature').loc[feats][['description', 'mean_cpm'] + [f'{s}_{c}' for c in CONTRASTS for s in ('est', 't', 'P', 'q', 'dD', 'PdD', 'Pmwu')] + [f'{s}_{a}' for a in ('Control', 'MICT', 'HIIT') for s in ('meanD', 'Pwsr')]].copy()
for c in CONTRASTS: PER[f'baseDiff_{c}'] = DIFF['KO']['baseline'][c]; PER[f'Pbase_{c}'] = p_of(*OBS['KO']['baseline'][c]); PER[f'tD_{c}'] = OBS['KO']['change'][c][0]
PER = PER.reset_index().rename(columns={'feature': 'KO'}).merge(AUTO[['KO', 'name', 'symbol', 'top_category', 'confidence']], on='KO', how='left'); write_table(PER, '103_ko_all_estimates')
LONG = ASSIGN[['KO', 'upper_category', 'assigned_category']].merge(PER, on='KO'); write_table(LONG, '103_ko_assignments_long')
pickle.dump(dict(ASSIGN=ASSIGN, AUTO=AUTO, CAT_ORDER=CAT_ORDER, UP_ORDER=UP_ORDER, UPPER=UPPER, MM=MM, MN=MN, EM=EM, counts_null=CNULL), open(f'{OUT}/_ko103.pkl', 'wb'))
print('done')
