"""p97_picrust_contrasts.py — predicted function and taxa under the four contrasts of the paper (PI 2026-11-11).

Question order asked by the PI: (1) control vs all exercisers, (2) control vs MICT and control vs HIIT, (3) MICT vs HIIT for the PICRUSt2
predictions (MetaCyc pathway, EC, KO), and (4) MICT vs HIIT for the taxa.  The tests are those of the Methods ('Taxa' / 'Predicted function'):
  ANCOVA          week-12 ~ baseline + arm  ->  Ex-C (pooled model), MICT-C, HIIT-C, HIIT-MICT; BH across the features of a level, per contrast
  change scores   D = week-12 - baseline per woman: paired Wilcoxon within each arm (control must not move), Mann-Whitney of D between the
                  arms of each contrast, and the difference of the mean D (OLS on D) with its CI
  baseline        Kruskal-Wallis of the three arms at baseline (does a feature start from different levels?)
Scales: PICRUSt2 tables as log2(CPM + 1) with CPM over all features of the table; features with prevalence >= 30 % and mean >= 10 CPM
(304 pathways as in p07/p93; the same rule for EC and KO).  Taxa as CLR (genus, species; the 20 %-prevalence sets of p01).

Added for this request
  omnibus         PERMANOVA of the change profiles (Euclidean distance between the women's D vectors; 9,999 permutations) per level and contrast
  categories      KO / EC -> KEGG BRITE ko00001 (level B, and level C = pathway maps) downloaded 2026-11-11 to 04_input/kegg; MetaCyc pathways ->
                  rule-based classes from the pathway names (RULES below).  Two summaries per category and contrast, as in the TNT manuscript Fig. 2:
                  (i) competitive enrichment: mean empirical CDF of the member P values over eight thresholds against 10,000 size-matched random
                  feature sets; (ii) the summed CPM of the members tested like a single feature (gives the direction).
  propionate      the route features (pathways, KOs, ECs): baseline, within-arm change, between-arm change, ANCOVA; P108-PWY sensitivity grid.
Tables -> 05_output/97_*.tsv.  Figures are drawn by p98."""
import pickle, re, sys
from p00_setup import *
from scipy.stats import wilcoxon, mannwhitneyu, kruskal

RNG_SEED = 42; N_PERM = 9999; N_RANDOM_SETS = 10000
PREV, MIN_CPM = 0.30, 10
CONTRASTS = ['Ex_vs_C', 'MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']
ARMS = {'Ex_vs_C': (('MICT', 'HIIT'), ('Control',)), 'MICT_vs_C': (('MICT',), ('Control',)), 'HIIT_vs_C': (('HIIT',), ('Control',)), 'HIIT_vs_MICT': (('HIIT',), ('MICT',))}
THRESHOLDS = np.array([0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50])

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); subj, sm = D['subj'], D['sm']; ids = list(subj.index); grp = subj.Group.loc[ids].values
B = [sm.index[(sm.SubjectID == i) & (sm.Time == 'Before')][0] for i in ids]; A = [sm.index[(sm.SubjectID == i) & (sm.Time == 'After')][0] for i in ids]
CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb'))

def load(path):
    M = pd.read_csv(path, sep='\t', index_col=0)[list(sm.index)]; cpm = M / M.sum() * 1e6
    keep = ((M > 0).mean(axis=1) >= PREV) & (cpm.mean(axis=1) >= MIN_CPM); return cpm, keep
CPM, KEEP = {}, {}
for lv, f in [('pathway', '07_picrust2_pathway_abundance.tsv'), ('EC', '09_picrust2_EC_abundance.tsv'), ('KO', '08_picrust2_KO_abundance.tsv')]:
    CPM[lv], KEEP[lv] = load(f'{IN}/{f}'); print(lv, 'features', CPM[lv].shape[0], 'retained', int(KEEP[lv].sum()))
DESC = pd.read_csv(f'{IN}/11_metacyc_pathway_descriptions.tsv', sep='\t').set_index('pathway').description.str.replace('&beta;', 'β').str.replace('&alpha;', 'α').to_dict()

# ------------------------------------------------------------------ KEGG BRITE
def read_keg(path):
    rows, a, b, c = [], None, None, None
    for line in open(path, encoding='utf-8'):
        if line.startswith('A'): a = line[1:].strip()
        elif line.startswith('B') and line[1:].strip(): b = line[1:].strip()
        elif line.startswith('C'): c = line[1:].strip()
        elif line.startswith('D'): rows.append((a, b, c, line[1:].strip()))
    return pd.DataFrame(rows, columns=['A', 'B', 'C', 'D'])
K1 = read_keg(f'{IN}/kegg/ko00001.keg'); K1['KO'] = K1.D.str.extract(r'^(K\d{5})'); K1['name'] = K1.D.str.replace(r'^K\d{5}\s+', '', regex=True)
K1['A'] = K1.A.str.replace(r'^\d+\s+', '', regex=True); K1['B'] = K1.B.str.replace(r'^\d+\s+', '', regex=True); K1['C'] = K1.C.str.replace(r'\s*\[.*\]$', '', regex=True)
KONAME = K1.drop_duplicates('KO').set_index('KO').name.to_dict()
BACT_A = ['Metabolism', 'Genetic Information Processing', 'Environmental Information Processing', 'Cellular Processes']       # human-disease / organismal-system maps are not used for a bacterial community
KB = K1[K1.A.isin(BACT_A) & ~K1.B.str.contains('Global and overview|Chemical structure', regex=True)][['KO', 'A', 'B', 'C']].drop_duplicates()
KB.to_csv(f'{OUT}/97_ko_brite_map.tsv', sep='\t', index=False)
ECS = K1.assign(ec=K1.name.str.findall(r'(?<=[:\s])(\d+\.\d+\.\d+\.\d+)')).explode('ec').dropna(subset=['ec'])               # EC numbers named in the KO definitions ('[EC:1.1.1.1 1.1.1.2]'; until 2026-11-12 the first number of a bracket was missed)
EB = ECS[ECS.KO.isin(KB.KO)].merge(KB, on='KO')[['ec', 'A_y', 'B_y', 'C_y']].drop_duplicates(); EB.columns = ['EC', 'A', 'B', 'C']; EB['EC'] = 'EC:' + EB.EC
K2 = read_keg(f'{IN}/kegg/ko01000.keg'); ECCLASS = {}
for a_, b_ in K2[['A', 'B']].drop_duplicates().values: ECCLASS[a_.split('.')[0]] = a_; ECCLASS[b_.split(' ')[0]] = b_
ECNAME = {}
for d_ in open(f'{IN}/kegg/ko01000.keg', encoding='utf-8'):
    m = re.match(r'^D\s+(\d+\.\d+\.\d+\.\d+)\s+(.*)$', d_)
    if m: ECNAME['EC:' + m.group(1)] = m.group(2).strip()

# ------------------------------------------------------------------ MetaCyc classes from the pathway names (first rule that matches)
SCFA = ['PWY-5676', 'CENTFERM-PWY', 'PWY-5677', 'P163-PWY', 'PWY-5022', 'P108-PWY', 'PWY-7013', 'PWY-5088', 'PWY0-42', 'PWY-5747', 'P461-PWY', 'PWY-5100', 'ANAEROFRUCAT-PWY', 'P122-PWY',
        'P124-PWY', 'FERMENTATION-PWY', 'PWY-6588', 'PWY-6590', 'PWY-7003', 'GOLPDLCAT-PWY', 'P125-PWY', 'PWY-6396', 'PWY-6876', 'PWY-7111', 'PWY-5741', 'P162-PWY']
RULES = [
 ('Cell envelope & surface glycans', r'peptidoglycan|lipid iva|kdo|lipopolysaccharide|o-antigen|teichoic|muramoyl|common antigen|colanic|heptose|dtdp-|cmp-|gdp-mannose|udp-n-acetyl|udp-2,3|mycol|polymyxin|muropeptide|n-glycosylation'),
 ('Cofactor & vitamin biosynthesis', r'menaquinol|ubiquinol|phylloquinol|naphthoate|cobalamin|cobinamide|cob\(ii\)yrinate|heme|tetrapyrrole|biotin|oxononanoate|thiamin|thiazole|flavin|folate|nad |pyridoxal|pantothenate|coenzyme|factor 420|pterin|chlorophyll|queuosine|preq0|s-adenosyl-l-methionine|wyosine|chorismate metabolism'),
 ('Nucleotide biosynthesis', r'(purine|pyrimidine|adenosine|guanosine|inosine|ump|aminoimidazole|nucleotide).*biosynthesis|histidine, purine|phosphorylation'),
 ('Nucleoside degradation & salvage', r'purine|pyrimidine|adenosine|guanosine|adenine|inosine|nucleoside|urate|allantoin'),
 ('Aromatic & xenobiotic degradation', r'toluene|catechol|gallate|salicylate|phenylpropanoate|cinnamate|phenylacetate|nitrobenzoate|aminophenol|aromatic compounds|carboxymuconate|androstenedione|octane|acetylene|methylphosphonate|oxopent'),
 ('Amino acid & amine degradation', r'(arginine|histidine|leucine|valine|tyrosine|glutamate|ornithine|threonine|lysine).*(degradation|metabolism|interconversion)|creatinine|taurine|betaine|urea cycle|amine degradation|methionine salvage|5-thio|glutaryl'),
 ('Amino acid & polyamine biosynthesis', r'l-[a-z]+ biosynthesis|amino acid biosynthesis|chorismate|aspartate|serine and glycine|cysteine biosynthesis|methionine biosynthesis|threonine biosynthesis|polyamine|norspermidine|ectoine|glutamine'),
 ('Carbohydrate & sugar-acid degradation', r'(sucrose|lactose|galactose|starch|glycogen|fucose|rhamnose|arabinose|xylose|mannan|chitin|heparin|chondroitin|hexuron|glucuron|galacturon|glucarate|galactarate|fructuronate|inositol|hexitol|glucose|glucosamine|neuraminate|glycerol|glycol|hex-4-eno|sulfolactate|methylglyoxal).*(degradation|metabolism)|ketogluconate|sulfoglycolysis'),
 ('Lipid, fatty acid & isoprenoid biosynthesis', r'fatty acid|palmit|stearate|oleate|vaccenate|gondoate|dodec-5-enoate|phospholipid|diacylglycerol|phosphatidyl|mevalonate|methylerythritol|geranylgeranyl|isopren|archae|methyl ketone|decaprenyl|taxadiene'),
 ('Central carbon & energy metabolism', r'glycolysis|gluconeogenesis|tca|glyoxylate|pentose phosphate|calvin|reductive acetyl|respiration|methanogenesis|nitrate reduction|sulfur oxidation|sulfate reduction|sulfate assimilation|formaldehyde|methanol|photorespiration|glycogen biosynthesis|methylaspartate'),
]
def metacyc_class(pid):
    if pid in SCFA: return 'Fermentation & SCFA metabolism'
    d = DESC.get(pid, pid).lower()
    for name, rx in RULES:
        if re.search(rx, d): return name
    return 'Other'
PCLASS = pd.DataFrame([dict(pathway=p, description=DESC.get(p, p), pathway_class=metacyc_class(p), tested=bool(KEEP['pathway'][p])) for p in CPM['pathway'].index])
PCLASS.to_csv(f'{OUT}/97_metacyc_classes.tsv', sep='\t', index=False); print(PCLASS[PCLASS.tested].pathway_class.value_counts().to_string())

# ------------------------------------------------------------------ feature-wise tests
def wsr(d):
    d = np.asarray(d, float); d = d[np.isfinite(d)]
    if len(d) < 5 or np.allclose(d, 0): return np.nan
    try: return float(wilcoxon(d, zero_method='wilcox').pvalue)
    except ValueError: return np.nan
def mwu(x, y):
    try: return float(mannwhitneyu(x, y, alternative='two-sided').pvalue)
    except ValueError: return np.nan
def dscore(d, g, a, b):
    x, y = d[np.isin(g, a)], d[np.isin(g, b)]; n1, n2 = len(x), len(y); est = x.mean() - y.mean()
    sp = np.sqrt(((n1 - 1) * x.var(ddof=1) + (n2 - 1) * y.var(ddof=1)) / (n1 + n2 - 2)); se = sp * np.sqrt(1 / n1 + 1 / n2); df = n1 + n2 - 2
    p = 2 * stats.t.sf(abs(est / se), df) if se > 0 else np.nan; tc = stats.t.ppf(0.975, df); return est, est - tc * se, est + tc * se, p
def test_feature(a, b, g=grp):
    a, b = np.asarray(a, float), np.asarray(b, float); d = a - b; r = {}
    for c, (est, se, lo, hi, p) in ancova_contrasts(a, b, g).items(): r.update({f'est_{c}': est, f'lo_{c}': lo, f'hi_{c}': hi, f'P_{c}': p, f't_{c}': est / se if se > 0 else 0.0})
    for arm, m in [('Control', g == 'Control'), ('MICT', g == 'MICT'), ('HIIT', g == 'HIIT'), ('Exercise', g != 'Control')]:
        r.update({f'base_median_{arm}': np.median(b[m]), f'meanD_{arm}': d[m].mean(), f'medianD_{arm}': np.median(d[m]), f'Pwsr_{arm}': wsr(d[m])})
    for c, (x, y) in ARMS.items():
        e, lo, hi, p = dscore(d, g, x, y); r.update({f'dD_{c}': e, f'dDlo_{c}': lo, f'dDhi_{c}': hi, f'PdD_{c}': p, f'Pmwu_{c}': mwu(d[np.isin(g, x)], d[np.isin(g, y)])})
    try: r['Pkw_baseline'] = float(kruskal(*[b[g == k] for k in GROUPS]).pvalue)
    except ValueError: r['Pkw_baseline'] = np.nan
    return r
def test_table(Bm, Am):
    """Bm, Am: women x features (same order as ids)."""
    T = pd.DataFrame([test_feature(Am[:, j], Bm[:, j]) for j in range(Bm.shape[1])])
    for c in CONTRASTS:
        T[f'q_{c}'] = bh(T[f'P_{c}'].values); T[f'qmwu_{c}'] = bh(T[f'Pmwu_{c}'].values); T[f'qdD_{c}'] = bh(T[f'PdD_{c}'].values)
    for arm in ['Control', 'MICT', 'HIIT', 'Exercise']: T[f'qwsr_{arm}'] = bh(T[f'Pwsr_{arm}'].values)
    return T
LOGS, TESTS, DELTA = {}, {}, {}
for lv in ['pathway', 'EC', 'KO']:
    L = np.log2(CPM[lv][KEEP[lv]] + 1); LOGS[lv] = L; Bm, Am = L[B].T.values, L[A].T.values
    T = test_table(Bm, Am); T.insert(0, 'feature', L.index); T.insert(1, 'mean_cpm', CPM[lv][KEEP[lv]].mean(axis=1).values)
    T.insert(1, 'description', [DESC.get(f, f) if lv == 'pathway' else KONAME.get(f, '') if lv == 'KO' else ECNAME.get(f, '') for f in L.index])
    TESTS[lv] = T; DELTA[lv] = pd.DataFrame(Am - Bm, index=ids, columns=L.index)
for lv in ['Genus', 'Species']:
    C = D['clr'][lv]; Bm, Am = C.loc[B].values, C.loc[A].values; T = test_table(Bm, Am); T.insert(0, 'feature', C.columns)
    rel = D['rel'][lv]; T.insert(1, 'mean_rel_pct', (100 * rel.reindex(columns=C.columns).mean()).values); T.insert(1, 'description', ''); TESTS[lv] = T
    DELTA[lv] = pd.DataFrame(Am - Bm, index=ids, columns=C.columns)
TESTS['pathway'].insert(2, 'pathway_class', [metacyc_class(p) for p in TESTS['pathway'].feature])
for lv, T in TESTS.items(): T.to_csv(f'{OUT}/97_tests_{lv}.tsv', sep='\t', index=False)

# check against p93 (the published P108 estimate)
r = TESTS['pathway'].set_index('feature').loc['P108-PWY']; print('P108 HIIT-MICT', round(r.est_HIIT_vs_MICT, 4), 'P', round(r.P_HIIT_vs_MICT, 5), 'q', round(r.q_HIIT_vs_MICT, 4))
assert abs(r.est_HIIT_vs_MICT - 0.616890) < 1e-4 and abs(r.q_HIIT_vs_MICT - 0.043887) < 1e-4

# ------------------------------------------------------------------ counts of features per level, contrast and test
rows = []
for lv, T in TESTS.items():
    for c in CONTRASTS:
        rows.append(dict(level=lv, contrast=c, n_features=len(T), expected_P05=round(0.05 * len(T), 1),
                         ancova_P05=int((T[f'P_{c}'] < 0.05).sum()), ancova_q05=int((T[f'q_{c}'] < 0.05).sum()), ancova_q10=int((T[f'q_{c}'] < 0.10).sum()), ancova_min_q=T[f'q_{c}'].min(),
                         mwu_P05=int((T[f'Pmwu_{c}'] < 0.05).sum()), mwu_q05=int((T[f'qmwu_{c}'] < 0.05).sum()), mwu_q10=int((T[f'qmwu_{c}'] < 0.10).sum()), mwu_min_q=T[f'qmwu_{c}'].min(),
                         both_P05=int(((T[f'P_{c}'] < 0.05) & (T[f'Pmwu_{c}'] < 0.05)).sum())))
    for arm in ['Control', 'MICT', 'HIIT', 'Exercise']:
        rows.append(dict(level=lv, contrast=f'within_{arm}', n_features=len(T), expected_P05=round(0.05 * len(T), 1), mwu_P05=int((T[f'Pwsr_{arm}'] < 0.05).sum()), mwu_q05=int((T[f'qwsr_{arm}'] < 0.05).sum()),
                         mwu_q10=int((T[f'qwsr_{arm}'] < 0.10).sum()), mwu_min_q=T[f'qwsr_{arm}'].min()))
S = pd.DataFrame(rows); S.to_csv(f'{OUT}/97_summary_counts.tsv', sep='\t', index=False)
print(S[~S.contrast.str.startswith('within')][['level', 'contrast', 'n_features', 'expected_P05', 'ancova_P05', 'ancova_q05', 'ancova_q10', 'ancova_min_q', 'mwu_P05', 'mwu_q05', 'mwu_min_q']].round(3).to_string(index=False))
print(S[S.contrast.str.startswith('within')][['level', 'contrast', 'n_features', 'mwu_P05', 'mwu_q05', 'mwu_min_q']].round(3).to_string(index=False))

# ------------------------------------------------------------------ omnibus: PERMANOVA of the change profiles
def permanova(X, lab, n_perm=N_PERM, seed=RNG_SEED):
    X = np.asarray(X, float); n = len(X); G = X @ X.T; d2 = np.add.outer(np.diag(G), np.diag(G)) - 2 * G; lab = np.asarray(lab)
    def F(l):
        sst = d2.sum() / (2 * n); ssw = 0.0; ks = np.unique(l)
        for k in ks:
            m = l == k; ssw += d2[np.ix_(m, m)].sum() / (2 * m.sum())
        return ((sst - ssw) / (len(ks) - 1)) / (ssw / (n - len(ks))), (sst - ssw) / sst
    f0, r2 = F(lab); rng = np.random.default_rng(seed); ge = sum(F(rng.permutation(lab))[0] >= f0 for _ in range(n_perm))
    return f0, r2, (ge + 1) / (n_perm + 1)
rows = []
for lv, Dm in DELTA.items():
    for name, sel, lab in [('three arms', np.ones(len(ids), bool), grp), ('Ex_vs_C', np.ones(len(ids), bool), np.where(grp == 'Control', 'C', 'E')), ('MICT_vs_C', grp != 'HIIT', grp), ('HIIT_vs_C', grp != 'MICT', grp), ('HIIT_vs_MICT', grp != 'Control', grp)]:
        f, r2, p = permanova(Dm.values[sel], np.asarray(lab)[sel]); rows.append(dict(level=lv, contrast=name, n=int(sel.sum()), n_features=Dm.shape[1], pseudo_F=f, R2=r2, P=p))
PM = pd.DataFrame(rows); PM.to_csv(f'{OUT}/97_permanova_change_profiles.tsv', sep='\t', index=False); print(PM.round(4).to_string(index=False))

# ------------------------------------------------------------------ categories: competitive enrichment and summed abundance
def enrichment(T, sets, min_n=10, seed=123):
    """sets: {category: [features]} among T.feature.  Score = mean ECDF of the member ANCOVA P values over THRESHOLDS; null = random feature sets of
    the same size drawn from the annotated background (unique features)."""
    bg = sorted(set(f for v in sets.values() for f in v) & set(T.feature)); Tb = T.set_index('feature').loc[bg]; rows = []; rng = np.random.default_rng(seed)
    for c in CONTRASTS:
        s = (Tb[f'P_{c}'].values[:, None] < THRESHOLDS[None, :]).mean(axis=1).astype(np.float32); t = Tb[f't_{c}'].values
        null = np.cumsum(rng.permuted(np.tile(s, (N_RANDOM_SETS, 1)), axis=1), axis=1)          # mean of the first n entries of each permutation = one random set of size n
        pos = {f: i for i, f in enumerate(bg)}
        for cat, members in sets.items():
            ix = [pos[f] for f in members if f in pos]; n = len(ix)
            if n < min_n: continue
            sc = float(s[ix].mean()); nd = null[:, n - 1] / n
            rows.append(dict(contrast=c, category=cat, n=n, n_P05=int((Tb[f'P_{c}'].values[ix] < 0.05).sum()), score=sc, null_mean=float(nd.mean()), Z=(sc - nd.mean()) / nd.std(),
                             P_enrich=(1 + (nd >= sc).sum()) / (N_RANDOM_SETS + 1), mean_t=float(t[ix].mean()), share_positive=float((t[ix] > 0).mean())))
    E = pd.DataFrame(rows)
    E['q_enrich'] = np.nan
    for c in CONTRASTS: E.loc[E.contrast == c, 'q_enrich'] = bh(E.loc[E.contrast == c, 'P_enrich'].values)
    return E
def summed(cpm, sets, min_n=10):
    """summed CPM of all members present in the table -> log2(CPM + 1) -> the same tests as a single feature."""
    names = [k for k, v in sets.items() if len(set(v) & set(cpm.index)) >= min_n]
    L = pd.DataFrame({k: np.log2(cpm.loc[sorted(set(sets[k]) & set(cpm.index))].sum() + 1) for k in names})
    T = test_table(L.loc[B].values, L.loc[A].values); T.insert(0, 'category', names); T.insert(1, 'n_members', [len(set(sets[k]) & set(cpm.index)) for k in names]); return T, L
def sets_of(df, key, col): return {k: sorted(set(v)) for k, v in df.groupby(col)[key]}
SETS = {'KO_B': (TESTS['KO'], CPM['KO'], sets_of(KB, 'KO', 'B')), 'KO_C': (TESTS['KO'], CPM['KO'], sets_of(KB, 'KO', 'C')),
        'EC_B': (TESTS['EC'], CPM['EC'], sets_of(EB, 'EC', 'B')), 'EC_class': (TESTS['EC'], CPM['EC'], {ECCLASS.get(k, k): list(v) for k, v in pd.Series(CPM['EC'].index).groupby(pd.Series(CPM['EC'].index).str.extract(r'EC:(\d+)\.')[0].values)}),
        'pathway_class': (TESTS['pathway'], CPM['pathway'], sets_of(PCLASS, 'pathway', 'pathway_class'))}
CATL = {}
for name, (T, cpm, sets) in SETS.items():
    tested = {k: [f for f in v if f in set(T.feature)] for k, v in sets.items()}
    E = enrichment(T, tested, min_n=5 if name in ('pathway_class', 'EC_class') else 10); E.to_csv(f'{OUT}/97_category_enrichment_{name}.tsv', sep='\t', index=False)
    Ts, L = summed(cpm, sets, min_n=5 if name in ('pathway_class', 'EC_class') else 10); Ts.to_csv(f'{OUT}/97_category_abundance_{name}.tsv', sep='\t', index=False); CATL[name] = L
    print(f'\n== {name}: {E.category.nunique()} categories; enrichment q<0.05:', {c: int(((E.contrast == c) & (E.q_enrich < 0.05)).sum()) for c in CONTRASTS}, '| summed abundance ANCOVA q<0.05:', {c: int((Ts[f"q_{c}"] < 0.05).sum()) for c in CONTRASTS})
    top = E.sort_values('P_enrich').head(8); print(top[['contrast', 'category', 'n', 'n_P05', 'Z', 'P_enrich', 'q_enrich', 'mean_t']].round(3).to_string(index=False))
pickle.dump(dict(CATL=CATL, LOGS=LOGS, DELTA=DELTA, ids=ids, grp=grp, B=B, A=A), open(f'{OUT}/_picrust97.pkl', 'wb'))

# ------------------------------------------------------------------ propionate routes: pathways, KOs, ECs
ROUTE = [  # (level, feature, route, role)
 ('pathway', 'P108-PWY', 'succinate route', 'formation'), ('pathway', 'PWY-7013', 'propanediol route', 'formation'), ('pathway', 'PWY-5088', 'glutamate route', 'formation'),
 ('pathway', 'PWY0-42', '2-methylcitrate cycle', 'consumption'), ('pathway', 'PWY-5747', '2-methylcitrate cycle', 'consumption'),
 ('KO', 'K01847', 'succinate route', 'formation'), ('KO', 'K01848', 'succinate route', 'formation'), ('KO', 'K01849', 'succinate route', 'formation'), ('KO', 'K05606', 'succinate route', 'formation'),
 ('KO', 'K01966', 'succinate route', 'formation'), ('KO', 'K17489', 'succinate route', 'formation'), ('KO', 'K11264', 'succinate route', 'formation'),
 ('KO', 'K01699', 'propanediol route', 'formation'), ('KO', 'K13922', 'propanediol route', 'formation'), ('KO', 'K01026', 'terminal step', 'formation'), ('KO', 'K00932', 'terminal step', 'formation'),
 ('KO', 'K19697', 'terminal step', 'formation'), ('KO', 'K01659', '2-methylcitrate cycle', 'consumption'), ('KO', 'K01720', '2-methylcitrate cycle', 'consumption'), ('KO', 'K03417', '2-methylcitrate cycle', 'consumption'),
 ('KO', 'K01908', '2-methylcitrate cycle', 'consumption'),
 ('EC', 'EC:5.4.99.2', 'succinate route', 'formation'), ('EC', 'EC:5.1.99.1', 'succinate route', 'formation'), ('EC', 'EC:4.1.1.41', 'succinate route', 'formation'), ('EC', 'EC:2.1.3.1', 'succinate route', 'formation'),
 ('EC', 'EC:6.4.1.3', 'succinate route', 'formation'), ('EC', 'EC:4.2.1.28', 'propanediol route', 'formation'), ('EC', 'EC:1.2.1.87', 'propanediol route', 'formation'), ('EC', 'EC:4.2.1.54', 'acrylate route', 'formation'),
 ('EC', 'EC:1.3.1.95', 'acrylate route', 'formation'), ('EC', 'EC:2.8.3.1', 'terminal step', 'formation'), ('EC', 'EC:2.7.2.15', 'terminal step', 'formation'), ('EC', 'EC:2.7.2.1', 'terminal step', 'formation'),
 ('EC', 'EC:2.3.3.5', '2-methylcitrate cycle', 'consumption'), ('EC', 'EC:4.2.1.79', '2-methylcitrate cycle', 'consumption'), ('EC', 'EC:4.1.3.30', '2-methylcitrate cycle', 'consumption'), ('EC', 'EC:6.2.1.17', '2-methylcitrate cycle', 'consumption')]
rows = []
for lv, f, route, role in ROUTE:
    if f not in CPM[lv].index: rows.append(dict(level=lv, feature=f, route=route, role=role, present=False)); continue
    l = np.log2(CPM[lv].loc[f] + 1); r = test_feature(l[A].values, l[B].values)
    rows.append(dict(level=lv, feature=f, description=DESC.get(f, '') if lv == 'pathway' else KONAME.get(f, '') if lv == 'KO' else ECNAME.get(f, ''), route=route, role=role, present=True,
                     in_screen=bool(KEEP[lv][f]), mean_cpm=float(CPM[lv].loc[f].mean()), prevalence=float((CPM[lv].loc[f] > 0).mean()), **r))
RT = pd.DataFrame(rows); ok = RT.present & (RT.prevalence >= PREV)
for c in CONTRASTS: RT.loc[ok, f'q_{c}'] = bh(RT.loc[ok, f'P_{c}'].values); RT.loc[ok, f'qmwu_{c}'] = bh(RT.loc[ok, f'Pmwu_{c}'].values)
for arm in ['Control', 'MICT', 'HIIT', 'Exercise']: RT.loc[ok, f'qwsr_{arm}'] = bh(RT.loc[ok, f'Pwsr_{arm}'].values)
RT.to_csv(f'{OUT}/97_propionate_route_tests.tsv', sep='\t', index=False)
show = ['level', 'feature', 'route', 'mean_cpm', 'Pkw_baseline', 'medianD_Control', 'Pwsr_Control', 'medianD_MICT', 'Pwsr_MICT', 'medianD_HIIT', 'Pwsr_HIIT', 'est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'Pmwu_HIIT_vs_MICT', 'est_Ex_vs_C', 'P_Ex_vs_C', 'Pmwu_Ex_vs_C']
print('\n== propionate routes'); print(RT[ok][show].round(3).to_string(index=False))

# ------------------------------------------------------------------ P108-PWY: subject values and sensitivity grid
P108 = np.log2(CPM['pathway'].loc['P108-PWY'] + 1); b, a = P108[B].values, P108[A].values; d = a - b
SV = pd.DataFrame(dict(SubjectID=ids, Group=grp, before=b, after=a, delta_log2=d, fold_change=2 ** d, cpm_before=CPM['pathway'].loc['P108-PWY', B].values, cpm_after=CPM['pathway'].loc['P108-PWY', A].values))
for k in GROUPS: SV.loc[SV.Group == k, 'before_rel_to_arm_baseline_median'] = SV.before - np.median(b[grp == k]); SV.loc[SV.Group == k, 'after_rel_to_arm_baseline_median'] = SV.after - np.median(b[grp == k])
SV.to_csv(f'{OUT}/97_P108_subject_values.tsv', sep='\t', index=False)
cov = np.column_stack([subj.Age.loc[ids].values.astype(float), CLN['before'].loc[ids, 'BMI'].values.astype(float)]) if 'before' in CLN else None
def grid_row(model, a_, b_, g_, covars=None, note=''):
    r = dict(model=model, n=len(a_), note=note); d_ = a_ - b_
    try:
        for c, (est, se, lo, hi, p) in ancova_contrasts(a_, b_, g_, covars).items(): r.update({f'est_{c}': est, f'lo_{c}': lo, f'hi_{c}': hi, f'P_{c}': p})
    except Exception as e: r['note'] = note + f' ANCOVA failed: {e}'
    for arm, m in [('Control', g_ == 'Control'), ('MICT', g_ == 'MICT'), ('HIIT', g_ == 'HIIT')]: r.update({f'medianD_{arm}': np.median(d_[m]) if m.sum() else np.nan, f'meanD_{arm}': d_[m].mean() if m.sum() else np.nan, f'Pwsr_{arm}': wsr(d_[m]) if m.sum() else np.nan})
    for c, (x, y) in ARMS.items():
        if np.isin(g_, x).sum() and np.isin(g_, y).sum(): e, lo, hi, p = dscore(d_, g_, x, y); r.update({f'dD_{c}': e, f'dDlo_{c}': lo, f'dDhi_{c}': hi, f'PdD_{c}': p, f'Pmwu_{c}': mwu(d_[np.isin(g_, x)], d_[np.isin(g_, y)])})
    return r
G = [grid_row('primary: log2(CPM + 1)', a, b, grp)]
l01 = np.log2(CPM['pathway'].loc['P108-PWY'] + 0.1); G.append(grid_row('pseudocount 0.1', l01[A].values, l01[B].values, grp))
if cov is not None and np.isfinite(cov).all(): G.append(grid_row('age + baseline BMI', a, b, grp, cov))
ra, rb = stats.rankdata(np.r_[b, a])[len(b):], stats.rankdata(np.r_[b, a])[:len(b)]; G.append(grid_row('ranks (rank ANCOVA)', ra, rb, grp, note='estimates in rank units'))
low = int(np.argmin(b)); keep = np.arange(len(b)) != low; G.append(grid_row(f'without the lowest baseline ({ids[low]}, {grp[low]})', a[keep], b[keep], grp[keep]))
PWk = CPM['pathway'][KEEP['pathway']]; clr = np.log2(PWk + 1) - np.log2(PWk + 1).mean(axis=0); c108 = clr.loc['P108-PWY']; G.append(grid_row('centred on the mean log2 CPM of the 304 pathways', c108[A].values, c108[B].values, grp))
suc = [k for k in ['K01847', 'K05606', 'K01966'] if k in CPM['KO'].index]; ks = np.log2(CPM['KO'].loc[suc].sum() + 1); G.append(grid_row('summed succinate-route KOs (K01847 + K05606 + K01966)', ks[A].values, ks[B].values, grp))
GR = pd.DataFrame(G); GR.to_csv(f'{OUT}/97_P108_sensitivity_grid.tsv', sep='\t', index=False)
print('\n== P108 grid'); print(GR[['model', 'n', 'medianD_Control', 'Pwsr_Control', 'medianD_MICT', 'Pwsr_MICT', 'medianD_HIIT', 'Pwsr_HIIT', 'est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'dD_HIIT_vs_MICT', 'PdD_HIIT_vs_MICT', 'Pmwu_HIIT_vs_MICT', 'est_Ex_vs_C', 'P_Ex_vs_C', 'Pmwu_Ex_vs_C', 'Pmwu_HIIT_vs_C', 'Pmwu_MICT_vs_C']].round(3).to_string(index=False))
print('baseline medians', {k: round(float(np.median(b[grp == k])), 2) for k in GROUPS}, 'KW P', round(float(kruskal(*[b[grp == k] for k in GROUPS]).pvalue), 3))
print('done')
