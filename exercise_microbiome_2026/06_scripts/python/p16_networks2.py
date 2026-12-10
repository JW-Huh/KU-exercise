"""p16_networks2.py — co-abundance structure, second generation (Figure 3; genus and species level, choose one later).

(1) Correlation matrices among the network taxa (prevalence ≥ 50 %, mean abundance ≥ 0.1 %) by three estimators:
      'sparcc'   : SparCC on counts (from p05; compositionally aware, used for the network edges),
      'spearman' : Spearman on CLR abundances,
      'partial'  : Spearman on CLR abundances residualised on age, BMI and fasting glucose (sample-matched values).
    SPIEC-EASI is not available in Python; the R port (16_networks2.R) can add it through the SpiecEasi package.
(2) Hierarchical clustering (average linkage on 1 − r) of the chosen matrix (CLUSTER_METHOD) and a cut (CUT) into clusters of
    ≥ MIN_CLUSTER taxa; clusters are compared with the SparCC greedy-modularity modules of p05 (adjusted Rand index).
(3) Annotated circular dendrogram: branches coloured by cluster; rings = phylum, family, exercise-vs-control week-12 difference
    (baseline-adjusted ANCOVA of CLR abundance) and reported SCFA production.
(4) Networks (circular and force-directed, with a legend entry for taxa outside any module) and the module change heat map
    (week 12 − baseline per arm, in baseline-SD units of the module score).
Outputs: 09_output/16_*.tsv; panels Fig3A–E_<level> (+ alt)."""
import pickle, sys, networkx as nx
from p00_setup import *
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram, cophenet
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score, silhouette_score
from matplotlib.patches import Wedge
import p05_networks as P5
from p17_ternary import FAMILY_COL, OTHER_COL, fam_short

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); NET = pickle.load(open(f'{OUT}/_networks.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb'))
subj, sm, tax = D['subj'], D['sm'], D['tax'].fillna('NA'); ids = subj.index; grp = subj.Group
DA = pd.read_csv(f'{OUT}/04_differential_abundance_all_levels.tsv', sep='\t')
CLUSTER_METHOD = 'sparcc'          # matrix used for the dendrogram / clusters: 'sparcc' | 'spearman' | 'partial'
LINKAGE = 'ward'; MIN_CLUSTER = 4; K_RANGE = range(3, 9)        # clusters = best silhouette among K_RANGE cuts (Ward on the correlation distance)
COVARS = ['Age', 'BMI', 'Glucose']  # partial-Spearman covariates (age is per participant; BMI and glucose per time point)
# Reported major SCFA product per genus (GTDB genus labels as they appear in 02_asv_taxonomy.tsv — the numeric suffixes matter, e.g.
# 'Agathobacter_164117').  Curated from the literature, editable; the table 09_output/16_scfa_producer_annotation.tsv lists the
# reference behind every entry.  Only genera with a well-documented butyrate or propionate pathway / product are flagged — genera whose
# main products are acetate, lactate, formate or succinate (Lachnospira, Fusicatenibacter, Blautia, Bifidobacterium, Collinsella,
# Ruminococcus_E = R. bromii …) are deliberately left blank.
SCFA_ANNOT = {
    # ---- butyrate producers
    'Faecalibacterium':          ('B', 'F. prausnitzii, butyryl-CoA:acetate CoA-transferase route (Duncan 2002 IJSEM; Louis & Flint 2017 Environ Microbiol)'),
    'Roseburia':                 ('B', 'Roseburia spp. (Duncan 2002; Louis & Flint 2017)'),
    'Agathobacter_164117':       ('B', 'A. rectalis = Eubacterium rectale (Rosero 2016 IJSEM; Louis & Flint 2017)'),
    'Anaerostipes':              ('B', 'A. hadrus, lactate + acetate -> butyrate (Schwiertz 2002; Allen-Vercoe 2012)'),
    'Anaerobutyricum':           ('B', 'A. hallii = Eubacterium hallii, lactate-utilising butyrate producer (Shetty 2018 IJSEM)'),
    'Agathobaculum':             ('B', 'A. butyriciproducens (Ahn 2016 IJSEM)'),
    'Gemmiger_A_73129':          ('B', 'G. formicilis / Subdoligranulum-like, butyrate (Gossling & Moore 1975; Holmstrom 2004)'),
    'Eubacterium_G':             ('B', 'E. ventriosum, butyrate kinase route (Louis 2004 J Bacteriol; Vital 2014 mBio)'),
    'Eubacterium_I':             ('B', 'E. ramulus, butyrate producer (Schneider 1999; Vital 2014)'),
    'Lawsonibacter':             ('B', 'L. asaccharolyticus, butyrate-producing (Sakamoto 2018 IJSEM)'),
    'Dysosmobacter':             ('B', 'D. welbionis, butyrate producer (Le Roy 2020 IJSEM; Le Roy 2022 Gut)'),
    'Butyricimonas':             ('B', 'Butyricimonas spp., butyrate (Sakamoto 2009 IJSEM)'),
    'Odoribacter_865974':        ('B', 'O. splanchnicus, acetate / propionate / butyrate; butyrate producer (Goker 2011; Hiippala 2020)'),
    'Acetatifactor':             ('B', 'A. muris, acetate and butyrate (Pfeiffer 2012 Arch Microbiol)'),
    'Coprococcus':               ('B', 'C. comes / C. eutactus (Louis & Flint 2017)'),
    'Butyricicoccus':            ('B', 'B. pullicaecorum (Eeckhaut 2008)'),
    'Flavonifractor':            ('B', 'F. plautii (Vital 2014)'),
    'Intestinimonas':            ('B', 'I. butyriciproducens (Klaring 2013)'),
    'Subdoligranulum':           ('B', 'S. variabile (Holmstrom 2004)'),
    'Megasphaera':               ('B', 'M. elsdenii, butyrate and propionate from lactate (Louis & Flint 2017)'),
    # ---- propionate producers
    'Bacteroides_H':             ('P', 'Bacteroides spp., succinate pathway (Reichardt 2014 ISME J; Louis & Flint 2017)'),
    'Bacteroides_B':             ('P', 'Bacteroides spp., succinate pathway (Reichardt 2014)'),
    'Phocaeicola_A_858004':      ('P', 'P. vulgatus / P. dorei (formerly Bacteroides), succinate pathway (Reichardt 2014)'),
    'Parabacteroides_B_862066':  ('P', 'P. distasonis / P. merdae, succinate pathway (Reichardt 2014)'),
    'Prevotella':                ('P', 'P. copri, succinate pathway (Reichardt 2014; Louis & Flint 2017)'),
    'Alistipes_A_871400':        ('P', 'Alistipes spp., succinate / propionate (Reichardt 2014; Parker 2020 Front Immunol)'),
    'Phascolarctobacterium_A':   ('P', 'P. faecium, succinate -> propionate (Watanabe 2012 AEM)'),
    'Dialister':                 ('P', 'Dialister spp., propionate and acetate (Morotomi 2008; Louis & Flint 2017)'),
    'Veillonella_A':             ('P', 'Veillonella spp., lactate -> propionate (Louis & Flint 2017)'),
    'Megamonas':                 ('P', 'M. funiformis / M. hypermegale, propionate (Sakon 2008)'),
    'Akkermansia':               ('P', 'A. muciniphila, propionate and acetate from mucin (Derrien 2004)'),
    'Ruminococcus_C_58660':      ('',  'R. callidus group: acetate; not flagged'),
    'Ruminococcus_E':            ('',  'R. bromii: acetate / formate / ethanol, not propionate (Ze 2012); not flagged'),
    'Lachnospira':               ('',  'L. eligens = Eubacterium eligens: acetate, formate, lactate from pectin (Chung 2017 FEMS); no butyrate pathway; not flagged'),
    'Fusicatenibacter':          ('',  'F. saccharivorans: acetate, lactate, formate, succinate (Takada 2013 IJSEM); not flagged'),
    'Blautia_A_141781':          ('',  'Blautia spp.: acetate (Liu 2008); not flagged'),
    'Blautia_A_141780':          ('',  'Blautia spp.: acetate; not flagged'),
    'Bifidobacterium_388775':    ('',  'acetate and lactate (bifid shunt); not flagged'),
    'Collinsella':               ('',  'C. aerofaciens: lactate, formate, ethanol; not flagged'),
    'Mediterraneibacter_A_155507': ('', 'M. gnavus / M. torques: acetate, formate; not flagged'),
    'Dorea_A':                   ('',  'D. longicatena / D. formicigenerans: formate, acetate, ethanol; not flagged'),
    'Evtepia':                   ('',  'E. gabavorous: GABA-utilising; products not characterised; not flagged'),
    'Vescimonas':                ('',  'V. coprocola / V. fastidiosa (Sakamoto 2021): products not characterised; not flagged')}
SCFA = {'B': [g for g, (s, _) in SCFA_ANNOT.items() if s == 'B'], 'P': [g for g, (s, _) in SCFA_ANNOT.items() if s == 'P']}
pd.DataFrame([dict(genus=g, scfa={'B': 'butyrate', 'P': 'propionate', '': ''}[s], basis=ref) for g, (s, ref) in SCFA_ANNOT.items()]).to_csv(f'{OUT}/16_scfa_producer_annotation.tsv', sep='\t', index=False)
# significance tiers of the ring-4 (exercise vs control, week 12) marker: * P < 0.1, ○ P < 0.05, ● P < 0.01
RING4_TIERS = [(0.01, '●'), (0.05, '○'), (0.10, '*')]
def ring4_marker(p):
    for cut, sym in RING4_TIERS:
        if p < cut: return sym
    return ''
# statistic behind ring 4: 'ancova' = baseline-adjusted ANCOVA on CLR (p04; main figure) |
# 'mw_week12' = unadjusted Wilcoxon rank-sum (Mann–Whitney) on week-12 CLR, exercise (n = 28) vs control (n = 15);
#               colour = Hodges–Lehmann shift (median of all exercise − control differences) / ln 2
RING4_STAT = 'ancova'
def ring4_mw_week12(level, taxa):
    C = D['clr'][level]; aft = C.loc['A' + ids]; ex = (grp != 'Control').values; out = {}
    for t in taxa:
        x, y = aft[t].values[ex], aft[t].values[~ex]
        out[t] = (np.median(np.subtract.outer(x, y)), stats.mannwhitneyu(x, y, alternative='two-sided').pvalue)
    return out
# ---------------------------------------------------------------- colours of the annotated dendrogram (editable)
# Clusters: hues are taken from CLUSTER_CMAP in cluster order (teal → blue → purple → magenta); neighbouring clusters get
# neighbouring hues, spaced by their correlation distance (see cluster()).
CLUSTER_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list('clusters', ['#0F8B8D', '#2A6EBB', '#6A4C9C', '#B5307F'])
# Family ring: a semantic palette — families rich in reported butyrate / propionate producers or health-associated taxa in
# greens and blues, families of recognised pathobionts or disease-associated taxa in reds / oranges / browns, the rest grey.
DENDRO_FAMILY_GROUPS = {
    'SCFA / health-associated': {'Lachnospiraceae': '#2E8B57', 'Ruminococcaceae': '#8CC63F', 'Oscillospiraceae_88309': '#17A2A8', 'Butyricicoccaceae': '#0B5345',
                                 'Acutalibacteraceae': '#A8D5BA', 'Bifidobacteriaceae': '#1F5FA8', 'Akkermansiaceae': '#2AA198', 'Marinifilaceae': '#2C9AB7',
                                 'Bacteroidaceae': '#5B8DD6', 'Rikenellaceae': '#8FB3E3', 'Tannerellaceae': '#B9D0EE', 'Barnesiellaceae': '#C7D9F0', 'Acidaminococcaceae': '#6FB7D6'},
    'neutral / unclear': {'Coriobacteriaceae': '#9E9E9E', 'Clostridiaceae_222000': '#C4B8A6', 'UBA1381': '#D5D5D5', 'Lactobacillaceae': '#CFC3A0', 'CAG-288': '#DADADA'},
    'pathobiont / disease-linked': {'Enterobacteriaceae_A': '#B2182B', 'Veillonellaceae': '#D6604D', 'Dialisteraceae': '#F4A582', 'Burkholderiaceae_A_595427': '#C96A3F',
                                        'Desulfovibrionaceae': '#7F3B1E', 'Streptococcaceae': '#E8A33C', 'Coprobacillaceae': '#8E2A3A', 'Erysipelotrichaceae': '#B0475E',
                                        'Peptostreptococcaceae_256921': '#D9A066', 'Selenomonadaceae_42771': '#E6B86A', 'Megasphaeraceae': '#EBC98A',
                                        'Fusobacteriaceae_993521': '#8B0000', 'Campylobacteraceae': '#A50F15', 'Peptoniphilaceae': '#C2452D'}}
DENDRO_FAMILY_COL = {f: c for g in DENDRO_FAMILY_GROUPS.values() for f, c in g.items()}
LOG2FC_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list('log2fc', ['#B2182B', '#D9D9D9', '#1B7837']); LOG2FC_MAX = 2.0   # red (lower after exercise) – grey (0) – green (higher); clipped at ±LOG2FC_MAX
SCFA_COL = {'butyrate': '#1B7837', 'propionate': '#7B3294'}      # strongly contrasting pair (both SCFA producers; green vs purple)
def scfa_flag(taxon, level):
    genus = taxon.replace('Unclassified ', '') if level == 'Genus' else tax.loc[tax[f'{level}_label'] == taxon, 'Genus_label'].mode().iloc[0].replace('Unclassified ', '')
    return 'butyrate' if genus in SCFA['B'] else ('propionate' if genus in SCFA['P'] else '')
def tax_of(taxon, level, rank):
    return tax.loc[tax[f'{level}_label'] == taxon, rank].mode().iloc[0]

# ---------------------------------------------------------------- (1) correlation matrices
def covariate_matrix():
    b, a = CLN['before'], CLN['after']; X = pd.DataFrame(index=sm.index)
    X['Age'] = subj.loc[sm.SubjectID, 'Age'].values
    for v in ['BMI', 'Glucose']: X[v] = [b.loc[s, v] if t == 'Before' else a.loc[s, v] for s, t in zip(sm.SubjectID, sm.Time)]
    return X
def corr_matrices(level):
    taxa = list(NET[level]['R'].index); C = D['clr'][level][taxa]; out = {'sparcc': NET[level]['R'].loc[taxa, taxa]}
    out['spearman'] = C.corr(method='spearman')
    X = covariate_matrix().loc[C.index, COVARS].values; X = np.column_stack([np.ones(len(X)), X]); beta = np.linalg.lstsq(X, C.values, rcond=None)[0]; Rz = pd.DataFrame(C.values - X @ beta, index=C.index, columns=taxa)
    out['partial'] = Rz.corr(method='spearman')
    return out
CM = {lv: corr_matrices(lv) for lv in ['Genus', 'Species']}
for lv in CM:
    for m, R in CM[lv].items(): R.to_csv(f'{OUT}/16_corr_{m}_{lv}.tsv', sep='\t')
    rows = [dict(level=lv, pair=f'{a} vs {b}', mantel_like_r=np.corrcoef(CM[lv][a].values[np.triu_indices(len(CM[lv][a]), 1)], CM[lv][b].values[np.triu_indices(len(CM[lv][b]), 1)])[0, 1]) for a, b in [('sparcc', 'spearman'), ('sparcc', 'partial'), ('spearman', 'partial')]]
    print(lv, 'agreement between correlation estimators (r of upper triangles):', {r['pair']: round(r['mantel_like_r'], 2) for r in rows})

# ---------------------------------------------------------------- (2) hierarchical clustering and cut
def cluster(level, method=CLUSTER_METHOD):
    R = CM[level][method]; Dm = np.sqrt(np.clip(2 * (1 - R.values), 0, None)); np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), LINKAGE); best = None   # sqrt(2(1-r)) is a Euclidean embedding of the correlation
    for k in K_RANGE:
        lab = fcluster(Z, k, 'maxclust'); sizes = pd.Series(lab).value_counts(); ok = sizes[sizes >= MIN_CLUSTER].index
        if len(ok) < 2: continue
        s = silhouette_score(Dm, lab, metric='precomputed'); s = s - (0.02 * (len(sizes) - len(ok)))     # small penalty for cuts that leave tiny clusters
        if best is None or s > best[0] + 1e-9: best = (s, k, lab)
    s, k, lab = best; sizes = pd.Series(lab).value_counts(); keep = {c for c in sizes.index if sizes[c] >= MIN_CLUSTER}
    # clusters are numbered in dendrogram leaf order, so that sister clusters (most similar abundance patterns) get consecutive numbers
    leaf_order = dendrogram(Z, no_plot=True)['leaves']; first = {}
    for pos, i in enumerate(leaf_order):
        if lab[i] in keep and lab[i] not in first: first[lab[i]] = pos
    order = sorted(keep, key=lambda c: first[c]); cl = {t: (f'C{order.index(l) + 1}' if l in keep else 'unassigned') for t, l in zip(R.index, lab)}
    cut_h = Z[-(k - 1), 2] if k > 1 else Z[-1, 2]
    # cluster colours: consecutive positions on CLUSTER_CMAP spaced by the tree (cophenetic) distance between neighbouring clusters,
    # blended 50:50 with equal spacing so that every cluster stays distinguishable — sister clusters get the closest hues
    names = [f'C{i + 1}' for i in range(len(order))]; members = {nm: [j for j, l in enumerate(lab) if l == c] for nm, c in zip(names, order)}
    coph = squareform(cophenet(Z)); gaps = np.array([coph[np.ix_(members[a], members[b])].mean() for a, b in zip(names[:-1], names[1:])]) if len(names) > 1 else np.array([])
    gaps = 0.5 * gaps / gaps.sum() + 0.5 / max(len(names) - 1, 1) if len(gaps) else gaps
    pos = np.concatenate([[0], np.cumsum(gaps)]); colors = {nm: matplotlib.colors.to_hex(CLUSTER_CMAP(p)) for nm, p in zip(names, pos)}
    return dict(Z=Z, labels=cl, k=k, silhouette=s, cut=cut_h, R=R, colors=colors)
CL = {lv: cluster(lv) for lv in ['Genus', 'Species']}
for lv in CL:
    mod = NET[lv]['mod']; taxa = list(CL[lv]['R'].index); a = [CL[lv]['labels'][t] for t in taxa]; b = [mod.get(t, 'none') for t in taxa]
    ari = adjusted_rand_score(a, b); CL[lv]['ARI_vs_modules'] = ari
    T = pd.DataFrame({'taxon': taxa, 'cluster_dendrogram': a, 'module_sparcc_greedy': b, 'phylum': [tax_of(t, lv, 'Phylum') for t in taxa], 'family': [tax_of(t, lv, 'Family_label') for t in taxa], 'scfa': [scfa_flag(t, lv) for t in taxa]})
    for m in ['spearman', 'partial']:
        alt = cluster(lv, m); T[f'cluster_{m}'] = [alt['labels'][t] for t in taxa]
    CL[lv]['table'] = T; write_table(T, f'16_dendrogram_clusters_{lv}'); print(f"{lv}: {CL[lv]['k']} clusters (silhouette {CL[lv]['silhouette']:.2f}, cut height {CL[lv]['cut']:.2f}), ARI vs greedy modules = {ari:.2f}"); print(pd.crosstab(T.cluster_dendrogram, T.module_sparcc_greedy))

pickle.dump({lv: dict(labels=CL[lv]['labels'], colors=CL[lv]['colors'], k=CL[lv]['k'], silhouette=CL[lv]['silhouette'], cut=CL[lv]['cut'], method=CLUSTER_METHOD, linkage=LINKAGE, table=CL[lv]['table']) for lv in CL}, open(f'{OUT}/_clusters.pkl', 'wb'))   # read by p20_clusters.py

# ---------------------------------------------------------------- (3) annotated circular dendrogram
PHYLUM_COL = {'Firmicutes_A': '#2E8B57', 'Firmicutes_C': '#E0A030', 'Firmicutes_D': '#8E6BB8', 'Bacteroidota': '#3B6FB6', 'Actinobacteriota': '#17A2A8', 'Proteobacteria': '#D9534F', 'Verrucomicrobiota': '#2AA198', 'Desulfobacterota_I': '#A0522D', 'Fusobacteriota': '#8B0000'}
def draw_circular_dendrogram(fig, spec, level, label_fs=4.6, gap_deg=14, lx=None, legend_fs=4.3, y_top=1.8, legend_cols=1, ring4=None):
    """Annotated circular dendrogram; lx = x position (data units, leaf radius = 1) of the legend column — species labels are longer
    than genus labels, so the legend is pushed further right (default 1.8 for genus, 2.4 for species / ASV).
    Rings (inside → out): 1 phylum, 2 family (semantic palette DENDRO_FAMILY_GROUPS, every family present is listed in the legend),
    3 reported SCFA production (SCFA_COL), 4 log2 fold change exercise vs control at week 12 (baseline-adjusted ANCOVA estimate on the
    CLR scale / ln 2; LOG2FC_CMAP, 0 = grey, ● P < 0.05).  One legend column (rich_legend) with the colour bar of ring 4 at its foot.
    Taxon labels are drawn with rich_text (italic runs as separate text objects), so that the SVG keeps whole words and the italic face."""
    lx = lx if lx is not None else (1.8 if level == 'Genus' else 2.4); ring4 = ring4 or RING4_STAT
    cl = CL[level]; Z = cl['Z']; R = cl['R']; taxa = list(R.index); n = len(taxa); dn = dendrogram(Z, no_plot=True, labels=taxa)
    leaves = dn['ivl']; hmax = Z[:, 2].max(); labs = cl['labels']; clusters = sorted({c for c in labs.values() if c != 'unassigned'}, key=lambda c: int(c[1:])); ccol = cl['colors']
    ax = fig.add_subplot(spec); ax.set_aspect('equal'); ax.axis('off')
    R_LEAF = 1.0; R_ROOT = 0.25; RING = [1.04, 1.10, 1.16, 1.22]; RING_W = 0.055; R_LAB = 1.30
    th0 = np.radians(90 + gap_deg / 2); span = np.radians(360 - gap_deg)
    def theta(x): return th0 + span * (x / (10 * n))                        # dendrogram x coords are 5, 15, 25 ... (10 per leaf)
    def rad(h): return R_LEAF - (R_LEAF - R_ROOT) * (h / hmax)
    def cart(t, r): return r * np.cos(t), r * np.sin(t)
    # leaf cluster -> colour of a branch: colour if all leaves below are in the same cluster
    leaf_x = {lab: 5 + 10 * i for i, lab in enumerate(leaves)}
    for xs, ys in zip(dn['icoord'], dn['dcoord']):
        under = [l for l in leaves if min(xs) <= leaf_x[l] <= max(xs)]; cs = {labs[l] for l in under}; col = ccol[list(cs)[0]] if len(cs) == 1 and list(cs)[0] != 'unassigned' else '#9A9A9A'
        (x0, x1, x2, x3), (y0, y1, y2, y3) = xs, ys
        for xa, ya, yb in [(x0, y0, y1), (x3, y3, y2)]:                     # radial segments
            ax.plot(*zip(cart(theta(xa), rad(ya)), cart(theta(xa), rad(yb))), color=col, lw=0.6, solid_capstyle='round')
        tt = np.linspace(theta(x1), theta(x2), 20); ax.plot(rad(y1) * np.cos(tt), rad(y1) * np.sin(tt), color=col, lw=0.6)   # arc at the link height
    # cut height ring
    tt = np.linspace(th0, th0 + span, 200); ax.plot(rad(cl['cut']) * np.cos(tt), rad(cl['cut']) * np.sin(tt), color='black', lw=0.4, ls=(0, (2, 2)))
    # rings (inside -> out: phylum, family, SCFA, log2FC)
    l2 = lambda est: np.clip(est / np.log(2), -LOG2FC_MAX, LOG2FC_MAX)      # ANCOVA estimate / HL shift (natural-log CLR units) -> log2 fold change
    MW = ring4_mw_week12(level, leaves) if ring4 == 'mw_week12' else None
    for i, lab in enumerate(leaves):
        t = theta(leaf_x[lab]); w = span / n; a0, a1 = np.degrees(t - w / 2), np.degrees(t + w / 2)
        ph = tax_of(lab, level, 'Phylum'); fa = tax_of(lab, level, 'Family_label'); row = DA[(DA.level == level) & (DA.feature == lab)]
        est = row.est_Ex_vs_C.iloc[0] if len(row) else np.nan; p = row.P_Ex_vs_C.iloc[0] if len(row) else 1; sc = scfa_flag(lab, level)
        if MW is not None: est, p = MW[lab]; row = [1]
        tiles = [PHYLUM_COL.get(ph, OTHER_COL), DENDRO_FAMILY_COL.get(fa, OTHER_COL), SCFA_COL.get(sc, '#F0F0F0'), (LOG2FC_CMAP((l2(est) + LOG2FC_MAX) / (2 * LOG2FC_MAX)) if np.isfinite(est) else '#F0F0F0')]
        for r0, c in zip(RING, tiles): ax.add_patch(Wedge((0, 0), r0 + RING_W, a0, a1, width=RING_W, facecolor=c, edgecolor='white', lw=0.2))
        if len(row) and ring4_marker(p):                                      # tiered marker: * P < 0.1, ○ P < 0.05, ● P < 0.01
            sym = ring4_marker(p); ax.text(*cart(t, RING[3] + RING_W / 2), sym, ha='center', va='center' if sym != '*' else 'center_baseline', fontsize=3 if sym != '*' else 5.2, color='white' if abs(l2(est)) > 1 else 'black', rotation=np.degrees(t) - 90)
        flip = 90 < np.degrees(t) % 360 < 270
        rich_text(ax, *cart(t, R_LAB), lab, rotation=np.degrees(t) - (180 if flip else 0), ha='right' if flip else 'left', va='center', fontsize=label_fs, color=ccol.get(labs[lab], '#777777'))
    # ring names in the gap (numbered inside → out; the legend titles carry the same numbers)
    for k, (r0, nm) in enumerate(zip(RING, ['Phylum', 'Family', 'SCFA', 'log₂FC'])): ax.text(*cart(np.radians(90), r0 + RING_W / 2), f'{k + 1} {nm}', ha='center', va='center', fontsize=3.8, color='#444444')
    # legend: one column (cluster, ring 1, ring 2 grouped by palette, ring 3), then the ring-4 colour bar
    phyla = sorted({tax_of(t, level, 'Phylum') for t in taxa}, key=lambda p: -sum(tax_of(t, level, 'Phylum') == p for t in taxa)); fams = pd.Series([tax_of(t, level, 'Family_label') for t in taxa]).value_counts()
    up = lambda s: [(s, False)]; GAP = (None, None, None)
    E = [(None, up(f'Cluster ({ {"sparcc": "SparCC", "spearman": "Spearman", "partial": "partial Spearman"}.get(CLUSTER_METHOD, CLUSTER_METHOD)} r, {LINKAGE.capitalize()}, cut {cl["cut"]:.2f})'), True)] + [(ccol[c], up(f"{c} ({sum(1 for v in labs.values() if v == c)})"), False) for c in clusters]
    if any(v == 'unassigned' for v in labs.values()): E.append(('#9A9A9A', up('unassigned'), False))
    E += [GAP, (None, up('Ring 1 · Phylum'), True)] + [(PHYLUM_COL.get(p, OTHER_COL), up(p), False) for p in phyla]
    E += [GAP, (None, up('Ring 2 · Family (n taxa)'), True)]
    for k, (gname, gcols) in enumerate(list(DENDRO_FAMILY_GROUPS.items()) + [('other', {})]):
        present = [f for f in fams.index if (f in gcols) or (gname == 'other' and f not in DENDRO_FAMILY_COL)]
        if not present: continue
        if k: E.append(GAP)
        E += [(DENDRO_FAMILY_COL.get(f, OTHER_COL), up(f'{fam_short(f)} ({fams[f]})'), False) for f in present]
    E3 = [(None, up('Ring 3 · Reported SCFA production'), True), (SCFA_COL['butyrate'], up('butyrate producer'), False), (SCFA_COL['propionate'], up('propionate producer'), False)]
    if legend_cols == 1: E += [GAP] + E3; col_w = 0
    else:                                                                        # two columns (composite figures with less height): family alone at right
        k = E.index((None, up('Ring 2 · Family (n taxa)'), True)) - 1; E, E2 = E[:k] + [GAP] + E3, E[k + 1:]; col_w = 1.3
    ax.set_xlim(-(lx - 0.05), lx + 1.15 + col_w); ax.set_ylim(-1.85, 1.85); ax.apply_aspect()    # final data scale is needed to place the colour bar below the legend
    y_end = rich_legend(ax, E, lx, y_top, transform=ax.transData, fontsize=legend_fs, patch_w=7, gap=0.9, text_pad=2.5)
    if legend_cols > 1: rich_legend(ax, E2, lx, y_top, transform=matplotlib.transforms.offset_copy(ax.transData, fig=fig, x=24 * legend_fs, y=0, units='points'), fontsize=legend_fs, patch_w=7, gap=0.9, text_pad=2.5)   # second column 24 em to the right
    # ring-4 colour bar block, positioned in points below the legend
    def y_at(pts): return ax.transData.inverted().transform((0, ax.transData.transform((lx, y_top))[1] + pts * fig.dpi / 72))[1]
    yt = y_end - 7
    if ring4 == 'mw_week12': t4 = 'Ring 4 · log₂FC, exercise vs control, week 12\n(unadjusted Wilcoxon rank-sum on CLR abundance;\nHodges–Lehmann shift; * P < 0.1, ○ P < 0.05, ● P < 0.01)'
    else: t4 = 'Ring 4 · log₂FC, exercise vs control, week 12\n(baseline-adjusted ANCOVA on CLR abundance;\n* P < 0.1, ○ P < 0.05, ● P < 0.01)' if legend_cols == 1 else 'Ring 4 · log₂FC, exercise vs control,\nweek 12 (baseline-adjusted ANCOVA on CLR\nabundance; * P < 0.1, ○ P < 0.05, ● P < 0.01)'
    nl = t4.count('\n') + 1; ax.text(lx, y_at(yt), t4, fontsize=legend_fs, va='top', ha='left', linespacing=1.3)
    bar_w = (ax.transData.inverted().transform((ax.transData.transform((lx, 0))[0] + 20 * legend_fs * fig.dpi / 72, 0))[0] - lx)   # 20 em wide
    cax = ax.inset_axes([lx, y_at(yt - nl * legend_fs * 1.3 - 10), bar_w, y_at(5) - y_at(0)], transform=ax.transData)
    cb = matplotlib.colorbar.ColorbarBase(cax, cmap=LOG2FC_CMAP, norm=matplotlib.colors.Normalize(-LOG2FC_MAX, LOG2FC_MAX), orientation='horizontal', ticks=[-LOG2FC_MAX, -1, 0, 1, LOG2FC_MAX])
    cb.outline.set_linewidth(0.3); cax.tick_params(labelsize=legend_fs - 0.3, length=1.5, width=0.3, pad=1.2)
    yl = yt - nl * legend_fs * 1.3 - 10 - 5 - 9
    ax.text(lx, y_at(yl), '← lower', fontsize=legend_fs - 0.3, va='top', ha='left', color='#444444'); ax.text(lx + bar_w, y_at(yl), 'higher →', fontsize=legend_fs - 0.3, va='top', ha='right', color='#444444')
    return ax
LEVEL_LABEL = {'Genus': 'genus', 'Species': 'species', 'ASV': 'ASV'}

# ---------------------------------------------------------------- (4) module change heat map (Δ = week 12 − baseline)
def draw_module_delta_heatmap(fig, spec, level):
    MS = NET[level]['MS']; MT = NET[level]['MT'].set_index('module'); sd0 = MS.loc['B' + ids].std(ddof=1)
    ax = fig.add_subplot(spec); cols = GROUPS; M = np.array([[((MS.loc['A' + ids[grp == g], m].values - MS.loc['B' + ids[grp == g], m].values).mean() / sd0[m]) for g in cols] for m in MS.columns])
    im = ax.imshow(M, cmap='RdBu_r', vmin=-1, vmax=1, aspect='auto')
    for i, m in enumerate(MS.columns):
        for j, g in enumerate(cols):
            p = MT.loc[m, f'Ppaired_{g}']; ax.text(j, i, f'{M[i, j]:+.2f}{stars(p)}', ha='center', va='center', fontsize=5.2, color='white' if abs(M[i, j]) > 0.55 else 'black')
        ax.text(len(cols) - 0.4, i, f"Ex–C {fmt_p(MT.loc[m, 'P_Ex_vs_C'])}" + (f"\nH–M {fmt_p(MT.loc[m, 'P_HIIT_vs_MICT'])}" if MT.loc[m, 'P_HIIT_vs_MICT'] < 0.1 else ''), fontsize=4.8, va='center', ha='left')
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, fontsize=6); ax.set_yticks(range(len(MS.columns))); ax.set_yticklabels([f'{m} ({sum(1 for v in NET[level]["mod"].values() if v == m)})' for m in MS.columns], fontsize=6)
    ax.set_xlim(-0.5, len(cols) + 1.1); ax.tick_params(length=0); ax.spines[:].set_visible(False); ax.set_title('Module change, week 12 − baseline\n(baseline-SD units; * paired P < 0.05)', fontsize=6)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03); cb.set_label('Δ module score (SD units)', fontsize=5.5); cb.ax.tick_params(labelsize=5); return ax

def draw_spring_network(fig, spec, level, seed=3, label_fs=4.4, k_scale=3.4, min_dist=0.11):
    """Force-directed co-abundance network: layout from the positive edges only (negative edges drawn faintly), node colour =
    module (grey = not in a module of ≥ 4 taxa), node size ∝ mean abundance, labels repelled with leader lines, legend outside."""
    ax = fig.add_subplot(spec); ax.axis('off'); ax.set_aspect('equal'); G = network_graph(level); mod = NET[level]['mod']
    H = G.copy(); H.remove_nodes_from([n for n in G.nodes if G.degree(n) == 0]); nodes = list(H.nodes); n = len(nodes)
    mods = sorted(set(mod.values()), key=lambda s: int(s[1:])); mcol = dict(zip(mods, P5.MODCOL[:len(mods)]))
    cnt = D['counts'][level]; rel = (cnt / cnt.sum()).loc[nodes].mean(axis=1)
    Hp = nx.Graph(); Hp.add_nodes_from(nodes); Hp.add_weighted_edges_from([(u, v, abs(d['r'])) for u, v, d in H.edges(data=True) if d['r'] > 0])
    rng = np.random.default_rng(seed); cent = {m: np.array([np.cos(2 * np.pi * i / len(mods)), np.sin(2 * np.pi * i / len(mods))]) for i, m in enumerate(mods)}
    init = {v: cent.get(mod.get(v), np.zeros(2)) * 0.8 + rng.normal(0, 0.15, 2) for v in nodes}
    comps = sorted(nx.connected_components(Hp), key=len, reverse=True); main = list(comps[0]); small = [list(c) for c in comps[1:]]   # layout: largest positive component fills the plane
    pos = nx.spring_layout(Hp.subgraph(main), pos={v: init[v] for v in main}, weight='weight', k=k_scale / np.sqrt(len(main)), iterations=400, seed=seed, scale=1.0)
    for _ in range(300):                                                              # enforce a minimum node-to-node distance so tightly knit clusters stay readable
        moved = False
        for i, u in enumerate(main):
            for v in main[i + 1:]:
                d = pos[u] - pos[v]; dist = np.linalg.norm(d)
                if dist < min_dist:
                    step = (min_dist - dist) / 2 * (d / dist if dist > 1e-9 else rng.normal(0, 1, 2)); pos[u] = pos[u] + step; pos[v] = pos[v] - step; moved = True
        if not moved: break
    P = np.array([pos[v] for v in main]); lo, hi = P.min(axis=0), P.max(axis=0)
    for v in main: pos[v] = (pos[v] - (lo + hi) / 2) / np.maximum((hi - lo) / 2, 1e-9) * 1.1   # fill the plane: x and y re-scaled independently to [-1.1, 1.1]
    for i, c in enumerate(small):                                                     # small components and isolates (only negative edges) on an outer ring
        a = 2 * np.pi * i / len(small) + 0.3; cen = np.array([1.42 * np.cos(a), 1.42 * np.sin(a)])
        if len(c) == 1: pos[c[0]] = cen
        else:
            sub = nx.spring_layout(Hp.subgraph(c), weight='weight', seed=seed, scale=0.08 * np.sqrt(len(c)))
            for v in c: pos[v] = cen + sub[v]
    for u, v, d in sorted(H.edges(data=True), key=lambda e: e[2]['r']):
        ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color='#B2182B' if d['r'] > 0 else '#2166AC', lw=0.3 + 1.2 * abs(d['r']), alpha=0.5 if d['r'] > 0 else 0.15, zorder=1)
    size = {v: 12 + 70 * np.sqrt(rel[v] / rel.max()) for v in nodes}
    ax.scatter([pos[v][0] for v in nodes], [pos[v][1] for v in nodes], s=[size[v] for v in nodes], c=[mcol.get(mod.get(v), '#CCCCCC') for v in nodes], edgecolor='white', lw=0.4, zorder=3)
    cen0 = np.mean([pos[v] for v in main], axis=0); texts = []
    for v in nodes:                                                                   # initial label position: just outside the node, away from the centre of the main component
        d = pos[v] - cen0; d = d / (np.linalg.norm(d) + 1e-9); off = 0.045 + 0.0025 * np.sqrt(size[v])
        texts.append(ax.text(pos[v][0] + d[0] * off, pos[v][1] + d[1] * off, v.replace('Unclassified ', 'Uncl. '), fontsize=label_fs, ha='left' if d[0] >= 0 else 'right', va='bottom' if d[1] >= 0 else 'top', zorder=4, color='#222222'))
    ax.set_xlim(-1.55, 2.45); ax.set_ylim(-1.55, 1.55)
    repel_labels(ax, texts, [tuple(pos[v]) for v in nodes], n_iter=500, step=1.0, pad=0.5, obstacles=[(pos[v][0], pos[v][1], np.sqrt(size[v]) / 2 + 0.8) for v in nodes], bounds=(-1.55, 1.55, -1.55, 1.55))
    for t in texts:                                                                   # plain proxies were repelled; redraw them as rich text (italic runs, Illustrator-safe)
        rich_text(ax, *t.get_position(), t.get_text(), ha=t.get_ha(), va=t.get_va(), fontsize=label_fs, color='#222222', zorder=4); t.remove()
    h = [matplotlib.lines.Line2D([], [], marker='o', color=mcol[m], ls='none', ms=5, label=f'{m} ({sum(1 for t in mod.values() if t == m)} taxa)') for m in mods]
    h += [matplotlib.lines.Line2D([], [], marker='o', color='#CCCCCC', ls='none', ms=5, label='not in a module (< 4 taxa)'), matplotlib.lines.Line2D([], [], color='#B2182B', lw=1.2, label='positive SparCC r'),
          matplotlib.lines.Line2D([], [], color='#2166AC', lw=1.2, alpha=0.5, label='negative SparCC r'), matplotlib.lines.Line2D([], [], marker='o', color='#777777', ls='none', ms=3, label='node size = mean abundance')]
    ax.legend(handles=h, loc='upper left', bbox_to_anchor=(1.62, 1.5), bbox_transform=ax.transData, fontsize=5, handlelength=1, labelspacing=0.35, frameon=False, borderaxespad=0); return ax, pos

def draw_module_clinical_clustered(fig, spec, level, rho_min=0.3, p_max=0.05, subset=None):
    """Module change vs clinical change (Spearman, all 43 participants): clinical variables are kept when any module reaches
    |ρ| ≥ rho_min or P < p_max, and ordered by hierarchical clustering of their correlation profiles; · P < 0.05, ● P < 0.01, * q < 0.1."""
    MS = NET[level]['MS']; sub = ids if subset is None else subset; LAB = dict(zip(CLN['dic_all'].Variable, CLN['dic_all'].Label))
    dM = pd.DataFrame(MS.loc['A' + sub].values - MS.loc['B' + sub].values, index=sub, columns=MS.columns)
    dC = pd.concat([CLN['delta'].loc[sub, [v for v in CLN['dic_all'].Variable if v in CLN['delta'].columns]], CLN['idx_delta'].loc[sub]], axis=1)
    rho, pv = spearman_matrix(dM.values, dC.values); R = pd.DataFrame(rho, index=MS.columns, columns=dC.columns); P = pd.DataFrame(pv, index=MS.columns, columns=dC.columns)
    Q = pd.DataFrame(bh(P.values.ravel()).reshape(P.shape), index=P.index, columns=P.columns)
    keep = [c for c in R.columns if (R[c].abs() >= rho_min).any() or (P[c] < p_max).any()]; R, P, Q = R[keep], P[keep], Q[keep]
    if len(keep) > 2:
        Zl = linkage(R.T.values, 'average', metric='correlation'); order = dendrogram(Zl, no_plot=True)['leaves']; R, P, Q = R.iloc[:, order], P.iloc[:, order], Q.iloc[:, order]
    ax = fig.add_subplot(spec); im = ax.imshow(R.values, cmap='RdBu_r', vmin=-0.6, vmax=0.6, aspect='auto')
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            p, q = P.values[i, j], Q.values[i, j]
            if q < 0.1: ax.text(j, i, '*', ha='center', va='center', fontsize=7, fontweight='bold')
            elif p < 0.01: ax.text(j, i, '●', ha='center', va='center', fontsize=4.5)
            elif p < 0.05: ax.text(j, i, '·', ha='center', va='center', fontsize=8, fontweight='bold')
    ax.set_xticks(range(R.shape[1])); ax.set_xticklabels([LAB.get(c, c) for c in R.columns], rotation=60, ha='right', fontsize=5.2, rotation_mode='anchor')
    ax.set_yticks(range(R.shape[0])); ax.set_yticklabels([f'Δ {m}' for m in R.index], fontsize=6.5); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02); cb.set_label('Spearman ρ\n(Δ module vs Δ clinical, n = 43)', fontsize=5.5); cb.ax.tick_params(labelsize=5)
    return ax, R, P

def network_graph(level):
    E = NET[level]['E']; G = nx.Graph(); G.add_nodes_from(NET[level]['R'].index)
    for _, r in E.iterrows(): G.add_edge(r.taxon1, r.taxon2, r=r.sparcc_r)
    return G

if __name__ == '__main__':
    for lv in ['Genus', 'Species']:
        fig = new_fig(175, 115); draw_circular_dendrogram(fig, fig.add_gridspec(1, 1, left=0, right=1, top=1, bottom=0)[0], lv); save_panel(fig, f'Fig3A_dendrogram_annotated_{CLUSTER_METHOD}_{lv}')
        fig = new_fig(175, 115); draw_circular_dendrogram(fig, fig.add_gridspec(1, 1, left=0, right=1, top=1, bottom=0)[0], lv, ring4='mw_week12'); save_panel(fig, f'Fig3A_alt_dendrogram_annotated_{CLUSTER_METHOD}_wilcoxon_week12_{lv}')
        for m in ['spearman', 'partial']:
            CL_bak = CL[lv]; CL[lv] = cluster(lv, m); fig = new_fig(175, 115); draw_circular_dendrogram(fig, fig.add_gridspec(1, 1, left=0, right=1, top=1, bottom=0)[0], lv); save_panel(fig, f'Fig3A_alt_dendrogram_annotated_{m}_{lv}'); CL[lv] = CL_bak
        G = network_graph(lv)
        fig = new_fig(180, 140); draw_spring_network(fig, fig.add_gridspec(1, 1, left=0, right=1, top=1, bottom=0)[0], lv, label_fs=3.8 if lv == 'Species' else 4.6, k_scale=4.0 if lv == 'Species' else 3.4); save_panel(fig, f'Fig3B_network_spring_{lv}')
        fig = new_fig(120, 120); P5.draw_network(fig, fig.add_gridspec(1, 1)[0], G, NET[lv]['mod'], NET[lv]['R'], lv, 'circular', label_fs=4.4 if lv == 'Species' else 5); save_panel(fig, f'Fig3B_alt_network_circular_{lv}')
        fig = new_fig(80, 42); draw_module_delta_heatmap(fig, fig.add_gridspec(1, 1)[0], lv); save_panel(fig, f'Fig3C_module_delta_heatmap_{lv}')
        fig = new_fig(180, 45); draw_module_clinical_clustered(fig, fig.add_gridspec(1, 1)[0], lv); save_panel(fig, f'Fig4G_module_clinical_heatmap_clustered_{lv}')
    print('network v2 panels written')
