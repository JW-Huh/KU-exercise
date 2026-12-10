"""p24_cochange.py — do the co-occurrence clusters (Fig. 3A; SparCC on 86 pooled samples, i.e. mostly between-person structure)
also move together WITHIN persons over the 12 weeks?  Species level, the 71 dendrogram taxa.

Co-change correlation = Spearman ρ between taxa of the within-person change ΔCLR (week 12 − baseline), n = 43 participants (arm-blind).
(1) Mirror heat map, taxa in dendrogram order: lower triangle = co-occurrence (SparCC r), upper triangle = co-change (Δ Spearman ρ).
(2) Block means of co-change ρ (within C1, C2, C3; between pairs) against a taxon-label permutation null (cluster sizes kept,
    correlation matrix kept → tests whether the cluster partition captures co-change beyond chance; 5,000 permutations).
(3) Every taxon pair: co-occurrence r vs co-change ρ (within- vs between-cluster pairs).
(4) De-novo clustering of the co-change matrix (Ward, k = 2..8) with participant-bootstrap Jaccard stability (Hennig 2007; ≥ 0.6
    stable, < 0.5 dissolved) and agreement with the co-occurrence clusters (ARI) — reported in the table.
Outputs: panels Fig3_alt_cochange_*; 09_output/24_cochange_*.tsv."""
import pickle
from p00_setup import *
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score, silhouette_score
from matplotlib.gridspec import GridSpecFromSubplotSpec

LEVEL = 'Species'; NPERM = 5000; NBOOT = 300
D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLU = pickle.load(open(f'{OUT}/_clusters.pkl', 'rb'))[LEVEL]
ids = D['subj'].index; grp = D['subj'].Group.values
Rco = pd.read_csv(f'{OUT}/16_corr_sparcc_{LEVEL}.tsv', sep='\t', index_col=0)
taxa = list(Rco.index); lab = np.array([CLU['labels'][t] for t in taxa]); CLS = sorted(set(lab) - {'unassigned'})
X = D['clr'][LEVEL]; dX = pd.DataFrame(X.loc['A' + ids, taxa].values - X.loc['B' + ids, taxa].values, index=ids, columns=taxa)
Rch = pd.DataFrame(stats.spearmanr(dX.values).statistic, index=taxa, columns=taxa)
PAIRS = [(a, b) for i, a in enumerate(CLS) for b in CLS[i:]]

def block_means(R, lab):
    out = {}
    for a, b in PAIRS:
        ia, ib = np.where(lab == a)[0], np.where(lab == b)[0]; S = R[np.ix_(ia, ib)]
        out[f'{a}–{b}'] = S[np.triu_indices(len(ia), 1)].mean() if a == b else S.mean()
    return out
obs = block_means(Rch.values, lab); rng = np.random.default_rng(11)
null = pd.DataFrame([block_means(Rch.values, rng.permutation(lab)) for _ in range(NPERM)])
BT = pd.DataFrame([dict(block=k, within=k.split('–')[0] == k.split('–')[1], rho=v, null_lo=np.percentile(null[k], 2.5), null_med=np.median(null[k]), null_hi=np.percentile(null[k], 97.5),
                        P=min(1, 2 * min(((null[k] >= v).sum() + 1) / (NPERM + 1), ((null[k] <= v).sum() + 1) / (NPERM + 1)))) for k, v in obs.items()])
for G, m in [('Control', grp == 'Control'), ('MICT', grp == 'MICT'), ('HIIT', grp == 'HIIT'), ('Exercise', grp != 'Control')]:
    bm = block_means(stats.spearmanr(dX.values[m]).statistic, lab); BT[f'rho_{G}'] = [bm[k] for k in BT.block]
write_table(BT, '24_cochange_block_tests')
iu = np.triu_indices(len(taxa), 1); PR = pd.DataFrame({'taxon1': np.array(taxa)[iu[0]], 'taxon2': np.array(taxa)[iu[1]], 'cl1': lab[iu[0]], 'cl2': lab[iu[1]],
                                                    'r_cooccurrence': Rco.values[iu], 'rho_cochange': Rch.values[iu]})
PR['same_cluster'] = PR.cl1 == PR.cl2; write_table(PR, '24_cochange_pairs')
R_PAIR = stats.spearmanr(PR.r_cooccurrence, PR.rho_cochange)

# de-novo clustering of the co-change matrix + stability
def cut(M, k):
    R = stats.spearmanr(M).statistic; Dm = np.sqrt(np.clip(2 * (1 - R), 0, None)); np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'ward'); return fcluster(Z, k, 'maxclust'), Dm
rows = []
for k in range(2, 7):
    l0, Dm = cut(dX.values, k); boots = [cut(dX.values[rng.integers(0, len(ids), len(ids))], k)[0] for _ in range(NBOOT)]
    for c in np.unique(l0):
        A = set(np.where(l0 == c)[0]); J = [max(len(A & set(np.where(b == cc)[0])) / len(A | set(np.where(b == cc)[0])) for cc in np.unique(b)) for b in boots]
        rows.append(dict(k=k, cluster=c, n_taxa=len(A), jaccard_median=np.median(J), silhouette=silhouette_score(Dm, l0, metric='precomputed'), ARI_vs_cooccurrence=adjusted_rand_score(lab, l0),
                         composition='; '.join(f'{cc}:{sum(lab[list(A)] == cc)}' for cc in CLS)))
DN = pd.DataFrame(rows); write_table(DN, '24_cochange_denovo_clusters')

# ---------------------------------------------------------------- figure
def draw_mirror(ax, fs=5.5):
    order = dendrogram(linkage(squareform(np.sqrt(np.clip(2 * (1 - Rco.values), 0, None)) * (1 - np.eye(len(taxa))), checks=False), 'ward'), no_plot=True)['leaves']
    o = np.array(order); M = np.full((len(o), len(o)), np.nan); A, B = Rco.values[np.ix_(o, o)], Rch.values[np.ix_(o, o)]
    lo, up = np.tril_indices(len(o), -1), np.triu_indices(len(o), 1); M[lo] = A[lo] / np.abs(A[lo]).max() * 0.6; M[up] = B[up]   # co-occurrence rescaled to the co-change range for one colour bar
    im = ax.imshow(M, cmap='RdBu_r', vmin=-0.6, vmax=0.6, interpolation='nearest')
    lo_ = lab[o]
    for i, c in enumerate(lo_):
        ax.add_patch(matplotlib.patches.Rectangle((-3.2, i - 0.5), 2.2, 1, color=CLU['colors'].get(c, '#999999'), clip_on=False, lw=0))
        ax.add_patch(matplotlib.patches.Rectangle((i - 0.5, -3.2), 1, 2.2, color=CLU['colors'].get(c, '#999999'), clip_on=False, lw=0))
    for c in CLS:   # cluster block outlines
        idx = np.where(lo_ == c)[0]; a, b = idx.min() - 0.5, idx.max() + 0.5
        ax.add_patch(matplotlib.patches.Rectangle((a, a), b - a, b - a, fill=False, ec='black', lw=0.7))
        ax.text((a + b) / 2, -4.2, c, ha='center', va='bottom', fontsize=fs + 0.5, fontweight='bold', color=CLU['colors'][c])
    ax.set_xticks([]); ax.set_yticks([]); ax.spines[:].set_visible(False)
    ax.text(0.0, -0.03, 'upper triangle: co-change (Spearman ρ of ΔCLR, n = 43)\nlower triangle: co-occurrence (SparCC r, 86 samples; scaled to max |r| = 0.6)', transform=ax.transAxes, fontsize=fs - 1, ha='left', va='top', color='#444444')
    cb = plt.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label('ρ / scaled r', fontsize=fs - 0.5); cb.ax.tick_params(labelsize=fs - 1)
    return ax

def draw_blocks(ax, fs=5.5):
    T = BT.sort_values(['within', 'block'], ascending=[False, True]).reset_index(drop=True)
    for i, r in T.iterrows():
        ax.plot([r.null_lo, r.null_hi], [i, i], color='#C8C8C8', lw=3.5, solid_capstyle='butt', zorder=1)
        a, b = r.block.split('–'); col = CLU['colors'][a] if a == b else '#444444'
        ax.scatter(r.rho, i, s=22, color=col, edgecolor='black', lw=0.4, zorder=3, marker='o' if a == b else 'D')
        ax.text(0.27, i, fmt_p(r.P), fontsize=fs - 0.8, va='center', ha='left', fontweight='bold' if r.P < 0.05 else 'normal')
    ax.axvline(0, color='black', lw=0.5); ax.set_yticks(range(len(T))); ax.set_yticklabels([('within ' if w else 'between ') + b for b, w in zip(T.block, T.within)], fontsize=fs)
    ax.set_xlim(-0.12, 0.34); ax.invert_yaxis(); ax.tick_params(axis='x', labelsize=fs - 0.5)
    ax.set_xlabel('mean co-change ρ (ΔCLR, n = 43)', fontsize=fs); ax.set_title('Do co-occurrence clusters\nchange together within persons?', fontsize=fs + 0.3)
    ax.text(0.0, -0.2, 'grey bar = 95 % range of a taxon-label permutation null', transform=ax.transAxes, fontsize=fs - 1.2, color='#666666', ha='left', va='top')

def draw_pairs(ax, fs=5.5):
    for same, col, nm, z in [(False, '#B5B5B5', 'between-cluster pairs', 1), (True, '#2B2B2B', 'within-cluster pairs', 2)]:
        m = PR.same_cluster == same; ax.scatter(PR.r_cooccurrence[m], PR.rho_cochange[m], s=2.5, color=col, alpha=0.6, lw=0, zorder=z, label=nm)
    ax.axhline(0, color='#888888', lw=0.4); ax.axvline(0, color='#888888', lw=0.4)
    ax.text(0.03, 0.97, f'{len(PR)} taxon pairs\nρ = {R_PAIR.statistic:.2f}, {fmt_p(R_PAIR.pvalue)}', transform=ax.transAxes, fontsize=fs - 0.5, va='top')
    ax.set_xlabel('co-occurrence (SparCC r)', fontsize=fs); ax.set_ylabel('co-change (Spearman ρ of ΔCLR)', fontsize=fs); ax.tick_params(labelsize=fs - 0.5)
    ax.legend(loc='lower right', fontsize=fs - 1, frameon=False, markerscale=2.5, handletextpad=0.1)

# ---------------------------------------------------------------- Fig. 3A: annotated mirror heat map (stand-alone, with taxon labels)
import p16_networks2 as N16
def draw_mirror_annotated(fig, spec, fs=3.6, track_w=1.0):
    """Lower triangle = co-occurrence (SparCC r, 86 samples), upper triangle = co-change (Spearman ρ of ΔCLR, n = 43); taxa in the
    Fig. 3A dendrogram order.  Annotation tracks (left of rows and above columns, inside → out): cluster, phylum, family, reported SCFA
    product, log2FC exercise vs control at week 12 (baseline-adjusted ANCOVA; tier markers as in the dendrogram).  Legend at right."""
    Zc = linkage(squareform(np.sqrt(np.clip(2 * (1 - Rco.values), 0, None)) * (1 - np.eye(len(taxa))), checks=False), 'ward')
    o = np.array(dendrogram(Zc, no_plot=True)['leaves']); n = len(o); tx = [taxa[i] for i in o]; lo_ = lab[o]
    A, B = Rco.values[np.ix_(o, o)], Rch.values[np.ix_(o, o)]; M = np.full((n, n), np.nan); li, ui = np.tril_indices(n, -1), np.triu_indices(n, 1)
    M[li] = A[li] / np.abs(A[li]).max() * 0.6; M[ui] = B[ui]
    ax = fig.add_subplot(spec); im = ax.imshow(M, cmap='RdBu_r', vmin=-0.6, vmax=0.6, interpolation='nearest')
    DA = N16.DA[N16.DA.level == LEVEL].set_index('feature'); l2 = lambda e: np.clip(e / np.log(2), -N16.LOG2FC_MAX, N16.LOG2FC_MAX)
    def tracks(t):
        ph = N16.tax_of(t, LEVEL, 'Phylum'); fa = N16.tax_of(t, LEVEL, 'Family_label'); sc = N16.scfa_flag(t, LEVEL)
        est = DA.est_Ex_vs_C.get(t, np.nan); p = DA.P_Ex_vs_C.get(t, 1.0)
        return [(CLU['colors'].get(CLU['labels'][t], '#999999'), ''), (N16.PHYLUM_COL.get(ph, N16.OTHER_COL), ''), (N16.DENDRO_FAMILY_COL.get(fa, N16.OTHER_COL), ''),
                (N16.SCFA_COL.get(sc, '#F0F0F0'), ''), (N16.LOG2FC_CMAP((l2(est) + N16.LOG2FC_MAX) / (2 * N16.LOG2FC_MAX)) if np.isfinite(est) else '#F0F0F0', N16.ring4_marker(p) if np.isfinite(est) else '')], est
    NT = 5; gap = 0.6; w = track_w; x_tr = n - 0.5 + gap; x_lab = x_tr + NT * w + 0.8          # tracks to the right of the matrix, then the names
    for i, t in enumerate(tx):
        tr, est = tracks(t)
        for k, (col, mk) in enumerate(tr):
            x0 = x_tr + k * w; ax.add_patch(matplotlib.patches.Rectangle((x0, i - 0.5), w, 1, color=col, clip_on=False, lw=0))
            if mk: ax.text(x0 + w / 2, i, mk, fontsize=fs - 0.6 if mk != '*' else fs + 1.2, color='white' if abs(l2(est)) > 1 else 'black', clip_on=False, ha='center', va='center' if mk != '*' else 'center_baseline')
        N16.rich_text(ax, x_lab, i, t, ha='left', va='center', fontsize=fs, color=CLU['colors'].get(CLU['labels'][t], '#777777'), clip_on=False)
    for c in CLS:
        idx = np.where(lo_ == c)[0]; a, b = idx.min() - 0.5, idx.max() + 0.5; ax.add_patch(matplotlib.patches.Rectangle((a, a), b - a, b - a, fill=False, ec='black', lw=0.7))
        ax.text(-1.0, (a + b) / 2, c, ha='right', va='center', fontsize=fs + 1.5, fontweight='bold', color=CLU['colors'][c], clip_on=False)
        ax.text((a + b) / 2, -1.0, c, ha='center', va='bottom', fontsize=fs + 1.5, fontweight='bold', color=CLU['colors'][c], clip_on=False)
    names = ['cluster', 'phylum', 'family', 'SCFA', 'log₂FC']
    for k, nm in enumerate(names): ax.text(x_tr + k * w + w / 2, -1.0, nm, rotation=90, ha='center', va='bottom', fontsize=fs - 0.4, color='#444444', clip_on=False)
    ax.set_xticks([]); ax.set_yticks([]); ax.spines[:].set_visible(False); ax.set_xlim(-0.5, n - 0.5); ax.set_ylim(n - 0.5, -0.5)
    ax.text(0, n + 1.2, 'upper triangle: co-change (Spearman ρ of ΔCLR within persons, n = 43)\nlower triangle: co-occurrence (SparCC r, 86 samples; scaled to max |r| = 0.6)', fontsize=fs + 0.2, ha='left', va='top', color='#444444', clip_on=False)
    # legend column (rich_legend) to the right of the row labels
    lx = x_lab + 30; up = lambda s: [(s, False)]; GAP = (None, None, None)
    phyla = sorted({N16.tax_of(t, LEVEL, 'Phylum') for t in taxa}, key=lambda p: -sum(N16.tax_of(t, LEVEL, 'Phylum') == p for t in taxa)); fams = pd.Series([N16.tax_of(t, LEVEL, 'Family_label') for t in taxa]).value_counts()
    E = [(None, up('Cluster (SparCC r, Ward)'), True)] + [(CLU['colors'][c], up(f'{c} ({(lab == c).sum()})'), False) for c in CLS]
    E += [GAP, (None, up('Phylum'), True)] + [(N16.PHYLUM_COL.get(p, N16.OTHER_COL), up(p), False) for p in phyla]
    E += [GAP, (None, up('Family (n taxa)'), True)]
    for k, (gname, gcols) in enumerate(list(N16.DENDRO_FAMILY_GROUPS.items()) + [('other', {})]):
        present = [f for f in fams.index if (f in gcols) or (gname == 'other' and f not in N16.DENDRO_FAMILY_COL)]
        if not present: continue
        if k: E.append(GAP)
        E += [(N16.DENDRO_FAMILY_COL.get(f, N16.OTHER_COL), up(f'{N16.fam_short(f)} ({fams[f]})'), False) for f in present]
    E += [GAP, (None, up('Reported SCFA production'), True), (N16.SCFA_COL['butyrate'], up('butyrate producer'), False), (N16.SCFA_COL['propionate'], up('propionate producer'), False)]
    y_end = N16.rich_legend(ax, E, lx, -0.5, transform=ax.transData, fontsize=fs + 0.3, patch_w=5, gap=0.8, text_pad=2)
    def y_at(pts): return ax.transData.inverted().transform((0, ax.transData.transform((lx, -0.5))[1] + pts * fig.dpi / 72))[1]
    yt = y_end - 16; t4 = 'log₂FC, exercise vs control, week 12\n(baseline-adjusted ANCOVA on CLR abundance;\n* P < 0.1, ○ P < 0.05, ● P < 0.01)'
    ax.text(lx, y_at(yt), t4, fontsize=fs + 0.3, va='top', ha='left', linespacing=1.3)
    bar_w = ax.transData.inverted().transform((ax.transData.transform((lx, 0))[0] + 20 * (fs + 0.3) * fig.dpi / 72, 0))[0] - lx
    hbar = abs(y_at(4) - y_at(0)); cax = ax.inset_axes([lx, y_at(yt - 3 * (fs + 0.3) * 1.3 - 9), bar_w, hbar], transform=ax.transData)
    cb = matplotlib.colorbar.ColorbarBase(cax, cmap=N16.LOG2FC_CMAP, norm=matplotlib.colors.Normalize(-N16.LOG2FC_MAX, N16.LOG2FC_MAX), orientation='horizontal', ticks=[-2, -1, 0, 1, 2]); cb.outline.set_linewidth(0.3); cax.tick_params(labelsize=fs - 0.2, length=1.5, width=0.3, pad=1)
    yt2 = yt - 3 * (fs + 0.3) * 1.3 - 9 - 4 - 14; ax.text(lx, y_at(yt2), 'tile colour (both triangles)', fontsize=fs + 0.3, va='top', ha='left')
    cax2 = ax.inset_axes([lx, y_at(yt2 - (fs + 0.3) * 1.3 - 6), bar_w, hbar], transform=ax.transData)
    cb2 = matplotlib.colorbar.ColorbarBase(cax2, cmap='RdBu_r', norm=matplotlib.colors.Normalize(-0.6, 0.6), orientation='horizontal', ticks=[-0.6, -0.3, 0, 0.3, 0.6]); cb2.outline.set_linewidth(0.3); cax2.tick_params(labelsize=fs - 0.2, length=1.5, width=0.3, pad=1); cb2.set_label('ρ (co-change) / scaled r (co-occurrence)', fontsize=fs)
    return ax

if __name__ == '__main__':
    fig = new_fig(180, 70); gs = fig.add_gridspec(1, 3, left=0.03, right=0.985, top=0.86, bottom=0.2, wspace=0.7, width_ratios=[1.35, 0.9, 0.85])
    draw_mirror(fig.add_subplot(gs[0])); draw_blocks(fig.add_subplot(gs[1])); draw_pairs(fig.add_subplot(gs[2])); save_panel(fig, f'Fig3_alt_cochange_{LEVEL}')
    fig = new_fig(185, 125); draw_mirror_annotated(fig, fig.add_gridspec(1, 1, left=0.03, right=0.62, top=0.97, bottom=0.07)[0]); save_panel(fig, f'Fig3A_mirror_cochange_annotated_{LEVEL}')
    fig = new_fig(62, 58); draw_pairs(fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.95, bottom=0.17)[0])); save_panel(fig, f'Fig3B_cochange_pairs_{LEVEL}')
    print(BT.round(3).to_string(index=False)); print(DN.round(2).to_string(index=False)); print('pair-level', R_PAIR)
