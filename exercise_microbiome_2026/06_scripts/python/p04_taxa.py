"""p04_taxa.py — taxon-level differential abundance: paired Wilcoxon on CLR abundance within each arm, baseline-adjusted
ANCOVA contrasts (MICT−C, HIIT−C, Ex−C, HIIT−MICT), Mann–Whitney on participant-level changes (exercise vs control);
FDR (BH) within each taxonomic level and test family.  Panels: species/genus DA forest (Fig. 3D), paired boxes of the top
species (supplement); draw_barplot / draw_delta_heatmap are drawn into Fig. S13 by p10 / p12."""
import pickle
from p00_setup import *
from p01_import import LEVELS
from matplotlib.gridspec import GridSpecFromSubplotSpec
from scipy.cluster.hierarchy import linkage, leaves_list

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb'))
subj, sm, tax = D['subj'], D['sm'], D['tax']; ids = subj.index; grp = subj.Group

# ------------------------------------------------------------------ differential abundance at every level
def da_table(level):
    C = D['clr'][level]; cnt = D['counts'][level]; rel = D['rel'][level]; rows = []
    for f in C.columns:
        b = C.loc['B' + ids, f].values; a = C.loc['A' + ids, f].values; d = a - b
        r = dict(level=level, feature=f, prevalence=(cnt.loc[f] > 0).mean(), mean_rel_pct=rel[f].mean() * 100 if f in rel.columns else np.nan)
        for g in GROUPS + ['Exercise']:
            m = ((grp != 'Control') if g == 'Exercise' else (grp == g)).values
            pt = paired_test(a[m], b[m]); r[f'dCLR_{g}'] = pt['mean_change']; r[f'Ppaired_{g}'] = pt['p_wilcoxon']
            r[f'dCLR_lo_{g}'] = d[m].mean() - 1.96 * d[m].std(ddof=1) / np.sqrt(m.sum()); r[f'dCLR_hi_{g}'] = d[m].mean() + 1.96 * d[m].std(ddof=1) / np.sqrt(m.sum())
        res = ancova_contrasts(a, b, grp)
        for k, (est, se, lo, hi, p) in res.items(): r[f'est_{k}'] = est; r[f'lo_{k}'] = lo; r[f'hi_{k}'] = hi; r[f'P_{k}'] = p
        r['P_delta_ExC'] = stats.mannwhitneyu(d[(grp != 'Control').values], d[(grp == 'Control').values]).pvalue
        r['P_delta_HvM'] = stats.mannwhitneyu(d[(grp == 'HIIT').values], d[(grp == 'MICT').values]).pvalue
        rows.append(r)
    T = pd.DataFrame(rows)
    for c in [c for c in T.columns if c.startswith('P')]: T['q' + c[1:]] = bh(T[c])
    return T
DA = pd.concat([da_table(lv) for lv in LEVELS], ignore_index=True)
DA['taxonomy'] = ''
for lv in ['Family', 'Genus', 'Species']:
    lab = tax.drop_duplicates(f'{lv}_label').set_index(f'{lv}_label')
    m = DA.level == lv; DA.loc[m, 'taxonomy'] = [('; '.join(str(x) for x in lab.loc[f, ['Phylum', 'Class', 'Order', 'Family']].tolist() if pd.notna(x))) if f in lab.index else '' for f in DA.loc[m, 'feature']]
m = DA.level == 'ASV'; DA.loc[m, 'taxonomy'] = [tax.loc[f, 'Species_label'] + ' | ' + tax.loc[f, 'Genus_label'] for f in DA.loc[m, 'feature']]
write_table(DA, '04_differential_abundance_all_levels')
for lv in LEVELS:
    T = DA[DA.level == lv]
    print(lv, 'n', len(T), '| paired-Ex q<0.1:', (T.qpaired_Exercise < 0.1).sum(), 'P<0.05:', (T.Ppaired_Exercise < 0.05).sum(), '| ExC ANCOVA q<0.1:', (T.q_Ex_vs_C < 0.1).sum(), '| HvM q<0.1:', (T.q_HIIT_vs_MICT < 0.1).sum())

# selection rule for the taxa shown in Fig. 3 (species level) — edit here
def select_taxa(level, p_pair=0.05, min_abs_dclr=0.4, max_n=16):
    T = DA[DA.level == level].copy()
    T['score'] = -np.log10(T.Ppaired_Exercise)
    cand = T[(T.Ppaired_Exercise < p_pair) & (T.dCLR_Exercise.abs() >= min_abs_dclr)].sort_values('Ppaired_Exercise')
    cand = cand.head(max_n)
    cand['pattern'] = np.where((cand.Ppaired_Control < 0.05) & (np.sign(cand.dCLR_Control) == np.sign(cand.dCLR_Exercise)), 'time-associated (also in control)',
                      np.where((cand.P_Ex_vs_C < 0.05) | (cand.P_delta_ExC < 0.05), 'exercise-specific (differs from control)', 'within-exercise change'))
    return cand
SEL = {lv: select_taxa(lv) for lv in ['Genus', 'Species']}
write_table(pd.concat(SEL.values()), '04_selected_taxa_for_figure3')
print(SEL['Species'][['feature', 'dCLR_Exercise', 'Ppaired_Exercise', 'qpaired_Exercise', 'dCLR_Control', 'Ppaired_Control', 'P_Ex_vs_C', 'P_delta_ExC', 'pattern']].round(3).to_string())
pickle.dump(dict(DA=DA, SEL=SEL), open(f'{OUT}/_taxa.pkl', 'wb'))

# ================================================================ FIGURE 3 PANELS ===============================
PAL12 = ['#4E79A7', '#F28E2B', '#E15759', '#76B7B2', '#59A14F', '#EDC948', '#B07AA1', '#FF9DA7', '#9C755F', '#BAB0AC', '#86BCB6', '#D37295', '#A0CBE8', '#FFBE7D']

def draw_barplot(fig, spec, level='Genus', ntop=12, highlight=None, legend_cols=1):
    """Mean relative abundance (rarefied) per group x time; top-n taxa, remaining pooled as 'Others'.
    Taxa in `highlight` (list) are shown in bold with an arrow (direction of change in exercisers)."""
    ax = fig.add_subplot(spec); rel = D['rel'][level]
    mean = {}
    for g in GROUPS:
        for t in ['Before', 'After']:
            s = sm.index[(sm.Group == g) & (sm.Time == t)]; mean[(g, t)] = rel.loc[s].mean()
    M = pd.DataFrame(mean); M.columns = [f'{g}\n{t}' for g, t in M.columns]
    order = M.mean(axis=1).sort_values(ascending=False)
    top = [f for f in order.index if not f.startswith('Unclassified')][:ntop]
    if highlight:
        for h in highlight:
            if h in M.index and h not in top: top.append(h)
    uncl = [f for f in M.index if f.startswith('Unclassified')]
    rowsM = pd.concat([M.loc[top], pd.DataFrame({'Unclassified': M.loc[uncl].sum()}).T, pd.DataFrame({'Others': M.drop(top + uncl).sum()}).T])
    x = np.array([0, 1, 2.5, 3.5, 5, 6]); bottom = np.zeros(len(x)); cols = [PAL12[i % len(PAL12)] for i in range(len(top))] + ['#D9D9D9', '#BDBDBD']
    for i, (f, row) in enumerate(rowsM.iterrows()):
        ax.bar(x, row.values * 100, bottom=bottom, width=0.85, color=cols[i], edgecolor='white', lw=0.3, label=f); bottom += row.values * 100
    ax.set_xticks(x); ax.set_xticklabels(['Before', 'After'] * 3, fontsize=6)
    for j, g in enumerate(GROUPS): ax.text(x[2 * j] + 0.5, 101, g, ha='center', va='bottom', fontsize=7, fontweight='bold', color=COL[g])
    ax.set_ylabel('Mean relative abundance (%)'); ax.set_ylim(0, 100)
    T = DA[DA.level == level].set_index('feature'); entries = []                      # manual legend (rich text: italic genus names, bold highlights)
    for f, c in list(zip(rowsM.index, cols))[::-1]:
        if f in ('Others', 'Unclassified'): entries.append((c, [(f, False)], False)); continue
        runs = taxon_runs(f); bold = bool(highlight and f in highlight)
        if bold: arrow = '↑' if T.loc[f, 'dCLR_Exercise'] > 0 else '↓'; runs = runs + [(f'  {arrow} ({fmt_p(T.loc[f, "Ppaired_Exercise"])})', False)]
        entries.append((c, runs, bold))
    rich_legend(ax, entries, 1.02, 1.0, fontsize=5.5, patch_w=6.5, patch_h=6, gap=0.9, ncol=legend_cols, col_w=95)
    return ax

def draw_da_forest(fig, spec, level='Species', sel=None, show_ancova=True):
    """Lollipop/forest of mean ΔCLR (95% CI) per arm for the selected taxa + control-referenced ANCOVA P (Ex vs C)."""
    sel = sel if sel is not None else SEL[level]; ax = fig.add_subplot(spec); n = len(sel); y = np.arange(n)[::-1]
    off = {'Control': 0.26, 'MICT': 0, 'HIIT': -0.26}
    for i, (_, r) in enumerate(sel.iterrows()):
        for g in GROUPS:
            yy = y[i] + off[g]; ax.plot([r[f'dCLR_lo_{g}'], r[f'dCLR_hi_{g}']], [yy, yy], color=COL[g], lw=0.8)
            ax.scatter([r[f'dCLR_{g}']], [yy], marker=MARK[g], s=13, facecolor=COL[g] if r[f'Ppaired_{g}'] < 0.05 else 'white', edgecolor=COL[g], lw=0.8, zorder=3)
        if show_ancova:
            ax.text(1.02, y[i], f"{fmt_p(r.P_Ex_vs_C)}", transform=ax.get_yaxis_transform(), fontsize=5.2, va='center', color='#444444', fontweight='bold' if r.P_Ex_vs_C < 0.05 else 'normal')
    taxon_ticklabels(ax, y, list(sel.feature), fontsize=6); ax.axvline(0, ls='--', lw=0.6, color='black')
    ax.set_xlabel('Change in CLR abundance, week 12 − baseline\n(mean, 95% CI; filled: paired Wilcoxon P < 0.05)', fontsize=6)
    if show_ancova: ax.text(1.02, 1.01, 'Exercise vs control\n(ANCOVA P)', transform=ax.transAxes, fontsize=5.2, va='bottom', color='#444444')
    h = [matplotlib.lines.Line2D([], [], marker=MARK[g], color=COL[g], ls='none', ms=4, label=g) for g in GROUPS]
    ax.legend(handles=h, loc='lower right', fontsize=5.5, handlelength=1); ax.set_ylim(-0.7, n - 0.3); ax.tick_params(axis='y', length=0)
    return ax

def draw_delta_heatmap(fig, spec, level='Species', sel=None, zcap=3):
    """Participant x taxon heatmap of ΔCLR (z-scored per taxon), participants grouped by arm (ordered by clustering within arm)."""
    sel = sel if sel is not None else SEL[level]; C = D['clr'][level]; feats = list(sel.feature)
    dlt = pd.DataFrame(C.loc['A' + ids, feats].values - C.loc['B' + ids, feats].values, index=ids, columns=feats)
    Z = (dlt - dlt.mean()) / dlt.std(ddof=1); Z = Z.clip(-zcap, zcap)
    # order taxa by clustering, participants within group by clustering
    ro = leaves_list(linkage(Z.T.values, 'average', metric='euclidean')) if len(feats) > 2 else range(len(feats))
    feats_o = [feats[i] for i in ro]; cols_o = []; bounds = []
    for g in GROUPS:
        m = list(ids[grp == g]); sub = Z.loc[m]
        o = leaves_list(linkage(sub.values, 'average', metric='euclidean')); cols_o += [m[i] for i in o]; bounds.append(len(cols_o))
    gs = GridSpecFromSubplotSpec(2, 1, subplot_spec=spec, height_ratios=[1.3, 20], hspace=0.04)
    axg = fig.add_subplot(gs[0]); ax = fig.add_subplot(gs[1])
    im = ax.imshow(Z.loc[cols_o, feats_o].T.values, cmap='RdBu_r', vmin=-zcap, vmax=zcap, aspect='auto', interpolation='nearest')
    start = 0
    for g, b in zip(GROUPS, bounds):
        axg.add_patch(matplotlib.patches.Rectangle((start - 0.5, 0), b - start, 1, color=COL[g])); axg.text((start + b - 1) / 2, 0.5, g, ha='center', va='center', fontsize=6, color='white', fontweight='bold')
        if b < len(cols_o): ax.axvline(b - 0.5, color='white', lw=1.5)
        start = b
    axg.set_xlim(-0.5, len(cols_o) - 0.5); axg.set_ylim(0, 1); axg.axis('off')
    taxon_ticklabels(ax, range(len(feats_o)), list(feats_o), fontsize=6, pad=2); ax.set_xticks([]); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    ax.set_xlabel('Participants (clustered within arm)', fontsize=6)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label('Δ CLR (z-score per taxon)', fontsize=6); cb.ax.tick_params(labelsize=5.5)
    return ax

def draw_paired_taxon(fig, spec, level, feature, groups=('Control', 'MICT', 'HIIT')):
    """Before/after CLR abundance of one taxon per arm (boxes + paired lines)."""
    ax = fig.add_subplot(spec); C = D['clr'][level]; T = DA[(DA.level == level) & (DA.feature == feature)].iloc[0]; pos = 0; ticks = []; tl = []
    for g in groups:
        m = ids[(grp != 'Control') if g == 'Exercise' else (grp == g)]; b = C.loc['B' + m, feature].values; a = C.loc['A' + m, feature].values; x0, x1 = pos, pos + 1
        for y0, y1 in zip(b, a): ax.plot([x0, x1], [y0, y1], color=COL[g], lw=0.5, alpha=0.45)
        bp = ax.boxplot([b, a], positions=[x0, x1], widths=0.55, showfliers=False, patch_artist=True, zorder=2, medianprops=dict(color='black', lw=0.9), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6), boxprops=dict(lw=0.6))
        bp['boxes'][0].set(facecolor='white', edgecolor=COL[g]); bp['boxes'][1].set(facecolor=COL[g], edgecolor=COL[g], alpha=0.55)
        ax.scatter([x0] * len(b), b, s=6, facecolor='white', edgecolor=COL[g], lw=0.5, zorder=3); ax.scatter([x1] * len(a), a, s=6, color=COL[g], zorder=3)
        ax.text((x0 + x1) / 2, 1.0, fmt_p(T[f'Ppaired_{g}']), transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=5.5)
        ticks += [x0, x1]; tl += ['Before', 'After']; pos += 2.6
    ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=5.5); ax.set_ylabel('CLR abundance', fontsize=6); rich_text(ax, 0.5, 1.0, feature, ha='center', va='bottom', fontsize=6.5, transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, x=0, y=10, units='points'))
    return ax

if __name__ == '__main__':
    for lv in ['Species', 'Genus']:
        fig = new_fig(100, 20 + 4.2 * len(SEL[lv])); draw_da_forest(fig, fig.add_gridspec(1, 1)[0], lv); save_panel(fig, f'Fig3D_DA_forest_{lv}')
    # paired panels for the top species
    top = list(SEL['Species'].feature[:8]); fig = new_fig(180, 80); gs = fig.add_gridspec(2, 4, hspace=0.6, wspace=0.4)
    for i, f in enumerate(top): draw_paired_taxon(fig, gs[i // 4, i % 4], 'Species', f)
    save_panel(fig, 'FigS_paired_species_top8', folder=SFIGS)
    print('Figure 3 taxon panels written')
