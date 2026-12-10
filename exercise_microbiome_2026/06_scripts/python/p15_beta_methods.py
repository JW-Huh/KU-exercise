"""p15_beta_methods.py — beta diversity, one figure per method, never pooled across methods.

Three transformations/distances are carried in parallel and each gets the SAME set of panels (genus level main; species as alt):
  1. CLR + Euclidean (Aitchison)            2. robust CLR (zeros left unimputed) + Euclidean         3. rarefied counts + Bray–Curtis
Panels per method x level:
  A  PCoA of the WEEK-12 samples only (Control / MICT / HIIT; centroids + 68 % ellipses) on the two axes most associated with exercise,
     with the week-12 group PERMANOVA.
  B  PCo1–10: variance explained (left) and −log10 P of the association with exercise (right) — baseline-adjusted ANCOVA of the
     week-12 score (week 12 ~ baseline + group); version 1: pooled exercise vs control; version 2: MICT vs control and HIIT vs control.
     Colour: fills only, one colour family per contrast (pooled = 'Exercise' colour, MICT orange, HIIT purple), three tints:
     full colour P < 0.05, mid tint P < 0.1, pale tint n.s. (SHADE); no grey.
  C  Forest: HIIT − control and MICT − control at week 12 (ANCOVA estimate, axis-SD units, 95 % CI) for PCo1–10; filled = P < 0.05.
  D  Representative species of the exercise-associated axes (P < 0.1): abundant, prevalent species whose CLR abundance correlates
     with the axis score; heat-map of Spearman ρ with each species' own exercise-vs-control ANCOVA marked.
Outputs: 09_output/15_pco_week12_ancova.tsv, 15_pco_representative_species.tsv; panels Fig2_<method>_<level>_{A,B,C,D}_... (+ A_alt, B_alt) and
         04_supplementary_figures/Fig2_<method>_<level>_assembled_ABCD (Fig. 2 proper, with E, is assembled in p09)."""
import pickle, sys
from p00_setup import *
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Ellipse

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); DV = pickle.load(open(f'{OUT}/_diversity.pkl', 'rb')); CLN = pickle.load(open(f'{OUT}/_clinical.pkl', 'rb'))
subj, sm, tax = D['subj'], D['sm'], D['tax']; ids = subj.index; grp = subj.Group; DIST, PCO = DV['DIST'], DV['PCO']
METHODS = ['Aitchison', 'robust Aitchison', 'Bray-Curtis']; LEVELS = ['Genus', 'Species']; NAXES = 10; LEVEL_LABEL = {'Family': 'family', 'Genus': 'genus', 'Species': 'species', 'ASV': 'ASV'}
METHOD_LABEL = {'Aitchison': 'CLR + Euclidean (Aitchison)', 'robust Aitchison': 'robust CLR + Euclidean', 'Bray-Curtis': 'rarefied + Bray–Curtis'}
METHOD_SLUG = {'Aitchison': 'Aitchison', 'robust Aitchison': 'robustAitchison', 'Bray-Curtis': 'BrayCurtis'}
# Bar colours (panel B): fills only, one colour family per contrast, three tints by significance — no grey.
#   pooled exercise vs control: POOLED_COL (the draft's 'Exercise' colour);  MICT vs control: COL['MICT'];  HIIT vs control: COL['HIIT']
SHADE = {'sig': 1.0, 'trend': 0.58, 'ns': 0.26}                        # fraction of the full colour kept (rest is white): P < 0.05 / P < 0.1 / n.s.
POOLED_COL = COL['Exercise']
def tint(c, f): r, g, b = matplotlib.colors.to_rgb(c); return (1 - f * (1 - r), 1 - f * (1 - g), 1 - f * (1 - b))
def pfill(base, p): return tint(base, SHADE['sig'] if p < 0.05 else (SHADE['trend'] if p < 0.1 else SHADE['ns']))
def shade_legend(ax, rows, barfrac, nax, fs=None, gap=0.015):
    """Swatch-grid legend for the bar panel: one row per contrast (label, base colour), the three tints as columns (P < 0.05 / < 0.1 / NS).
    Drawn inside the LEFT (variance-explained) axes, over the bottom rows, where the bars are shortest: barfrac = fraction of that axis'
    width taken by each row's bar (top row first); the grid is sized to the free space left of the shortest bars."""
    k = len(rows) + 1; band = barfrac[nax - k:]; free = 1 - max(band) - 0.05; x0 = 0.19          # x0: left edge of the swatch grid (axes fraction)
    w_in = ax.get_position().width * ax.figure.get_size_inches()[0]; narrow = w_in < 1.1          # narrow axes (supplementary rows): smaller type, wider swatches
    if fs is None: fs = 4.3 if narrow else 5
    if narrow: x0 = 0.22
    sw = min(0.15 if narrow else 0.135, (free - x0 - 2 * gap) / 3); ytop = (k - 1) + 0.45; rh = 0.8; tr = ax.get_yaxis_transform()        # rows 0..k-1 are the bottom k PCo rows (y = 0 is the last)
    for j, lab in enumerate(['0.05', '0.1', 'NS']): ax.text(x0 + j * (sw + gap) + sw / 2, ytop - rh / 2, lab, transform=tr, fontsize=fs, ha='center', va='center')
    ax.text(x0 - 0.015, ytop - rh / 2, '$P$ <', transform=tr, fontsize=fs, ha='right', va='center')
    for i, (lab, base) in enumerate(rows):
        y0 = ytop - (i + 2) * rh + 0.12
        for j, kk in enumerate(['sig', 'trend', 'ns']): ax.add_patch(matplotlib.patches.Rectangle((x0 + j * (sw + gap), y0), sw, rh - 0.24, transform=tr, facecolor=tint(base, SHADE[kk]), edgecolor='none', clip_on=False))
        ax.text(x0 - 0.015, y0 + (rh - 0.24) / 2, lab, transform=tr, fontsize=fs, ha='right', va='center')

# ---------------------------------------------------------------- week-12 association of every axis with exercise (baseline-adjusted ANCOVA)
rows = []
for lv in LEVELS:
    for mt in METHODS:
        co, expl = PCO[(lv, mt)]
        for k in range(min(NAXES, co.shape[1])):
            a = co.columns[k]; sd = co[a].std(ddof=1); res = ancova_contrasts(co.loc['A' + ids, a].values / sd, co.loc['B' + ids, a].values / sd, grp)
            r = dict(level=lv, metric=mt, axis=a, expl=expl[k])
            for c, (est, se, lo, hi, p) in res.items(): r.update({f'est_{c}': est, f'lo_{c}': lo, f'hi_{c}': hi, f'P_{c}': p})
            rows.append(r)
PA = pd.DataFrame(rows); write_table(PA, '15_pco_week12_ancova')
print(PA[PA.P_Ex_vs_C < 0.1][['level', 'metric', 'axis', 'expl', 'est_Ex_vs_C', 'P_Ex_vs_C', 'P_MICT_vs_C', 'P_HIIT_vs_C']].round(3).to_string())

def best_axes(lv, mt, n=2):
    t = PA[(PA.level == lv) & (PA.metric == mt)].sort_values('P_Ex_vs_C'); return list(t.axis.head(n))

# ---------------------------------------------------------------- representative species of the exercise-associated axes
Cs = D['clr']['Species']; rel_s = D['rel']['Species']; cnt_s = D['counts']['Species']
prev = (cnt_s > 0).mean(axis=1); mean_rel = rel_s.mean(axis=0)
def species_ancova(f):
    res = ancova_contrasts(Cs.loc['A' + ids, f].values, Cs.loc['B' + ids, f].values, grp)['Ex_vs_C']; return res[0], res[4]
SP_EXC = pd.DataFrame({f: species_ancova(f) for f in Cs.columns}, index=['est_ExC', 'P_ExC']).T
def representative_species(lv, mt, p_cut=0.1, min_prev=0.5, min_rel=0.001, n=8):
    co, expl = PCO[(lv, mt)]; axes = list(PA[(PA.level == lv) & (PA.metric == mt) & (PA.P_Ex_vs_C < p_cut)].axis)
    if not axes: axes = best_axes(lv, mt, 1)
    feats = [f for f in Cs.columns if prev[f] >= min_prev and mean_rel[f] >= min_rel]
    rho, pv = spearman_matrix(co[axes].values, Cs.loc[co.index, feats].values); R = pd.DataFrame(rho, index=axes, columns=feats); P = pd.DataFrame(pv, index=axes, columns=feats)
    sel = []
    for a in axes:
        q = bh(P.loc[a].values); ok = [f for f, qq in zip(feats, q) if qq < 0.05]
        top = R.loc[a, ok].abs().sort_values(ascending=False).head(n).index if ok else []
        sel += [f for f in top if f not in sel]
    T = pd.concat([R[sel].T.add_prefix('rho_'), P[sel].T.add_prefix('P_')], axis=1); T['prevalence'] = prev[sel]; T['mean_rel_abundance'] = mean_rel[sel]
    T['est_ExC'] = SP_EXC.loc[sel, 'est_ExC']; T['P_ExC'] = SP_EXC.loc[sel, 'P_ExC']; T.insert(0, 'species', sel); T.insert(0, 'metric', mt); T.insert(0, 'level', lv)
    return T.reset_index(drop=True), axes
REP = pd.concat([representative_species(lv, mt)[0] for lv in LEVELS for mt in METHODS]); write_table(REP, '15_pco_representative_species')

# ================================================================ panels
def draw_pcoa_week12(fig, spec, lv, mt, axes=None, show_title=True):
    """A: week-12 samples on the two exercise-associated axes; centroids (large) and 68 % ellipses per arm; PERMANOVA of group at week 12."""
    ax = fig.add_subplot(spec); co, expl = PCO[(lv, mt)]; axes = axes or best_axes(lv, mt); a1, a2 = axes; mA = sm.index[sm.Time == 'After']
    for g in GROUPS:
        s = [i for i in mA if sm.loc[i, 'Group'] == g]; x = co.loc[s, a1]; y = co.loc[s, a2]
        ax.scatter(x, y, s=18, color=COL[g], marker=MARK[g], alpha=0.8, lw=0, label=g, zorder=3)
        cov = np.cov(x, y); vals, vecs = np.linalg.eigh(cov); ang = np.degrees(np.arctan2(*vecs[:, 1][::-1])); w, h = 2 * np.sqrt(vals)
        ax.add_patch(Ellipse((x.mean(), y.mean()), w, h, angle=ang, facecolor=COL[g], alpha=0.12, edgecolor=COL[g], lw=0.6))
        ax.scatter(x.mean(), y.mean(), s=90, color=COL[g], marker=MARK[g], edgecolor='black', lw=0.8, zorder=4)
    Dm = DIST[lv][mt].loc[mA, mA]; p3 = permanova(Dm, sm.loc[mA, 'Group'], 9999); pe = permanova(Dm, sm.loc[mA, 'Exercise'], 9999)
    pa = PA[(PA.level == lv) & (PA.metric == mt)].set_index('axis')
    ax.text(0.02, 0.98, f"week-12 PERMANOVA: 3 groups R² = {p3['R2']:.2f}, {fmt_p(p3['P'])}\nexercise vs control R² = {pe['R2']:.2f}, {fmt_p(pe['P'])}", transform=ax.transAxes, fontsize=5.2, va='top')
    ax.set_xlabel(f"{a1} ({pa.loc[a1, 'expl'] * 100:.1f}%); Ex–C {fmt_p(pa.loc[a1, 'P_Ex_vs_C'])}", fontsize=6); ax.set_ylabel(f"{a2} ({pa.loc[a2, 'expl'] * 100:.1f}%); Ex–C {fmt_p(pa.loc[a2, 'P_Ex_vs_C'])}", fontsize=6)
    if show_title: ax.set_title(f"Week 12 — {METHOD_LABEL[mt]}, {LEVEL_LABEL[lv]}", fontsize=6.5)
    ax.legend(fontsize=5.5, loc='lower right', frameon=False, handletextpad=0.3); ax.spines[['top', 'right']].set_visible(False); return ax

def draw_pco_bars(fig, spec, lv, mt, split=False, naxes=NAXES):
    """B: variance explained (left, grey) and −log10 P of the baseline-adjusted exercise association (right) for PCo1–n.
    split=False: pooled exercise vs control (one bar); split=True: MICT vs control and HIIT vs control (two bars per axis)."""
    gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=spec, wspace=0.06, width_ratios=[0.8, 1.2]); t = PA[(PA.level == lv) & (PA.metric == mt)].head(naxes); y = np.arange(len(t))[::-1]
    axL = fig.add_subplot(gs[0]); axL.barh(y, t.expl * 100, color='#BDBDBD', height=0.7); axL.invert_xaxis(); axL.set_yticks(y); axL.set_yticklabels(t.axis, fontsize=6); axL.set_xlabel('Variance\nexplained (%)', fontsize=6, labelpad=2)
    axL.spines[['top', 'right']].set_visible(False); axL.tick_params(axis='y', length=0); vmax = t.expl.max() * 100; step = next(st for st in (1, 2, 5, 10, 20) if vmax / st <= 3); axL.set_xticks(np.arange(step, vmax + 1e-9, step))        # at most three ticks; axL.set_xlim(axL.get_xlim()[0], 0)
    axR = fig.add_subplot(gs[1], sharey=axL)
    if not split:
        lp = -np.log10(t.P_Ex_vs_C.values); axR.barh(y, lp, color=[pfill(POOLED_COL, p) for p in t.P_Ex_vs_C], height=0.7, lw=0)
        rows = [('Ex–C', POOLED_COL)]; xl = '−log10 P\n(exercise vs control,\nbaseline-adjusted)'
    else:
        lpm, lph = -np.log10(t.P_MICT_vs_C.values), -np.log10(t.P_HIIT_vs_C.values); lp = np.maximum(lpm, lph)
        axR.barh(y + 0.18, lpm, color=[pfill(COL['MICT'], p) for p in t.P_MICT_vs_C], height=0.34, lw=0)
        axR.barh(y - 0.18, lph, color=[pfill(COL['HIIT'], p) for p in t.P_HIIT_vs_C], height=0.34, lw=0)
        rows = [('MICT', COL['MICT']), ('HIIT', COL['HIIT'])]; xl = '−log10 P\n(each arm vs control,\nbaseline-adjusted)'
    axR.axvline(-np.log10(0.05), color='black', ls='--', lw=0.6); axR.axvline(-np.log10(0.1), color='#9A9A9A', ls=':', lw=0.8)
    axR.set_xlabel(xl, fontsize=6); axR.tick_params(axis='y', labelleft=False, length=0); axR.spines[['top', 'right', 'left']].set_visible(False)
    xmax = max(2.1, lp.max() * 1.15); axR.set_xlim(0, xmax); axR.set_xticks([0, 0.5, 1, 1.5, 2])
    shade_legend(axL, rows, (t.expl / t.expl.max()).values, len(t)); return axL, axR        # legend lives in the empty lower-left of the variance panel

def draw_pco_forest(fig, spec, lv, mt, naxes=NAXES):
    """C: HIIT − control and MICT − control at week 12 (baseline-adjusted ANCOVA, axis-SD units, 95 % CI); filled = P < 0.05; H–M P when < 0.1."""
    ax = fig.add_subplot(spec); t = PA[(PA.level == lv) & (PA.metric == mt)].head(naxes); y = np.arange(len(t))[::-1]; off = {'MICT': 0.17, 'HIIT': -0.17}
    ax.axvline(0, color='black', ls='--', lw=0.6)
    for g, c in [('MICT', 'MICT_vs_C'), ('HIIT', 'HIIT_vs_C')]:
        for i, (_, r) in enumerate(t.iterrows()):
            yy = y[i] + off[g]; ax.plot([r[f'lo_{c}'], r[f'hi_{c}']], [yy, yy], color=COL[g], lw=0.8)
            ax.scatter([r[f'est_{c}']], [yy], marker=MARK[g], s=18, facecolor=COL[g] if r[f'P_{c}'] < 0.05 else 'white', edgecolor=COL[g], lw=0.8, zorder=3)
    for i, (_, r) in enumerate(t.iterrows()):
        if r.P_HIIT_vs_MICT < 0.1: ax.text(0.99, y[i], f'H–M {fmt_p(r.P_HIIT_vs_MICT)}', transform=ax.get_yaxis_transform(), fontsize=5, va='center', ha='right', color='#444444')
    ax.set_yticks(y); ax.set_yticklabels([f'{r.axis} ({r.expl * 100:.1f}%)' for _, r in t.iterrows()], fontsize=6); ax.tick_params(axis='y', length=0)
    ax.set_xlabel('Difference from control at week 12\n(baseline-adjusted, axis-SD units, 95% CI; filled: P < 0.05)', fontsize=6)
    h = [matplotlib.lines.Line2D([], [], marker=MARK[g], color=COL[g], ls='none', ms=4, label=f'{g} − control') for g in ['MICT', 'HIIT']]
    ax.legend(handles=h, fontsize=5.5, loc='upper center', bbox_to_anchor=(0.5, 1.06), ncol=2, frameon=False, handlelength=1, borderaxespad=0, columnspacing=1.2); ax.spines[['top', 'right']].set_visible(False); return ax   # legend above the axes (no overlap with CIs)

def draw_rep_species(fig, spec, lv, mt, n=8):
    """D: Spearman ρ between the exercise-associated axes (columns) and representative species (rows: prevalence ≥ 50 %, mean
    abundance ≥ 0.1 %, q < 0.05 for at least one axis); right margin: each species' own exercise-vs-control ANCOVA (● P < 0.05, ○ P < 0.1, with sign)."""
    ax = fig.add_subplot(spec); T, axes = representative_species(lv, mt, n=n); T = T.set_index('species'); R = T[[f'rho_{a}' for a in axes]]; P = T[[f'P_{a}' for a in axes]]
    if len(axes) == 1: bb = ax.get_position(); ax.set_position([bb.x0 + 0.5 * bb.width, bb.y0, 0.5 * bb.width, bb.height])   # a single axis column: keep the tiles narrow and leave room for the species names
    im = ax.imshow(R.values, cmap='RdBu_r', vmin=-0.8, vmax=0.8, aspect='auto')
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            if P.values[i, j] < 0.001: ax.text(j, i, f'{R.values[i, j]:+.2f}', ha='center', va='center', fontsize=4.8, color='white' if abs(R.values[i, j]) > 0.5 else 'black')
    ax.set_xticks(range(len(axes))); ax.set_xticklabels([f"{a}\n({PA[(PA.level == lv) & (PA.metric == mt)].set_index('axis').loc[a, 'expl'] * 100:.1f}%)" for a in axes], fontsize=5.6)
    taxon_ticklabels(ax, range(R.shape[0]), list(R.index), fontsize=5.6, pad=2); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    for i, (s, r) in enumerate(T.iterrows()):
        mark = '●' if r.P_ExC < 0.05 else ('○' if r.P_ExC < 0.1 else '')
        if mark: ax.text(len(axes) - 0.45, i, f"{mark} {'↑' if r.est_ExC > 0 else '↓'} Ex–C {fmt_p(r.P_ExC)}", transform=ax.transData, fontsize=4.8, va='center', ha='left')
    ax.set_xlim(-0.5, len(axes) + 0.9); ax.set_title('Representative species of the exercise-associated axes', fontsize=6)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, use_gridspec=False); cb.set_label('Spearman ρ (species CLR vs axis score, n = 86)', fontsize=5.5); cb.ax.tick_params(labelsize=5); return ax

def figure_beta(lv, mt):
    """Assembled per-method figure: A PCoA week 12 | B bars (pooled) ; C forest | D representative species."""
    fig = new_fig(180, 150); gs = GridSpec(2, 2, figure=fig, width_ratios=[1, 1], height_ratios=[1, 1.05], hspace=0.55, wspace=0.45, left=0.09, right=0.97, top=0.95, bottom=0.08)
    draw_pcoa_week12(fig, gs[0, 0], lv, mt); draw_pco_bars(fig, gs[0, 1], lv, mt); draw_pco_forest(fig, gs[1, 0], lv, mt); draw_rep_species(fig, gs[1, 1], lv, mt)
    for k, (r, c) in enumerate([(0, 0), (0, 1), (1, 0), (1, 1)]): bb = gs[r, c].get_position(fig); fig.text(bb.x0 - 0.07, bb.y1 + 0.01, 'ABCD'[k], fontsize=11, fontweight='bold')
    return fig

if __name__ == '__main__':
    # Panel files are named Fig2_<method>_<level>_<panel>_... so that every panel of one method x level sorts together;
    # the PCoA file name carries the axes it shows, so it can be matched to the bar / forest panels at a glance.
    for lv in LEVELS:
        for mt in METHODS:
            tag = f'{METHOD_SLUG[mt]}_{lv}'; a1, a2 = best_axes(lv, mt)
            fig = new_fig(75, 62); draw_pcoa_week12(fig, fig.add_gridspec(1, 1)[0], lv, mt); save_panel(fig, f'Fig2_{tag}_A_PCoA_week12_{a1}_{a2}')
            fig = new_fig(75, 62); draw_pcoa_week12(fig, fig.add_gridspec(1, 1)[0], lv, mt, axes=['PCo1', 'PCo2']); save_panel(fig, f'Fig2_{tag}_A_alt_PCoA_week12_PCo1_PCo2')
            fig = new_fig(85, 58); draw_pco_bars(fig, fig.add_gridspec(1, 1)[0], lv, mt); save_panel(fig, f'Fig2_{tag}_B_PCo_variance_and_P_pooled')
            fig = new_fig(85, 62); draw_pco_bars(fig, fig.add_gridspec(1, 1)[0], lv, mt, split=True); save_panel(fig, f'Fig2_{tag}_B_alt_PCo_variance_and_P_by_arm')
            fig = new_fig(80, 62); draw_pco_forest(fig, fig.add_gridspec(1, 1)[0], lv, mt); save_panel(fig, f'Fig2_{tag}_C_PCo_forest_vs_control')
            fig = new_fig(90, 62); draw_rep_species(fig, fig.add_gridspec(1, 1)[0], lv, mt); save_panel(fig, f'Fig2_{tag}_D_representative_species')
            save_panel(figure_beta(lv, mt), f'Fig2_{tag}_assembled_ABCD', folder=SFIGS)        # Fig. 2 proper (with the ternary E) is assembled in p09
    print('beta-method panels written')
