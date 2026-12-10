"""p117_figure6_flow.py — the three panels proposed for Figure 6, in reading order (PI 2026-11-18).

exercise_microbiome_v9/0_figure6_flow/
  A_KO_heatmaps                 one horizontal heat strip per comparison (MICT vs control | HIIT vs control | HIIT vs MICT).  Each strip holds the
                                KOs selected in THAT comparison and shows only that comparison.  Colour band: functional group.
  A_KO_heatmaps__alt_both_tests the same with the alternative selection rule (ANCOVA and change scores)
  B_category_sensitivity_KO/_EC which functional category responds more (or less) than the average category: one dot per category and comparison
  C_HIIT_vs_MICT_pathways       the nine pathways with a physiological rationale, pathway level, ANCOVA

Selection of the KOs in A (rule 'ancova', the default, chosen by the PI 2026-11-18):
  KOs with a functional category (1,974 of 3,157) and P < 0.05 under the baseline-adjusted ANCOVA; the 30 with the smallest ANCOVA P per comparison.
Rule 'consistent' (alternative): P < 0.05 under the ANCOVA AND for the change scores, same direction (05_output/103_consistent_features);
  of these the 30 with the smallest ANCOVA P per comparison.
B uses tables/sensitivity_tests_<KO|EC>.tsv (p114): excess = share of the category with P < 0.05 minus the share over all categorised features;
P from the label randomisation (2,000 permutations).  Nothing is tested here.
Usage: python p117_figure6_flow.py [A B C]"""
import os, re, sys
V9 = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); V8 = os.path.dirname(V9)   # repository layout: this folder sits inside the analysis root (was: sibling folder 'exercise_microbiome_v8')
sys.path.insert(0, os.path.join(V8, '06_scripts', 'python')); sys.path.insert(0, os.path.join(V9, 'scripts'))
from p00_setup import *
import p115_draw_v9 as D
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
V = D.V; FS, VC, CT, PAIR, UPCOL, UPPER, CAT_ORDER, UP_ORDER, style = V.FS, V.VC, V.CT, V.PAIR, V.UPCOL, V.UPPER, V.CAT_ORDER, V.UP_ORDER, V.style
F0 = f'{V9}/0_figure6_flow'; CS = ['MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']; N_TOP = 30
CATOF = V.LONG.drop_duplicates('KO').set_index('KO')            # a KO with two categories keeps its leading one
TKO = V.T['KO'].set_index('feature')
ARM = {'Control': 'control', 'MICT': 'MICT', 'HIIT': 'HIIT'}

# ================================================================== A. one heat strip per comparison
def select(c, rule):
    if rule == 'consistent': pool = list(V.CONF[(V.CONF.level == 'KO') & (V.CONF.contrast == c)].sort_values('P_ANCOVA').feature)
    else: pool = list(TKO[TKO[f'P_{c}'] < 0.05].sort_values(f'P_{c}').index)
    cat = [f for f in pool if f in CATOF.index]; feats = cat[:N_TOP]
    d = pd.DataFrame(dict(KO=feats, symbol=[V.symbol(f) for f in feats], name=[V.row_name('KO', f, 200) for f in feats], functional_category=CATOF.loc[feats, 'assigned_category'].values, functional_group=CATOF.loc[feats, 'upper_category'].values,
                          est=TKO.loc[feats, f'est_{c}'].values, P=TKO.loc[feats, f'P_{c}'].values, q=TKO.loc[feats, f'q_{c}'].values, P_change_scores=TKO.loc[feats, f'PdD_{c}'].values, mean_cpm=TKO.loc[feats, 'mean_cpm'].values))
    d['side'] = np.where(d.est > 0, 0, 1); d['ug'] = d.functional_group.map({u: i for i, u in enumerate(UP_ORDER)}); d['cg'] = d.functional_category.map({u: i for i, u in enumerate(CAT_ORDER)})
    d = d.sort_values(['side', 'ug', 'cg', 'est'], ascending=[True, True, True, False]).reset_index(drop=True)
    return d, len(pool), len(cat)
def draw_A(rule='ancova', name='A_KO_heatmaps'):
    CW, LEFT, PITCH = 5.0, 31.0, 21.0; W = LEFT + CW * N_TOP + 3; H = 9 + PITCH * len(CS) + 13; fig = new_fig(W, H); norm = TwoSlopeNorm(0, -2.0, 2.0); out = []
    for k, c in enumerate(CS):
        d, n_pool, n_cat = select(c, rule); a, b = PAIR[c]; n = len(d); y0, y1 = -2.2, 1.75
        ax = fig.add_axes([LEFT / W, 1 - (9 + PITCH * k + (y1 - y0) * CW) / H, CW * N_TOP / W, (y1 - y0) * CW / H]); ax.set_xlim(0, N_TOP); ax.set_ylim(y0, y1); ax.axis('off')
        for i, r in d.iterrows():
            boxed = r.q < 0.05
            ax.add_patch(Rectangle((i + 0.04, 0.0), 0.92, 1.0, fc=V.DIV(norm(np.clip(r.est, -2, 2))), ec='black' if boxed else 'none', lw=0.9 if boxed else 0, zorder=3 if boxed else 2))
            ax.add_patch(Rectangle((i + 0.04, -0.46), 0.92, 0.36, fc=UPCOL[r.functional_group], ec='none'))
            ax.text(i + 0.5, -0.62, r.symbol, rotation=90, ha='center', va='top', fontsize=FS - 0.4, style='normal' if re.match(r'^K\d{5}$', r.symbol) else 'italic')
        nu = int((d.side == 0).sum())
        for x0, x1, arm, ha in ((0, nu, a, 'left'), (nu, n, b, 'right')):
            if x1 > x0:
                ax.plot([x0 + 0.08, x1 - 0.08], [1.18, 1.18], color=VC[arm], lw=1.3, solid_capstyle='butt')
                ax.text(x0 + 0.08 if ha == 'left' else x1 - 0.08, 1.3, f'higher in {ARM[arm]} ({x1 - x0})', fontsize=FS - 0.2, color=VC[arm], ha=ha, va='bottom', fontweight='bold')
        yc = 1 - (9 + PITCH * k + (y1 - 0.5) * CW) / H
        fig.text(1.0 / W, yc + 1.2 / H, CT[c], fontsize=6.6, fontweight='bold', va='center', ha='left'); fig.text(1.0 / W, yc - 2.2 / H, f'{n} of {n_cat} KOs', fontsize=FS - 0.6, va='center', ha='left', color='#444444')
        out.append(d.drop(columns=['side', 'ug', 'cg']).assign(comparison=c, position=np.arange(1, n + 1), selection_rule=rule, passing_the_rule=n_cat))
    yb = 5.2 / H
    cax = fig.add_axes([LEFT / W, yb, 30 / W, 1.6 / H]); cb = fig.colorbar(plt.cm.ScalarMappable(cmap=V.DIV, norm=norm), cax=cax, orientation='horizontal', ticks=[-2, -1, 0, 1, 2]); cb.ax.tick_params(labelsize=FS - 1, length=1.5, width=0.4); cb.outline.set_linewidth(0.4)
    cax.set_title('Baseline-adjusted difference (Δ log$_2$ CPM)', fontsize=FS - 0.6, pad=2)
    fig.text((LEFT + 33) / W, yb + 0.8 / H, 'red: higher in the first-named arm', fontsize=FS - 1.0, va='center', ha='left', color='#444444')
    h = [Patch(fc=UPCOL[u], ec='none', label=u) for u in UP_ORDER] + [Patch(fc='white', ec='black', lw=0.9, label='q < 0.05')]
    fig.legend(handles=h, title='Functional group (colour band)', loc='lower right', bbox_to_anchor=(1 - 2.5 / W, 1.6 / H), ncol=3, fontsize=FS - 0.6, title_fontsize=FS - 0.4, handlelength=1.5, handleheight=0.75, handletextpad=0.5, columnspacing=1.4, labelspacing=0.4, alignment='left')
    fig.text(1.0 / W, 1 - 0.8 / H, 'KEGG orthologs that differ in each comparison (baseline-adjusted ANCOVA)', fontsize=6.6, va='top', fontweight='bold')
    rule_txt = ('P < 0.05 under ANCOVA and for the change scores, same direction' if rule == 'consistent' else 'P < 0.05 under ANCOVA')
    fig.text(1.0 / W, 1 - 4.3 / H, f'Each strip: the KOs selected in that comparison only ({rule_txt}; KOs with a functional category; up to {N_TOP} with the smallest ANCOVA P).', fontsize=FS - 0.8, va='top', color='#333333')
    save_panel(fig, name, folder=F0); return pd.concat(out, ignore_index=True)

# ================================================================== B. which category responds more than the average category
def draw_B(lv):
    S = D.ST[lv]; S = S[S.contrast.isin(CS)]; cats = [c for c in CAT_ORDER if c in set(S.assigned_category)]; n = len(cats); unit = 'KOs' if lv == 'KO' else 'EC numbers'
    W = 184; H = 36 + 3.7 * n; AW = 30.0; GAP = 7.0; L = 62.0; fig = new_fig(W, H); lim = float(np.ceil(S.excess_pct.abs().max() / 5) * 5 + 3); pmax = 3.0
    cm = LinearSegmentedColormap.from_list('p', ['#F7E5E7', '#A74253']); nn = S.drop_duplicates('assigned_category').set_index('assigned_category').n; size = (lambda v: 7 + v / 5.5) if lv == 'KO' else (lambda v: 7 + v / 3.2)
    bot, top = 17.5 / H, 1 - 16 / H
    for k, c in enumerate(CS):
        ax = fig.add_axes([(L + k * (AW + GAP)) / W, bot, AW / W, top - bot]); d = S[S.contrast == c].set_index('assigned_category')
        for y, cat in enumerate(cats[::-1]):
            r = d.loc[cat]; ax.axhspan(y - 0.5, y + 0.5, color='#F6F6F6' if y % 2 == 0 else 'white', lw=0, zorder=0); ax.plot([0, r.excess_pct], [y, y], color='#BDBDBD', lw=0.7, zorder=1)
            ax.scatter([r.excess_pct], [y], s=size(r.n), c=[cm(min(-np.log10(r.P_excess), pmax) / pmax)], edgecolor='black' if r.P_excess < 0.05 else '#777777', lw=0.8 if r.P_excess < 0.05 else 0.35, zorder=3)
            if r.P_excess < 0.05:
                rad = np.sqrt(size(r.n)) / 2 / 72 * 25.4 / AW * 2 * lim; s = 1 if r.excess_pct > 0 else -1
                ax.text(r.excess_pct + s * (rad + lim * 0.035), y - 0.14, '**' if r.q_excess < 0.05 else '*', fontsize=FS + 1.2, ha='left' if s > 0 else 'right', va='center', fontweight='bold')
        ax.axvline(0, color='#C8382C', lw=0.7, ls=(0, (3, 2)), zorder=2); ax.set_xlim(-lim, lim); ax.set_ylim(-0.6, n - 0.4); ax.set_yticks(range(n)); style(ax); ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
        ax.set_title(CT[c], fontsize=6.4, pad=9.5, fontweight='bold'); ax.text(0.5, 1.012, f'P < 0.05 in {d.overall_pct.iloc[0]:.0f} % of all {unit}', transform=ax.transAxes, fontsize=FS - 0.5, ha='center', va='bottom', color='#333333')
        if k == 0:
            ax.set_yticklabels([f'{cat}  ({int(nn[cat])})' for cat in cats[::-1]], fontsize=FS - 0.3); ax.tick_params(axis='y', pad=15)
            for y, cat in enumerate(cats[::-1]): ax.add_patch(Rectangle((-4.6 / AW, y - 0.36), 3.6 / AW, 0.72, fc=UPCOL[UPPER[cat]], ec='none', transform=ax.get_yaxis_transform(), clip_on=False))
        else: ax.set_yticklabels([])
        x0 = (L + k * (AW + GAP)) / W; fig.text(x0, bot - 4.3 / H, '← less than average', fontsize=FS - 1.3, ha='left', va='top', color='#555555'); fig.text(x0 + AW / W, bot - 4.3 / H, 'more →', fontsize=FS - 1.3, ha='right', va='top', color='#555555')
    xr = L + 3 * AW + 2 * GAP + 5
    fig.text((L + 1.5 * AW + GAP) / W, 9.6 / H, f'Excess share of {unit} with P < 0.05 (% points)', fontsize=FS, ha='center', va='top')
    sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, pmax)); cax = fig.add_axes([(xr + 1) / W, 0.62, 2.2 / W, 0.2]); cb = fig.colorbar(sm, cax=cax, ticks=[0, 1, 2, 3]); cb.ax.tick_params(labelsize=FS - 1, length=1.5, width=0.4); cb.outline.set_linewidth(0.4)
    cax.set_title('−log$_{10}$ P', fontsize=FS - 0.8, pad=3, loc='left')
    fig.text(xr / W, 0.55, '*   P < 0.05\n**  q < 0.05', fontsize=FS - 0.8, va='top', ha='left', linespacing=1.4)
    h = [plt.scatter([], [], s=size(v), facecolor='#AAAAAA', edgecolor='#555555', lw=0.4, label=str(v)) for v in ((50, 150, 250) if lv == 'KO' else (20, 50, 100, 150))]
    fig.legend(handles=h, title=unit, loc='upper left', bbox_to_anchor=((xr - 1.5) / W, 0.43), fontsize=FS - 1, title_fontsize=FS - 0.8, labelspacing=0.75, handletextpad=0.5, alignment='left')
    fig.legend(handles=[Patch(fc=UPCOL[u], ec='none', label=u) for u in UP_ORDER], loc='upper left', bbox_to_anchor=(0.5 / W, 1 - 5.2 / H), ncol=5, fontsize=FS - 0.6, handlelength=1.5, handleheight=0.75, handletextpad=0.5, columnspacing=1.4)
    fig.text(1.0 / W, 1 - 0.8 / H, f'Which functional categories respond more than average — {V.LVT[lv]}, baseline-adjusted ANCOVA', fontsize=6.6, va='top', fontweight='bold')
    fig.text(1.0 / W, 4.6 / H, f'Excess share: share of the category with P < 0.05 minus the share over all {unit} (dashed line).  P: label-randomisation test of that difference (2,000 permutations); q across the categories of a comparison.  In brackets: {unit} in the category.',
             fontsize=FS - 1.1, va='top')
    save_panel(fig, f'B_category_sensitivity_{lv}', folder=F0)

# ================================================================== C. HIIT vs MICT at pathway level
TOPIC = {'1': 'LPS synthesis', '2': 'Inositol degradation', '3': 'Propionate synthesis', '4': 'Biotin synthesis', '5': 'Purine nucleoside\ndegradation'}
def draw_C():
    cols = D.RC['three']; tp = V.EST['pathway']; tq = V.T['pathway'].set_index('feature'); n = len(D.SEL); W = 150; H = 18 + 4.4 * n; CWm = 13.0; X0 = 86.0; fig = new_fig(W, H)
    ax = fig.add_axes([X0 / W, 5 / H, CWm * len(cols) / W, 4.4 * n / H]); norm = TwoSlopeNorm(0, -1.0, 1.0)
    for i, (topic, pw) in enumerate(D.SEL):
        y = n - 1 - i; r = tp.loc[pw]
        for j, cc in enumerate(cols):
            v, p = r[cc[0]], r[cc[1]]; qq = tq.loc[pw].get('q' + cc[0][3:], np.nan); boxed = qq < 0.05
            ax.add_patch(Rectangle((j + 0.03, y + 0.05), 0.94, 0.9, fc=V.DIV(norm(np.clip(v, -1, 1))), ec='black' if boxed else 'none', lw=0.9 if boxed else 0, zorder=3 if boxed else 2))
            ax.text(j + 0.5, y + 0.5, f'{v:+.2f}' + ('*' if p < 0.05 else ''), ha='center', va='center', fontsize=FS - 0.8, fontweight='bold' if p < 0.05 else 'normal', color='white' if abs(v) > 0.62 else 'black', zorder=4)
        nm = str(r.description); ax.text(-0.2, y + 0.5, nm if len(nm) <= 44 else nm[:42] + '…', ha='right', va='center', fontsize=FS - 0.3)
        k = V.same_sign(pw, 'KO', 'HIIT_vs_MICT'); ax.text(len(cols) + 0.25, y + 0.5, f'{k[1]}/{k[0]}', ha='left', va='center', fontsize=FS - 0.5)
    for t, lab in TOPIC.items():
        ii = [i for i, (topic, _) in enumerate(D.SEL) if topic.startswith(t)]; xa = -(X0 - 26.5) / CWm
        ax.plot([xa, xa], [n - 1 - max(ii) + 0.12, n - min(ii) - 0.12], color='black', lw=0.8, clip_on=False); ax.text(xa - 0.12, n - (min(ii) + max(ii) + 1) / 2, lab, ha='right', va='center', fontsize=FS - 0.1, fontweight='bold', linespacing=1.0)
    for j, cc in enumerate(cols): ax.text(j + 0.5, n + 0.15, cc[2], fontsize=FS - 0.4, ha='center', va='bottom', linespacing=0.95, fontweight='bold' if j == 2 else 'normal')
    ax.text(len(cols) + 0.25, n + 0.15, 'KOs in the\nsame direction', fontsize=FS - 1.0, ha='left', va='bottom', linespacing=0.95); ax.set_xlim(0, len(cols)); ax.set_ylim(0, n); ax.axis('off')
    fig.text(1.0 / W, 1 - 0.8 / H, 'Pathways that differ between HIIT and MICT (baseline-adjusted ANCOVA)', fontsize=6.6, va='top', fontweight='bold')
    fig.text(1.0 / W, 3.4 / H, 'Δ log$_2$ CPM; red, higher in the first-named arm.  * P < 0.05; boxed, q < 0.05 across the MetaCyc pathways.  Right: KEGG orthologs of the pathway that point the same way for HIIT − MICT.', fontsize=FS - 1.1, va='top')
    save_panel(fig, 'C_HIIT_vs_MICT_pathways', folder=F0)

if __name__ == '__main__':
    what = sys.argv[1:] or ['A', 'B', 'C']; os.makedirs(F0, exist_ok=True)
    if 'A' in what:
        T1 = draw_A('ancova', 'A_KO_heatmaps'); T2 = draw_A('consistent', 'A_KO_heatmaps__alt_both_tests'); R = pd.concat([T1, T2], ignore_index=True)
        for ext in ('svg', 'jpg'):                                                                  # the name used before the PI chose the rule
            old = f'{F0}/A_KO_heatmaps__alt_ANCOVA_P.{ext}'
            if os.path.exists(old): os.remove(old)
        R[['selection_rule', 'comparison', 'position', 'KO', 'symbol', 'name', 'functional_group', 'functional_category', 'est', 'P', 'q', 'P_change_scores', 'mean_cpm', 'passing_the_rule']].to_csv(f'{V9}/tables/figure6_flow_A_selected_KOs.tsv', sep='\t', index=False)
        print(R.groupby(['selection_rule', 'comparison'], sort=False).agg(n=('KO', 'size'), passing=('passing_the_rule', 'first'), up=('est', lambda v: int((v > 0).sum())), q05=('q', lambda v: int((v < 0.05).sum())), maxP=('P', 'max')).to_string())
        both = T1.merge(T2, on=['comparison', 'KO']); print('shared between the two rules:', both.groupby('comparison').size().to_dict())
    if 'B' in what:
        for lv in ['KO', 'EC']: draw_B(lv)
    if 'C' in what: draw_C()
    print('done', what)
