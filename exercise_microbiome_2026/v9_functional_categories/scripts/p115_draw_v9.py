"""p115_draw_v9.py — the v9 panels (PI 2026-11-18).  Data, tables and helpers come from the v8 analysis folder (p113_draw_figure6_v8).

exercise_microbiome_v9/
  1_routes_with_rationale/   the routes that have a physiological rationale in the literature (routes_rationale.md):
                             0_overview_selected_routes, and per pathway  <topic>_<ID>__full / __ANCOVA_three / __ANCOVA_two
  2_ANCOVA_only/             the category and feature panels with the ANCOVA columns only, in two layouts:
                             three_*  = MICT - control | HIIT - control | HIIT - MICT        two_*  = Exercise - control | HIIT - MICT
                             *_strips, *_enrichment_KO / _EC, *_category_changes, *_consistent_<level>_<contrast>
  3_sensitivity/             *_sensitivity_selected_KO / _EC   the categories that respond more or less than average (+ three average ones), with P
                             *_sensitivity_all_KO / _EC        every category, with P
Usage: python p115_draw_v9.py [ancova sensitivity routes]"""
import os, re, shutil, sys
V9 = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); V8 = os.path.dirname(V9)   # repository layout: this folder sits inside the analysis root (was: sibling folder 'exercise_microbiome_v8')
sys.path.insert(0, os.path.join(V8, '06_scripts', 'python'))
from p00_setup import *
import p113_draw_figure6_v8 as V
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
R1, A2, S3 = f'{V9}/1_routes_with_rationale', f'{V9}/2_ANCOVA_only', f'{V9}/3_sensitivity'
FS, VC, CT, PAIR, SETS, UPCOL, UPPER, CAT_ORDER, LVT, fp, style = V.FS, V.VC, V.CT, V.PAIR, V.SETS, V.UPCOL, V.UPPER, V.CAT_ORDER, V.LVT, V.fp, V.style
ACOLS = {'three': [('est_MICT_vs_C', 'P_MICT_vs_C', 'MICT −\ncontrol'), ('est_HIIT_vs_C', 'P_HIIT_vs_C', 'HIIT −\ncontrol'), ('est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'HIIT −\nMICT')],
         'two': [('est_Ex_vs_C', 'P_Ex_vs_C', 'Exercise −\ncontrol'), ('est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'HIIT −\nMICT')]}
LAY = {'three': 'MICT vs control, HIIT vs control, HIIT vs MICT', 'two': 'Exercise vs control, HIIT vs MICT'}
ST = {lv: pd.read_csv(f'{V9}/tables/sensitivity_tests_{lv}.tsv', sep='\t') for lv in ['KO', 'EC']}

# ================================================================== 2. ANCOVA only
def head(ax, cols, ytop):
    for j, cc in enumerate(cols): ax.text(j + 0.5, ytop + 0.2, cc[2], fontsize=FS - 0.8, ha='center', va='bottom', linespacing=0.95)
def draw_strips(key):
    cs = SETS[key]; n = len(cs); H = 44 * n + 30; fig = new_fig(184, H); V.upper_legend(fig, 1 - 3.6 / H)
    for k, c in enumerate(cs):
        ax = fig.add_axes([0.055, 1 - (13 + 44 * k + 31) / H, 0.885, 31 / H]); V.strips(ax, c, labels=(k == n - 1)); V.strip_title(ax, c)
    fig.text(0.01, 1 - 0.6 / H, 'KEGG orthologs by functional category, baseline-adjusted ANCOVA.  Numbers: KOs with P < 0.05 in each direction.', fontsize=6.2, va='top')
    save_panel(fig, f'{key}_strips', folder=A2)
def draw_enrichment(lv, key):
    cs = SETS[key]; d0 = V.CAT[lv][(V.CAT[lv].statistic == 'ANCOVA') & V.CAT[lv].contrast.isin(cs)]; cats = [c for c in CAT_ORDER if c in set(d0.assigned_category)]; H = 36 + 3.4 * len(cats); W = 78 + 36 * len(cs); fig = new_fig(W, H)
    gs = fig.add_gridspec(1, len(cs), left=50 / W, right=1 - 24 / W, top=1 - 14 / H, bottom=19 / H, wspace=0.16); zmax = max(4.6, np.abs(d0.Z_competitive).max() * 1.12); zmin = min(-3.2, d0.Z_competitive.min() * 1.12); pmax = 4.0
    cm = LinearSegmentedColormap.from_list('p', ['#F7E5E7', '#A74253'])
    for k, c in enumerate(cs):
        ax = fig.add_subplot(gs[0, k]); d = d0[d0.contrast == c].set_index('assigned_category'); a, b = PAIR[c]
        for y, cat in enumerate(cats[::-1]):
            r = d.loc[cat]; ax.plot([0, r.Z_competitive], [y, y], color='#C4C4C4', lw=0.6, zorder=1)
            ax.scatter([r.Z_competitive], [y], s=6 + r.n / 5.5, c=[cm(min(-np.log10(r.P_competitive), pmax) / pmax)], marker='^' if r.n < 20 else 'o', edgecolor='#333333', lw=0.4, zorder=3)
            if r.q_competitive < 0.05: ax.text(r.Z_competitive + 0.55, y - 0.1, '*', fontsize=FS + 1, ha='center', va='center', fontweight='bold')
            ax.text(1.02, y, '▲' if r.mean_t > 0 else '▼', transform=ax.get_yaxis_transform(), fontsize=FS - 1.6, color=VC[a] if r.mean_t > 0 else VC[b], va='center', ha='left', alpha=1.0 if r.P_direction < 0.05 else 0.3)
        ax.axvline(0, color='#888888', lw=0.4, ls=(0, (4, 3))); ax.set_xlim(zmin, zmax); ax.set_ylim(-0.7, len(cats) - 0.3); ax.set_yticks(range(len(cats)))
        ax.set_yticklabels(cats[::-1] if k == 0 else [], fontsize=FS - 0.3); ax.set_xlabel('Robust perturbation score', fontsize=FS); ax.set_title(CT[c], fontsize=6.4, pad=3, fontweight='bold'); style(ax)
        if k == 0:
            for y, cat in enumerate(cats[::-1]): ax.plot([-0.015, -0.015], [y - 0.38, y + 0.38], color=UPCOL[UPPER[cat]], lw=2.2, transform=ax.get_yaxis_transform(), clip_on=False, solid_capstyle='butt')
    sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, pmax)); cax = fig.add_axes([1 - 15 / W, 0.52, 2.2 / W, 0.24]); cb = fig.colorbar(sm, cax=cax); cb.ax.tick_params(labelsize=FS - 1, length=1.5, width=0.4); cb.outline.set_linewidth(0.4)
    cax.set_title('−log$_{10}$ P', fontsize=FS - 0.8, pad=3)
    h = [plt.scatter([], [], s=6 + n / 5.5, facecolor='#999999', edgecolor='#333333', lw=0.4, label=str(n)) for n in ((50, 150, 250) if lv == 'KO' else (20, 50, 100))]
    fig.legend(handles=h, title='KOs' if lv == 'KO' else 'EC numbers', loc='center left', bbox_to_anchor=(1 - 19 / W, 0.3), fontsize=FS - 1, title_fontsize=FS - 0.8, labelspacing=0.7, handletextpad=0.4)
    fig.text(0.01, 1 - 0.8 / H, f'Functional categories — {LVT[lv]}, baseline-adjusted ANCOVA', fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 7.4 / H, 'Score: mean share of the member P values below eight thresholds (0.005–0.5), as Z against 10,000 random sets of the same size.\n* q < 0.05 across the categories of a contrast.  ▲▼ mean direction of the members (first arm higher / lower); solid when P < 0.05.', fontsize=FS - 1.1, va='top')
    save_panel(fig, f'{key}_enrichment_{lv}', folder=A2)
def draw_category_changes(key):
    cols = ACOLS[key]; cats = [c for c in CAT_ORDER if c in V.SUMC.index]; n = len(cats); H = 22 + 3.6 * n; W = 78 + 13 * len(cols); fig = new_fig(W, H); ax = fig.add_axes([56 / W, 6 / H, 13 * len(cols) / W, 1 - 20 / H])
    vmax = max(0.05, float(np.nanmax(np.abs(V.SUMC.loc[cats, [c[0] for c in cols]].values)))); norm = V.tiles(ax, [V.SUMC.loc[c] for c in cats], lambda i: n - 1 - i, vmax, numbers=True, cols=cols); head(ax, cols, n)
    for i, cat in enumerate(cats):
        ax.plot([-0.08, -0.08], [n - 1 - i + 0.1, n - i - 0.1], color=UPCOL[UPPER[cat]], lw=2.2, clip_on=False, solid_capstyle='butt'); ax.text(-0.2, n - 0.5 - i, f'{cat}  ({int(V.SUMC.loc[cat, "n_KO"])})', ha='right', va='center', fontsize=FS - 0.3)
    ax.set_xlim(0, len(cols)); ax.set_ylim(0, n); ax.axis('off'); V.tile_bar(fig, norm, [1 - 20 / W, 0.45, 16 / W, 1.6 / H])
    fig.text(0.01, 1 - 0.8 / H, 'Summed abundance of each functional category: baseline-adjusted difference (ANCOVA)', fontsize=6.2, va='top', fontweight='bold')
    fig.text(0.01, 3.6 / H, 'Number of KOs in brackets.  * P < 0.05, not corrected for the categories.', fontsize=FS - 0.8, va='top'); save_panel(fig, f'{key}_category_changes', folder=A2)
def draw_consistent(lv, c, key, n_top=40):
    cols = ACOLS[key]; d = V.CONF[(V.CONF.level == lv) & (V.CONF.contrast == c)].sort_values('P_ANCOVA').head(n_top)
    if d.empty: return
    d = d.sort_values('est_ANCOVA', ascending=False); feats = list(d.feature); n = len(feats); tot = int(((V.CONF.level == lv) & (V.CONF.contrast == c)).sum()); H = 22 + 3.0 * n; W = 150; fig = new_fig(W, H)
    ax = fig.add_axes([86 / W, 7 / H, 9 * len(cols) / W, 1 - 21 / H]); norm = V.tiles(ax, [V.EST[lv].loc[f] for f in feats], lambda i: n - 1 - i, 1.5, cols=cols); head(ax, cols, n)
    catof = V.LONG.drop_duplicates('KO').set_index('KO').assigned_category if lv == 'KO' else None
    for i, f in enumerate(feats):
        y = n - 1 - i; lab = V.flabel(lv, f); ax.text(-0.25, y + 0.5, lab, ha='right', va='center', fontsize=FS - 0.9, style='italic' if lv == 'KO' and not lab.startswith('K0') else 'normal')
        ax.text(-2.4 if lv != 'pathway' else -4.6, y + 0.5, V.row_name(lv, f), ha='right', va='center', fontsize=FS - 1.1, color='#333333')
        if catof is not None and f in catof.index: ax.text(len(cols) + 0.15, y + 0.5, catof[f], ha='left', va='center', fontsize=FS - 1.5, color='#555555')
    ax.set_xlim(0, len(cols)); ax.set_ylim(0, n); ax.axis('off'); V.tile_bar(fig, norm, [86 / W, 2.8 / H, 22 / W, 1.4 / H], 'Δ log$_2$ CPM   (* P < 0.05, ** P < 0.01)')
    r = V.CONC[(V.CONC.level == lv) & (V.CONC.contrast == c) & (V.CONC.criterion == 'consistent')].iloc[0]
    fig.text(0.01, 1 - 0.8 / H, f"{CT[c]}: {LVT[lv]} with P < 0.05 under ANCOVA and for the change scores ({'the ' + str(n) + ' leading of ' if tot > n else ''}{tot}; randomisation P = {fp(r.P_randomisation)})", fontsize=6.0, va='top', fontweight='bold')
    save_panel(fig, f'{key}_consistent_{lv}_{c}', folder=A2)

# ================================================================== 3. sensitivity with P values
def ptxt(p): return 'P < 0.001' if p < 0.001 else f'P = {p:.3f}' if p < 0.1 else f'P = {p:.2f}'
def bars(ax, lv, c, cats, lim, stacked):
    d = ST[lv][ST[lv].contrast == c].set_index('assigned_category'); a, b = PAIR[c]; n = len(cats)
    for y, cat in enumerate(cats[::-1]):
        r = d.loc[cat]; ax.axhspan(y - 0.5, y + 0.5, color='#F6F6F6' if y % 2 == 0 else 'white', lw=0, zorder=0); sig = bool(r.P_excess < 0.05)
        if stacked:
            ax.barh(y, r.up_pct, height=0.62, color=VC[a], zorder=2); ax.barh(y, r.down_pct, left=r.up_pct, height=0.62, color=VC[b], zorder=2); ax.text(r.share_pct + lim * 0.02, y, f'{r.share_pct:.0f} %', fontsize=FS - 1.2, va='center', ha='left')
        else:
            ax.barh(y, r.up_pct, height=0.62, color=VC[a], zorder=2); ax.barh(y, -r.down_pct, height=0.62, color=VC[b], zorder=2)
            if r.up_pct >= 0.5: ax.text(r.up_pct + 1.0, y, f'{r.up_pct:.0f}', fontsize=FS - 1.5, va='center', ha='left', color=VC[a])
            if r.down_pct >= 0.5: ax.text(-r.down_pct - 1.0, y, f'{r.down_pct:.0f}', fontsize=FS - 1.5, va='center', ha='right', color=VC[b])
        ax.text(1.03, y, ('▲ ' if r.direction == 'more' else '▼ ') * sig + ptxt(r.P_excess), transform=ax.get_yaxis_transform(), fontsize=FS - 1.2, va='center', ha='left', fontweight='bold' if sig else 'normal', color='black' if sig else '#9A9A9A')
    r0 = d.iloc[0]
    if stacked: ax.axvline(r0.overall_pct, color='#C8382C', lw=0.7, ls=(0, (3, 2)), zorder=3); ax.set_xlim(0, lim)
    else:
        for v in (r0.overall_up_pct, -r0.overall_down_pct): ax.axvline(v, color='#C8382C', lw=0.6, ls=(0, (3, 2)), zorder=3)
        ax.axvline(0, color='#555555', lw=0.5, zorder=3); ax.set_xlim(-lim, lim); tk = [t for t in (-40, -20, 0, 20, 40) if abs(t) <= lim]; ax.set_xticks(tk); ax.set_xticklabels([f'{abs(t)}' for t in tk])
        ax.text(0.02, 1.005, f'{b} ↑', transform=ax.transAxes, fontsize=FS - 0.8, color=VC[b], ha='left', va='bottom', fontweight='bold'); ax.text(0.98, 1.005, f'{a} ↑', transform=ax.transAxes, fontsize=FS - 0.8, color=VC[a], ha='right', va='bottom', fontweight='bold')
    ax.set_ylim(-0.5, n - 0.5); ax.set_yticks(range(n)); ax.tick_params(axis='y', length=0); style(ax); ax.spines['left'].set_visible(False)
    ax.set_title(f'{CT[c]}\nall categories: {r0.overall_pct:.0f} %', fontsize=6.0, pad=9 if not stacked else 4, fontweight='bold', linespacing=1.2)
def ylabels(ax, lv, cats, marks=None):
    nn = ST[lv].drop_duplicates('assigned_category').set_index('assigned_category').n
    ax.set_yticklabels([f'{cat}  ({int(nn[cat])})' for cat in cats[::-1]], fontsize=FS - 0.4)
    for y, cat in enumerate(cats[::-1]): ax.plot([-0.02, -0.02], [y - 0.38, y + 0.38], color=UPCOL[UPPER[cat]], lw=2.2, transform=ax.get_yaxis_transform(), clip_on=False, solid_capstyle='butt')
    if marks:
        for t, cat in zip(ax.get_yticklabels(), cats[::-1]):
            if cat in marks: t.set_color('#8A8A8A')
FOOT = ('Bars: share of the category with ANCOVA P < 0.05 (colour: the arm in which the member is higher).  Red dashed line: the same share over all categorised {u}.\n'
        'P: two-sided label-randomisation test of the difference between the category and that overall share (arm labels of the 43 women permuted 2,000 times); ▲ more, ▼ less responsive than average.')
def draw_sens_all(lv, key):
    cs = SETS[key]; cats = [c for c in CAT_ORDER if c in set(ST[lv].assigned_category)]; n = len(cats); H = 30 + 3.9 * n; W = 72 + 52 * len(cs); fig = new_fig(W, H)
    gs = fig.add_gridspec(1, len(cs), left=56 / W, right=1 - 17 / W, top=1 - 14 / H, bottom=14 / H, wspace=0.52); d0 = ST[lv][ST[lv].contrast.isin(cs)]; lim = 5 * np.ceil(max(d0.up_pct.max(), d0.down_pct.max(), 20) / 5 + 1)
    for k, c in enumerate(cs):
        ax = fig.add_subplot(gs[0, k]); bars(ax, lv, c, cats, lim, stacked=False)
        if k == 0: ylabels(ax, lv, cats)
        else: ax.set_yticklabels([])
    fig.text(0.5 + 20 / W, 5.6 / H, f"Share of the category's {'KOs' if lv == 'KO' else 'EC numbers'} with P < 0.05 (%)", fontsize=FS, ha='center', va='bottom')
    fig.text(0.01, 1 - 0.8 / H, f'How strongly each functional category responds — {LVT[lv]}, baseline-adjusted ANCOVA', fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 4.4 / H, FOOT.format(u='KOs' if lv == 'KO' else 'EC numbers'), fontsize=FS - 1.1, va='top'); save_panel(fig, f'{key}_sensitivity_all_{lv}', folder=S3)
def draw_sens_selected(lv, key, n_ref=3):
    cs = SETS[key]; d0 = ST[lv][ST[lv].contrast.isin(cs)]; pmin = d0.groupby('assigned_category').P_excess.min(); sig = list(pmin[pmin < 0.05].index)
    nn = ST[lv].drop_duplicates('assigned_category').set_index('assigned_category').n; ref = list(pmin[(pmin >= 0.2) & (nn.reindex(pmin.index) >= 50)].sort_values(ascending=False).index[:n_ref])
    last = ST[lv][ST[lv].contrast == cs[-1]].set_index('assigned_category').excess_pct; cats = sorted(sig + ref, key=lambda c: -last[c]); n = len(cats); H = 30 + 4.6 * n; W = 72 + 50 * len(cs); fig = new_fig(W, H)
    gs = fig.add_gridspec(1, len(cs), left=56 / W, right=1 - 17 / W, top=1 - 15 / H, bottom=15 / H, wspace=0.5); lim = d0[d0.assigned_category.isin(cats)].share_pct.max() * 1.3
    for k, c in enumerate(cs):
        ax = fig.add_subplot(gs[0, k]); bars(ax, lv, c, cats, lim, stacked=True)
        if k == 0: ylabels(ax, lv, cats, marks=set(ref))
        else: ax.set_yticklabels([])
        a, b = PAIR[c]; ax.legend(handles=[Patch(fc=VC[a], label=f'higher in {a}'), Patch(fc=VC[b], label=f'higher in {b}')], loc='lower right', fontsize=FS - 1.4, handlelength=0.9, handleheight=0.7, borderaxespad=0.2, labelspacing=0.25)
    fig.text(0.5 + 20 / W, 6.6 / H, f"Share of the category's {'KOs' if lv == 'KO' else 'EC numbers'} with P < 0.05 (%)", fontsize=FS, ha='center', va='bottom')
    fig.text(0.01, 1 - 0.8 / H, f'Categories that respond more or less than average — {LVT[lv]}, baseline-adjusted ANCOVA', fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 5.2 / H, FOOT.format(u='KOs' if lv == 'KO' else 'EC numbers') + f'  Shown: categories with P < 0.05 in a contrast, and {len(ref)} average ones (grey names).', fontsize=FS - 1.1, va='top')
    save_panel(fig, f'{key}_sensitivity_selected_{lv}', folder=S3)

# ================================================================== 1. routes with a physiological rationale
SEL = [('1_LPS_lipid-IVA', 'NAGLIPASYN-PWY'), ('1_LPS_CMP-KDO', 'PWY-1269'), ('2_inositol_degradation', 'PWY-7237'), ('2_inositol_degradation_I', 'P562-PWY'), ('3_propionate_succinate_route', 'P108-PWY'),
       ('4_biotin', 'BIOTIN-BIOSYNTHESIS-PWY'), ('4_biotin_precursor', 'PWY-6519'), ('5_purine_nucleoside_degradation', 'PWY0-1296'), ('5_purine_deoxynucleoside_degradation', 'PWY0-1297')]
RC = {'three': [('est_MICT_vs_C', 'P_MICT_vs_C', 'MICT −\ncontrol'), ('est_HIIT_vs_C', 'P_HIIT_vs_C', 'HIIT −\ncontrol'), ('est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'HIIT −\nMICT')], 'two': ACOLS['two']}
def draw_route(pw, key, name):
    cols = RC[key]; tp = V.T['pathway'].set_index('feature'); rows = [('pathway', pw)] + [('EC', f) for f in V.members(pw, 'EC')] + [('KO', f) for f in V.members(pw, 'KO')]; n = len(rows) + 1.2; H = 24 + 3.3 * n; W = 150; fig = new_fig(W, H)
    ax = fig.add_axes([104 / W, 6 / H, 11 * len(cols) / W, 1 - 24 / H]); norm = TwoSlopeNorm(0, -1.0, 1.0); y = n; ylast = {}
    for lv, f in rows:
        if lv not in ylast and lv != 'pathway': y -= 0.6
        y -= 1; ylast.setdefault(lv, []).append(y); r = V.EST[lv].loc[f]; q = V.T[lv].set_index('feature').loc[f]
        for j, cc in enumerate(cols):
            v, p = r[cc[0]], r[cc[1]]; qq = q.get('q' + cc[0][3:], np.nan); dark = abs(v) > 0.62
            ax.add_patch(plt.Rectangle((j, y), 1, 1, fc=V.DIV(norm(np.clip(v, -1, 1))), ec='black' if qq < 0.05 else 'white', lw=0.9 if qq < 0.05 else 0.5, zorder=3 if qq < 0.05 else 2))
            ax.text(j + 0.5, y + 0.5, f'{v:+.2f}' + ('*' if p < 0.05 else ''), ha='center', va='center', fontsize=FS - 1.4, fontweight='bold' if p < 0.05 else 'normal', color='white' if dark else 'black', zorder=4)
        ax.text(len(cols) + 0.2, y + 0.5, f'{r.mean_cpm:,.0f}', fontsize=FS - 1.3, ha='left', va='center', color='#555555'); nm = V.row_name(lv, f, 58)
        ax.text(-0.3, y + 0.5, (f + '   ' + nm) if lv == 'pathway' else f"{f.replace('EC:', 'EC ')}   {nm}" if lv == 'EC' else f'{f}   {V.symbol(f)}   {V.row_name(lv, f, 44)}', ha='right', va='center', fontsize=FS - 0.6, fontweight='bold' if lv == 'pathway' else 'normal')
    for lv, lab in [('EC', 'EC numbers'), ('KO', 'KEGG orthologs')]:
        if lv in ylast: ax.plot([-8.9, -8.9], [min(ylast[lv]) + 0.05, max(ylast[lv]) + 0.95], color='black', lw=0.8, clip_on=False); ax.text(-9.15, (min(ylast[lv]) + max(ylast[lv]) + 1) / 2, lab, rotation=90, ha='right', va='center', fontsize=FS - 0.6)
    head(ax, cols, n); ax.text(len(cols) / 2, n + 2.5, 'baseline-adjusted difference (ANCOVA)', fontsize=FS - 0.6, ha='center', va='bottom', fontweight='bold')
    ax.text(len(cols) + 0.2, n + 0.2, 'mean\nCPM', fontsize=FS - 1.0, ha='left', va='bottom', linespacing=0.95); ax.set_xlim(0, len(cols)); ax.set_ylim(min(min(v) for v in ylast.values()) - 0.1, n); ax.axis('off')
    fig.text(0.01, 1 - 0.8 / H, f"{pw}   {tp.loc[pw, 'description']}", fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 2.6 / H, 'log$_2$ CPM units; * P < 0.05; boxed, q < 0.05 across the features of the level.  Members below the abundance screen are not shown.', fontsize=FS - 1.1, va='top'); save_panel(fig, name, folder=R1)
def draw_route_overview():
    cols = RC['three'] + [ACOLS['two'][0]]; tp = V.EST['pathway']; n = len(SEL); H = 24 + 4.2 * n; W = 170; fig = new_fig(W, H); ax = fig.add_axes([92 / W, 6 / H, 12 * len(cols) / W, 1 - 22 / H]); rows = []
    norm = V.tiles(ax, [tp.loc[pw] for _, pw in SEL], lambda i: n - 1 - i, 1.0, numbers=True, cols=cols); head(ax, cols, n)
    for i, (topic, pw) in enumerate(SEL):
        y = n - 1 - i; nm = str(tp.loc[pw, 'description']); ax.text(-0.25, y + 0.5, f'{pw}   {nm if len(nm) <= 46 else nm[:44] + "…"}', ha='right', va='center', fontsize=FS - 0.5)
        e, k = V.same_sign(pw, 'EC', 'HIIT_vs_MICT'), V.same_sign(pw, 'KO', 'HIIT_vs_MICT'); ax.text(len(cols) + 0.25, y + 0.5, f'EC {e[1]}/{e[0]} ({e[2]} with P < 0.05)    KO {k[1]}/{k[0]} ({k[2]} with P < 0.05)', ha='left', va='center', fontsize=FS - 1.1, color='#333333')
        rows.append(dict(topic=topic, pathway=pw, description=nm, **{c[0]: tp.loc[pw, c[0]] for c in cols}, **{c[1]: tp.loc[pw, c[1]] for c in cols}, q_HIIT_vs_MICT=V.T['pathway'].set_index('feature').loc[pw, 'q_HIIT_vs_MICT'],
                         EC_tested=e[0], EC_same_direction=e[1], EC_same_direction_P05=e[2], KO_tested=k[0], KO_same_direction=k[1], KO_same_direction_P05=k[2], KO_opposite_P05=k[3]))
    ax.text(len(cols) + 0.25, n + 0.2, 'members in the direction of the pathway\n(HIIT − MICT)', ha='left', va='bottom', fontsize=FS - 1.0, linespacing=0.95); ax.set_xlim(0, len(cols)); ax.set_ylim(0, n); ax.axis('off')
    fig.text(0.01, 1 - 0.8 / H, 'Routes with a physiological rationale: baseline-adjusted differences at pathway level (ANCOVA, log$_2$ CPM; * P < 0.05)', fontsize=6.2, va='top', fontweight='bold')
    save_panel(fig, '0_overview_selected_routes', folder=R1); pd.DataFrame(rows).to_csv(f'{V9}/tables/selected_routes.tsv', sep='\t', index=False)

if __name__ == '__main__':
    what = sys.argv[1:] or ['ancova', 'sensitivity', 'routes']
    if 'ancova' in what:
        for key in SETS:
            draw_strips(key); draw_category_changes(key)
            for lv in ['KO', 'EC']: draw_enrichment(lv, key)
            for lv in V.LEVELS:
                for c in SETS[key]: draw_consistent(lv, c, key)
    if 'sensitivity' in what:
        for key in SETS:
            for lv in ['KO', 'EC']: draw_sens_all(lv, key); draw_sens_selected(lv, key)
    if 'routes' in what:
        draw_route_overview(); src = os.path.join(PANELS, 'Figure6', '5_multi_resolution', 'routes')
        for topic, pw in SEL:
            for ext in ('svg', 'jpg'): shutil.copy2(os.path.join(src, f'route_{pw}.{ext}'), os.path.join(R1, f'{topic}_{pw}__full.{ext}'))
            for key in SETS: draw_route(pw, key, f'{topic}_{pw}__ANCOVA_{key}')
    print('done', what)
