"""p113_draw_figure6_v8.py — panels for Figure 6, v8 (PI 2026-11-18).  Everything is drawn on the baseline-adjusted ANCOVA (week 12 ~ baseline + arm).

03_figure_panels/Figure6/
  1_screens/               volcano_<level>_two / _three      effect against -log10 P for MetaCyc pathways, EC numbers and KEGG orthologs
                                                             two   = Exercise vs control | HIIT vs MICT
                                                             three = MICT vs control | HIIT vs control | HIIT vs MICT
                           volcano_all_levels_two / _three   the three levels stacked
                           screen_labels.tsv                 full names of the labelled features
  2_categories/            strips_two / strips_three         every KO in its functional category (TNT Fig. 2A), signed -log10 P
                           strips_<contrast>                 one contrast
                           enrichment_KO / enrichment_EC     robust perturbation score per category and contrast (TNT Fig. 2B)
                           category_changes                  summed abundance per category: baseline difference, change within arm, ANCOVA
  3_sensitivity/           sensitivity_matrix_<KO|EC>        share of each category that responds, by direction, per contrast + the three-arm test
                           sensitivity_map_<KO|EC>           exercise yes/no (x) against training modality (y)
                           sensitivity_curves_KO             cumulative share of KOs below a P threshold per category (TNT cumulative curves)
                           sensitivity_matrix_KO_baseline    the same matrix for the baseline differences (reference: what allocation alone gives)
  4_consistent_features/   model_agreement_<level>           ANCOVA t against change-score t; features that pass both
                           consistent_<level>_<contrast>     those features with baseline difference, change within arm and ANCOVA
  5_multi_resolution/      summary_HIIT_vs_MICT              the screened pathways with their EC numbers and orthologs, cell by cell
                           route_<pathway>                   one pathway: pathway, EC numbers, orthologs (format of the propionate route matrix)
Tables: 05_output/97_tests_*, 103_*, 112_pathway_members (p97, p103, p112).  Nothing is computed here except display quantities."""
import json, pickle, re, sys
from p00_setup import *
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from scipy.stats import mannwhitneyu
rcParams.update({'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold', 'mathtext.sf': 'Arial', 'mathtext.cal': 'Arial', 'mathtext.tt': 'Arial'})

F6 = os.path.join(PANELS, 'Figure6'); FS = 5.6
LEVELS = ['pathway', 'EC', 'KO']; LVT = {'pathway': 'MetaCyc pathways', 'EC': 'EC numbers', 'KO': 'KEGG orthologs'}
T = {lv: pd.read_csv(f'{OUT}/97_tests_{lv}.tsv', sep='\t') for lv in LEVELS}
K = pickle.load(open(f'{OUT}/_ko103.pkl', 'rb')); CAT_ORDER, UP_ORDER, UPPER = K['CAT_ORDER'], K['UP_ORDER'], K['UPPER']
PER = pd.read_csv(f'{OUT}/103_ko_all_estimates.tsv', sep='\t').set_index('KO'); LONG = pd.read_csv(f'{OUT}/103_ko_assignments_long.tsv', sep='\t')
CAT = {'KO': pd.read_csv(f'{OUT}/103_category_KO.tsv', sep='\t'), 'EC': pd.read_csv(f'{OUT}/103_category_EC.tsv', sep='\t')}
GC = pd.read_csv(f'{OUT}/103_global_counts.tsv', sep='\t'); SUMC = pd.read_csv(f'{OUT}/103_category_summed_abundance.tsv', sep='\t').set_index('set')
F4 = {lv: pd.read_csv(f'{OUT}/103_four_statistics_{lv}.tsv', sep='\t').set_index('feature') for lv in LEVELS}
CONC = pd.read_csv(f'{OUT}/103_consistent_counts.tsv', sep='\t'); CONF = pd.read_csv(f'{OUT}/103_consistent_features.tsv', sep='\t')
PMEM = pd.read_csv(f'{OUT}/112_pathway_members.tsv', sep='\t'); PSET = {lv: pd.read_csv(f'{OUT}/103_pathway_sets_{lv}.tsv', sep='\t') for lv in ['EC', 'KO']}
P97 = pickle.load(open(f'{OUT}/_picrust97.pkl', 'rb')); GRP = np.asarray(P97['grp'])
CONTRASTS = ['Ex_vs_C', 'MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']; PAIR = {'Ex_vs_C': ('Exercise', 'Control'), 'MICT_vs_C': ('MICT', 'Control'), 'HIIT_vs_C': ('HIIT', 'Control'), 'HIIT_vs_MICT': ('HIIT', 'MICT')}
CT = {'Ex_vs_C': 'Exercise vs control', 'MICT_vs_C': 'MICT vs control', 'HIIT_vs_C': 'HIIT vs control', 'HIIT_vs_MICT': 'HIIT vs MICT', 'three_arms': 'Any difference\namong the three arms'}
SETS = {'two': ['Ex_vs_C', 'HIIT_vs_MICT'], 'three': ['MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']}
VC = {'Control': '#3A3A3A', 'MICT': '#E6872E', 'HIIT': '#6F63B5', 'Exercise': '#3E3A9C'}; NS = '#D6D6D6'          # vivid arm colours on the screens; control dark so that it stands off the grey of the non-significant points
UPCOL = {'Ecological interaction': '#71BE81', 'Biomolecule metabolism': '#DB9261', 'Energy metabolism': '#E6B750', 'Information processing': '#7BAADD', 'Cellular processes': '#A991CF'}      # TNT Fig. 2
DIV = LinearSegmentedColormap.from_list('div', ['#2166AC', '#F7F7F7', '#B2182B'])
def fp(p): return '< 0.001' if p < 0.001 else f'{p:.3f}' if p < 0.1 else f'{p:.2f}'
def style(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=FS, length=2, width=0.5, pad=1.5)
    for s in ('left', 'bottom'): ax.spines[s].set_linewidth(0.5)
def wrap(s, w=17):
    out, line = [], ''
    for tok in s.replace('/', '/ ').split(' '):
        if len(line) + len(tok) > w and line: out.append(line.rstrip()); line = ''
        line += tok + ('' if tok.endswith('/') else ' ')
    out.append(line.rstrip()); return '\n'.join(out)
def symbol(ko):
    if ko in PER.index and isinstance(PER.loc[ko, 'symbol'], str):
        for s in PER.loc[ko, 'symbol'].split(','):
            s = s.strip()
            if s and not re.match(r'^(E\d|K\d{5})', s): return s
    return ko
def flabel(lv, f): return f if lv == 'pathway' else f.replace('EC:', 'EC ') if lv == 'EC' else symbol(f)
def fname(lv, f):
    d = T[lv].set_index('feature').description.get(f, ''); return re.sub(r'\s*\[EC:[^\]]*\]', '', str(d)).split('; ')[-1] if isinstance(d, str) else ''
def gcount(lv, stat, c, a=0.05): return GC[(GC.level == lv) & (GC.statistic == stat) & (GC.contrast == c) & (GC.alpha == a)].iloc[0]

# ================================================================== 1. screens
LABELLED = []
def volcano(ax, lv, c, xlim, ymax, n_first=4, n_second=3, ylab=True):
    d = T[lv]; a, b = PAIR[c]; x, p, q = d[f'est_{c}'].values, d[f'P_{c}'].values, d[f'q_{c}'].values; y = -np.log10(p); xc = np.clip(x, -xlim * 0.97, xlim * 0.97)
    nom = (p < 0.05) & ~(q < 0.05); sig = q < 0.05; ns = ~(p < 0.05); col = np.where(x > 0, VC[a], VC[b])
    ax.scatter(xc[ns], y[ns], s=2.6, color=NS, lw=0, zorder=2)
    ax.scatter(xc[nom], y[nom], s=6.5, c=list(col[nom]), lw=0, alpha=0.9, zorder=3)
    ax.scatter(xc[sig], y[sig], s=13, c=list(col[sig]), edgecolor='black', lw=0.45, zorder=4)
    ax.axvline(0, color='#9A9A9A', lw=0.4, zorder=1); ax.axhline(-np.log10(0.05), color='#777777', lw=0.4, ls=(0, (4, 3)), zorder=1)
    if sig.any(): ax.axhline(-np.log10(p[sig].max()), color='black', lw=0.45, ls=(0, (1, 2)), zorder=1); ax.text(xlim * 0.985, -np.log10(p[sig].max()), 'q = 0.05', fontsize=FS - 1.5, ha='right', va='bottom')
    up, dn = int(((p < 0.05) & (x > 0)).sum()), int(((p < 0.05) & (x < 0)).sum())
    ax.text(0.985, 0.975, f'higher in {a}\n{up}', transform=ax.transAxes, fontsize=FS - 0.3, color=VC[a], ha='right', va='top', fontweight='bold', linespacing=1.15)
    ax.text(0.015, 0.975, f'higher in {b}\n{dn}', transform=ax.transAxes, fontsize=FS - 0.3, color=VC[b], ha='left', va='top', fontweight='bold', linespacing=1.15)
    # labels: the exercise side (for HIIT vs MICT both sides) gets at least as many as the control side
    boxes = []                                          # labels already placed in this panel: (x left, x right, y)
    order = np.argsort(p); right = [i for i in order if x[i] > 0 and p[i] < 0.05][:n_first]; left = [i for i in order if x[i] < 0 and p[i] < 0.05][:n_first if b != 'Control' else n_second]
    for side, idx in (('right', right), ('left', left)):
        idx = sorted(idx, key=lambda i: -y[i]); ypos = []; step = ymax * 0.066; floor = max(-np.log10(0.05) + 0.35, 1.75)
        for i in idx:
            yy = min(y[i], ymax * 0.8)
            if any(abs(yy - y0) < step for y0 in ypos):                       # stack below the labels already placed, but never into the cloud of non-significant points: then go above
                yy = min(ypos) - step
                if yy < floor: yy = min(max(ypos) + step, ymax * 0.84)
            ypos.append(yy); out = xlim * 0.05; lab = flabel(lv, d.feature.values[i]); wlab = len(lab) * 0.036 * xlim
            xt = xc[i] + out if side == 'right' else xc[i] - out; ha = 'left' if side == 'right' else 'right'
            if side == 'right' and xt + wlab > xlim * 0.99: xt, ha = xc[i] - out, 'right'
            if side == 'left' and xt - wlab < -xlim * 0.99: xt, ha = xc[i] + out, 'left'
            for _ in range(8):                               # a label turned inwards must not sit on a label of the other side
                xa, xb = (xt, xt + wlab) if ha == 'left' else (xt - wlab, xt)
                if not any(abs(yy - b3) < step and xa < b2 and xb > b1 for b1, b2, b3 in boxes): break
                yy += step
            xa, xb = (xt, xt + wlab) if ha == 'left' else (xt - wlab, xt); boxes.append((xa, xb, yy)); ypos[-1] = yy
            ax.text(xt, yy, lab, fontsize=FS - 1.1, ha=ha, va='center', zorder=6, style='italic' if lv == 'KO' and not lab.startswith('K0') else 'normal',
                    bbox=dict(fc='white', ec='none', alpha=0.75, pad=0.25))
            if abs(yy - y[i]) > ymax * 0.03: ax.plot([xc[i], xt], [y[i], yy], color='#888888', lw=0.3, zorder=5)
            LABELLED.append(dict(level=lv, contrast=c, feature=d.feature.values[i], label=flabel(lv, d.feature.values[i]), name=fname(lv, d.feature.values[i]), estimate=x[i], P=p[i], q=q[i], higher_in=a if x[i] > 0 else b))
    ax.set_xlim(-xlim, xlim); ax.set_ylim(0, ymax); ax.set_xlabel(f'{a} − {b} (Δ log$_2$ CPM)', fontsize=FS + 0.2)
    if ylab: ax.set_ylabel('−log$_{10}$ P', fontsize=FS + 0.2)
    ax.set_title(CT[c], fontsize=7, pad=4, fontweight='bold'); style(ax)
def vlimits(lv, cs):
    xs = np.concatenate([T[lv][f'est_{c}'].abs().values for c in cs]); ps = np.concatenate([T[lv][f'P_{c}'].values for c in cs]); return float(np.nanpercentile(xs, 99.6)) * 1.1, max(float(-np.log10(np.nanmin(ps))) * 1.3, 3.2)
def draw_volcano(lv, key):
    cs = SETS[key]; n = len(cs); fig = new_fig(62 * n, 60); gs = fig.add_gridspec(1, n, left=0.11 if n == 2 else 0.075, right=0.985, top=0.83, bottom=0.17, wspace=0.26); xl, ym = vlimits(lv, cs)
    for k, c in enumerate(cs): volcano(fig.add_subplot(gs[0, k]), lv, c, xl, ym, ylab=(k == 0))
    fig.text(0.01, 0.985, f'{LVT[lv]} (n = {len(T[lv]):,}), baseline-adjusted ANCOVA', fontsize=6.6, va='top')
    save_panel(fig, f'volcano_{lv}_{key}', folder=os.path.join(F6, '1_screens'))
def draw_volcano_all(key):
    cs = SETS[key]; n = len(cs); fig = new_fig(62 * n, 172); gs = fig.add_gridspec(3, n, left=0.12 if n == 2 else 0.085, right=0.985, top=0.955, bottom=0.06, wspace=0.26, hspace=0.5)
    for r, lv in enumerate(LEVELS):
        xl, ym = vlimits(lv, cs)
        for k, c in enumerate(cs):
            ax = fig.add_subplot(gs[r, k]); volcano(ax, lv, c, xl, ym, ylab=(k == 0))
            if k == 0: ax.text(-0.3 if n == 2 else -0.27, 0.5, f'{LVT[lv]}\n(n = {len(T[lv]):,})', transform=ax.transAxes, rotation=90, fontsize=6.6, ha='center', va='center', fontweight='bold', linespacing=1.2)
            if r > 0: ax.set_title('')
    save_panel(fig, f'volcano_all_levels_{key}', folder=os.path.join(F6, '1_screens'))

# ================================================================== 2. categories (ANCOVA)
def strips(ax, c, labels=True, gap=10):
    a, b = PAIR[c]; d = LONG.copy(); d['p'] = d[f'P_{c}'].clip(lower=1e-12); d['y'] = -np.log10(d.p) * np.sign(d[f'est_{c}']); x0 = 0; ticks = []; ymax = max(np.abs(d.y).max() * 1.05, 3.0)
    for cat in CAT_ORDER:
        e = d[d.assigned_category == cat].sort_values('y', ascending=False); n = len(e)
        if n < 15: continue                                   # categories below 15 KOs are not scored (TNT rule) and not drawn
        x = x0 + np.arange(n); yv = e.y.values; sig = e.p.values < 0.05
        ax.scatter(x[~sig], yv[~sig], s=1.3, color='#CFCFCF', lw=0, zorder=2)
        ax.scatter(x[sig & (yv > 0)], yv[sig & (yv > 0)], s=3.0, color=VC[a], lw=0, zorder=3); ax.scatter(x[sig & (yv < 0)], yv[sig & (yv < 0)], s=3.0, color=VC[b], lw=0, zorder=3)
        ax.text(x0 + n / 2, ymax * 1.02, f'{int((sig & (yv > 0)).sum())}', fontsize=FS - 1.2, ha='center', va='bottom', color=VC[a], fontweight='bold')
        ax.text(x0 + n / 2, -ymax * 1.02, f'{int((sig & (yv < 0)).sum())}', fontsize=FS - 1.2, ha='center', va='top', color=VC[b], fontweight='bold')
        ax.plot([x0, x0 + n - 1], [-ymax * 1.2, -ymax * 1.2], color=UPCOL[UPPER[cat]], lw=2.2, solid_capstyle='butt', clip_on=False, zorder=4)
        ax.axvline(x0 - gap / 2, color='#DDDDDD', lw=0.4, zorder=1); ticks.append((x0 + n / 2, cat, n)); x0 += n + gap
    ax.axvline(x0 - gap / 2, color='#DDDDDD', lw=0.4, zorder=1)
    for s in (1, -1): ax.axhline(s * -np.log10(0.05), color='#777777', lw=0.4, ls=(0, (4, 3)), zorder=1)
    ax.axhline(0, color='#999999', lw=0.4, zorder=1); ax.set_xlim(-gap, x0); ax.set_ylim(-ymax * 1.22, ymax * 1.22); ax.set_xticks([]); style(ax); ax.spines['bottom'].set_visible(False)
    ax.set_ylabel('Signed −log$_{10}$ P', fontsize=FS); yt = [t for t in range(-6, 7, 2) if abs(t) <= ymax]; ax.set_yticks(yt); ax.set_yticklabels([f'{abs(t):g}' for t in yt])
    ax.text(1.003, 0.76, f'higher in\n{a}', transform=ax.transAxes, fontsize=FS - 0.8, color=VC[a], va='center', ha='left', fontweight='bold')
    ax.text(1.003, 0.24, f'higher in\n{b}', transform=ax.transAxes, fontsize=FS - 0.8, color=VC[b], va='center', ha='left', fontweight='bold')
    if labels:
        for k, (xm, cat, n) in enumerate(ticks): ax.text(xm, -ymax * (1.42, 2.04, 2.66)[k % 3], wrap(cat) + f'\n({n})', fontsize=FS - 1.5, ha='center', va='top', linespacing=0.92)
def upper_legend(fig, y=0.99): fig.legend(handles=[Line2D([], [], marker='s', ls='', color=UPCOL[u], ms=3.4, label=u) for u in UP_ORDER], loc='upper right', bbox_to_anchor=(0.995, y), ncol=5, fontsize=FS - 0.6, handletextpad=0.2, columnspacing=1.0)
def strip_title(ax, c):
    r = gcount('KO', 'ANCOVA', c); ax.text(0.0, 1.11, f'{CT[c]}  (P < 0.05 in {int(r.observed)} of {int(r.features):,} KOs; randomisation P = {fp(r.P_randomisation)})', transform=ax.transAxes, fontsize=6.2, fontweight='bold', va='bottom')
def draw_strips_set(key):
    cs = SETS[key]; n = len(cs); H = 44 * n + 30; fig = new_fig(184, H); upper_legend(fig, 1 - 3.6 / H)
    for k, c in enumerate(cs):
        ax = fig.add_axes([0.055, 1 - (13 + 44 * k + 31) / H, 0.885, 31 / H]); strips(ax, c, labels=(k == n - 1)); strip_title(ax, c)
    fig.text(0.01, 1 - 0.6 / H, 'KEGG orthologs by functional category, baseline-adjusted ANCOVA.  Numbers: KOs with P < 0.05 in each direction.', fontsize=6.2, va='top')
    save_panel(fig, f'strips_{key}', folder=os.path.join(F6, '2_categories'))
def draw_strips(c):
    fig = new_fig(184, 74); ax = fig.add_axes([0.055, 0.44, 0.885, 0.4]); strips(ax, c); upper_legend(fig, 0.99); strip_title(ax, c); save_panel(fig, f'strips_{c}', folder=os.path.join(F6, '2_categories'))

def draw_enrichment(lv, contrasts=('Ex_vs_C', 'MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT')):
    d0 = CAT[lv][(CAT[lv].statistic == 'ANCOVA') & CAT[lv].contrast.isin(contrasts)]; cats = [c for c in CAT_ORDER if c in set(d0.assigned_category)]; H = 36 + 3.4 * len(cats); fig = new_fig(184, H)
    gs = fig.add_gridspec(1, len(contrasts), left=0.2, right=0.9, top=1 - 16 / H, bottom=19 / H, wspace=0.14); zmax = max(4.6, np.abs(d0.Z_competitive).max() * 1.12); zmin = min(-3.2, d0.Z_competitive.min() * 1.12); pmax = 4.0
    cm = LinearSegmentedColormap.from_list('p', ['#F7E5E7', '#A74253'])
    for k, c in enumerate(contrasts):
        ax = fig.add_subplot(gs[0, k]); d = d0[d0.contrast == c].set_index('assigned_category'); a, b = PAIR[c]
        for y, cat in enumerate(cats[::-1]):
            if cat not in d.index: continue
            r = d.loc[cat]; ax.plot([0, r.Z_competitive], [y, y], color='#C4C4C4', lw=0.6, zorder=1)
            ax.scatter([r.Z_competitive], [y], s=6 + r.n / 5.5, c=[cm(min(-np.log10(r.P_competitive), pmax) / pmax)], marker='^' if r.n < 20 else 'o', edgecolor='#333333', lw=0.4, zorder=3)
            if r.q_competitive < 0.05: ax.text(r.Z_competitive + 0.5, y - 0.1, '*', fontsize=FS + 1, ha='center', va='center', fontweight='bold')
            if r.P_randomisation < 0.05: ax.text(r.Z_competitive + (0.95 if r.q_competitive < 0.05 else 0.5), y, '†', fontsize=FS - 0.4, ha='center', va='center')
            ax.text(1.02, y, '▲' if r.mean_t > 0 else '▼', transform=ax.get_yaxis_transform(), fontsize=FS - 1.6, color=VC[a] if r.mean_t > 0 else VC[b], va='center', ha='left', alpha=1.0 if r.P_direction < 0.05 else 0.3)
        ax.axvline(0, color='#888888', lw=0.4, ls=(0, (4, 3))); ax.set_xlim(zmin, zmax); ax.set_ylim(-0.7, len(cats) - 0.3); ax.set_yticks(range(len(cats)))
        ax.set_yticklabels(cats[::-1] if k == 0 else [], fontsize=FS - 0.3); ax.set_xlabel('Robust perturbation score', fontsize=FS); r0 = gcount(lv, 'ANCOVA', c)
        ax.set_title(f'{CT[c]}\n{int(r0.observed)} nominal (P = {fp(r0.P_randomisation)})', fontsize=6.0, pad=3, linespacing=1.25); style(ax)
        if k == 0:
            for y, cat in enumerate(cats[::-1]): ax.plot([-0.012, -0.012], [y - 0.38, y + 0.38], color=UPCOL[UPPER[cat]], lw=2.2, transform=ax.get_yaxis_transform(), clip_on=False, solid_capstyle='butt')
    sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, pmax)); cax = fig.add_axes([0.935, 0.52, 0.012, 0.24]); cb = fig.colorbar(sm, cax=cax); cb.ax.tick_params(labelsize=FS - 1, length=1.5, width=0.4); cb.outline.set_linewidth(0.4)
    cax.set_title('−log$_{10}$ P', fontsize=FS - 0.8, pad=3)
    h = [plt.scatter([], [], s=6 + n / 5.5, facecolor='#999999', edgecolor='#333333', lw=0.4, label=str(n)) for n in ((50, 150, 250) if lv == 'KO' else (20, 50, 100))]
    fig.legend(handles=h, title='KOs' if lv == 'KO' else 'EC numbers', loc='center left', bbox_to_anchor=(0.918, 0.3), fontsize=FS - 1, title_fontsize=FS - 0.8, labelspacing=0.7, handletextpad=0.4)
    fig.legend(handles=[Line2D([], [], marker='s', ls='', color=UPCOL[u], ms=3.4, label=u) for u in UP_ORDER], loc='upper right', bbox_to_anchor=(0.995, 1 - 4.6 / H), ncol=5, fontsize=FS - 0.6, handletextpad=0.2, columnspacing=1.0)
    fig.text(0.01, 1 - 0.8 / H, f"Which functional categories carry the differences — {LVT[lv]}, baseline-adjusted ANCOVA", fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 7.6 / H, 'Score: mean share of the member P values below eight thresholds (0.005–0.5), as Z against 10,000 random sets of the same size.  * q < 0.05 across the categories of a contrast.  † the category score exceeds the label-randomisation null (P < 0.05).\n'
             '▲▼ mean direction of the members (first arm higher / lower); solid when its randomisation P < 0.05.  Triangles: fewer than 20 members.  Under each title: number of nominal features of the contrast and the randomisation P of that number.', fontsize=FS - 1.1, va='top')
    save_panel(fig, f'enrichment_{lv}', folder=os.path.join(F6, '2_categories'))

# tiles shared by the category, feature and route panels
def est_frame(lv):
    """per feature: baseline differences, change within arm, ANCOVA estimates (all contrasts)."""
    t = T[lv].set_index('feature'); L = P97['LOGS'][lv].loc[t.index]; X = L[P97['B']].values; E = t[[c for c in t.columns if re.match(r'^(est|P|q|meanD|medianD|Pwsr)_', c)] + ['mean_cpm', 'description']].copy()
    for c, (a, b) in PAIR.items():
        ma = GRP != 'Control' if a == 'Exercise' else GRP == a; mb = GRP == b; E[f'baseDiff_{c}'] = X[:, ma].mean(1) - X[:, mb].mean(1); E[f'Pbase_{c}'] = F4[lv].loc[t.index, f'P_baseline_{c}'].values
    return E
EST = {lv: est_frame(lv) for lv in LEVELS}
TCOLS = [('baseDiff_MICT_vs_C', 'Pbase_MICT_vs_C', 'MICT − C'), ('baseDiff_HIIT_vs_C', 'Pbase_HIIT_vs_C', 'HIIT − C'), ('baseDiff_HIIT_vs_MICT', 'Pbase_HIIT_vs_MICT', 'HIIT − MICT'), None,
         ('meanD_Control', 'Pwsr_Control', 'Control'), ('meanD_MICT', 'Pwsr_MICT', 'MICT'), ('meanD_HIIT', 'Pwsr_HIIT', 'HIIT'), None,
         ('est_MICT_vs_C', 'P_MICT_vs_C', 'MICT − C'), ('est_HIIT_vs_C', 'P_HIIT_vs_C', 'HIIT − C'), ('est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'HIIT − MICT')]
TGRP = [(1.5, 'baseline\ndifference'), (5.5, 'change\nwithin arm'), (9.5, 'ANCOVA\n(week 12 | baseline)')]
def tiles(ax, rows, y_of, vmax, numbers=False, cols=TCOLS):
    norm = TwoSlopeNorm(0, -vmax, vmax)
    for i, r in enumerate(rows):
        for j, cc in enumerate(cols):
            if cc is None: continue
            v, p = r[cc[0]], r[cc[1]]; ax.add_patch(plt.Rectangle((j, y_of(i)), 1, 1, fc=DIV(norm(np.clip(v, -vmax, vmax))), ec='white', lw=0.5)); dark = abs(v) > 0.62 * vmax
            if numbers: ax.text(j + 0.5, y_of(i) + 0.5, f'{v:+.2f}' + ('*' if p < 0.05 else ''), ha='center', va='center', fontsize=FS - 1.5, fontweight='bold' if p < 0.05 else 'normal', color='white' if dark else 'black')
            elif p < 0.05: ax.text(j + 0.5, y_of(i) + 0.4, '*' if p >= 0.01 else '**', ha='center', va='center', fontsize=FS - 0.8, color='white' if dark else 'black')
    return norm
def tile_header(ax, ytop, cols=TCOLS, grp=TGRP):
    for j, cc in enumerate(cols):
        if cc: ax.text(j + 0.5, ytop + 0.25, cc[2], fontsize=FS - 1.0, rotation=45, ha='left', va='bottom')
    for xm, t in grp: ax.text(xm, ytop + 4.2, t, fontsize=FS - 0.8, ha='center', va='bottom', linespacing=1.2)
def tile_bar(fig, norm, rect, label='Δ log$_2$ CPM'):
    cax = fig.add_axes(rect); cb = fig.colorbar(plt.cm.ScalarMappable(cmap=DIV, norm=norm), cax=cax, orientation='horizontal'); cb.ax.tick_params(labelsize=FS - 1, length=1.5, width=0.4); cb.outline.set_linewidth(0.4); cax.set_title(label, fontsize=FS - 0.8, pad=2)
def draw_category_changes():
    cats = [c for c in CAT_ORDER if c in SUMC.index]; n = len(cats); H = 36 + 3.6 * n; fig = new_fig(160, H); ax = fig.add_axes([0.33, 9 / H, 0.52, 1 - 35 / H]); rows = [SUMC.loc[c] for c in cats]
    vmax = max(0.05, float(np.nanmax(np.abs(SUMC.loc[cats, [c[0] for c in TCOLS if c]].values)))); norm = tiles(ax, rows, lambda i: n - 1 - i, vmax, numbers=True); tile_header(ax, n)
    for i, cat in enumerate(cats):
        ax.plot([-0.14, -0.14], [n - 1 - i + 0.1, n - i - 0.1], color=UPCOL[UPPER[cat]], lw=2.2, clip_on=False, solid_capstyle='butt'); ax.text(-0.32, n - 0.5 - i, f'{cat}  ({int(SUMC.loc[cat, "n_KO"])})', ha='right', va='center', fontsize=FS - 0.3)
    ax.set_xlim(0, len(TCOLS)); ax.set_ylim(0, n); ax.axis('off'); tile_bar(fig, norm, [0.88, 0.45, 0.1, 1.6 / H])
    fig.text(0.01, 1 - 0.8 / H, 'Summed abundance of each functional category (number of KOs in brackets)', fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 4.5 / H, '* P < 0.05, not corrected for the 19 categories (baseline: Mann–Whitney; within arm: paired Wilcoxon; ANCOVA).', fontsize=FS - 0.8, va='top')
    save_panel(fig, 'category_changes', folder=os.path.join(F6, '2_categories'))

# ================================================================== 3. sensitivity of every category to exercise and to its modality
def place_labels(ax, xs, ys, labels, sizes, fs):
    """labels next to their points without leader lines: of eight positions the one that overlaps placed labels and other points least (preference: right, left, above, below)."""
    fig = ax.figure; fig.canvas.draw(); rd = fig.canvas.get_renderer(); inv = ax.transData.inverted(); pts = ax.transData.transform(np.column_stack([xs, ys])); placed = []
    x0, y0, x1, y1 = ax.get_window_extent(rd).extents; cand = [(0, 0.0), (180, 0.3), (90, 0.5), (270, 0.5), (45, 0.7), (315, 0.7), (135, 0.9), (225, 0.9)]
    for i in np.argsort(-np.asarray(sizes)):
        rad = np.sqrt(sizes[i]) / 2 * fig.dpi / 72; best = None
        for ang, pref in cand:
            dx, dy = np.cos(np.radians(ang)), np.sin(np.radians(ang)); px, py = pts[i][0] + dx * (rad + 2.5), pts[i][1] + dy * (rad + 2.5)
            ha = 'left' if dx > 0.3 else 'right' if dx < -0.3 else 'center'; va = 'bottom' if dy > 0.3 else 'top' if dy < -0.3 else 'center'
            t = ax.text(*inv.transform((px, py)), labels[i], fontsize=fs, ha=ha, va=va); bb = t.get_window_extent(rd); t.remove(); box = (bb.x0 - 1, bb.y0 - 1, bb.x1 + 1, bb.y1 + 1)
            ov = sum(max(0, min(box[2], q[2]) - max(box[0], q[0])) * max(0, min(box[3], q[3]) - max(box[1], q[1])) for q in placed)
            hit = sum(1 for j, q in enumerate(pts) if j != i and box[0] - 3 < q[0] < box[2] + 3 and box[1] - 3 < q[1] < box[3] + 3)
            out = max(0, x0 - box[0]) + max(0, box[2] - x1) + max(0, y0 - box[1]) + max(0, box[3] - y1); cost = ov * 0.2 + hit * 4 + out * 3 + pref
            if best is None or cost < best[0]: best = (cost, px, py, ha, va, box)
        _, px, py, ha, va, box = best; placed.append(box); ax.text(*inv.transform((px, py)), labels[i], fontsize=fs, ha=ha, va=va, zorder=5)
MEMB = {'KO': sorted(LONG.KO.unique()), 'EC': sorted(K['EM'].feature.unique())}
def overall(lv, c, tag='ancova'):
    f = F4[lv].loc[MEMB[lv]]
    if c == 'three_arms': return 100 * float((f.P_three_arms < 0.05).mean()), 0.0
    p, t = f[f'P_{tag}_{c}'], f[f't_{tag}_{c}']; return 100 * float(((p < 0.05) & (t > 0)).mean()), 100 * float(((p < 0.05) & (t < 0)).mean())
def draw_sensitivity_matrix(lv, stat='ANCOVA'):
    tag = {'ANCOVA': 'ancova', 'baseline': 'baseline'}[stat]; cols = CONTRASTS + (['three_arms'] if stat == 'ANCOVA' else []); d0 = CAT[lv][CAT[lv].statistic == stat]
    cats = [c for c in CAT_ORDER if c in set(d0.assigned_category)]; n = len(cats); H = 28 + 3.9 * n; fig = new_fig(184, H); gs = fig.add_gridspec(1, len(cols), left=0.215, right=0.99, top=1 - 13 / H, bottom=13.5 / H, wspace=0.1, width_ratios=[1] * 4 + ([0.62] if stat == 'ANCOVA' else []))
    lim = 5 * np.ceil(max(100 * d0[d0.contrast != 'three_arms'][['up_P05', 'down_P05']].div(d0[d0.contrast != 'three_arms'].n, axis=0).max().max(), 20) / 5 + 1)
    for k, c in enumerate(cols):
        ax = fig.add_subplot(gs[0, k]); d = d0[d0.contrast == c].set_index('assigned_category'); ou, od = overall(lv, c, tag)
        for y, cat in enumerate(cats[::-1]):
            if cat not in d.index: continue
            r = d.loc[cat]; ax.axhspan(y - 0.5, y + 0.5, color='#F6F6F6' if y % 2 == 0 else 'white', lw=0, zorder=0)
            if c == 'three_arms':
                v = 100 * r.n_P05 / r.n; ax.barh(y, v, height=0.62, color='#555555', zorder=2); ax.text(v + 1.2, y, f'{v:.0f}', fontsize=FS - 1.3, va='center', ha='left'); mark_x = v + 8.5
            else:
                a, b = PAIR[c]; u, dn = 100 * r.up_P05 / r.n, 100 * r.down_P05 / r.n; ax.barh(y, u, height=0.62, color=VC[a], zorder=2); ax.barh(y, -dn, height=0.62, color=VC[b], zorder=2)
                if u >= 0.5: ax.text(u + 1.0, y, f'{u:.0f}', fontsize=FS - 1.5, va='center', ha='left', color=VC[a])
                if dn >= 0.5: ax.text(-dn - 1.0, y, f'{dn:.0f}', fontsize=FS - 1.5, va='center', ha='right', color=VC[b])
                mark_x = lim * 0.9
            m = ('*' if r.q_competitive < 0.05 else '') + ('†' if r.P_randomisation < 0.05 else '')
            if m: ax.text(mark_x, y - (0.12 if '*' in m else 0), m, fontsize=FS - 0.2, va='center', ha='center', fontweight='bold')
        if c == 'three_arms': ax.axvline(ou, color='#C8382C', lw=0.6, ls=(0, (3, 2)), zorder=3); ax.set_xlim(0, lim * 1.45); ax.set_xticks([0, 20, 40])
        else:
            for v in (ou, -od): ax.axvline(v, color='#C8382C', lw=0.6, ls=(0, (3, 2)), zorder=3)
            ax.axvline(0, color='#555555', lw=0.5, zorder=3); ax.set_xlim(-lim, lim); tk = [t for t in (-40, -20, 0, 20, 40) if abs(t) <= lim]; ax.set_xticks(tk); ax.set_xticklabels([f'{abs(t)}' for t in tk])
            a, b = PAIR[c]; ax.text(0.02, 1.005, f'{b} ↑', transform=ax.transAxes, fontsize=FS - 0.8, color=VC[b], ha='left', va='bottom', fontweight='bold'); ax.text(0.98, 1.005, f'{a} ↑', transform=ax.transAxes, fontsize=FS - 0.8, color=VC[a], ha='right', va='bottom', fontweight='bold')
        ax.set_ylim(-0.5, n - 0.5); ax.set_yticks(range(n)); ax.set_yticklabels([f'{cat}  ({int(d0[d0.assigned_category == cat].n.iloc[0])})' for cat in cats[::-1]] if k == 0 else [], fontsize=FS - 0.4)
        ax.set_title(CT[c] if c != 'three_arms' else 'Any difference among\nthe three arms', fontsize=6.2 if c != 'three_arms' else 5.2, pad=9 if c != 'three_arms' else 3, fontweight='bold', linespacing=1.1); ax.tick_params(axis='y', length=0); style(ax); ax.spines['left'].set_visible(False)
        if k == 0:
            for y, cat in enumerate(cats[::-1]): ax.plot([-0.015, -0.015], [y - 0.38, y + 0.38], color=UPCOL[UPPER[cat]], lw=2.2, transform=ax.get_yaxis_transform(), clip_on=False, solid_capstyle='butt')
    fig.text(0.6, 4.6 / H, f"Share of the category's {'KOs' if lv == 'KO' else 'EC numbers'} with P < 0.05 (%)", fontsize=FS, ha='center', va='bottom')
    ttl = 'baseline-adjusted ANCOVA' if stat == 'ANCOVA' else 'differences at baseline, before any training (reference)'
    fig.text(0.01, 1 - 0.8 / H, f"How strongly each functional category responds — {LVT[lv]}, {ttl}", fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 3.4 / H, 'Bars: share of the members with nominal P < 0.05, to the right when higher in the first-named arm.  Red dashed lines: the same share over all categorised features.  * category enriched for small P values (competitive, q < 0.05).\n'
             '† category score above the label-randomisation null (P < 0.05).' + ('  Right column: 2-df test of any difference among the three arms.' if stat == 'ANCOVA' else ''), fontsize=FS - 1.1, va='top')
    save_panel(fig, f"sensitivity_matrix_{lv}" + ('' if stat == 'ANCOVA' else '_baseline'), folder=os.path.join(F6, '3_sensitivity'))
def draw_sensitivity_map(lv):
    d0 = CAT[lv][CAT[lv].statistic == 'ANCOVA']; fig = new_fig(184, 96); gs = fig.add_gridspec(1, 2, left=0.07, right=0.99, top=0.87, bottom=0.2, wspace=0.24)
    for k, (cx, cy, tx, ty) in enumerate([('Ex_vs_C', 'HIIT_vs_MICT', 'Exercise vs control (exercise or not)', 'HIIT vs MICT (training modality)'), ('MICT_vs_C', 'HIIT_vs_C', 'MICT vs control', 'HIIT vs control')]):
        ax = fig.add_subplot(gs[0, k]); X = d0[d0.contrast == cx].set_index('assigned_category'); Y = d0[d0.contrast == cy].set_index('assigned_category'); cats = [c for c in CAT_ORDER if c in X.index]
        x = np.array([100 * X.loc[c, 'n_P05'] / X.loc[c, 'n'] for c in cats]); y = np.array([100 * Y.loc[c, 'n_P05'] / Y.loc[c, 'n'] for c in cats]); lim = max(x.max(), y.max()) * 1.18
        ox, oy = sum(overall(lv, cx)), sum(overall(lv, cy)); ax.axvline(ox, color='#C8382C', lw=0.5, ls=(0, (3, 2))); ax.axhline(oy, color='#C8382C', lw=0.5, ls=(0, (3, 2))); ax.plot([0, lim], [0, lim], color='#BBBBBB', lw=0.5, zorder=1)
        ax.axvspan(0, 5, color='#F2F2F2', lw=0, zorder=0); ax.axhspan(0, 5, color='#F2F2F2', lw=0, zorder=0)
        for i, c in enumerate(cats):
            sig = (X.loc[c, 'q_competitive'] < 0.05) or (Y.loc[c, 'q_competitive'] < 0.05)
            ax.scatter([x[i]], [y[i]], s=8 + X.loc[c, 'n'] / 4.5, color=UPCOL[UPPER[c]], edgecolor='black' if sig else '#666666', lw=0.9 if sig else 0.35, zorder=3)
        ax.set_xlim(0, lim); ax.set_ylim(0, lim); place_labels(ax, x, y, cats, [8 + X.loc[c, 'n'] / 4.5 for c in cats], FS - 1.5)
        ax.set_xlabel(f'{tx}\n% of the category with P < 0.05', fontsize=FS, linespacing=1.3); ax.set_ylabel(f'{ty}\n% of the category with P < 0.05', fontsize=FS, linespacing=1.3); style(ax)
    fig.legend(handles=[Line2D([], [], marker='o', ls='', color=UPCOL[u], ms=3.6, label=u) for u in UP_ORDER], loc='upper right', bbox_to_anchor=(0.995, 0.955), ncol=5, fontsize=FS - 0.6, handletextpad=0.2, columnspacing=1.0)
    fig.text(0.01, 0.99, f"Sensitivity of the functional categories — {LVT[lv]}, baseline-adjusted ANCOVA", fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 0.045, 'Point size: members of the category.  Red dashed lines: all categorised features.  Grey band: the 5 % expected of independent features.  Thick outline: category enriched (competitive q < 0.05) on either axis.', fontsize=FS - 1.1, va='top')
    save_panel(fig, f'sensitivity_map_{lv}', folder=os.path.join(F6, '3_sensitivity'))
def draw_sensitivity_curves(lv='KO'):
    C = pd.read_csv(f'{OUT}/103_category_curves_{lv}.tsv', sep='\t'); cats = [c for c in CAT_ORDER if c in set(CAT[lv].assigned_category)]; nc = 6; nr = int(np.ceil(len(cats) / nc)); fig = new_fig(184, 33 * nr + 16)
    gs = fig.add_gridspec(nr, nc, left=0.055, right=0.995, top=1 - 13 / (33 * nr + 16), bottom=10 / (33 * nr + 16), wspace=0.3, hspace=0.62); LC = {'Ex_vs_C': VC['Exercise'], 'HIIT_vs_MICT': '#C8382C'}
    for k, cat in enumerate(cats):
        ax = fig.add_subplot(gs[k // nc, k % nc])
        for c in ['Ex_vs_C', 'HIIT_vs_MICT']:
            bgd = C[(C.contrast == c) & (C.category == 'all annotated')].sort_values('threshold'); d = C[(C.contrast == c) & (C.category == cat)].sort_values('threshold')
            ax.plot(bgd.threshold, 100 * bgd.share, color=LC[c], lw=0.6, ls=(0, (3, 2)), alpha=0.8); ax.plot(d.threshold, 100 * d.share, color=LC[c], lw=1.1)
        ax.set_xscale('log'); ax.set_xlim(0.001, 0.5); ax.set_ylim(0, 75); ax.set_xticks([0.001, 0.01, 0.1]); ax.set_xticklabels(['0.001', '0.01', '0.1']); ax.axvline(0.05, color='#BBBBBB', lw=0.4)
        ax.set_title(wrap(cat, 26), fontsize=FS - 0.6, pad=2, color='black', linespacing=0.95); ax.plot([0.02, 0.98], [1.0, 1.0], transform=ax.transAxes, color=UPCOL[UPPER[cat]], lw=1.6, clip_on=False, solid_capstyle='butt'); style(ax); ax.tick_params(labelsize=FS - 1)
        if k % nc == 0: ax.set_ylabel('% of KOs below', fontsize=FS - 0.4)
        if k // nc == nr - 1: ax.set_xlabel('P threshold', fontsize=FS - 0.4)
    fig.legend(handles=[Line2D([], [], color=LC['Ex_vs_C'], lw=1.1, label='Exercise vs control'), Line2D([], [], color=LC['HIIT_vs_MICT'], lw=1.1, label='HIIT vs MICT'), Line2D([], [], color='#666666', lw=0.6, ls=(0, (3, 2)), label='all categorised KOs (same contrast)')],
               loc='upper right', bbox_to_anchor=(0.995, 1 - 3.2 / (33 * nr + 16)), ncol=3, fontsize=FS - 0.4, handlelength=1.8, columnspacing=1.2)
    fig.text(0.01, 1 - 0.6 / (33 * nr + 16), 'Cumulative share of the KOs of each category below a P threshold (baseline-adjusted ANCOVA)', fontsize=6.4, va='top', fontweight='bold')
    save_panel(fig, f'sensitivity_curves_{lv}', folder=os.path.join(F6, '3_sensitivity'))

# ================================================================== 4. features that hold under ANCOVA and in the change scores
def draw_agreement(lv):
    f = F4[lv]; fig = new_fig(184, 58); gs = fig.add_gridspec(1, 4, left=0.055, right=0.995, top=0.78, bottom=0.17, wspace=0.26); lim = 5.6
    for k, c in enumerate(CONTRASTS):
        ax = fig.add_subplot(gs[0, k]); a, b = PAIR[c]; x, y = f[f't_change_{c}'].values, f[f't_ancova_{c}'].values; px, py, pb = f[f'P_change_{c}'].values, f[f'P_ancova_{c}'].values, f[f'P_baseline_{c}'].values
        both = (px < 0.05) & (py < 0.05) & (np.sign(x) == np.sign(y)); bal = both & (pb >= 0.05); col = np.where(y > 0, VC[a], VC[b])
        ax.scatter(np.clip(x[~both], -lim, lim), np.clip(y[~both], -lim, lim), s=2.2, color=NS, lw=0, zorder=2)
        ax.scatter(x[bal], y[bal], s=8, c=list(col[bal]), lw=0, alpha=0.9, zorder=4); ub = both & ~bal; ax.scatter(x[ub], y[ub], s=8, facecolor='white', edgecolor=list(col[ub]), lw=0.6, zorder=3)
        for v in (-2.02, 2.02): ax.axvline(v, color='#999999', lw=0.35, ls=(0, (4, 3))); ax.axhline(v, color='#999999', lw=0.35, ls=(0, (4, 3)))
        ax.plot([-lim, lim], [-lim, lim], color='#BBBBBB', lw=0.4, zorder=1); r = CONC[(CONC.level == lv) & (CONC.contrast == c) & (CONC.criterion == 'consistent')].iloc[0]
        ax.text(0.97, 0.05, f'{a} ↑  {int(r.up)}', transform=ax.transAxes, fontsize=FS - 0.4, color=VC[a], ha='right', va='bottom', fontweight='bold'); ax.text(0.03, 0.95, f'{b} ↑  {int(r.down)}', transform=ax.transAxes, fontsize=FS - 0.4, color=VC[b], ha='left', va='top', fontweight='bold')
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel('t, change scores', fontsize=FS); ax.set_title(f'{CT[c]}\n{int(r.observed)} pass both (P = {fp(r.P_randomisation)})', fontsize=6.0, pad=3, linespacing=1.25); style(ax)
        if k == 0: ax.set_ylabel('t, baseline-adjusted ANCOVA', fontsize=FS)
    fig.text(0.01, 0.99, f"{LVT[lv]}: do the two ways of taking the baseline into account agree?", fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 0.93, 'Coloured: P < 0.05 under ANCOVA and for the change scores, same direction (filled: no nominal difference at baseline; open: already different at baseline).  Dashed lines: P = 0.05.  In brackets: randomisation P of the number that pass both.', fontsize=FS - 0.8, va='top')
    save_panel(fig, f'model_agreement_{lv}', folder=os.path.join(F6, '4_consistent_features'))
def row_name(lv, f, maxlen=46):
    if lv == 'KO': nm = re.sub(r'\s*\[EC:[^\]]*\]', '', str(PER.loc[f, 'name'])) if f in PER.index else ''
    else: nm = str(EST[lv].loc[f, 'description']) if isinstance(EST[lv].loc[f, 'description'], str) else ''
    return nm if len(nm) <= maxlen else nm[:maxlen - 2] + '…'
def draw_consistent(lv, c, n_top=40):
    d = CONF[(CONF.level == lv) & (CONF.contrast == c)].sort_values('P_ANCOVA').head(n_top)
    if d.empty: return
    d = d.sort_values('est_ANCOVA', ascending=False); feats = list(d.feature); n = len(feats); tot = int(((CONF.level == lv) & (CONF.contrast == c)).sum()); H = 32 + 3.0 * n; fig = new_fig(184, H); ax = fig.add_axes([0.45, 8 / H, 0.33, 1 - 32 / H])
    norm = tiles(ax, [EST[lv].loc[f] for f in feats], lambda i: n - 1 - i, 1.5); tile_header(ax, n); catof = LONG.drop_duplicates('KO').set_index('KO').assigned_category if lv == 'KO' else None
    for i, f in enumerate(feats):
        y = n - 1 - i; lab = flabel(lv, f); ax.text(-0.3, y + 0.5, lab, ha='right', va='center', fontsize=FS - 0.9, style='italic' if lv == 'KO' and not lab.startswith('K0') else 'normal')
        ax.text(-3.4 if lv != 'pathway' else -6.8, y + 0.5, row_name(lv, f), ha='right', va='center', fontsize=FS - 1.1, color='#333333')
        if not d.set_index('feature').loc[f, 'balanced_at_baseline']: ax.text(len(TCOLS) + 0.15, y + 0.5, 'baseline ≠', ha='left', va='center', fontsize=FS - 1.5, color='#C8382C')
        elif catof is not None and f in catof.index: ax.text(len(TCOLS) + 0.15, y + 0.5, catof[f], ha='left', va='center', fontsize=FS - 1.5, color='#555555')
    ax.set_xlim(0, len(TCOLS)); ax.set_ylim(0, n); ax.axis('off'); tile_bar(fig, norm, [0.47, 3.4 / H, 0.16, 1.5 / H], 'Δ log$_2$ CPM   (* P < 0.05, ** P < 0.01)')
    r = CONC[(CONC.level == lv) & (CONC.contrast == c) & (CONC.criterion == 'consistent')].iloc[0]
    fig.text(0.01, 1 - 0.8 / H, f"{CT[c]}: {LVT[lv]} with P < 0.05 under ANCOVA and for the change scores ({'the ' + str(n) + ' leading of ' if tot > n else ''}{tot}; randomisation P = {fp(r.P_randomisation)}; none passes FDR)"
             if r.min_q_ANCOVA >= 0.05 else f"{CT[c]}: {LVT[lv]} with P < 0.05 under ANCOVA and for the change scores ({'the ' + str(n) + ' leading of ' if tot > n else ''}{tot}; randomisation P = {fp(r.P_randomisation)})", fontsize=6.2, va='top', fontweight='bold')
    save_panel(fig, f'consistent_{lv}_{c}', folder=os.path.join(F6, '4_consistent_features'))

# ================================================================== 5. the screened pathways at pathway, EC and KO resolution
RCOLS = [('medianD_Control', 'Pwsr_Control', 'Control'), ('medianD_MICT', 'Pwsr_MICT', 'MICT'), ('medianD_HIIT', 'Pwsr_HIIT', 'HIIT'), None,
         ('est_MICT_vs_C', 'P_MICT_vs_C', 'MICT −\ncontrol'), ('est_HIIT_vs_C', 'P_HIIT_vs_C', 'HIIT −\ncontrol'), ('est_HIIT_vs_MICT', 'P_HIIT_vs_MICT', 'HIIT −\nMICT'), ('est_Ex_vs_C', 'P_Ex_vs_C', 'Exercise −\ncontrol')]
def members(pw, lv): m = PMEM[(PMEM.pathway == pw) & (PMEM.level == lv) & PMEM.tested]; return list(m.sort_values(['via_EC', 'mean_cpm'] if lv == 'KO' else ['mean_cpm'], ascending=[True, False] if lv == 'KO' else [False]).feature)
def same_sign(pw, lv, c):
    f = members(pw, lv); t = T[lv].set_index('feature').loc[f, f't_{c}'].values; p = T[lv].set_index('feature').loc[f, f'P_{c}'].values; s = np.sign(T['pathway'].set_index('feature').loc[pw, f'est_{c}'])
    return len(f), int((np.sign(t) == s).sum()), int(((np.sign(t) == s) & (p < 0.05)).sum()), int(((np.sign(t) == -s) & (p < 0.05)).sum())
def draw_route(pw):
    tp = T['pathway'].set_index('feature'); rows = [('pathway', pw)] + [('EC', f) for f in members(pw, 'EC')] + [('KO', f) for f in members(pw, 'KO')]; n = len(rows) + 1.2; H = 30 + 3.3 * n; fig = new_fig(170, H); ax = fig.add_axes([0.55, 6 / H, 0.34, 1 - 30 / H])
    norm = TwoSlopeNorm(0, -1.0, 1.0); y = n; ylast = {}
    for lv, f in rows:
        if lv not in ylast and lv != 'pathway': y -= 0.6
        y -= 1; ylast.setdefault(lv, []).append(y); r = EST[lv].loc[f]; q = T[lv].set_index('feature').loc[f]
        for j, cc in enumerate(RCOLS):
            if cc is None: continue
            v, p = r[cc[0]], r[cc[1]]; qq = q.get('q' + cc[0][3:], np.nan) if cc[0].startswith('est_') else q.get('qwsr' + cc[0][7:], np.nan); dark = abs(v) > 0.62
            ax.add_patch(plt.Rectangle((j, y), 1, 1, fc=DIV(norm(np.clip(v, -1, 1))), ec='black' if qq < 0.05 else 'white', lw=0.9 if qq < 0.05 else 0.5, zorder=3 if qq < 0.05 else 2))
            ax.text(j + 0.5, y + 0.5, f'{v:+.2f}' + ('*' if p < 0.05 else ''), ha='center', va='center', fontsize=FS - 1.4, fontweight='bold' if p < 0.05 else 'normal', color='white' if dark else 'black', zorder=4)
        ax.text(len(RCOLS) + 0.2, y + 0.5, f'{r.mean_cpm:,.0f}', fontsize=FS - 1.3, ha='left', va='center', color='#555555')
        nm = row_name(lv, f, 58); ax.text(-0.3, y + 0.5, (f + '   ' + nm) if lv == 'pathway' else f"{f.replace('EC:', 'EC ')}   {nm}" if lv == 'EC' else f'{f}   {symbol(f)}   {row_name(lv, f, 44)}', ha='right', va='center', fontsize=FS - 0.6, fontweight='bold' if lv == 'pathway' else 'normal')
    for lv, lab in [('EC', 'EC numbers'), ('KO', 'KEGG orthologs')]:
        if lv in ylast: ax.plot([-15.8, -15.8], [min(ylast[lv]) + 0.05, max(ylast[lv]) + 0.95], color='black', lw=0.8, clip_on=False); ax.text(-16.2, (min(ylast[lv]) + max(ylast[lv]) + 1) / 2, lab, rotation=90, ha='right', va='center', fontsize=FS - 0.6)
    for j, cc in enumerate(RCOLS):
        if cc: ax.text(j + 0.5, n + 0.15, cc[2], fontsize=FS - 0.9, ha='center', va='bottom', linespacing=0.95)
    ax.text(1.5, n + 2.6, 'median change within the arm\n(paired Wilcoxon)', fontsize=FS - 0.6, ha='center', va='bottom', fontweight='bold', linespacing=1.1); ax.text(6.0, n + 2.6, 'baseline-adjusted difference\n(ANCOVA)', fontsize=FS - 0.6, ha='center', va='bottom', fontweight='bold', linespacing=1.1)
    ax.text(len(RCOLS) + 0.2, n + 0.15, 'mean\nCPM', fontsize=FS - 1.0, ha='left', va='bottom', linespacing=0.95); ax.set_xlim(0, len(RCOLS)); ax.set_ylim(min(min(v) for v in ylast.values()) - 0.1, n); ax.axis('off')
    txt = []
    for lv in ['EC', 'KO']:
        nn, ss, sn, on = same_sign(pw, lv, 'HIIT_vs_MICT'); txt.append(f"{nn} {'EC numbers' if lv == 'EC' else 'orthologs'}: {ss} in the direction of the pathway (HIIT − MICT), {sn} of them with P < 0.05; {on} opposite with P < 0.05")
    fig.text(0.01, 1 - 0.8 / H, f"{pw}   {tp.loc[pw, 'description']}", fontsize=6.4, va='top', fontweight='bold'); fig.text(0.01, 1 - 4.6 / H, ';   '.join(txt) + '.', fontsize=FS - 0.8, va='top')
    fig.text(0.01, 2.6 / H, 'log$_2$ CPM units; * P < 0.05; boxed, q < 0.05 across the features of the level.  Members below the abundance screen are not shown.', fontsize=FS - 1.1, va='top')
    save_panel(fig, f"route_{pw.replace('/', '_')}", folder=os.path.join(F6, '5_multi_resolution', 'routes'))
def draw_multires_summary(c='HIIT_vs_MICT'):
    tp = T['pathway'].set_index('feature'); sel = tp[tp[f'q_{c}'] < 0.05].sort_values(['pathway_class', f'est_{c}'], ascending=[True, False]); pws = list(sel.index); n = len(pws); H = 34 + 3.5 * n; fig = new_fig(184, H); norm = TwoSlopeNorm(0, -3.5, 3.5); a, b = PAIR[c]
    ax = fig.add_axes([0.37, 9 / H, 0.62, 1 - 30 / H]); x_ec, x_ko, cw = 6.0, 6.0 + 22, 0.52; rows = []
    for i, pw in enumerate(pws):
        y = n - 1 - i
        for j, cc in enumerate(['MICT_vs_C', 'HIIT_vs_C', 'HIIT_vs_MICT']):
            v, p = tp.loc[pw, f't_{cc}'], tp.loc[pw, f'P_{cc}']; ax.add_patch(plt.Rectangle((j * 1.5, y + 0.08), 1.45, 0.84, fc=DIV(norm(np.clip(v, -3.5, 3.5))), ec='white', lw=0.4))
            if p < 0.05: ax.text(j * 1.5 + 0.72, y + 0.42, '*', ha='center', va='center', fontsize=FS - 0.6, color='white' if abs(v) > 2.2 else 'black')
        info = {}
        for lv, x0 in [('EC', x_ec), ('KO', x_ko)]:
            f = members(pw, lv); t = np.sort(T[lv].set_index('feature').loc[f, f't_{c}'].values)[::-1] if f else np.array([]); w = min(cw, 16.5 / max(len(t), 1))
            for kk, v in enumerate(t): ax.add_patch(plt.Rectangle((x0 + kk * w, y + 0.14), w * 0.92, 0.72, fc=DIV(norm(np.clip(v, -3.5, 3.5))), ec='none'))
            nn, ss, sn, on = same_sign(pw, lv, c) if f else (0, 0, 0, 0); s = PSET[lv][(PSET[lv].statistic == 'ANCOVA') & (PSET[lv].contrast == c) & (PSET[lv].pathway == pw)]; star = '†' if len(s) and s.P_direction.iloc[0] < 0.05 else ''
            ax.text(x0 + 17.0, y + 0.5, f'{ss}/{nn}{star}', fontsize=FS - 1.0, ha='left', va='center', fontweight='bold' if nn and ss / nn >= 0.75 else 'normal'); info[lv] = (nn, ss, sn, on)
        nm = str(tp.loc[pw, 'description']); nm = nm if len(nm) <= 52 else nm[:50] + '…'; ax.text(-0.3, y + 0.5, nm, ha='right', va='center', fontsize=FS - 0.8)
        rows.append(dict(pathway=pw, description=tp.loc[pw, 'description'], pathway_class=tp.loc[pw, 'pathway_class'], estimate=tp.loc[pw, f'est_{c}'], q=tp.loc[pw, f'q_{c}'], EC_tested=info['EC'][0], EC_same_direction=info['EC'][1], EC_same_direction_P05=info['EC'][2],
                         EC_opposite_P05=info['EC'][3], KO_tested=info['KO'][0], KO_same_direction=info['KO'][1], KO_same_direction_P05=info['KO'][2], KO_opposite_P05=info['KO'][3]))
    for cl in sel.pathway_class.unique():
        ii = [i for i, pw in enumerate(pws) if sel.loc[pw, 'pathway_class'] == cl]; ax.plot([-22.3, -22.3], [n - 1 - max(ii) + 0.1, n - min(ii) - 0.1], color='black', lw=0.7, clip_on=False)
        ax.text(-22.7, n - (min(ii) + max(ii) + 1) / 2, wrap(cl, 16), rotation=0, ha='right', va='center', fontsize=FS - 1.3, linespacing=0.95)
    for j, t in enumerate(['MICT − control', 'HIIT − control', 'HIIT − MICT']): ax.text(j * 1.5 + 0.5, n + 0.15, t, fontsize=FS - 1.0, ha='left', va='bottom', rotation=45)
    ax.text(x_ec + 8, n + 0.3, f'Its EC numbers ({a} − {b}, one cell each)', fontsize=FS - 0.2, ha='center', va='bottom', fontweight='bold')
    ax.text(x_ko + 8, n + 0.3, f'Its KEGG orthologs ({a} − {b}, one cell each)', fontsize=FS - 0.2, ha='center', va='bottom', fontweight='bold'); ax.set_xlim(0, x_ko + 21); ax.set_ylim(0, n); ax.axis('off')
    cax = fig.add_axes([0.84, 1 - 5.2 / H, 0.14, 1.4 / H]); cb = fig.colorbar(plt.cm.ScalarMappable(cmap=DIV, norm=norm), cax=cax, orientation='horizontal'); cb.ax.tick_params(labelsize=FS - 1, length=1.5, width=0.4); cb.outline.set_linewidth(0.4); cax.set_title('ANCOVA t', fontsize=FS - 0.8, pad=2)
    fig.text(0.01, 1 - 0.8 / H, f"The {n} pathways with {CT[c]} q < 0.05 at three resolutions", fontsize=6.4, va='top', fontweight='bold')
    fig.text(0.01, 6.4 / H, f'Cells: ANCOVA t of every tested member, sorted (red, higher in {a}; blue, higher in {b}).  k/n: members in the direction of the pathway; † mean t of the members beyond the label-randomisation null (P < 0.05).\n'
             'Pathway abundance is computed from the EC numbers, so agreement with them is partly built in; the orthologs are a separate prediction from the same genomes.', fontsize=FS - 1.1, va='top')
    save_panel(fig, f'summary_{c}', folder=os.path.join(F6, '5_multi_resolution')); R = pd.DataFrame(rows); R.to_csv(os.path.join(F6, '5_multi_resolution', f'summary_{c}.tsv'), sep='\t', index=False); return R

if __name__ == '__main__':
    what = sys.argv[1:] or ['screens', 'categories', 'sensitivity', 'consistent', 'multires']
    if 'screens' in what:
        for key in SETS:
            for lv in LEVELS: draw_volcano(lv, key)
        LABELLED.clear()
        for key in SETS: draw_volcano_all(key)
        pd.DataFrame(LABELLED).drop_duplicates(['level', 'contrast', 'feature']).to_csv(os.path.join(F6, '1_screens', 'screen_labels.tsv'), sep='\t', index=False)
    if 'categories' in what:
        for key in SETS: draw_strips_set(key)
        for c in CONTRASTS: draw_strips(c)
        for lv in ['KO', 'EC']: draw_enrichment(lv)
        draw_category_changes()
    if 'sensitivity' in what:
        for lv in ['KO', 'EC']: draw_sensitivity_matrix(lv); draw_sensitivity_map(lv)
        draw_sensitivity_matrix('KO', 'baseline'); draw_sensitivity_curves('KO')
    if 'consistent' in what:
        for lv in LEVELS:
            draw_agreement(lv)
            for c in CONTRASTS: draw_consistent(lv, c)
    if 'multires' in what:
        R = draw_multires_summary('HIIT_vs_MICT'); print(R[['pathway', 'EC_tested', 'EC_same_direction', 'KO_tested', 'KO_same_direction', 'KO_same_direction_P05', 'KO_opposite_P05']].to_string(index=False))
        for pw in R.pathway: draw_route(pw)
    print('done', what)
