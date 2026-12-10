"""p41b_concordance_v4_figures.py — Figure 4 (v4): screen of the exercisers with magnitude-weighted directional agreement C_w and change–change
Δρ (reads 05_output/_conc41.pkl from p41_concordance_v4.py).

usage: python3 p41b_concordance_v4_figures.py [folder]      (default 03_figure_panels/Figure4;  P41B_SCREEN_ONLY=1 → screen panels only)
Panels
  Fig4A_screen_signed_plane      main: x = sign(Δρ)·−log10 P_Δρ, y = sign(C_w)·−log10 P_C; shaded = both P < 0.05 with the same sign (consensus, labelled)
  Fig4A_alt_value_plane          the same pairs by effect size (Δρ, C_w)
  Fig4A_alt_volcano_C_w / Fig4A_alt_volcano_delta_rho          one statistic at a time
  Fig4B_gallery                  arrow panels: best consensus pairs (one per genus) + abundant / familiar taxa
  FigS_C_w_vs_kappa_w            why the two statistics differ: C_w against κ_w, coloured by how strongly exercise shifted the two variables
  FigS_volcano_kappa_w, FigS_volcano_kappa_unweighted_A         supplementary screens: chance-corrected κ_w; unweighted agreement A (binomial)
  FigS_nearzero_model            the spike-and-slab rule used by κ_w (unchanged from v3)
  pairs_ex28/<rank>_<taxon>__<variable>   every assessable pair with P < 0.05 in either statistic (C_w, Δρ), ranked by the consensus rank
      best_consensus/   abundant_familiar/   extra/ (pairs asked about that are not selected)   index.tsv
Arrow panels: one arrow per woman, baseline (open) → week 12 (filled), circle colour = arm; green = same direction, red = opposite;
grey = taxon absent at both visits or Δ = 0.  For taxa with mean relative abundance >= REL_PCT a second version with x = relative abundance (%) is written (suffix _rel).
Title: 'same 19/26: Cw 0.78, P < 0.001' and 'Δρ 0.51, P = 0.008'."""
import os, sys, pickle, shutil
from p00_setup import *
from p41_plot_helpers import *
from p41_plot_helpers import _seg_cross
import p41_concordance_v4 as C
import matplotlib.transforms

FOLDER = sys.argv[1] if len(sys.argv) > 1 else os.path.join(PANELS, 'Figure4'); os.makedirs(FOLDER, exist_ok=True)
R = pickle.load(open(f'{OUT}/_conc41.pkl', 'rb')); T, CAL = R['T'].copy(), R['CAL']; O, N = CAL.iloc[0], CAL.iloc[1:]
D = C.D; W = C.W; ST = C.ST
SAME, OPP = {'strong': '#1A7A4C', 'light': '#9FD3B5'}, {'strong': '#C8382C', 'light': '#F2A898'}; GREY = '#C9C9C9'
ARROW = {'same': '#1A7A4C', 'opposite': '#C8382C', 'none': '#A6A6A6'}
T['familiar'] = [genus_stem(t) in FAMILIAR or t.split(' ')[0] in FAMILIAR for t in T.taxon]; T['abundant'] = T.mean_rel_pct >= 0.5
T['minP'] = T[['P_C', 'P_delta']].min(1); T['maxP'] = T[['P_C', 'P_delta']].max(1)
T['abund_fam'] = (T.familiar | T.abundant) & T.same_sign & (T.minP < 0.05) & (T.maxP < 0.20) & T.assessable
NT, NG = T.taxon.nunique(), T[T.level == 'Genus'].taxon.nunique()
HEAD = f'{NT} taxa ({NG} genera, {NT - NG} species; present in ≥ 30% of the 28 exercisers, mean ≥ 0.02%) × {T.variable.nunique()} clinical variables'
A = T[T.assessable].copy()
A['cls'] = np.select([A.consensus, (A.P_C < 0.05) & (A.P_delta < 0.05) & ~A.same_sign, A.P_C < 0.05, A.P_delta < 0.05], ['both', 'conflict', 'C', 'delta'], 'none')

def scatter_classes(ax, x, y, abund=True):
    sz = area(A.mean_rel_pct.values) if abund else np.full(len(A), 14.0)
    for cls, z in [('none', 1), ('conflict', 1.5), ('delta', 2), ('C', 2.5), ('both', 4)]:
        m = (A.cls == cls).values
        if not m.any(): continue
        if cls == 'none': ax.scatter(x[m], y[m], s=4, color=GREY, lw=0, zorder=z); continue
        if cls == 'conflict': ax.scatter(x[m], y[m], s=10, marker='x', color='#999999', lw=0.6, zorder=z); continue
        val = A.rho_delta.values[m] if cls == 'delta' else A.C_w.values[m]
        c = [(SAME if v > 0 else OPP)['strong' if cls == 'both' else 'light'] for v in val]
        ax.scatter(x[m], y[m], s=sz[m] * (1.0 if cls == 'both' else 0.75), c=c, marker='^' if cls == 'C' else 'o', edgecolor='white', lw=0.45, zorder=z)
def labels_for(df, n_per_sign=15):
    """consensus pairs ranked along the diagonal of the signed plane: score = −log10 P_C − log10 P_Δρ (both small → far along the diagonal)."""
    L = df[df.cls == 'both'].copy(); L['diag'] = -np.log10(L.P_C.astype(float)) - np.log10(L.P_delta.astype(float))
    L = L.sort_values('diag', ascending=False); return pd.concat([L[L.C_w > 0].head(n_per_sign), L[L.C_w < 0].head(n_per_sign)]).sort_values('diag', ascending=False)
def numbered_labels(ax, lab, xcol, ycol, others_xy, colors, fs=4.8):
    """small numbers 1..n next to the points (cost-based placement, no overlap with other labelled points); returns the key [(k, taxon, variable)]."""
    fig = ax.figure; fig.canvas.draw(); Tr = ax.transData.transform; inv = ax.transData.inverted()
    runs = [[[[(str(k + 1), False)]]] for k in range(len(lab))]; anchors = [Tr((a, b)) for a, b in zip(lab[xcol], lab[ycol])]
    pos = place_labels(ax, fig, anchors, runs, fs, 3.6, anchors, [], [Tr(p) for p in others_xy], [], max_dist=14, select='cost', fallback=True)
    k_ = fig.dpi / 72
    for k, (p, c) in enumerate(zip(pos, colors)):
        far = p is None or (p[4] and np.hypot(*(np.array(p[2]) - np.array(p[3]))) > 16 * k_)
        if far:   # no room next to the point: write the number on the marker itself
            ax.text(*inv.transform(anchors[k]), str(k + 1), fontsize=3.6, ha='center', va='center', color='white', fontweight='bold', zorder=7); continue
        x0, y0, st_, ex_, leader, vi, hh = p; rich_text(ax, *inv.transform((x0, y0)), [(str(k + 1), False)], fontsize=fs, ha='left', va='bottom', color=c, weight='bold', zorder=6)
        if leader: (a0, b0), (a1, b1) = inv.transform(st_), inv.transform(ex_); ax.plot([a0, a1], [b0, b1], color=c, lw=0.4, zorder=3.5)
    return [(k + 1, r.taxon, r.variable) for k, r in enumerate(lab.itertuples())]
def key_entries(key, lab):
    cols = [dark(SAME['strong']) if r.C_w > 0 else dark(OPP['strong']) for r in lab.itertuples()]
    return [('h', None, 0, [(f'{k:>2d}  ', False, '')] + taxon_mrt(t, f' – {LAB[v]}')) for k, t, v in key], cols

# ------------------------------------------------------------------ Fig4A: signed −log10 P plane
fig = new_fig(185, 112); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.065, right=0.5, top=0.9, bottom=0.09)[0])
x = np.sign(A.rho_delta.values) * -np.log10(A.P_delta.values); y = np.sign(A.C_w.values) * -np.log10(A.P_C.values.astype(float))
L5 = -np.log10(0.05); XL = np.nanmax(np.abs(x)) * 1.08; YL = np.nanmax(np.abs(y)) * 1.08
for sx, sy in [(1, 1), (-1, -1)]:
    ax.add_patch(matplotlib.patches.Rectangle((sx * L5 if sx > 0 else -XL, sy * L5 if sy > 0 else -YL), XL - L5, YL - L5, facecolor=(SAME if sx > 0 else OPP)['light'], alpha=0.12, edgecolor='none', zorder=0))
DL = dict(color='#666666', lw=0.5, ls=(0, (3, 2)), zorder=0.5)
for v in (L5, -L5): ax.axvline(v, **DL); ax.axhline(v, **DL)
ax.axhline(0, color='#DDDDDD', lw=0.5, zorder=0.4); ax.axvline(0, color='#DDDDDD', lw=0.5, zorder=0.4)
scatter_classes(ax, x, y); ax.set_xlim(-XL, XL); ax.set_ylim(-YL, YL); ax.set_box_aspect(1); ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)
ticks = [t for t in np.arange(-6, 7) if abs(t) <= max(XL, YL)]; ax.set_xticks(ticks); ax.set_yticks(ticks); ax.set_xticklabels([f'{abs(t):g}' for t in ticks]); ax.set_yticklabels([f'{abs(t):g}' for t in ticks])
axis_labels(ax, '← negative     change–change Δρ, −log{s:10} {i:P}     positive →', '← opposite     weighted directional agreement C{s:w}, −log{s:10} {i:P}     same →', fs=7, tick_fs=6.5)
nb, nk, nd = int((A.cls == 'both').sum()), int((A.P_C < 0.05).sum()), int((A.P_delta < 0.05).sum())
title_lines(ax, [HEAD, f'{len(A):,} assessable pairs; C{{s:w}} {{i:P}} < 0.05: {nk} (clinical data shuffled within arm: {N.C_005.mean():.0f}); Δρ {{i:P}} < 0.05: {nd} ({N.delta_005.mean():.0f}); both, same sign: {nb}'], 6.0)
A['_x'] = x; A['_y'] = y; lab = labels_for(A); LABCOL = [dark(SAME['strong']) if r.C_w > 0 else dark(OPP['strong']) for r in lab.itertuples()]
key = numbered_labels(ax, lab, '_x', '_y', list(zip(x[A.cls.values != 'none'], y[A.cls.values != 'none'])), LABCOL)
legend_inside(ax, [('o', SAME['strong'], 5.5, 'both {i:P} < 0.05, positive / same'), ('o', OPP['strong'], 5.5, 'both {i:P} < 0.05, negative / opposite'),
                   ('^', SAME['light'], 4.5, 'C{s:w} only {i:P} < 0.05'), ('o', SAME['light'], 4.5, 'Δρ only {i:P} < 0.05'), ('o', GREY, 2.6, 'neither')], corner='upper left', fs=5.0)
legend_inside(ax, [('h', None, 0, 'size: mean abundance (0.02 – 10%)'), ('h', None, 0, 'dashed: {i:P} = 0.05'), ('h', None, 0, 'shaded: both agree'),
                   ('h', None, 0, f'numbered: {len(lab)} consensus pairs'), ('h', None, 0, 'furthest along the diagonal')], corner='lower right', fs=5.0)
def screen_key(fig, lab, bx):
    xl, xt, xtl = gm_axis((-np.log10(lab.P_C.astype(float)) - np.log10(lab.P_delta.astype(float))).max())
    return bar_key(fig, [bx.x1 + 0.045, bx.y0, 0.995 - bx.x1 - 0.045, bx.height], gm_rows(lab, SAME['strong'], OPP['strong'], SAME['light'], OPP['light']),
                   xl, xt, xtl, ['geometric mean of {i:P}{s:C} and {i:P}{s:Δρ}', 'dark: share of C{s:w}, light: share of Δρ'], fs=4.6, cols=GM_COLS, col_w=15)
fig.canvas.draw(); screen_key(fig, lab, ax.get_position())
save_panel(fig, 'Fig4A_screen_signed_plane', folder=FOLDER)

# ------------------------------------------------------------------ Fig4A alt: value plane
fig = new_fig(185, 112); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.065, right=0.5, top=0.9, bottom=0.09)[0])
x, y = A.rho_delta.values, A.C_w.values
ax.axhline(0, color='#DDDDDD', lw=0.5, zorder=0); ax.axvline(0, color='#DDDDDD', lw=0.5, zorder=0); scatter_classes(ax, x, y)
ax.set_xlim(-0.85, 0.85); ax.set_ylim(-1.05, 1.05); ax.set_box_aspect(1); ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)
axis_labels(ax, 'change–change partial Spearman Δρ (age, baseline BMI)', 'weighted directional agreement C{s:w}', fs=7, tick_fs=6.5)
title_lines(ax, [HEAD, 'position = the two effect sizes; colour = which statistic reaches {i:P} < 0.05; numbers as in Fig4A_screen_signed_plane'], 6.0)
A['_x'] = x; A['_y'] = y; lab = labels_for(A); LABCOL = [dark(SAME['strong']) if r.C_w > 0 else dark(OPP['strong']) for r in lab.itertuples()]
key = numbered_labels(ax, lab, '_x', '_y', list(zip(x[A.cls.values != 'none'], y[A.cls.values != 'none'])), LABCOL)
legend_inside(ax, [('o', SAME['strong'], 5.5, 'both {i:P} < 0.05'), ('^', SAME['light'], 4.5, 'C{s:w} only'), ('o', SAME['light'], 4.5, 'Δρ only'), ('o', GREY, 2.6, 'neither')], corner='upper left', fs=5.0)
fig.canvas.draw(); screen_key(fig, lab, ax.get_position())
save_panel(fig, 'Fig4A_alt_value_plane', folder=FOLDER)

# ------------------------------------------------------------------ volcanoes
def volcano(name_file, xc, pc, name, xlab, nnull=None, mask=None, nlab_=20):
    D_ = T[np.isfinite(T[pc].astype(float)) & (mask if mask is not None else True)].copy(); x = D_[xc].values; P = D_[pc].values.astype(float); y = -np.log10(P)
    fig = new_fig(128, 112); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.1, right=0.74, top=0.9, bottom=0.09)[0])
    st, li = P < 0.01, (P < 0.05) & (P >= 0.01); gr = ~(st | li); sz = area(D_.mean_rel_pct.values)
    ax.scatter(x[gr], y[gr], s=4, color=GREY, lw=0, zorder=1)
    ax.scatter(x[li], y[li], s=sz[li] * 0.75, c=np.where(x[li] > 0, SAME['light'], OPP['light']), edgecolor='white', lw=0.4, zorder=2)
    ax.scatter(x[st], y[st], s=sz[st], c=np.where(x[st] > 0, SAME['strong'], OPP['strong']), edgecolor='white', lw=0.45, zorder=3)
    ax.axhline(-np.log10(0.05), color='#444444', lw=0.6, zorder=0.5); ax.axvline(0, color='#E5E5E5', lw=0.6, zorder=0)
    q = bh(P); qm = np.nanmin(q)
    if qm < 0.1: yq = -np.log10(np.nanmax(P[q < 0.1])); ax.axhline(yq, color='#444444', lw=0.6, ls=(0, (3, 2))); mrt(ax, ax.get_xlim()[0], yq, 'FDR {i:q} < 0.1', 5.4, va='bottom', color='#444444')
    XL_ = np.nanmax(np.abs(x)) * 1.1; ax.set_xlim(-XL_, XL_); ax.set_ylim(-0.05, np.nanmax(y) * 1.12); ax.set_box_aspect(1); ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)
    axis_labels(ax, xlab, '−log{s:10} {i:P}', fs=7, tick_fs=6.5)
    title_lines(ax, [HEAD, f'{name}: {int((P < 0.05).sum())} pairs {{i:P}} < 0.05' + (f' (shuffled data {nnull:.0f})' if nnull is not None else '') + f', {int(st.sum())} < 0.01; smallest FDR {{i:q}} = {qm:.2f}'], 6.0)
    D_['_x'] = x; D_['_y'] = y; lab = D_[st | (D_.consensus & (P < 0.02))].sort_values(pc).head(nlab_)
    put_labels(ax, lab, '_x', '_y', list(zip(x[~gr], y[~gr])), colors=[dark(SAME['strong'] if v > 0 else OPP['strong']) for v in lab[xc]])
    legend_right(ax, [('o', SAME['strong'], 6, 'positive / same, {i:P} < 0.01'), ('o', SAME['light'], 5, '{i:P} < 0.05'), ('o', OPP['strong'], 6, 'negative / opposite, {i:P} < 0.01'),
                      ('o', OPP['light'], 5, '{i:P} < 0.05'), ('o', GREY, 2.6, '{i:P} ≥ 0.05'), None, ('h', None, 0, 'mean abundance in exercisers')] + [('O', '#555555', np.sqrt(area(v)), f'{v:g}%') for v in (0.02, 0.1, 1, 10)])
    save_panel(fig, name_file, folder=FOLDER)
volcano('Fig4A_alt_volcano_C_w', 'C_w', 'P_C', 'C{s:w}', 'weighted directional agreement C{s:w} (sign-flip test)', N.C_005.mean(), T.assessable)
volcano('Fig4A_alt_volcano_delta_rho', 'rho_delta', 'P_delta', 'Δρ', 'change–change partial Spearman Δρ (age, baseline BMI)', N.delta_005.mean())
volcano('FigS_volcano_kappa_w', 'kappa_w', 'P_kappa_w', 'κ{s:w}', 'chance-corrected directional concordance κ{s:w} (within-arm permutation; near-zero changes set aside)', None, T.kappa_assessable)
volcano('FigS_volcano_unweighted_agreement_A', 'A', 'P_A', 'A', 'directional agreement A (share of women with the same sign; binomial test)', N.A_005.mean(), T.assessable)
for n_ in ['FigS_volcano_unweighted_agreement_A']: pass

# ------------------------------------------------------------------ FigS: C_w against κ_w, coloured by the shared exercise shift
K = T[T.assessable & T.kappa_assessable].copy()
def shift_strength(v):      # |mean Δ| / SD Δ of the exercisers for a clinical variable
    d = D['delta'].loc[W, v].values.astype(float); d = d[np.isfinite(d)]; return abs(d.mean()) / d.std(ddof=1)
SH = {v: shift_strength(v) for v in C.VARS}
tsh = {}
for t_ in range(C.DX.shape[1]):
    d = C.DX[:, t_]; d = d[d != 0]; tsh[C.TAXA.taxon[t_]] = abs(d.mean()) / d.std(ddof=1) if len(d) > 2 else 0
K['shift'] = [min(SH[v], tsh[t]) for t, v in zip(K.taxon, K.variable)]
# labelled pairs (rule, 2026-10-16):  (1) both ends of the diagonal = same sign, ranked by min(|C_w|, |κ_w|), 5 positive + 5 negative, one pair per genus stem across both signs;
# (2) high shared exercise shift = shift >= SHIFT_MIN, |C_w| >= 0.5 and |κ_w| <= 0.35 (the pairs that leave the diagonal), ranked by shift then |C_w|, <= 2 pairs per taxon, 10 pairs.
N_END, N_SHIFT, SHIFT_MIN = 5, 10, 0.5
K['stem'] = [genus_stem(t) for t in K.taxon]
E_ = K[np.sign(K.C_w) == np.sign(K.kappa_w)].copy(); E_['end'] = np.minimum(E_.C_w.abs(), E_.kappa_w.abs())
def top_per_stem(df, n, seen):
    out = []
    for r in df.sort_values('end', ascending=False).itertuples():
        if r.stem in seen: continue
        seen.add(r.stem); out.append(r.Index)
        if len(out) == n: break
    return out
_seen = set(); G1 = K.loc[top_per_stem(E_[E_.C_w > 0], N_END, _seen) + top_per_stem(E_[E_.C_w < 0], N_END, _seen)].copy(); G1['end'] = np.minimum(G1.C_w.abs(), G1.kappa_w.abs())
G1 = G1.sort_values('end', ascending=False)
S_ = K[(K['shift'] >= SHIFT_MIN) & (K.C_w.abs() >= 0.5) & (K.kappa_w.abs() <= 0.35) & ~K.index.isin(G1.index)].copy(); S_['absC'] = S_.C_w.abs()
S_ = S_.sort_values(['shift', 'absC'], ascending=False); S_ = S_[S_.groupby('taxon').cumcount() < 2].head(N_SHIFT)
LABK = pd.concat([G1.assign(group='end'), S_.assign(group='shift')])
pd.DataFrame({'no': np.arange(1, len(LABK) + 1), 'group': LABK.group, 'taxon': LABK.taxon, 'variable': LABK.variable, 'C_w': LABK.C_w.round(3), 'P_C': LABK.P_C,
              'kappa_w': LABK.kappa_w.round(3), 'P_kappa_w': LABK.P_kappa_w, 'shared_shift': LABK['shift'].round(3)}).to_csv(f'{OUT}/41b_Cw_vs_kappa_labelled.tsv', sep='\t', index=False)

fig = new_fig(185, 104); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.065, right=0.5, top=0.84, bottom=0.1)[0])
sc = ax.scatter(K.kappa_w, K.C_w, c=K['shift'], cmap='viridis', s=9, lw=0, vmin=0, vmax=1.0, zorder=2)
ax.plot([-1, 1], [-1, 1], color='#BBBBBB', lw=0.6, zorder=1); ax.axhline(0, color='#E5E5E5', lw=0.5); ax.axvline(0, color='#E5E5E5', lw=0.5)
ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_box_aspect(1); ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)
axis_labels(ax, 'chance-corrected κ{s:w} (within-arm null)', 'weighted directional agreement C{s:w}', fs=7, tick_fs=6.5)
title_lines(ax, ['Dark pairs (little shared exercise shift) lie on the diagonal. When exercise shifted',
                 'BOTH variables in most women, the agreement is expected under the within-arm null:', 'κ{s:w} is near 0 while C{s:w} is large (bright pairs off the diagonal)'], 6.0)
for g_, mk in [('end', 'o'), ('shift', 's')]:
    m_ = LABK.group == g_; ax.scatter(LABK.kappa_w[m_], LABK.C_w[m_], s=26, marker=mk, facecolor='none', edgecolor='black', lw=0.55, zorder=4)
LABK['_x'] = LABK.kappa_w; LABK['_y'] = LABK.C_w
key = numbered_labels(ax, LABK, '_x', '_y', list(zip(LABK.kappa_w, LABK.C_w)), ['#111111'] * len(LABK))
legend_inside(ax, [('O', 'black', 5.2, 'both ends of the diagonal'), ('S', 'black', 4.6, 'high shared shift, off the diagonal'), ('-', '#BBBBBB', 0.6, 'C{s:w} = κ{s:w}')],
              corner='upper left', fs=5.0)
CMAP = matplotlib.colormaps['viridis']
def krow(k, r):
    c = CMAP(min(r.shift, 1.0)); return dict(no=k, name=taxon_mrt(r.taxon, f' – {LAB[r.variable]}'), segs=[(min(0, r.C_w), max(0, r.C_w), c)],
                                              marks=[(r.kappa_w, 'D', 'white', 'black', 3.0)], notes=[p_markup(r.P_C), p_markup(r.P_kappa_w), f'{r.shift:.2f}'])
rows_ = [dict(header=f'○  both ends of the diagonal: largest min(|C{{s:w}}|, |κ{{s:w}}|), same sign ({N_END} + {N_END}, one per genus)')]
rows_ += [krow(k + 1, r) for k, r in enumerate(LABK[LABK.group == 'end'].itertuples())]
rows_ += [dict(header=f'□  shared shift ≥ {SHIFT_MIN:g}, off the diagonal: |C{{s:w}}| ≥ 0.5, |κ{{s:w}}| ≤ 0.35 (≤ 2 per taxon)')]
rows_ += [krow(k + 1 + len(G1), r) for k, r in enumerate(LABK[LABK.group == 'shift'].itertuples())]
fig.canvas.draw(); bx = ax.get_position()
bar_key(fig, [bx.x1 + 0.045, bx.y0, 0.995 - bx.x1 - 0.045, bx.height], rows_, (-1, 1), [-1, -0.5, 0, 0.5, 1], ['−1', '−0.5', '0', '0.5', '1'],
        ['bar: C{s:w} (colour = shared shift); white diamond: κ{s:w}'], fs=4.6, cols=['{i:P}{s:C}', '{i:P}{s:κw}', 'shift'], col_w=17, vlines=[(0, dict(color='#999999', lw=0.5, zorder=1))])
cax = ax.inset_axes([0.6, 0.1, 0.34, 0.025]); cb = fig.colorbar(sc, cax=cax, orientation='horizontal'); cb.outline.set_linewidth(0.4)
cb.set_label('shared exercise shift of the pair:\nsmaller of the two |mean Δ| / SD Δ', fontsize=5.2, labelpad=1.5); cb.ax.xaxis.set_label_position('top'); cb.ax.tick_params(labelsize=5.0, length=1.8, pad=1)
save_panel(fig, 'FigS_C_w_vs_kappa_w', folder=FOLDER)

# ------------------------------------------------------------------ near-zero model (supplement, κ_w rule)
NZ = pd.read_csv(f'{OUT}/41_screen_nearzero.tsv', sep='\t')
def show_axis(ax, d, name, is_taxon, unit_=''):
    a = np.asarray(d, float); m0 = (a != 0) & np.isfinite(a); x = a[m0]; m = C.nearzero_mask(d, name, 'demo', keep_record=False)[m0]
    rec = NZ[NZ.axis == name].iloc[0]; lim = np.quantile(np.abs(x), 0.98) * 1.08; bins = np.linspace(-lim, lim, 25); xc = np.clip(x, -lim * 0.999, lim * 0.999)
    ax.hist([xc[~m], xc[m]], bins=bins, color=['#4B3F8F', '#C9C9C9'], stacked=True, lw=0)
    pi, tau, mu, sg, _ = C.fit_spike_slab(x); g = np.linspace(-lim, lim, 400); w = (bins[1] - bins[0]) * len(x); supported = bool(rec.fitted)
    if supported: ax.plot(g, w * pi * C._n0(g, tau), color='#9A9A9A', lw=0.9); ax.plot(g, w * (1 - pi) * C._t(g, mu, sg), color='#222222', lw=0.8)
    else: m1, s1, _ = C.fit_slab(x); ax.plot(g, w * C._t(g, m1, s1), color='#222222', lw=0.8)
    ax.axvline(0, color='#BBBBBB', lw=0.4, zorder=0); nzero = int((a == 0).sum())
    ax.set_xlabel(('ΔCLR' if is_taxon else f'Δ {unit_}'.strip()) + (f'  ({nzero} exact 0 not shown)' if nzero else ''), fontsize=5.6, labelpad=1); ax.tick_params(labelsize=5.2, length=2, pad=1); ax.spines[['top', 'right']].set_visible(False)
    t1 = (name if is_taxon else LAB.get(name, name)); cut_ = f'{rec.cut:.2g}' if rec.cut < 10 else f'{rec.cut:.0f}'
    ax.set_title((f'spike supported (ΔBIC {rec.dBIC:.1f})\n{int(rec.n_excluded)}/28 set aside, |Δ| ≤ {cut_}' if supported else f'no spike (ΔBIC {rec.dBIC:.1f})\nnobody set aside'), fontsize=5.3, pad=3)
    rich_text(ax, 0.5, 1.0, taxon_runs(t1) if is_taxon else [(t1, False)], ha='center', va='bottom', fontsize=6.0, transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=ax.figure, x=0, y=17, units='points'))
NZt, NZc = NZ[NZ.kind == 'taxon'], NZ[NZ.kind == 'clinical']
ex_t = ['Ruthenibacterium'] + list(NZt[NZt.fitted].sort_values('n_excluded').axis.iloc[[0, -1]]); ex_c = ['Insulin', 'HDL'] + list(NZc[NZc.fitted].sort_values('n_excluded', ascending=False).axis.iloc[:1])
fig = new_fig(180, 104); gs = fig.add_gridspec(2, 3, left=0.05, right=0.67, top=0.79, bottom=0.09, wspace=0.42, hspace=1.05); gs_r = fig.add_gridspec(1, 1, left=0.835, right=0.975, top=0.79, bottom=0.09)
for i, nm in enumerate(ex_t + ex_c):
    ax = fig.add_subplot(gs[i // 3, i % 3]); it = i < 3
    if it: r = C.TAXA[C.TAXA.taxon == nm].iloc[0]; d = C.taxon_delta(r.level, nm)
    else: d = C.YD[:, C.VARS.index(nm)]
    show_axis(ax, d, nm, it, '' if it else unit(nm))
ax = fig.add_subplot(gs_r[0]); F = NZ[NZ.fitted].sort_values(['n_excluded', 'kind']).reset_index(drop=True)
ax.barh(np.arange(len(F)), F.n_excluded, color=np.where(F.kind == 'taxon', '#4B3F8F', '#E6872E'), height=0.62); ax.set_yticks(np.arange(len(F))); ax.set_yticklabels([''] * len(F)); ax.set_ylim(-0.6, len(F) - 0.4); ax.set_xlim(0, 12.5)
for i, r in F.iterrows():
    rich_text(ax, -0.3, i, taxon_runs(r.axis) if r.kind == 'taxon' else [(LAB.get(r.axis, r.axis), False)], ha='right', va='center', fontsize=5.0)
    ax.text(r.n_excluded + 0.25, i, f'|Δ| ≤ {r.cut:.2g}' if r.cut < 10 else f'|Δ| ≤ {r.cut:.0f}', fontsize=4.6, va='center', color='#555555')
ax.set_xlabel('women set aside (of 28)', fontsize=5.8); ax.tick_params(labelsize=5.4, length=2, pad=1); ax.spines[['top', 'right']].set_visible(False)
ax.set_title(f'axes with a supported spike:\n{int(NZt.fitted.sum())}/{len(NZt)} taxa (purple), {int(NZc.fitted.sum())}/{len(NZc)} clinical (orange)', fontsize=5.6, pad=3)
h = [matplotlib.patches.Patch(color='#4B3F8F', label='used'), matplotlib.patches.Patch(color='#C9C9C9', label='near-zero change (set aside for κw)'), matplotlib.lines.Line2D([], [], color='#222222', lw=0.8, label='movement: Student t (4 df)'), matplotlib.lines.Line2D([], [], color='#9A9A9A', lw=0.9, label='no movement: N(0, τ²), τ ≤ 0.2 × median |Δ|')]
fig.legend(handles=h, loc='upper center', ncol=4, fontsize=5.6, frameon=False, bbox_to_anchor=(0.5, 0.935), handlelength=1.6, columnspacing=1.6)
fig.suptitle('Near-zero rule of the supplementary κw: Δ ~ π·N(0, τ²) + (1 − π)·t(μ, σ) per axis; when the zero spike beats the t alone by BIC, women with P(spike) ≥ 0.5 are set aside (π ≤ 0.4).\nThe primary Cw needs no such rule: each woman is weighted by how much she moved.', fontsize=6.0, y=0.995)
save_panel(fig, 'FigS_nearzero_model', folder=FOLDER)
if os.environ.get('P41B_SCREEN_ONLY'): sys.exit(0)

# ------------------------------------------------------------------ arrow panels
AUDIT = []
def row_for(level, taxon, variable):
    t = C.TAXA.index[(C.TAXA.level == level) & (C.TAXA.taxon == taxon)][0]; j = C.VARS.index(variable); return t, j
REL_PCT = 2.0
def draw_arrows(fig, spec, r, fs_title=5.8, fs_axis=7.0, fs_tick=5.6, show_kappa=False, rel=False):
    ax = fig.add_subplot(spec); lv, tx, v = r.level, r.taxon, r.variable; t, j = row_for(lv, tx, v)
    Cm = D['clr'][lv] if not rel else 100 * D['rel'][lv]; xb, xa = Cm.loc['B' + W, tx].values, Cm.loc['A' + W, tx].values; yb, ya = D['before'].loc[W, v].values.astype(float), D['after'].loc[W, v].values.astype(float)
    dx, dy = C.DX[:, t], C.YD[:, j]; w = np.sqrt(C.ZX[:, t] * C.ZY[:, j]); ok = np.isfinite(dy) & np.isfinite(xb) & np.isfinite(xa); s_ = np.sign(dx) * np.sign(dy)
    for lo_, hi_, setter in [(np.r_[xb[ok], xa[ok]].min(), np.r_[xb[ok], xa[ok]].max(), ax.set_xlim), (np.r_[yb[ok], ya[ok]].min(), np.r_[yb[ok], ya[ok]].max(), ax.set_ylim)]:
        pd_ = 0.06 * (hi_ - lo_ if hi_ > lo_ else 1.0); setter(lo_ - pd_, hi_ + pd_)
    kpt = fig.dpi / 72; nconn = 0
    for i in np.argsort(np.where(s_ == 0, -1, w)):
        if not ok[i]: continue
        col = ARROW['same'] if s_[i] > 0 else ARROW['opposite'] if s_[i] < 0 else ARROW['none']; lw = 0.85 if s_[i] != 0 else 0.55
        p0, p1 = ax.transData.transform((xb[i], yb[i])), ax.transData.transform((xa[i], ya[i])); L = np.hypot(*(p1 - p0)) / kpt
        if L > 7: ax.annotate('', xy=(xa[i], ya[i]), xytext=(xb[i], yb[i]), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.36', lw=lw, color=col, joinstyle='miter', shrinkA=2.2, shrinkB=2.2), zorder=3 if s_[i] != 0 else 2)
        else: ax.plot([xb[i], xa[i]], [yb[i], ya[i]], color=col, lw=lw, zorder=1.5, solid_capstyle='round')
        nconn += 1
    for g in ['MICT', 'HIIT']:
        k = (C.GRP.loc[W] == g).values & ok
        ax.scatter(xb[k], yb[k], s=11, facecolor='white', edgecolor=COL[g], lw=0.7, zorder=4); ax.scatter(xa[k], ya[k], s=11, facecolor=COL[g], edgecolor=COL[g], lw=0.5, zorder=4.2)
    assert nconn == int(ok.sum())
    AUDIT.append(dict(taxon=tx, variable=v, women_plotted=int(ok.sum()), arrows_coloured=int(((s_ != 0) & ok).sum()), grey=int(((s_ == 0) & ok).sum())))
    f2 = lambda q: f'{q:.2f}'.replace('-0.00', '0.00'); word = 'same' if r.C_w > 0 else 'opposite'; cons = int(r.n_same if r.C_w > 0 else r.n_used - r.n_same)
    lines = [f'{word} {cons}/{int(r.n_used)}: C{{s:w}} {f2(r.C_w)}, {pf(r.P_C)}', f'Δρ {f2(r.rho_delta)}, {pf(r.P_delta)}']
    if show_kappa: lines.insert(1, f'κ{{s:w}} {f2(r.kappa_w)}, {pf(r.P_kappa_w)}' if np.isfinite(float(r.P_kappa_w)) else 'κ{s:w} not assessable')
    title_lines(ax, lines, fs_title)
    xs = taxon_mrt(tx, ' (CLR)' if not rel else ' (relative abundance, %)'); fx = fs_axis; _, Wx = mrt(ax, 0, 0, xs, fx, measure=True); aw = ax.get_position().width * fig.get_figwidth() * 72
    if Wx > 1.25 * aw: fx = max(5.0, fx * 1.25 * aw / Wx)
    mrt(ax, 0.5, 0, xs, fx, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, x=0, y=-(fs_tick + 4.5), units='points'))
    lab_ = LAB[v]; u_ = unit(v); ax.set_ylabel(lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})', fontsize=fs_axis, labelpad=1.5); ax.tick_params(labelsize=fs_tick, length=2, pad=1.2); return ax
def legend_handles():
    h = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=COL[g], mec=COL[g], ms=4, label=g) for g in ['MICT', 'HIIT']]
    h += [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='white', mec='#555555', ms=4, label='baseline (open) → week 12 (filled)'),
          matplotlib.lines.Line2D([], [], color=ARROW['same'], lw=1.0, label='same direction'), matplotlib.lines.Line2D([], [], color=ARROW['opposite'], lw=1.0, label='opposite direction'),
          matplotlib.lines.Line2D([], [], color=ARROW['none'], lw=0.6, label='grey: taxon absent at both visits or no change')]
    return h
def single(r, folder, name, show_kappa=False):
    fig = new_fig(62, 64); draw_arrows(fig, fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.16)[0], r, show_kappa=show_kappa); save_panel(fig, name, folder=folder)
    if r.mean_rel_pct >= REL_PCT:
        fig = new_fig(62, 64); draw_arrows(fig, fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.16)[0], r, show_kappa=show_kappa, rel=True); save_panel(fig, name + '_rel', folder=folder)

SELP = T[T.assessable & ((T.P_C < 0.05) | (T.P_delta < 0.05))].sort_values(['rank_consensus', 'P_delta']).reset_index(drop=True)
PDIR = os.path.join(FOLDER, 'pairs_ex28'); BEST = os.path.join(PDIR, 'best_consensus'); FAM = os.path.join(PDIR, 'abundant_familiar'); EXT = os.path.join(PDIR, 'extra')
if os.path.exists(PDIR): shutil.rmtree(PDIR)
for d_ in (PDIR, BEST, FAM, EXT): os.makedirs(d_, exist_ok=True)
idx = []
for k_, r in SELP.iterrows():
    nm = f"{k_ + 1:03d}_{r.taxon.replace(' ', '_')}__{r.variable}"; single(r, PDIR, nm)
    for flag, dd in [(r.consensus, BEST), (r.abund_fam, FAM)]:
        if flag:
            for ext in ('jpg', 'svg'):
                shutil.copy2(os.path.join(PDIR, f'{nm}.{ext}'), os.path.join(dd, f'{nm}.{ext}'))
                if os.path.exists(os.path.join(PDIR, f'{nm}_rel.{ext}')): shutil.copy2(os.path.join(PDIR, f'{nm}_rel.{ext}'), os.path.join(dd, f'{nm}_rel.{ext}'))
    idx.append(dict(rank=k_ + 1, file=nm, consensus=bool(r.consensus), abundant_familiar=bool(r.abund_fam), taxon=r.taxon, level=r.level, mean_rel_pct=r.mean_rel_pct, variable=r.variable, label=r.label,
                    n_same=r.n_same, n_used=r.n_used, C_w=r.C_w, P_C=r.P_C, q_C=r.q_C, A=r.A, P_A=r.P_A, kappa_w=r.kappa_w, P_kappa_w=r.P_kappa_w, rho_delta=r.rho_delta, P_delta=r.P_delta, q_delta=r.q_delta, rank_C=r.rank_C, rank_delta=r.rank_delta))
pd.DataFrame(idx).to_csv(os.path.join(PDIR, 'index.tsv'), sep='\t', index=False)
EXTRA = [('Species', 'Lachnospira eligens', 'Waist_circumference'), ('Species', 'Lachnospira eligens', 'Weight'), ('Species', 'Lachnospira eligens', 'Body_fat_pct'), ('Genus', 'Eubacterium_G', 'Body_fat_pct'), ('Genus', 'Faecalibacterium', 'FFA'), ('Genus', 'Faecalibacterium', 'LDL')]
for lv, t_, v_ in EXTRA:
    r = T[(T.level == lv) & (T.taxon == t_) & (T.variable == v_)].iloc[0]
    if not (r.assessable and (r.P_C < 0.05 or r.P_delta < 0.05)): single(r, EXT, f"{t_.replace(' ', '_')}__{v_}", show_kappa=True)

# ------------------------------------------------------------------ Fig4B gallery
def one_per_genus(df, n, seen=None):
    seen = set() if seen is None else seen; out = []
    for _, r in df.iterrows():
        g = genus_stem(r.taxon)
        if g in seen: continue
        seen.add(g); out.append(r)
        if len(out) >= n: break
    return out, seen
g1, seen = one_per_genus(SELP[SELP.consensus], 8); g2, _ = one_per_genus(SELP[SELP.abund_fam & ~SELP.consensus], 4, seen); G = pd.DataFrame(g1 + g2)
ncol = 4; nrow = (len(G) + ncol - 1) // ncol; H = 52 * nrow + 22
fig = new_fig(180, H); gs = fig.add_gridspec(nrow, ncol, hspace=0.72, wspace=0.48, left=0.055, right=0.99, top=1 - 26 / H, bottom=11 / H)
for i, (_, r) in enumerate(G.iterrows()): draw_arrows(fig, gs[i // ncol, i % ncol], r)
fig.legend(handles=legend_handles(), loc='upper center', ncol=3, fontsize=6.0, frameon=False, bbox_to_anchor=(0.5, 1.0), handletextpad=0.4, columnspacing=1.4); fig.canvas.draw()
for r0, txt in [(0, 'consensus pairs (Cw and Δρ both P < 0.05, same sign; best per genus)'), (len(g1) // ncol, 'abundant (≥ 0.5%) or familiar taxa: one statistic P < 0.05, the other P < 0.20, same sign')]:
    if r0 * ncol >= len(G): continue
    bb = fig.axes[r0 * ncol].get_position(); fig.text(0.012, bb.y1 + 27 / (H / 25.4 * 72), txt, fontsize=6.4, fontweight='bold', ha='left', va='bottom', color='#333333')
save_panel(fig, 'Fig4B_gallery', folder=FOLDER)
write_table(pd.DataFrame(AUDIT).drop_duplicates(), '41b_arrow_audit')
print(f'panels: {len(SELP)} pairs (P < 0.05 in either), consensus {int(SELP.consensus.sum())}, abundant/familiar {int(SELP.abund_fam.sum())}; gallery {len(G)}')
print(G[['taxon', 'variable', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta', 'mean_rel_pct', 'consensus', 'abund_fam']].round(3).to_string(index=False))
