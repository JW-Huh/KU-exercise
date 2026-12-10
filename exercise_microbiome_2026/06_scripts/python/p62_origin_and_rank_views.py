"""p62_origin_and_rank_views.py — PI 2026-10-21 09:51: two alternative views of every pair in Figure4/arrows_carriers_all_1020 (p59 keys 1–43),
same carriers-only rule (women undetected at both visits not drawn, not counted), same two statistics in the title.

  origin_1021/   origin-centred arrows: every woman's arrow starts at (0, 0) and ends at (ΔCLR, Δy).  Axes symmetric about 0, so the
                 four quadrants have equal area; same-sign quadrants (I, III) shaded green, opposite (II, IV) red — the plot shows what C_w counts.
                 Arrow colour = same / opposite / no change (as before); end point filled with the arm colour.
  theilsen_1021/ Δ–Δ scatter in the original units with the Theil–Sen line (median of pairwise slopes = rank-based, robust to the few long
                 arrows) and its 95 % slope band; dashed zero lines.
  prank_1021/    the partial Spearman itself: ranks of ΔCLR and Δy residualised on age, baseline BMI and arm (exactly as partial_spearman_block),
                 OLS line through the residual ranks — its correlation is the Δρ in the title.
Sheets: Figure4/Fig4_alt_origin_carriers_all_{1_15,16_30,31_43}, Fig4_alt_theilsen_…, Fig4_alt_prank_…, and Fig4_alt_{origin,theilsen,prank}_gallery
(the Fig. 4C–E gallery + B. caccae–TNF-α, for a side-by-side look at the three views)."""
import os, re
from p00_setup import *
from p41_plot_helpers import *
import p58_carriers_only_arrows as Q
import p46_figure4_final as F
import p45_pi_feedback_1019 as P
import p41_concordance_v4 as C
from scipy import stats

D = Q.D; W = Q.W; Zraw = Q.Z
U = pd.read_csv(f'{OUT}/59_arrows_union.tsv', sep='\t')
SAME_BG, OPP_BG = '#E3F1E8', '#F7E3E1'
GALLERY_KEYS = [2, 9, 7, 11, 4, 34, 14, 5, 10]     # Fig. 4C (R. lactatiformans–insulin, Lachnospira–glucose, B. obeum–TC, F. prausnitzii–HDL), D (L. eligens–monocytes, P. merdae–monocytes, B. longum–lymphocytes), E (Acetatifactor–body fat mass), + B. caccae–TNF-α

def data(r):
    dx = F.tdelta(r.level, r.taxon).astype(float); dy = D['delta'].loc[W, r.variable].values.astype(float)   # F.tdelta = P.tdelta for CLR-set taxa; also covers taxa outside the set
    ok = np.isfinite(dy) & ~Q.absent_both(r.level, r.taxon); return dx, dy, ok

def ylab(v, prefix='Δ '):
    lab_ = LAB[v]; u_ = str(UNIT.get(v, '')); return prefix + (lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})')

def title(ax, r, fs):
    word = 'same' if r.C_w > 0 else 'opposite'; k = int(r.n_same if r.C_w > 0 else r.n_used - r.n_same); f2 = lambda q: f'{q:.2f}'.replace('-', '−')
    title_lines(ax, [f'{word} {k}/{int(r.n_used)};  C{{s:w}} {f2(r.C_w)}, {Q.pfx(r.P_exact)}', f'Δρ {f2(r.rho_delta_c)}, {Q.pfx(r.P_delta_c)}  ({{i:n}} = {int(r.n_delta_c)})'], fs)

def xlabel(ax, r, fs_axis, fs_tick, kind):
    suffix = {'origin': ' (ΔCLR)', 'theilsen': ' (ΔCLR)', 'prank': ' (ΔCLR, adjusted rank)'}[kind]
    xs = taxon_mrt(F.display_name(r.taxon), suffix); fx = fs_axis; _, Wx = mrt(ax, 0, 0, xs, fx, measure=True); aw = ax.get_position().width * ax.figure.get_figwidth() * 72
    if Wx > 1.25 * aw: fx = max(5.0, fx * 1.25 * aw / Wx)
    mrt(ax, 0.5, 0, xs, fx, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=ax.figure, x=0, y=-(fs_tick + 4.5), units='points'))

def arm_of(ok): return C.GRP.loc[W].values[ok]

# ------------------------------------------------------------------ 1. origin-centred arrows
def origin_panel(ax, r, fs_title=5.8, fs_axis=7.0, fs_tick=5.6):
    dx, dy, ok = data(r); x, y = dx[ok], dy[ok]; g = arm_of(ok)
    mx, my = 1.1 * max(np.abs(x).max(), 1e-9), 1.1 * max(np.abs(y).max(), 1e-9); ax.set_xlim(-mx, mx); ax.set_ylim(-my, my)
    for (x0, y0), col in [((0, 0), SAME_BG), ((-mx, -my), SAME_BG), ((-mx, 0), OPP_BG), ((0, -my), OPP_BG)]:
        ax.add_patch(matplotlib.patches.Rectangle((x0, y0), mx, my, facecolor=col, edgecolor='none', zorder=0))
    ax.axhline(0, color='#9A9A9A', lw=0.5, zorder=0.5); ax.axvline(0, color='#9A9A9A', lw=0.5, zorder=0.5)
    for txt, xa, ya, ha, va, col in [('same', 0.97, 0.97, 'right', 'top', P.SAMECOL), ('same', 0.03, 0.03, 'left', 'bottom', P.SAMECOL),
                                     ('opposite', 0.03, 0.97, 'left', 'top', P.OPPCOL), ('opposite', 0.97, 0.03, 'right', 'bottom', P.OPPCOL)]:
        ax.text(xa, ya, txt, transform=ax.transAxes, ha=ha, va=va, fontsize=fs_tick - 0.6, color=col, alpha=0.8, zorder=0.6)
    s_ = np.sign(x) * np.sign(y); w = np.sqrt(C.zscale(dx) * C.zscale(dy))[ok]; kpt = ax.figure.dpi / 72
    for i in np.argsort(np.where(s_ == 0, -1, w)):
        col = P.SAMECOL if s_[i] > 0 else P.OPPCOL if s_[i] < 0 else P.GREYC; lw = 0.85 if s_[i] != 0 else 0.55
        p0, p1 = ax.transData.transform((0, 0)), ax.transData.transform((x[i], y[i]))
        if np.hypot(*(p1 - p0)) / kpt > 7: ax.annotate('', xy=(x[i], y[i]), xytext=(0, 0), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.36', lw=lw, color=col, joinstyle='miter', shrinkA=0, shrinkB=2.2), zorder=2)
        else: ax.plot([0, x[i]], [0, y[i]], color=col, lw=lw, zorder=1.5, solid_capstyle='round')
    for a in ['MICT', 'HIIT']:
        k = g == a; ax.scatter(x[k], y[k], s=11, facecolor=COL[a], edgecolor=COL[a], lw=0.5, zorder=4)
    title(ax, r, fs_title); xlabel(ax, r, fs_axis, fs_tick, 'origin'); ax.set_ylabel(ylab(r.variable), fontsize=fs_axis, labelpad=1.5)
    ax.tick_params(labelsize=fs_tick, length=2, pad=1.2); ax.set_box_aspect(1)

# ------------------------------------------------------------------ 2. Δ–Δ scatter + Theil–Sen
def theilsen_panel(ax, r, fs_title=5.8, fs_axis=7.0, fs_tick=5.6):
    dx, dy, ok = data(r); x, y = dx[ok], dy[ok]; g = arm_of(ok)
    pad = lambda v: 0.08 * (v.max() - v.min() if v.max() > v.min() else 1.0)
    ax.set_xlim(x.min() - pad(x), x.max() + pad(x)); ax.set_ylim(y.min() - pad(y), y.max() + pad(y))
    ax.axhline(0, color='#B5B5B5', lw=0.5, ls=(0, (3, 2)), zorder=0.5); ax.axvline(0, color='#B5B5B5', lw=0.5, ls=(0, (3, 2)), zorder=0.5)
    sl, ic, lo, hi = stats.theilslopes(y, x, 0.95); xx = np.linspace(*ax.get_xlim(), 100); xm, ym = np.median(x), np.median(y)
    col = P.SAMECOL if r.rho_delta_c > 0 else P.OPPCOL
    ax.fill_between(xx, ym + lo * (xx - xm), ym + hi * (xx - xm), color=col, alpha=0.12, lw=0, zorder=1)
    ax.plot(xx, ic + sl * xx, color=col, lw=1.1, zorder=2)
    for a in ['MICT', 'HIIT']:
        k = g == a; ax.scatter(x[k], y[k], s=12, facecolor=COL[a], edgecolor='white', lw=0.3, zorder=4)
    ax.set_ylim(y.min() - pad(y), y.max() + pad(y))
    title(ax, r, fs_title); xlabel(ax, r, fs_axis, fs_tick, 'theilsen'); ax.set_ylabel(ylab(r.variable), fontsize=fs_axis, labelpad=1.5)
    ax.tick_params(labelsize=fs_tick, length=2, pad=1.2); ax.set_box_aspect(1)
    return dict(theilsen_slope=sl, theilsen_lo=lo, theilsen_hi=hi)

# ------------------------------------------------------------------ 3. residual ranks (the partial Spearman)
def residual_ranks(r):
    dx, dy, ok = data(r); m = ok & np.isfinite(dx) & np.isfinite(Zraw).all(1)
    Zall = np.column_stack([np.ones(len(Zraw))] + [stats.rankdata(Zraw[:, j]) if len(np.unique(Zraw[:, j])) > 2 else Zraw[:, j] for j in range(Zraw.shape[1])])   # covariates ranked over all 28, as partial_spearman_block
    Zr = Zall[m]
    R = np.column_stack([stats.rankdata(dx[m]), stats.rankdata(dy[m])]); E = R - Zr @ np.linalg.lstsq(Zr, R, rcond=None)[0]; E -= E.mean(0)
    return E[:, 0], E[:, 1], m

def prank_panel(ax, r, fs_title=5.8, fs_axis=7.0, fs_tick=5.6):
    ex, ey, m = residual_ranks(r); g = C.GRP.loc[W].values[m]; rr = np.corrcoef(ex, ey)[0, 1]
    lim = 1.1 * max(np.abs(ex).max(), np.abs(ey).max()); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.axhline(0, color='#B5B5B5', lw=0.5, ls=(0, (3, 2)), zorder=0.5); ax.axvline(0, color='#B5B5B5', lw=0.5, ls=(0, (3, 2)), zorder=0.5)
    b = (ex * ey).sum() / (ex ** 2).sum(); xx = np.array([-lim, lim]); col = P.SAMECOL if rr > 0 else P.OPPCOL
    n = len(ex); se = np.sqrt(((ey - b * ex) ** 2).sum() / (n - 2) / (ex ** 2).sum()); t = stats.t.ppf(0.975, n - 2)
    xg = np.linspace(-lim, lim, 100); band = t * np.sqrt(((ey - b * ex) ** 2).sum() / (n - 2) * (1 / n + xg ** 2 / (ex ** 2).sum()))
    ax.fill_between(xg, b * xg - band, b * xg + band, color=col, alpha=0.12, lw=0, zorder=1); ax.plot(xx, b * xx, color=col, lw=1.1, zorder=2)
    for a in ['MICT', 'HIIT']:
        k = g == a; ax.scatter(ex[k], ey[k], s=12, facecolor=COL[a], edgecolor='white', lw=0.3, zorder=4)
    title(ax, r, fs_title); xlabel(ax, r, fs_axis, fs_tick, 'prank'); ax.set_ylabel(ylab(r.variable, 'Δ ') + ', adjusted rank', fontsize=fs_axis * 0.92, labelpad=1.5)
    ax.tick_params(labelsize=fs_tick, length=2, pad=1.2); ax.set_box_aspect(1)
    return dict(rho_check=rr)

VIEWS = {'origin': origin_panel, 'theilsen': theilsen_panel, 'prank': prank_panel}
NOTE = {'origin': 'Origin-centred: each arrow runs from (0, 0) to that woman\'s (ΔCLR, Δy); green quadrants = changes of the same sign, red = opposite; dot colour = arm.',
        'theilsen': 'Δ–Δ scatter (week 12 − baseline) with the Theil–Sen line (median of pairwise slopes) and its 95% slope band; dashed lines = no change.',
        'prank': 'Ranks of ΔCLR and Δy residualised on age, baseline BMI and arm; the correlation of these residual ranks is the Δρ in the title (line ± 95% band).'}
COMMON = 'Carriers only (women undetected at both visits not drawn). C_w with exact sign-flip P; Δρ, partial Spearman of the changes | age, baseline BMI, arm.'

def sheet(view, sub, name, ncol=5):
    nrow = int(np.ceil(len(sub) / ncol)); fig = new_fig(43 * ncol, 52 * nrow + 6)
    gs = fig.add_gridspec(nrow, ncol, left=0.05, right=0.99, top=1 - 0.05 / nrow * 3, bottom=0.08 / nrow * 3, wspace=0.55, hspace=0.62)
    for i, r in enumerate(sub.itertuples()):
        ax = fig.add_subplot(gs[i // ncol, i % ncol]); VIEWS[view](ax, r, fs_title=5.2, fs_axis=6.2, fs_tick=5.0)
        ax.text(-0.33, 1.27, f'{r.key}', transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
    fig.text(0.05, 0.004, NOTE[view] + '  ' + COMMON, fontsize=5.0, va='bottom', color='#333333')
    save_panel(fig, name, folder=os.path.join(PANELS, 'Figure4')); plt.close(fig)

if __name__ == '__main__':
    rows = []
    for view, fn in VIEWS.items():
        folder = os.path.join(PANELS, 'Figure4', f'{view}_1021'); os.makedirs(folder, exist_ok=True)
        for r in U.itertuples():
            fig = new_fig(62, 66); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.15)[0]); out = fn(ax, r) or {}
            save_panel(fig, f"{r.key:02d}_{re.sub(r'[^A-Za-z0-9_]+', '_', r.taxon)}__{r.variable}", folder=folder); plt.close(fig)
            if view != 'origin': rows.append(dict(key=r.key, taxon=r.taxon, variable=r.variable, view=view, rho_delta_c=r.rho_delta_c, **out))
        for i in range(0, len(U), 15): sheet(view, U.iloc[i:i + 15], f'Fig4_alt_{view}_carriers_all_{i + 1}_{min(i + 15, len(U))}')
        sheet(view, U.set_index('key').loc[GALLERY_KEYS].reset_index(), f'Fig4_alt_{view}_gallery', ncol=5)
        print(view, 'done')
    T = pd.DataFrame(rows); write_table(T, '62_view_checks')
    chk = T[T.view == 'prank']; print('max |residual-rank r − Δρ|:', float(np.abs(chk.rho_check - chk.rho_delta_c).max()))
    print(T[T.view == 'theilsen'][['key', 'taxon', 'variable', 'theilsen_slope', 'theilsen_lo', 'theilsen_hi']].round(3).to_string(index=False))
