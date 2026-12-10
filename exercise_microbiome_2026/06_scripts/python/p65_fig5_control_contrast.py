"""p65_fig5_control_contrast.py — Figure 5 (PI 2026-10-21 16:00): the 30 Figure-4A key pairs re-examined against the controls.
No new screen: the pairs are the Fig. 4A key 1–30 (59_arrows_union keys 1–30).  Carriers only in each group (a woman undetected at both
visits is dropped from that group's statistics).  Statistics are computed the same way in exercisers (n ≤ 28) and controls (n ≤ 15):

  ρ        plain Spearman of ΔCLR and Δy (PI: no covariate adjustment here); the partial version (exercisers | age, BMI, arm; controls | age, BMI)
           is kept in the table for comparison with Fig. 4 (rho_*_partial).
  C_w      magnitude-weighted sign agreement with exact two-sided sign-flip P (meet-in-the-middle enumeration of all 2^n sign patterns).
  S        summary index = (ρ + C_w) / 2  (both in [−1, 1], same expected sign).
  contrast exercisers − controls: ρ by Fisher z; C_w and S by permutation of the group labels among the carriers (20,000 draws, two-sided).
  exercise-specific (flag): exercise statistic P < 0.05, control statistic of the opposite sign or |·| < 0.2, and contrast P < 0.05 (per index);
           'consistent' = flagged on all three indices.

Panels (03_figure_panels/Figure5/)
  Fig5_dumbbell_rho / _Cw / _S        30 pairs, control (open) → exercisers (filled), sorted by S_ex − S_ctrl; contrast P at the right
  Fig5_dumbbell_all3                  the three side by side (one figure, shared order)
  Fig5_regression_gallery10           Δ–Δ scatter with per-group least-squares lines, both groups, 1:1 box, the 10 Fig.-4 origin-gallery pairs
  Fig5_regression_sheet_1_15/_16_30   the same for all 30 (key order)
  regression_1021/NN_taxon__variable  single panels
Table: 05_output/65_fig5_control_contrast.tsv"""
import os, re, textwrap
from p00_setup import *
from p41_plot_helpers import *
import p41_concordance_v4 as C
import p45_pi_feedback_1019 as P
import p46_figure4_final as F
import p58_carriers_only_arrows as Q
from scipy import stats

F5 = os.path.join(PANELS, 'Figure5'); FR = os.path.join(F5, 'regression_1021'); os.makedirs(FR, exist_ok=True)
D = C.D; subj = D['subj']; IDS = list(subj.index); GRP = subj.Group.loc[IDS].values; EX = GRP != 'Control'; CO = ~EX
AGE = subj.Age.loc[IDS].values.astype(float); BMI = D['before'].BMI.loc[IDS].values.astype(float); ARM = (GRP == 'HIIT').astype(float)
U = pd.read_csv(f'{OUT}/59_arrows_union.tsv', sep='\t'); U = U[U.key <= 30].copy()
GALLERY10 = [2, 7, 9, 12, 5, 3, 4, 18, 14, 10]        # the 10 pairs of the Fig.-4 origin gallery (R. lactatiformans–insulin … B. longum–lymphocytes) + B. caccae–TNF-α
rng = np.random.default_rng(65); NPERM = 20000
f2 = lambda q: f'{q:+.2f}'.replace('-', '−') if np.isfinite(q) else 'NA'

# ------------------------------------------------------------------ data per pair, all 43 (NaN where undetected at both visits)
def pair_data(lv, t, v):
    x = F.clr_values(lv, t); dx = x.loc[['A' + i for i in IDS]].values - x.loc[['B' + i for i in IDS]].values
    cnt = D['counts'][lv]; ab = (cnt.loc[t, ['A' + i for i in IDS]].values == 0) & (cnt.loc[t, ['B' + i for i in IDS]].values == 0)
    dx = dx.astype(float); dx[ab] = np.nan; dy = D['delta'].loc[IDS, v].values.astype(float); return dx, dy

def cw_exact(dx, dy):
    s = np.sign(dx) * np.sign(dy); u = np.isfinite(dx) & np.isfinite(dy) & (s != 0)
    if u.sum() < 5: return np.nan, np.nan, int(u.sum()), 0
    w = np.sqrt(C.zscale(np.nan_to_num(dx)) * C.zscale(np.nan_to_num(dy)))[u]; su = s[u]; T = abs(float((su * w).sum())); n = len(w); h = n // 2
    a, b = Q.half_sums(w[:h]), np.sort(Q.half_sums(w[h:])); eps = 1e-9 * max(1.0, T)
    cnt = (len(b) - np.searchsorted(b, T - a - eps, 'left')).sum() + np.searchsorted(b, -T - a + eps, 'right').sum()
    return float((su * w).sum() / w.sum()), float(cnt) / 2.0 ** n, n, int((su > 0).sum())

def cw_only(dx, dy, zx, zy):
    s = np.sign(dx) * np.sign(dy); u = np.isfinite(dx) & np.isfinite(dy) & (s != 0)
    if u.sum() < 5: return np.nan
    w = np.sqrt(zx[u] * zy[u]); return float((s[u] * w).sum() / w.sum())

def spear(dx, dy):
    k = np.isfinite(dx) & np.isfinite(dy)
    if k.sum() < 6: return np.nan, np.nan, int(k.sum())
    r, p = stats.spearmanr(dx[k], dy[k]); return float(r), float(p), int(k.sum())

def partial(dx, dy, Z):
    k = np.isfinite(dx) & np.isfinite(dy); r, p, n = P.prho(np.where(k, dx, np.nan), dy, Z) if False else partial_spearman_block(np.where(k, dx, np.nan)[:, None], dy[:, None], Z)
    return float(r[0, 0]), float(p[0, 0]), int(n[0, 0])

def fisher_diff(r1, n1, r2, n2):
    if not (np.isfinite(r1) and np.isfinite(r2)) or n1 < 4 or n2 < 4: return np.nan
    z = (np.arctanh(np.clip(r1, -0.999, 0.999)) - np.arctanh(np.clip(r2, -0.999, 0.999))) / np.sqrt(1 / (n1 - 3) + 1 / (n2 - 3)); return float(2 * stats.norm.sf(abs(z)))

def contrast_perm(dx, dy, grp_ex):
    """permutation of the exercise/control labels among the carriers: two-sided P for C_w,ex − C_w,co and S_ex − S_co (S = (ρ + C_w)/2)."""
    k = np.isfinite(dx) & np.isfinite(dy); x, y, g = dx[k], dy[k], grp_ex[k]; zx, zy = C.zscale(x), C.zscale(y)        # one z-scaling over the carriers of both groups, kept fixed under permutation
    def st(gm):
        c1, c0 = cw_only(x[gm], y[gm], zx[gm], zy[gm]), cw_only(x[~gm], y[~gm], zx[~gm], zy[~gm])
        r1 = stats.spearmanr(x[gm], y[gm])[0] if gm.sum() >= 6 else np.nan; r0 = stats.spearmanr(x[~gm], y[~gm])[0] if (~gm).sum() >= 6 else np.nan
        return c1 - c0, (r1 + c1) / 2 - (r0 + c0) / 2
    d_obs = st(g); null = np.array([st(rng.permutation(g)) for _ in range(NPERM)])
    pc = (1 + np.sum(np.abs(null[:, 0]) >= abs(d_obs[0]) - 1e-12)) / (NPERM + 1) if np.isfinite(d_obs[0]) else np.nan
    ps = (1 + np.sum(np.abs(null[:, 1]) >= abs(d_obs[1]) - 1e-12)) / (NPERM + 1) if np.isfinite(d_obs[1]) else np.nan
    return d_obs[0], pc, d_obs[1], ps

def flags(stat_ex, p_ex, stat_co, p_diff):
    return bool(np.isfinite(stat_ex) and p_ex < 0.05 and (not np.isfinite(stat_co) or np.sign(stat_co) != np.sign(stat_ex) or abs(stat_co) < 0.2) and np.isfinite(p_diff) and p_diff < 0.05)

def pattern(T):
    return np.where(~np.isfinite(T.S_ctrl), 'too few carriers', np.where(T.S_ctrl.abs() < 0.2, 'absent', np.where(np.sign(T.S_ctrl) != np.sign(T.S_ex), 'opposite', 'same direction')))

def compute():
    rows = []
    for r in U.itertuples():
        dx, dy = pair_data(r.level, r.taxon, r.variable); e, c = dx.copy(), dx.copy(); e[CO] = np.nan; c[EX] = np.nan
        re_, pe, ne = spear(e, dy); rc, pc_, nc = spear(c, dy)
        rpe = partial(e, dy, np.column_stack([AGE, BMI, ARM])); rpc = partial(c, dy, np.column_stack([AGE, BMI]))
        cwe, pcwe, nue, same_e = cw_exact(e, dy); cwc, pcwc, nuc, same_c = cw_exact(c, dy)
        se, sc = (re_ + cwe) / 2, (rc + cwc) / 2
        dcw, p_dcw, ds, p_ds = contrast_perm(dx, dy, EX); p_dr = fisher_diff(re_, ne, rc, nc)
        rows.append(dict(key=r.key, level=r.level, taxon=r.taxon, variable=r.variable, label=LAB[r.variable],
                         n_ex=ne, rho_ex=re_, P_rho_ex=pe, n_ctrl=nc, rho_ctrl=rc, P_rho_ctrl=pc_, d_rho=re_ - rc if np.isfinite(rc) else np.nan, P_d_rho=p_dr,
                         rho_ex_partial=rpe[0], P_rho_ex_partial=rpe[1], rho_ctrl_partial=rpc[0], P_rho_ctrl_partial=rpc[1],
                         n_used_ex=nue, same_ex=same_e, Cw_ex=cwe, P_Cw_ex=pcwe, n_used_ctrl=nuc, same_ctrl=same_c, Cw_ctrl=cwc, P_Cw_ctrl=pcwc, d_Cw=dcw, P_d_Cw=p_dcw,
                         S_ex=se, S_ctrl=sc, d_S=ds, P_d_S=p_ds,
                         spec_rho=flags(re_, pe, rc, p_dr), spec_Cw=flags(cwe, pcwe, cwc, p_dcw), spec_S=flags(se, min(pe, pcwe), sc, p_ds)))
    T = pd.DataFrame(rows); T['spec_consistent'] = T.spec_rho & T.spec_Cw & T.spec_S
    T['ctrl_pattern'] = pattern(T)
    write_table(T.sort_values('d_S', key=lambda s: -s.abs()), '65_fig5_control_contrast'); return T

# ------------------------------------------------------------------ dumbbells
CEX_POS, CEX_NEG, CCO = '#1A7A4C', '#C8382C', '#9A9A9A'
def ctrl_sig(r, tag):
    """control estimate significant within the controls (P < 0.05): ρ → P_rho_ctrl, C_w → P_Cw_ctrl, S → either of the two (as for the exercisers' S)."""
    ps = {'rho': [r.P_rho_ctrl], 'Cw': [r.P_Cw_ctrl], 'S': [r.P_rho_ctrl, r.P_Cw_ctrl]}[tag]
    return any(np.isfinite(x) and x < 0.05 for x in ps)
def dumbbell(ax, T, col_ex, col_co, col_p, xlabel, fs=5.4, show_names=True, order=None, tag='S'):
    T = T.set_index('key').loc[order].reset_index() if order is not None else T
    n = len(T); y = np.arange(n)[::-1]
    ax.axvline(0, color='#CCCCCC', lw=0.6, zorder=0)
    for yi, r in zip(y, T.itertuples()):
        e, c = getattr(r, col_ex), getattr(r, col_co); colr = CEX_POS if e > 0 else CEX_NEG
        if np.isfinite(c): ax.plot([c, e], [yi, yi], color=colr, lw=1.0, alpha=0.55, zorder=1, solid_capstyle='round'); ax.scatter([c], [yi], s=14, facecolor=(CCO if ctrl_sig(r, tag) else 'white'), edgecolor=CCO, lw=0.9, zorder=3)
        ax.scatter([e], [yi], s=16, facecolor=colr, edgecolor=colr, lw=0.5, zorder=4)
        p = getattr(r, col_p); txt = ('***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else '') if np.isfinite(p) else 'n/a'
        ax.text(1.04, yi, txt, fontsize=fs, va='center', ha='left', color='#333333', clip_on=False)
    ax.set_xlim(-1, 1); ax.set_ylim(-0.7, n - 0.3); ax.set_yticks(y)
    if show_names:
        ax.set_yticklabels([]); ax.tick_params(axis='y', length=0)
        for yi, r in zip(y, T.itertuples()):
            rich_text(ax, -0.02, yi, [(f'{r.key}  ', False)] + taxon_runs(F.display_name(r.taxon)) + [(f' – {r.label}', False)], ha='right', va='center', fontsize=fs - 0.3,
                      transform=matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData))
    else: ax.set_yticklabels([str(k) for k in T.key], fontsize=fs - 0.6); ax.tick_params(axis='y', length=0, pad=1)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.tick_params(axis='x', labelsize=fs - 0.2, length=2, pad=1); ax.set_xlabel(xlabel, fontsize=fs + 0.6, labelpad=2)
    for s in ['top', 'right', 'left']: ax.spines[s].set_visible(False)

def legend_dumbbell(ax, fs=5.0):
    h = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='white', mec=CCO, mew=0.9, ms=4, label='controls, P ≥ 0.05'),
         matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=CCO, mec=CCO, mew=0.9, ms=4, label='controls, P < 0.05'),
         matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=CEX_POS, mec=CEX_POS, ms=4, label='exercisers, positive'),
         matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=CEX_NEG, mec=CEX_NEG, ms=4, label='exercisers, negative')]
    ax.legend(handles=h, loc='upper left', bbox_to_anchor=(0.0, -0.12), ncol=2, fontsize=fs, frameon=False, handletextpad=0.3, borderaxespad=0.0, labelspacing=0.4, handlelength=1.0, columnspacing=1.0)

def fig_dumbbells(T):
    # pairs whose control estimate cannot be computed (fewer than 6 control carriers: keys 3, 27, 28, 29) are left out (PI 2026-10-22)
    T = T[np.isfinite(T.rho_ctrl) & np.isfinite(T.Cw_ctrl)].copy()
    specs = [('rho_ex', 'rho_ctrl', 'P_d_rho', 'Δ–Δ Spearman ρ', 'rho'), ('Cw_ex', 'Cw_ctrl', 'P_d_Cw', 'C{s:w}', 'Cw'), ('S_ex', 'S_ctrl', 'P_d_S', 'S = (ρ + C{s:w}) / 2', 'S')]
    note = 'sorted by the exercisers\' value (largest positive at the top); open = controls P ≥ 0.05, grey = controls P < 0.05 within the controls; filled colour = exercisers (carriers only); stars = exercisers vs controls (ρ: Fisher z; C_w and S: permutation of the group labels)  * < 0.05  ** < 0.01  *** < 0.001;  4 pairs with < 6 control carriers omitted'
    for ce, cc, cp, xl, tag in specs:
        order = list(T.sort_values(ce, ascending=False).key)
        fig = new_fig(92, 116); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.5, right=0.93, top=0.97, bottom=0.2)[0])
        dumbbell(ax, T, ce, cc, cp, '', order=order, tag=tag); mrt(ax, 0.5, -0.07, xl, 6.0, ha='center', va='top', transform=ax.transAxes)
        legend_dumbbell(ax)
        fig.text(0.02, 0.005, '\n'.join(textwrap.wrap(note, 150)), fontsize=4.2, ha='left', va='bottom', color='#444444')
        save_panel(fig, f'Fig5_dumbbell_{tag}', folder=F5); plt.close(fig)
    order = list(T.sort_values('S_ex', ascending=False).key)
    fig = new_fig(180, 116); gs = fig.add_gridspec(1, 3, left=0.27, right=0.965, top=0.97, bottom=0.17, wspace=0.42, width_ratios=[1, 1, 1])
    for i, (ce, cc, cp, xl, tag) in enumerate(specs):
        ax = fig.add_subplot(gs[i]); dumbbell(ax, T, ce, cc, cp, '', show_names=(i == 0), order=order, tag=tag); mrt(ax, 0.5, -0.06, xl, 6.0, ha='center', va='top', transform=ax.transAxes)
        if i == 2: legend_dumbbell(ax)
    fig.text(0.27, 0.005, '\n'.join(textwrap.wrap('pairs = Fig. 4A key 1–30, ' + note.replace("the exercisers' value", "the exercisers' S"), 190)), fontsize=4.6, ha='left', va='bottom', color='#444444')
    save_panel(fig, 'Fig5_dumbbell_all3', folder=F5); plt.close(fig)

# ------------------------------------------------------------------ regression panels (both groups, no origin centring)
def reg_panel(ax, r, fs_title=5.6, fs_axis=7.0, fs_tick=5.6):
    dx, dy = pair_data(r.level, r.taxon, r.variable); ok = np.isfinite(dx) & np.isfinite(dy)
    ax.axhline(0, color='#DDDDDD', lw=0.5, zorder=0.3); ax.axvline(0, color='#DDDDDD', lw=0.5, zorder=0.3)
    for g, fc, ec, z in [('Control', 'white', '#777777', 2), ('MICT', COL['MICT'], COL['MICT'], 3), ('HIIT', COL['HIIT'], COL['HIIT'], 3)]:
        k = (GRP == g) & ok; ax.scatter(dx[k], dy[k], s=12, facecolor=fc, edgecolor=ec, lw=0.7, zorder=z)
    for sel, col, ls in [(EX & ok, '#333333', '-'), (CO & ok, '#777777', (0, (2, 1.5)))]:
        if sel.sum() >= 5:
            b1, b0 = np.polyfit(dx[sel], dy[sel], 1); xs = np.array([dx[sel].min(), dx[sel].max()]); ax.plot(xs, b0 + b1 * xs, color=col, lw=0.9, ls=ls, zorder=2.5)
    title_lines(ax, [f'exercisers ρ {f2(r.rho_ex)}, {Q.pfx(r.P_rho_ex)}  ({{i:n}} = {int(r.n_ex)})', f'controls ρ {f2(r.rho_ctrl)}, {Q.pfx(r.P_rho_ctrl) if np.isfinite(r.P_rho_ctrl) else "n/a"}  ({{i:n}} = {int(r.n_ctrl)})',
                     f'difference {Q.pfx(r.P_d_rho) if np.isfinite(r.P_d_rho) else "n/a"}'], fs_title, gap=1.18)
    xs_ = taxon_mrt(F.display_name(r.taxon), ' (ΔCLR)'); fx = fs_axis; _, Wx = mrt(ax, 0, 0, xs_, fx, measure=True); aw = ax.get_position().width * ax.figure.get_figwidth() * 72
    if Wx > 1.25 * aw: fx = max(5.0, fx * 1.25 * aw / Wx)
    mrt(ax, 0.5, 0, xs_, fx, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=ax.figure, x=0, y=-(fs_tick + 4.5), units='points'))
    lab_ = LAB[r.variable]; u_ = str(UNIT.get(r.variable, '')); ax.set_ylabel('Δ ' + (lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})'), fontsize=fs_axis, labelpad=1.5)
    ax.tick_params(labelsize=fs_tick, length=2, pad=1.2); ax.set_box_aspect(1)

def reg_legend(ax, fs=5.6):
    ax.axis('off')
    h = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=COL[g], mec=COL[g], ms=4, label=g) for g in ['MICT', 'HIIT']]
    h += [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='white', mec='#777777', ms=4, label='control'), matplotlib.lines.Line2D([], [], color='#333333', lw=0.9, label='least squares, exercisers'),
          matplotlib.lines.Line2D([], [], color='#777777', lw=0.9, ls=(0, (2, 1.5)), label='least squares, controls')]
    ax.legend(handles=h, loc='upper left', fontsize=fs, frameon=False, handlelength=1.6, labelspacing=0.6, borderaxespad=0)
    ax.text(0, 0.0, 'one point = one woman; 12-week change in the taxon (ΔCLR, carriers only)\nagainst the change in the marker; ρ = Spearman within each group;\ndifference: Fisher z of the two ρ', fontsize=fs - 0.6, transform=ax.transAxes, va='bottom', color='#444444')

def fig_regressions(T):
    Ti = T.set_index('key')
    for r in T.itertuples():
        fig = new_fig(62, 68); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.8, bottom=0.15)[0]); reg_panel(ax, r)
        save_panel(fig, f"{r.key:02d}_{re.sub(r'[^A-Za-z0-9_]+', '_', r.taxon)}__{r.variable}", folder=FR); plt.close(fig)
    fig = new_fig(180, 92); gs = fig.add_gridspec(2, 5, left=0.06, right=0.99, top=0.88, bottom=0.12, wspace=0.6, hspace=0.95)
    for i, k in enumerate(GALLERY10):
        ax = fig.add_subplot(gs[i // 5, i % 5]); r = Ti.loc[k]; r = r.copy(); r['key'] = k; reg_panel(ax, r, fs_title=5.2, fs_axis=6.4, fs_tick=5.2); ax.text(-0.35, 1.3, str(k), transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
    fig.text(0.06, 0.012, 'Δ–Δ scatter of the Fig. 4 gallery pairs (numbers = Fig. 4A key): orange MICT, purple HIIT, open grey controls; solid / dashed = least squares in exercisers / controls; '
             'ρ = Spearman within each group (carriers only); difference = Fisher z of the two ρ.', fontsize=5.0, color='#444444')
    save_panel(fig, 'Fig5_regression_gallery10', folder=F5); plt.close(fig)
    for lo in (1, 16):
        sub = T[(T.key >= lo) & (T.key <= lo + 14)]; fig = new_fig(215, 158); gs = fig.add_gridspec(3, 5, left=0.05, right=0.99, top=0.94, bottom=0.08, wspace=0.6, hspace=0.85)
        for i, r in enumerate(sub.itertuples()):
            ax = fig.add_subplot(gs[i // 5, i % 5]); reg_panel(ax, r, fs_title=5.0, fs_axis=6.2, fs_tick=5.0); ax.text(-0.35, 1.3, str(r.key), transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
        fig.text(0.05, 0.01, 'orange MICT, purple HIIT, open grey controls; solid / dashed = least squares in exercisers / controls; ρ = Spearman within each group (carriers only); difference = Fisher z.', fontsize=5.0, color='#444444')
        save_panel(fig, f'Fig5_regression_sheet_{lo}_{lo + 14}', folder=F5); plt.close(fig)

if __name__ == '__main__':
    import sys
    if '--figs' in sys.argv: T = pd.read_csv(f'{OUT}/65_fig5_control_contrast.tsv', sep='\t').sort_values('key').reset_index(drop=True); T['ctrl_pattern'] = pattern(T); write_table(T.sort_values('d_S', key=lambda s: -s.abs()), '65_fig5_control_contrast')
    else: T = compute()
    fig_dumbbells(T); fig_regressions(T)
    cols = ['key', 'taxon', 'variable', 'n_ex', 'rho_ex', 'P_rho_ex', 'n_ctrl', 'rho_ctrl', 'P_d_rho', 'Cw_ex', 'Cw_ctrl', 'P_d_Cw', 'S_ex', 'S_ctrl', 'd_S', 'P_d_S', 'ctrl_pattern', 'spec_rho', 'spec_Cw', 'spec_S', 'spec_consistent']
    print(T.sort_values('d_S', key=lambda s: -s.abs())[cols].round(3).to_string(index=False)); print('done')
