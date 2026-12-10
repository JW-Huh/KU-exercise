"""p64_kleb_copro_insulin.py — PI 2026-10-21 14:32: Klebsiella_724518 and Coprobacillus cateniformis (genus Coprobacillus has identical
carriage) and insulin.  Carriage = detected at baseline (rarefied counts, as p60/p63).

  1. Baseline insulin, carrier vs non-carrier — all 43 women (baseline precedes randomisation); arm colours incl. controls.
  2. Δ insulin, carrier vs non-carrier — exercisers, with the controls drawn alongside as reference.
     Statistics: Mann–Whitney; exercisers' OLS Δ ~ carrier + baseline insulin + baseline BMI (Coprobacillus carriers start higher, so the
     unadjusted contrast is partly regression to the mean).
  3. Both taxa together, exercisers: 4 groups (neither / Klebsiella only / Coprobacillus only / both), 3 groups (0 / 1 / 2 carried),
     2 groups (neither vs at least one).  Kruskal–Wallis (4, 3 groups), Mann–Whitney (2 groups and each group vs neither), trend:
     OLS Δ ~ number carried + baseline insulin + BMI.
  Origin-centred scatter: x = change in the number of the two taxa detected (week 12 − baseline; −2 … +2, jittered), y = Δ insulin;
     arrows from (0, 0), same / opposite quadrants shaded; point colour = arm, marker = baseline group.  Plus the carriers-only
     origin-centred arrows (ΔCLR vs Δ insulin) of each taxon with C_w (exact sign-flip) and Δρ (partial Spearman | age, BMI, arm).
Outputs: 03_figure_panels/SuppFigure_Fig4/kleb_copro_1021/*; 05_output/64_kleb_copro_insulin.tsv."""
import os
from p00_setup import *
from p41_plot_helpers import *
import p41_concordance_v4 as C
import p45_pi_feedback_1019 as P
import p46_figure4_final as F
import p58_carriers_only_arrows as Q
import p62_origin_and_rank_views as V
from scipy import stats

D = C.D; IDS = P.IDS; subj = P.subj; GRP = subj.Group.values; EX = np.isin(GRP, ['MICT', 'HIIT'])
FO = os.path.join(PANELS, 'SuppFigure_Fig4', 'kleb_copro_1021'); os.makedirs(FO, exist_ok=True)
TAXA = {'K': ('Genus', 'Klebsiella_724518', 'Klebsiella'), 'C': ('Species', 'Coprobacillus cateniformis', 'Coprobacillus cateniformis')}
VAR = 'Insulin'
DET = {k: P.detection(lv, t) for k, (lv, t, _) in TAXA.items()}                 # (baseline, week 12) detection, all 43
KB, KA = DET['K']; CB, CA = DET['C']
YB = D['before'].loc[IDS, VAR].values.astype(float); DY = D['delta'].loc[IDS, VAR].values.astype(float); BMI = P.bmi_all
ARMCOL = {'Control': COL['Control'], 'MICT': COL['MICT'], 'HIIT': COL['HIIT']}
ROWS = []
def rec(**kw): ROWS.append(kw)
f2 = lambda q: f'{q:+.2f}'.replace('-', '−')

def ols_term(y, X, j=1):
    k = np.isfinite(y) & np.isfinite(X).all(1); be, se, pv, df = ols(y[k], X[k]); return be[j], pv[j], int(k.sum())

# ------------------------------------------------------------------ generic raincloud
def raincloud(ax, groups, y, title, ylabel, fs=5.8, fs_axis=7.0, fs_tick=5.6, legend_arms=('MICT', 'HIIT'), footnote=None, gap_after=None):
    """groups: list of (label, mask, colour). Dots coloured by arm. gap_after: index after which a wider gap is left (exercise | control)."""
    ax.axhline(0, color='#D0D0D0', lw=0.5, zorder=0) if np.nanmin(y) < 0 < np.nanmax(y) else None
    xs_pos = []; x = 0.0
    for i, (lab, m, col) in enumerate(groups):
        xs_pos.append(x); x += 1.0 + (0.45 if gap_after is not None and i == gap_after else 0)
    for (lab, m, col), xi in zip(groups, xs_pos):
        mm = m & np.isfinite(y); d = y[mm]; n = len(d)
        if n >= 4:
            kde = stats.gaussian_kde(d); kde.set_bandwidth(kde.factor * 1.15); yy = np.linspace(d.min(), d.max(), 200); dens = kde(yy); dens = dens / dens.max() * 0.30
            ax.fill_betweenx(yy, xi + 0.07, xi + 0.07 + dens, color=col, alpha=0.32, lw=0); ax.plot(xi + 0.07 + dens, yy, color=col, lw=0.6)
        if n >= 3:
            q1, med, q3 = np.percentile(d, [25, 50, 75]); iqr = q3 - q1; lo = d[d >= q1 - 1.5 * iqr].min(); hi = d[d <= q3 + 1.5 * iqr].max()
            ax.add_patch(matplotlib.patches.Rectangle((xi - 0.035, q1), 0.07, q3 - q1, facecolor='white', edgecolor=col, lw=0.8, zorder=4))
            ax.plot([xi, xi], [lo, q1], color=col, lw=0.7, zorder=3); ax.plot([xi, xi], [q3, hi], color=col, lw=0.7, zorder=3); ax.plot([xi - 0.035, xi + 0.035], [med, med], color=col, lw=1.3, zorder=5)
        elif n > 0:
            ax.plot([xi - 0.06, xi + 0.06], [np.median(d)] * 2, color=col, lw=1.3, zorder=5)
        jx = xi - 0.24 + np.random.default_rng(int(xi * 10) + 3).uniform(-0.08, 0.08, n)
        for arm in ['Control', 'MICT', 'HIIT']:
            k = GRP[mm] == arm
            if k.any(): ax.scatter(jx[k], d[k], s=9, facecolor=ARMCOL[arm], edgecolor='none', alpha=0.9, zorder=3)
        mrt(ax, xi, 1.0, f'{{i:n}} = {n}', fs_tick - 0.6, ha='center', va='bottom', color='#555555', transform=matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes))
    ax.set_xlim(-0.55, xs_pos[-1] + 0.6); ax.set_xticks(xs_pos); ax.set_xticklabels([g[0] for g in groups], fontsize=fs_tick)
    for t_, g in zip(ax.get_xticklabels(), groups): t_.set_color(g[2])
    ax.tick_params(axis='x', length=0, pad=2.5); ax.tick_params(axis='y', labelsize=fs_tick, length=2, pad=1.2); ax.set_ylabel(ylabel, fontsize=fs_axis, labelpad=1.5)
    title_lines(ax, title, fs, pad=11)
    h = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=ARMCOL[a], mec='none', ms=3.6, label=a) for a in legend_arms]
    ax.legend(handles=h, loc='best', fontsize=fs_tick - 0.4, frameon=True, framealpha=0.85, edgecolor='none', handletextpad=0.2, borderpad=0.3, labelspacing=0.25, handlelength=0.8)
    if footnote: ax.text(0.5, -0.30, footnote, ha='center', va='top', fontsize=fs_tick - 1.0, color='#666666', transform=ax.transAxes)
    return xs_pos

NC, CC = '#8E8E8E', '#B5522F'          # non-carrier / carrier
YLAB_B, YLAB_D = 'Insulin at baseline (µU/mL)', 'Δ Insulin (µU/mL)'

def save1(fig, name): save_panel(fig, name, folder=FO); plt.close(fig)

# ------------------------------------------------------------------ 1 & 2. per taxon
for key, (lv, t, disp) in TAXA.items():
    car = DET[key][0]; short = 'Klebsiella' if key == 'K' else 'Coprobacillus'
    # 1. baseline, all 43
    a, b = YB[car], YB[~car]; p1 = stats.mannwhitneyu(a, b)[1]
    pe = stats.mannwhitneyu(YB[car & EX], YB[~car & EX])[1]
    rec(taxon=t, analysis='baseline insulin, all 43', n_carrier=len(a), n_non=len(b), median_carrier=np.median(a), median_non=np.median(b), P=p1, note=f'exercisers only P = {pe:.3f}')
    fig = new_fig(48, 66); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.3, right=0.97, top=0.78, bottom=0.17)[0])
    raincloud(ax, [('Non-carrier', ~car, NC), ('Carrier', car, CC)], YB,
              [taxon_mrt(disp, ' at baseline — all 43'), f'carrier vs non-carrier: {Q.pfx(p1)}'], YLAB_B, legend_arms=('Control', 'MICT', 'HIIT'),
              footnote=f'exercisers only: {Q.pfx(pe).replace("{i:P}", "P")}')
    save1(fig, f'{short}_1_baseline_insulin_carrier')
    # 2. delta, exercisers + controls
    pm = stats.mannwhitneyu(DY[car & EX], DY[~car & EX])[1]; pc = stats.mannwhitneyu(DY[car & ~EX], DY[~car & ~EX])[1] if (car & ~EX).sum() >= 3 else np.nan
    Xe = np.column_stack([np.ones(EX.sum()), car[EX].astype(float), YB[EX], BMI[EX]]); be, pb, nb = ols_term(DY[EX], Xe)
    rec(taxon=t, analysis='delta insulin, exercisers', n_carrier=int((car & EX).sum()), n_non=int((~car & EX).sum()), median_carrier=np.median(DY[car & EX]), median_non=np.median(DY[~car & EX]),
        P=pm, beta_adj=be, P_adj=pb, note='OLS Δ ~ carrier + baseline insulin + BMI (exercisers)')
    rec(taxon=t, analysis='delta insulin, controls', n_carrier=int((car & ~EX).sum()), n_non=int((~car & ~EX).sum()), median_carrier=np.median(DY[car & ~EX]), median_non=np.median(DY[~car & ~EX]), P=pc)
    fig = new_fig(62, 72); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.72, bottom=0.2)[0])
    pos = raincloud(ax, [('Non-\ncarrier', ~car & EX, NC), ('Carrier', car & EX, CC), ('Non-\ncarrier', ~car & ~EX, '#BDBDBD'), ('Carrier', car & ~EX, '#D9A48F')], DY,
                    [taxon_mrt(disp, ' carriage at baseline'), f'exercisers: {Q.pfx(pm)}', f'adj. baseline insulin, BMI: β {f2(be)}, {Q.pfx(pb)}',
                     'controls: ' + (Q.pfx(pc) if np.isfinite(pc) else f'{int((car & ~EX).sum())} carriers, not tested')], YLAB_D,
                    legend_arms=('Control', 'MICT', 'HIIT'), gap_after=1, fs=5.4)
    for xm, lab in [((pos[0] + pos[1]) / 2, 'Exercise (MICT + HIIT)'), ((pos[2] + pos[3]) / 2, 'Control')]:
        ax.text(xm, 0, lab, ha='center', va='top', fontsize=6.0, transform=matplotlib.transforms.offset_copy(matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes), fig=fig, y=-25, units='points'))
    ax.axvline((pos[1] + pos[2]) / 2, color='#DDDDDD', lw=0.6, ls=(0, (2, 2)), zorder=0)
    save1(fig, f'{short}_2_delta_insulin_carrier')
    fig = new_fig(42, 70); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.3, right=0.97, top=0.72, bottom=0.17)[0])      # exercisers only
    raincloud(ax, [('Non-\ncarrier', ~car & EX, NC), ('Carrier', car & EX, CC)], DY,
              [taxon_mrt(disp.split(' ')[0], ' — exercisers'), f'carrier vs non-carrier: {Q.pfx(pm)}', 'adj. baseline insulin, BMI:', f'β {f2(be)}, {Q.pfx(pb)}'], YLAB_D, fs=5.4)
    save1(fig, f'{short}_2_delta_insulin_carrier_exercisers')

# ------------------------------------------------------------------ 3. both taxa
G4 = [('Neither', ~KB & ~CB, '#8E8E8E'), ('Klebsiella\nonly', KB & ~CB, '#C2703D'), ('Coprobacillus\nonly', ~KB & CB, '#2A9D8F'), ('Both', KB & CB, '#7B3F8C')]
NCAR = KB.astype(int) + CB.astype(int)
G3 = [('Neither', NCAR == 0, '#8E8E8E'), ('One', NCAR == 1, '#4F86B8'), ('Both', NCAR == 2, '#7B3F8C')]
G2 = [('Neither', NCAR == 0, '#8E8E8E'), ('At least\none', NCAR >= 1, '#4F86B8')]
Xt = np.column_stack([np.ones(EX.sum()), NCAR[EX].astype(float), YB[EX], BMI[EX]]); bt, pt, nt = ols_term(DY[EX], Xt)
rho_t, p_rho = stats.spearmanr(NCAR[EX], DY[EX])
for nm, G in [('4 groups', G4), ('3 groups', G3), ('2 groups', G2)]:
    groups = [(lab, m & EX, col) for lab, m, col in G]
    data = [DY[m] for _, m, _ in groups]
    if len(groups) > 2: pk = stats.kruskal(*data)[1]; head = f'Kruskal–Wallis {Q.pfx(pk)}'
    else: pk = stats.mannwhitneyu(*data)[1]; head = f'at least one vs neither: {Q.pfx(pk)}'
    vs = [f"{lab.replace(chr(10), ' ')} {Q.pfx(stats.mannwhitneyu(DY[m], data[0])[1])}" for lab, m, _ in groups[1:]] if len(groups) > 2 else []
    for (lab, m, _), d in zip(groups, data):
        rec(taxon='Klebsiella + Coprobacillus', analysis=f'delta insulin, exercisers, {nm}', group=lab.replace('\n', ' '), n_carrier=len(d), median_carrier=np.median(d),
            P=(stats.mannwhitneyu(d, data[0])[1] if lab != 'Neither' else np.nan), P_global=pk)
    extra = []
    if nm == '3 groups':
        p_ob = stats.mannwhitneyu(data[1], data[2])[1]; extra = [f'One vs Both: {Q.pfx(p_ob)}']
        rec(taxon='Klebsiella + Coprobacillus', analysis='delta insulin, exercisers, 3 groups', group='One vs Both', n_carrier=len(data[2]), P=p_ob)
    head = head.replace('at least one vs neither', '≥ 1 vs neither')
    lines = ['{i:Klebsiella} / {i:Coprobacillus} at baseline', 'exercisers', head] + (['vs neither: ' + ';  '.join(vs)] if vs else []) + extra + \
            ['trend, adj. baseline insulin, BMI:', f'β {f2(bt)} per taxon, {Q.pfx(pt)}']
    w = 24 + 12 * len(groups) if len(groups) <= 3 else 34 + 15 * len(groups)
    fig = new_fig(w, 78); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=12 / w + 0.04, right=0.97, top=0.66, bottom=0.15)[0])
    raincloud(ax, groups, DY, lines, YLAB_D, fs=5.2)
    save1(fig, f'KlebCopro_3_delta_insulin_{nm.replace(" ", "")}')
rec(taxon='Klebsiella + Coprobacillus', analysis='trend: Δ insulin ~ number carried + baseline insulin + BMI (exercisers)', beta_adj=bt, P_adj=pt, n_carrier=nt, note=f'Spearman ρ {rho_t:.2f}, P {p_rho:.3f}')

# ------------------------------------------------------------------ origin-centred scatter: Δ number detected vs Δ insulin
DN = (KA.astype(int) + CA.astype(int)) - NCAR
MARK = {0: 'o', 1: 's', 2: 'D'}
def origin_count(ax, fs=5.8, fs_axis=7.0, fs_tick=5.6, record=True):
    never = ~KB & ~KA & ~CB & ~CA                                                         # neither taxon at either visit: Δ = 0 by construction, not drawn
    m = EX & np.isfinite(DY) & ~never; x = DN[m] + np.random.default_rng(5).uniform(-0.18, 0.18, m.sum()); y = DY[m]; g = GRP[m]; nc = NCAR[m]
    mx, my = 2.5, 1.1 * np.abs(y).max(); ax.set_xlim(-mx, mx); ax.set_ylim(-my, my)
    for (x0, y0), col in [((0, 0), V.SAME_BG), ((-mx, -my), V.SAME_BG), ((-mx, 0), V.OPP_BG), ((0, -my), V.OPP_BG)]:
        ax.add_patch(matplotlib.patches.Rectangle((x0, y0), mx, my, facecolor=col, edgecolor='none', zorder=0))
    ax.axhline(0, color='#9A9A9A', lw=0.5, zorder=0.5); ax.axvline(0, color='#9A9A9A', lw=0.5, zorder=0.5)
    for i in range(len(y)):
        s_ = np.sign(DN[m][i]) * np.sign(y[i]); col = P.SAMECOL if s_ > 0 else P.OPPCOL if s_ < 0 else P.GREYC
        ax.annotate('', xy=(x[i], y[i]), xytext=(0, 0), arrowprops=dict(arrowstyle='-|>,head_width=0.16,head_length=0.32', lw=0.75 if s_ != 0 else 0.5, color=col, shrinkA=0, shrinkB=2.2), zorder=2)
    for k_ in [0, 1, 2]:
        for arm in ['MICT', 'HIIT']:
            kk = (nc == k_) & (g == arm); ax.scatter(x[kk], y[kk], s=13, marker=MARK[k_], facecolor=COL[arm], edgecolor='white', lw=0.3, zorder=4)
    ax.set_xticks([-2, -1, 0, 1, 2]); ax.tick_params(labelsize=fs_tick, length=2, pad=1.2)
    ax.set_xlabel('Δ number of the two taxa detected\n(week 12 − baseline; $\\it{Klebsiella}$, $\\it{Coprobacillus}$)', fontsize=fs_axis * 0.85, labelpad=1.5)
    ax.set_ylabel(YLAB_D, fontsize=fs_axis, labelpad=1.5); ax.set_box_aspect(1)
    lost = DN[m] < 0; same_n = int(((DN[m] < 0) & (y < 0)).sum()); rho, pr = stats.spearmanr(DN[m], y)
    title_lines(ax, ['exercisers carrying ≥ 1 of the two taxa at either visit', f'lost ≥ 1 taxon: insulin fell in {same_n}/{int(lost.sum())}',
                     f'Spearman ρ {f2(rho)}, {Q.pfx(pr)}  ({{i:n}} = {int(m.sum())})'], fs)
    h1 = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=COL[a], mec='none', ms=4, label=a) for a in ['MICT', 'HIIT']]
    l1 = ax.legend(handles=h1, loc='upper right', fontsize=fs_tick - 0.4, frameon=False, handletextpad=0.1, borderpad=0.4, labelspacing=0.35, handlelength=1.0)
    ax.add_artist(l1)
    h2 = [matplotlib.lines.Line2D([], [], marker=MARK[k_], ls='none', mfc='white', mec='#444444', mew=0.7, ms=4, label=str(k_)) for k_ in [0, 1, 2] if (nc == k_).any()]
    ax.legend(handles=h2, loc='lower right', title='taxa carried at baseline', title_fontsize=fs_tick - 0.8, fontsize=fs_tick - 0.4, ncol=len(h2), frameon=False,
              handletextpad=0.1, columnspacing=0.9, borderpad=0.4, handlelength=1.0)
    if record: rec(taxon='Klebsiella + Coprobacillus', analysis='origin: Δ number detected vs Δ insulin (exercisers)', n_carrier=int(m.sum()), P=pr, note=f'Spearman ρ {rho:.2f}; lost≥1 & insulin fell {same_n}/{int(lost.sum())}')
fig = new_fig(66, 72); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.18, right=0.97, top=0.82, bottom=0.18)[0]); origin_count(ax); save1(fig, 'KlebCopro_3_origin_count_vs_delta_insulin')

# carriers-only origin arrows of each taxon (ΔCLR vs Δ insulin)
class Row: pass
def carriers_row(lv, t):
    W = list(P.W); dx = F.tdelta(lv, t).astype(float); dy = D['delta'].loc[W, VAR].values.astype(float)
    cnt = D['counts'][lv]; ab = (cnt.loc[t, ['A' + i for i in W]].values == 0) & (cnt.loc[t, ['B' + i for i in W]].values == 0)
    s = np.sign(dx) * np.sign(dy); u = np.isfinite(dy) & ~ab & (s != 0); w = np.sqrt(C.zscale(np.where(ab, 0, dx)) * C.zscale(dy))
    ws, su = w[u], s[u]; Tobs = abs(float((su * ws).sum())); n = len(ws); h = n // 2
    a_, b_ = Q.half_sums(ws[:h]), np.sort(Q.half_sums(ws[h:])); eps = 1e-9 * max(1.0, Tobs)
    cnt_ = (len(b_) - np.searchsorted(b_, Tobs - a_ - eps, 'left')).sum() + np.searchsorted(b_, -Tobs - a_ + eps, 'right').sum()
    dxn = dx.copy(); dxn[ab] = np.nan; r_, p_, nn = P.prho(dxn, dy, Q.Z)
    R = Row(); R.level, R.taxon, R.variable = lv, t, VAR; R.C_w = float((su * ws).sum() / ws.sum()); R.n_used = n; R.n_same = int((su > 0).sum())
    R.P_exact = float(cnt_) / 2.0 ** n; R.rho_delta_c, R.P_delta_c, R.n_delta_c = r_, p_, nn; return R
for key, (lv, t, disp) in TAXA.items():
    r = carriers_row(lv, t); short = 'Klebsiella' if key == 'K' else 'Coprobacillus'
    fig = new_fig(62, 66); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.15)[0]); V.origin_panel(ax, r); save1(fig, f'{short}_origin_carriers_only')
    rec(taxon=t, analysis='carriers-only ΔCLR vs Δ insulin (exercisers)', n_carrier=r.n_delta_c, P=r.P_exact, beta_adj=r.C_w, note=f'C_w {r.C_w:.2f} (P {r.P_exact:.3f}); Δρ {r.rho_delta_c:.2f} (P {r.P_delta_c:.3f})')

# ------------------------------------------------------------------ overview sheet
fig = new_fig(250, 150); gs = fig.add_gridspec(2, 5, left=0.04, right=0.995, top=0.90, bottom=0.12, wspace=0.55, hspace=0.95, width_ratios=[0.8, 1.25, 1.0, 1.0, 1.0])
for i, (key, (lv, t, disp)) in enumerate(TAXA.items()):
    car = DET[key][0]; short = 'Klebsiella' if key == 'K' else 'Coprobacillus'
    ax = fig.add_subplot(gs[i, 0]); raincloud(ax, [('Non-\ncarrier', ~car, NC), ('Carrier', car, CC)], YB, [taxon_mrt(disp.split(' ')[0], ''), f'baseline, all 43: {Q.pfx(stats.mannwhitneyu(YB[car], YB[~car])[1])}'], YLAB_B, fs=5.0, fs_axis=6.0, fs_tick=5.0, legend_arms=('Control', 'MICT', 'HIIT'))
    ax = fig.add_subplot(gs[i, 1]); pm = stats.mannwhitneyu(DY[car & EX], DY[~car & EX])[1]
    raincloud(ax, [('Non-\ncarrier', ~car & EX, NC), ('Carrier', car & EX, CC), ('Non-\ncarrier', ~car & ~EX, '#BDBDBD'), ('Carrier', car & ~EX, '#D9A48F')], DY,
              [f'Δ insulin: exercisers {Q.pfx(pm)}', '(right: controls)'], YLAB_D, fs=5.0, fs_axis=6.0, fs_tick=5.0, legend_arms=('Control', 'MICT', 'HIIT'), gap_after=1)
    ax = fig.add_subplot(gs[i, 2]); V.origin_panel(ax, carriers_row(lv, t), fs_title=5.0, fs_axis=6.0, fs_tick=5.0)
ax = fig.add_subplot(gs[0, 3:5]); raincloud(ax, [(lab, m & EX, col) for lab, m, col in G4], DY, ['Both taxa, exercisers', f'Kruskal–Wallis {Q.pfx(stats.kruskal(*[DY[m & EX] for _, m, _ in G4])[1])}'], YLAB_D, fs=5.0, fs_axis=6.0, fs_tick=5.0)
ax = fig.add_subplot(gs[1, 3]); raincloud(ax, [(lab, m & EX, col) for lab, m, col in G2], DY, ['', f'{Q.pfx(stats.mannwhitneyu(DY[(NCAR >= 1) & EX], DY[(NCAR == 0) & EX])[1])}'], YLAB_D, fs=5.0, fs_axis=6.0, fs_tick=5.0)
ax = fig.add_subplot(gs[1, 4]); origin_count(ax, fs=4.6, fs_axis=6.0, fs_tick=5.0, record=False)
save1(fig, 'FigS_KlebCopro_insulin_overview')

T = pd.DataFrame(ROWS); write_table(T, '64_kleb_copro_insulin'); print(T.round(4).to_string(index=False)); print('done')
