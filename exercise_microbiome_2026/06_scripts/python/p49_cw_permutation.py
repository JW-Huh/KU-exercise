"""p49_cw_permutation.py — C_w with a within-arm permutation P, replacing κ_w (PI decision 2026-10-19 night: κ_w is more machinery than the question needs).

Two P values for the same statistic C_w (magnitude-weighted sign agreement of p41):
  P_flip   sign-flip randomisation (p41): "the two directions are unrelated".  Small when the arrows point the same way, whatever the reason.
  P_perm   within-arm permutation: the clinical change vector is shuffled among the women of the same arm (MICT within MICT, HIIT within HIIT),
           so every variable keeps its own exercise shift (how many rose, how many fell, by how much) but loses its pairing with the taxon.
           E0 = mean permuted C_w = the agreement the two exercise shifts produce on their own.  Small P_perm = the pairing within women adds
           agreement beyond the shared shift.  Two-sided (twice the smaller tail), 9,999 draws, refined to 99,999 when P < 0.02.
           Not assessable (NaN) when either axis has fewer than MIN_MINOR (3) women moving against the majority: then the permutation cannot
           change the sign pattern and the question "beyond the shift" cannot be asked of that pair.
Interpretation (memo v4.2): P_perm classifies, it does not veto — a pair with small P_flip and large P_perm is a pair of parallel exercise
responses (both moved in most women), which is a finding in its own right; P_perm small says the coupling is visible even among the women
who moved against the trend.  No near-zero model: the magnitude weights of C_w already give a woman who barely moved almost no weight.
Outputs: 05_output/49_cw_permutation.tsv (all assessable pairs), 49_cw_permutation_labelled.tsv; 03_figure_panels/Figure4/FigS_C_w_signflip_vs_permutation.
κ_w panels (FigS_C_w_vs_kappa_w, FigS_nearzero_model, FigS_volcano_kappa_w) are moved to Figure4/_retired_kappa/."""
import os, sys, pickle, shutil
from p00_setup import *
from p41_plot_helpers import *
import p41_concordance_v4 as C
import matplotlib.transforms

F4 = os.path.join(PANELS, 'Figure4'); RET = os.path.join(F4, '_retired_kappa'); os.makedirs(RET, exist_ok=True)
B0, B1, REFINE, MIN_MINOR = 9_999, 99_999, 0.02, C.MIN_MINOR
rng = np.random.default_rng(49)
R = pickle.load(open(f'{OUT}/_conc41.pkl', 'rb')); T = R['T'].copy()
DX, YD, ZX, ZY, ST, VARS, TAXA = C.DX, C.YD, C.ZX, C.ZY, C.ST, C.VARS, C.TAXA

def perm_cw(y, zy, B, rng, dci=None):
    """C_w of every taxon against one clinical change vector y, and its within-arm permutation distribution."""
    m = np.isfinite(y); X, y, zx, zy_, st = DX[m], y[m], ZX[m], zy[m], ST[m]
    sx, sy = np.sign(X), np.sign(y); Wt = np.sqrt(zx * zy_[:, None]); S = sx * sy[:, None]
    with np.errstate(invalid='ignore', divide='ignore'): cw = (Wt * S).sum(0) / Wt.sum(0)
    if dci is None: dci = cw
    ge = np.zeros(X.shape[1]); le = ge.copy(); s1 = ge.copy(); done = 0
    while done < B:
        b = min(2000, B - done); I = C.strat_perms(st, b, rng); Wp = np.sqrt(zx[None] * zy_[I][:, :, None]); Sp = sx[None] * sy[I][:, :, None]
        with np.errstate(invalid='ignore', divide='ignore'): dp = (Wp * Sp).sum(1) / Wp.sum(1)
        ge += (dp >= dci - 1e-12).sum(0); le += (dp <= dci + 1e-12).sum(0); s1 += np.nansum(dp, 0); done += b
    P = np.minimum(1, 2 * np.minimum((1 + ge) / (B + 1), (1 + le) / (B + 1)))
    xu, xd = ((sx > 0) & (Wt > 0)).sum(0), ((sx < 0) & (Wt > 0)).sum(0); yu, yd = int(((sy > 0) & (zy_ > 0)).sum()), int(((sy < 0) & (zy_ > 0)).sum())
    assess = (np.minimum(xu, xd) >= MIN_MINOR) & (min(yu, yd) >= MIN_MINOR)
    return cw, P, s1 / B, assess

def run():
    cache = f'{OUT}/_perm49.pkl'
    if os.path.exists(cache): Q = pickle.load(open(cache, 'rb'))
    else: Q = _permute(); pickle.dump(Q, open(cache, 'wb'))
    M = T.drop(columns=[c for c in ['E0', 'DCI'] if c in T.columns]).merge(Q, on=['level', 'taxon', 'variable'], how='left')
    assert np.nanmax(np.abs(M.C_w - M.C_w_check)) < 1e-9, 'C_w mismatch'
    return _finish(M)

def _permute():
    rows = []
    for j, v in enumerate(VARS):
        cw, P, E0, ass = perm_cw(YD[:, j], ZY[:, j], B0, rng)
        fine = ass & (P < REFINE)
        if fine.any():
            cw2, P2, _, _ = perm_cw(YD[:, j], ZY[:, j], B1, rng); P[fine] = P2[fine]
        for t in range(DX.shape[1]):
            rows.append(dict(level=TAXA.level[t], taxon=TAXA.taxon[t], variable=v, C_w_check=cw[t], E0=E0[t], P_perm=P[t] if ass[t] else np.nan, perm_assessable=bool(ass[t])))
        print(v, int(fine.sum()), flush=True)
    return pd.DataFrame(rows)

def _finish(M):
    # shared exercise shift (same definition as p41b): the smaller of |mean Δ| / SD Δ of the two variables
    W = C.W; D = C.D
    def sh(d): d = d[np.isfinite(d) & (d != 0)]; return abs(d.mean()) / d.std(ddof=1) if len(d) > 2 else 0.0
    SHV = {v: sh(D['delta'].loc[W, v].values.astype(float)) for v in VARS}; SHT = {TAXA.taxon[t]: sh(DX[:, t]) for t in range(DX.shape[1])}
    M['shared_shift'] = [min(SHV[v], SHT[t]) for t, v in zip(M.taxon, M.variable)]
    keep = ['level', 'taxon', 'variable', 'label', 'n_used', 'n_same', 'A', 'P_A', 'C_w', 'P_C', 'E0', 'P_perm', 'perm_assessable', 'shared_shift', 'rho_delta', 'P_delta', 'consensus', 'assessable', 'mean_rel_pct']
    M = M[keep].rename(columns={'P_C': 'P_flip'}); M['q_perm'] = np.nan; a = M.assessable & M.perm_assessable; M.loc[a, 'q_perm'] = bh(M.loc[a, 'P_perm'])
    write_table(M, '49_cw_permutation'); return M

# ------------------------------------------------------------------ figure: sign-flip P against permutation P, both signed by C_w
SAME, OPP = {'strong': '#1A7A4C', 'light': '#9FD3B5'}, {'strong': '#C8382C', 'light': '#F2A898'}
def figure(M):
    K = M[M.assessable & M.perm_assessable].copy(); K['stem'] = [genus_stem(t) for t in K.taxon]
    x = np.sign(K.C_w) * -np.log10(K.P_perm.astype(float)); y = np.sign(K.C_w) * -np.log10(K.P_flip.astype(float)); K['_x'] = x; K['_y'] = y
    # labels: (1) 'end' — both P small, 5 per sign, one per genus stem, ranked by the larger P; (2) 'shift' — P_flip < 0.01, P_perm > 0.2, shared shift >= 0.5, ranked by shift
    K['maxP'] = K[['P_perm', 'P_flip']].max(1); seen = set(); ends = []
    for sign_ in (1, -1):
        for r in K[(np.sign(K.C_w) == sign_) & (K.P_perm < 0.05) & (K.P_flip < 0.05)].sort_values('maxP').itertuples():
            if r.stem in seen: continue
            seen.add(r.stem); ends.append(r.Index)
            if sum(np.sign(K.loc[ends].C_w) == sign_) == 5: break
    S_ = K[(K.P_flip < 0.01) & (K.P_perm > 0.2) & (K.shared_shift >= 0.5) & ~K.index.isin(ends)].sort_values(['shared_shift', 'P_flip'], ascending=[False, True])
    S_ = S_[S_.groupby('taxon').cumcount() < 2].head(10)
    LABK = pd.concat([K.loc[ends].assign(group='end').sort_values('maxP'), S_.assign(group='shift')])
    pd.DataFrame({'no': np.arange(1, len(LABK) + 1), 'group': LABK.group, 'taxon': LABK.taxon, 'variable': LABK.variable, 'C_w': LABK.C_w.round(3), 'P_flip': LABK.P_flip, 'E0': LABK.E0.round(3),
                  'P_perm': LABK.P_perm, 'shared_shift': LABK.shared_shift.round(3), 'rho_delta': LABK.rho_delta.round(3), 'P_delta': LABK.P_delta}).to_csv(f'{OUT}/49_cw_permutation_labelled.tsv', sep='\t', index=False)
    fig = new_fig(185, 104); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.065, right=0.5, top=0.84, bottom=0.1)[0])
    L5 = -np.log10(0.05); XL = np.nanmax(np.abs(x)) * 1.08; YL = np.nanmax(np.abs(y)) * 1.08
    for sx_, sy_ in [(1, 1), (-1, -1)]:
        ax.add_patch(matplotlib.patches.Rectangle((sx_ * L5 if sx_ > 0 else -XL, sy_ * L5 if sy_ > 0 else -YL), XL - L5, YL - L5, facecolor=(SAME if sx_ > 0 else OPP)['light'], alpha=0.12, edgecolor='none', zorder=0))
    DL = dict(color='#666666', lw=0.5, ls=(0, (3, 2)), zorder=0.5)
    for v in (L5, -L5): ax.axvline(v, **DL); ax.axhline(v, **DL)
    ax.axhline(0, color='#DDDDDD', lw=0.5, zorder=0.4); ax.axvline(0, color='#DDDDDD', lw=0.5, zorder=0.4)
    sc = ax.scatter(x, y, c=K.shared_shift, cmap='viridis', s=9, lw=0, vmin=0, vmax=1.0, zorder=2)
    for g_, mk in [('end', 'o'), ('shift', 's')]:
        m_ = LABK.group == g_; ax.scatter(LABK._x[m_], LABK._y[m_], s=26, marker=mk, facecolor='none', edgecolor='black', lw=0.55, zorder=4)
    ax.set_xlim(-XL, XL); ax.set_ylim(-YL, YL); ax.set_box_aspect(1); ax.tick_params(labelsize=6.5, length=2.5, pad=1.5)
    ticks = [t for t in np.arange(-6, 7) if abs(t) <= max(XL, YL)]; ax.set_xticks(ticks); ax.set_yticks(ticks); ax.set_xticklabels([f'{abs(t):g}' for t in ticks]); ax.set_yticklabels([f'{abs(t):g}' for t in ticks])
    axis_labels(ax, '← opposite     C{s:w}, within-arm permutation {i:P} (beyond the shared exercise shift), −log{s:10} {i:P}     same →',
                '← opposite     C{s:w}, sign-flip {i:P} (direction unrelated), −log{s:10} {i:P}     same →', fs=6.6, tick_fs=6.5)
    nb = int(((K.P_perm < 0.05) & (K.P_flip < 0.05)).sum()); ns = int(((K.P_flip < 0.05) & (K.P_perm >= 0.05)).sum())
    title_lines(ax, [f'{len(K):,} pairs assessable for both tests (≥ 3 women against the majority on each axis)',
                     f'sign-flip {{i:P}} < 0.05: {int((K.P_flip < 0.05).sum())};  of these, permutation {{i:P}} < 0.05: {nb} (coupling beyond the shift), ≥ 0.05: {ns} (parallel exercise responses)'], 6.0)
    key = numbered_labels(ax, LABK, '_x', '_y', list(zip(x, y)), ['#111111'] * len(LABK))
    legend_inside(ax, [('h', None, 0, 'colour: shared exercise shift of the pair'), ('h', None, 0, '(smaller of the two |mean Δ| / SD Δ)'), ('h', None, 0, 'dashed: {i:P} = 0.05;  shaded: both {i:P} < 0.05'),
                       ('o', '#555555', 5.0, '○ both tests: coupling beyond the shift'), ('s', '#555555', 5.0, '□ sign-flip only: parallel exercise responses')], corner='upper left', fs=5.0)
    CMAP = matplotlib.colormaps['viridis']
    def krow(k, r):
        c = CMAP(min(r.shared_shift, 1.0)); return dict(no=k, name=taxon_mrt(r.taxon, f' – {LAB[r.variable]}'), segs=[(min(0, r.C_w), max(0, r.C_w), c)],
                                                        marks=[(r.E0, 'D', 'white', 'black', 3.0)], notes=[p_markup(r.P_flip), p_markup(r.P_perm), p_markup(r.P_delta), f'{r.shared_shift:.2f}'])
    ne = int((LABK.group == 'end').sum())
    rows_ = [dict(header='○  both {i:P} < 0.05, one per genus, 5 per sign, ranked by the larger {i:P}')] + [krow(k + 1, r) for k, r in enumerate(LABK[LABK.group == 'end'].itertuples())]
    rows_ += [dict(header='□  sign-flip {i:P} < 0.01 but permutation {i:P} > 0.2, shared shift ≥ 0.5 (≤ 2 per taxon)')] + [krow(k + 1 + ne, r) for k, r in enumerate(LABK[LABK.group == 'shift'].itertuples())]
    fig.canvas.draw(); bx = ax.get_position()
    bar_key(fig, [bx.x1 + 0.045, bx.y0, 0.995 - bx.x1 - 0.045, bx.height], rows_, (-1, 1), [-1, -0.5, 0, 0.5, 1], ['−1', '−0.5', '0', '0.5', '1'],
            ['bar: C{s:w} (colour = shared shift); white diamond: E{s:0}, the C{s:w} the two exercise shifts produce on their own'], fs=4.6,
            cols=['{i:P}{s:flip}', '{i:P}{s:perm}', '{i:P}{s:Δρ}', 'shift'], col_w=15, vlines=[(0, dict(color='#999999', lw=0.5, zorder=1))])
    cax = ax.inset_axes([0.6, 0.1, 0.34, 0.025]); cb = fig.colorbar(sc, cax=cax, orientation='horizontal'); cb.outline.set_linewidth(0.4)
    cb.set_label('shared exercise shift', fontsize=5.2, labelpad=1.5); cb.ax.xaxis.set_label_position('top'); cb.ax.tick_params(labelsize=5.0, length=1.8, pad=1)
    save_panel(fig, 'FigS_C_w_signflip_vs_permutation', folder=F4); return LABK

def numbered_labels(ax, lab, xcol, ycol, others_xy, colors, fs=4.8):
    """small numbers 1..n next to the labelled points (copied from p41b; cost-based placement, no overlap with other labelled points)."""
    fig = ax.figure; fig.canvas.draw(); Tr = ax.transData.transform; inv = ax.transData.inverted()
    runs = [[[[(str(k + 1), False)]]] for k in range(len(lab))]; anchors = [Tr((a, b)) for a, b in zip(lab[xcol], lab[ycol])]
    pos = place_labels(ax, fig, anchors, runs, fs, 3.6, anchors, [], [Tr(p) for p in others_xy], [], max_dist=14, select='cost', fallback=True)
    k_ = fig.dpi / 72
    for k, (p, c) in enumerate(zip(pos, colors)):
        far = p is None or (p[4] and np.hypot(*(np.array(p[2]) - np.array(p[3]))) > 16 * k_)
        if far: ax.text(*inv.transform(anchors[k]), str(k + 1), fontsize=3.6, ha='center', va='center', color='white', fontweight='bold', zorder=7); continue
        x0, y0, st_, ex_, leader, vi, hh = p; rich_text(ax, *inv.transform((x0, y0)), [(str(k + 1), False)], fontsize=fs, ha='left', va='bottom', color=c, weight='bold', zorder=6)
        if leader: (a0, b0), (a1, b1) = inv.transform(st_), inv.transform(ex_); ax.plot([a0, a1], [b0, b1], color=c, lw=0.4, zorder=3.5)
    return [(k + 1, r.taxon, r.variable) for k, r in enumerate(lab.itertuples())]

if __name__ == '__main__':
    M = run(); LABK = figure(M); print(LABK[['group', 'taxon', 'variable', 'C_w', 'P_flip', 'E0', 'P_perm', 'shared_shift', 'rho_delta', 'P_delta']].round(3).to_string())
    for f in ['FigS_C_w_vs_kappa_w', 'FigS_nearzero_model', 'FigS_volcano_kappa_w']:
        for ext in ('.svg', '.jpg'):
            p = os.path.join(F4, f + ext)
            if os.path.exists(p): shutil.move(p, os.path.join(RET, f + ext))
    print(M[M.assessable & M.perm_assessable][['P_flip', 'P_perm']].lt(0.05).value_counts())
