"""p58_carriers_only_arrows.py — PI 2026-10-20 22:19: women in whom the taxon was undetected at BOTH visits are removed (not set to ΔCLR = 0);
arrow panels show two statistics only, with exact P values.

1. Δρ (partial Spearman of the changes | age, baseline BMI, arm) recomputed for all 7,059 pairs with the never-carriers of each taxon removed
   (their ΔCLR set to NaN; partial_spearman_block handles NaN pairwise).  C_w is unchanged (those women already contributed sign 0).
2. Concordant = C_w sign-flip P < 0.05 and carriers-only Δρ P < 0.05, same sign; the Fig. 4A labelling rule (15 per sign, ranked by −log10 P_C − log10 P_Δρ).
3. Exact two-sided sign-flip P of C_w for the labelled pairs: all 2^n sign patterns enumerated by meet-in-the-middle (two halves of ≤ 2^14 sums,
   sorted, counted with searchsorted), so P is exact rather than bounded by the number of Monte-Carlo draws.
4. One arrow panel per pair (never-carriers not drawn), title: 'same k/n' / C_w with exact P / Δρ with P and n.  Numbered as the new key.
Outputs: 05_output/58_screen_carriers_only.tsv (all pairs), 58_arrows_pairs.tsv (labelled 30 + exact P);
         03_figure_panels/Figure4/arrows_carriers_1020/NN_taxon__variable.{svg,jpg}; Figure4/Fig4B_alt_arrows_carriers_1_15 / _16_30."""
import os, re, pickle
from p00_setup import *
from p41_plot_helpers import *
import p41_concordance_v4 as C
import p45_pi_feedback_1019 as P
import p46_figure4_final as F

D = C.D; W = list(P.W); TAXA, VARS = C.TAXA, C.VARS
Z = np.column_stack([P.age, P.bmi, P.arm])

def absent_both(level, taxon):
    cnt = D['counts'][level]; return (cnt.loc[taxon, ['A' + i for i in W]].values == 0) & (cnt.loc[taxon, ['B' + i for i in W]].values == 0)

# ---------------------------------------------------------------- 1. carriers-only Δρ for every pair
DX = np.column_stack([P.tdelta(r.level, r.taxon) for r in TAXA.itertuples()]).astype(float)
AB = np.column_stack([absent_both(r.level, r.taxon) for r in TAXA.itertuples()])
DXn = DX.copy(); DXn[AB] = np.nan
YD = D['delta'].loc[W, VARS].values.astype(float)
RDc, PDc, NDc = partial_spearman_block(DXn, YD, Z)
T = pickle.load(open(f'{OUT}/_conc41.pkl', 'rb'))['T'].copy()
tix = {(a, b): i for i, (a, b) in enumerate(zip(TAXA.level, TAXA.taxon))}; vix = {v: j for j, v in enumerate(VARS)}
ti = np.array([tix[(a, b)] for a, b in zip(T.level, T.taxon)]); vj = np.array([vix[v] for v in T.variable])
T['rho_delta_c'] = RDc[ti, vj]; T['P_delta_c'] = PDc[ti, vj]; T['n_delta_c'] = NDc[ti, vj]; T['n_never'] = AB.sum(0)[ti]
T['consensus_c'] = T.assessable & (T.P_C < 0.05) & (T.P_delta_c < 0.05) & (np.sign(T.C_w) == np.sign(T.rho_delta_c))
write_table(T.sort_values('P_C'), '58_screen_carriers_only')
A = T[T.assessable]
print(f"Δρ P<0.05: all women {int((A.P_delta < 0.05).sum())} -> carriers only {int((A.P_delta_c < 0.05).sum())};  concordant {int(T.consensus.sum())} -> {int(T.consensus_c.sum())}")

L = T[T.consensus_c].copy(); L['diag'] = -np.log10(L.P_C.astype(float)) - np.log10(L.P_delta_c.astype(float)); L = L.sort_values('diag', ascending=False)
L = pd.concat([L[L.C_w > 0].head(15), L[L.C_w < 0].head(15)]).sort_values('diag', ascending=False).reset_index(drop=True)

# ---------------------------------------------------------------- 3. exact sign-flip P
def half_sums(w):
    s = np.zeros(1)
    for x in w: s = np.concatenate([s + x, s - x])
    return s
def exact_signflip(level, taxon, variable):
    dx = P.tdelta(level, taxon); dy = D['delta'].loc[W, variable].values.astype(float)
    s = np.sign(dx) * np.sign(dy); u = np.isfinite(dy) & (s != 0); w = np.sqrt(C.zscale(dx) * C.zscale(dy))[u]; su = s[u]
    Tobs = abs(float((su * w).sum())); n = len(w); h = n // 2
    a, b = half_sums(w[:h]), np.sort(half_sums(w[h:])); eps = 1e-9 * max(1.0, Tobs)
    cnt = (len(b) - np.searchsorted(b, Tobs - a - eps, 'left')).sum() + np.searchsorted(b, -Tobs - a + eps, 'right').sum()
    return float(cnt) / 2.0 ** n, n, float((su * w).sum() / w.sum())

def pfx(p):
    """exact P as markup: ≥ 0.001 two significant digits, below that m.m×10^−k."""
    if p >= 0.01: return '{i:P} = ' + f'{p:.2f}'
    if p >= 0.001: return '{i:P} = ' + f'{p:.3f}'
    e = int(np.floor(np.log10(p))); m = p / 10 ** e
    if round(m, 1) >= 10: m, e = m / 10, e + 1
    return '{i:P} = ' + f'{m:.1f}×10{{p:−{-e}}}'

# ---------------------------------------------------------------- 4. arrow panels without never-carriers
def arrow_core_c(ax, level, taxon, variable, ms=11, min_arrow_pt=7):
    v = F.clr_values(level, taxon); xb, xa = v.loc[['B' + i for i in W]].values, v.loc[['A' + i for i in W]].values
    yb, ya = D['before'].loc[W, variable].values.astype(float), D['after'].loc[W, variable].values.astype(float)
    dx = P.tdelta(level, taxon); dy = ya - yb; ok = np.isfinite(dy) & ~absent_both(level, taxon)
    s_ = np.sign(dx) * np.sign(dy); w = np.sqrt(C.zscale(dx) * C.zscale(dy))
    for lo_, hi_, setter in [(np.r_[xb[ok], xa[ok]].min(), np.r_[xb[ok], xa[ok]].max(), ax.set_xlim), (np.r_[yb[ok], ya[ok]].min(), np.r_[yb[ok], ya[ok]].max(), ax.set_ylim)]:
        pd_ = 0.06 * (hi_ - lo_ if hi_ > lo_ else 1.0); setter(lo_ - pd_, hi_ + pd_)
    kpt = ax.figure.dpi / 72
    for i in np.argsort(np.where(s_ == 0, -1, w)):
        if not ok[i]: continue
        col = P.SAMECOL if s_[i] > 0 else P.OPPCOL if s_[i] < 0 else P.GREYC; lw = 0.85 if s_[i] != 0 else 0.55
        p0, p1 = ax.transData.transform((xb[i], yb[i])), ax.transData.transform((xa[i], ya[i])); Lp = np.hypot(*(p1 - p0)) / kpt
        if Lp > min_arrow_pt: ax.annotate('', xy=(xa[i], ya[i]), xytext=(xb[i], yb[i]), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.36', lw=lw, color=col, joinstyle='miter', shrinkA=0, shrinkB=2.2), zorder=2)
        else: ax.plot([xb[i], xa[i]], [yb[i], ya[i]], color=col, lw=lw, zorder=1.5, solid_capstyle='round')
    for g in ['MICT', 'HIIT']:
        k = (C.GRP.loc[W] == g).values & ok
        ax.scatter(xb[k], yb[k], s=ms, facecolor='white', edgecolor=COL[g], lw=0.7, zorder=4); ax.scatter(xa[k], ya[k], s=ms, facecolor=COL[g], edgecolor=COL[g], lw=0.5, zorder=4.2)
    return int(ok.sum())

def panel(ax, r, fs_title=5.8, fs_axis=7.0, fs_tick=5.6):
    n_drawn = arrow_core_c(ax, r.level, r.taxon, r.variable)
    word = 'same' if r.C_w > 0 else 'opposite'; k = int(r.n_same if r.C_w > 0 else r.n_used - r.n_same); f2 = lambda q: f'{q:.2f}'.replace('-', '−')
    title_lines(ax, [f'{word} {k}/{int(r.n_used)};  C{{s:w}} {f2(r.C_w)}, {pfx(r.P_exact)}', f'Δρ {f2(r.rho_delta_c)}, {pfx(r.P_delta_c)}  ({{i:n}} = {int(r.n_delta_c)})'], fs_title)
    xs = taxon_mrt(F.display_name(r.taxon), ' (CLR)'); fx = fs_axis; _, Wx = mrt(ax, 0, 0, xs, fx, measure=True); aw = ax.get_position().width * ax.figure.get_figwidth() * 72
    if Wx > 1.25 * aw: fx = max(5.0, fx * 1.25 * aw / Wx)
    mrt(ax, 0.5, 0, xs, fx, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=ax.figure, x=0, y=-(fs_tick + 4.5), units='points'))
    lab_ = LAB[r.variable]; u_ = str(UNIT.get(r.variable, '')); ax.set_ylabel(lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})', fontsize=fs_axis, labelpad=1.5)
    ax.tick_params(labelsize=fs_tick, length=2, pad=1.2); ax.set_box_aspect(1); return n_drawn

if __name__ == '__main__':
    ex = [exact_signflip(r.level, r.taxon, r.variable) for r in L.itertuples()]
    L['P_exact'] = [e[0] for e in ex]; L['n_signflip'] = [e[1] for e in ex]
    L['key'] = np.arange(1, len(L) + 1)
    FOLDER = os.path.join(PANELS, 'Figure4', 'arrows_carriers_1020'); os.makedirs(FOLDER, exist_ok=True)
    for r in L.itertuples():
        fig = new_fig(62, 66); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.15)[0]); panel(ax, r)
        save_panel(fig, f"{r.key:02d}_{re.sub(r'[^A-Za-z0-9_]+', '_', r.taxon)}__{r.variable}", folder=FOLDER); plt.close(fig)
    def sheet(sub, name):
        fig = new_fig(215, 158); gs = fig.add_gridspec(3, 5, left=0.05, right=0.99, top=0.95, bottom=0.08, wspace=0.55, hspace=0.62)
        for i, r in enumerate(sub.itertuples()):
            ax = fig.add_subplot(gs[i // 5, i % 5]); panel(ax, r, fs_title=5.2, fs_axis=6.2, fs_tick=5.0); ax.text(-0.33, 1.27, f'{r.key}', transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
        fig.text(0.05, 0.012, 'One arrow per exerciser who carried the taxon at either visit (women in whom it was undetected at both visits are not drawn and not counted); baseline (open) → week 12 (filled); orange MICT, purple HIIT; '
                 'green same direction, red opposite. C_w: magnitude-weighted sign agreement, exact sign-flip P. Δρ: partial Spearman of the changes | age, baseline BMI, arm.', fontsize=5.3, va='bottom', color='#333333')
        save_panel(fig, name, folder=os.path.join(PANELS, 'Figure4')); plt.close(fig)
    sheet(L.iloc[:15], 'Fig4B_alt_arrows_carriers_1_15'); sheet(L.iloc[15:], 'Fig4B_alt_arrows_carriers_16_30')
    old = T[T.consensus].copy(); old['diag'] = -np.log10(old.P_C) - np.log10(old.P_delta); old = old.sort_values('diag', ascending=False)
    old = pd.concat([old[old.C_w > 0].head(15), old[old.C_w < 0].head(15)])
    oldk = set(zip(old.taxon, old.variable)); newk = set(zip(L.taxon, L.variable))
    L['in_previous_30'] = [(t, v) in oldk for t, v in zip(L.taxon, L.variable)]
    write_table(L[['key', 'level', 'taxon', 'variable', 'n_used', 'n_same', 'C_w', 'P_C', 'P_exact', 'n_never', 'rho_delta_c', 'P_delta_c', 'n_delta_c', 'rho_delta', 'P_delta', 'in_previous_30']], '58_arrows_pairs')
    print(L[['key', 'taxon', 'variable', 'C_w', 'P_C', 'P_exact', 'rho_delta_c', 'P_delta_c', 'n_delta_c', 'in_previous_30']].to_string(index=False))
    print('dropped from previous 30:', sorted(oldk - newk))
