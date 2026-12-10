"""p46_figure4_final.py — Figure 4B/4C assembly after the PI decisions of 2026-10-19 (evening) + supplementary panels.

Decisions implemented
  Fig. 4B gallery (7 arrow panels + legend, one statistic pair per panel: C_w with sign-flip P, Δρ = partial Spearman | age, baseline BMI):
      R. lactatiformans – insulin | H. parainfluenzae – insulin | L. eligens – monocytes | L. eligens – glucose (POC; provisional until the
      measurement condition is confirmed) | F. prausnitzii_C – LDL-C (causal lipid in front; HDL-C to the supplement) | B. obeum – total cholesterol |
      Acetatifactor – body fat mass.
  Fig. 4C Klebsiella: continuous (arrow, CLR) and categorical (Δ by detection status) views side by side, for FMD and for insulin.
  Supplement: M. torques – insulin (pair with R. lactatiformans; Fig4_alt_insulin_pair from p45), F. prausnitzii_C – HDL-C, and the presence/absence
      candidates of p45 item 6 in both views (Coprobacillus cateniformis – insulin, Ruminococcus_E bromii_A – FMD, Pseudoflavonifractor gallinarum –
      blood viscosity, Collinsella aerofaciens_E – TG, Enterococcus_B – haemoglobin, Enterocloster aldenensis – postural sway).
  Taxa outside the CLR feature set (sample prevalence < 20 %) get the same CLR as the set: log(0.5-replaced count) minus that sample's mean log over
  the CLR features (clr_ext), so their arrow panels are on the same scale as the others.
  New table: H. parainfluenzae – insulin adjusted for R. lactatiformans (and vice versa), 46_insulin_adjustments.tsv.
Outputs: 05_output/46_*.tsv; panels in 03_figure_panels/Figure4 (Fig4B_gallery_v4, Fig4C_klebsiella) and 03_figure_panels/SuppFigure_Fig4 (FigS_*)."""
import os, sys, pickle
from p00_setup import *
from p41_plot_helpers import *
import p41_concordance_v4 as C
import p45_pi_feedback_1019 as P
from scipy import stats

F4 = os.path.join(PANELS, 'Figure4'); FS = os.path.join(PANELS, 'SuppFigure_Fig4'); os.makedirs(F4, exist_ok=True); os.makedirs(FS, exist_ok=True)
D, W, IDS, subj, age, bmi, arm = P.D, P.W, P.IDS, P.subj, P.age, P.bmi, P.arm
LAB, UNIT = P.LAB, P.UNIT

import re
def _strip(t):
    return ' '.join(re.sub(r'(_[A-Z]{1,2})?_\d+$', '', re.sub(r'_[A-Z]{1,2}$', '', w)) if not P._PLACEHOLDER_OK(w) else w for w in t.split(' '))
_names = list(C.TAXA.taxon); _stripped = pd.Series([_strip(t) for t in _names], index=_names); _AMBIGUOUS = set(_stripped[_stripped.duplicated(keep=False)])
def display_name(t):
    """figure name: GTDB letter / numeric suffixes removed (Blautia_A_141781 obeum -> Blautia obeum; prausnitzii_C_71358 -> prausnitzii; Klebsiella_724518 -> Klebsiella),
    except where the stripped name would merge two different screened taxa (Alistipes_A_871404 / Alistipes_A_871400, Blautia_A_141781 / _141780, Clostridium_T / _Q …):
    those keep their GTDB suffix.  The GTDB names stay in every table."""
    s = _strip(t); return t if s in _AMBIGUOUS else s

P.DISPLAY = display_name

# ------------------------------------------------------------------ CLR for taxa outside the CLR feature set (same offset as p01_import.clr)
_OFF = {}
def clr_offset(level):
    """per-sample mean log of the 0.5-replaced counts over the CLR feature set (the quantity p01 subtracts)."""
    if level not in _OFF:
        cnt = D['counts'][level]; keep = list(D['clr'][level].columns); X = cnt.loc[keep].values.astype(float).T; tot = cnt.values.astype(float).sum(0)[:, None]
        Z = X == 0; nz = Z.sum(1, keepdims=True); R = np.where(Z, 0.5, X * (1 - 0.5 * nz / tot)); _OFF[level] = pd.Series(np.log(R).mean(1), index=cnt.columns)
    return _OFF[level]
def clr_values(level, taxon):
    """CLR vector over all 86 samples: the stored one when the taxon is in the set, otherwise log(replaced count) − offset."""
    if taxon in D['clr'][level].columns: return D['clr'][level][taxon]
    c = D['counts'][level].loc[taxon].astype(float); return np.log(np.where(c > 0, c, 0.5)) - clr_offset(level)
def tdelta(level, taxon):
    if taxon in D['clr'][level].columns: return C.taxon_delta(level, taxon)
    v = clr_values(level, taxon); cnt = D['counts'][level]; d = v.loc['A' + W].values - v.loc['B' + W].values
    d[(cnt.loc[taxon, 'A' + W].values == 0) & (cnt.loc[taxon, 'B' + W].values == 0)] = 0.0; return d
def pair_stats(level, taxon, variable, extra=None):
    dx = tdelta(level, taxon); dy = D['delta'].loc[W, variable].values.astype(float); Z = np.column_stack([age, bmi, arm] + ([extra] if extra is not None else []))
    r, p, nn = P.prho(dx, dy, Z); out = P.cw_pair(dx, dy, min_used=6); out.update(rho_delta=r, P_delta=p, n_delta=nn); return out

def arrow_core(ax, level, taxon, variable, ms=11, lw_scale=1.0, min_arrow_pt=7):
    """the arrows and points only (one arrow per exerciser, baseline open → week 12 filled); used by arrow_panel and by insets."""
    v = clr_values(level, taxon); xb, xa = v.loc['B' + W].values, v.loc['A' + W].values
    yb, ya = D['before'].loc[W, variable].values.astype(float), D['after'].loc[W, variable].values.astype(float)
    dx = tdelta(level, taxon); dy = ya - yb; ok = np.isfinite(dy); s_ = np.sign(dx) * np.sign(dy); w = np.sqrt(C.zscale(dx) * C.zscale(dy))
    for lo_, hi_, setter in [(np.r_[xb[ok], xa[ok]].min(), np.r_[xb[ok], xa[ok]].max(), ax.set_xlim), (np.r_[yb[ok], ya[ok]].min(), np.r_[yb[ok], ya[ok]].max(), ax.set_ylim)]:
        pd_ = 0.06 * (hi_ - lo_ if hi_ > lo_ else 1.0); setter(lo_ - pd_, hi_ + pd_)
    kpt = ax.figure.dpi / 72
    for i in np.argsort(np.where(s_ == 0, -1, w)):
        if not ok[i]: continue
        col = P.SAMECOL if s_[i] > 0 else P.OPPCOL if s_[i] < 0 else P.GREYC; lw = (0.85 if s_[i] != 0 else 0.55) * lw_scale
        p0, p1 = ax.transData.transform((xb[i], yb[i])), ax.transData.transform((xa[i], ya[i])); L = np.hypot(*(p1 - p0)) / kpt
        if L > min_arrow_pt: ax.annotate('', xy=(xa[i], ya[i]), xytext=(xb[i], yb[i]), arrowprops=dict(arrowstyle=f'-|>,head_width={0.18 * lw_scale:.3f},head_length={0.36 * lw_scale:.3f}', lw=lw, color=col, joinstyle='miter', shrinkA=2.2 * lw_scale, shrinkB=2.2 * lw_scale), zorder=3 if s_[i] != 0 else 2)
        else: ax.plot([xb[i], xa[i]], [yb[i], ya[i]], color=col, lw=lw, zorder=1.5, solid_capstyle='round')
    for g in ['MICT', 'HIIT']:
        k = (C.GRP.loc[W] == g).values & ok
        ax.scatter(xb[k], yb[k], s=ms, facecolor='white', edgecolor=COL[g], lw=0.7 * lw_scale, zorder=4); ax.scatter(xa[k], ya[k], s=ms, facecolor=COL[g], edgecolor=COL[g], lw=0.5 * lw_scale, zorder=4.2)

def arrow_panel(ax, level, taxon, variable, fs_title=5.8, fs_axis=7.0, fs_tick=5.6, title_extra=None):
    """full arrow panel: arrows + two-line title (C_w, Δρ; title_extra = further marked-up lines placed above them) + axis labels."""
    arrow_core(ax, level, taxon, variable)
    r = pair_stats(level, taxon, variable); f2 = lambda q: f'{q:.2f}'.replace('-0.00', '0.00')
    word = 'same' if r['C_w'] > 0 else 'opposite'; cons = int(r['n_same'] if r['C_w'] > 0 else r['n_used'] - r['n_same'])
    title_lines(ax, list(title_extra or []) + [f"{word} {cons}/{int(r['n_used'])}: C{{s:w}} {f2(r['C_w'])}, {pf(r['P_C'])}", f"Δρ {f2(r['rho_delta'])}, {pf(r['P_delta'])}"], fs_title)
    xs = taxon_mrt(display_name(taxon), ' (CLR)'); fx = fs_axis; _, Wx = mrt(ax, 0, 0, xs, fx, measure=True); aw = ax.get_position().width * ax.figure.get_figwidth() * 72
    if Wx > 1.25 * aw: fx = max(5.0, fx * 1.25 * aw / Wx)
    mrt(ax, 0.5, 0, xs, fx, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=ax.figure, x=0, y=-(fs_tick + 4.5), units='points'))
    lab_ = LAB[variable]; u_ = str(UNIT.get(variable, '')); ax.set_ylabel(lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})', fontsize=fs_axis, labelpad=1.5); ax.tick_params(labelsize=fs_tick, length=2, pad=1.2)
    ax.set_box_aspect(1); return r

def group_stats(level, taxon, variable):
    """categorical view: Δ in women who cleared the taxon vs never-carriers (exercisers, Mann–Whitney) and the all-43 model of p45.item6b."""
    b, a = P.detection(level, taxon); ex = np.isin(subj.Group.values, ['MICT', 'HIIT']); cl, acq, ab, pb = b & ~a, ~b & a, ~b & ~a, b & a
    dy = D['delta'].loc[IDS, variable].values.astype(float); yb = D['before'].loc[IDS, variable].values.astype(float); f = np.isfinite(dy)
    A_, N_ = dy[cl & ex & f], dy[ab & ex & f]; mw = stats.mannwhitneyu(A_, N_)[1] if len(A_) >= 3 and len(N_) >= 3 else np.nan
    keep = f & np.isfinite(yb) & (~acq if acq.sum() < 3 else np.ones(43, bool)); X = np.column_stack([np.ones(43), cl.astype(float), ex.astype(float), yb, P.bmi_all] + ([acq.astype(float)] if acq.sum() >= 3 else []))
    if keep.sum() >= 15 and cl[keep].sum() >= 4: be, se, pv, df = ols(dy[keep], X[keep]); b_cl, p_cl = be[1], pv[1]
    else: b_cl = p_cl = np.nan
    return dict(n_cleared_ex=len(A_), n_never_ex=len(N_), n_acquired_ex=int((acq & ex).sum()), n_persist_ex=int((pb & ex).sum()), median_d_cleared=np.median(A_) if len(A_) else np.nan, median_d_never=np.median(N_) if len(N_) else np.nan,
                P_cleared_vs_never=mw, beta_cleared_all43=b_cl, P_cleared_all43=p_cl)

def box_with_title(ax, level, taxon, variable, fs=5.2):
    g = group_stats(level, taxon, variable); P.box_panel(ax, level, taxon, variable)
    title_lines(ax, [f"cleared vs never: {pf(g['P_cleared_vs_never'])};  all 43: β {g['beta_cleared_all43']:.2g}, {pf(g['P_cleared_all43'])}"], fs, pad=14); return g

def legend_axes(ax):
    ax.axis('off')
    h = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc=COL[g], mec=COL[g], ms=4, label=g) for g in ['MICT', 'HIIT']]
    h += [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='white', mec='#555555', ms=4, label='baseline (open) → week 12 (filled)'),
          matplotlib.lines.Line2D([], [], color=P.SAMECOL, lw=1.0, label='same direction'), matplotlib.lines.Line2D([], [], color=P.OPPCOL, lw=1.0, label='opposite direction'),
          matplotlib.lines.Line2D([], [], color=P.GREYC, lw=0.6, label='absent at both visits or no change')]
    ax.legend(handles=h, loc='upper left', fontsize=5.8, frameon=False, handlelength=1.6, labelspacing=0.7, borderaxespad=0, bbox_to_anchor=(0, 1.0))
    ax.text(0.0, -0.02, 'Cw: magnitude-weighted sign agreement, sign-flip P\nΔρ: partial Spearman of the changes | age, baseline BMI, arm\n(exercisers, n = 28)', fontsize=5.2, transform=ax.transAxes, va='bottom', color='#444444')

GALLERY = [('Species', 'Ruthenibacterium lactatiformans', 'Insulin'), ('Species', 'Lachnospira eligens', 'Monocyte'), ('Species', 'Lachnospira eligens', 'Glucose'), ('Species', 'Faecalibacterium prausnitzii_C_71358', 'LDL'),
           ('Species', 'Blautia_A_141781 obeum', 'TC'), ('Genus', 'Acetatifactor', 'Body_fat_mass')]          # H. parainfluenzae – insulin moved to the supplement: its Δρ falls to −0.27 (P 0.19) once Δ R. lactatiformans is adjusted for
GALLERY_HP = GALLERY[:1] + [('Genus', 'Haemophilus_D_735815', 'Insulin')] + GALLERY[1:]
KLEB = ('Genus', 'Klebsiella_724518')
CANDIDATES = [('Species', 'Coprobacillus cateniformis', 'Insulin'), ('Species', 'Ruminococcus_E bromii_A', 'FMD'), ('Species', 'Pseudoflavonifractor gallinarum', 'Diastolic_viscosity'),
              ('Species', 'Collinsella aerofaciens_E', 'TG'), ('Genus', 'Enterococcus_B', 'Hb'), ('Species', 'Enterocloster aldenensis', 'ECUS_PL')]
SUPP_ARROWS = [('Species', 'Mediterraneibacter_A_155507 torques', 'Insulin'), ('Genus', 'Haemophilus_D_735815', 'Insulin'), ('Species', 'Faecalibacterium prausnitzii_C_71358', 'HDL'), ('Species', 'Blautia_A_141781 obeum', 'Hb'), ('Species', 'Blautia_A_141781 obeum', 'Weight')]

def fig4b(gallery=GALLERY, name='Fig4B_gallery_v4'):
    ncol = 4; fig = new_fig(180, 112); gs = fig.add_gridspec(2, ncol, left=0.06, right=0.99, top=0.90, bottom=0.10, wspace=0.55, hspace=0.75); rows = []
    for k, (lv, t, v) in enumerate(gallery):
        ax = fig.add_subplot(gs[k // ncol, k % ncol]); r = arrow_panel(ax, lv, t, v); panel_label(ax, chr(ord('a') + k), dx=-0.32, dy=1.22, size=8); rows.append(dict(panel=chr(ord('a') + k), level=lv, taxon=t, variable=v, label=LAB[v], **r))
    legend_axes(fig.add_subplot(gs[1, len(gallery) % ncol:]) if len(gallery) % ncol else fig.add_subplot(gs[1, 3])); save_panel(fig, name, folder=F4); return pd.DataFrame(rows)

def fig4c():
    fig = new_fig(124, 112); gs = fig.add_gridspec(2, 2, left=0.1, right=0.99, top=0.90, bottom=0.10, wspace=0.5, hspace=0.75); rows = []
    for i, v in enumerate(['FMD', 'Insulin']):
        ax = fig.add_subplot(gs[i, 0]); r = arrow_panel(ax, *KLEB, v); panel_label(ax, 'ab'[i] if False else chr(ord('a') + 2 * i), dx=-0.3, dy=1.22, size=8)
        ax2 = fig.add_subplot(gs[i, 1]); g = box_with_title(ax2, *KLEB, v); panel_label(ax2, chr(ord('b') + 2 * i), dx=-0.3, dy=1.22, size=8)
        rows.append(dict(level=KLEB[0], taxon=KLEB[1], variable=v, label=LAB[v], **r, **g))
    save_panel(fig, 'Fig4C_klebsiella', folder=F4); return pd.DataFrame(rows)

def supp_candidates():
    rows = []
    for part, chunk in enumerate([CANDIDATES[:3], CANDIDATES[3:]]):
        fig = new_fig(124, 168); gs = fig.add_gridspec(3, 2, left=0.1, right=0.99, top=0.93, bottom=0.07, wspace=0.5, hspace=0.75)
        for i, (lv, t, v) in enumerate(chunk):
            ax = fig.add_subplot(gs[i, 0]); r = arrow_panel(ax, lv, t, v); panel_label(ax, chr(ord('a') + 2 * i), dx=-0.3, dy=1.22, size=8)
            ax2 = fig.add_subplot(gs[i, 1]); g = box_with_title(ax2, lv, t, v); panel_label(ax2, chr(ord('b') + 2 * i), dx=-0.3, dy=1.22, size=8)
            rows.append(dict(figure=f'FigS_presence_absence_candidates_{part + 1}', level=lv, taxon=t, variable=v, label=LAB[v], in_CLR_set=t in D['clr'][lv].columns, **r, **g))
        save_panel(fig, f'FigS_presence_absence_candidates_{part + 1}', folder=FS)
    for lv, t, v in SUPP_ARROWS:
        fig = new_fig(62, 64); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.16)[0]); r = arrow_panel(ax, lv, t, v); save_panel(fig, f"FigS_arrow_{t.replace(' ', '_')}__{v}", folder=FS)
        rows.append(dict(figure='FigS_arrow', level=lv, taxon=t, variable=v, label=LAB[v], in_CLR_set=True, **r))
    return pd.DataFrame(rows)

def insulin_adjustments():
    tr, tq, hp = tdelta('Species', 'Ruthenibacterium lactatiformans'), tdelta('Species', 'Mediterraneibacter_A_155507 torques'), tdelta('Genus', 'Haemophilus_D_735815')
    di = D['delta'].loc[W, 'Insulin'].values.astype(float); Z0 = np.column_stack([age, bmi, arm]); rows = []
    for nm, dx in [('R. lactatiformans', tr), ('M. torques', tq), ('H. parainfluenzae', hp)]:
        others = {'R. lactatiformans': tr, 'M. torques': tq, 'H. parainfluenzae': hp}; r0, p0, n0 = P.prho(dx, di, Z0); rows.append(dict(species=nm, adjustment='age, BMI, arm', rho=r0, P=p0, n=n0))
        for on, od in others.items():
            if on == nm: continue
            r1, p1, n1 = P.prho(dx, di, np.column_stack([Z0, od])); rows.append(dict(species=nm, adjustment=f'age, BMI, arm, Δ {on}', rho=r1, P=p1, n=n1))
        r2, p2, n2 = P.prho(dx, di, np.column_stack([Z0] + [od for on, od in others.items() if on != nm])); rows.append(dict(species=nm, adjustment='age, BMI, arm, Δ both other species', rho=r2, P=p2, n=n2))
    for a_, b_, na, nb in [(hp, tr, 'H. parainfluenzae', 'R. lactatiformans'), (hp, tq, 'H. parainfluenzae', 'M. torques')]:
        r, p = stats.spearmanr(a_, b_); rows.append(dict(species=f'Δ {na} vs Δ {nb}', adjustment='Spearman of the two ΔCLR', rho=r, P=p, n=len(a_)))
    T = pd.DataFrame(rows); write_table(T, '46_insulin_adjustments'); return T

if __name__ == '__main__':
    pd.set_option('display.width', 220)
    T1 = insulin_adjustments(); print(T1.round(3).to_string(index=False))
    G = fig4b(); fig4b(GALLERY_HP, 'Fig4B_alt_gallery_v4_with_H_parainfluenzae'); K = fig4c(); S = supp_candidates()
    write_table(pd.concat([G.assign(figure='Fig4B_gallery_v4'), K.assign(figure='Fig4C_klebsiella'), S]), '46_figure4_pairs')
    print(G.round(3)[['panel', 'taxon', 'label', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta']].to_string(index=False))
    print(K.round(3)[['variable', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta', 'n_cleared_ex', 'n_never_ex', 'P_cleared_vs_never', 'P_cleared_all43']].to_string(index=False))
    print(S.round(3)[['figure', 'taxon', 'label', 'in_CLR_set', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta', 'P_cleared_vs_never', 'P_cleared_all43']].to_string(index=False))
