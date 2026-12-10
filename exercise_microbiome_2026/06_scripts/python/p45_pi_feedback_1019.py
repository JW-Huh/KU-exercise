"""p45_pi_feedback_1019.py — follow-up analyses to the PI feedback of 2026-10-19 on the Figure 4B arrow gallery.

Items (numbers follow the PI's message)
  1  Glucose: the panel variable 'Glucose' is the finger-prick point-of-care value recorded with the lipid panel (raw column Glucose_1/2, mean 106 → 103 mg/dL);
     the laboratory fasting glucose (hexokinase, Cobas; raw column Fasting_glucose_1/2, mean 78 → 80 mg/dL) was renamed Glucose_2nd_assay by prep_inputs.py and its
     dictionary label is swapped.  Here: the two glucose variables compared, and L. eligens re-screened against both (table 45_glucose_check.tsv).
  2  Insulin pair: ΔCLR of M. torques vs R. lactatiformans (Spearman / partial Spearman / sign agreement) and each species' Δρ with Δinsulin before and after
     adjusting for the other species (table 45_insulin_pair.tsv; panel Fig4_alt_insulin_pair).
  3  F. prausnitzii_C: HDL-C vs LDL-C (and TC, TG) side by side; ΔHDL vs ΔLDL among the exercisers (table 45_faecalibacterium_lipids.tsv; arrow panels).
     Asnicar 2021 (PREDICT 1, Fig. 6) favourable / unfavourable species matched to our GTDB taxa and screened (table 45_predict1_match.tsv).
  4  Featured species × every clinical variable (78): C_w, A, Δρ, grouped into fitness / metabolic / immune / body composition / bone / cardiovascular /
     haematology (table 45_featured_crosstable.tsv; heat-table panel Fig4_alt_featured_crosstable).
  5  Body composition: every screened taxon with C_w and Δρ both P < 0.05 (same sign) for a body-composition variable (table 45_bodycomp_consensus.tsv).
  6  Low-prevalence taxa (participant prevalence 15–60 % among the exercisers): agreement-only screen (C_w with exact sign-flip P, n_used ≥ 6) against all 78
     variables, plus presence/absence statistics (status change vs Δ; baseline carriage vs baseline value in all 43), box panels for the top pairs and for
     Klebsiella (tables 45_lowprev_screen.tsv, 45_lowprev_presence.tsv; panels Fig4_alt_lowprev_*).
Statistics follow p41_concordance_v4 (C_w = magnitude-weighted sign agreement, sign-flip P; Δρ = partial Spearman of the changes given age and baseline BMI).
Outputs: 05_output/45_*.tsv; panels in 03_figure_panels/_not_in_figures/p45_feedback_1019/."""
import os, sys, pickle, itertools
from p00_setup import *
from p41_plot_helpers import *
import p41_concordance_v4 as C
from scipy import stats

FOLDER = os.path.join(PANELS, '_not_in_figures', 'p45_feedback_1019'); os.makedirs(FOLDER, exist_ok=True)
D = C.D; subj = D['subj']; W = C.W; ST = C.ST; n = len(W); IDS = list(subj.index)
age = C.age; bmi = C.bmi; arm = (C.ST == 'HIIT').astype(float)      # v5: Δρ is partial given age, BMI and arm (p41d)
ALLV = [v for v in D['clin_vars'] if v in D['delta'].columns]
DIC = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t'); LAB = dict(zip(DIC.Variable, DIC.Label)); DOM = dict(zip(DIC.Variable, DIC.Domain)); UNIT = dict(zip(DIC.Variable, DIC.Unit))
rng = np.random.default_rng(45)
SAMECOL, OPPCOL, GREYC = '#1A7A4C', '#C8382C', '#A6A6A6'
FEATURED = [('Species', 'Lachnospira eligens'), ('Species', 'Mediterraneibacter_A_155507 torques'), ('Species', 'Ruthenibacterium lactatiformans'),
            ('Species', 'Faecalibacterium prausnitzii_C_71358'), ('Species', 'Blautia_A_141781 obeum'), ('Genus', 'Acetatifactor'), ('Genus', 'Klebsiella_724518'),
            ('Genus', 'Lachnospira'), ('Genus', 'Faecalibacterium')]
SHORT = {'Lachnospira eligens': 'L. eligens', 'Mediterraneibacter_A_155507 torques': 'M. torques', 'Ruthenibacterium lactatiformans': 'R. lactatiformans',
         'Faecalibacterium prausnitzii_C_71358': 'F. prausnitzii', 'Blautia_A_141781 obeum': 'B. obeum', 'Acetatifactor': 'Acetatifactor', 'Klebsiella_724518': 'Klebsiella',
         'Lachnospira': 'Lachnospira (genus)', 'Faecalibacterium': 'Faecalibacterium (genus)'}

def _PLACEHOLDER_OK(w): return bool(C._PH.match(w))
DISPLAY = lambda t: t          # p46 replaces this with its display_name()

# ------------------------------------------------------------------ helpers
def tdelta(level, taxon):
    """ΔCLR of the exercisers; 0 when the taxon is absent at both visits (as in p41)."""
    return C.taxon_delta(level, taxon)

def cw_pair(dx, dy, min_used=10):
    """A, C_w with exact (n ≤ 20) / Monte-Carlo sign-flip P for one pair; weights as in p41 (z-scaled |Δ|, winsorised)."""
    dx = np.asarray(dx, float); dy = np.asarray(dy, float); zx, zy = C.zscale(dx), C.zscale(dy)
    ok = np.isfinite(dx) & np.isfinite(dy); s = np.sign(dx) * np.sign(dy); used = ok & (s != 0); nu = int(used.sum()); same = int((s[used] > 0).sum())
    if nu < min_used: return dict(n_used=nu, n_same=same, A=np.nan, P_A=np.nan, C_w=np.nan, P_C=np.nan)
    w = np.sqrt(zx[used] * zy[used]); su = s[used]
    return dict(n_used=nu, n_same=same, A=same / nu, P_A=stats.binomtest(same, nu, 0.5).pvalue, C_w=float((su * w).sum() / w.sum()), P_C=C.flip_p(su, w, rng))

def prho(dx, dy, Z):
    r, p, nn = partial_spearman_block(np.asarray(dx, float)[:, None], np.asarray(dy, float)[:, None], Z); return float(r[0, 0]), float(p[0, 0]), int(nn[0, 0])

def pair_stats(level, taxon, variable, min_used=10, extra=None):
    dx = tdelta(level, taxon); dy = D['delta'].loc[W, variable].values.astype(float)
    Z = np.column_stack([age, bmi, arm] + ([extra] if extra is not None else []))
    r, p, nn = prho(dx, dy, Z); out = cw_pair(dx, dy, min_used); out.update(rho_delta=r, P_delta=p, n_delta=nn); return out

def fisher_ci(r, nn, k=2):
    """approximate 95 % CI of a (partial) correlation via Fisher z with n − 3 − k degrees."""
    if not np.isfinite(r) or nn - 3 - k <= 0: return np.nan, np.nan
    z = np.arctanh(np.clip(r, -0.999, 0.999)); se = 1 / np.sqrt(nn - 3 - k); return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)

def arrow_panel(ax, level, taxon, variable, stats_=None, fs_title=5.8, fs_axis=7.0, fs_tick=5.6, square=True):
    """Arrow plot of one pair in the Fig. 4B style (baseline open → week 12 filled, green = same direction, red = opposite, grey = no change)."""
    Cm = D['clr'][level]; xb, xa = Cm.loc['B' + W, taxon].values, Cm.loc['A' + W, taxon].values
    yb, ya = D['before'].loc[W, variable].values.astype(float), D['after'].loc[W, variable].values.astype(float)
    dx = tdelta(level, taxon); dy = ya - yb; ok = np.isfinite(dy) & np.isfinite(xb) & np.isfinite(xa); s_ = np.sign(dx) * np.sign(dy); w = np.sqrt(C.zscale(dx) * C.zscale(dy))
    for lo_, hi_, setter in [(np.r_[xb[ok], xa[ok]].min(), np.r_[xb[ok], xa[ok]].max(), ax.set_xlim), (np.r_[yb[ok], ya[ok]].min(), np.r_[yb[ok], ya[ok]].max(), ax.set_ylim)]:
        pd_ = 0.06 * (hi_ - lo_ if hi_ > lo_ else 1.0); setter(lo_ - pd_, hi_ + pd_)
    kpt = ax.figure.dpi / 72
    for i in np.argsort(np.where(s_ == 0, -1, w)):
        if not ok[i]: continue
        col = SAMECOL if s_[i] > 0 else OPPCOL if s_[i] < 0 else GREYC; lw = 0.85 if s_[i] != 0 else 0.55
        p0, p1 = ax.transData.transform((xb[i], yb[i])), ax.transData.transform((xa[i], ya[i])); L = np.hypot(*(p1 - p0)) / kpt
        if L > 7: ax.annotate('', xy=(xa[i], ya[i]), xytext=(xb[i], yb[i]), arrowprops=dict(arrowstyle='-|>,head_width=0.18,head_length=0.36', lw=lw, color=col, joinstyle='miter', shrinkA=2.2, shrinkB=2.2), zorder=3 if s_[i] != 0 else 2)
        else: ax.plot([xb[i], xa[i]], [yb[i], ya[i]], color=col, lw=lw, zorder=1.5, solid_capstyle='round')
    for g in ['MICT', 'HIIT']:
        k = (C.GRP.loc[W] == g).values & ok
        ax.scatter(xb[k], yb[k], s=11, facecolor='white', edgecolor=COL[g], lw=0.7, zorder=4); ax.scatter(xa[k], ya[k], s=11, facecolor=COL[g], edgecolor=COL[g], lw=0.5, zorder=4.2)
    r = stats_ or pair_stats(level, taxon, variable)
    f2 = lambda q: f'{q:.2f}'.replace('-0.00', '0.00'); word = 'same' if r['C_w'] > 0 else 'opposite'; cons = int(r['n_same'] if r['C_w'] > 0 else r['n_used'] - r['n_same'])
    title_lines(ax, [f"{word} {cons}/{int(r['n_used'])}: C{{s:w}} {f2(r['C_w'])}, {pf(r['P_C'])}", f"Δρ {f2(r['rho_delta'])}, {pf(r['P_delta'])}"], fs_title)
    xs = taxon_mrt(taxon, ' (CLR)'); fx = fs_axis; _, Wx = mrt(ax, 0, 0, xs, fx, measure=True); aw = ax.get_position().width * ax.figure.get_figwidth() * 72
    if Wx > 1.25 * aw: fx = max(5.0, fx * 1.25 * aw / Wx)
    mrt(ax, 0.5, 0, xs, fx, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=ax.figure, x=0, y=-(fs_tick + 4.5), units='points'))
    lab_ = LAB[variable]; u_ = str(UNIT.get(variable, '')); ax.set_ylabel(lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})', fontsize=fs_axis, labelpad=1.5); ax.tick_params(labelsize=fs_tick, length=2, pad=1.2)
    if square: ax.set_box_aspect(1)
    return r

def single_arrow(level, taxon, variable, name, stats_=None):
    fig = new_fig(62, 64); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.16)[0]); r = arrow_panel(ax, level, taxon, variable, stats_); save_panel(fig, name, folder=FOLDER); return r

# ================================================================== 1. glucose
def item1():
    rows = []
    gp, gl = D['before'].loc[IDS, 'Glucose'].astype(float), D['before'].loc[IDS, 'Glucose_2nd_assay'].astype(float)
    ap, al = D['after'].loc[IDS, 'Glucose'].astype(float), D['after'].loc[IDS, 'Glucose_2nd_assay'].astype(float)
    for lab_, a, b in [('baseline', gp, gl), ('week 12', ap, al), ('change', ap - gp, al - gl)]:
        m = np.isfinite(a) & np.isfinite(b); r, p = stats.spearmanr(a[m], b[m])
        rows.append(dict(item='POC glucose vs laboratory fasting glucose', comparison=lab_, n=int(m.sum()), POC_mean=float(a[m].mean()), lab_mean=float(b[m].mean()),
                         mean_difference_POC_minus_lab=float((a[m] - b[m]).mean()), spearman_rho=r, P=p))
    for v in ['Glucose', 'Glucose_2nd_assay', 'HbA1c', 'Insulin']:
        for lv, t in [('Species', 'Lachnospira eligens'), ('Genus', 'Lachnospira')]:
            r = pair_stats(lv, t, v); rows.append(dict(item=f'{t} vs {v}', comparison=LAB[v], **r))
    T = pd.DataFrame(rows); write_table(T, '45_glucose_check')
    for v in ['Glucose', 'Glucose_2nd_assay', 'HbA1c']: single_arrow('Species', 'Lachnospira eligens', v, f'Fig4_alt_L_eligens__{v}')
    return T

# ================================================================== 2. insulin pair
TQ, RL = ('Species', 'Mediterraneibacter_A_155507 torques'), ('Species', 'Ruthenibacterium lactatiformans')
def item2():
    dt, dr = tdelta(*TQ), tdelta(*RL); di = D['delta'].loc[W, 'Insulin'].values.astype(float); Z0 = np.column_stack([age, bmi, arm]); rows = []
    r, p = stats.spearmanr(dt, dr); rows.append(dict(quantity='ΔCLR M. torques vs ΔCLR R. lactatiformans, Spearman', n=n, estimate=r, P=p))
    r, p, nn = prho(dt, dr, Z0); rows.append(dict(quantity='ΔCLR M. torques vs ΔCLR R. lactatiformans, partial Spearman | age, BMI', n=nn, estimate=r, P=p))
    a = cw_pair(dt, dr); rows.append(dict(quantity='ΔCLR M. torques vs ΔCLR R. lactatiformans, sign agreement C_w (same n/used)', n=a['n_used'], estimate=a['C_w'], P=a['P_C'], note=f"same {a['n_same']}/{a['n_used']}"))
    for lab_, S in [('baseline, 28 exercisers', 'B'), ('week 12, 28 exercisers', 'A')]:
        x, y = D['clr']['Species'].loc[S + W, TQ[1]].values, D['clr']['Species'].loc[S + W, RL[1]].values; r, p = stats.spearmanr(x, y); rows.append(dict(quantity=f'CLR M. torques vs CLR R. lactatiformans, cross-sectional ({lab_})', n=n, estimate=r, P=p))
    x, y = D['clr']['Species'].loc[:, TQ[1]].values, D['clr']['Species'].loc[:, RL[1]].values; r, p = stats.spearmanr(x, y); rows.append(dict(quantity='CLR M. torques vs CLR R. lactatiformans, cross-sectional (86 samples)', n=86, estimate=r, P=p))
    EST = {}
    for nm, dx, other in [('M. torques', dt, dr), ('R. lactatiformans', dr, dt)]:
        r0, p0, n0 = prho(dx, di, Z0); r1, p1, n1 = prho(dx, di, np.column_stack([Z0, other])); EST[nm] = (r0, p0, n0, r1, p1, n1)
        rows.append(dict(quantity=f'Δρ {nm} – Δinsulin | age, BMI', n=n0, estimate=r0, P=p0)); rows.append(dict(quantity=f'Δρ {nm} – Δinsulin | age, BMI, Δ other species', n=n1, estimate=r1, P=p1))
    # joint rank regression of Δinsulin on both species (ranks residualised on age, BMI ranks) — standardised slopes
    R = lambda v: stats.rankdata(v); Zr = np.column_stack([np.ones(n), R(age), R(bmi)]); E = lambda v: R(v) - Zr @ np.linalg.lstsq(Zr, R(v), rcond=None)[0]
    X = np.column_stack([E(dt), E(dr)]); y = E(di); be, se, pv, df = ols(y, np.column_stack([np.ones(n), X]))
    for k, nm in [(1, 'M. torques'), (2, 'R. lactatiformans')]: rows.append(dict(quantity=f'joint rank model Δinsulin ~ both species | age, BMI: {nm} slope (rank units)', n=n, estimate=be[k], P=pv[k], note=f'SE {se[k]:.3f}'))
    # sum of the two species (mean ΔCLR) as a composite
    rs, ps, ns = prho((dt + dr) / 2, di, Z0); rows.append(dict(quantity='Δρ mean(ΔCLR M. torques, ΔCLR R. lactatiformans) – Δinsulin | age, BMI', n=ns, estimate=rs, P=ps))
    T = pd.DataFrame(rows); write_table(T, '45_insulin_pair')
    # ---- figure: A scatter of the two ΔCLR; B Δρ with insulin before/after mutual adjustment
    fig = new_fig(120, 62); gs = fig.add_gridspec(1, 2, left=0.09, right=0.98, top=0.78, bottom=0.19, wspace=0.55, width_ratios=[1, 1.05])
    ax = fig.add_subplot(gs[0]); ok = np.isfinite(dt) & np.isfinite(dr)
    lim = np.nanmax(np.abs(np.r_[dt, dr])) * 1.1; ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_box_aspect(1)
    ax.axhline(0, color='#CCCCCC', lw=0.5, zorder=0); ax.axvline(0, color='#CCCCCC', lw=0.5, zorder=0)
    for g in ['MICT', 'HIIT']:
        k = (C.GRP.loc[W] == g).values; ax.scatter(dt[k], dr[k], s=13, facecolor=COL[g], edgecolor='white', lw=0.4, zorder=3, label=g)
    agree = np.sign(dt) * np.sign(dr) > 0
    for q, col_ in [((dt > 0) & (dr > 0), SAMECOL), ((dt < 0) & (dr < 0), SAMECOL)]: pass
    rA = rows[0]; rP = rows[1]; aC = rows[2]
    title_lines(ax, [f"same {a['n_same']}/{a['n_used']}: C{{s:w}} {a['C_w']:.2f}, {pf(a['P_C'])}", f"ρ {rA['estimate']:.2f}, {pf(rA['P'])}; partial ρ {rP['estimate']:.2f}, {pf(rP['P'])}"], 5.8)
    ax.tick_params(labelsize=5.6, length=2, pad=1.2)
    mrt(ax, 0.5, 0, taxon_mrt(TQ[1], ' (ΔCLR)'), 6.4, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, x=0, y=-(5.6 + 4.5), units='points'))
    mrt(ax, 0, 0.5, taxon_mrt(RL[1], ' (ΔCLR)'), 6.4, ha='center', va='bottom', rotation=90, transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, x=-(5.6 + 12), y=0, units='points'))
    ax.legend(loc='upper left', fontsize=5.4, frameon=False, handletextpad=0.3, borderaxespad=0.2)
    ax2 = fig.add_subplot(gs[1]); ys = [3, 2, 0.8, -0.2]; labels = []
    for i, (nm, (r0, p0, n0, r1, p1, n1)) in enumerate(EST.items()):
        for j, (rr, pp, nn_, lab2, col_) in enumerate([(r0, p0, n0, 'age, BMI', '#4B3F8F'), (r1, p1, n1, '+ Δ other species', '#B5522F')]):
            y = ys[2 * i + j]; lo, hi = fisher_ci(rr, nn_, 2 + j); ax2.plot([lo, hi], [y, y], color=col_, lw=1.0, solid_capstyle='butt'); ax2.scatter([rr], [y], s=18, color=col_, zorder=3)
            mrt(ax2, 0.99, y, f'{rr:.2f}, {pf(pp)}', 5.2, ha='left', va='center', transform=matplotlib.transforms.blended_transform_factory(ax2.transAxes, ax2.transData), color=col_)
            labels.append((y, nm, lab2))
    ax2.axvline(0, color='#BBBBBB', lw=0.5, zorder=0); ax2.set_xlim(-0.35, 1.0); ax2.set_ylim(-0.9, 3.7); ax2.set_yticks([]); ax2.spines['left'].set_visible(False)
    ax2.tick_params(labelsize=5.6, length=2, pad=1.2); ax2.set_xlabel('partial Spearman Δρ with Δ insulin (95% CI)', fontsize=6.2, labelpad=2)
    for y, nm, lab2 in labels: rich_text(ax2, -0.37, y, [(nm, True), (f'  | {lab2}', False)], ha='right', va='center', fontsize=5.4)
    fig.text(0.5, 0.99, 'Do the two insulin-linked species carry one signal or two?', ha='center', va='top', fontsize=6.8)
    save_panel(fig, 'Fig4_alt_insulin_pair', folder=FOLDER); return T

# ================================================================== 3. Faecalibacterium: HDL vs LDL; PREDICT 1 match
def item3():
    rows = []
    for lv, t in [('Species', 'Faecalibacterium prausnitzii_C_71358'), ('Genus', 'Faecalibacterium')]:
        for v in ['HDL', 'LDL', 'TC', 'TG', 'FFA']: r = pair_stats(lv, t, v); rows.append(dict(taxon=t, level=lv, variable=v, label=LAB[v], **r))
    dh, dl = D['delta'].loc[W, 'HDL'].values.astype(float), D['delta'].loc[W, 'LDL'].values.astype(float); m = np.isfinite(dh) & np.isfinite(dl)
    r, p = stats.spearmanr(dh[m], dl[m]); a = cw_pair(dh, dl)
    rows.append(dict(taxon='ΔHDL-C vs ΔLDL-C (exercisers)', level='clinical', variable='HDL~LDL', label='Spearman of changes', n_used=int(m.sum()), rho_delta=r, P_delta=p, C_w=a['C_w'], P_C=a['P_C'], n_same=a['n_same'], A=a['A'], P_A=a['P_A']))
    dh43, dl43 = D['delta'].loc[IDS, 'HDL'].values.astype(float), D['delta'].loc[IDS, 'LDL'].values.astype(float); m = np.isfinite(dh43) & np.isfinite(dl43); r, p = stats.spearmanr(dh43[m], dl43[m])
    rows.append(dict(taxon='ΔHDL-C vs ΔLDL-C (all 43)', level='clinical', variable='HDL~LDL', label='Spearman of changes', n_used=int(m.sum()), rho_delta=r, P_delta=p))
    # does F. prausnitzii keep its LDL / HDL association when the other lipid is adjusted for?
    dx = tdelta('Species', 'Faecalibacterium prausnitzii_C_71358')
    for v, o in [('HDL', 'LDL'), ('LDL', 'HDL')]:
        r1, p1, n1 = prho(dx, D['delta'].loc[W, v].values.astype(float), np.column_stack([age, bmi, arm, D['delta'].loc[W, o].values.astype(float)]))
        rows.append(dict(taxon='Faecalibacterium prausnitzii_C_71358', level='Species', variable=v, label=f'{LAB[v]} | age, BMI, Δ{LAB[o]}', rho_delta=r1, P_delta=p1, n_used=n1))
    T = pd.DataFrame(rows); write_table(T, '45_faecalibacterium_lipids')
    for v in ['HDL', 'LDL', 'TC']: single_arrow('Species', 'Faecalibacterium prausnitzii_C_71358', v, f'Fig4_alt_F_prausnitzii__{v}')
    # ---- PREDICT 1 (Asnicar 2021, Fig. 6): 30 species, matched to our taxa by name
    P1 = [('R. lactatiformans', 'unfavourable', 'Species', 'Ruthenibacterium lactatiformans'), ('C. leptum', 'unfavourable', 'Species', 'Clostridium_A leptum'),
          ('E. coli', 'unfavourable', 'Genus', 'Escherichia_710834'), ('Collinsella intestinalis', 'unfavourable', 'Genus', 'Collinsella'), ('E. lenta', 'unfavourable', 'Species', 'Eggerthella lenta'),
          ('A. colihominis', 'unfavourable', 'Genus', 'Anaerotruncus'), ('C. innocuum', 'unfavourable', 'Species', 'Clostridium_AQ innocuum'), ('C. bolteae / C. symbiosum', 'unfavourable', 'Genus', 'Enterocloster'),
          ('F. prausnitzii', 'favourable', 'Species', 'Faecalibacterium prausnitzii_C_71358'), ('E. eligens', 'favourable', 'Species', 'Lachnospira eligens'), ('Romboutsia ilealis', 'favourable', 'Species', 'Romboutsia_B ilealis'),
          ('H. parainfluenzae', 'favourable', 'Genus', 'Haemophilus_D_735815'), ('V. dispar / V. atypica / V. infantium', 'favourable', 'Genus', 'Veillonella_A'), ('Roseburia sp. CAG:182', 'favourable', 'Genus', 'Roseburia'),
          ('P. copri', 'favourable', 'Species', 'Prevotella copri'), ('R. torques (Fig. 3c, BMI)', 'unfavourable', 'Species', 'Mediterraneibacter_A_155507 torques'), ('B. hydrogenotrophica (genus proxy)', 'unfavourable', 'Genus', 'Blautia_A_141781')]
    MARK = ['Insulin', 'Glucose_2nd_assay', 'HbA1c', 'HDL', 'LDL', 'TG', 'TC', 'Body_fat_mass', 'Body_fat_pct', 'Waist_circumference', 'BMI', 'CRP', 'IL_6', 'TNF_alpha', 'Fibrinogen', 'VO2peak']
    rows = []
    for p1name, cls, lv, t in P1:
        cnt = D['counts'][lv]; prev = float(((cnt.loc[t, 'B' + W].values > 0) | (cnt.loc[t, 'A' + W].values > 0)).mean()); mr = float(100 * D['rel'][lv].loc[list('B' + W) + list('A' + W), t].mean())
        in_clr = t in D['clr'][lv].columns
        for v in MARK:
            if not in_clr: rows.append(dict(predict1=p1name, predict1_class=cls, taxon=t, level=lv, prevalence_ex=prev, mean_rel_pct=mr, in_CLR_set=False, variable=v, label=LAB[v])); continue
            r = pair_stats(lv, t, v, min_used=6); rows.append(dict(predict1=p1name, predict1_class=cls, taxon=t, level=lv, prevalence_ex=prev, mean_rel_pct=mr, in_CLR_set=True, variable=v, label=LAB[v], **r))
    M = pd.DataFrame(rows); M['both_P05'] = (M.P_C < 0.05) & (M.P_delta < 0.05) & (np.sign(M.C_w) == np.sign(M.rho_delta)); M['either_P05'] = (M.P_C < 0.05) | (M.P_delta < 0.05)
    write_table(M.sort_values(['predict1_class', 'predict1', 'P_C']), '45_predict1_match'); return T, M

# ================================================================== 4. featured species × all variables
DOMAIN_ORDER = ['Fitness', 'Metabolic', 'Inflammation/adipokines', 'Body composition', 'Bone', 'Cardiovascular', 'Hematology']
PERSPECTIVE = {'Fitness': 'exercise effect', 'Metabolic': 'metabolic', 'Inflammation/adipokines': 'immune / inflammation', 'Hematology': 'immune / haematology', 'Body composition': 'body composition', 'Bone': 'bone', 'Cardiovascular': 'cardiovascular'}
def item4():
    rows = []
    for lv, t in FEATURED:
        for v in ALLV:
            r = pair_stats(lv, t, v); rows.append(dict(taxon=t, short=SHORT[t], level=lv, variable=v, label=LAB[v], domain=DOM[v], perspective=PERSPECTIVE.get(DOM[v], DOM[v]), **r))
    T = pd.DataFrame(rows); T['both_P05'] = (T.P_C < 0.05) & (T.P_delta < 0.05) & (np.sign(T.C_w) == np.sign(T.rho_delta)); T['C_only_P05'] = (T.P_C < 0.05) & ~T.both_P05; T['delta_only_P05'] = (T.P_delta < 0.05) & ~T.both_P05
    T['score'] = -np.log10(T.P_C.clip(1e-6)) - np.log10(T.P_delta.clip(1e-6)); write_table(T.sort_values(['taxon', 'score'], ascending=[True, False]), '45_featured_crosstable')
    # ---- heat-table: rows = featured taxa, columns = variables grouped by domain; colour = C_w, marker = significance class
    V = [v for d in DOMAIN_ORDER for v in ALLV if DOM[v] == d]; TX = [t for _, t in FEATURED[:7]]
    fig = new_fig(240, 68); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.11, right=0.985, top=0.82, bottom=0.34)[0])
    M = T.pivot(index='taxon', columns='variable', values='C_w').loc[TX, V].values; PC = T.pivot(index='taxon', columns='variable', values='P_C').loc[TX, V].values; PDm = T.pivot(index='taxon', columns='variable', values='P_delta').loc[TX, V].values; RD = T.pivot(index='taxon', columns='variable', values='rho_delta').loc[TX, V].values
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list('cw', [OPPCOL, '#F7F7F7', SAMECOL]); ax.imshow(M, cmap=cmap, vmin=-1, vmax=1, aspect='auto', interpolation='nearest')
    for i in range(len(TX)):
        for j in range(len(V)):
            pc, pdd, cw, rd = PC[i, j], PDm[i, j], M[i, j], RD[i, j]
            if not np.isfinite(pc): ax.text(j, i, '·', ha='center', va='center', fontsize=5, color='#999999'); continue
            both = pc < 0.05 and pdd < 0.05 and np.sign(cw) == np.sign(rd)
            if both: ax.scatter(j, i, s=16, marker='o', facecolor='black', edgecolor='none', zorder=3)
            elif pc < 0.05: ax.scatter(j, i, s=16, marker='o', facecolor='none', edgecolor='black', lw=0.6, zorder=3)
            elif pdd < 0.05: ax.scatter(j, i, s=12, marker='^', facecolor='none', edgecolor='black', lw=0.5, zorder=3)
            elif pc < 0.10 or pdd < 0.10: ax.text(j, i, '*', ha='center', va='center', fontsize=5.5, color='black', zorder=3)
    ax.set_xticks(range(len(V))); ax.set_xticklabels([LAB[v] for v in V], rotation=90, fontsize=4.4); ax.set_yticks(range(len(TX))); ax.set_yticklabels([''] * len(TX))
    for i, t in enumerate(TX): rich_text(ax, -0.6, i, t, ha='right', va='center', fontsize=5.4)
    ax.tick_params(length=0, pad=1.5); [s.set_visible(False) for s in ax.spines.values()]
    x0 = 0
    for d in DOMAIN_ORDER:
        k = sum(DOM[v] == d for v in V)
        if k == 0: continue
        ax.plot([x0 - 0.5, x0 + k - 0.5], [-0.75, -0.75], color='#444444', lw=0.7, clip_on=False); ax.text(x0 + k / 2 - 0.5, -0.95, PERSPECTIVE[d], ha='center', va='bottom', fontsize=5.2)
        if x0: ax.axvline(x0 - 0.5, color='white', lw=1.2)
        x0 += k
    h = [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='black', mec='none', ms=3.6, label='Cw and Δρ both P < 0.05, same sign'), matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='none', mec='black', ms=3.6, label='Cw P < 0.05 only'),
         matplotlib.lines.Line2D([], [], marker='^', ls='none', mfc='none', mec='black', ms=3.2, label='Δρ P < 0.05 only'), matplotlib.lines.Line2D([], [], marker='$*$', ls='none', mec='black', mfc='black', ms=4, label='either P < 0.10')]
    fig.legend(handles=h, loc='lower center', ncol=4, fontsize=5.2, frameon=False, bbox_to_anchor=(0.45, 0.0), handletextpad=0.4, columnspacing=1.6)
    cax = fig.add_axes([0.86, 0.025, 0.08, 0.022]); cb = matplotlib.colorbar.ColorbarBase(cax, cmap=cmap, norm=matplotlib.colors.Normalize(-1, 1), orientation='horizontal'); cb.set_ticks([-1, 0, 1]); cax.tick_params(labelsize=4.8, length=1.5, pad=1); cax.set_title('Cw (green same, red opposite)', fontsize=4.8, pad=1.5)
    save_panel(fig, 'Fig4_alt_featured_crosstable', folder=FOLDER); return T

# ================================================================== 5. body composition consensus
BODY = ['Weight', 'BMI', 'Body_fat_mass', 'Body_fat_pct', 'Fat_free_mass', 'Muscle_mass', 'Skeletal_muscle_mass', 'Waist_circumference', 'Hip_circumference', 'WHR']
def item5():
    rows = []
    for _, tr in C.TAXA.iterrows():
        dx = C.DX[:, _]
        for v in BODY:
            dy = D['delta'].loc[W, v].values.astype(float); a = cw_pair(dx, dy); r, p, nn = prho(dx, dy, np.column_stack([age, bmi, arm]))
            rows.append(dict(level=tr.level, taxon=tr.taxon, prevalence=tr.prevalence, mean_rel_pct=tr.mean_rel_pct, variable=v, label=LAB[v], **a, rho_delta=r, P_delta=p))
    T = pd.DataFrame(rows); T['both_P05'] = (T.P_C < 0.05) & (T.P_delta < 0.05) & (np.sign(T.C_w) == np.sign(T.rho_delta)); T['score'] = -np.log10(T.P_C.clip(1e-6)) - np.log10(T.P_delta.clip(1e-6))
    write_table(T.sort_values('score', ascending=False), '45_bodycomp_screen'); S = T[T.both_P05].sort_values('score', ascending=False); write_table(S, '45_bodycomp_consensus')
    for v in ['Body_fat_mass', 'Body_fat_pct', 'Weight', 'Muscle_mass']: single_arrow('Genus', 'Acetatifactor', v, f'Fig4_alt_Acetatifactor__{v}')
    return T, S

# ================================================================== 6. low-prevalence taxa: agreement-only screen + presence / absence
LP_LO, LP_HI, LP_MIN_USED = 0.15, 0.60, 6
def detection(level, taxon, which='rare'):
    cnt = D[which][level]; return cnt.loc[taxon, ['B' + i for i in IDS]].values > 0, cnt.loc[taxon, ['A' + i for i in IDS]].values > 0
def item6():
    ex = np.isin(subj.Group.values, ['MICT', 'HIIT']); rows = []; PR = []
    for lv in ['Genus', 'Species']:
        cnt = D['rare'][lv]
        for t in cnt.index:
            if not C.named(t): continue
            b, a = detection(lv, t); prev_ex = float((b | a)[ex].mean()); prev_all = float((b | a).mean())
            if not (LP_LO <= prev_ex < LP_HI): continue
            mr = float(100 * D['rel'][lv].loc[list('B' + W) + list('A' + W), t].mean())
            PR.append(dict(level=lv, taxon=t, prevalence_ex=prev_ex, prevalence_all=prev_all, mean_rel_pct=mr, in_CLR_set=t in D['clr'][lv].columns))
    PR = pd.DataFrame(PR)
    for _, tr in PR.iterrows():
        lv, t = tr.level, tr.taxon; b, a = detection(lv, t); bx, ax_ = b[ex], a[ex]
        if tr.in_CLR_set: dx = tdelta(lv, t)
        else: dx = (ax_.astype(float) - bx.astype(float))                      # pure presence / absence change when the taxon is outside the CLR set
        status = np.where(bx & ax_, 'present both', np.where(~bx & ax_, 'acquired', np.where(bx & ~ax_, 'cleared', 'absent both')))
        for v in ALLV:
            dy = D['delta'].loc[W, v].values.astype(float); a_ = cw_pair(dx, dy, LP_MIN_USED)
            # categorical: among women whose detection status changed, does Δy go the same way as the status change (acquired = +, cleared = −)?
            ch = (status == 'acquired') | (status == 'cleared'); sgn = np.where(status == 'acquired', 1.0, np.where(status == 'cleared', -1.0, 0.0)); dd = sgn * np.sign(dy); u = ch & np.isfinite(dy) & (dd != 0)
            cat_same = int((dd[u] > 0).sum()); cat_used = int(u.sum()); cat_P = stats.binomtest(cat_same, cat_used, 0.5).pvalue if cat_used >= 5 else np.nan
            # Mann–Whitney of Δy: acquired vs cleared (needs >= 3 each)
            A_, Cl = dy[(status == 'acquired') & np.isfinite(dy)], dy[(status == 'cleared') & np.isfinite(dy)]; mw = stats.mannwhitneyu(A_, Cl)[1] if len(A_) >= 3 and len(Cl) >= 3 else np.nan
            rows.append(dict(level=lv, taxon=t, prevalence_ex=tr.prevalence_ex, prevalence_all=tr.prevalence_all, mean_rel_pct=tr.mean_rel_pct, in_CLR_set=tr.in_CLR_set, variable=v, label=LAB[v], domain=DOM[v],
                             n_acquired=int((status == 'acquired').sum()), n_cleared=int((status == 'cleared').sum()), n_present_both=int((status == 'present both').sum()), n_absent_both=int((status == 'absent both').sum()),
                             **a_, cat_same=cat_same, cat_used=cat_used, P_cat=cat_P, median_delta_acquired=np.median(A_) if len(A_) else np.nan, median_delta_cleared=np.median(Cl) if len(Cl) else np.nan, P_MW_acq_vs_clr=mw))
    T = pd.DataFrame(rows); T['q_C'] = bh(T.P_C.values); T['score'] = -np.log10(T.P_C.clip(1e-6))
    write_table(T.sort_values('P_C'), '45_lowprev_screen')
    # ---- baseline carriage (all 43) vs baseline value; and clearance / acquisition vs Δ (all 43, exercise-adjusted model as in p44)
    rows = []
    for _, tr in PR.iterrows():
        lv, t = tr.level, tr.taxon; b, a = detection(lv, t)
        for v in ALLV:
            yb = D['before'].loc[IDS, v].values.astype(float); dy = D['delta'].loc[IDS, v].values.astype(float); m = np.isfinite(yb)
            P_base = stats.mannwhitneyu(yb[m & b], yb[m & ~b])[1] if (m & b).sum() >= 4 and (m & ~b).sum() >= 4 else np.nan
            cl, acq = b & ~a, ~b & a; X = np.column_stack([np.ones(43), cl.astype(float), acq.astype(float), ex.astype(float), yb, bmi_all]); k = np.isfinite(dy) & np.isfinite(X).all(1)
            if k.sum() >= 15 and cl[k].sum() >= 3 and acq[k].sum() >= 3:
                be, se, pv, df = ols(dy[k], X[k]); b_cl, p_cl, b_acq, p_acq = be[1], pv[1], be[2], pv[2]
            else: b_cl = p_cl = b_acq = p_acq = np.nan
            rows.append(dict(level=lv, taxon=t, prevalence_all=tr.prevalence_all, variable=v, label=LAB[v], domain=DOM[v], n_carrier=int((m & b).sum()), n_noncarrier=int((m & ~b).sum()), median_carrier=np.median(yb[m & b]) if (m & b).any() else np.nan,
                             median_noncarrier=np.median(yb[m & ~b]) if (m & ~b).any() else np.nan, P_baseline_MW=P_base, n_cleared=int(cl.sum()), n_acquired=int(acq.sum()), beta_cleared=b_cl, P_cleared=p_cl, beta_acquired=b_acq, P_acquired=p_acq))
    B = pd.DataFrame(rows); write_table(B.sort_values('P_baseline_MW'), '45_lowprev_presence'); return PR, T, B
bmi_all = D['before'].BMI.loc[IDS].values.astype(float)

def box_panel(ax, level, taxon, variable, fs=5.4, who='exercisers', groups=None):
    """Δ variable by detection status (absent both / acquired / cleared / present both) — exercisers (or all 43), rarefied detection.
    groups: subset of the four statuses to show (e.g. ['absent both', 'cleared']; the others are counted but not drawn)."""
    b, a = detection(level, taxon); ids = np.array(IDS); ex = np.isin(subj.Group.values, ['MICT', 'HIIT']); sel = ex if who == 'exercisers' else np.ones(43, bool)
    dy = D['delta'].loc[IDS, variable].values.astype(float); grp = subj.Group.values
    status = np.where(b & a, 'present\nboth', np.where(~b & a, 'acquired', np.where(b & ~a, 'cleared', 'absent\nboth'))); order = [o for o in ['absent\nboth', 'acquired', 'cleared', 'present\nboth'] if groups is None or o.replace('\n', ' ') in groups]; colr = {'absent\nboth': '#9E9E9E', 'acquired': '#B5522F', 'cleared': '#4F7FA8', 'present\nboth': '#6B5B95'}
    for x, s_ in enumerate(order):
        m = sel & (status == s_) & np.isfinite(dy); v = dy[m]
        if len(v) >= 3:
            q1, med, q3 = np.percentile(v, [25, 50, 75]); ax.add_patch(matplotlib.patches.Rectangle((x - 0.26, q1), 0.52, q3 - q1, facecolor=colr[s_], alpha=0.16, edgecolor=colr[s_], lw=0.6, zorder=2)); ax.plot([x - 0.26, x + 0.26], [med, med], color=colr[s_], lw=1.1, zorder=3)
        jit = np.random.default_rng(7).uniform(-0.12, 0.12, len(v))
        for g in ['Control', 'MICT', 'HIIT']:
            k = (grp[m] == g); ax.scatter(x + jit[k], v[k], s=8, facecolor=COL[g], edgecolor='none', alpha=0.9, zorder=4)
        ax.text(x, 1.0, f'n = {int(m.sum())}', ha='center', va='bottom', fontsize=4.6, transform=matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes), color='#555555')
    ax.axhline(0, color='#CCCCCC', lw=0.5, zorder=0); ax.set_xlim(-0.6, len(order) - 0.4); ax.set_xticks(range(len(order))); ax.set_xticklabels(order, fontsize=4.9); ax.tick_params(axis='y', labelsize=5.2, length=2, pad=1.2); ax.tick_params(axis='x', length=0, pad=2)
    lab_ = LAB[variable]; u_ = str(UNIT.get(variable, '')); ax.set_ylabel('Δ ' + (lab_ if f'({u_})' in lab_ or not u_ or u_ == 'nan' else f'{lab_} ({u_})'), fontsize=5.8, labelpad=1.5)
    rich_text(ax, 0.5, 1.09, taxon_runs(DISPLAY(taxon)) + [(f' — {who}', False)], ha='center', va='bottom', fontsize=5.6, transform=ax.transAxes)

def lowprev_panels(T, top=12):
    S = T[(T.P_C < 0.05)].sort_values('P_C').drop_duplicates(['taxon', 'variable']).head(top)
    for k_, r in S.iterrows():
        fig = new_fig(60, 52); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.80, bottom=0.17)[0]); box_panel(ax, r.level, r.taxon, r.variable)
        title_lines(ax, [f"agreement {int(r.n_same)}/{int(r.n_used)}: C{{s:w}} {r.C_w:.2f}, {pf(r.P_C)}" + (f";  status-change {int(r.cat_same)}/{int(r.cat_used)}, {pf(r.P_cat)}" if np.isfinite(r.P_cat) else '')], 5.2, pad=14)
        save_panel(fig, f"Fig4_alt_lowprev_{r.taxon.replace(' ', '_')}__{r.variable}", folder=FOLDER)

def klebsiella_panels():
    for v in ['IL_6', 'Fibrinogen', 'CRP', 'TNF_alpha', 'Monocyte', 'FMD']:
        fig = new_fig(118, 52); gs = fig.add_gridspec(1, 2, left=0.1, right=0.98, top=0.80, bottom=0.17, wspace=0.45)
        for j, who in enumerate(['exercisers', 'all 43']): ax = fig.add_subplot(gs[j]); box_panel(ax, 'Genus', 'Klebsiella_724518', v, who=who)
        save_panel(fig, f'Fig4_alt_Klebsiella_status__{v}', folder=FOLDER)

if __name__ == '__main__':
    print('1. glucose'); T1 = item1(); print(T1.round(3).to_string(index=False))
    print('2. insulin pair'); T2 = item2(); print(T2.round(3).to_string(index=False))
    print('3. Faecalibacterium / PREDICT 1'); T3, M3 = item3(); print(T3.round(3).to_string(index=False)); print(M3[M3.either_P05].round(3)[['predict1', 'predict1_class', 'taxon', 'label', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta']].to_string(index=False))
    print('4. featured cross-table'); T4 = item4(); print(T4[(T4.P_C < 0.05) | (T4.P_delta < 0.05)].sort_values(['taxon', 'score'], ascending=[True, False]).round(3)[['short', 'label', 'perspective', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta', 'both_P05']].to_string(index=False))
    print('5. body composition'); T5, S5 = item5(); print(S5.round(3)[['taxon', 'label', 'mean_rel_pct', 'n_same', 'n_used', 'C_w', 'P_C', 'rho_delta', 'P_delta']].to_string(index=False))
    print('6. low prevalence'); PR6, T6, B6 = item6(); print(len(PR6), 'taxa'); print(T6.sort_values('P_C').head(40).round(3)[['taxon', 'prevalence_ex', 'mean_rel_pct', 'label', 'n_acquired', 'n_cleared', 'n_same', 'n_used', 'C_w', 'P_C', 'q_C', 'cat_same', 'cat_used', 'P_cat', 'P_MW_acq_vs_clr']].to_string(index=False))
    lowprev_panels(T6); klebsiella_panels()
    pickle.dump(dict(T1=T1, T2=T2, T3=T3, M3=M3, T4=T4, T5=T5, S5=S5, PR6=PR6, T6=T6, B6=B6), open(f'{OUT}/_p45.pkl', 'wb'))

# ================================================================== 6b. presence / absence group comparisons (no permutations)
def item6b(PR):
    """Exercisers: Δy of women who cleared the taxon vs never-carriers (absent at both visits) and vs persistent carriers (Mann–Whitney);
    all 43: OLS Δy ~ cleared + exercise + baseline y + BMI (women who acquired the taxon excluded when fewer than 3, otherwise an 'acquired' term is added).
    Balanced taxa (≥ 3 acquired and ≥ 3 cleared among the exercisers) are flagged: only for them is the sign agreement not just the shared exercise shift."""
    ex = np.isin(subj.Group.values, ['MICT', 'HIIT']); rows = []
    for _, tr in PR.iterrows():
        lv, t = tr.level, tr.taxon; b, a = detection(lv, t); cl, acq, pb, ab = b & ~a, ~b & a, b & a, ~b & ~a
        for v in ALLV:
            dy = D['delta'].loc[IDS, v].values.astype(float); yb = D['before'].loc[IDS, v].values.astype(float); f = np.isfinite(dy)
            g = lambda m: dy[m & ex & f]
            A_, N_, P_, Q_ = g(cl), g(ab), g(pb), g(acq)
            mw = lambda x, y: stats.mannwhitneyu(x, y)[1] if len(x) >= 3 and len(y) >= 3 else np.nan
            keep = f & np.isfinite(yb) & np.isfinite(bmi_all) & (~acq if acq.sum() < 3 else np.ones(43, bool))
            X = np.column_stack([np.ones(43), cl.astype(float), ex.astype(float), yb, bmi_all] + ([acq.astype(float)] if acq.sum() >= 3 else []))
            if keep.sum() >= 15 and cl[keep].sum() >= 4 and (~cl[keep]).sum() >= 4:
                be, se, pv, df = ols(dy[keep], X[keep]); b_cl, p_cl = be[1], pv[1]
            else: b_cl = p_cl = np.nan
            rows.append(dict(level=lv, taxon=t, prevalence_ex=tr.prevalence_ex, prevalence_all=tr.prevalence_all, mean_rel_pct=tr.mean_rel_pct, variable=v, label=LAB[v], domain=DOM[v],
                             balanced=bool((acq & ex).sum() >= 3 and (cl & ex).sum() >= 3), n_cleared_ex=len(A_), n_never_ex=len(N_), n_persist_ex=len(P_), n_acquired_ex=len(Q_),
                             median_d_cleared=np.median(A_) if len(A_) else np.nan, median_d_never=np.median(N_) if len(N_) else np.nan, median_d_persist=np.median(P_) if len(P_) else np.nan, median_d_acquired=np.median(Q_) if len(Q_) else np.nan,
                             P_cleared_vs_never=mw(A_, N_), P_cleared_vs_persist=mw(A_, P_), P_acquired_vs_never=mw(Q_, N_), P_cleared_vs_rest=mw(A_, np.r_[N_, P_, Q_]),
                             n_model=int(keep.sum()), beta_cleared_all43=b_cl, P_cleared_all43=p_cl))
    G = pd.DataFrame(rows); write_table(G.sort_values('P_cleared_vs_never'), '45_lowprev_groups'); return G

def group_panels(G, top=10):
    """Box panels (Δ by detection status, exercisers) for the presence/absence hits: ≥ 5 women cleared, ≥ 5 never carried, Mann–Whitney P < 0.02."""
    S = G[(G.n_cleared_ex >= 5) & (G.n_never_ex >= 5) & (G.P_cleared_vs_never < 0.02)].sort_values('P_cleared_vs_never')
    S = S[~S.taxon.str.contains('Unclassified')].drop_duplicates(['taxon', 'variable']); S = S[S.level == 'Species'].head(top) if (S.level == 'Species').sum() >= top else S.head(top)
    for _, r in S.iterrows():
        fig = new_fig(60, 52); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.80, bottom=0.17)[0]); box_panel(ax, r.level, r.taxon, r.variable)
        title_lines(ax, [f"cleared vs never: {pf(r.P_cleared_vs_never)};  all 43 model: β {r.beta_cleared_all43:.2g}, {pf(r.P_cleared_all43)}"], 5.2, pad=14)
        save_panel(fig, f"Fig4_alt_lowprev_{r.taxon.replace(' ', '_')}__{r.variable}", folder=FOLDER)
    return S
