"""p02_clinical.py — clinical response: ANCOVA contrasts for 78 variables (+ derived composites), paired
within-group tests, Gower trajectories, a-priori composite indices, and the Figure 1 panels."""
import pickle
from p00_setup import *
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpecFromSubplotSpec

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb'))
subj, dic = D['subj'], D['dic']
before, after, delta = D['before'].copy(), D['after'].copy(), D['delta'].copy()
ids = subj.index
grp = subj.Group.reindex(ids)

# ---------------------------------------------------------------- derived variables used for display
def add_derived(df):
    df = df.copy()
    df['Grip_mean'] = df[['Grip_strength_R', 'Grip_strength_L']].mean(axis=1)
    df['PWV_mean'] = df[['PWV_R', 'PWV_L']].mean(axis=1)
    df['Sway_mean'] = df[['EOSS_PL', 'ECSS_PL', 'EOUS_PL', 'ECUS_PL']].mean(axis=1)
    return df
before, after = add_derived(before), add_derived(after)
# CRF = cardiorespiratory fitness as ONE component: mean of the baseline-standardized VO2peak and time to exhaustion (same GXT)
_m, _s = before[['VO2peak', 'Time_to_exhaustion']].mean(), before[['VO2peak', 'Time_to_exhaustion']].std(ddof=1)
for _df in (before, after): _df['CRF'] = (((_df['VO2peak'] - _m['VO2peak']) / _s['VO2peak']) + ((_df['Time_to_exhaustion'] - _m['Time_to_exhaustion']) / _s['Time_to_exhaustion'])) / 2
delta = after - before
extra = pd.DataFrame([('Grip_mean', 'Handgrip strength (mean of both hands)', 'kg', 'Fitness', 1, 'Grip strength', 2),
                      ('PWV_mean', 'Brachial–ankle PWV (mean of both sides)', 'cm/s', 'Cardiovascular', -1, 'PWV', 6),
                      ('Sway_mean', 'Postural sway (mean path length of 4 tests)', 'cm', 'Fitness', -1, 'Postural sway', 2),
                      ('CRF', 'Cardiorespiratory fitness (mean z of V̇O₂peak and time to exhaustion)', 'z', 'Fitness', 1, 'CRF', 2)],
                     columns=dic.columns)
dic_all = pd.concat([dic, extra], ignore_index=True)

# ---------------------------------------------------------------- ANCOVA for every variable (4 contrasts) + paired tests
rows = []
for v in dic_all.Variable:
    sd0 = before[v].std(ddof=1)
    res = ancova_contrasts(after[v], before[v], grp)
    r = dict(Variable=v)
    for k, (est, se, lo, hi, p) in res.items():
        r.update({f'est_{k}': est, f'se_{k}': se, f'lo_{k}': lo, f'hi_{k}': hi, f'P_{k}': p,
                  f'smd_{k}': est / sd0, f'smd_lo_{k}': lo / sd0, f'smd_hi_{k}': hi / sd0})
    for g in GROUPS + ['Exercise']:
        m = (grp != 'Control') if g == 'Exercise' else (grp == g)
        pt = paired_test(after.loc[m, v], before.loc[m, v])
        r.update({f'change_{g}': pt['mean_change'], f'Ppaired_{g}': pt['p_wilcoxon'], f'dz_{g}': pt['dz']})
        r[f'mean0_{g}'] = before.loc[m, v].mean(); r[f'mean1_{g}'] = after.loc[m, v].mean()
        r[f'sd0_{g}'] = before.loc[m, v].std(ddof=1); r[f'sd1_{g}'] = after.loc[m, v].std(ddof=1)
    r['baseline_SD'] = sd0
    r['P_baseline_KW'] = stats.kruskal(*[before.loc[grp == g, v].dropna() for g in GROUPS]).pvalue
    rows.append(r)
CL = pd.DataFrame(rows).merge(dic_all, on='Variable')
core = CL.Variable.isin(dic_all.Variable)          # FDR family: the 78 variables + 3 derived composites, per contrast
for k in ['MICT_vs_C', 'HIIT_vs_C', 'Ex_vs_C', 'HIIT_vs_MICT']:
    CL[f'q_{k}'] = np.nan; CL.loc[core, f'q_{k}'] = bh(CL.loc[core, f'P_{k}'])
for g in GROUPS + ['Exercise']:
    CL[f'qpaired_{g}'] = np.nan; CL.loc[core, f'qpaired_{g}'] = bh(CL.loc[core, f'Ppaired_{g}'])
CL = CL.sort_values(['Domain_order', 'Variable']).reset_index(drop=True)
write_table(CL, '02_clinical_ancova_and_paired')
print('variables with Ex vs C q<0.05:', int((CL.loc[core, 'q_Ex_vs_C'] < 0.05).sum()), '| MICT:', int((CL.loc[core, 'q_MICT_vs_C'] < 0.05).sum()),
      '| HIIT:', int((CL.loc[core, 'q_HIIT_vs_C'] < 0.05).sum()), '| HvM:', int((CL.loc[core, 'q_HIIT_vs_MICT'] < 0.05).sum()))

# ---------------------------------------------------------------- Table 1 (baseline characteristics)
t1_vars = ['Age', 'Height', 'Weight', 'BMI', 'Body_fat_pct', 'Waist_circumference', 'SBP', 'DBP', 'VO2peak', 'Glucose', 'HbA1c', 'LDL', 'TG', 'CRP']
t1 = []
for v in t1_vars:
    x = subj[v] if v in subj.columns else before[v]
    r = {'Variable': v}
    for g in GROUPS:
        xx = x[grp == g]; r[g] = f'{xx.mean():.1f} ± {xx.std(ddof=1):.1f}'
    r['P'] = stats.kruskal(*[x[grp == g].dropna() for g in GROUPS]).pvalue
    t1.append(r)
T1 = pd.DataFrame(t1); write_table(T1, '02_table1_baseline')

# ---------------------------------------------------------------- Gower trajectories of the 78 standardised changes
V78 = list(dic.Variable)
allv = pd.concat([before[V78].assign(_t='B'), after[V78].assign(_t='A')])
G = gower(allv[V78].values)
co, co_expl = pcoa(pd.DataFrame(G, index=[f"{t}{i}" for t, i in zip(allv._t, list(ids) * 2)]), 5)
coB = co.iloc[:len(ids)].values; coA = co.iloc[len(ids):].values
traj = pd.DataFrame(coA - coB, index=ids, columns=co.columns)
traj['Group'] = grp.values
Zd = (delta[V78] - delta[V78].mean()) / delta[V78].std(ddof=1)
Zd = Zd.fillna(0)
Dz = pd.DataFrame(squareform(pdist(Zd.values)), index=ids, columns=ids)
# pairwise PERMANOVA (9,999 permutations) on the 78 standardized changes: C vs MICT, C vs HIIT, MICT vs HIIT (+ pooled exercise vs C)
def angle(a, b):
    a, b = np.array(a), np.array(b); return np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)))
mean_vec = traj.groupby('Group')[['PCo1', 'PCo2']].mean(); ex_mask = grp != 'Control'
PAIRS = [('Control', 'MICT'), ('Control', 'HIIT'), ('MICT', 'HIIT')]; rows = []
for g1, g2 in PAIRS:
    m = grp.isin([g1, g2]); pm = permanova(Dz.loc[m, m], grp[m], 9999)
    rows.append(dict(comparison=f'{g1} vs {g2}', angle_deg=angle(mean_vec.loc[g1], mean_vec.loc[g2]), R2=pm['R2'], P=pm['P']))
pm_ExC = permanova(Dz, np.where(grp == 'Control', 'Control', 'Exercise'), 9999)
rows.append(dict(comparison='Exercise (pooled) vs Control', angle_deg=angle(mean_vec.loc['Control'], traj.loc[ex_mask, ['PCo1', 'PCo2']].mean()), R2=pm_ExC['R2'], P=pm_ExC['P']))
rows.append(dict(comparison='3 groups (omnibus)', angle_deg=np.nan, **{k: permanova(Dz, grp, 9999)[k] for k in ('R2', 'P')}))
TR = pd.DataFrame(rows); write_table(TR, '02_clinical_trajectory_tests'); print(TR)

# ---------------------------------------------------------------- a-priori composite indices (higher Δ = improvement)
# A-priori composite indices (mean of baseline-standardized components; every component signed so that + = better health).
# Rationale and references: 01_manuscript/Notes_composite_indices_references.md
INDEX = {
    'Cardiometabolic risk': {'MAP': -1, 'TG': -1, 'Glucose': -1, 'Waist_circumference': -1, 'HDL': 1},   # continuous MetS score (ATP III / JIS components; Eisenmann 2008, Wijndaele 2006); MAP = measured mean arterial pressure; sign reversed
    'Vascular function':    {'FMD': 1, 'PWV_mean': -1},                                                   # endothelial function (Thijssen 2019) + arterial stiffness (Ohkuma 2017)
    'Inflammation':         {'CRP': -1, 'IL_6': -1, 'TNF_alpha': -1, 'Fibrinogen': -1},                   # acute-phase / cytokine markers (Kaptoge 2012)
    'Adipokines':           {'Leptin': -1, 'Adiponectin': 1},                                              # adipose-tissue endocrine profile (Ouchi 2011)
    'Glycaemic control':    {'Glucose': -1, 'HbA1c': -1, 'Insulin': -1},                                  # fasting glucose, HbA1c, insulin (HOMA components; Matthews 1985)
    'Fitness':              {'CRF': 1, 'Sit_ups': 1, 'Grip_mean': 1},                                      # cardiorespiratory (counted once; Ross 2016) + muscular endurance + strength
    'Body composition':     {'Body_fat_pct': -1, 'Waist_circumference': -1, 'Skeletal_muscle_mass': 1},  # fat %, central adiposity, skeletal muscle (BMI omitted: insensitive to fat/muscle exchange)
}
def z_index(df, comp):
    mu = before[list(comp)].mean(); sd = before[list(comp)].std(ddof=1)
    return sum(((df[v] - mu[v]) / sd[v]) * s for v, s in comp.items()) / len(comp)
idx_before = pd.DataFrame({k: z_index(before, c) for k, c in INDEX.items()})
idx_after = pd.DataFrame({k: z_index(after, c) for k, c in INDEX.items()})
idx_delta = idx_after - idx_before          # positive = improvement for every index
rows = []
for k in INDEX:
    res = ancova_contrasts(idx_after[k], idx_before[k], grp); r = {'Index': k}
    for c, (est, se, lo, hi, p) in res.items():
        r.update({f'est_{c}': est, f'lo_{c}': lo, f'hi_{c}': hi, f'P_{c}': p})
    for g in GROUPS + ['Exercise']:
        m = (grp != 'Control') if g == 'Exercise' else (grp == g)
        pt = paired_test(idx_after.loc[m, k], idx_before.loc[m, k]); r[f'change_{g}'] = pt['mean_change']; r[f'Ppaired_{g}'] = pt['p_wilcoxon']
    rows.append(r)
IX = pd.DataFrame(rows); write_table(IX, '02_composite_indices_tests')
idx_delta.to_csv(f'{OUT}/02_composite_index_change_per_participant.tsv', sep='\t')
print(IX[['Index', 'est_Ex_vs_C', 'P_Ex_vs_C', 'P_HIIT_vs_MICT']].round(3))
# component audit: signed z-change of each component by group (+ = better) and leave-one-component-out sensitivity of the Ex-vs-C contrast
comp_rows = []; _lab = dict(zip(dic_all.Variable, dic_all.Label)) if 'Label' in dic_all else {}
for k, comp in INDEX.items():
    for v, sgn in comp.items():
        mu, sd = before[v].mean(), before[v].std(ddof=1); zb, za = (before[v] - mu) / sd * sgn, (after[v] - mu) / sd * sgn
        r = {'Index': k, 'component': v, 'label': _lab.get(v, v), 'sign': sgn}
        for g in GROUPS: r[f'z_change_{g}'] = (za - zb)[grp == g].mean()
        res = ancova_contrasts(za, zb, grp); r['est_Ex_vs_C'] = res['Ex_vs_C'][0]; r['P_Ex_vs_C'] = res['Ex_vs_C'][4]
        loo = {u: sg for u, sg in comp.items() if u != v}
        if loo:
            res2 = ancova_contrasts(z_index(after, loo), z_index(before, loo), grp); r['loo_est_Ex_vs_C'] = res2['Ex_vs_C'][0]; r['loo_P_Ex_vs_C'] = res2['Ex_vs_C'][4]
        comp_rows.append(r)
write_table(pd.DataFrame(comp_rows), '02_composite_index_components')
write_table(idx_delta.corr(method='spearman').round(2).reset_index().rename(columns={'index': 'Index'}), '02_composite_index_change_correlations')
pickle.dump(dict(CL=CL, before=before, after=after, delta=delta, dic_all=dic_all, traj=traj, TR=TR, co_expl=co_expl,
                 idx_before=idx_before, idx_after=idx_after, idx_delta=idx_delta, IX=IX, INDEX=INDEX), open(f'{OUT}/_clinical.pkl', 'wb'))

# ================================================================ FIGURE 1 PANELS ===============================
def draw_design(fig, spec):
    """Fig. 1A — study design schematic (boxes + arrows drawn in code; edit the text strings here).
    Coordinates are in a 0–100 x 0–100 canvas; the panel is meant to be ~120 x 55 mm."""
    ax = fig.add_subplot(spec); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')
    w_mm = spec.get_position(fig).width * fig.get_figwidth() * 25.4; sc = min(1.0, w_mm / 120)   # font scale for narrower placements
    def box(x, y, w, h, text, fc='white', ec='#555555', fs=6, lw=0.7, bold=False, ha='center'):
        fs = fs * sc
        ax.add_patch(matplotlib.patches.FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.5', fc=fc, ec=ec, lw=lw, mutation_aspect=1))
        ax.text(x + (w / 2 if ha == 'center' else 1.5), y + h / 2, text, ha=ha, va='center', fontsize=fs, fontweight='bold' if bold else 'normal', linespacing=1.35)
    box(0.5, 33, 21, 34, 'Middle-aged women\nwith excess adiposity\nand elevated BP\n(n = 43 analysed)', fs=5.8)
    box(24, 43, 10, 14, 'Random\n1:1:1', fs=5.8, bold=True)
    ys = {'Control': 76, 'MICT': 43, 'HIIT': 10}
    txt = {'Control': 'Control (n = 15)\nusual daily activity', 'MICT': 'Resistance + MICT (n = 15)\n33 min continuous, 60–70% HR$_{peak}$',
           'HIIT': 'Resistance + HIIT (n = 13)\n4 × 4 min intervals, 85–95% HR$_{peak}$'}
    for g in GROUPS:
        ax.annotate('', xy=(41, ys[g] + 7), xytext=(34.5, 50), arrowprops=dict(arrowstyle='-|>', lw=0.6, color='#555555', shrinkA=0, shrinkB=0))
        box(41, ys[g], 32, 14, txt[g], fc=COL[g] + '26', ec=COL[g], fs=5.6)
    for x, lab in [(40, 'Baseline'), (74, 'Week 12')]:
        ax.plot([x, x], [4, 92], ls='--', lw=0.6, color='#444444', zorder=0); ax.text(x, 1, lab, ha='center', va='top', fontsize=6 * sc, fontweight='bold')
    ax.annotate('', xy=(74, 95.5), xytext=(40, 95.5), arrowprops=dict(arrowstyle='-|>', lw=0.7, color='#444444'))
    ax.text(57, 97.5, '12 weeks · 3 supervised sessions per week', ha='center', va='bottom', fontsize=5.6 * sc)
    box(77, 4, 23, 88, 'Paired assessments\n\n78 clinical variables\n body composition, DXA\n BP, PWV, FMD, cardiac\n blood chemistry\n cytokines, adipokines\n hematology, fitness\n\nStool 16S rRNA (V3–V4)\n 86 samples (43 pairs)\n ASV → family / genus /\n species; PICRUSt2', fs=5.4, ha='left')
    return ax

def draw_paired_box(fig, spec, var, ylabel, title=None, show_ancova=True, groups=GROUPS, label_p=True):
    """Fig. 1B — before/after per group: boxes + paired lines + within-group paired Wilcoxon P (+ Ex vs C ANCOVA P)."""
    ax = fig.add_subplot(spec)
    pos = 0; ticks = []; tlabels = []; r = CL.set_index('Variable').loc[var]
    for g in groups:
        m = grp == g; b = before.loc[m, var].values; a = after.loc[m, var].values
        x0, x1 = pos, pos + 1
        for yy0, yy1 in zip(b, a):
            ax.plot([x0, x1], [yy0, yy1], color=COL[g], lw=0.5, alpha=0.45, zorder=1)
        bp = ax.boxplot([b, a], positions=[x0, x1], widths=0.55, showfliers=False, patch_artist=True, zorder=2,
                        medianprops=dict(color='black', lw=0.9), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6), boxprops=dict(lw=0.6))
        bp['boxes'][0].set(facecolor='white', edgecolor=COL[g]); bp['boxes'][1].set(facecolor=COL[g], edgecolor=COL[g], alpha=0.55)
        ax.scatter([x0] * len(b), b, s=6, facecolor='white', edgecolor=COL[g], lw=0.5, zorder=3)
        ax.scatter([x1] * len(a), a, s=6, color=COL[g], zorder=3)
        if label_p:
            ax.text((x0 + x1) / 2, 1.0, fmt_p(r[f'Ppaired_{g}']), transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=5.5)
        ticks += [x0, x1]; tlabels += ['Before', 'After']; ax.text((x0 + x1) / 2, 1.1, g, transform=ax.get_xaxis_transform(), ha='center', fontsize=7, fontweight='bold', color=COL[g])
        pos += 2.6
    ax.set_xticks(ticks); ax.set_xticklabels(tlabels, fontsize=6); ax.set_ylabel(ylabel)
    if show_ancova:
        ax.set_xlabel(f"Exercise vs control (ANCOVA): {fmt_p(r['P_Ex_vs_C'])};  HIIT vs MICT: {fmt_p(r['P_HIIT_vs_MICT'])}", fontsize=5.8, labelpad=6)
    if title: ax.set_title(title, fontsize=7)
    return ax

def draw_trajectory(fig, spec, groups=GROUPS, pad=0.08, show_angles=True):
    """Fig. 1C — Gower-PCoA trajectories of all three arms from a common origin in ONE panel.
    Axis limits are fitted to the arrow tips (+pad), so the origin is drawn where it falls rather than centred;
    equal aspect is kept so that angles between arrows are faithful.  Text block: pairwise PERMANOVA on the 78
    standardized changes (angle between the group-mean arrows in brackets)."""
    ax = fig.add_subplot(spec); zorder = {'Control': 1, 'MICT': 2, 'HIIT': 3}
    for g in groups:
        m = traj.Group == g; c = COL[g]
        for _, rr in traj[m].iterrows():
            ax.annotate('', xy=(rr.PCo1, rr.PCo2), xytext=(0, 0), arrowprops=dict(arrowstyle='-|>,head_width=0.15,head_length=0.3', lw=0.6, color=c, alpha=0.45), zorder=zorder[g])
    for g in groups:                                       # group means on top
        mv = traj.loc[traj.Group == g, ['PCo1', 'PCo2']].mean()
        ax.annotate('', xy=(mv.PCo1, mv.PCo2), xytext=(0, 0), arrowprops=dict(arrowstyle='-|>,head_width=0.32,head_length=0.6', lw=2.0, color=COL[g], path_effects=[pe.withStroke(linewidth=3.0, foreground='white')]), zorder=5)
        ax.plot([], [], color=COL[g], lw=1.8, label=g)
    ax.scatter([0], [0], s=12, color='black', zorder=6)
    xy = traj.loc[traj.Group.isin(groups), ['PCo1', 'PCo2']].values; x0, x1 = min(xy[:, 0].min(), 0), max(xy[:, 0].max(), 0); y0, y1 = min(xy[:, 1].min(), 0), max(xy[:, 1].max(), 0)
    rx, ry = x1 - x0, y1 - y0; ax.set_xlim(x0 - pad * rx, x1 + pad * rx); ax.set_ylim(y0 - pad * ry, y1 + pad * ry)
    ax.axhline(0, lw=0.4, color='#AAAAAA', ls=':'); ax.axvline(0, lw=0.4, color='#AAAAAA', ls=':')
    ax.set_xlabel(f'Δ PCo1 ({co_expl[0]*100:.1f}%)'); ax.set_ylabel(f'Δ PCo2 ({co_expl[1]*100:.1f}%)')
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4)); ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4)); ax.set_aspect('equal')
    lines = ['PERMANOVA, 78 standardized changes']
    for g1, g2 in PAIRS:
        tr = TR[TR.comparison == f'{g1} vs {g2}'].iloc[0]
        lines.append(f"{g1} vs {g2}: {fmt_p(tr.P)}" + (f" ({tr.angle_deg:.0f}°)" if show_angles else ''))
    ax.text(0.03, 0.97, '\n'.join(lines), transform=ax.transAxes, fontsize=5.6, va='top', linespacing=1.25, bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=0.85))
    ax.legend(loc='upper right', fontsize=6, handlelength=1.2, title='bold arrow = group mean', title_fontsize=5.5, frameon=False)
    return ax

# representative variables for the main forest plot (domain order as requested)
REP = {
    'Body composition': ['Weight', 'BMI', 'Body_fat_pct', 'Skeletal_muscle_mass', 'Waist_circumference'],
    'Fitness': ['VO2peak', 'Time_to_exhaustion', 'HRpeak', 'Grip_mean', 'Sit_ups', 'Sit_and_reach', 'Sway_mean'],
    'Bone': ['SBMD', 'FBMD', 'SZ'],
    'Metabolic': ['Glucose', 'HbA1c', 'Insulin', 'TC', 'LDL', 'HDL', 'TG', 'FFA'],
    'Inflammation/adipokines': ['CRP', 'IL_6', 'TNF_alpha', 'Fibrinogen', 'Homocysteine', 'Leptin', 'Adiponectin'],
    'Cardiovascular': ['SBP', 'DBP', 'FMD', 'PWV_mean', 'HR', 'SV', 'SVR', 'Blood_viscosity'],
    'Hematology': ['Hb', 'Hct', 'RBC', 'WBC', 'Monocyte', 'Lymphocyte'],
}
LAB = dict(zip(dic_all.Variable, dic_all.Label)); LAB['VO2peak'] = r'$\dot{V}O_{2}peak$'; LAB['HRpeak'] = r'HR$_{peak}$'

def draw_forest(fig, spec, rep=REP, contrasts=(('MICT_vs_C', 'MICT', '^'), ('HIIT_vs_C', 'HIIT', 's')), xlab='Difference vs control at week 12\n(baseline-adjusted, in baseline-SD units, 95% CI)', q_fill='q', label_side='left', sig_key='q'):
    """Fig. 1D — grouped forest plot of baseline-adjusted differences; filled = FDR q < 0.05 for that contrast."""
    rows_ = [(d, v) for d, vs in rep.items() for v in vs]; n = len(rows_)
    ax = fig.add_subplot(spec); y = np.arange(n)[::-1]; C = CL.set_index('Variable')
    off = {'MICT_vs_C': 0.18, 'HIIT_vs_C': -0.18, 'Ex_vs_C': 0, 'HIIT_vs_MICT': 0}
    for i, (d, v) in enumerate(rows_):
        for k, g, mk in contrasts:
            r = C.loc[v]; est, lo, hi = r[f'smd_{k}'], r[f'smd_lo_{k}'], r[f'smd_hi_{k}']
            qv = r.get(f'q_{k}', np.nan); sig = (qv < 0.05) if not np.isnan(qv) else (r[f'P_{k}'] < 0.05)
            yy = y[i] + off[k]
            ax.plot([lo, hi], [yy, yy], color=COL[g], lw=0.8, solid_capstyle='butt')
            ax.scatter([est], [yy], marker=mk, s=14, facecolor=COL[g] if sig else 'white', edgecolor=COL[g], lw=0.8, zorder=3)
    # domain separators + labels
    bounds = []; start = 0
    for d, vs in rep.items():
        bounds.append((d, start, start + len(vs))); start += len(vs)
    for d, s, e in bounds:
        if e < n: ax.axhline(y[e - 1] - 0.5, color='#BBBBBB', lw=0.5)
        dl = {'Inflammation/adipokines': 'Inflammation /\nadipokines', 'Body composition': 'Body\ncomposition'}.get(d, d)
        ax.text(-0.02 if label_side == 'left' else 1.02, (y[s] + y[e - 1]) / 2, dl, transform=ax.get_yaxis_transform(), rotation=90, ha='right' if label_side == 'left' else 'left', va='center', fontsize=5.4, color='#444444', linespacing=0.95)
    ax.set_yticks(y); ax.set_yticklabels([LAB[v] for _, v in rows_], fontsize=6)
    ax.axvline(0, ls='--', lw=0.6, color='black'); ax.set_ylim(-0.8, n - 0.2); ax.set_xlabel(xlab, fontsize=6.5)
    ax.tick_params(axis='y', length=0, pad=22)
    # legend key
    h = [matplotlib.lines.Line2D([], [], marker=mk, color=COL[g], ls='-', lw=0.8, ms=4, mfc=COL[g], label=f'{g} vs control') for k, g, mk in contrasts]
    h += [matplotlib.lines.Line2D([], [], marker='s', color='#444444', ls='none', ms=4, mfc='#444444', label='filled: FDR q < 0.05'),
          matplotlib.lines.Line2D([], [], marker='s', color='#444444', ls='none', ms=4, mfc='white', label='open: q ≥ 0.05')]
    ax.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.07), ncol=2, fontsize=5.5, handlelength=1.4, borderpad=0.3, labelspacing=0.3, columnspacing=1.0)
    return ax

def draw_indices(fig, spec):
    """Fig. 1E — a-priori composite indices (positive = improvement): MICT and HIIT vs control (95% CI)."""
    ax = fig.add_subplot(spec); names = list(INDEX); n = len(names); y = np.arange(n)[::-1]; I = IX.set_index('Index')
    for i, k in enumerate(names):
        for c, g, mk, o in [('MICT_vs_C', 'MICT', '^', 0.18), ('HIIT_vs_C', 'HIIT', 's', -0.18)]:
            r = I.loc[k]; sig = r[f'P_{c}'] < 0.05
            ax.plot([r[f'lo_{c}'], r[f'hi_{c}']], [y[i] + o, y[i] + o], color=COL[g], lw=0.8)
            ax.scatter([r[f'est_{c}']], [y[i] + o], marker=mk, s=14, facecolor=COL[g] if sig else 'white', edgecolor=COL[g], lw=0.8, zorder=3)
        ax.text(1.02, y[i], _idx_stats_text(I, k), transform=ax.get_yaxis_transform(), fontsize=5.2, va='center', color='#444444')
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=6); ax.axvline(0, ls='--', lw=0.6, color='black')
    ax.set_xlabel('Index change vs control\n(z-score units, 95% CI; positive = improvement)', fontsize=6)
    ax.set_ylim(-0.7, n - 0.3); ax.tick_params(axis='y', length=0)
    return ax

SHORT_IDX = {'Cardiometabolic risk': 'Cardiometabolic\nrisk', 'Vascular function': 'Vascular\nfunction', 'Inflammation': 'Inflammation', 'Adipokines': 'Adipokines', 'Glycaemic control': 'Glycaemic\ncontrol', 'Fitness': 'Fitness', 'Body composition': 'Body\ncomposition'}
def _ip(p):   # P value with italic P (mathtext)
    return fmt_p(p).replace('P ', r'$\it{P}$ ', 1)
def _idx_stats_text(I, k, sep='; ', italic=True):
    f = _ip if italic else fmt_p
    txt = f"Ex–C, {f(I.loc[k, 'P_Ex_vs_C'])}"
    if I.loc[k, 'P_HIIT_vs_MICT'] < 0.1: txt += f"{sep}H–M, {f(I.loc[k, 'P_HIIT_vs_MICT'])}"
    return txt

def draw_indices_heatmap(fig, spec, vmax=1.0):
    """Fig. 1E alternative 1 — heatmap: within-group mean change of each index (z units, positive = improvement) for the three
    arms, plus the baseline-adjusted difference vs control for MICT and HIIT. Cell text = value; * paired P < 0.05 (group
    columns) or ANCOVA P < 0.05 (contrast columns); ** P < 0.01, *** P < 0.001."""
    ax = fig.add_subplot(spec); names = list(INDEX); I = IX.set_index('Index')
    cols = [('change_Control', 'Ppaired_Control', 'Control'), ('change_MICT', 'Ppaired_MICT', 'MICT'), ('change_HIIT', 'Ppaired_HIIT', 'HIIT'), ('est_MICT_vs_C', 'P_MICT_vs_C', 'MICT'), ('est_HIIT_vs_C', 'P_HIIT_vs_C', 'HIIT')]
    M = np.array([[I.loc[k, c] for c, _, _ in cols] for k in names]); P = np.array([[I.loc[k, p] for _, p, _ in cols] for k in names])
    im = ax.imshow(M, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(j, i, f"{M[i, j]:+.2f}{stars(P[i, j])}", ha='center', va='center', fontsize=5.6, color='white' if abs(M[i, j]) > 0.55 * vmax else 'black')
    ax.axvline(2.5, color='white', lw=3)
    ax.set_xticks(range(5)); ax.set_xticklabels(['Control', 'MICT', 'HIIT', 'MICT\nvs control', 'HIIT\nvs control'], fontsize=5.8)
    for t, (_, _, g) in zip(ax.get_xticklabels(), cols): t.set_color(COL[g]); t.set_fontweight('bold')
    ax.text(1, -0.95, 'within-group change', ha='center', va='bottom', fontsize=5.6, color='#444444', transform=ax.transData)
    ax.text(3.5, -0.95, 'baseline-adjusted difference', ha='center', va='bottom', fontsize=5.6, color='#444444', transform=ax.transData)
    ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=6); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    ax.set_ylim(len(names) - 0.5, -1.3)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03); cb.set_label('Index change (z units; positive = improvement)', fontsize=5.6); cb.ax.tick_params(labelsize=5.5)
    return ax

XSHORT = {'Cardiometabolic risk': 'Cardiometabolic\nrisk', 'Vascular function': 'Vascular\nfunction', 'Inflammation': 'Inflammation', 'Adipokines': 'Adipokines', 'Glycaemic control': 'Glycaemic\ncontrol', 'Fitness': 'Fitness', 'Body composition': 'Body\ncomposition'}
def draw_indices_bars(fig, spec, points=False):
    """Fig. 1E alternative 2 — grouped bars: mean within-group change of each index (±SE) for Control / MICT / HIIT.
    Stars above the exercise bars = baseline-adjusted ANCOVA vs control (* P<0.05, ** P<0.01, *** P<0.001); a bracket with the
    HIIT-vs-MICT P is drawn when that P < 0.1. points=True adds the participants."""
    ax = fig.add_subplot(spec); names = list(INDEX); I = IX.set_index('Index'); w = 0.26; off = {'Control': -w, 'MICT': 0, 'HIIT': w}
    rng = np.random.default_rng(0); ymax = 0
    for i, k in enumerate(names):
        tops = {}
        for g in GROUPS:
            d = idx_delta.loc[grp == g, k].values; m, se = d.mean(), d.std(ddof=1) / np.sqrt(len(d)); x = i + off[g]; tops[g] = m + se
            ax.bar(x, m, width=w * 0.92, color=COL[g], alpha=0.85 if g != 'Control' else 0.7, edgecolor='none', zorder=2)
            ax.errorbar(x, m, yerr=se, fmt='none', ecolor='black', elinewidth=0.6, capsize=1.5, capthick=0.6, zorder=4)
            if points: ax.scatter(x + rng.uniform(-w * 0.3, w * 0.3, len(d)), d, s=4, color='black', alpha=0.35, lw=0, zorder=3); tops[g] = max(tops[g], d.max())
            if g != 'Control':
                st = stars(I.loc[k, f'P_{g}_vs_C'])
                if st: ax.text(x, tops[g] + 0.02, st, ha='center', va='bottom', fontsize=6, color=COL[g], fontweight='bold')
        hm = I.loc[k, 'P_HIIT_vs_MICT']; yb = max(tops['MICT'], tops['HIIT']) + 0.14
        if hm < 0.1:
            ax.plot([i, i, i + w, i + w], [yb, yb + 0.03, yb + 0.03, yb], color='#444444', lw=0.6); ax.text(i + w / 2, yb + 0.04, f'H–M {fmt_p(hm)}', ha='center', va='bottom', fontsize=5, color='#444444'); yb += 0.12
        ymax = max(ymax, yb)
    ax.axhline(0, color='black', lw=0.6); ax.set_xticks(range(len(names))); ax.set_xticklabels([XSHORT[n] for n in names], fontsize=5.8)
    ax.set_ylabel('Index change, week 12 − baseline\n(z units; positive = improvement; mean ± SE)', fontsize=6)
    h = [matplotlib.patches.Patch(color=COL[g], label=g) for g in GROUPS]
    ax.legend(handles=h, loc='upper left', bbox_to_anchor=(0, 1.02), ncol=3, fontsize=5.5, frameon=False, handlelength=1, columnspacing=0.9, handletextpad=0.4)
    ax.set_xlabel('* P < 0.05, ** < 0.01, *** < 0.001 vs control (baseline-adjusted ANCOVA)', fontsize=5.2, color='#444444', labelpad=3)
    ax.set_ylim(min(idx_delta.min().min() if points else -0.35, -0.35), ymax * 1.22); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    return ax

def draw_indices_radar(fig, spec, rmin=-0.3, rmax=1.0, label_r=1.3, label_fs=5.6):
    """Fig. 1D — radar of the mean within-group CHANGE (week 12 − baseline) of the composite indices (z units, + = improvement),
    one polygon per arm. Dashed circle = Δ 0 (no change): outside = improved, inside = worsened. Under each axis label:
    exercise-vs-control ANCOVA P and, when < 0.1, the HIIT-vs-MICT P.  (Design: grey rings, no caption, legend below.)"""
    ax = fig.add_subplot(spec, projection='polar'); names = list(INDEX); I = IX.set_index('Index'); n = len(names)
    ang = np.linspace(0, 2 * np.pi, n, endpoint=False); angc = np.concatenate([ang, ang[:1]])
    for g in GROUPS:
        v = np.array([idx_delta.loc[grp == g, k].mean() for k in names]); vc = np.concatenate([v, v[:1]])
        ax.plot(angc, vc, color=COL[g], lw=1.6, label=g, zorder=3, solid_joinstyle='round'); ax.fill(angc, vc, color=COL[g], alpha=0.12 if g != 'Control' else 0.18, zorder=2)
        ax.scatter(ang, v, s=14, color=COL[g], zorder=4, lw=0)
    th = np.linspace(0, 2 * np.pi, 361); ax.plot(th, np.zeros_like(th), color='black', lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.set_ylim(rmin, rmax); ax.set_yticks([0, 0.5, 1.0]); ax.set_yticklabels(['0', '0.5', '1.0'], fontsize=5.2, color='#333333'); ax.set_rlabel_position(360 / n / 2)
    ax.set_xticks(ang); ax.set_xticklabels([''] * n); ax.grid(color='#D9D9D9', lw=0.6); ax.spines['polar'].set_color('#C8C8C8'); ax.spines['polar'].set_linewidth(0.6)
    for a_, k in zip(ang, names):
        ax.text(a_, rmax * label_r, SHORT_IDX[k].replace('\n', ' ') + '\n' + _idx_stats_text(I, k, sep='\n'), ha='center', va='center', fontsize=label_fs, linespacing=1.15)
    ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, -0.30), ncol=3, fontsize=6, frameon=False, handlelength=1.6, columnspacing=1.5)
    return ax

def draw_indices_dots(fig, spec):
    """Fig. 1E alternative 4 — individual changes: every participant's index change as a point (by arm), with the group mean
    and 95% CI as a bar; Ex-vs-control ANCOVA P at the right."""
    ax = fig.add_subplot(spec); names = list(INDEX); I = IX.set_index('Index'); n = len(names); y = np.arange(n)[::-1]; off = {'Control': 0.25, 'MICT': 0, 'HIIT': -0.25}
    rng = np.random.default_rng(1)
    for i, k in enumerate(names):
        for g in GROUPS:
            d = idx_delta.loc[grp == g, k].values; m = d.mean(); ci = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); yy = y[i] + off[g]
            ax.scatter(d, yy + rng.uniform(-0.07, 0.07, len(d)), s=7, color=COL[g], alpha=0.45, lw=0, zorder=2)
            ax.plot([m - ci, m + ci], [yy, yy], color=COL[g], lw=1.6, zorder=3, solid_capstyle='butt'); ax.scatter([m], [yy], s=22, marker=MARK[g], color=COL[g], edgecolor='white', lw=0.6, zorder=4)
        ax.text(1.02, y[i], _idx_stats_text(I, k), transform=ax.get_yaxis_transform(), fontsize=5.2, va='center', color='#444444')
        if i < n - 1: ax.axhline(y[i] - 0.5, color='#EEEEEE', lw=0.6)
    ax.axvline(0, color='black', lw=0.6, ls='--'); ax.set_yticks(y); ax.set_yticklabels(names, fontsize=6); ax.tick_params(axis='y', length=0)
    ax.set_xlabel('Index change, week 12 − baseline\n(z units; positive = improvement; points = participants, bar = mean and 95% CI)', fontsize=6)
    h = [matplotlib.lines.Line2D([], [], marker=MARK[g], color=COL[g], ls='-', lw=1.6, ms=4, label=g) for g in GROUPS]
    ax.legend(handles=h, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=5.5, frameon=False, handlelength=1.4, columnspacing=1.2); ax.set_ylim(-0.6, n - 0.4); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    return ax

if __name__ == '__main__':
    fig = new_fig(120, 52); draw_design(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1A_study_design')
    for var, lab, nm in [('Weight', 'Body weight (kg)', 'Fig1B_body_weight'), ('BMI', 'BMI (kg/m²)', 'Fig1B_alt_BMI'), ('Body_fat_pct', 'Body fat (%)', 'Fig1B_alt_body_fat')]:
        fig = new_fig(70, 48); draw_paired_box(fig, fig.add_gridspec(1, 1)[0], var, lab); save_panel(fig, nm)
    fig = new_fig(80, 62); draw_trajectory(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1C_clinical_trajectories')
    fig = new_fig(80, 62); draw_trajectory(fig, fig.add_gridspec(1, 1)[0], show_angles=False); save_panel(fig, 'Fig1C_alt_clinical_trajectories_no_angles')
    fig = new_fig(78, 150); draw_forest(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1_alt_clinical_forest_representative')   # replaced in the main figure by the index radar (all 78 variables: Fig. S2)
    # Fig. 1D — composite indices: main version = radar; the same numbers as bars / heatmap / dots / forest are kept as _alt_ panels
    fig = new_fig(80, 80); draw_indices_radar(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1D_composite_indices_radar')
    fig = new_fig(100, 52); draw_indices_bars(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1D_alt1_composite_indices_bars')
    fig = new_fig(100, 58); draw_indices_bars(fig, fig.add_gridspec(1, 1)[0], points=True); save_panel(fig, 'Fig1D_alt1b_composite_indices_bars_with_points')
    fig = new_fig(95, 48); draw_indices_heatmap(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1D_alt2_composite_indices_heatmap')
    fig = new_fig(95, 60); draw_indices_dots(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1D_alt3_composite_indices_dots')
    fig = new_fig(75, 42); draw_indices(fig, fig.add_gridspec(1, 1)[0]); save_panel(fig, 'Fig1D_alt4_composite_indices_forest')
    # supplementary: all 78 variables
    rep_all = {d: list(dic.Variable[dic.Domain == d]) for d in ['Body composition', 'Fitness', 'Bone', 'Metabolic', 'Inflammation/adipokines', 'Cardiovascular', 'Hematology']}
    fig = new_fig(90, 230); draw_forest(fig, fig.add_gridspec(1, 1)[0], rep=rep_all); save_panel(fig, 'FigS_clinical_forest_all78', folder=SFIGS)
    print('Figure 1 panels written')
