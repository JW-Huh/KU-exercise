"""p25_signatures.py — literature-defined, taxonomy-based microbiome indices ("signatures") and their response to 12 weeks of exercise.

All indices are log-ratios (or log sums) of relative abundances summed over curated genus sets (GTDB genus labels of 02_asv_taxonomy;
sets below are editable; 09_output/25_signature_sets.tsv lists every genus with its basis).  A log-ratio of two summed groups is a
balance (scale-invariant, compositionally coherent); pseudo-count = 0.001 % before the log.
  FB_ratio     log2 Firmicutes(A+C+D) / Bacteroidota                               (Ley 2006 Nature; Magne 2020 Nutrients — obesity, debated)
  PB_ratio     log2 Prevotella / (Bacteroides_H + Phocaeicola) — enterotype axis     (Arumugam 2011 Nature; Gorvitovskaia 2016 Microbiome)
  But_Prop     log2 butyrate producers / propionate producers (SCFA_ANNOT of p16)    (Louis & Flint 2017 Environ Microbiol; Reichardt 2014 ISME J)
  CM_risk      log2 cardiometabolic-risk-associated / -protective genera             (Vieira-Silva 2020 Nature; Asnicar 2021 Nat Med; Fromentin 2022 Nat Med)
  Frailty      log2 frailty-/ageing-associated / youth-associated genera             (Jackson 2016 Genome Med; Ghosh 2020 Gut; Claesson 2012 Nature)
  CRC_sig      log10 summed abundance of CRC-enriched (largely oral) genera (+ pseudo)(Wirbel 2019 & Thomas 2019 Nat Med meta-analyses; Dai 2018)
  Oral_sig     log10 summed abundance of oral-origin genera (gut–oral transmission)  (Schmidt 2019 eLife)
Statistics: baseline-adjusted ANCOVA contrasts (MICT−C, HIIT−C, HIIT−MICT, Ex−C; estimates in baseline-SD units), paired Wilcoxon within arm.
Panels: Fig3_sig_forest (all indices × 4 contrasts), Fig3_sig_dumbbell (baseline → week-12 median per arm), Fig3_sig_BP_producers
(composition + B/P log-ratio), Fig3_sig_cluster_membership (which signature genera sit in C1–C3).  Tables 09_output/25_*.tsv."""
import pickle
from p00_setup import *
from matplotlib.gridspec import GridSpecFromSubplotSpec
import p16_networks2 as N16

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); CLU = pickle.load(open(f'{OUT}/_clusters.pkl', 'rb'))['Species']
subj, tax = D['subj'], D['tax']; ids = subj.index; grp = subj.Group; REL = D['rel']['Genus']; PSEUDO = 1e-5
ph = D['asv'].groupby(tax.loc[D['asv'].index, 'Phylum']).sum(); ph = (ph / ph.sum()).T   # samples × phyla, relative
SETS = {
    'CM_risk': {'risk': ['Collinsella', 'Mediterraneibacter_A_155507', 'Escherichia_710834', 'Streptococcus', 'Erysipelatoclostridium', 'Bilophila', 'Desulfovibrio_R_446353', 'Eggerthella', 'Dorea_A', 'Enterocloster', 'Klebsiella_724518', 'Veillonella_A', 'Enterococcus_B'],
                'protective': ['Faecalibacterium', 'Akkermansia', 'Roseburia', 'Agathobacter_164117', 'Unclassified Christensenellaceae', 'Unclassified Christensenellales', 'Butyricimonas', 'Coprococcus_A_187866', 'Coprococcus_A_121497', 'Bifidobacterium_388775', 'Odoribacter_865974', 'Lachnospira']},
    'Frailty': {'frail': ['Eggerthella', 'Streptococcus', 'Enterococcus_B', 'Enterococcus_A', 'Escherichia_710834', 'Klebsiella_724518', 'Veillonella_A', 'Clostridioides_A', 'Erysipelatoclostridium', 'Hungatella_A_128155'],
                'youth': ['Faecalibacterium', 'Roseburia', 'Coprococcus_A_187866', 'Coprococcus_A_121497', 'Agathobacter_164117', 'Prevotella', 'Lachnospira', 'Eubacterium_G']},
    'CRC_sig': {'crc': ['Fusobacterium_A', 'Fusobacterium_B', 'Fusobacterium_C', 'Parvimonas', 'Peptostreptococcus', 'Porphyromonas_A_859424', 'Porphyromonas_A_859426', 'Gemella', 'Hungatella_A_128155', 'Anaerotruncus', 'Dialister']},
    'Oral_sig': {'oral': ['Streptococcus', 'Veillonella_A', 'Haemophilus_D_735815', 'Gemella', 'Fusobacterium_A', 'Porphyromonas_A_859424', 'Parvimonas', 'Peptostreptococcus', 'Rothia', 'Actinomyces']},
    'PB_ratio': {'prevotella': ['Prevotella'], 'bacteroides': ['Bacteroides_H', 'Phocaeicola_A_858004']},
    'ET_B': {'bacteroides': ['Bacteroides_H', 'Phocaeicola_A_858004']},   # Bacteroides sensu lato: the enterotype-defining genus incl. Phocaeicola (reclassified from Bacteroides)
    'But_Prop': {'butyrate': N16.SCFA['B'], 'propionate': N16.SCFA['P']}}
BASIS = {'CM_risk': 'Vieira-Silva 2020 Nature; Asnicar 2021 Nat Med (PREDICT 1); Fromentin 2022 Nat Med (MetaCardis)', 'Frailty': 'Jackson 2016 Genome Med; Ghosh 2020 Gut; Claesson 2012 Nature (ELDERMET)',
         'CRC_sig': 'Wirbel 2019 Nat Med; Thomas 2019 Nat Med; Dai 2018 Microbiome (meta-analyses)', 'Oral_sig': 'Schmidt 2019 eLife (oral–gut transmission)', 'PB_ratio': 'Arumugam 2011 Nature; Gorvitovskaia 2016 Microbiome', 'ET_B': 'Bacteroides = enterotype-defining genus (Arumugam 2011 Nature; Wu 2011 Science; Costea 2018 Nat Microbiol ET_B); Phocaeicola reclassified from Bacteroides (Garcia-Lopez 2019 Front Microbiol)', 'But_Prop': 'Louis & Flint 2017; Reichardt 2014 (see 16_scfa_producer_annotation.tsv)'}
present = lambda gl: [g for g in gl if g in REL.columns]
pd.DataFrame([dict(index=k, side=s, genus=g, in_data=g in REL.columns, mean_rel_pct=REL[g].mean() * 100 if g in REL.columns else np.nan, prevalence=(REL[g] > 0).mean() if g in REL.columns else np.nan, basis=BASIS[k])
              for k, d in SETS.items() for s, gl in d.items() for g in gl]).to_csv(f'{OUT}/25_signature_sets.tsv', sep='\t', index=False)
S = lambda gl: REL[present(gl)].sum(axis=1) + PSEUDO
IDX = pd.DataFrame({'FB_ratio': np.log2((ph[[c for c in ph.columns if str(c).startswith('Firmicutes')]].sum(axis=1) + PSEUDO) / (ph['Bacteroidota'] + PSEUDO)),
                    'PB_ratio': np.log2(S(SETS['PB_ratio']['prevotella']) / S(SETS['PB_ratio']['bacteroides'])),
                    'But_Prop': np.log2(S(SETS['But_Prop']['butyrate']) / S(SETS['But_Prop']['propionate'])),
                    'CM_risk': np.log2(S(SETS['CM_risk']['risk']) / S(SETS['CM_risk']['protective'])),
                    'Frailty': np.log2(S(SETS['Frailty']['frail']) / S(SETS['Frailty']['youth'])),
                    'CRC_sig': np.log10(S(SETS['CRC_sig']['crc']) * 100), 'Oral_sig': np.log10(S(SETS['Oral_sig']['oral']) * 100)})
LABEL = {'FB_ratio': 'Firmicutes/Bacteroidota ratio (log₂)', 'PB_ratio': 'Prevotella/(Bacteroides + Phocaeicola) ratio (log₂)', 'But_Prop': 'butyrate/propionate producers (log₂)', 'CM_risk': 'cardiometabolic risk/protective (log₂)',
         'Frailty': 'frailty/youth-associated (log₂)', 'CRC_sig': 'CRC-enriched genera (log₁₀ %)', 'Oral_sig': 'oral-origin genera (log₁₀ %)'}
GOOD_DIR = {'FB_ratio': 0, 'PB_ratio': 0, 'But_Prop': +1, 'CM_risk': -1, 'Frailty': -1, 'CRC_sig': -1, 'Oral_sig': -1}   # sign regarded as favourable (0 = none)
write_table(IDX.reset_index().rename(columns={'index': 'sample'}).merge(D['sm'][['SubjectID', 'Time', 'Group']], left_on='sample', right_index=True), '25_signature_indices_per_sample')
CONTR = [('MICT_vs_C', 'MICT − Control', COL['MICT']), ('HIIT_vs_C', 'HIIT − Control', COL['HIIT']), ('Ex_vs_C', 'Exercise − Control', COL['Exercise']), ('HIIT_vs_MICT', 'HIIT − MICT', '#555555')]
rows = []
for k in IDX.columns:
    b, a = IDX.loc['B' + ids, k].values, IDX.loc['A' + ids, k].values; sd0 = b.std(ddof=1); r = dict(index=k, label=LABEL[k], sd_baseline=sd0, mean_baseline=b.mean())
    for g in GROUPS + ['Exercise']:
        m = ((grp != 'Control') if g == 'Exercise' else (grp == g)).values; pt = paired_test(a[m], b[m]); r[f'd_{g}'] = pt['mean_change']; r[f'dSD_{g}'] = pt['mean_change'] / sd0; r[f'Ppaired_{g}'] = pt['p_wilcoxon']
        r[f'med0_{g}'] = np.median(b[m]); r[f'med12_{g}'] = np.median(a[m])
    for c, (est, se, lo, hi, p) in ancova_contrasts(a, b, grp).items(): r[f'est_{c}'] = est; r[f'estSD_{c}'] = est / sd0; r[f'loSD_{c}'] = lo / sd0; r[f'hiSD_{c}'] = hi / sd0; r[f'P_{c}'] = p
    rows.append(r)
T = pd.DataFrame(rows).set_index('index'); write_table(T.reset_index(), '25_signature_tests')

MAIN_IDX = ['FB_ratio', 'PB_ratio', 'But_Prop', 'CM_risk']   # shown in the main-figure forest; the rest stay in the table / supplement
def draw_sig_forest(fig, spec, fs=6, indices=None):
    ax = fig.add_subplot(spec); y = 0; ticks = []; names = []
    for k in (indices or list(IDX.columns)):
        for key, lab, col in CONTR:
            est, lo, hi, p = T.loc[k, f'estSD_{key}'], T.loc[k, f'loSD_{key}'], T.loc[k, f'hiSD_{key}'], T.loc[k, f'P_{key}']
            mfc = col if p < 0.05 else (matplotlib.colors.to_hex(0.45 * np.array(matplotlib.colors.to_rgb(col)) + 0.55) if p < 0.1 else 'white')
            ax.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt='o', color=col, ms=3.2, lw=0.9, capsize=1.5, mfc=mfc, mew=0.9)
            ax.text(1.62, y, fmt_p(p), fontsize=fs - 1.3, va='center', ha='left', fontweight='bold' if p < 0.1 else 'normal'); ticks.append(y); names.append(lab); y += 1
        ax.text(-0.3, y - 2.5, LABEL[k].replace(' ratio (', '\nratio (').replace('producers (', 'producers\n(').replace('protective (', 'protective\n('), transform=matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData), ha='right', va='center', fontsize=fs - 0.3, fontweight='bold', linespacing=1.1)
        y += 0.9
    ax.axvline(0, color='black', lw=0.6); ax.set_xlim(-1.55, 2.3); ax.set_yticks(ticks); ax.set_yticklabels(names, fontsize=fs - 1.2); ax.invert_yaxis(); ax.tick_params(axis='y', length=0, pad=1)
    ax.set_xlabel('Estimate (baseline-SD units), 95 % CI  —  baseline-adjusted ANCOVA, week 12', fontsize=fs - 0.5); ax.tick_params(axis='x', labelsize=fs - 0.8)
    ax.legend(handles=[matplotlib.lines.Line2D([], [], marker='o', ls='none', color='#555555', mfc=m, mew=0.9, ms=3.2, label=l) for m, l in [('#555555', 'P < 0.05'), ('#B9B9B9', 'P < 0.1'), ('white', 'P ≥ 0.1')]], loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=3, fontsize=fs - 1, frameon=False, handletextpad=0.2, columnspacing=1.2)
    return ax

def draw_sig_dumbbell(fig, spec, fs=6):
    """Rows = indices, columns = arms; open = baseline median, filled = week-12 median, bar = IQR of the paired change (centre = median Δ),
    drawn in baseline-SD units; * paired Wilcoxon P < 0.05, ° < 0.1."""
    gs = GridSpecFromSubplotSpec(1, 3, subplot_spec=spec, wspace=0.08); axes = []
    for j, g in enumerate(GROUPS):
        ax = fig.add_subplot(gs[j]); m = (grp == g).values
        for i, k in enumerate(IDX.columns):
            b, a = IDX.loc['B' + ids, k].values[m], IDX.loc['A' + ids, k].values[m]; sd0 = T.loc[k, 'sd_baseline']; mu = T.loc[k, 'mean_baseline']
            d = (a - b) / sd0; q1, md, q3 = np.percentile(d, [25, 50, 75]); x0 = (np.median(b) - mu) / sd0
            ax.plot([x0, x0 + md], [i, i], color=COL[g], lw=1.4, zorder=2); ax.scatter(x0, i, s=16, facecolor='white', edgecolor=COL[g], lw=1, zorder=3); ax.scatter(x0 + md, i, s=16, color=COL[g], lw=0, zorder=4)
            ax.plot([x0 + q1, x0 + q3], [i + 0.28, i + 0.28], color=COL[g], lw=0.6, alpha=0.6)
            p = T.loc[k, f'Ppaired_{g}']; s = '*' if p < 0.05 else ('°' if p < 0.1 else '')
            if s: ax.text(x0 + md + (0.06 if md >= 0 else -0.06), i - 0.05, s, ha='left' if md >= 0 else 'right', va='center', fontsize=fs + 2, fontweight='bold')
        ax.axvline(0, color='#AAAAAA', lw=0.5, ls=(0, (2, 2))); ax.set_xlim(-1.3, 1.3); ax.set_ylim(len(IDX.columns) - 0.4, -0.7); ax.set_title(f'{g} (n = {m.sum()})', fontsize=fs + 0.5, color=COL[g], fontweight='bold')
        ax.set_yticks(range(len(IDX.columns))); ax.set_yticklabels([LABEL[k] for k in IDX.columns] if j == 0 else [], fontsize=fs - 0.5); ax.tick_params(axis='y', length=0); ax.tick_params(axis='x', labelsize=fs - 0.8)
        if j: ax.spines['left'].set_visible(False)
        if j == 1: ax.set_xlabel('index value (baseline-SD units from the pooled baseline mean)   ○ baseline median → ● week-12 median; thin bar = IQR of paired Δ; * P < 0.05, ° P < 0.1 (paired Wilcoxon)', fontsize=fs - 1)
        axes.append(ax)
    return axes

def draw_bp_producers(fig, spec, fs=6):
    """Left: mean composition (butyrate producers / propionate producers / other) per arm at baseline and week 12.  Right: log2 B/P per
    participant (lines baseline → week 12), medians in black, ANCOVA P above."""
    gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=spec, wspace=0.35, width_ratios=[1, 1.1]); ax = fig.add_subplot(gs[0])
    B, P = S(SETS['But_Prop']['butyrate']), S(SETS['But_Prop']['propionate']); x = 0; xt = []; xl = []
    for g in GROUPS:
        for t, pre, hatch in [('baseline', 'B', ''), ('week 12', 'A', '//')]:
            sm_ = [pre + i for i in ids[(grp == g).values]]; b, p = B[sm_].mean() * 100, P[sm_].mean() * 100
            ax.bar(x, b, color=N16.SCFA_COL['butyrate'], width=0.8, hatch=hatch, edgecolor='white', lw=0.4); ax.bar(x, p, bottom=b, color=N16.SCFA_COL['propionate'], width=0.8, hatch=hatch, edgecolor='white', lw=0.4)
            ax.bar(x, 100 - b - p, bottom=b + p, color='#E6E6E6', width=0.8, hatch=hatch, edgecolor='white', lw=0.4); xt.append(x); xl.append(t); x += 1
        ax.text(x - 1.5, 103, g, ha='center', va='bottom', fontsize=fs, color=COL[g], fontweight='bold'); x += 0.7
    ax.set_xticks(xt); ax.set_xticklabels(xl, rotation=60, ha='right', fontsize=fs - 1, rotation_mode='anchor'); ax.set_ylim(0, 112); ax.set_ylabel('mean relative abundance (%)', fontsize=fs); ax.tick_params(axis='y', labelsize=fs - 0.8)
    ax.legend(handles=[matplotlib.patches.Patch(color=N16.SCFA_COL['butyrate'], label='butyrate producers'), matplotlib.patches.Patch(color=N16.SCFA_COL['propionate'], label='propionate producers'), matplotlib.patches.Patch(color='#E6E6E6', label='other')], loc='upper center', bbox_to_anchor=(0.5, -0.3), ncol=3, fontsize=fs - 1.2, frameon=False, handlelength=1, columnspacing=0.8)
    ax2 = fig.add_subplot(gs[1]); k = 'But_Prop'
    for i, g in enumerate(GROUPS):
        m = (grp == g).values; b, a = IDX.loc['B' + ids, k].values[m], IDX.loc['A' + ids, k].values[m]; x0, x1 = i - 0.17, i + 0.17
        for u, v in zip(b, a): ax2.plot([x0, x1], [u, v], color=COL[g], lw=0.5, alpha=0.45)
        ax2.scatter(np.full(m.sum(), x0), b, s=7, facecolor='white', edgecolor=COL[g], lw=0.6, zorder=2); ax2.scatter(np.full(m.sum(), x1), a, s=8, color=COL[g], lw=0, zorder=2)
        ax2.plot([x0, x1], [np.median(b), np.median(a)], color='black', lw=1.3, zorder=3); ax2.scatter([x0, x1], [np.median(b), np.median(a)], s=14, color='black', zorder=4)
    top = IDX[k].max(); span = IDX[k].max() - IDX[k].min()
    for (i, j, key), dy in zip([(0, 1, 'MICT_vs_C'), (1, 2, 'HIIT_vs_MICT'), (0, 2, 'HIIT_vs_C')], [0.06, 0.16, 0.26]):
        y = top + dy * span; ax2.plot([i, i, j, j], [y - 0.02 * span, y, y, y - 0.02 * span], color='black', lw=0.6, clip_on=False); p = T.loc[k, f'P_{key}']
        ax2.text((i + j) / 2, y + 0.01 * span, fmt_p(p), ha='center', va='bottom', fontsize=fs - 1, fontweight='bold' if p < 0.05 else 'normal')
    ax2.set_xticks(range(3)); ax2.set_xticklabels(GROUPS, fontsize=fs - 0.3); ax2.set_xlim(-0.55, 2.55); ax2.set_ylim(None, top + 0.36 * span); ax2.set_ylabel('log₂ butyrate / propionate producers', fontsize=fs); ax2.tick_params(axis='y', labelsize=fs - 0.8)
    ax2.text(0, -0.13, '○ baseline  ● week 12  black = median;  P = baseline-adjusted ANCOVA', transform=ax2.transAxes, fontsize=fs - 1.4, color='#666666', va='top')
    return ax, ax2

def draw_cluster_membership(fig, spec, fs=6, s_max=520, inside_min=0.15):
    """Signature genera among the co-occurrence-cluster members.  Bubble area ∝ share of the cluster's member species that belong to the
    set (n set members / n cluster members); the number of member species is printed inside the bubble (above it when the bubble is small);
    the text to the right is the mean aggregate relative abundance of those species (sum per sample, mean over the 86 samples)."""
    ax = fig.add_subplot(spec); mem = {c: [t for t, l in CLU['labels'].items() if l == c] for c in ['C1', 'C2', 'C3']}
    genus_of = lambda sp: tax.loc[tax.Species_label == sp, 'Genus_label'].mode().iloc[0].replace('Unclassified ', '')
    relS = D['rel']['Species']
    rows_ = [('But_Prop', 'butyrate', 'Butyrate producers'), ('But_Prop', 'propionate', 'Propionate producers'), ('CM_risk', 'protective', 'Cardiometabolic-protective'), ('CM_risk', 'risk', 'Cardiometabolic-risk'),
             ('ET_B', 'bacteroides', 'Bacteroides-enterotype species\n(Bacteroides s.l.)')]
    M = np.zeros((len(rows_), 3)); A = np.zeros_like(M)
    for j, c in enumerate(mem):
        for i, (k, side, _) in enumerate(rows_):
            hits = [t for t in mem[c] if genus_of(t) in SETS[k][side]]; M[i, j] = len(hits); A[i, j] = relS[[h for h in hits if h in relS.columns]].sum(axis=1).mean() * 100 if hits else 0
    rows_out = []
    for i in range(len(rows_)):
        for j, c in enumerate(mem):
            share = M[i, j] / len(mem[c]); rows_out.append(dict(row=rows_[i][2].replace('\n', ' '), cluster=c, n_species=int(M[i, j]), n_cluster=len(mem[c]), share=share, mean_aggregate_rel_pct=A[i, j]))
            if M[i, j]:
                ax.scatter(j, i, s=share * s_max, color=CLU['colors'][c], alpha=0.85, lw=0.4, edgecolor='black', zorder=2)
                if share >= inside_min: ax.text(j, i, f'{int(M[i, j])}', ha='center', va='center', fontsize=fs - 0.8, color='white', fontweight='bold', zorder=3)
                else: ax.text(j, i - 0.16 - 0.5 * np.sqrt(share * s_max) / 72 * 2.2, f'{int(M[i, j])}', ha='center', va='bottom', fontsize=fs - 1.2, color='#222222', zorder=3)
                ax.text(j + 0.34, i, f'{A[i, j]:.1f}%', ha='left', va='center', fontsize=fs - 0.6, color='#333333')
            else: ax.text(j, i, '–', ha='center', va='center', fontsize=fs, color='#999999')
    write_table(pd.DataFrame(rows_out), '25_signature_cluster_membership')
    for j, c in enumerate(mem):
        ax.text(j, -0.85, c, ha='center', va='bottom', fontsize=fs + 1.5, fontweight='bold', color=CLU['colors'][c])
        ax.text(j, -0.62, f'({len(mem[c])})', ha='center', va='bottom', fontsize=fs - 0.6, color=CLU['colors'][c])
    ax.set_xticks([]); ax.set_yticks(range(len(rows_))); ax.set_yticklabels([r[2] for r in rows_], fontsize=fs - 0.3)
    ib = [i for i, r in enumerate(rows_) if r[0] == 'ET_B'][0]
    tr = matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData)
    ax.set_yticklabels([r[2] if r[0] != 'ET_B' else '' for r in rows_], fontsize=fs - 0.3)
    N16.rich_text(ax, -0.03, ib - 0.15, [('Bacteroides', True), ('-enterotype species', False)], transform=tr, ha='right', va='center', fontsize=fs - 0.3)
    N16.rich_text(ax, -0.03, ib + 0.17, [('(', False), ('Bacteroides', True), (' s.l.)', False)], transform=tr, ha='right', va='center', fontsize=fs - 0.3)
    ax.set_xlim(-0.45, 2.85); ax.set_ylim(len(rows_) - 0.45, -0.9); ax.tick_params(length=0); ax.spines[:].set_visible(False)
    ax.text(1.0, -0.06, 'bubble area = share of the cluster members (number inside / above = n species);  % = mean aggregate relative abundance', transform=ax.transAxes, ha='right', va='top', fontsize=fs - 1.6, color='#666666')
    return ax

if __name__ == '__main__':
    fig = new_fig(130, 78); draw_sig_forest(fig, fig.add_gridspec(1, 1, left=0.4, right=0.98, top=0.98, bottom=0.18)[0], indices=MAIN_IDX); save_panel(fig, 'Fig3_sig_forest')
    fig = new_fig(130, 122); draw_sig_forest(fig, fig.add_gridspec(1, 1, left=0.4, right=0.98, top=0.98, bottom=0.13)[0]); save_panel(fig, 'Fig3_sig_forest_all_indices')
    fig = new_fig(180, 62); draw_sig_dumbbell(fig, fig.add_gridspec(1, 1, left=0.24, right=0.99, top=0.9, bottom=0.17)[0]); save_panel(fig, 'Fig3_sig_dumbbell')
    fig = new_fig(130, 62); draw_bp_producers(fig, fig.add_gridspec(1, 1, left=0.1, right=0.98, top=0.9, bottom=0.25)[0]); save_panel(fig, 'Fig3_sig_BP_producers')
    fig = new_fig(95, 56); draw_cluster_membership(fig, fig.add_gridspec(1, 1, left=0.36, right=0.97, top=0.86, bottom=0.1)[0]); save_panel(fig, 'Fig3_sig_cluster_membership')
    print(T[[c for c in T.columns if c.startswith('P_') or c.startswith('Ppaired')]].round(3).to_string())
