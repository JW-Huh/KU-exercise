"""p17_ternary.py — ternary plot of week-12 abundance: where does each species (or ASV) sit between Control, MICT and HIIT?

For every feature the mean rarefied relative abundance at week 12 in each arm is normalised to sum to 1 and plotted in the
Control–MICT–HIIT triangle: a feature in the centre is equally abundant in the three arms, a feature near a vertex is enriched
in that arm.  Point size = overall mean abundance (sqrt scale); colour = family (the TOP_N most abundant families plus the
families of recognised pathobionts; all others grey).  Colour principles (FAMILY_COL): phylogenetically close families share a
hue (Bacteroidota blues, Clostridia greens, Bacilli purples, Negativicutes ambers); recognised SCFA / health-associated producers
(Lachnospiraceae, Ruminococcaceae, Oscillospiraceae, Butyricicoccaceae, Bifidobacteriaceae, Akkermansiaceae) green/teal/blue;
Fusobacteriaceae, Campylobacteraceae, Enterobacteriaceae (Escherichia), Dialisteraceae (Dialister), Veillonellaceae, Peptoniphilaceae
(Parvimonas) red.  The most abundant features and the most arm-skewed abundant features are labelled.
Outputs: 09_output/17_ternary_week12_<level>.tsv; panels Fig2E_ternary_week12_<level>."""
import pickle, sys
from p00_setup import *
from matplotlib.gridspec import GridSpec

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); subj, sm, tax = D['subj'], D['sm'], D['tax'].fillna('NA')
TOP_N = 10; MIN_PREV = 0.2; MIN_REL = 0.0005; N_LABEL_ABUND = 8; N_LABEL_SKEW = 10; MIN_REL_SKEW = 0.003   # features: prevalence >= MIN_PREV and mean relative abundance >= MIN_REL at week 12
FAMILY_COL = {  # Bacteroidota (blues)
    'Bacteroidaceae': '#3B6FB6', 'Rikenellaceae': '#7FA8D6', 'Tannerellaceae': '#A9C4E3', 'Barnesiellaceae': '#C5D8EE', 'Marinifilaceae': '#C5D8EE',
    # Clostridia / Firmicutes_A (greens) — SCFA producers
    'Lachnospiraceae': '#2E8B57', 'Ruminococcaceae': '#5CB85C', 'Oscillospiraceae_88309': '#98D27D', 'Acutalibacteraceae': '#C6E3A5', 'Butyricicoccaceae': '#1B5E3A',
    'Clostridiaceae_222000': '#8FBF8F', 'Peptostreptococcaceae_256921': '#9AA86B', 'UBA1381': '#BFD9A8',
    # Actinobacteriota / Verrucomicrobiota (teals) — Bifidobacterium, Akkermansia
    'Bifidobacteriaceae': '#17A2A8', 'Coriobacteriaceae': '#8FD3D6', 'Akkermansiaceae': '#2AA198',
    # Negativicutes / Firmicutes_C (ambers); Dialister and Veillonella red
    'Selenomonadaceae_42771': '#E0A030', 'Acidaminococcaceae': '#C9B36A', 'Megasphaeraceae': '#E8C070', 'Dialisteraceae': '#D9534F', 'Veillonellaceae': '#C0392B',
    # Bacilli / Firmicutes_D (purples)
    'Coprobacillaceae': '#8E6BB8', 'Erysipelotrichaceae': '#A98AD1', 'Streptococcaceae': '#B58ED6', 'Lactobacillaceae': '#C7A8E8', 'CAG-288': '#D3C1EA',
    # Proteobacteria / Fusobacteriota / Desulfobacterota / Campylobacterota (reds and browns)
    'Burkholderiaceae_A_595427': '#E8907A', 'Enterobacteriaceae_A': '#B2182B', 'Fusobacteriaceae_993521': '#8B0000', 'Campylobacteraceae': '#A50F15', 'Peptoniphilaceae': '#C2452D', 'Desulfovibrionaceae': '#A0522D'}
PATHOBIONT_FAM = ['Fusobacteriaceae_993521', 'Campylobacteraceae', 'Enterobacteriaceae_A', 'Dialisteraceae', 'Veillonellaceae', 'Peptoniphilaceae']
OTHER_COL = '#C8C8C8'
def fam_short(f): return re.sub(r'_[A-Z0-9_]+$', '', f) if f != 'CAG-288' else f

def ternary_table(level='Species'):
    rel = D['rel'][level]; cnt = D['counts'][level]; mA = sm.index[sm.Time == 'After']
    lab = tax.groupby(f'{level}_label').Family_label.agg(lambda x: x.value_counts().index[0]) if level != 'ASV' else tax.Family_label
    sp_lab = tax.Species_label if level == 'ASV' else None
    keep = [f for f in rel.columns if (cnt.loc[f, mA] > 0).mean() >= MIN_PREV and rel.loc[mA, f].mean() >= MIN_REL]
    rows = []
    for f in keep:
        m = {g: rel.loc[[i for i in mA if sm.loc[i, 'Group'] == g], f].mean() for g in GROUPS}; tot = sum(m.values())
        if tot == 0: continue
        rows.append(dict(feature=f, name=(sp_lab[f] if level == 'ASV' else f), family=lab[f], mean_rel_week12=rel.loc[mA, f].mean(), prevalence_week12=(cnt.loc[f, mA] > 0).mean(),
                         frac_Control=m['Control'] / tot, frac_MICT=m['MICT'] / tot, frac_HIIT=m['HIIT'] / tot))
    T = pd.DataFrame(rows); T['skew'] = T[['frac_Control', 'frac_MICT', 'frac_HIIT']].max(axis=1) - 1 / 3
    T['dominant_arm'] = T[['frac_Control', 'frac_MICT', 'frac_HIIT']].idxmax(axis=1).str.replace('frac_', '')
    return T.sort_values('mean_rel_week12', ascending=False)

def draw_ternary(fig, spec, level='Species', top_n=TOP_N, labels=None, label_fs=4.3):
    """labels: None = default labelling (most abundant + most skewed); dict feature -> text = label exactly these features with that text (e.g. numbers)."""
    ax = fig.add_subplot(spec); T = ternary_table(level); write_table(T, f'17_ternary_week12_{level}')
    fam_ab = T.groupby('family').mean_rel_week12.sum().sort_values(ascending=False); shown = list(fam_ab.head(top_n).index) + [f for f in PATHOBIONT_FAM if f in fam_ab.index and f not in fam_ab.head(top_n).index]
    colour = {f: FAMILY_COL.get(f, OTHER_COL) for f in shown}
    def xy(c, m, h): return 0.5 * c + 1.0 * h, c * np.sqrt(3) / 2        # Control top, MICT bottom-left, HIIT bottom-right
    # frame and grid
    V = {'Control': xy(1, 0, 0), 'MICT': xy(0, 1, 0), 'HIIT': xy(0, 0, 1)}
    ax.plot([V['MICT'][0], V['HIIT'][0], V['Control'][0], V['MICT'][0]], [V['MICT'][1], V['HIIT'][1], V['Control'][1], V['MICT'][1]], color='black', lw=0.8)
    for t in [0.2, 0.4, 0.6, 0.8]:
        for a, b in [(xy(t, 1 - t, 0), xy(t, 0, 1 - t)), (xy(1 - t, t, 0), xy(0, t, 1 - t)), (xy(1 - t, 0, t), xy(0, 1 - t, t))]: ax.plot([a[0], b[0]], [a[1], b[1]], color='#DDDDDD', lw=0.4, zorder=0)
    ax.scatter(*xy(1 / 3, 1 / 3, 1 / 3), s=30, marker='+', color='#777777', lw=0.8, zorder=1)
    vtx = [ax.text(x, y + (0.035 if g == 'Control' else -0.045), g, ha='center', va='center', fontsize=7, fontweight='bold', color=COL[g]) for g, (x, y) in V.items()]
    # points: grey (others) first, then coloured families by abundance
    T['x'], T['y'] = zip(*[xy(r.frac_Control, r.frac_MICT, r.frac_HIIT) for _, r in T.iterrows()]); size = 4 + 650 * np.sqrt(T.mean_rel_week12)
    oth = ~T.family.isin(shown); ax.scatter(T.x[oth], T.y[oth], s=size[oth], color=OTHER_COL, alpha=0.55, lw=0.3, edgecolor='white', zorder=2)
    for f in shown[::-1]:
        m = T.family == f; ax.scatter(T.x[m], T.y[m], s=size[m], color=colour[f], alpha=0.8, lw=0.3, edgecolor='white', zorder=3)
    # labels: most abundant + most arm-skewed among the abundant
    lab = list(T.head(N_LABEL_ABUND).feature) + [f for f in T[T.mean_rel_week12 >= MIN_REL_SKEW].sort_values('skew', ascending=False).head(N_LABEL_SKEW).feature if f not in list(T.head(N_LABEL_ABUND).feature)] if labels is None else list(labels)
    texts = []; anchors = []
    for _, r in T[T.feature.isin(lab)].iterrows():
        if labels is None: nm = r['name'].replace('Unclassified ', 'Uncl. '); nm = re.sub(r'_[A-Z]_\d+', '', nm); nm = re.sub(r'_\d{5,}', '', nm); it = not nm.startswith('Uncl.')
        else: nm = labels[r.feature]; it = False
        d = np.array([r.x - 0.5, r.y - 0.29]); d = d / (np.linalg.norm(d) + 1e-9); off = 0.012 + 0.0022 * np.sqrt(size[r.name])
        texts.append(ax.text(r.x + d[0] * off, r.y + d[1] * off, nm, fontsize=label_fs, fontstyle='italic' if it else 'normal', fontweight='normal' if labels is None else 'bold', color='#222222', zorder=5, ha='left' if d[0] >= 0 else 'right', va='bottom' if d[1] >= 0 else 'top')); anchors.append((r.x, r.y))
    h = [matplotlib.lines.Line2D([], [], marker='o', color=colour[f], ls='none', ms=4.5, label=fam_short(f)) for f in shown] + [matplotlib.lines.Line2D([], [], marker='o', color=OTHER_COL, ls='none', ms=4.5, label='Other families')]
    leg1 = ax.legend(handles=h, fontsize=5, loc='upper left', bbox_to_anchor=(0.0, 1.0), frameon=False, handletextpad=0.3, labelspacing=0.3, title='Family', title_fontsize=5.5); ax.add_artist(leg1)
    hs = [ax.scatter([], [], s=4 + 650 * np.sqrt(v), color='#999999', label=f'{v * 100:g}%') for v in [0.001, 0.01, 0.05]]
    leg2 = ax.legend(handles=hs, fontsize=5, loc='upper right', frameon=False, title='Mean abundance\n(week 12)', title_fontsize=5.5, labelspacing=1.2, handletextpad=0.6)
    ax.set_xlim(-0.08, 1.08); ax.set_ylim(-0.08, 0.98); ax.set_aspect('equal'); ax.axis('off'); fig.canvas.draw()
    obst = [(x, y, np.sqrt(sz) / 2 + 0.5) for x, y, sz in zip(T.x, T.y, size) if sz > 12] + [list(l.get_window_extent(fig.canvas.get_renderer()).extents) for l in (leg1, leg2, *vtx)]
    repel_labels(ax, texts, anchors, n_iter=400, step=1.2, pad=0.6, obstacles=obst, bounds=(-0.08, 1.08, -0.08, 0.98)); return ax, T

# ---------------------------------------------------------------- annotated version: every vertex/edge-skewed feature and every member of the red (pathobiont-coloured) families, numbered, with a key
VERTEX_MIN = 0.6     # dominant-arm fraction >= this  -> 'near <arm> vertex'
EDGE_MAX = 0.08      # smallest arm fraction <= this  -> 'on the edge opposite <arm>' (essentially absent from that arm)
RED_FAMILIES = ['Veillonellaceae', 'Enterobacteriaceae_A', 'Dialisteraceae', 'Burkholderiaceae_A_595427']
def annotated_table(level='Species', vertex_min=VERTEX_MIN, edge_max=EDGE_MAX, red=RED_FAMILIES):
    T = ternary_table(level); fr = T[['frac_Control', 'frac_MICT', 'frac_HIIT']].values; arms = ['Control', 'MICT', 'HIIT']
    T['fmax'] = fr.max(axis=1); T['fmin'] = fr.min(axis=1); T['arm_min'] = [arms[i] for i in fr.argmin(axis=1)]
    T['vertex'] = T.fmax >= vertex_min; T['edge'] = T.fmin <= edge_max; T['red_family'] = T.family.isin(red)
    def where(r):
        w = []
        if r.vertex: w.append(f'near {r.dominant_arm} vertex')
        if r.edge: a = [x for x in arms if x != r.arm_min]; w.append(f'on {a[0]}–{a[1]} edge (absent in {r.arm_min})')
        if not w: w.append('interior')
        return '; '.join(w)
    def where_short(r):
        ab = {'Control': 'C', 'MICT': 'M', 'HIIT': 'H'}; w = []
        if r.vertex: w.append(f'{ab[r.dominant_arm]} vertex')
        if r.edge: a = [ab[x] for x in arms if x != r.arm_min]; w.append(f'{a[0]}–{a[1]} edge (≈0 {ab[r.arm_min]})')
        return '; '.join(w) if w else 'interior'
    T['location'] = T.apply(where, axis=1); T['loc_short'] = T.apply(where_short, axis=1); A = T[T.vertex | T.edge | T.red_family].copy()
    # number: by location group (Control vertex, MICT vertex, HIIT vertex, edges, red-family interior), then by abundance
    key = {'Control': 0, 'MICT': 1, 'HIIT': 2}; A['grp'] = [key[r.dominant_arm] if r.vertex else (3 if r.edge else 4) for _, r in A.iterrows()]
    A = A.sort_values(['grp', 'mean_rel_week12'], ascending=[True, False]).reset_index(drop=True); A['no'] = np.arange(1, len(A) + 1); return A

def figure_ternary_annotated(level='Species'):
    A = annotated_table(level); write_table(A[['no', 'feature', 'name', 'family', 'location', 'red_family', 'mean_rel_week12', 'prevalence_week12', 'frac_Control', 'frac_MICT', 'frac_HIIT']], f'17_ternary_week12_{level}_annotated')
    fig = new_fig(225, 120); gs = GridSpec(1, 2, figure=fig, width_ratios=[1.0, 1.05], wspace=0.05, left=0.02, right=0.99, top=0.98, bottom=0.02)
    draw_ternary(fig, gs[0], level, labels={r.feature: str(r.no) for _, r in A.iterrows()}, label_fs=4.6)
    ax = fig.add_subplot(gs[1]); ax.axis('off'); n = len(A); ncol = 2 if n > 30 else 1; per = int(np.ceil(n / ncol))
    ax.text(0, 1.0, f'Numbered features: vertex-skewed (dominant arm ≥ {VERTEX_MIN:.0%}), edge-skewed (one arm ≤ {EDGE_MAX:.0%}) and every member of the four red-coloured families\n'
                    f'(Veillonellaceae, Enterobacteriaceae, Dialisteraceae, Burkholderiaceae; ●). Key line: family · position (C/M/H = Control/MICT/HIIT; ≈0 = arm in which the feature is essentially absent) · fractions of the week-12 arm means C/M/H · mean abundance at week 12', fontsize=4.6, va='top', ha='left', color='#333333', transform=ax.transAxes)
    for k, (_, r) in enumerate(A.iterrows()):
        c, i = divmod(k, per); x = 0.0 + c * (1.0 / ncol); y = 0.9 - i * (0.86 / per)
        mark = ' ●' if r.red_family else ''
        ax.text(x, y, f'{r.no:>2d}', fontsize=4.4, fontweight='bold', va='top', ha='left', transform=ax.transAxes)
        rich_text(ax, x + 0.035, y, r['name'], suffix=mark, fontsize=4.4, va='top', ha='left', transform=ax.transAxes)
        ax.text(x + 0.035, y - 0.0125, f'{fam_short(r.family)} · {r.loc_short} · {r.frac_Control:.2f}/{r.frac_MICT:.2f}/{r.frac_HIIT:.2f} · {r.mean_rel_week12 * 100:.2f}%', fontsize=3.7, va='top', ha='left', color='#555555', transform=ax.transAxes)
    return fig

if __name__ == '__main__':
    save_panel(figure_ternary_annotated('Species'), 'Fig2E_annotated_ternary_week12_Species_vertex_edge_red_families')
    for level in ['Species', 'ASV']:
        fig = new_fig(110, 95); ax, T = draw_ternary(fig, fig.add_gridspec(1, 1)[0], level); save_panel(fig, f'Fig2E_ternary_week12_{level}' if level == 'Species' else f'Fig2E_alt_ternary_week12_{level}')
        print(level, T.head(3)[['name', 'family', 'frac_Control', 'frac_MICT', 'frac_HIIT']].round(2).to_string())
    print('ternary panels written')
