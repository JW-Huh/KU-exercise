"""p73_network_variants.py — Figure 5 network variants (PI 2026-10-22 08:50): three methods × stability thresholds × reference group × pruning × layout.

Methods (edge strength W and stability θ from p72, same node set and the same subsampling for all): spieceasi (β), drho (Spearman ρ of the changes),
cw (C_w).  Downstream identical for all: edges at θ ≥ t; Leiden modules (≤ 5 of ≥ 3 nodes, functional names); node size = |mean standardised
change|; edge colour = five classes of |W| per sign (quintiles of |W| among the exercisers' taxon–clinical edges at θ ≥ 0.5 of that method);
inset = the other group's estimate on the same layout; edge fate (retained / weakened / reversed / lost) by kind.
Edge sign (2026-12-07): the sign of the coefficient in the subsample fits in which the edge was selected (p42 'sign').  β of the fit to all
participants gives the colour class only; it is exactly zero for some edges that were selected in about half of the subsamples.
Labels (v7.5, PI 2026-11-02): one size and weight; every clinical variable and the tier-1 taxa (Fig. 4A pair or top-class / θ ≥ 0.7 clinical edge)
labelled next to the node without leader lines (label_nodes); full genus names; no ellipses; declutter() keeps nodes apart and off foreign edges.

Versions
  full      every node with an edge at θ ≥ t.
  pruned    clinical variables with no edge to a taxon are removed (they only duplicated another clinical variable or were isolated, e.g. the
            red-cell triplet, body fat mass vs %, VO2peak, glucose), then nodes left without an edge; taxa are never removed for this reason.
Layouts (same modules, different positioning; all deterministic)
  module         module centroids on a circle, spring layout inside each module (p69)
  spring_module  spring layout of the whole graph started from the module layout, within-module edges weighted 1, between-module 0.35
                 (modules stay together but long between-module edges are shortened)
  spring         Fruchterman–Reingold on the whole graph (components packed)
  kk             Kamada–Kawai (graph distances), components packed
  fa2            ForceAtlas2 (networkx), components packed

Folders  03_figure_panels/Figure5/network/theta_<t>/<exercise_ref | control_ref>/<method>/
  main_<full|pruned>_<fa2|spring_module>        full page: network (every taxon labelled) + colour key + inset of the other group (+ _main_only, _inset_only, _legend)
  modules/module_<full|pruned>_M<k>             one figure per module: the module alone (all labels), the same module in the other group (grey = lost), edges leaving it
  layouts_full, layouts_pruned                  one sheet with five layouts side by side (clinical labels only; for choosing)
  fate_full, fate_pruned                        edge-fate bars against the other group
Tables  05_output/73_network_variants_summary.tsv (one row per method × θ × reference × version), 05_output/73_edge_fate/<...>.tsv, 05_output/73_modules/<...>.tsv.
Usage: python3 p73_network_variants.py [0.4,0.5,0.6] [--only=spieceasi] [--ref=control_ref] [--pos=12_fig5_node_positions.tsv]
--pos=<file in 04_input> (2026-12-07): the drawings of the full network keep the geometry listed in the file instead of computing it, so that a
figure that has already been composed keeps its arrangement on every machine (the layout and the label search depend on library versions and
font metrics).  Columns: node, x, y (node positions; any scale); optional label_dx, label_dy (origin of the label, the left end of its
baseline, relative to the node centre, in points; blank = position searched as usual) and ring_group (sort key of the neighbours on the ring
of the hub panels, in place of the module index).  Every drawing writes its node positions to 05_output/73_layout/."""
import os, re, pickle, sys, textwrap
from p00_setup import *
from p41_plot_helpers import *
import p41_plot_helpers as PH
import networkx as nx
from networkx.algorithms.community import modularity
from sklearn.metrics import adjusted_rand_score
from scipy.stats import hypergeom, ttest_rel, mannwhitneyu
import p42_spieceasi_leiden as N42
import p71_network_nodes_fig4 as NODES          # node set = Fig. 3 species + every Fig. 4A key taxon (2026-10-21); replaces N42.delta_table with the mixed-level table
PH.N_ORDERS = 3
ARGV = {a.split('=')[0][2:]: a.split('=', 1)[1] for a in sys.argv if a.startswith('--') and '=' in a}
NETFILE = ARGV.get('net', '_net71.pkl')                       # --net=_net74_species.pkl / _net74_genus.pkl / _net76_sparcc.pkl draws that network instead of the p71/p72 set
NETMETHOD = ARGV.get('method', 'spieceasi')                    # label of the method in --net mode (spieceasi | sparcc)
PART = ARGV.get('partition')                                   # bsbm | ssbm | sbm (p77 block models) instead of modularity modules
PART_K = int(ARGV['K']) if 'K' in ARGV else None                # fixed K (otherwise network cross-validation)
LAST_META = None
PART_LAB = {'bsbm': 'Balanced SBM', 'ssbm': 'signed SBM', 'sbm': 'SBM (edges only)'}
SIGNED = '--signed' in sys.argv                                # modules by signed modularity (p75) instead of unsigned Leiden
POSFILE = ARGV.get('pos')                                      # geometry of an earlier drawing (file in 04_input: node, x, y[, label_dx, label_dy, ring_group]) kept for the drawings of the full network
ROOT4 = os.path.join(PANELS, 'Figure5', ARGV.get('root', 'network')); os.makedirs(ROOT4, exist_ok=True)
MAIN_LAYOUTS = ['fa2', 'signed'] if 'partition' in ARGV else ['signed', 'fa2'] if '--signed' in sys.argv else ['fa2', 'spring_module']        # PI 2026-10-22: fa2 or spring_module for the labelled figures; circle dropped
R = pickle.load(open(f'{OUT}/{NETFILE}', 'rb')); EXN, CON = R['R_ex']['own'], R['R_co']['own']; LEVEL = R['LEVEL']
METHODS = {'spieceasi': ('SPIEC-EASI (MB + StARS)', 'partial coefficient β', 'β'), 'drho': ('Δ–Δ Spearman correlation', 'Spearman ρ of the changes', 'ρ'), 'cw': ('directional agreement C_w', 'C_w (sign-flip)', 'C_w'),
           'sparcc': ('SparCC on the changes (taxa only)', 'SparCC correlation of the changes', 'ρ')}
if NETFILE == '_net71.pkl': M72 = pickle.load(open(f'{OUT}/_net72_methods.pkl', 'rb'))['methods']
else:
    M72 = {NETMETHOD: {g: dict(theta=R[k]['own']['theta'], W=R[k]['own']['beta'], sign=R[k]['own'].get('sign')) for g, k in [('exercisers', 'R_ex'), ('controls', 'R_co')]}}
    METHODS = {NETMETHOD: METHODS[NETMETHOD]}
LVL_TAG = {'_net74_species.pkl': 'species level', '_net74_genus.pkl': 'genus level', '_net76_sparcc.pkl': 'species level'}.get(NETFILE, '')
TH = {'exercisers': EXN['theta'], 'controls': CON['theta']}; BE = {'exercisers': EXN['beta'], 'controls': CON['beta']}; LAM = {'exercisers': EXN['lam'], 'controls': CON['lam']}
SG = {'exercisers': EXN.get('sign'), 'controls': CON.get('sign')}     # sign of every pair in the subsample fits (p42); None with an older cache and for the other methods
METHOD = list(METHODS)[0]; WLAB, WSYM = METHODS[METHOD][1], METHODS[METHOD][2]

names = list(EXN['names']); kind = dict(zip(names, EXN['kind'])); n_ = len(names); ix = {v: i for i, v in enumerate(names)}
# TH / BE are set per method by set_method()
D = N42.D; subj = N42.subj; IDS = list(subj.index); GRP = subj.Group.loc[IDS].values; EX = GRP != 'Control'
LAB = N42.LAB; FIG3 = N42.FIG3; CCOL = dict(N42.FIG3_COL)
GROUPS = {'Glycemic': ['Glucose', 'HbA1c', 'Insulin'], 'Lipids': ['TC', 'TG', 'HDL', 'LDL', 'FFA'], 'Inflammation / adipokines': ['CRP', 'IL_6', 'TNF_alpha', 'Fibrinogen', 'Leptin', 'Adiponectin', 'Resistin'],
          'Body composition': ['Weight', 'BMI', 'Body_fat_mass', 'Body_fat_pct', 'Muscle_mass', 'Skeletal_muscle_mass', 'Waist_circumference'], 'Cardiovascular': ['SBP', 'DBP', 'FMD', 'PWV_R', 'PWV_L'],
          'Fitness': ['VO2peak', 'Grip_strength_R'], 'Hematology': ['WBC', 'RBC', 'Hb', 'Hct', 'Lymphocyte', 'Monocyte', 'Eosinophil', 'Basophil', 'Platelet', 'Erythropoietin']}
SHORT = {'Glycemic': 'glycemic', 'Lipids': 'lipids', 'Inflammation / adipokines': 'inflammation / adipokines', 'Body composition': 'body composition', 'Cardiovascular': 'cardiovascular', 'Fitness': 'fitness', 'Hematology': 'hematology'}
G_OF = {v: g for g, vs in GROUPS.items() for v in vs}
GCOL = {'Glycemic': '#E8A3A0', 'Lipids': '#F3BF8E', 'Inflammation / adipokines': '#C7B4DF', 'Body composition': '#A9B9CB', 'Cardiovascular': '#E6D48E', 'Fitness': '#AED4A4', 'Hematology': '#CDD2D8'}
MODCOL = ['#8FB4DA', '#F3B580', '#A6D3A0', '#E89A98', '#C3B1E1', '#93D3D6', '#D8C59A', '#E3A9CF']
SPC = '#D7DFE8'; UNAS = '#E4E4E4'; LOST = '#DCDCDC'
EDGE = {1: '#2A9D8F', -1: '#D1605E'}
TEAL5 = ['#B6DED8', '#7FC7BE', '#47A79D', '#23867B', '#0B655B']; RED5 = ['#F2DCD8', '#E6BDB7', '#D59A93', '#BF7A73', '#A05A54']   # v7.3: reds softened, teals a little stronger
iu = np.triu_indices(n_, 1)
def _strip(t): return ' '.join(re.sub(r'(_[A-Z]{1,2})?_\d+$', '', re.sub(r'_[A-Z]{1,2}$', '', w)) for w in t.split(' '))
_sp = [v for v in names if kind[v] == 'taxon']; _s = pd.Series({t: _strip(t) for t in _sp}); _amb = set(_s[_s.duplicated(keep=False)])
MIXED = len({l for l in LEVEL.values() if l != 'clinical'}) > 1
def dname(t): s = _strip(t); return (t if s in _amb else s).replace('Unclassified ', 'Uncl. ') + (' (genus)' if MIXED and LEVEL.get(t) == 'Genus' else '')
def nlabel(v): return LAB.get(v, v) if kind[v] == 'clinical' else dname(v)
# ---- drawing labels (v7.5, PI 2026-11-02): the differential counts are only measured as %, so the unit is dropped from the node label; right/left as (R)/(L)
NETLAB = {'Lymphocyte': 'Lymphocytes', 'Monocyte': 'Monocytes', 'Eosinophil': 'Eosinophils', 'Basophil': 'Basophils', 'PWV_R': 'PWV (R)', 'PWV_L': 'PWV (L)'}
def clab(v): return NETLAB.get(v, LAB.get(v, v))
def dlab(v): return clab(v) if kind[v] == 'clinical' else dname(v)      # label as drawn (tables keep nlabel)
def net_runs(v):
    """label runs for the drawings: clinical = one upright run; taxon = full name (genus never abbreviated), GTDB suffixes stripped unless the
    stem is ambiguous, and then the whole GTDB token is one italic run (no gap between 'Blautia_A' and '_141781')."""
    if kind[v] == 'clinical': return [(clab(v), False)]
    out = []
    for s, it in taxon_runs(dname(v)):
        if out and s.startswith('_'): out[-1] = (out[-1][0] + s, out[-1][1])
        else: out.append((s, it))
    fixed = []
    for s, it in out:              # italic word followed by an upright placeholder ('Acetatifactor sp900066565'): the slanted glyphs overhang the space, so a second space keeps the words apart
        if fixed and fixed[-1][1] and not it and fixed[-1][0].endswith(' '): fixed[-1] = (fixed[-1][0].rstrip(' '), True); s = '  ' + s
        fixed.append((s, it))
    return fixed
def ekind(u, v): return 'taxon–taxon' if kind[u] == kind[v] == 'taxon' else 'clinical–clinical' if kind[u] == kind[v] == 'clinical' else 'taxon–clinical'

def esign(b, s=0):
    """sign of an edge: its sign in the subsample fits (s) when it is known, otherwise the sign of the coefficient b (0 counted as positive)."""
    return int(s) if s else (1 if b >= 0 else -1)
def bfmt(d): return format(d['beta'], '+.2f') if d['beta'] != 0 else ('+' if d['sign'] > 0 else '-') + '0.00'      # coefficient as printed in the notes (signed also when it is zero)
def graph(theta, beta, t, sgn=None):
    G = nx.Graph(); G.add_nodes_from(names)
    for i, j in zip(*iu):
        if theta[i, j] >= t - 1e-9: G.add_edge(names[i], names[j], theta=float(theta[i, j]), beta=float(beta[i, j]), sign=esign(beta[i, j], 0 if sgn is None else sgn[i, j]), weight=1.0)
    return G
def active(G): return G.subgraph([v for v in G if G.degree(v) > 0]).copy()

# ------------------------------------------------------------------ discrete edge colours (class limits from the exercise species–clinical edges)
BINS = np.array([0.007, 0.03, 0.045, 0.088])      # reset per method by set_method()
def eclass(b): return int(np.searchsorted(BINS, abs(b), side='right'))          # 0..4
def ecol(b, s=0): return (TEAL5 if esign(b, s) > 0 else RED5)[eclass(b)]      # hue = sign of the edge, shade = class of |β|
def legend_bins(ax, fs=4.4, x0=0.0, y0=0.0, title=None, w=0.6, h=0.09):
    title = title or WLAB
    """discrete colour key as an inset: five classes per sign with their |β| limits."""
    fm = lambda x: f'{x:.3f}' if x < 0.01 else f'{x:.2f}'
    lim = [0] + list(BINS); labs = [f'< {fm(lim[1])}'] + [f'{fm(lim[k])}–{fm(lim[k + 1])}' for k in range(1, 4)] + [f'≥ {fm(lim[4])}']
    ia = ax.inset_axes([x0, y0, w, h]); ia.set_axis_off(); ia.set_xlim(-0.2, 10.2); ia.set_ylim(0, 3.2)
    for k in range(5):
        ia.add_patch(matplotlib.patches.Rectangle((k, 1.7), 1, 0.9, facecolor=RED5[4 - k], lw=0)); ia.add_patch(matplotlib.patches.Rectangle((5 + k, 1.7), 1, 0.9, facecolor=TEAL5[k], lw=0))
        ia.text(k + 0.5, 1.55 - (0.6 if k % 2 else 0), labs[4 - k], fontsize=fs - 1.6, ha='center', va='top')
        ia.text(5 + k + 0.5, 1.55 - (0.6 if k % 2 else 0), labs[k], fontsize=fs - 1.6, ha='center', va='top')
    ia.text(2.5, 2.7, 'negative  |' + WSYM + '|', fontsize=fs, ha='center', va='bottom'); ia.text(7.5, 2.7, 'positive  |' + WSYM + '|', fontsize=fs, ha='center', va='bottom')
    ia.text(-0.2, 0.05, title + ':  classes = quintiles of |' + WSYM + '| among ' + ('taxon–taxon' if METHOD == 'sparcc' else 'taxon–clinical') + ' edges (exercisers, this θ, this method); larger values saturate', fontsize=fs - 1.3, va='bottom', color='#444444')

# ------------------------------------------------------------------ Leiden with few modules, functional names (as p67)
def leiden_best(H, res, restarts=8):
    best, bq, parts = None, -np.inf, []
    for s in range(restarts):
        c = N42.leiden(H, resolution=res, seed=42 + s); comms = [set(v for v, k in c.items() if k == q) for q in sorted(set(c.values()))]
        q = modularity(H, comms, weight=None, resolution=res); parts.append(c)
        if q > bq: best, bq = c, q
    return best, bq, parts
def merge_small(H, c, min_size=3):
    mem = dict(c)
    for _ in range(10):
        sizes = pd.Series(mem).value_counts(); big = set(sizes.index[sizes >= min_size]); changed = False
        for v in list(mem):
            if mem[v] in big: continue
            w = {}
            for u in H[v]:
                if mem[u] in big: w[mem[u]] = w.get(mem[u], 0) + 1
            if w:
                new = max(w, key=w.get)
                if new != mem[v]: mem[v] = new; changed = True
        if not changed: break
    sizes = pd.Series(mem).value_counts(); big = [m for m in sizes.index if sizes[m] >= min_size]; order = sorted(big, key=lambda m: -sizes[m]); mp = {m: i for i, m in enumerate(order)}
    return {v: mp.get(m, -1) for v, m in mem.items()}
def modules(H, max_mod=5, min_size=3):
    if PART:
        import p77_sbm_partitions as P77, p75_signed_modules as S75
        nodes = sorted(H.nodes)
        if PART_K:
            F = P77.fit(P77.signed_adjacency(H, nodes), PART_K, PART); z = F['z']; K = PART_K; how = f'K = {K} fixed'
            sizes = {m: (z == m).sum() for m in set(z)}; order = sorted(sizes, key=lambda m: -sizes[m]); mp = {m: k for k, m in enumerate(order)}
            mem = {v: mp[int(z[i])] for i, v in enumerate(nodes)}; meta = {mp[m]: int(F['nu'][m]) for m in order} if F['nu'] is not None else None
        else:
            mem, K, cv, F, meta = P77.partition(H, PART); how = f'K = {K} by network CV'
        global LAST_META; LAST_META = meta
        Wp, Wn = S75.weight_mats(H, nodes); lab = np.array([mem[v] for v in nodes])
        return mem, how, S75.signed_Q(Wp, Wn, lab, 1.0)
    if SIGNED:
        import p75_signed_modules as S75
        nodes = sorted(H.nodes); Wp, Wn = S75.weight_mats(H, nodes); mem, g, q, _ = S75.signed_modules(Wp, Wn, max_mod, min_size)
        return dict(zip(nodes, [int(m) for m in mem])), g, q
    return modules_unsigned(H, max_mod, min_size)
def modules_unsigned(H, max_mod=5, min_size=3):
    for res in [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15]:
        best, _, _ = leiden_best(H, res); mem = merge_small(H, best, min_size)
        if len({m for m in mem.values() if m >= 0}) <= max_mod: break
    comms = [set(v for v, m in mem.items() if m == q) for q in sorted({m for m in mem.values() if m >= 0})] + [{v} for v, m in mem.items() if m < 0]
    return mem, res, modularity(H, comms, weight=None)
def module_names(H, mem):
    clin_all = [v for v in H if kind[v] == 'clinical']; bg = {g: sum(G_OF.get(v) == g for v in clin_all) for g in GROUPS}
    out, used = {}, set()
    for m in sorted({x for x in mem.values() if x >= 0}):
        nodes = [v for v in H if mem[v] == m]; cl = [v for v in nodes if kind[v] == 'clinical']
        hub = max(nodes, key=lambda v: (H.degree(v), kind[v] == 'clinical')); hub_l = nlabel(hub)
        if cl:
            cnt = {g: sum(G_OF.get(v) == g for v in cl) for g in GROUPS}; enr = {g: (cnt[g] / len(cl)) / (bg[g] / len(clin_all)) if bg[g] else 0 for g in GROUPS}
            ranked = sorted([g for g in GROUPS if cnt[g] >= 2], key=lambda g: (-cnt[g], -enr[g]))
            if not ranked: ranked = sorted([g for g in GROUPS if cnt[g] >= 1], key=lambda g: (-cnt[g], -enr[g]))
            parts = [SHORT[g] for g in ranked]; name = ' + '.join(parts[:2])
            if name in used: name = f"{name} ({', '.join(LAB.get(v, v) for v in cl if G_OF.get(v) == ranked[0])})"
        else:
            name = 'taxa only'                                  # a module without a clinical variable
            if name in used: name = f'{name}, {hub_l}'
        name = name[0].upper() + name[1:]; used.add(name); out[m] = (name, hub_l)
    return out
def module_layout(H, mem, seed=3):
    mods = sorted({m for m in mem.values() if m >= 0}); k = len(mods); link = np.zeros((k, k))
    for u, v in H.edges():
        a, b = mem[u], mem[v]
        if a >= 0 and b >= 0 and a != b: link[mods.index(a), mods.index(b)] += 1; link[mods.index(b), mods.index(a)] += 1
    order = [0]
    while len(order) < k:
        cand = [i for i in range(k) if i not in order]; order.append(max(cand, key=lambda i: link[order[-1], i]))
    size = {m: sum(1 for v in H if mem[v] == m) for m in mods}; rad = {m: 0.26 + 0.1 * np.sqrt(size[m]) for m in mods}
    big = [m for m in mods if size[m] >= 6]; small = [m for m in mods if size[m] < 6]; order = [i for i in order if mods[i] in big]; kb = len(order)
    sep = max([rad[mods[order[i]]] + rad[mods[order[(i + 1) % kb]]] for i in range(kb)] + [0.5]) + 0.45 if kb > 1 else 0      # 0.45: modules kept apart so the junctions between them have room for labels (2026-10-21)
    Rc = sep / (2 * np.sin(np.pi / kb)) if kb > 1 else 0.0
    pos = {}
    def place(nodes, centre, r):
        # an explicit graph in a fixed node order: a networkx subgraph view of fewer than half the nodes iterates in set order (hash-seed dependent),
        # which made the spring layout differ between runs
        S = set(nodes); sub = nx.Graph(); sub.add_nodes_from(nodes); sub.add_edges_from((u, v) for u, v in H.edges() if u in S and v in S)
        sp = nx.spring_layout(sub, k=1.1 / np.sqrt(max(len(nodes), 2)), iterations=500, seed=seed, scale=r) if len(nodes) > 1 else {nodes[0]: np.zeros(2)}
        for v in nodes: pos[v] = np.asarray(centre) + sp[v]
    for rank_, i in enumerate(order):
        m = mods[i]; ang = 2 * np.pi * rank_ / kb + np.pi / 2; place([v for v in H if mem[v] == m], (Rc * np.cos(ang), Rc * np.sin(ang)), rad[m])
    centre_groups = [[v for v in H if mem[v] == m] for m in small] + ([[v for v in H if mem[v] < 0]] if any(mem[v] < 0 for v in H) else [])
    for q, nodes in enumerate(centre_groups):
        ang = 2 * np.pi * q / len(centre_groups); r0 = 0.0 if len(centre_groups) == 1 else 0.45
        place(nodes, (r0 * np.cos(ang), r0 * np.sin(ang)), 0.18 + 0.06 * np.sqrt(len(nodes)))
    return pos

# ------------------------------------------------------------------ node size, abundance, label tiers
def node_change(mask):
    out = {}
    for v in names:
        if kind[v] == 'taxon':
            Cm = D['clr'][LEVEL[v]]; cnt = D['counts'][LEVEL[v]]; d = Cm.loc[['A' + i for i in IDS], v].values - Cm.loc[['B' + i for i in IDS], v].values
            ab = (cnt.loc[v, ['A' + i for i in IDS]].values == 0) & (cnt.loc[v, ['B' + i for i in IDS]].values == 0); d = np.where(ab, np.nan, d)
        else: d = D['delta'].loc[IDS, v].values.astype(float)
        sd = np.nanstd(d); m = np.nanmean(d[mask]) if np.isfinite(d[mask]).sum() >= 3 else np.nan
        out[v] = abs(m) / sd if sd > 0 and np.isfinite(m) else 0.0
    return out
def node_delta_matrix():
    """per-node vector of 12-week changes over the 43 women (NaN = species undetected at both visits)."""
    out = {}
    for v in names:
        if kind[v] == 'taxon':
            Cm = D['clr'][LEVEL[v]]; cnt = D['counts'][LEVEL[v]]; d = Cm.loc[['A' + i for i in IDS], v].values - Cm.loc[['B' + i for i in IDS], v].values
            ab = (cnt.loc[v, ['A' + i for i in IDS]].values == 0) & (cnt.loc[v, ['B' + i for i in IDS]].values == 0); d = np.where(ab, np.nan, d)
        else: d = D['delta'].loc[IDS, v].values.astype(float)
        out[v] = d
    return out
DELTA = node_delta_matrix()
CHG = {'exercisers': node_change(EX), 'controls': node_change(~EX), 'HIIT': node_change(GRP == 'HIIT'), 'MICT': node_change(GRP == 'MICT')}
def nsize(z, base=20, gain=60): return base + gain * min(z, 1.5) / 1.5
REL = pd.concat([(D['counts'][lv] / D['counts'][lv].sum(0)).mean(1).reindex([v for v in names if LEVEL.get(v) == lv]) for lv in ['Species', 'Genus']]); ABUND_TOP = set(REL.reindex([v for v in names if kind[v] == 'taxon']).sort_values(ascending=False).head(15).index)
U59 = pd.read_csv(f'{OUT}/59_arrows_union.tsv', sep='\t'); FIG4_TAXA = set(U59[U59.key <= 30].taxon)
def fig4_match(v): return v in FIG4_TAXA or v.split(' ')[0] in FIG4_TAXA or genus_stem(v) in {genus_stem(t) for t in FIG4_TAXA if ' ' not in t}
def label_tiers(H):
    """species -> 1 / 2 / 3 (see header)."""
    tier = {}
    for v in H:
        if kind[v] != 'taxon': continue
        strong = any(kind[u] == 'clinical' and (eclass(H[v][u]['beta']) == 4 or H[v][u]['theta'] >= 0.7) for u in H[v])
        if fig4_match(v) or strong: tier[v] = 1
        elif genus_stem(v) in FAMILIAR or v in ABUND_TOP: tier[v] = 2
        else: tier[v] = 3
    return tier
LAB_FS = 5.0          # one label size for every node (v7.5); taxa italic, clinical upright, all regular weight and black
LAB_BOX = dict(fc='white', ec='none', alpha=0.72)   # translucent box behind every label so that it stays readable over the edges (text stays text in the SVG)

# ------------------------------------------------------------------ drawing primitives
def draw_edges(ax, H, pos, colour, width, alpha=0.95, z=1, ls='-'):
    for u, v, d in H.edges(data=True): ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=colour(u, v, d), lw=width(u, v, d), alpha=alpha, zorder=z + 0.2 * eclass(d['beta']), ls=ls, solid_capstyle='round')
SQ_SCALE = 0.6        # clinical squares drawn at 60 % of the circle area (PI 2026-10-22: squares slightly smaller)
NODE_DRAWN = {}       # (axes id, node) -> (marker area pt², marker, edge lw)
def draw_nodes(ax, nodes, pos, fill, size, lw=0.45, z=3, ec='#333333', lw_by=None):
    for v in nodes:
        sq = kind[v] == 'clinical'; s_ = size[v] * (SQ_SCALE if sq else 1.0); lw_ = (lw_by[v] if lw_by else lw)
        ax.scatter([pos[v][0]], [pos[v][1]], s=s_, marker='s' if sq else 'o', facecolor=fill[v], edgecolor=ec, lw=lw_, zorder=z)
        NODE_DRAWN[(id(ax), v)] = (s_, 's' if sq else 'o', lw_)
def node_radius_pt(v, size): return np.sqrt(size[v] * (SQ_SCALE if kind[v] == 'clinical' else 1.0)) / 2

def declutter(pos, H, size, axes_pt=360.0, pad=0.25, gap=5.0, gap_edge=3.0, iters=120):
    """push overlapping nodes apart and nodes off edges they do not belong to (v7.5).  Positions are in layout units; the drawn size is known
    only in points, so the data-per-point scale is taken from the width the axes will have (axes_pt).  Minimum centre distance = the two radii
    + gap points (an edge between two neighbours stays visible); minimum node–edge clearance = radius + gap_edge points.  Deterministic."""
    V = list(pos); P = np.array([pos[v] for v in V], float); r_pt = np.array([node_radius_pt(v, size) for v in V]); ix_ = {v: i for i, v in enumerate(V)}
    E = np.array([(ix_[u], ix_[v]) for u, v in H.edges() if u in ix_ and v in ix_], int).reshape(-1, 2)
    for _ in range(iters):
        moved = 0.0
        span = max(np.ptp(P, axis=0).max() + 2 * pad, 1e-6); dpp = span / axes_pt      # the drawing is scaled to the axes afterwards, so the point scale is re-taken from the current span
        r = r_pt * dpp; gap_d, ge_d = gap * dpp, gap_edge * dpp
        d = P[:, None, :] - P[None, :, :]; dist = np.hypot(d[..., 0], d[..., 1]); need = r[:, None] + r[None, :] + gap_d
        np.fill_diagonal(dist, np.inf)
        ii, jj = np.where(dist < need)
        for i, j in zip(ii, jj):
            if i >= j: continue
            u_ = d[i, j] / max(dist[i, j], 1e-9) if dist[i, j] > 1e-9 else np.array([1.0, 0.0]) * (1 if i % 2 else -1)
            s = 0.5 * (need[i, j] - dist[i, j]) * 0.6; P[i] += u_ * s; P[j] -= u_ * s; moved += s
        if len(E):
            A, B = P[E[:, 0]], P[E[:, 1]]; AB = B - A; L2 = np.maximum((AB ** 2).sum(1), 1e-12)
            for w in range(len(V)):
                t = np.clip(((P[w] - A) * AB).sum(1) / L2, 0, 1); Q = A + AB * t[:, None]; dv = P[w] - Q; dd = np.hypot(dv[:, 0], dv[:, 1])
                own = (E[:, 0] == w) | (E[:, 1] == w); clear = r[w] + ge_d; hit = (~own) & (dd < clear)
                for e in np.where(hit)[0]:
                    n_ = dv[e] / dd[e] if dd[e] > 1e-9 else np.array([-AB[e, 1], AB[e, 0]]) / np.sqrt(L2[e])
                    s = (clear - dd[e]) * 0.6; P[w] += n_ * s; moved += s
        if moved < 1e-4 * span: break
    return {v: P[i] for i, v in enumerate(V)}

def _box_ov(b1, b2): return max(0.0, min(b1[2], b2[2]) - max(b1[0], b2[0])) * max(0.0, min(b1[3], b2[3]) - max(b1[1], b2[1]))
def _seg_in_box(a, b, box, n=20):
    t = np.linspace(0, 1, n)[:, None]; pts = a + (b - a) * t
    return int(((pts[:, 0] > box[0]) & (pts[:, 0] < box[2]) & (pts[:, 1] > box[1]) & (pts[:, 1] < box[3])).sum())
_DIRS = [(0, 0.0), (315, 0.3), (180, 0.5), (45, 0.7), (270, 0.8), (90, 0.8), (225, 1.0), (135, 1.0), (337.5, 1.2), (22.5, 1.2), (202.5, 1.4), (157.5, 1.4), (292.5, 1.4), (247.5, 1.4), (67.5, 1.4), (112.5, 1.4)]   # preference: right, right-below, left, right-above, below, above, …
def label_nodes(ax, nodes, H, pos, fs=LAB_FS, all_species=False, tiers=None, obstacles=(), gaps=(1.0, 3.0, 5.5), box=True, fixed=None):
    """every clinical node and (unless all_species) the tier-1 taxa get a label next to the node, no leader line (v7.5): the label box is tried
    in 16 directions × three gaps and the position with the least cost is kept (cost: overlap with placed labels, nodes covered, edges crossed,
    direction preference right > left > below/above > diagonal, leaving the axes).  One font size, regular weight, black; taxa italic.
    A translucent white box behind the text keeps it readable where edges pass under it.
    fixed = {node: (dx, dy)}: labels drawn without a search, the left end of the baseline dx, dy points from the node centre (--pos)."""
    fig = ax.figure; fig.canvas.draw(); Tr = ax.transData.transform; inv = ax.transData.inverted(); k = fig.dpi / 72; tiers = tiers or {}; fixed = fixed or {}
    sel = [v for v in nodes if kind[v] == 'clinical' or all_species or tiers.get(v) == 1]
    sel = sorted(sel, key=lambda v: (v not in fixed, kind[v] != 'clinical', -H.degree(v)))          # given positions first; then clinical, then taxa by degree: the busiest nodes choose first
    A = {v: Tr(pos[v]) for v in nodes}; R_ = {v: (np.sqrt(NODE_DRAWN.get((id(ax), v), (40.0, 'o', 0.45))[0]) / 2 + 0.3) * k for v in nodes}
    edges = [(A[u], A[v], u, v) for u, v in H.edges() if u in A and v in A]
    ab = ax.get_window_extent(); axbox = [ab.x0, ab.y0, ab.x1, ab.y1]
    placed = [list(b) for b in obstacles]; out = {}
    for v in sel:
        runs = net_runs(v)
        if v in fixed:
            x0, y0 = inv.transform(A[v] + np.array(fixed[v], float) * k); objs = rich_text(ax, x0, y0, runs, ha='left', va='baseline', zorder=6, fontsize=fs, color='#111111')
            bb = matplotlib.transforms.Bbox.union([o.get_window_extent(fig.canvas.get_renderer()) for o in objs]); best = [bb.x0, bb.y0, bb.x1, bb.y1]; pd_ = 0.6 * k
            (x0, y0), (x1, y1) = inv.transform((best[0], best[1])), inv.transform((best[2], best[3]))
            if box: ax.add_patch(matplotlib.patches.Rectangle((x0, y0), x1 - x0, y1 - y0, zorder=5, lw=0, **LAB_BOX))
            placed.append([best[0] - pd_, best[1] - pd_, best[2] + pd_, best[3] + pd_]); out[v] = best; continue
        objs = rich_text(ax, 0.5, 0.5, runs, transform=ax.transAxes, fontsize=fs); fig.canvas.draw()
        bb = matplotlib.transforms.Bbox.union([o.get_window_extent() for o in objs]); [o.remove() for o in objs]; w, h = bb.width, bb.height
        a = A[v]; best, bc = None, np.inf
        for ang, pref in _DIRS:
            dx, dy = np.cos(np.radians(ang)), np.sin(np.radians(ang))
            for g in gaps:
                t = a + np.array([dx, dy]) * (R_[v] + g * k)
                x0 = t[0] - (0 if dx > 0.3 else w if dx < -0.3 else w / 2); y0 = t[1] - (0 if dy > 0.3 else h if dy < -0.3 else h / 2); bx = [x0, y0, x0 + w, y0 + h]
                c = sum(_box_ov(bx, b) for b in placed) / (k * k) * 1.5
                c += 40 * sum(1 for u in nodes if u != v and bx[0] - R_[u] < A[u][0] < bx[2] + R_[u] and bx[1] - R_[u] < A[u][1] < bx[3] + R_[u])
                c += sum((1.0 if v in (eu, ev) else 2.5) * _seg_in_box(p, q, bx) for p, q, eu, ev in edges)
                outside = max(0, axbox[0] - bx[0]) + max(0, bx[2] - axbox[2]) + max(0, axbox[1] - bx[1]) + max(0, bx[3] - axbox[3]); c += 2.0 * outside / k
                c += 3.0 * pref + 0.8 * g
                if c < bc: best, bc = bx, c
        (x0, y0), (x1, y1) = inv.transform((best[0], best[1])), inv.transform((best[2], best[3])); pd_ = 0.6 * k
        if box: ax.add_patch(matplotlib.patches.Rectangle((x0, y0), x1 - x0, y1 - y0, zorder=5, lw=0, **LAB_BOX))
        rich_text(ax, x0, y0, runs, ha='left', va='bottom', zorder=6, fontsize=fs, color='#111111')
        placed.append([best[0] - pd_, best[1] - pd_, best[2] + pd_, best[3] + pd_]); out[v] = best
    return out
def finish(ax, pos, title=None, fs=5.8, pad=0.25):
    ax.set_axis_off(); ax.set_aspect('equal'); xs = np.array([p[0] for p in pos.values()]); ys = np.array([p[1] for p in pos.values()])
    ax.set_xlim(xs.min() - pad, xs.max() + pad); ax.set_ylim(ys.min() - pad, ys.max() + pad)
    if title: ax.set_title(title, fontsize=fs, pad=2, loc='left', linespacing=1.15)

# ------------------------------------------------------------------ edge fate between a reference network and another group
def edge_fate(Href, theta_o, beta_o, sign_o=None, lost_at=0.2, keep_at=0.5):
    """fate of every edge of Href in the other group.  The two signs compared are the signs in the subsample fits of each group (sign_ref,
    sign_other); without a sign matrix for the other group, the sign of its coefficient is used (0 = no sign)."""
    rows = []
    for u, v, d in Href.edges(data=True):
        i, j = ix[u], ix[v]; to, bo = theta_o[i, j], beta_o[i, j]; so = int(sign_o[i, j]) if sign_o is not None else 0
        if not so: so = int(np.sign(bo))
        f = 'lost' if to < lost_at else 'weakened' if to < keep_at else 'retained'
        if f != 'lost' and so != 0 and so != d['sign']: f = 'reversed'
        rows.append(dict(u=u, v=v, kind=ekind(u, v), theta_ref=d['theta'], beta_ref=d['beta'], sign_ref=d['sign'], theta_other=to, beta_other=bo, sign_other=so, change=d['sign'] * (bo - d['beta']), fate=f, maintained=f in ('retained', 'weakened')))
    return pd.DataFrame(rows)
def overlap_p(Href, theta_o, lost_at=0.2):
    N = len(iu[0]); K = int((theta_o[iu] >= lost_at).sum()); n = Href.number_of_edges(); k = sum(1 for u, v in Href.edges() if theta_o[ix[u], ix[v]] >= lost_at)
    return k, n, K, N, float(hypergeom.sf(k - 1, N, K, n)), n * K / N
FCOL = {'retained': '#2A9D8F', 'weakened': '#A9DBD6', 'reversed': '#C0392B', 'lost': LOST}
def fate_bar(FT, name, xlabel, folder, title=None, note=None):
    fig = new_fig(72, 44); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.26, right=0.84, top=0.8, bottom=0.3)[0])
    kinds_ = ['taxon–taxon', 'clinical–clinical', 'taxon–clinical'][::-1]
    for yi, k2 in enumerate(kinds_):
        sub = FT[FT.kind == k2]; left = 0
        for c in ['retained', 'weakened', 'reversed', 'lost']:
            n = int((sub.fate == c).sum()); ax.barh(yi, n, left=left, color=FCOL[c], height=0.62, lw=0); left += n
        m = int(sub.maintained.sum()); ax.text(left + 0.8, yi, f'{m}/{len(sub)} ({100 * m / max(len(sub), 1):.0f}%)', va='center', fontsize=4.8)
    ax.set_yticks(range(3)); ax.set_yticklabels(kinds_, fontsize=5.4); ax.tick_params(axis='x', labelsize=4.8, length=2); ax.set_xlabel(xlabel, fontsize=5.4)
    ax.set_xlim(0, FT.kind.value_counts().max() * 1.35)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)
    ax.legend(handles=[matplotlib.patches.Patch(color=FCOL[c], label=c) for c in ['retained', 'weakened', 'reversed', 'lost']], fontsize=4.6, frameon=False, ncol=4, loc='upper center', bbox_to_anchor=(0.45, 1.3), handlelength=1.0, columnspacing=0.9)
    if title: fig.text(0.02, 0.97, title, fontsize=5.6, va='top')
    if note: fig.text(0.02, 0.0, '\n'.join(textwrap.wrap(note, 120)), fontsize=4.0, va='bottom', color='#444444', linespacing=1.2)
    save_panel(fig, name, folder=folder); plt.close(fig)

# ================================================================== method switch
def set_method(m, t_ref=0.5):
    global TH, BE, SG, BINS, WLAB, WSYM, METHOD
    METHOD = m; TH = {g: M72[m][g]['theta'] for g in ['exercisers', 'controls']}; BE = {g: np.nan_to_num(M72[m][g]['W'], nan=0.0) for g in ['exercisers', 'controls']}; SG = {g: M72[m][g].get('sign') for g in ['exercisers', 'controls']}
    WLAB, WSYM = METHODS[m][1], METHODS[m][2]
    Href = active(graph(TH['exercisers'], BE['exercisers'], t_ref, SG['exercisers'])); sc = np.array([abs(d['beta']) for u, v, d in Href.edges(data=True) if ekind(u, v) == 'taxon–clinical'])   # v7.3: class limits at the drawn θ
    BINS = np.quantile(sc, [0.2, 0.4, 0.6, 0.8]) if len(sc) >= 5 else np.quantile(np.array([abs(d['beta']) for u, v, d in Href.edges(data=True)]), [0.2, 0.4, 0.6, 0.8])
    print(f'[{m}] |{WSYM}| class limits:', BINS.round(3))

# ================================================================== pruning
def prune_clinical(H):
    """remove clinical variables without a taxon neighbour (they only duplicate another clinical variable or stand alone), then isolated nodes."""
    H2 = H.copy(); drop = [v for v in H2 if kind[v] == 'clinical' and not any(kind[u] == 'taxon' for u in H2[v])]
    H2.remove_nodes_from(drop); H2 = active(H2); return H2, drop

# ================================================================== layouts
def pack_components(H, fn):
    """lay out each connected component with fn (scaled by sqrt of its size); the largest at the centre, the others on a ring around it."""
    comps = sorted(nx.connected_components(H), key=len, reverse=True); pos = {}
    for q, c in enumerate(comps):
        sub = nx.Graph(); nodes = sorted(c); sub.add_nodes_from(nodes); sub.add_edges_from((u, v, d) for u, v, d in H.edges(data=True) if u in c and v in c)
        r = 0.18 * np.sqrt(len(nodes)) if len(nodes) > 1 else 0.0; p = fn(sub) if len(nodes) > 1 else {nodes[0]: np.zeros(2)}
        P = np.array([p[v] for v in nodes]); P = P - P.mean(0); s = np.abs(P).max() if len(nodes) > 1 else 1.0; P = P / (s if s > 0 else 1.0) * r
        if q == 0: centre = np.zeros(2); R0 = r
        else: ang = 2 * np.pi * (q - 1) / max(len(comps) - 1, 1) + np.pi / 4; centre = (R0 + 0.35 + r) * np.array([np.cos(ang), np.sin(ang)])
        for v, xy in zip(nodes, P): pos[v] = centre + xy
    return pos
def layout_spring(H, mem, seed=3): return pack_components(H, lambda S: nx.spring_layout(S, k=1.6 / np.sqrt(S.number_of_nodes()), iterations=600, seed=seed, weight='theta'))
def layout_kk(H, mem, seed=3): return pack_components(H, lambda S: nx.kamada_kawai_layout(S, weight=None))
def layout_fa2(H, mem, seed=3):
    def fn(S):
        try: return nx.forceatlas2_layout(S, max_iter=600, seed=seed, scaling_ratio=2.0, gravity=1.0, strong_gravity=False, weight='theta')
        except Exception: return nx.spring_layout(S, seed=seed)
    return pack_components(H, fn)
def layout_spring_module(H, mem, seed=3):
    p0 = module_layout(H, mem, seed)
    def fn(S):
        W = nx.Graph(); W.add_nodes_from(S.nodes)
        for u, v, d in S.edges(data=True): W.add_edge(u, v, w=(1.0 if mem[u] == mem[v] and mem[u] >= 0 else 0.3) * (0.5 + d['theta']))
        init = {v: p0[v] for v in S}; P = np.array(list(init.values())); sc = np.abs(P - P.mean(0)).max() or 1.0; init = {v: (p0[v] - P.mean(0)) / sc for v in S}
        return nx.spring_layout(W, pos=init, k=2.2 / np.sqrt(S.number_of_nodes()), iterations=120, seed=seed, weight='w')
    return pack_components(H, fn)
def layout_circle(H, mem, seed=3):
    mods = sorted({m for m in mem.values()}, key=lambda m: (m < 0, m)); blocks = [[v for v in sorted(H.nodes, key=lambda v: (-H.degree(v), v)) if mem[v] == m] for m in mods]
    n = H.number_of_nodes(); gap = 2.5; total = n + gap * len(blocks); pos = {}; a = np.pi / 2
    for b in blocks:
        for v in b: pos[v] = np.array([np.cos(a), np.sin(a)]); a -= 2 * np.pi / total
        a -= 2 * np.pi * gap / total
    return pos
def layout_signed(H, mem, seed=3):
    """signed force layout (for signed modules): only positive edges attract (weight θ); members of a module are tied by a weak extra spring
    (0.25); negative edges exert no pull, so they are drawn as the long links between positively knit groups.  Starts from the module layout."""
    p0 = module_layout(H, mem, seed); W = nx.Graph(); W.add_nodes_from(H.nodes)
    for u, v, d in H.edges(data=True):
        W.add_edge(u, v, w=(0.5 + d['theta']) if d['sign'] > 0 else 0.12)          # negative edges: a weak tether only, so they stretch between groups
    by = {}
    for v in H: by.setdefault(mem.get(v, -1), []).append(v)
    for m, vs in by.items():
        if m < 0: continue
        for a in range(len(vs)):
            for b in range(a + 1, len(vs)):
                if not W.has_edge(vs[a], vs[b]): W.add_edge(vs[a], vs[b], w=0.25 / max(len(vs) / 10, 1))
    P = np.array([p0[v] for v in H]); c = P.mean(0); sc = np.abs(P - c).max() or 1.0; init = {v: (p0[v] - c) / sc for v in H}
    pos = nx.spring_layout(W, pos=init, k=2.2 / np.sqrt(H.number_of_nodes()), iterations=300, seed=seed, weight='w')
    # radial square-root compression about the median: the dense core opens up, nodes held only by long negative tethers come closer
    P = np.array([pos[v] for v in H]); c = np.median(P, 0); d = P - c; r = np.hypot(d[:, 0], d[:, 1]); rmax = r.max() or 1.0
    f = np.where(r > 0, rmax * np.sqrt(r / rmax) / np.maximum(r, 1e-12), 1.0); P2 = c + d * f[:, None]
    pos2 = {v: P2[i] for i, v in enumerate(H)}
    # module centroids pulled towards the centre of the drawing (PI 2026-11-02): the long negative between-module edges dominated the picture
    # and the short positive within-module edges were hard to see; each module keeps its internal arrangement
    gc = np.median(P2, 0)
    for m, vs in by.items():
        if m < 0:
            for v in vs: pos2[v] = gc + (pos2[v] - gc) * UNAS_PULL        # unassigned nodes (only negative ties) brought nearer
            continue
        cm = np.mean([pos2[v] for v in vs], 0); cm2 = gc + (cm - gc) * MOD_PULL
        for v in vs: pos2[v] = cm2 + (pos2[v] - cm) * MOD_SPREAD          # centroids closer, members spread a little wider
    # detached components (v7.5): the spring layout only repels them, so they drifted far away and shrank the drawing; they are packed
    # below the lower-right corner of the main component instead
    comps = sorted(nx.connected_components(H), key=len, reverse=True)
    if len(comps) > 1:
        P = np.array([pos2[v] for v in comps[0]]); x1, y0 = P[:, 0].max(), P[:, 1].min(); span = np.ptp(P, axis=0).max(); x = x1 - 0.1 * span
        for c in comps[1:]:
            Q = np.array([pos2[v] for v in c]); w = np.ptp(Q, axis=0) if len(c) > 1 else np.zeros(2); x -= w[0] + 0.08 * span
            for v in c: pos2[v] = np.array([x, y0 - 0.14 * span - w[1]]) + (pos2[v] - Q.min(0))      # component moved as a block, its own arrangement kept
    return pos2
MOD_PULL, MOD_SPREAD, UNAS_PULL = 0.64, 1.45, 0.62       # signed layout (v7.5): centroids closer (74 %), modules themselves wider (×1.45), unassigned radius ×0.70; declutter() then removes overlaps
LAYOUTS = {'signed': layout_signed, 'module': module_layout, 'spring_module': layout_spring_module, 'spring': layout_spring, 'kk': layout_kk, 'fa2': layout_fa2}

# ================================================================== build / draw
def build(g, t, pruned=False, layout='module', seed=3):
    H = active(graph(TH[g], BE[g], t, SG[g])); dropped = []
    if pruned: H, dropped = prune_clinical(H)
    mem, res, q = modules(H); nm = module_names(H, mem)
    if PART and LAST_META: nm = {m: (f"{a} [camp {'A' if LAST_META.get(m, 1) > 0 else 'B'}]", b) for m, (a, b) in nm.items()}
    pos = declutter(LAYOUTS[layout](H, mem, seed), H, {v: nsize(CHG[g][v]) for v in H})
    labpos = ring = None
    if POSFILE and not pruned and layout == MAIN_LAYOUTS[0]:
        P0 = pd.read_csv(POSFILE if os.path.isabs(POSFILE) else f'{IN}/{POSFILE}', sep='\t').set_index('node')
        if set(H) <= set(P0.index):
            pos = {v: np.array([P0.x[v], P0.y[v]], float) for v in H}; layout = f'{layout}, positions kept'
            if {'label_dx', 'label_dy'} <= set(P0.columns): labpos = {v: (float(P0.label_dx[v]), float(P0.label_dy[v])) for v in H if np.isfinite(P0.label_dx[v]) and np.isfinite(P0.label_dy[v])}
            if 'ring_group' in P0.columns: ring = {v: int(P0.ring_group[v]) for v in H}
        else: print('--pos: the file does not list every node of this network; a new layout is used')
    return dict(H=H, mem=mem, res=res, Q=q, names=nm, pos=pos, group=g, t=t, tiers=label_tiers(H), dropped=dropped, layout=layout, pruned=pruned, labpos=labpos, ring=ring)
def relayout(net, layout, seed=3): n2 = dict(net); n2['pos'] = declutter(LAYOUTS[layout](net['H'], net['mem'], seed), net['H'], {v: nsize(CHG[net['group']][v]) for v in net['H']}); n2['layout'] = layout; n2['labpos'] = None; return n2
def mfill(net, nodes): return {v: (MODCOL[net['mem'][v] % len(MODCOL)] if net['mem'].get(v, -1) >= 0 else UNAS) for v in nodes}
def legend_modules(ax, net, fs=4.6, extra=(), loc='upper left', where=(0, 1)):
    H_ = net['H']; comp = {k: (sum(1 for v in H_ if net['mem'][v] == k and kind[v] == 'taxon'), sum(1 for v in H_ if net['mem'][v] == k and kind[v] == 'clinical')) for k in net['names']}
    h = [matplotlib.patches.Patch(color=MODCOL[k % len(MODCOL)], label=f"M{k + 1}  {nm}  ({comp[k][0]} {'taxon' if comp[k][0] == 1 else 'taxa'}, {comp[k][1]} clin.)") for k, (nm, hub) in sorted(net['names'].items())]
    if any(m < 0 for m in net['mem'].values()): h.append(matplotlib.patches.Patch(color=UNAS, label='unassigned'))
    h += [matplotlib.lines.Line2D([], [], marker='o', ls='none', mfc='white', mec='#333333', mew=0.5, ms=3.6, label='taxon (ΔCLR)'), matplotlib.lines.Line2D([], [], marker='s', ls='none', mfc='white', mec='#333333', mew=0.5, ms=3.6, label='clinical variable (Δ)')] + list(extra)
    return ax.legend(handles=h, loc=loc, bbox_to_anchor=where, fontsize=fs, frameon=False, handlelength=1.3, labelspacing=0.4, borderaxespad=0)
def main_network(ax, net, chg, fs_lab=LAB_FS, labels=True, all_species=False, obstacles=()):
    H, pos = net['H'], net['pos']; dense = H.number_of_edges() > 400
    draw_edges(ax, H, pos, lambda u, v, d: ecol(d['beta'], d.get('sign', 0)), lambda u, v, d: (0.2 + 0.5 * d['theta']) if dense else (0.3 + 0.75 * d['theta']), alpha=0.75 if dense else 0.9)
    nodes = list(H.nodes)
    draw_nodes(ax, nodes, pos, mfill(net, nodes), {v: nsize(chg[v]) for v in nodes})       # v7.5: one ring width for every node (the label marks the Fig. 4A / strong-edge taxa)
    finish(ax, pos)
    if labels: label_nodes(ax, nodes, H, pos, fs=fs_lab, obstacles=obstacles, all_species=all_species, tiers=net['tiers'], fixed=net.get('labpos'))
def fig_size_for(net, w_mm=130, extra_mm=6, lo=95, hi=175):
    """figure height that follows the layout's aspect (v7.5: less empty space around the drawing)."""
    P = np.array(list(net['pos'].values())); sx, sy = np.ptp(P, axis=0) + 0.5
    return w_mm, float(np.clip((w_mm - 2) * sy / sx + extra_mm, lo, hi))
def inset_network(ax, net, theta_o, beta_o, chg, FT, scale=0.4):
    H, pos = net['H'], net['pos']; alive = set(FT.loc[FT.fate != 'lost', ['u', 'v']].values.ravel())
    for r in FT.itertuples():
        x = [pos[r.u][0], pos[r.v][0]]; y = [pos[r.u][1], pos[r.v][1]]
        if r.fate == 'lost': ax.plot(x, y, color=LOST, lw=0.35, zorder=0.8)
        else: ax.plot(x, y, color=ecol(r.beta_other, r.sign_other), lw=0.4 + 1.2 * r.theta_other, zorder=1, solid_capstyle='round')
    nodes = list(H.nodes); fill = mfill(net, nodes); fill = {v: (fill[v] if v in alive else '#F2F2F2') for v in nodes}
    draw_nodes(ax, nodes, pos, fill, {v: nsize(chg[v]) * scale for v in nodes}, lw=0.3, ec='#555555'); finish(ax, pos, pad=0.15)

TITLE = {'exercisers': 'Exercisers (n = 28)', 'controls': 'Controls (n = 15)'}
def main_figure(net, g_ref, g_other, name, folder, full_page=True, all_taxa=False):      # v7.5: only the Fig. 4A / strong-edge taxa are labelled in the main drawing
    H = net['H']; FT = edge_fate(H, TH[g_other], BE[g_other], SG[g_other]); vc = FT.fate.value_counts(); k, n, K, N, p, exp = overlap_p(H, TH[g_other])
    chg_ref, chg_other = CHG[g_ref], CHG[g_other]; mlab = METHODS[METHOD][0]
    ver = ('pruned: clinical variables without a taxon edge removed' if net['pruned'] else 'full') + f"; layout {net['layout']}"
    if full_page:
        fig = new_fig(200, 135); gs = fig.add_gridspec(1, 2, left=0.003, right=0.997, top=0.965, bottom=0.005, wspace=0.0, width_ratios=[1, 0.42])
        ax = fig.add_subplot(gs[0]); lg = fig.add_subplot(gs[1]); lg.set_axis_off()
        main_network(ax, net, chg_ref, all_species=all_taxa)
        ax.set_title(f"{TITLE[g_ref]}, {mlab}{', ' + LVL_TAG if LVL_TAG else ''}, θ ≥ {net['t']}: {H.number_of_nodes()} nodes, {H.number_of_edges()} edges; {(PART_LAB[PART] + ' (' + net['res'] + ')') if PART else ('signed modules' if SIGNED else 'Leiden') + ' (res. ' + str(net['res']) + ')'} {len(net['names'])} modules, Q = {net['Q']:.2f}  [{ver}]", fontsize=5.2, loc='left', pad=2)
        legend_bins(lg, x0=0.04, y0=0.60, w=0.92, h=0.085, title=f'{WLAB} ({g_ref})')
        ia = lg.inset_axes([0.04, 0.09, 0.92, 0.47]); inset_network(ia, net, TH[g_other], BE[g_other], chg_other, FT)
        ia.set_title(f"{TITLE[g_other]}, same layout: maintained {int(FT.maintained.sum())}/{len(FT)} edges\n({vc.get('retained', 0)} retained, {vc.get('weakened', 0)} weakened); {vc.get('reversed', 0)} reversed, {vc.get('lost', 0)} lost (pale grey); pale node = no maintained edge", fontsize=4.6, loc='left', pad=2, linespacing=1.2)
        legend_modules(lg, net, fs=4.6, extra=[matplotlib.lines.Line2D([], [], color=LOST, lw=1.0, label=f'edge lost in the {g_other} (θ < 0.2; inset only)')], where=(0.04, 1.0))
        drop_txt = ('removed (no taxon edge): ' + ', '.join(clab(v) for v in net['dropped'])) if net['pruned'] else ''
        lg.text(0.04, 0.08, f"main: edge colour = {WSYM} class and width = θ in the {g_ref}; node size = |mean standardised 12-week change|;\n" + ('every taxon labelled' if all_taxa else 'taxa labelled when they belong to a Fig. 4A pair or have a top-class / θ ≥ 0.7 edge to a clinical variable; the others are listed in Table S15a') +
                f".\ninset: the same edges with the {g_other}' {WSYM} class (colour) and θ (width); node size = change in the {g_other}.\nOverlap of the two edge sets (θ ≥ 0.2 in the {g_other}): {k} of {n}, expected {exp:.1f} by chance, hypergeometric P = {p:.2g}.\n" + '\n'.join(textwrap.wrap(drop_txt, 110)), fontsize=3.9, transform=lg.transAxes, va='top', color='#444444', linespacing=1.3)
        save_panel(fig, name, folder=folder); plt.close(fig)
        fig = new_fig(50, 50); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.005, right=0.995, top=0.995, bottom=0.005)[0]); inset_network(ax, net, TH[g_other], BE[g_other], chg_other, FT); save_panel(fig, name + '_inset_only', folder=folder); plt.close(fig)
        fig = new_fig(48, 60); ax = fig.add_subplot(111); ax.set_axis_off(); legend_modules(ax, net, fs=5.0, extra=[matplotlib.lines.Line2D([], [], color=LOST, lw=1.0, label=f'edge lost in the {g_other}')]); legend_bins(ax, x0=0.0, y0=0.0, fs=4.6, title=f'{WSYM} ({g_ref})', w=1.0, h=0.14); save_panel(fig, name + '_legend', folder=folder); plt.close(fig)
    W, Hh = fig_size_for(net); fig = new_fig(W, Hh); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.005, right=0.995, top=1 - 5 / Hh, bottom=0.005)[0]); main_network(ax, net, chg_ref, all_species=all_taxa); legend_bins(ax, title=f'{WSYM} ({g_ref})', w=0.45, h=0.065 * 133 / Hh)
    ax.set_title(f"{TITLE[g_ref]}, {mlab}{', ' + LVL_TAG if LVL_TAG else ''}, θ ≥ {net['t']}: {H.number_of_nodes()} nodes, {H.number_of_edges()} edges, {len(net['names'])} modules (Q = {net['Q']:.2f})  [{ver}]", fontsize=4.6, loc='left', pad=2)
    save_panel(fig, name + ('_main_only' if full_page else ''), folder=folder); plt.close(fig)
    return FT, (k, n, K, N, p, exp)

def layout_sheet(net, g_ref, name, folder):
    fig = new_fig(180, 125); gs = fig.add_gridspec(2, 3, left=0.005, right=0.995, top=0.93, bottom=0.01, wspace=0.03, hspace=0.12)
    for i, lay in enumerate(LAYOUTS):
        n2 = relayout(net, lay); ax = fig.add_subplot(gs[i // 3, i % 3]); H, pos = n2['H'], n2['pos']
        draw_edges(ax, H, pos, lambda u, v, d: ecol(d['beta'], d.get('sign', 0)), lambda u, v, d: 0.3 + 0.9 * d['theta'], alpha=0.85)
        nodes = list(H.nodes); draw_nodes(ax, nodes, pos, mfill(n2, nodes), {v: nsize(CHG[g_ref][v], 7, 26) for v in nodes}, lw=0.3); finish(ax, pos, pad=0.12)
        for v in nodes:
            if kind[v] == 'clinical': ax.text(pos[v][0], pos[v][1] - 0.035, clab(v), fontsize=2.8, ha='center', va='top', zorder=6)
        # mean drawn edge length relative to the layout size, as a quick figure of merit
        P = np.array([pos[v] for v in nodes]); span = np.ptp(P, axis=0).max(); L = np.mean([np.hypot(*(pos[u] - pos[v])) for u, v in H.edges()]) / span
        between = sum(1 for u, v in H.edges() if n2['mem'][u] != n2['mem'][v]); Lb = np.mean([np.hypot(*(pos[u] - pos[v])) for u, v in H.edges() if n2['mem'][u] != n2['mem'][v]] or [0]) / span
        ax.set_title(f"{lay}:  mean edge length {L:.2f} of the span; between-module edges ({between}) {Lb:.2f}", fontsize=4.8, loc='left', pad=2)
    fig.text(0.005, 0.985, f"{TITLE[g_ref]}, {METHODS[METHOD][0]}, θ ≥ {net['t']}, {'pruned' if net['pruned'] else 'full'}: the same network and modules under five layouts (pastel = module; edge colour = sign/size class; clinical labels only)", fontsize=5.6, va='top')
    save_panel(fig, name, folder=folder); plt.close(fig)


def module_panels(net, g_ref, g_other, folder, prefix):
    """one figure per module: the module's nodes and within-module edges on their own spring layout (every node labelled), the same module with the
    other group's estimate (grey = lost), and the list of edges leaving the module."""
    H, mem = net['H'], net['mem']; FT = edge_fate(H, TH[g_other], BE[g_other], SG[g_other]); fate = {frozenset((r.u, r.v)): r for r in FT.itertuples()}
    for k, (nm, hub) in sorted(net['names'].items()):
        nodes = [v for v in H if mem[v] == k]
        if len(nodes) < 3: continue
        S = nx.Graph(); S.add_nodes_from(nodes); S.add_edges_from((u, v, d) for u, v, d in H.edges(data=True) if mem[u] == k and mem[v] == k)
        out_edges = [(u, v, d) for u, v, d in H.edges(data=True) if (mem[u] == k) != (mem[v] == k)]
        pos = nx.spring_layout(S, k=1.8 / np.sqrt(max(len(nodes), 2)), iterations=600, seed=3, weight='theta') if S.number_of_edges() else nx.circular_layout(S)
        pos = declutter(pos, S, {v: nsize(CHG[g_ref][v]) for v in nodes}, axes_pt=250.0, pad=0.2, gap=22.0, gap_edge=6.0)      # room for the full names
        fig = new_fig(200, 100); gs = fig.add_gridspec(1, 3, left=0.005, right=0.995, top=0.91, bottom=0.02, wspace=0.04, width_ratios=[1.4, 0.8, 0.6])
        ax = fig.add_subplot(gs[0]); draw_edges(ax, S, pos, lambda u, v, d: ecol(d['beta'], d.get('sign', 0)), lambda u, v, d: 0.3 + 0.9 * d['theta'])
        fill = {v: MODCOL[k % len(MODCOL)] for v in nodes}; draw_nodes(ax, nodes, pos, fill, {v: nsize(CHG[g_ref][v]) for v in nodes}); finish(ax, pos, pad=0.2)
        label_nodes(ax, nodes, S, pos, all_species=True, tiers=net['tiers'])
        nt = sum(1 for v in nodes if kind[v] == 'taxon'); nc = len(nodes) - nt
        ax.set_title(f"M{k + 1}  {nm}  ({nt} taxa, {nc} clinical; {S.number_of_edges()} edges within, {len(out_edges)} to other modules; hub {hub})\n{TITLE[g_ref]}, {METHODS[METHOD][0]}, θ ≥ {net['t']}", fontsize=5.4, loc='left', pad=3, linespacing=1.2)
        ax2 = fig.add_subplot(gs[1]); kept = 0
        for u, v, d in S.edges(data=True):
            r = fate[frozenset((u, v))]
            if r.fate == 'lost': ax2.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=LOST, lw=0.5, zorder=0.8)
            else: ax2.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=ecol(r.beta_other, r.sign_other), lw=0.5 + 1.5 * r.theta_other, zorder=1, solid_capstyle='round'); kept += 1
        alive = {x for u, v in S.edges() if fate[frozenset((u, v))].fate != 'lost' for x in (u, v)}
        draw_nodes(ax2, nodes, pos, {v: (fill[v] if v in alive else '#F2F2F2') for v in nodes}, {v: nsize(CHG[g_other][v]) for v in nodes}, lw=0.35, ec='#555555'); finish(ax2, pos, pad=0.2)
        for v in nodes:
            if kind[v] == 'clinical': ax2.text(pos[v][0], pos[v][1] - 0.05, clab(v), fontsize=3.6, ha='center', va='top', zorder=6, color='#333333')
        ax2.set_title(f"{TITLE[g_other]}, same positions:" + chr(10) + f"{kept} of {S.number_of_edges()} within-module edges maintained" + chr(10) + "(θ ≥ 0.2, same sign); grey = lost", fontsize=4.8, loc='left', pad=3, linespacing=1.2)
        ax3 = fig.add_subplot(gs[2]); ax3.set_axis_off(); legend_bins(ax3, x0=0.0, y0=0.86, w=1.0, h=0.12, fs=4.2, title=f'{WSYM} ({g_ref})')
        lines = [f"edges to other modules ({len(out_edges)}):"]
        for u, v, d in sorted(out_edges, key=lambda e: -e[2]['theta'])[:28]:
            a, b = (u, v) if mem[u] == k else (v, u); lines.append(f"  {dlab(a)} – {dlab(b)} [M{mem[b] + 1}]  {WSYM} {bfmt(d)}, θ {d['theta']:.2f}")
        if len(out_edges) > 28: lines.append(f"  … and {len(out_edges) - 28} more")
        ax3.text(0.0, 0.80, '\n'.join(lines), fontsize=3.8, va='top', transform=ax3.transAxes, color='#333333', linespacing=1.25, family='DejaVu Sans')
        save_panel(fig, f'{prefix}_M{k + 1}', folder=os.path.join(folder, 'modules')); plt.close(fig)

KEY_HUBS = ['Insulin', 'Ruthenibacterium lactatiformans', 'Blautia_A_141781 obeum', 'TC', 'Lachnospira eligens', 'Fibrinogen', 'Bacteroides_H caccae', 'TNF_alpha',
            'Acetatifactor sp900066565', 'Monocyte', 'Faecalibacterium prausnitzii_C_71358']   # Fig. 4 pairs; drawn when present in the network
def hub_panels(net, g_ref, folder, prefix, extra=()):
    """ego view of key nodes (PI 2026-11-02): the node at the centre, its first neighbours on a ring grouped by module (by ring_group of --pos when
    the drawing keeps an earlier geometry), every edge among them
    (negative and cross-module edges included; edges among the neighbours in pale), all labels.  One panel per module hub and per KEY_HUBS node."""
    H, mem = net['H'], net['mem']; hubs = []
    for k in sorted(net['names']): hubs.append(max([x for x in H if mem[x] == k], key=lambda x: (H.degree(x), kind[x] == 'clinical')))
    for v in extra:
        if v in H and v not in hubs: hubs.append(v)
    for c in hubs:
        ring = net.get('ring') or mem; nb = sorted(H[c], key=lambda v: (ring.get(v, 99), kind[v], -H[c][v]['theta']))
        if not nb: continue
        pos = {c: np.zeros(2)}
        for i, v in enumerate(nb):
            a = np.pi / 2 - 2 * np.pi * i / len(nb); pos[v] = np.array([np.cos(a), np.sin(a)])
        ring2 = []                                                      # a node with fewer than three neighbours: its neighbours' neighbours on an outer ring
        if len(nb) < 3:
            for v in nb:
                nn = [u for u in sorted(H[v], key=lambda u: -H[v][u]['theta']) if u != c and u not in nb and u not in ring2][:8]
                a0 = np.arctan2(pos[v][1], pos[v][0]); span = np.pi / (1.6 if len(nb) > 1 else 1.0)
                for j, u in enumerate(nn): a = a0 + span * ((j + 0.5) / len(nn) - 0.5); pos[u] = 2.0 * np.array([np.cos(a), np.sin(a)]); ring2.append(u)
        S = H.subgraph([c] + nb + ring2); among = nx.Graph(); among.add_edges_from((u, v, d) for u, v, d in S.edges(data=True) if c not in (u, v) and not (u in ring2 and v in ring2))
        spokes = nx.Graph(); spokes.add_edges_from((u, v, d) for u, v, d in S.edges(data=True) if c in (u, v))
        fig = new_fig(95, 95); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.02, right=0.98, top=0.9, bottom=0.02)[0])
        if among.number_of_edges(): draw_edges(ax, among, pos, lambda u, v, d: ecol(d['beta'], d.get('sign', 0)), lambda u, v, d: 0.25 + 0.6 * d['theta'], alpha=0.5, z=0.5)
        draw_edges(ax, spokes, pos, lambda u, v, d: ecol(d['beta'], d.get('sign', 0)), lambda u, v, d: 0.5 + 1.6 * d['theta'], alpha=0.95, z=1)
        L = 2.7 if ring2 else 1.6; kL = L / 1.6
        nodes = [c] + nb + ring2; draw_nodes(ax, nodes, pos, mfill(net, nodes), {v: nsize(CHG[g_ref][v]) * (1.7 if v == c else 1.1 if v in nb else 0.8) for v in nodes}, lw_by={v: (1.0 if v == c else 0.5) for v in nodes})
        for v in nb + ring2:
            x, y = pos[v]; r_ = np.hypot(x, y); ux, uy = x / r_, y / r_; ha = 'left' if ux > 0.15 else 'right' if ux < -0.15 else 'center'; va = 'bottom' if uy > 0.15 else 'top' if uy < -0.15 else 'center'
            runs = net_runs(v); lx, ly = x + 0.14 * kL * ux, y + 0.14 * kL * uy
            rich_text(ax, lx, ly, runs, ha=ha, va=va, fontsize=LAB_FS + 0.4 if v in nb else LAB_FS - 0.4, zorder=6, color='#111111')     # v7.5: one style (regular, black); second ring a little smaller
            if v in nb:
                d = H[c][v]; ya, vaa = (ly + 0.11 * kL, 'bottom') if va == 'bottom' else (ly - 0.11 * kL, 'top') if va == 'top' else (ly - 0.07 * kL, 'top')   # the β / θ note sits outside the name, away from the ring
                ax.text(lx, ya, f"{WSYM} {bfmt(d)}, θ {d['theta']:.2f}", fontsize=3.8, ha=ha, va=vaa, color='#666666', zorder=6)
        runs = net_runs(c); rich_text(ax, 0, -0.2 * kL, runs, ha='center', va='top', fontsize=LAB_FS + 1.4, weight='bold', zorder=6)
        ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_axis_off(); ax.set_aspect('equal')
        m = mem.get(c, -1); mname = net['names'][m][0] if m >= 0 else 'unassigned'; nmod = len({mem.get(v, -1) for v in nb})
        neg = sum(1 for v in nb if H[c][v]['sign'] < 0); cross = sum(1 for v in nb if mem.get(v, -1) != m)
        ax.set_title(f"{nlabel(c)} (M{m + 1} {mname}) and its {len(nb)} first neighbours: {neg} negative, {cross} in other modules ({nmod} modules touched)\n"
                     f"{TITLE[g_ref]}, {METHODS[METHOD][0]}, θ ≥ {net['t']}; spokes = edges of the centre node, pale = edges among the neighbours{'; outer ring = second neighbours' if ring2 else ''}; fill = module", fontsize=5.0, loc='left', pad=3, linespacing=1.2)
        safe = re.sub(r'[^A-Za-z0-9]+', '_', nlabel(c)).strip('_'); save_panel(fig, f'{prefix}_{safe}', folder=os.path.join(folder, 'hubs')); plt.close(fig)

# ================================================================== loop
def run(thetas, only=(), refs=()):
    os.makedirs(f'{OUT}/73_edge_fate', exist_ok=True); os.makedirs(f'{OUT}/73_modules', exist_ok=True)
    SUMMARY = []
    for t in thetas:
        for m in METHODS:
            if only and m not in only: continue
            set_method(m, t)
            for g_ref, g_other, refname in [('exercisers', 'controls', 'exercise_ref')]:          # control-referenced views dropped (PI 2026-10-22)
                if refs and refname not in refs: continue
                folder = os.path.join(ROOT4, f'theta_{t}', refname, m) if NETFILE == '_net71.pkl' else os.path.join(ROOT4, f'theta_{t:.2f}'); os.makedirs(folder, exist_ok=True)
                tag = f'{m}_theta{t}_{refname}' if NETFILE == '_net71.pkl' else f"{ARGV.get('root', 'net').replace('/', '_')}_theta{t:.2f}"
                for pruned in ([False, True] if R['VARS'] else [False]):
                    ver = 'pruned' if pruned else 'full'
                    try: net = build(g_ref, t, pruned=pruned, layout=MAIN_LAYOUTS[0])
                    except Exception as e: print('skip', tag, ver, e); continue
                    if net['H'].number_of_edges() == 0: print('empty', tag, ver); continue
                    FT, OV = main_figure(net, g_ref, g_other, f'main_{ver}_{MAIN_LAYOUTS[0]}', folder)
                    for lay in MAIN_LAYOUTS[1:]: main_figure(relayout(net, lay), g_ref, g_other, f'main_{ver}_{lay}', folder)
                    module_panels(net, g_ref, g_other, folder, f'module_{ver}'); hub_panels(net, g_ref, folder, f'hub_{ver}', KEY_HUBS)
                    FT.to_csv(f'{OUT}/73_edge_fate/{tag}_{ver}.tsv', sep='\t', index=False)
                    os.makedirs(f'{OUT}/73_layout', exist_ok=True); pd.DataFrame([dict(node=v, x=float(net['pos'][v][0]), y=float(net['pos'][v][1])) for v in net['H']]).to_csv(f'{OUT}/73_layout/{tag}_{ver}.tsv', sep='\t', index=False)
                    fate_bar(FT, f'fate_{ver}', f'{g_ref[:-1]} edges (θ ≥ {t}, {m})', folder, title=f"{METHODS[m][0]}, {TITLE[g_ref]} → {g_other}, {ver}", note=f'maintained = retained + weakened (same sign).  Overall {int(FT.maintained.sum())}/{len(FT)}; overlap at θ_other ≥ 0.2: {OV[0]}/{OV[1]} vs {OV[5]:.1f} expected, hypergeometric P = {OV[4]:.2g}')
                    layout_sheet(net, g_ref, f'layouts_{ver}', folder)
                    H = net['H']; kinds = pd.Series([ekind(u, v) for u, v in H.edges()]).value_counts()
                    pd.DataFrame([dict(node=v, kind=kind[v], label=nlabel(v), module=f"M{net['mem'][v] + 1}" if net['mem'][v] >= 0 else 'unassigned', module_name=net['names'].get(net['mem'][v], ('unassigned', ''))[0], degree=H.degree(v), degree_clinical=sum(1 for u in H[v] if kind[u] == 'clinical'), degree_taxon=sum(1 for u in H[v] if kind[u] == 'taxon'), label_tier=net['tiers'].get(v, '')) for v in H]).to_csv(f'{OUT}/73_modules/{tag}_{ver}.tsv', sep='\t', index=False)
                    SUMMARY.append(dict(method=m, theta=t, reference=g_ref, version=ver, nodes=H.number_of_nodes(), taxa=sum(1 for v in H if kind[v] == 'taxon'), clinical=sum(1 for v in H if kind[v] == 'clinical'), edges=H.number_of_edges(),
                                        taxon_taxon=int(kinds.get('taxon–taxon', 0)), clinical_clinical=int(kinds.get('clinical–clinical', 0)), taxon_clinical=int(kinds.get('taxon–clinical', 0)), negative_share=round(np.mean([d['sign'] < 0 for *_, d in H.edges(data=True)]), 3),
                                        modules=len(net['names']), leiden_res=net['res'], Q=round(net['Q'], 3), module_names='; '.join(f"M{k + 1} {v[0]}" for k, v in sorted(net['names'].items())),
                                        maintained_other=int(FT.maintained.sum()), maintained_taxon_clinical=int(FT[FT.kind == 'taxon–clinical'].maintained.sum()), maintained_clinical_clinical=int(FT[FT.kind == 'clinical–clinical'].maintained.sum()), maintained_taxon_taxon=int(FT[FT.kind == 'taxon–taxon'].maintained.sum()),
                                        overlap_k=OV[0], overlap_expected=round(OV[5], 1), overlap_P=OV[4], dropped_clinical=', '.join(net['dropped'])))
                    print(tag, ver, 'nodes', H.number_of_nodes(), 'edges', H.number_of_edges(), 'modules', len(net['names']), 'maintained', int(FT.maintained.sum()), 'dropped', len(net['dropped']), flush=True)
                    S = pd.DataFrame(SUMMARY); f = f'{OUT}/73_network_variants_summary.tsv' if NETFILE == '_net71.pkl' else f"{OUT}/77_{ARGV.get('root', 'net').replace('/', '_')}_summary.tsv"
                    if os.path.exists(f):
                        old = pd.read_csv(f, sep='\t'); S = pd.concat([old, S]).drop_duplicates(['method', 'theta', 'reference', 'version'], keep='last')
                    S.sort_values(['theta', 'method', 'reference', 'version']).to_csv(f, sep='\t', index=False)
    print('done')

if __name__ == '__main__':
    thetas = [float(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else ['0.4', '0.5', '0.6'])]
    run(thetas, [a[7:] for a in sys.argv if a.startswith('--only=')], [a[6:] for a in sys.argv if a.startswith('--ref=')])
