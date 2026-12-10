"""p00_setup.py — shared settings and helpers for the exercise–microbiome pipeline (Python mirror of R/00_setup.R)
Palette, fonts, panel export (SVG + JPG), and statistics helpers (ANCOVA contrasts, BH-FDR, paired tests,
PCoA, PERMANOVA with restricted permutations, Gower distance).
"""
import os, re, shutil, numpy as np, pandas as pd, warnings
from scipy import stats
from scipy.spatial.distance import pdist, squareform
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
warnings.filterwarnings('ignore')

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # analysis root (this file is in 06_scripts/python)
PAPER = os.environ.get('EXMB_PAPER', os.path.join(ROOT, '_paper'))   # 01_manuscript, 02_figures_illustrator, 07_tables live in the paper folder
IN = f'{ROOT}/04_input'
OUT = f'{ROOT}/05_output'            # result tables and caches (_*.pkl)
PANELS = f'{ROOT}/03_figure_panels'  # Figure1 … Figure6, SuppFigure3: the panels used in 02_figures_illustrator
FIGS = SFIGS = PANELS
OTHER = f'{PANELS}/_not_in_figures'  # every other panel a script draws when it is re-run (alternatives; not part of the figure set)
# panel stem -> figure folder(s); a panel not listed here is written to OTHER
ROUTE = {
    'Fig1A_study_design': ['Figure1'],
    'Fig1B_alt_BMI': ['Figure1'],
    'Fig1C_clinical_trajectories': ['Figure1'],
    'Fig1_alt_clinical_forest_representative': ['Figure1'],
    'Fig1D_composite_indices_radar': ['Figure1'],
    'FigS3A_rarefaction_observed_6_groups': ['Figure2'],
    'Fig2_robustAitchison_Genus_A_alt_PCoA_week12_PCo1_PCo2': ['Figure2'],
    'Fig2_robustAitchison_Genus_B_PCo_variance_and_P_pooled': ['Figure2'],
    'Fig2E_annotated_ternary_week12_Species_vertex_edge_red_families': ['Figure2'],
    'Fig3E_alt_LEfSe_rCLR_week12_stacked_merged_species_plus_genus_only': ['Figure2'],
    'Fig3A_mirror_cochange_annotated_Species': ['Figure3'],
    'Fig3_sig_cluster_membership': ['Figure3'],
    'Fig3C_cluster_raincloud_week12_3arms_Species': ['Figure3', 'SuppFigure3'],
    'Fig3A_dendrogram_annotated_sparcc_Species': ['SuppFigure3'],
    'Fig6A_pathway_overview_scatter': ['Figure6'],
    'Fig6B_HIIT_vs_MICT_pathway_groups': ['Figure6'],
    'Fig6C_propionate_routes_HIIT_vs_MICT': ['Figure6'],
    'Fig6D_P108_MCM_change_MICT_vs_HIIT': ['Figure6'],
    'Fig6E_K01847_Genus_stratified_bars': ['Figure6'],
    'Fig6F_K01847_Genus_contribution_HIIT_vs_MICT': ['Figure6'],
}
for d in (OUT, PANELS):
    os.makedirs(d, exist_ok=True)

# ------------------------------------------------------------------ palette (edit here to recolour everything)
COL = {'Control': '#8C8C8C', 'MICT': '#E6872E', 'HIIT': '#6F63B5', 'Exercise': '#4B3F8F',
       'Before': '#FFFFFF', 'After': None, 'pos': '#B2182B', 'neg': '#2166AC', 'grey': '#BDBDBD', 'dark': '#333333'}
GROUPS = ['Control', 'MICT', 'HIIT']
MARK = {'Control': 'o', 'MICT': '^', 'HIIT': 's'}

# ------------------------------------------------------------------ fonts: Arial requested; Liberation Sans is metric-identical
rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
                 'font.size': 7, 'axes.titlesize': 8, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
                 'legend.fontsize': 6.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                 'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'axes.spines.top': False, 'axes.spines.right': False,
                 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'figure.dpi': 110, 'savefig.dpi': 300,
                 'mathtext.default': 'regular', 'legend.frameon': False, 'axes.unicode_minus': False,
                 # remaining mathtext (italic P, log2 subscripts) in the same Arial-metric face, so that SVG glyphs carry font-style: italic
                 'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.bf': 'Liberation Sans:bold', 'mathtext.cal': 'Liberation Sans', 'mathtext.sf': 'Liberation Sans', 'mathtext.tt': 'Liberation Mono'})
MM = 1 / 25.4  # inch per mm

def new_fig(w_mm, h_mm):
    return plt.figure(figsize=(w_mm * MM, h_mm * MM))

def save_panel(fig, name, folder=None, jpg_dpi=300):
    """Write <name>.svg (text kept as text, font Arial) and <name>.jpg.  With no folder (or the old PANELS / SFIGS defaults) the panel goes to
    its figure folder from ROUTE, or to 03_figure_panels/_not_in_figures when it is not part of the figure set."""
    dests = [folder] if folder not in (None, PANELS) else [os.path.join(PANELS, f) for f in ROUTE.get(name, [])] or [OTHER]
    for d in dests: os.makedirs(d, exist_ok=True)
    svg = os.path.join(dests[0], name + '.svg'); jpg = os.path.join(dests[0], name + '.jpg')
    fig.savefig(svg, format='svg', bbox_inches='tight', pad_inches=0.02)
    txt = open(svg).read().replace('Liberation Sans', 'Arial').replace('DejaVu Sans', 'Arial')
    open(svg, 'w').write(txt)
    try:
        import svg_merge_text; svg_merge_text.merge_svg(svg)      # multi-run labels -> one editable text object (Illustrator)
    except Exception as e: print('svg_merge_text skipped:', e)
    fig.savefig(jpg, format='jpg', dpi=jpg_dpi, bbox_inches='tight', pad_inches=0.02, facecolor='white', pil_kwargs={'quality': 92})
    plt.close(fig)
    for d in dests[1:]: shutil.copy2(svg, d); shutil.copy2(jpg, d)
    return svg

def panel_label(ax, s, dx=-0.08, dy=1.04, size=10):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=size, fontweight='bold', va='bottom', ha='left')

_PLACEHOLDER = re.compile(r'^(sp\d+|[A-Z]{1,6}[-_]?\d[\w-]*)$')      # GTDB placeholder names: sp900066305, UBA5905, CAG-317, ER4, BX12, RUG13077
def italic_taxon(name):
    """Return a matplotlib string with Latin taxon names italic and everything else upright:
    'Unclassified' / 'Uncl.', GTDB placeholder names (UBA5905, CAG-317, ER4, sp900066305) and numeric id suffixes (Blautia_A_141781 -> italic
    'Blautia_A' + upright '_141781') stay upright; Latin stems with a GTDB letter suffix (Bacteroides_H, prausnitzii_C) are italic."""
    out = []
    for tok in str(name).split(' '):
        if tok in ('Unclassified', 'Uncl.') or _PLACEHOLDER.match(tok): out.append(tok); continue
        m = re.match(r'^([A-Za-z][a-z]+(?:_[A-Z]{1,2})?)(.*)$', tok)
        if m: out.append(r'$\it{' + _tex(m.group(1)) + '}$' + m.group(2))
        else: out.append(tok)
    return ' '.join(out)

def _tex(s):
    return s.replace(' ', r'\ ').replace('_', r'\_')

# ------------------------------------------------------------------ rich text: italic runs as separate Text objects (Illustrator-safe)
# matplotlib's mathtext ($\it{..}$) is written to SVG glyph by glyph (one <tspan> per letter, font-style 'oblique'), which Illustrator
# imports as loose letters without the italic face.  rich_text() draws a label as consecutive plain Text objects (upright / italic),
# each a single <text> element with font-style: italic, positioned from the measured advance widths of the Arial-metric font.
from matplotlib.font_manager import FontProperties
def taxon_runs(name):
    """Split a taxon name into [(text, italic)] runs with the italic_taxon() rule (Latin stems italic; 'Unclassified', GTDB
    placeholders and numeric id suffixes upright); adjacent runs of the same style are merged."""
    runs = []
    for k, tok in enumerate(str(name).split(' ')):
        if k: runs.append([' ', runs[-1][1] if runs else False])                          # the space takes the style of the word before it, so 'Genus species' stays one run
        if tok in ('Unclassified', 'Uncl.') or _PLACEHOLDER.match(tok): runs.append([tok, False]); continue
        m = re.match(r'^([A-Za-z][a-z]+(?:_[A-Z]{1,2})?)(.*)$', tok)
        if m:
            runs.append([m.group(1), True])
            if m.group(2): runs.append([m.group(2), False])
        else: runs.append([tok, False])
    merged = []
    for s, it in runs:
        if merged and merged[-1][1] == it: merged[-1][0] += s
        else: merged.append([s, it])
    return [(s, it) for s, it in merged]

def rich_text(ax, x, y, runs, ha='left', va='center', rotation=0, fontsize=None, color='black', transform=None, zorder=None, weight='normal', prefix='', suffix='', **kw):
    """Draw `runs` ([(string, italic)] or a taxon name, split by taxon_runs) at (x, y) of `transform` (default data) as consecutive
    Text objects; ha / va / rotation (degrees, about the anchor) apply to the whole label.  Returns the list of Text objects."""
    if isinstance(runs, str): runs = taxon_runs(runs)
    runs = ([(prefix, False)] if prefix else []) + list(runs) + ([(suffix, False)] if suffix else [])
    fig = ax.figure; transform = transform if transform is not None else ax.transData; fontsize = fontsize or rcParams['font.size']
    r = fig.canvas.get_renderer(); k = 72 / fig.dpi
    props = [FontProperties(size=fontsize, style='italic' if it else 'normal', weight=weight) for _, it in runs]
    widths = [r.get_text_width_height_descent(s, p, ismath=False)[0] * k for (s, _), p in zip(runs, props)]
    _, h, d = r.get_text_width_height_descent('Hg', props[0], ismath=False); h, d = h * k, d * k      # line height / descent (points)
    th = np.radians(rotation); ux, uy = np.cos(th), np.sin(th); vx, vy = -np.sin(th), np.cos(th)
    pos = {'left': 0.0, 'center': -sum(widths) / 2, 'right': -sum(widths)}[ha]
    base = {'baseline': 0.0, 'center': -(h / 2 - d), 'center_baseline': -(h / 2 - d), 'top': -(h - d), 'bottom': d}[va]
    texts = []
    for (s, it), p, w in zip(runs, props, widths):
        tr = matplotlib.transforms.offset_copy(transform, fig=fig, x=pos * ux + base * vx, y=pos * uy + base * vy, units='points')
        texts.append(ax.text(x, y, s, fontsize=fontsize, fontstyle='italic' if it else 'normal', fontweight=weight, color=color, ha='left', va='baseline',
                             rotation=rotation, rotation_mode='anchor', transform=tr, zorder=zorder, **kw)); pos += w
    return texts

def taxon_ticklabels(ax, positions, names, axis='y', fontsize=None, pad=3.5, rotation=0, colors=None, weights=None, suffixes=None, prefixes=None):
    """Replace the tick labels of `axis` by rich_text labels (italic taxon names, Illustrator-safe).  positions in data units;
    pad = distance from the axis in points; y labels are right-aligned, x labels centred (or right-aligned when rotated)."""
    fontsize = fontsize or rcParams[f'{axis}tick.labelsize']; n = len(names); out = []
    colors = colors or ['black'] * n; weights = weights or ['normal'] * n; suffixes = suffixes or [''] * n; prefixes = prefixes or [''] * n
    if axis == 'y':
        ax.set_yticks(list(positions)); ax.set_yticklabels([''] * n); tr = matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData)
        for p, nm, c, w, sf, pf in zip(positions, names, colors, weights, suffixes, prefixes):
            out.append(rich_text(ax, 0, p, nm, ha='right', va='center', fontsize=fontsize, color=c, weight=w, suffix=sf, prefix=pf,
                                 transform=matplotlib.transforms.offset_copy(tr, fig=ax.figure, x=-pad, y=0, units='points')))
    else:
        ax.set_xticks(list(positions)); ax.set_xticklabels([''] * n); tr = matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes)
        for p, nm, c, w, sf, pf in zip(positions, names, colors, weights, suffixes, prefixes):
            out.append(rich_text(ax, p, 0, nm, ha='right' if rotation else 'center', va='center' if rotation else 'top', rotation=rotation, fontsize=fontsize, color=c, weight=w, suffix=sf, prefix=pf,
                                 transform=matplotlib.transforms.offset_copy(tr, fig=ax.figure, x=0, y=-pad, units='points')))
    return out

def rich_legend(ax, entries, x, y, transform=None, fontsize=5.5, title=None, title_fontsize=None, patch_w=8, patch_h=None, gap=1.2, text_pad=3, ncol=1, col_w=70, marker=None, color='black'):
    """Manual legend with rich-text labels: entries = [(colour or None, runs-or-name, bold)] (colour None = header row without swatch),
    anchored at the upper-left corner (x, y) of `transform` (default axes fraction); sizes in points.  Returns the offset (points,
    negative = downward) of the bottom of the last row relative to y."""
    transform = transform if transform is not None else ax.transAxes; fig = ax.figure; patch_h = patch_h or fontsize * 1.05; row = fontsize * 1.25 + gap
    if title: rich_text(ax, x, y, [(title, False)], ha='left', va='top', fontsize=title_fontsize or fontsize + 0.3, weight='bold', transform=transform, color=color); y_off = -(title_fontsize or fontsize + 0.3) * 1.35
    else: y_off = 0.0
    per_col = int(np.ceil(len(entries) / ncol)); ys = []; cur = 0.0                     # an entry (None, None, None) is a half-height gap
    for i, (col, runs, bold) in enumerate(entries):
        if i % per_col == 0: cur = 0.0
        step = row / 2 if runs is None else row; ys.append(y_off - cur - step / 2); cur += step
    for i, (col, runs, bold) in enumerate(entries):
        if runs is None: continue
        c = i // per_col; yy = ys[i]; xx = c * col_w
        if col is not None:
            da = matplotlib.offsetbox.DrawingArea(patch_w, patch_h, 0, 0)
            da.add_artist(matplotlib.patches.Rectangle((0, 0), patch_w, patch_h, facecolor=col, edgecolor='none') if marker is None else matplotlib.lines.Line2D([patch_w / 2], [patch_h / 2], marker=marker, color=col, ls='none', ms=patch_h * 0.9))
            ax.add_artist(matplotlib.offsetbox.AnnotationBbox(da, (x, y), xybox=(xx, yy - patch_h / 2), xycoords=transform, boxcoords='offset points', box_alignment=(0, 0), frameon=False, pad=0, annotation_clip=False))
        rich_text(ax, x, y, runs, ha='left', va='center', fontsize=fontsize, color=color, weight='bold' if bold else 'normal', transform=matplotlib.transforms.offset_copy(transform, fig=fig, x=xx + (patch_w + text_pad if col is not None else 0), y=yy, units='points'))
    return min(ys) - row / 2 if ys else y_off

def fmt_p(p, prefix='P'):
    if p is None or (isinstance(p, float) and np.isnan(p)): return 'NA'
    if p < 0.001: return f'{prefix} < 0.001'
    return f'{prefix} = {p:.3f}' if p < 0.01 else f'{prefix} = {p:.2f}'

def stars(p):
    return '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''

# ------------------------------------------------------------------ statistics
def bh(p):
    p = np.asarray(p, float); out = np.full(len(p), np.nan); m = ~np.isnan(p)
    pp = p[m]; n = len(pp)
    if n == 0: return out
    o = np.argsort(pp); ro = np.empty(n, int); ro[o] = np.arange(n)
    q = np.minimum.accumulate((pp[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    out[m] = np.minimum(q[ro], 1); return out

def ols(y, X):
    X = np.asarray(X, float); y = np.asarray(y, float); n, p = X.shape
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta; df = n - p
    s2 = (resid @ resid) / df; cov = s2 * np.linalg.pinv(X.T @ X); se = np.sqrt(np.diag(cov))
    t = beta / se; pv = 2 * stats.t.sf(np.abs(t), df)
    return beta, se, pv, df

def ancova_contrasts(after, before, group, covars=None):
    """Baseline-adjusted ANCOVA: after ~ before (+ covars) + group. Returns the four contrasts
    MICT−C, HIIT−C, Exercise−C (pooled, separate model) and HIIT−MICT with estimate, SE, 95% CI, P."""
    after = np.asarray(after, float); before = np.asarray(before, float); group = pd.Series(group).astype(str).values
    ok = ~(np.isnan(after) | np.isnan(before))
    a, b, g = after[ok], before[ok], group[ok]
    cov = None if covars is None else np.asarray(covars, float)[ok]
    def design(cols):
        X = [np.ones(len(a)), b] + ([cov[:, i] for i in range(cov.shape[1])] if cov is not None else []) + cols
        return np.column_stack(X)
    res = {}
    X3 = design([(g == 'MICT').astype(float), (g == 'HIIT').astype(float)])
    be, se, pv, df = ols(a, X3); k = X3.shape[1]
    tcrit = stats.t.ppf(0.975, df)
    res['MICT_vs_C'] = (be[k - 2], se[k - 2], be[k - 2] - tcrit * se[k - 2], be[k - 2] + tcrit * se[k - 2], pv[k - 2])
    res['HIIT_vs_C'] = (be[k - 1], se[k - 1], be[k - 1] - tcrit * se[k - 1], be[k - 1] + tcrit * se[k - 1], pv[k - 1])
    # HIIT − MICT from the same model
    C = np.zeros(k); C[k - 1] = 1; C[k - 2] = -1
    s2 = ((a - X3 @ be) @ (a - X3 @ be)) / df; covb = s2 * np.linalg.pinv(X3.T @ X3)
    est = C @ be; sed = np.sqrt(C @ covb @ C); p = 2 * stats.t.sf(abs(est / sed), df)
    res['HIIT_vs_MICT'] = (est, sed, est - tcrit * sed, est + tcrit * sed, p)
    X2 = design([(g != 'Control').astype(float)])
    be, se, pv, df = ols(a, X2); k = X2.shape[1]; tcrit = stats.t.ppf(0.975, df)
    res['Ex_vs_C'] = (be[k - 1], se[k - 1], be[k - 1] - tcrit * se[k - 1], be[k - 1] + tcrit * se[k - 1], pv[k - 1])
    return res

def paired_test(after, before):
    d = np.asarray(after, float) - np.asarray(before, float); d = d[~np.isnan(d)]
    if len(d) < 3 or np.all(d == 0): return dict(n=len(d), mean_change=np.nan, median_change=np.nan, p_wilcoxon=np.nan, dz=np.nan)
    try: p = stats.wilcoxon(d).pvalue
    except ValueError: p = np.nan
    return dict(n=len(d), mean_change=d.mean(), median_change=np.median(d), p_wilcoxon=p, dz=d.mean() / d.std(ddof=1) if d.std(ddof=1) > 0 else np.nan)

def pcoa(D, k=10):
    """classical MDS (negative eigenvalues dropped); returns coordinates (DataFrame) and proportion explained."""
    n = D.shape[0]; A = -0.5 * np.asarray(D, float) ** 2
    J = np.eye(n) - np.ones((n, n)) / n; B = J @ A @ J
    w, v = np.linalg.eigh(B); idx = np.argsort(w)[::-1]; w = w[idx]; v = v[:, idx]
    pos = w > 1e-10; coords = v[:, pos] * np.sqrt(w[pos]); expl = w[pos] / w[pos].sum()
    k = min(k, pos.sum())
    return pd.DataFrame(coords[:, :k], index=D.index, columns=[f'PCo{i+1}' for i in range(k)]), expl[:k]

def permanova(D, groups, nperm=999, strata=None, seed=1):
    """One-way PERMANOVA (pseudo-F on a distance matrix) with permutations optionally restricted within strata."""
    rng = np.random.default_rng(seed); D = np.asarray(D, float); n = D.shape[0]
    codes = pd.Categorical(groups).codes; a = codes.max() + 1
    A = -0.5 * D ** 2; J = np.eye(n) - np.ones((n, n)) / n; G = J @ A @ J; sst = np.trace(G)
    def F(c):
        H = np.zeros((n, n))
        for i in range(a):
            m = c == i; H[np.ix_(m, m)] = 1.0 / m.sum()
        ssa = np.trace(H @ G); return (ssa / (a - 1)) / ((sst - ssa) / (n - a)), ssa / sst
    f0, r2 = F(codes); cnt = 0
    strata = None if strata is None else pd.Categorical(strata).codes
    for _ in range(nperm):
        if strata is None: pc = rng.permutation(codes)
        else:
            pc = codes.copy()
            for s in np.unique(strata):
                m = np.where(strata == s)[0]; pc[m] = codes[m][rng.permutation(len(m))]
        if F(pc)[0] >= f0 - 1e-12: cnt += 1
    return dict(R2=r2, F=f0, P=(cnt + 1) / (nperm + 1), n=n)

def gower(X):
    """Gower distance for numeric variables (range-normalised Manhattan averaged over variables, NA-aware)."""
    X = np.asarray(X, float); rng_ = np.nanmax(X, axis=0) - np.nanmin(X, axis=0); rng_[rng_ == 0] = 1
    Z = X / rng_; n = Z.shape[0]; D = np.zeros((n, n))
    for i in range(n):
        d = np.abs(Z - Z[i]); D[i] = np.nanmean(d, axis=1)
    return D

def spearman_matrix(A, B):
    """Spearman rho and P between every column of A and every column of B (pairwise complete)."""
    rho = np.full((A.shape[1], B.shape[1]), np.nan); pv = rho.copy()
    for i in range(A.shape[1]):
        for j in range(B.shape[1]):
            x = A[:, i]; y = B[:, j]; m = ~(np.isnan(x) | np.isnan(y))
            if m.sum() >= 5:
                r, p = stats.spearmanr(x[m], y[m]); rho[i, j] = r; pv[i, j] = p
    return rho, pv


# ------------------------------------------------------------------ shared settings of the microbe–clinical analyses (p06, p20, p21)
ASSOC_COVARS = ['Age', 'BMI']   # participant-level covariates of every partial Spearman correlation (age; baseline BMI). All participants are women, so sex is constant.
CLIN_PANEL = ['Glucose', 'HbA1c', 'Insulin', 'TC', 'TG', 'HDL', 'LDL', 'FFA',                                   # metabolic
              'CRP', 'IL_6', 'TNF_alpha', 'Fibrinogen', 'Leptin', 'Adiponectin', 'Resistin',                    # inflammation / adipokines
              'Weight', 'BMI', 'Body_fat_mass', 'Body_fat_pct', 'Muscle_mass', 'Skeletal_muscle_mass', 'Waist_circumference',   # body composition
              'SBP', 'DBP', 'FMD', 'PWV_R', 'PWV_L', 'VO2peak', 'Grip_strength_R']                               # cardiovascular / fitness
SIG_MARK = [(0.01, '●'), (0.05, '○'), (0.10, '*')]     # significance tiers used on heat maps and rings: * P < 0.1, ○ P < 0.05, ● P < 0.01
def sig_mark(p):
    if p is None or not np.isfinite(p): return ''
    for cut, sym in SIG_MARK:
        if p < cut: return sym
    return ''

def partial_spearman_block(X, Y, Z):
    """Partial Spearman correlation of every column of X with every column of Y given the covariates Z (ranks residualised on the
    ranked covariates; covariate columns with > 2 distinct values are ranked, binary ones used as they are). NaNs in X are handled
    per X column × Y column (pairwise complete), so robust-CLR matrices (NaN at zero counts) can be passed directly.
    Returns rho (p x q), P (p x q), n (p x q)."""
    X = np.asarray(X, float); Y = np.asarray(Y, float); Z = np.asarray(Z, float).reshape(len(X), -1)
    Zr = np.column_stack([np.ones(len(X))] + [stats.rankdata(Z[:, j]) if len(np.unique(Z[:, j])) > 2 else Z[:, j] for j in range(Z.shape[1])])
    k = Z.shape[1]; p, q = X.shape[1], Y.shape[1]; rho = np.full((p, q), np.nan); P = rho.copy(); n = np.zeros((p, q), int)
    okz = ~np.isnan(Zr).any(axis=1); nanx = np.isnan(X).any(axis=0)
    def one(x, y, m):
        nj = int(m.sum())
        if nj < 6 + k: return np.nan, np.nan, nj
        rx = stats.rankdata(x[m]); ry = stats.rankdata(y[m]); Zm = Zr[m]
        beta = np.linalg.lstsq(Zm, np.column_stack([rx, ry]), rcond=None)[0]; E = np.column_stack([rx, ry]) - Zm @ beta; E = E - E.mean(axis=0)
        sd = E.std(axis=0)
        if (sd == 0).any(): return np.nan, np.nan, nj
        r = (E[:, 0] * E[:, 1]).mean() / (sd[0] * sd[1]); df = nj - 2 - k; t = r * np.sqrt(df / max(1 - r ** 2, 1e-12))
        return r, 2 * stats.t.sf(abs(t), df), nj
    for j in range(q):
        my = okz & ~np.isnan(Y[:, j])
        if not nanx.any():                                                   # fast path: one residualisation for all X columns
            nj = int(my.sum()); n[:, j] = nj
            if nj < 6 + k: continue
            Rx = np.apply_along_axis(stats.rankdata, 0, X[my]); ry = stats.rankdata(Y[my, j]); Zm = Zr[my]
            beta = np.linalg.lstsq(Zm, np.column_stack([Rx, ry]), rcond=None)[0]; E = np.column_stack([Rx, ry]) - Zm @ beta
            E = E - E.mean(axis=0); sd = E.std(axis=0); sd[sd == 0] = np.nan
            r = (E[:, :-1] * E[:, -1:]).mean(axis=0) / (sd[:-1] * sd[-1]); df = nj - 2 - k
            t = r * np.sqrt(df / np.clip(1 - r ** 2, 1e-12, None)); rho[:, j] = r; P[:, j] = 2 * stats.t.sf(np.abs(t), df)
        else:
            for i in range(p):
                rho[i, j], P[i, j], n[i, j] = one(X[:, i], Y[:, j], my & ~np.isnan(X[:, i]))
    return rho, P, n

def corr_block(X, Y, method='spearman'):
    """Plain Pearson / Spearman correlation of every column of X with every column of Y (pairwise complete). Returns rho, P, n."""
    X = np.asarray(X, float); Y = np.asarray(Y, float); p, q = X.shape[1], Y.shape[1]
    rho = np.full((p, q), np.nan); P = rho.copy(); n = np.zeros((p, q), int)
    for i in range(p):
        for j in range(q):
            m = ~(np.isnan(X[:, i]) | np.isnan(Y[:, j])); n[i, j] = m.sum()
            if m.sum() < 6: continue
            x, y = X[m, i], Y[m, j]
            if np.std(x) == 0 or np.std(y) == 0: continue
            r, pv = (stats.pearsonr if method == 'pearson' else stats.spearmanr)(x, y); rho[i, j] = r; P[i, j] = pv
    return rho, P, n

def write_table(df, name, folder=OUT):
    path = os.path.join(folder, name + ('.tsv' if not name.endswith('.tsv') else ''))
    df.to_csv(path, sep='\t', index=False); return path

def repel_labels(ax, texts, anchors=None, n_iter=250, step=1.5, pad=1.0, line_color='#888888', line_lw=0.3, min_line=6, obstacles=None, bounds=None, anchor_r=0, to_box_edge=False, line_colors=None):
    """Simple label repulsion (adjustText substitute): iteratively pushes overlapping text boxes apart in display space
    (and away from their anchor points and from `obstacles`), then draws a thin leader line from any label moved more than
    `min_line` points back to its anchor. texts: list of matplotlib Text objects; anchors: list of (x, y) data coords (default:
    text positions); obstacles: list of (x, y, radius_pts) in data coords (e.g. node markers) or display boxes [x0, y0, x1, y1]
    that labels must not cover; bounds: (xmin, xmax, ymin, ymax) in data coords that label boxes are kept inside."""
    fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer(); tr = ax.transData; inv = tr.inverted()
    pos = np.array([tr.transform(t.get_position()) for t in texts], float); anc = np.array([tr.transform(a) for a in (anchors if anchors is not None else [t.get_position() for t in texts])], float)
    obs = []
    for o in (obstacles or []):
        if len(o) == 3: x, y = tr.transform((o[0], o[1])); rp = o[2] * fig.dpi / 72; obs.append([x - rp, y - rp, x + rp, y + rp])
        else: obs.append(list(o))
    obs = np.array(obs) if obs else np.zeros((0, 4))
    bnd = None
    if bounds is not None: (bx0, by0), (bx1, by1) = tr.transform((bounds[0], bounds[2])), tr.transform((bounds[1], bounds[3])); bnd = (min(bx0, bx1), min(by0, by1), max(bx0, bx1), max(by0, by1))
    def boxes():
        out = []
        for t, p in zip(texts, pos):
            t.set_position(inv.transform(p)); bb = t.get_window_extent(r); out.append([bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad])
        return np.array(out)
    for _ in range(n_iter):
        B = boxes(); moved = False
        for i in range(len(texts)):
            for j in range(i + 1, len(texts)):
                ox = min(B[i, 2], B[j, 2]) - max(B[i, 0], B[j, 0]); oy = min(B[i, 3], B[j, 3]) - max(B[i, 1], B[j, 1])
                if ox > 0 and oy > 0:
                    moved = True; ci = (B[i, :2] + B[i, 2:]) / 2; cj = (B[j, :2] + B[j, 2:]) / 2; d = ci - cj
                    if np.allclose(d, 0): d = np.array([0.0, 1.0])
                    d = d / np.linalg.norm(d) * step; pos[i] += d; pos[j] -= d
            for o in obs:                                                            # push away from obstacles (other nodes, legend)
                ox = min(B[i, 2], o[2]) - max(B[i, 0], o[0]); oy = min(B[i, 3], o[3]) - max(B[i, 1], o[1])
                if ox > 0 and oy > 0:
                    moved = True; ci = (B[i, :2] + B[i, 2:]) / 2; co = (o[:2] + o[2:]) / 2; d = ci - co
                    if np.allclose(d, 0): d = np.array([1.0, 0.5])
                    pos[i] += d / np.linalg.norm(d) * step
            # keep away from own anchor point box
            c = (B[i, :2] + B[i, 2:]) / 2; d = c - anc[i]; dist = np.linalg.norm(d)
            if dist < 4: pos[i] += np.array([3.0, 3.0])
            if bnd is not None:                                                      # keep inside bounds
                if B[i, 0] < bnd[0]: pos[i, 0] += bnd[0] - B[i, 0]; moved = True
                if B[i, 2] > bnd[2]: pos[i, 0] -= B[i, 2] - bnd[2]; moved = True
                if B[i, 1] < bnd[1]: pos[i, 1] += bnd[1] - B[i, 1]; moved = True
                if B[i, 3] > bnd[3]: pos[i, 1] -= B[i, 3] - bnd[3]; moved = True
        if not moved: break
    B = boxes()
    for k, (t, p, a) in enumerate(zip(texts, pos, anc)):
        if np.linalg.norm(p - a) > min_line:
            end = p.copy()
            if to_box_edge:                                                           # end the leader at the point of the label box nearest to the anchor
                bb = B[k]; end = np.array([np.clip(a[0], bb[0] + pad, bb[2] - pad), np.clip(a[1], bb[1] + pad, bb[3] - pad)])
            d = end - a; dist = np.linalg.norm(d)
            if dist < 1e-6: continue
            start = a + d / dist * (anchor_r * fig.dpi / 72)                          # start the leader at the marker edge, not its centre
            if np.linalg.norm(end - start) < 1.5: continue
            x0, y0 = inv.transform(start); x1, y1 = inv.transform(end)
            ax.plot([x0, x1], [y0, y1], color=(line_colors[k] if line_colors is not None else line_color), lw=line_lw, zorder=t.get_zorder() - 0.5, solid_capstyle='round')
