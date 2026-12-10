"""p41_plot_helpers.py — text and label helpers shared by the v3 figures (extracted from p34b / p27 so that draft v3 needs neither the old
association screen p06 nor p27).  mrt(): marked-up text drawn as whole-word Text objects ({i:x} italic, {s:x} subscript, {p:x} superscript,
{is:x} italic subscript) so every word / taxon name is one selectable object in the SVG; place_labels(): cost-based label placement with short
leaders (see the docstring)."""
from p00_setup import *
from matplotlib.font_manager import FontProperties
DIC_ = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t'); LAB = dict(zip(DIC_.Variable, DIC_.Label)); UNIT = dict(zip(DIC_.Variable, DIC_.Unit))
LINE_GAP, VARIANT_PEN, RIGHT_OVERFLOW, N_ORDERS = 1.05, 4.0, 75, 16
def unit(v): return re.sub(r'·([A-Za-z]+)⁻¹', r'/\1', str(UNIT.get(v, '')))
def pair_runs(taxon, variable): return taxon_runs(taxon) + [(f' – {LAB[variable]}', False)]

_MRT = re.compile(r'\{(i|s|p|is):([^{}]*)\}')
def mrt_runs(spec):
    if isinstance(spec, list): return spec
    out, pos = [], 0
    for m in _MRT.finditer(spec):
        if m.start() > pos: out.append((spec[pos:m.start()], False, ''))
        st = m.group(1); out.append((m.group(2), 'i' in st, 's' if 's' in st else 'p' if st == 'p' else '')); pos = m.end()
    if pos < len(spec): out.append((spec[pos:], False, ''))
    return [r for r in out if r[0]]

def taxon_mrt(name, suffix=''):
    return [(t, it, '') for t, it in taxon_runs(name)] + ([(suffix, False, '')] if suffix else [])

def mrt(ax, x, y, spec, fontsize, ha='left', va='baseline', rotation=0, color='black', transform=None, zorder=None, measure=False, **kw):
    """Draw marked-up text as consecutive Text objects (one per style run).  Returns (texts, total width in points)."""
    runs = mrt_runs(spec); fig = ax.figure; transform = transform if transform is not None else ax.transData
    r = fig.canvas.get_renderer(); k = 72 / fig.dpi
    sz = [fontsize * (0.72 if sc else 1.0) for _, _, sc in runs]
    props = [FontProperties(size=z, style='italic' if it else 'normal') for (_, it, _), z in zip(runs, sz)]
    widths = [r.get_text_width_height_descent(t, p, ismath=False)[0] * k for (t, _, _), p in zip(runs, props)]
    W = float(sum(widths))
    if measure: return [], W
    _, h, d = r.get_text_width_height_descent('Hg', FontProperties(size=fontsize), ismath=False); h, d = h * k, d * k
    th = np.radians(rotation); ux, uy = np.cos(th), np.sin(th); vx, vy = -np.sin(th), np.cos(th)
    pos = {'left': 0.0, 'center': -W / 2, 'right': -W}[ha]; base = {'baseline': 0.0, 'center': -(h / 2 - d), 'top': -(h - d), 'bottom': d}[va]
    texts = []
    for (t, it, sc), z, w in zip(runs, sz, widths):
        dy = base + (-0.2 * fontsize if sc == 's' else 0.36 * fontsize if sc == 'p' else 0.0)
        tr = matplotlib.transforms.offset_copy(transform, fig=fig, x=pos * ux + dy * vx, y=pos * uy + dy * vy, units='points')
        texts.append(ax.text(x, y, t, fontsize=z, fontstyle='italic' if it else 'normal', color=color, ha='left', va='baseline', rotation=rotation,
                             rotation_mode='anchor', transform=tr, zorder=zorder, **kw)); pos += w
    return texts, W

def pf(p, sub=''):
    """P value as markup with an italic P (optionally subscripted), e.g. '{i:P}{s:conc} < 0.001'."""
    return '{i:P}' + (f'{{s:{sub}}}' if sub else '') + ' ' + fmt_p(p).replace('P ', '')

def axis_labels(ax, xspec, yspec, fs=8, tick_fs=7, tick_len=2.5, tick_pad=1.5):
    """x and y axis titles as marked-up text, placed outside the tick labels (y title rotated)."""
    ax.set_xlabel(''); ax.set_ylabel(''); fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer(); k = 72 / fig.dpi
    wy = max([t.get_window_extent(r).width for t in ax.get_yticklabels() if t.get_text()] or [0]) * k
    hx = max([t.get_window_extent(r).height for t in ax.get_xticklabels() if t.get_text()] or [0]) * k
    if xspec: mrt(ax, 0.5, 0, xspec, fs, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, y=-(tick_len + tick_pad + hx + 2.5), units='points'))
    if yspec: mrt(ax, 0, 0.5, yspec, fs, ha='center', va='bottom', rotation=90, transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, x=-(tick_len + tick_pad + wy + 2.5), units='points'))

def title_lines(ax, specs, fs, pad=3, gap=1.22):
    """Centred multi-line title above the axes, one marked-up line per entry (last entry nearest the axes)."""
    fig = ax.figure
    for i, sp in enumerate(reversed(specs)):
        mrt(ax, 0.5, 1, sp, fs, ha='center', va='bottom', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, y=pad + i * gap * fs, units='points'))


def _seg_hits_box(a, b, box, n=24):
    t = np.linspace(0, 1, n)[:, None]; pts = a + (b - a) * t
    return ((pts[:, 0] > box[0]) & (pts[:, 0] < box[2]) & (pts[:, 1] > box[1]) & (pts[:, 1] < box[3])).any()

def _seg_cross(a, b, c, d):
    def ccw(p, q, r): return (r[1] - p[1]) * (q[0] - p[0]) - (q[1] - p[1]) * (r[0] - p[0])
    return ccw(a, c, d) * ccw(b, c, d) < 0 and ccw(a, b, c) * ccw(a, b, d) < 0

def _box_overlap(b1, b2): return min(b1[2], b2[2]) > max(b1[0], b2[0]) and min(b1[3], b2[3]) > max(b1[1], b2[1])

def place_labels(ax, fig, anchors, runs_list, fs, R_pt, strong_pts, light_pts, grey_pts, obstacles, pad=1.2, max_dist=80, n_refine=2, select='cost', fallback=False, own_tol=0.0):
    """Cost-based placement in display space.  For every label, candidate boxes are generated around its circle (16 directions × gaps of
    1–max_dist pt from the circle edge).  Hard constraints: inside the axes, no overlap with another label / obstacle (legend), the box covers
    no strongly coloured circle, the leader (if any) crosses no other leader, label or strong circle.  Cost = gap (pt) + 6 per light circle
    covered + 0.15 per grey dot covered + a small penalty for vertical / diagonal positions (horizontal first).  The cheapest candidate is
    taken; labels are placed most-crowded first, then every label is re-placed n_refine times given all the others.
    Returns per label (x0, y0, leader_start, leader_end, has_leader) in display px, or None if no position satisfies the constraints."""
    k = fig.dpi / 72; R = R_pt * k; axbb = ax.get_window_extent(); sizes = []                 # runs_list[i] = list of variants, each a list of lines (runs)
    def line_size(runs):
        objs = rich_text(ax, 0.5, 0.5, runs, fontsize=fs, transform=ax.transAxes); fig.canvas.draw()
        bb = matplotlib.transforms.Bbox.union([o.get_window_extent() for o in objs]); [o.remove() for o in objs]; return bb.width, bb.height
    for variants in runs_list:                                                                # exact label size from a trial draw
        sv = []
        for lines_ in variants:
            ws = [line_size(r) for r in lines_]; sv.append((max(w for w, _ in ws), ws[0][1] * (1 + LINE_GAP * (len(lines_) - 1))))
        sizes.append(sv)
    A_ = np.array(anchors, float); SP = np.array(strong_pts, float).reshape(-1, 2); LP = np.array(light_pts, float).reshape(-1, 2); GP = np.array(grey_pts, float).reshape(-1, 2)
    angs = np.arange(0, 360, 22.5); dirs = [(np.cos(np.radians(t)), np.sin(np.radians(t)), 0.0 if t in (0, 180) else 0.6 if t % 90 else 1.2) for t in angs]
    gaps = [g for g in [1, 2.5, 4, 6, 9, 13, 18, 24, 31, 39, 48, 58, 69, 80, 95] if g <= max_dist]

    def covers(box, P, r):
        if not len(P): return 0
        cx = np.clip(P[:, 0], box[0], box[2]); cy = np.clip(P[:, 1], box[1], box[3]); return int((np.hypot(P[:, 0] - cx, P[:, 1] - cy) < r).sum())

    def best_for(i, placed, lines, level=0):
        """level 0: all constraints within max_dist; 1: all constraints within 2 × max_dist; 2: leaders may cross other leaders / strong circles
        (never labels), within 2 × max_dist; 3 (fallback=True, only for labels left unplaced in the chosen layout): as 2, and leaders may also pass
        over strong circles."""
        strict = level < 2; a = A_[i]; best, best_cost = None, np.inf
        own = np.hypot(SP[:, 0] - a[0], SP[:, 1] - a[1]) < max(1e-6, own_tol * k)                # own circle(s): a merged label's anchor sits between coincident points
        for g in (gaps if level == 0 else gaps + [110, 130, 150, 175, 205]):
            if g > best_cost: break                                                            # cost >= gap, nothing better further out
            for (dx, dy, pen), (vi, (w, h)) in [(d_, v_) for v_ in enumerate(sizes[i]) for d_ in dirs]:
                pen = pen + VARIANT_PEN * vi + (12 if vi >= 2 else 0)
                tgt = a + np.array([dx, dy]) * (R + g * k)
                x0 = tgt[0] - (0 if dx > 0.35 else w if dx < -0.35 else w / 2); y0 = tgt[1] - (0 if dy > 0.35 else h if dy < -0.35 else h / 2)
                box = [x0 - pad, y0 - pad, x0 + w + pad, y0 + h + pad]
                if box[0] < axbb.x0 + 1 or box[2] > axbb.x1 + RIGHT_OVERFLOW * k or box[1] < axbb.y0 + 1 or box[3] > axbb.y1 - 1: continue
                if any(_box_overlap(box, o) for o in placed + obstacles): continue
                if covers(box, SP, R + 0.5 * k): continue                                        # would cover a strong circle (own included)
                ex = np.array([np.clip(a[0], box[0] + pad, box[2] - pad), np.clip(a[1], box[1] + pad, box[3] - pad)]); v = ex - a; L = np.linalg.norm(v)
                st = a + v / L * (R + 0.15 * k) if L > 1e-6 else a; leader = L - R > 1.6 * k
                if any(_seg_hits_box(c, d, box) for c, d in lines): continue                           # never sit on another leader
                if leader and any(_seg_hits_box(st, ex, pb) for pb in placed): continue                  # never run through another label
                if leader:
                    if strict and any(_seg_cross(st, ex, c, d) for c, d in lines): continue
                    t = np.linspace(0, 1, 25)[:, None]; pts = st + (ex - st) * t
                    dm = np.hypot(pts[:, None, 0] - SP[None, :, 0], pts[:, None, 1] - SP[None, :, 1])
                    if level < 3 and (dm[:, ~own] < R + 0.3 * k).any(): continue
                cost = g + pen + 6 * covers(box, LP, 0.5 * R + 0.3 * k) + 0.15 * covers(box, GP, 0.8 * k)
                if cost < best_cost: best, best_cost = (box, (x0, y0), st, ex, leader, vi, h, cost + 40 * level), cost
        return best

    crowd = [int((np.hypot(SP[:, 0] - a[0], SP[:, 1] - a[1]) < 30 * k).sum()) for a in A_]
    def run(order):
        res = {}
        def current(excl=None):
            boxes = [r[0] for j, r in res.items() if r is not None and j != excl]; lines = [(r[2], r[3]) for j, r in res.items() if r is not None and r[4] and j != excl]; return boxes, lines
        for level in (0, 1, 2):                                                                # short placements for everybody first, long leaders last
            for i in order:
                if res.get(i) is not None: continue
                b, l = current(); res[i] = best_for(i, b, l, level)
            if level == 0:
                for _ in range(n_refine):
                    for i in order:
                        if res.get(i) is None: continue
                        b, l = current(excl=i); new = best_for(i, b, l, 0)
                        if new is not None: res[i] = new
        n_fail = sum(r is None for r in res.values()); tot = sum(r[7] for r in res.values() if r is not None)
        if select == 'leader':                                                             # prefer the layout whose longest leader is shortest (10-pt bins), then total cost
            ml = max([np.hypot(*(np.asarray(r[3]) - np.asarray(r[2]))) for r in res.values() if r is not None and r[4]] or [0.0]) / k
            return res, (n_fail, round(ml / 10), tot)
        return res, (n_fail, tot)
    rng = np.random.default_rng(7); orders = [sorted(range(len(A_)), key=lambda i: -crowd[i]), list(range(len(A_)))] + [list(rng.permutation(len(A_))) for _ in range(N_ORDERS)]
    best_res, best_score = None, (np.inf, np.inf, np.inf) if select == 'leader' else (np.inf, np.inf)
    for o in orders:                                                                           # several placement orders; keep the one with fewest unplaced labels, then lowest total cost
        r_, sc = run(o)
        if sc < best_score: best_res, best_score = r_, sc
        if sc[0] == 0 and o is orders[1]: pass
    res = best_res
    if fallback:                                                                               # labels still unplaced in the chosen layout: leaders may pass over strong circles
        for i in range(len(A_)):
            if res.get(i) is None:
                boxes = [r[0] for r in res.values() if r is not None]; lines = [(r[2], r[3]) for r in res.values() if r is not None and r[4]]
                res[i] = best_for(i, boxes, lines, 3)
    return [None if res.get(i) is None else (res[i][1][0], res[i][1][1], res[i][2], res[i][3], res[i][4], res[i][5], res[i][6]) for i in range(len(A_))]



def abbreviated_runs(taxon):
    """'Bifidobacterium pseudocatenulatum' -> italic 'B. pseudocatenulatum' (genus initial; GTDB genus suffix dropped, species suffix kept)."""
    toks = str(taxon).split(' ')
    if len(toks) < 2 or not re.match(r'^[A-Z][a-z]+', toks[0]): return None
    return [(toks[0][0] + '. ', True)] + taxon_runs(' '.join(toks[1:]))


def label_variants(taxon, variable):
    """full name on one line, on two lines (taxon / variable), then (species only, crowded spots) genus abbreviated, one and two lines."""
    v = [[pair_runs(taxon, variable)], [taxon_runs(taxon), [(f'– {LAB[variable]}', False)]]]
    ab = abbreviated_runs(taxon)
    if ab is not None: v += [[ab + [(f' – {LAB[variable]}', False)]], [ab, [(f'– {LAB[variable]}', False)]]]
    return v


# ------------------------------------------------------------------ screen-panel helpers (moved here from p40b, 2026-10-14)
FAMILIAR = {'Faecalibacterium', 'Bifidobacterium', 'Lactobacillus', 'Akkermansia', 'Roseburia', 'Blautia', 'Blautia_A', 'Bacteroides', 'Bacteroides_H', 'Phocaeicola',
            'Phocaeicola_A', 'Prevotella', 'Lachnospira', 'Eubacterium', 'Ruminococcus', 'Coprococcus', 'Dorea', 'Alistipes', 'Alistipes_A', 'Parabacteroides',
            'Parabacteroides_B', 'Escherichia', 'Klebsiella', 'Streptococcus', 'Veillonella', 'Collinsella', 'Anaerostipes', 'Agathobacter', 'Fusicatenibacter',
            'Odoribacter', 'Butyricimonas', 'Christensenella', 'Oscillibacter', 'Clostridium', 'Enterococcus', 'Megasphaera', 'Sutterella', 'Bilophila',
            'Desulfovibrio', 'Holdemanella', 'Turicibacter', 'Romboutsia', 'Intestinibacter', 'Mediterraneibacter', 'Ruthenibacterium', 'Gemmiger', 'Subdoligranulum'}
def genus_stem(t): g = t.split(' ')[0]; return re.sub(r'_[A-Z]+(_\d+)?$|_\d+$', '', g)
def area(mr): return np.clip(10 + 20 * np.log10(np.asarray(mr, float) / 0.01), 8, 80)
def put_labels(ax, lab, xcol, ycol, others_xy, fs=5.0, max_dist=70, colors=None):
    fig = ax.figure; fig.canvas.draw(); Tr = ax.transData.transform
    runs = [label_variants(r.taxon, r.variable) for _, r in lab.iterrows()]
    anchors = [Tr((a, b)) for a, b in zip(lab[xcol], lab[ycol])]
    pos = place_labels(ax, fig, anchors, runs, fs, 3.4, anchors, [], [Tr(p) for p in others_xy], [], max_dist=max_dist, select='leader', fallback=True)
    inv = ax.transData.inverted()
    for p, rn, c in zip(pos, runs, colors):
        if p is None: continue
        x0, y0, st_, ex_, leader, vi, hh = p; lines_ = rn[vi]; lh = hh / (1 + LINE_GAP * (len(lines_) - 1))
        for li_, line in enumerate(lines_): rich_text(ax, *inv.transform((x0, y0 + (len(lines_) - 1 - li_) * lh * LINE_GAP)), line, fontsize=fs, ha='left', va='bottom', color=c, zorder=6)
        if leader: (a0, b0), (a1, b1) = inv.transform(st_), inv.transform(ex_); ax.plot([a0, a1], [b0, b1], color=c, lw=0.45, zorder=3.5)

def column_labels(ax, lab, xcol, ycol, x_text, y_top, ha='left', fs=5.0, colors=None, step_pt=None, two_line=False, r_pt=2.6, y_bottom=None):
    """Labels stacked in a column at x = x_text (data), the first slot at y = y_top (data) and the next ones below, each joined to its point
    by a leader from the label end facing the points.  Slots are assigned to points so that leaders do not cross (pairwise-swap search on
    crossings, then total leader length)."""
    fig = ax.figure; fig.canvas.draw(); Tr = ax.transData.transform; inv = ax.transData.inverted(); k = fig.dpi / 72
    n = len(lab)
    if n == 0: return
    nl = 2 if two_line else 1; step = (step_pt or fs * (1.32 * nl + 0.25)) * k
    P_ = Tr(lab[[xcol, ycol]].values.astype(float)); x0, y0 = Tr((x_text, y_top))
    if y_bottom is not None and n > 1: step = min(step, (y0 - Tr((x_text, y_bottom))[1]) / (n - 1))      # squeeze the column into [y_bottom, y_top]
    S_ = np.column_stack([np.full(n, x0), y0 - step * np.arange(n)])
    gap = 1.6 * k; ends = S_ + np.array([[-gap if ha == 'left' else gap, 0]])
    def cost(o):
        c = sum(np.hypot(*(ends[i] - P_[o[i]])) for i in range(n))
        for i in range(n):
            for j in range(i + 1, n):
                if _seg_cross(ends[i], P_[o[i]], ends[j], P_[o[j]]): c += 1e5
        return c
    o = list(np.argsort(-P_[:, 1])); best = cost(o); better = True
    while better:
        better = False
        for i in range(n):
            for j in range(i + 1, n):
                o2 = o.copy(); o2[i], o2[j] = o2[j], o2[i]; c2 = cost(o2)
                if c2 < best - 1e-9: o, best, better = o2, c2, True
    rows = list(lab.itertuples())
    for i in range(n):
        r = rows[o[i]]; c = colors[o[i]] if colors is not None else '#333333'; v = label_variants(r.taxon, r.variable)[1 if two_line else 0]
        lh = fs * 1.25 * k
        for li_, line in enumerate(v):
            yy = S_[i, 1] + (nl - 1) * lh / 2 - li_ * lh
            rich_text(ax, *inv.transform((S_[i, 0], yy)), line, fontsize=fs, ha=ha, va='center', color=c, zorder=6)
        e = ends[i]; p = P_[o[i]]; dv = e - p; L = np.hypot(*dv)
        if L > r_pt * k * 1.5:
            p2 = p + dv / L * r_pt * k; (a0, b0), (a1, b1) = inv.transform(e), inv.transform(p2); ax.plot([a0, a1], [b0, b1], color=c, lw=0.4, zorder=3.5)

def dark(c): return matplotlib.colors.to_hex(0.85 * np.array(matplotlib.colors.to_rgb(c)))

def legend_right(ax, entries, fs=5.8):
    fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer(); k = fig.dpi / 72; inv = fig.transFigure.inverted()
    x1 = max([ax.get_window_extent(r).x1] + [t.get_window_extent(r).x1 for t in ax.texts]); x0 = x1 + 8 * k; y = ax.get_window_extent(r).y1 - 3 * k
    for e in entries:
        if e is None: y -= 5 * k; continue
        mk, col, ms, sp = e; row = max(10, ms + 3.5) * k; yc = y - row / 2; xm, ym = inv.transform((x0 + 5 * k, yc))
        if mk == 'O': fig.add_artist(matplotlib.lines.Line2D([xm], [ym], marker='o', ls='none', mfc='none', mec=col, mew=0.6, ms=ms, transform=fig.transFigure))
        elif mk in ('o', 's', '^'): fig.add_artist(matplotlib.lines.Line2D([xm], [ym], marker=mk, ls='none', mfc=col, mec='white', mew=0.4, ms=ms, transform=fig.transFigure))
        elif mk == '-': fig.add_artist(matplotlib.lines.Line2D(*zip(inv.transform((x0, yc)), inv.transform((x0 + 10 * k, yc))), color=col, lw=ms, transform=fig.transFigure))
        mrt(ax, inv.transform((x0 if mk == 'h' else x0 + 12 * k, yc))[0], ym, sp, fs, va='center', transform=fig.transFigure); y -= row



# ------------------------------------------------------------------ in-plot legend and ranked bar key (PI feedback 2026-10-16)
def legend_inside(ax, entries, corner='upper left', fs=5.0, pad=4.0, bg=True):
    """Entries as in legend_right ((marker, colour, size, spec) or None for a gap; markers 'o' 's' '^' filled, 'O' open circle, 'S' open square,
    '-' line, 'h' text only), drawn INSIDE the axes in an empty corner.  pad in points from the corner; a white box keeps it readable."""
    fig = ax.figure; fig.canvas.draw(); r = fig.canvas.get_renderer(); k = fig.dpi / 72; inv = fig.transFigure.inverted(); bb = ax.get_window_extent(r)
    rows, W = [], 0.0
    for e in entries:
        if e is None: rows.append(4.0); continue
        mk, col, ms, sp = e; rows.append(max(fs * 1.6, ms + 2.2)); off = 0 if mk == 'h' else 11
        W = max(W, off + mrt(ax, 0, 0, sp, fs, measure=True)[1])
    H = sum(rows)
    left = 'left' in corner; upper = 'upper' in corner
    x0 = bb.x0 + pad * k if left else bb.x1 - (pad + W) * k
    y = bb.y1 - pad * k if upper else bb.y0 + (pad + H) * k
    if bg:
        (fx, fy), (fx1, fy1) = inv.transform((x0 - 2 * k, y - (H + 1.5) * k)), inv.transform((x0 + (W + 2) * k, y + 1.5 * k))
        ax.add_patch(matplotlib.patches.Rectangle((fx, fy), fx1 - fx, fy1 - fy, transform=fig.transFigure, facecolor='white', edgecolor='none', alpha=0.88, zorder=8, clip_on=False))
    for e, rh in zip(entries, rows):
        if e is None: y -= rh * k; continue
        mk, col, ms, sp = e; yc = y - rh * k / 2; xm, ym = inv.transform((x0 + 4.5 * k, yc))
        kw = dict(transform=fig.transFigure, clip_on=False, zorder=9, ls='none')
        if mk in ('O', 'S'): ax.plot([xm], [ym], marker='o' if mk == 'O' else 's', mfc='none', mec=col, mew=0.6, ms=ms, **kw)
        elif mk in ('o', 's', '^'): ax.plot([xm], [ym], marker=mk, mfc=col, mec='white', mew=0.4, ms=ms, **kw)
        elif mk == '-': ax.plot(*zip(inv.transform((x0, yc)), inv.transform((x0 + 9 * k, yc))), color=col[0] if isinstance(col, tuple) else col, lw=ms, transform=fig.transFigure, clip_on=False, zorder=9,
                                ls=col[1] if isinstance(col, tuple) else '-')
        mrt(ax, inv.transform((x0 if mk == 'h' else x0 + 11 * k, yc))[0], ym, sp, fs, va='center', transform=fig.transFigure, zorder=9); y -= rh * k


def bar_key(fig, region, rows, xlim, xticks, xticklabels, xlabel_lines, fs=4.6, cols=(), col_w=15.0, vlines=(), bar_h=0.62, num_gap=2.5, name_gap=3.0):
    """Ranked bar key that replaces a text key: one row per numbered pair (number, name, bar, value columns), in the order given.
    region = [x0, y0, w, h] (figure fraction) for the whole block; the number and name columns are measured so the bars start right after
    the longest name.  rows: dicts with
        no, name (mrt spec), num_color, segs [(a, b, colour)], marks [(x, marker, facecolour, edgecolour, size)], notes [str per column]
      or  header (mrt spec) for a group heading.
    cols: headers of the value columns (each col_w points wide, drawn right of the bars).  xlabel_lines: mrt specs under the axis.
    vlines: [(x, style dict)].  Returns the bar axes."""
    fw = fig.get_figwidth() * 72; x0, y0, w, h = region
    ax = fig.add_axes([x0, y0, w, h]); fig.canvas.draw()
    numW = max([mrt(ax, 0, 0, str(r['no']), fs, measure=True)[1] for r in rows if 'no' in r] + [0])
    nameW = max([mrt(ax, 0, 0, r['name'], fs, measure=True)[1] for r in rows if 'no' in r] + [0])
    lead = numW + num_gap + nameW + name_gap; tail = len(cols) * col_w + (3 if cols else 0)
    ax.set_position([x0 + lead / fw, y0, w - (lead + tail) / fw, h]); n = len(rows)
    ax.set_ylim(n - 0.5, -0.5); ax.set_xlim(*xlim); ax.set_yticks([]); ax.set_xticks(xticks); ax.set_xticklabels([''] * len(xticks))
    for s_ in ('left', 'right', 'top'): ax.spines[s_].set_visible(False)
    ax.spines['bottom'].set_linewidth(0.5); ax.tick_params(axis='x', labelsize=fs, length=2, pad=1, width=0.5)
    for xv, st in vlines:                       # drawn row by row so that group headings are not crossed
        for i, r in enumerate(rows):
            if 'header' not in r: ax.plot([xv, xv], [i - 0.5, i + 0.5], solid_capstyle='butt', **({'zorder': 4} | st))
    for xv, tl in zip(xticks, xticklabels):
        if tl: mrt(ax, xv, 0, tl, fs, ha='center', va='top', transform=matplotlib.transforms.offset_copy(matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes), fig=fig, y=-3.5, units='points'))
    blend = matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData)
    at = lambda xa, dx: matplotlib.transforms.offset_copy(blend, fig=fig, x=dx, units='points')
    for i, r in enumerate(rows):
        if 'header' in r: mrt(ax, 0, i + 0.15, r['header'], fs, ha='left', va='center', transform=at(0, -lead)); continue
        for a, b, c in r.get('segs', []): ax.barh(i, b - a, left=a, height=bar_h, color=c, lw=0, zorder=2)
        for xm, mk, fc, ec, ms in r.get('marks', []): ax.plot([xm], [i], marker=mk, mfc=fc, mec=ec, mew=0.6, ms=ms, ls='none', zorder=3, clip_on=False)
        mrt(ax, 0, i, str(r['no']), fs, ha='right', va='center', color=r.get('num_color', 'black'), transform=at(0, -(nameW + name_gap + num_gap)), fontweight='bold')
        mrt(ax, 0, i, r['name'], fs, ha='left', va='center', transform=at(0, -(nameW + name_gap)))
        for j, t in enumerate(r.get('notes', [])): mrt(ax, 1, i, t, fs * 0.95, ha='right', va='center', color='#333333', transform=at(1, 3 + (j + 1) * col_w))
    for j, c in enumerate(cols): mrt(ax, 1, -0.5, c, fs * 0.95, ha='right', va='bottom', color='#333333', transform=matplotlib.transforms.offset_copy(blend, fig=fig, x=3 + (j + 1) * col_w, y=2, units='points'))
    hx = fs * 1.15
    for li, sp in enumerate(xlabel_lines):
        mrt(ax, 0.5, 0, sp, fs + 0.4, ha='center', va='top', transform=matplotlib.transforms.offset_copy(ax.transAxes, fig=fig, y=-(4 + hx + li * 1.25 * (fs + 0.4)), units='points'))
    return ax


def p_markup(p):
    """compact P for value columns: 0.0012 → '0.001', 8e-05 → '8×10⁻⁵'."""
    p = float(p)
    if p >= 0.001: return f'{p:.3f}' if p < 0.01 else f'{p:.2f}'
    e = int(np.floor(np.log10(p))); m = p / 10 ** e
    return f'{m:.0f}×10{{p:−{-e}}}'


def gm_rows(lab, same_col, opp_col, same_light, opp_light, name_suffix=lambda r: f' – {LAB[r.variable]}'):
    """rows for bar_key from screen pairs: bar = −log10 geometric mean of P_C and P_Δρ = (−log10 P_C − log10 P_Δρ)/2, split into the
    two statistics' shares (dark = C_w, light = Δρ); value columns: women with the same direction / used, C_w, Δρ."""
    out = []
    for k, r in enumerate(lab.itertuples()):
        c, d = -np.log10(float(r.P_C)) / 2, -np.log10(float(r.P_delta)) / 2; pos = r.C_w > 0
        out.append(dict(no=k + 1, name=taxon_mrt(r.taxon, name_suffix(r)), num_color=dark(same_col if pos else opp_col),
                        segs=[(0, c, same_col if pos else opp_col), (c, c + d, same_light if pos else opp_light)],
                        notes=[f'{int(r.n_same)}/{int(r.n_used)}', f'{r.C_w:+.2f}'.replace('-', '−'), f'{r.rho_delta:+.2f}'.replace('-', '−')]))
    return out
GM_COLS = ['same/used', 'C{s:w}', 'Δρ']
def gm_axis(smax):
    top = smax / 2 * 1.04; ticks = list(range(0, int(np.floor(top)) + 1))
    return (0, top), ticks, ['1' if t == 0 else (f'10{{p:−{t}}}' if t % 2 == 0 else '') for t in ticks]
