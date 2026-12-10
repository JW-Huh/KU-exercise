"""svg_merge_text.py — make marked-up labels editable as ONE text object in Illustrator (PI 2026-10-20).

The figure scripts draw a label with mixed styles (italic P, subscript w, superscript −5, italic taxon name …) as several consecutive
matplotlib Text objects, one per style run; the SVG then holds one <text> per run and Illustrator imports each as a separate object.
This post-processor finds those runs and rewrites them as a single <text> with one <tspan> per run:
  * runs on one line: consecutive <text> elements (document order) with text-anchor start, the same rotation, and the next run starting
    where the previous one ends (x + measured width, ±12% + 0.8 pt: the scripts measured at screen dpi) on the same baseline or a sub/superscript offset (≤ 0.6 × font size);
    the merged tspans flow (no x), vertical offsets become dy, so editing in Illustrator reflows the line;
  * lines of one block (multi-line titles, written bottom line first by title_lines): consecutive line chains with the same rotation,
    the same centre (±1 pt) or the same left edge (±0.5 pt, ≥ 2 runs), and a line gap ≤ 1.8 × font size; each further line starts with
    a tspan carrying its own x / y.
Single-run labels (tick labels, plain titles) are left as they are.  Usage:  python3 svg_merge_text.py <file.svg | folder> [...]
(save_panel in p00_setup calls merge_svg on every SVG it writes)."""
import re, sys, os, html, math, unicodedata
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath

_T2P = TextToPath()
_G = re.compile(r'(?P<indent>[ \t]*)<g id="(?P<gid>[^"]+)">\s*<text (?P<attrs>[^>]*)>(?P<body>[^<]*)</text>\s*</g>\n?')
_ATTR = re.compile(r'(\w[\w:-]*)="([^"]*)"')

def _parse(m):
    a = dict(_ATTR.findall(m.group('attrs'))); st = dict(kv.split(':', 1) for kv in a.get('style', '').split(';') if ':' in kv)
    st = {k.strip(): v.strip() for k, v in st.items()}
    rot = 0.0; tr = a.get('transform', '')
    mm = re.match(r'rotate\(([-\d.e]+)', tr)
    if mm: rot = float(mm.group(1))
    fs = float(st.get('font-size', '10px').replace('px', ''))
    txt = html.unescape(m.group('body'))
    prop = FontProperties(size=fs, style='italic' if st.get('font-style') == 'italic' else 'normal', weight=st.get('font-weight', 'normal'))
    w = _T2P.get_text_width_height_descent(txt, prop, ismath=False)[0] if txt else 0.0
    return dict(m=m, x=float(a.get('x', 0)), y=float(a.get('y', 0)), rot=rot, fs=fs, st=st, txt=txt, w=w, anchor=st.get('text-anchor', 'start'), body=m.group('body'))

def _local(p, p0, rot):
    """coordinates of point p in the frame of a text rotated by rot (SVG degrees) about p0."""
    th = math.radians(-rot); dx, dy = p[0] - p0[0], p[1] - p0[1]
    return p0[0] + dx * math.cos(th) - dy * math.sin(th), p0[1] + dx * math.sin(th) + dy * math.cos(th)

def _chains(items):
    """split consecutive runs into lines (list of lists of item dicts)."""
    out, cur = [], []
    for it in items:
        if cur:
            pv = cur[-1]; base = cur[0]
            if it['anchor'] == 'start' and pv['anchor'] == 'start' and abs(it['rot'] - pv['rot']) < 1e-6 and pv['m'].end() >= it['m'].start() - 0:
                ex, ey = _local((pv['x'], pv['y']), (base['x'], base['y']), pv['rot']); ix, iy = _local((it['x'], it['y']), (base['x'], base['y']), it['rot'])
                if abs(ex + pv['w'] - ix) <= 0.12 * pv['w'] + 0.8 and ix > ex and abs(iy - base['y']) <= 0.6 * max(base['fs'], it['fs']) + 0.05:
                    cur.append(it); continue
            out.append(cur); cur = []
        cur = [it]
    if cur: out.append(cur)
    return out

def _line_geom(ch):
    b = ch[0]; xs = [_local((c['x'], c['y']), (b['x'], b['y']), b['rot']) for c in ch]
    left = xs[0][0]; right = xs[-1][0] + ch[-1]['w']; fs = max(c['fs'] for c in ch)
    return dict(left=left, right=right, centre=(left + right) / 2, base=b['y'], fs=fs, rot=b['rot'], x0=b['x'], y0=b['y'])

def _blocks(lines):
    """group consecutive line chains into multi-line blocks."""
    out, cur = [], []
    for ln in lines:
        if cur:
            g0, g = _line_geom(cur[-1]), _line_geom(ln)
            if (all(c['anchor'] == 'start' for c in ln) and abs(g['rot'] - g0['rot']) < 1e-6 and g0['rot'] == 0 and cur[-1][-1]['m'].end() >= ln[0]['m'].start()
                    and abs(g['base'] - g0['base']) <= 1.8 * max(g['fs'], g0['fs']) and abs(g['base'] - g0['base']) > 0.3 * g['fs']
                    and (abs(g['centre'] - g0['centre']) <= 0.06 * max(g['right'] - g['left'], g0['right'] - g0['left']) + 1.0 or (abs(g['left'] - g0['left']) <= 0.5 and len(ln) >= 2 and len(cur[-1]) >= 2))):
                cur.append(ln); continue
            out.append(cur); cur = []
        cur = [ln]
    if cur: out.append(cur)
    return out

def _style(st, keep_anchor=False):
    return '; '.join(f'{k}: {v}' for k, v in st.items() if keep_anchor or k not in ('text-anchor',))

def _build(block):
    lines = sorted(block, key=lambda ln: ln[0]['y'])            # top line first
    first = lines[0][0]; rot = first['rot']; p0 = (first['x'], first['y'])
    base_st = {k: v for k, v in first['st'].items() if k in ('font-family', 'font-size', 'fill', 'font-weight')}; base_st['text-anchor'] = 'start'
    tr = f' transform="rotate({rot:g} {p0[0]:.6f} {p0[1]:.6f})"' if rot else ''
    parts = []
    for li, ln in enumerate(lines):
        prev_y = None
        for ci, c in enumerate(ln):
            lx, ly = _local((c['x'], c['y']), p0, rot)
            st = {k: v for k, v in c['st'].items() if k not in ('text-anchor', 'font-family')}
            if st.get('font-size') == base_st.get('font-size'): st.pop('font-size')
            if st.get('fill') == base_st.get('fill'): st.pop('fill', None)
            sty = f' style="{_style(st)}"' if st else ''
            if ci == 0: pos = f' x="{lx:.6f}" y="{ly:.6f}"'
            else: dy = ly - prev_y; pos = f' dy="{dy:.6f}"' if abs(dy) > 1e-4 else ''
            parts.append(f'<tspan{pos}{sty}>{c["body"]}</tspan>'); prev_y = ly
    indent = first['m'].group('indent'); gid = first['m'].group('gid')
    return f'{indent}<g id="{gid}">\n{indent} <text xml:space="preserve" style="{_style(base_st, True)}" x="{p0[0]:.6f}" y="{p0[1]:.6f}"{tr}>{"".join(parts)}</text>\n{indent}</g>\n'

# ------------------------------------------------------------------ mathtext labels (PI 2026-11-18)
# A label that holds mathtext ('−log$_{10}$ P', '$\it{Bacteroides}$ $\it{fragilis}$') is written by matplotlib as
#   <g transform="translate(..) rotate(..)"><text><tspan x= y= style=>one glyph</tspan> ...</text></g>
# i.e. one positioned <tspan> per letter, which Illustrator imports as loose letters.  flatten_mathtext() rewrites each such group as ONE
# <text> whose runs flow (no x): glyphs are put in reading order, joined into runs of one style and baseline, sub/superscripts become
# <tspan dy=.. style="font-size: ..">, and math spacing that had no glyph (around '<', '=') becomes a space character.
_MG = re.compile(r'(?P<indent>[ \t]*)<g(?P<ga>(?: [\w:-]+="[^"]*")*)>\s*<text>(?P<body>(?:\s*<tspan x="[^"]*" y="[^"]*" style="[^"]*">[^<]*</tspan>)+)\s*</text>\s*</g>')
_MT = re.compile(r'<tspan x="([-\d.e]+)" y="([-\d.e]+)" style="([^"]*)">([^<]*)</tspan>')
_ADV = {}; _FAM = []
def _adv(ch, fs, italic, weight):
    """advance width (px = pt) of one character in the Arial-metric face."""
    k = (ch, italic, weight)
    if not _FAM:
        from matplotlib import font_manager
        have = {f.name for f in font_manager.fontManager.ttflist}
        _FAM.append(next((f for f in ('Arial', 'Liberation Sans', 'Arimo') if f in have), 'sans-serif'))
    if k not in _ADV:
        prop = FontProperties(family=_FAM[0], size=100, style='italic' if italic else 'normal', weight=weight)
        _ADV[k] = _T2P.get_text_width_height_descent(ch, prop, ismath=False)[0] / 100
    return _ADV[k] * fs

def _flatten_group(m, report=None):
    gl = []
    for x, y, st, ch in _MT.findall(m.group('body')):
        d = {k.strip(): v.strip() for k, v in (kv.split(':', 1) for kv in st.split(';') if ':' in kv)}
        fs = float(d.get('font-size', '10px').replace('px', '')); ch = html.unescape(ch)
        italic = d.get('font-style') in ('italic', 'oblique'); weight = d.get('font-weight', 'normal')
        gl.append(dict(x=float(x), y=float(y), fs=fs, it=italic, wt=weight, ch=ch, fam=d.get('font-family', "'Arial'"), w=_adv(ch, fs, italic, weight)))
    if not gl: return m.group(0)
    gl.sort(key=lambda g: g['x'])
    base_fs = max(set(g['fs'] for g in gl), key=lambda f: sum(len(g['ch']) for g in gl if g['fs'] == f))
    runs = []; pen = None; dev = 0.0                                   # pen = where the flowing text will put the next glyph
    for g in gl:
        if pen is not None and not unicodedata.combining(g['ch'][:1]):
            gap = g['x'] - pen; sp = _adv(' ', max(g['fs'], runs[-1]['fs']), False, 'normal')
            if gap > 0.4 * sp and not g['ch'].isspace() and not runs[-1]['txt'][-1:].isspace():      # math spacing without a glyph
                n = max(1, round(gap / sp)); runs[-1]['txt'] += ' ' * n; pen += n * _adv(' ', runs[-1]['fs'], runs[-1]['it'], runs[-1]['wt'])
        r = runs[-1] if runs else None
        if r is not None and unicodedata.combining(g['ch'][:1]):          # accent drawn over the letter before it (the dot of V-dot O2): same run, no advance
            r['txt'] += g['ch']; continue
        same_line = r is not None and abs(r['y'] - g['y']) < 1e-6 and abs(r['fs'] - g['fs']) < 1e-6
        if same_line and (g['ch'].isspace() or (r['it'] == g['it'] and r['wt'] == g['wt'])):
            w = _adv(g['ch'], r['fs'], r['it'], r['wt']); r['txt'] += g['ch']
        else:
            runs.append(dict(y=g['y'], fs=g['fs'], it=g['it'], wt=g['wt'], txt=g['ch'], fam=g['fam'])); w = g['w']
        pen = g['x'] if pen is None else pen
        dev = max(dev, abs(pen - g['x'])); pen += w
    if report is not None: report.append(dev)
    def sty(r, base=None):
        p = []
        if r['it']: p.append('font-style: italic')
        if r['wt'] not in ('normal', '400'): p.append(f"font-weight: {r['wt']}")
        if base is None or abs(r['fs'] - base) > 1e-6: p.append(f"font-size: {r['fs']:g}px")
        return p
    ind = m.group('indent'); x0, y0 = gl[0]['x'], runs[0]['y']
    if len(runs) == 1:
        r = runs[0]; st = '; '.join(sty(r) + [f"font-family: {r['fam']}", 'text-anchor: start'])
        inner = html.escape(r['txt'], quote=False)
    else:
        st = '; '.join([f'font-size: {base_fs:g}px', f"font-family: {runs[0]['fam']}", 'text-anchor: start']); parts = []; py = y0
        for r in runs:
            a = f' dy="{r["y"] - py:.6f}"' if abs(r['y'] - py) > 1e-6 else ''; py = r['y']
            p = sty(r, base_fs); a += f' style="{"; ".join(p)}"' if p else ''
            parts.append(f'<tspan{a}>{html.escape(r["txt"], quote=False)}</tspan>')
        inner = ''.join(parts)
    fill = re.search(r'fill: ([^;"]+)', _MT.search(m.group('body')).group(3))          # a coloured label keeps its colour (one colour per label)
    if fill: st += f'; fill: {fill.group(1).strip()}'
    return f'{ind}<g{m.group("ga")}>\n{ind} <text xml:space="preserve" style="{st}" x="{x0:.6f}" y="{y0:.6f}">{inner}</text>\n{ind}</g>'

def flatten_mathtext(s, report=None):
    """rewrite every glyph-by-glyph mathtext group of the SVG string s; returns (new string, number of labels rewritten)."""
    n = [0]
    def f(m): n[0] += 1; return _flatten_group(m, report)
    return _MG.sub(f, s), n[0]

def merge_svg(path, report=None):
    s = open(path, encoding='utf-8').read()
    s, nflat = flatten_mathtext(s, report)
    if nflat: open(path, 'w', encoding='utf-8').write(s)
    items = [_parse(m) for m in _G.finditer(s)]
    if not items: return 0
    # consecutive = no other element between two <g id="text…"> blocks
    seqs, cur = [], [items[0]]
    for a, b in zip(items, items[1:]):
        if s[a['m'].end():b['m'].start()].strip() == '': cur.append(b)
        else: seqs.append(cur); cur = [b]
    seqs.append(cur)
    repl = []; nmerged = 0
    for seq in seqs:
        for block in _blocks(_chains(seq)):
            runs = [c for ln in block for c in ln]
            if len(runs) < 2: continue
            repl.append((runs[0]['m'].start(), max(c['m'].end() for c in runs), _build(block), runs)); nmerged += 1
    # apply from the end; runs of a block are contiguous in the document (consecutive elements)
    for st_, en, new, runs in sorted(repl, key=lambda r: -r[0]):
        s = s[:st_] + new + s[en:]
    open(path, 'w', encoding='utf-8').write(s); return nmerged

if __name__ == '__main__':
    tot = 0; nf = 0; rep = []
    for arg in sys.argv[1:]:
        paths = [arg] if arg.endswith('.svg') else [os.path.join(dp, f) for dp, _, fs in os.walk(arg) for f in fs if f.endswith('.svg')]
        for p in paths: tot += merge_svg(p, rep); nf += 1
    print(f'{nf} SVG files, {tot} multi-run labels merged into single text objects')
    if rep: print(f'{len(rep)} glyph-by-glyph (mathtext) labels rewritten as single text objects; largest shift of a letter {max(rep):.2f} px, '
                  f'{sum(d > 0.5 for d in rep)} labels with a shift above 0.5 px')
