"""p102_kegg_ko_entries.py — KEGG flat-file entries of the tested KOs (KEGG REST, academic use), cached in 04_input/kegg.

The KO -> functional category rules of the TNT manuscript (Fig. 2A-B; '02 KO analysis v2.R') score five text fields of a KO entry
(NAME, DEFINITION, PATHWAY, MODULE, BRITE).  This script downloads those entries for every KO tested in p97 (ten per request) and the
KO <-> module links; p103 applies the rules.  Re-running only fetches what is missing.
  04_input/kegg/ko_entries.json     {KO: {name, definition, pathway_text, module_text, brite_text, symbol}}
  04_input/kegg/ko_module_link.tsv, module_list.tsv, module_entries.json (reaction steps of every module that holds a tested KO)"""
import json, os, re, sys, time, urllib.request
from p00_setup import *
KDIR = f'{IN}/kegg'; os.makedirs(KDIR, exist_ok=True)

def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'python-urllib (academic research)'}), timeout=60) as r: return r.read().decode('utf-8')
        except Exception as e:
            if '404' in str(e): return ''
            time.sleep(2 + 3 * k)
    return None

def parse_entries(txt):
    """KEGG flat file -> {entry: {FIELD: [lines]}}; continuation lines keep their indentation relative to column 12."""
    out = {}
    for block in txt.split('\n///'):
        fields, cur = {}, None
        for line in block.split('\n'):
            if not line.strip(): continue
            key = line[:12].strip()
            if key: cur = key; fields[cur] = []
            if cur: fields[cur].append(line[12:].rstrip())
        if 'ENTRY' in fields: out[fields['ENTRY'][0].split()[0]] = fields
    return out

def flat_named(lines):
    """KEGGREST gives PATHWAY / MODULE as a named vector (id = name); `flat` of the R script is unique(c(names, values)) joined by ' | '."""
    ids, vals = [], []
    for l in lines:
        p = l.strip().split(None, 1); ids.append(p[0]); vals.append(p[1] if len(p) > 1 else '')
    z = list(dict.fromkeys([x for x in ids + vals if x])); return ' | '.join(z)
def flat_lines(lines):
    z = list(dict.fromkeys([l for l in lines if l.strip()])); return ' | '.join(z)

kos = sorted(pd.read_csv(f'{OUT}/97_tests_KO.tsv', sep='\t').feature)
path = f'{KDIR}/ko_entries.json'; E = json.load(open(path, encoding='utf-8')) if os.path.exists(path) else {}
todo = [k for k in kos if k not in E]; print('KOs', len(kos), 'cached', len(E), 'to fetch', len(todo)); sys.stdout.flush()
for i in range(0, len(todo), 10):
    b = todo[i:i + 10]; txt = get('https://rest.kegg.jp/get/' + '+'.join('ko:' + k for k in b))
    got = parse_entries(txt) if txt else {}
    for k in b:
        f = got.get(k)
        if f is None: E[k] = dict(name='', definition='', pathway_text='', module_text='', brite_text='', symbol='', fetch_status='not_found'); continue
        E[k] = dict(name=flat_lines(f.get('NAME', [])), definition=flat_lines(f.get('DEFINITION', [])), symbol=flat_lines(f.get('SYMBOL', [])),
                    pathway_text=flat_named(f.get('PATHWAY', [])), module_text=flat_named(f.get('MODULE', [])), brite_text=flat_lines(f.get('BRITE', [])), fetch_status='ok')
    if (i // 10) % 20 == 0:
        json.dump(E, open(path, 'w', encoding='utf-8'), ensure_ascii=False); print(i + len(b), '/', len(todo)); sys.stdout.flush()
    time.sleep(0.34)
json.dump(E, open(path, 'w', encoding='utf-8'), ensure_ascii=False)
print('entries', len(E), 'not found', sum(v['fetch_status'] != 'ok' for v in E.values()))

# KO <-> module links, module names and the reaction steps of the modules
for name, url in [('ko_module_link.tsv', 'https://rest.kegg.jp/link/module/ko'), ('module_list.tsv', 'https://rest.kegg.jp/list/module'),
                  ('ko_pathway_link.tsv', 'https://rest.kegg.jp/link/pathway/ko'), ('pathway_list.tsv', 'https://rest.kegg.jp/list/pathway'),
                  ('compound_list.tsv', 'https://rest.kegg.jp/list/compound')]:
    if not os.path.exists(f'{KDIR}/{name}'):
        t = get(url); open(f'{KDIR}/{name}', 'w', encoding='utf-8').write(t or ''); time.sleep(0.4)
L = pd.read_csv(f'{KDIR}/ko_module_link.tsv', sep='\t', header=None, names=['KO', 'module']); L['KO'] = L.KO.str.replace('ko:', ''); L['module'] = L.module.str.replace('md:', '')
mods = sorted(L[L.KO.isin(kos)].module.unique()); mpath = f'{KDIR}/module_entries.json'
M = json.load(open(mpath, encoding='utf-8')) if os.path.exists(mpath) else {}
todo = [m for m in mods if m not in M]; print('modules with a tested KO', len(mods), 'to fetch', len(todo)); sys.stdout.flush()
for i in range(0, len(todo), 10):
    b = todo[i:i + 10]; txt = get('https://rest.kegg.jp/get/' + '+'.join('md:' + m for m in b)); got = parse_entries(txt) if txt else {}
    for m in b:
        f = got.get(m, {}); M[m] = dict(name=' '.join(f.get('NAME', [])), definition=' '.join(x.strip() for x in f.get('DEFINITION', [])), orthology=f.get('ORTHOLOGY', []),
                                        reaction=f.get('REACTION', []), compound=f.get('COMPOUND', []), klass=' '.join(f.get('CLASS', [])))
    time.sleep(0.34)
json.dump(M, open(mpath, 'w', encoding='utf-8'), ensure_ascii=False); print('modules', len(M))
