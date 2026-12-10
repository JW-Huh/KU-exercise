"""p112_pathway_members.py — the EC numbers and KEGG orthologs behind every MetaCyc pathway (PI 2026-11-18: do the screened pathways move the same
way at pathway, EC and KO resolution?).

PICRUSt2 computes a pathway from EC abundances: pathway -> reactions (metacyc_path2rxn_struc_filt_pro.txt) and reaction <- EC number
(ec_level4_to_metacyc_rxn.tsv), the two map files of PICRUSt2 (04_input/picrust2_maps, from github.com/picrust/picrust2, 2026-11-18).
KEGG orthologs are a separate prediction from the same genomes; they are attached to a pathway through the EC numbers named in their KEGG
definitions (ko00001.keg).  So agreement between a pathway and its EC numbers is partly built in; agreement with the orthologs is not.
Output 05_output/112_pathway_members.tsv: pathway, description, level (EC | KO), feature, name, via_EC, tested (passes the screen of p97), mean_cpm."""
import re
from p00_setup import *
MAPS = f'{IN}/picrust2_maps'
P2R = {}
for line in open(f'{MAPS}/metacyc_path2rxn_struc_filt_pro.txt', encoding='utf-8'):
    if '\t' not in line: continue
    pw, rest = line.rstrip('\n').split('\t', 1); P2R[pw] = sorted({t.lstrip('-') for t in rest.replace('(', ' ').replace(')', ' ').replace(',', ' ').split() if t.strip('-')})
R2E = {}
for line in open(f'{MAPS}/ec_level4_to_metacyc_rxn.tsv', encoding='utf-8'):
    ec, rx = line.rstrip('\n').split('\t')
    for r in rx.split(','): R2E.setdefault(r, set()).add(ec)
T = {lv: pd.read_csv(f'{OUT}/97_tests_{lv}.tsv', sep='\t').set_index('feature') for lv in ['pathway', 'EC', 'KO']}
CPM = {}
for lv, f in [('EC', '09_picrust2_EC_abundance.tsv'), ('KO', '08_picrust2_KO_abundance.tsv')]:
    M = pd.read_csv(f'{IN}/{f}', sep='\t', index_col=0); CPM[lv] = (M / M.sum() * 1e6).mean(axis=1)
# EC -> KO from the KEGG definitions of all orthologs
E2K, KNAME = {}, {}
for line in open(f'{IN}/kegg/ko00001.keg', encoding='utf-8'):
    m = re.match(r'^D\s+(K\d{5})\s+(.*)$', line)
    if not m: continue
    KNAME[m.group(1)] = m.group(2)
    for ec in re.findall(r'(?<=[:\s])(\d+\.\d+\.\d+\.\d+)', m.group(2)): E2K.setdefault('EC:' + ec, set()).add(m.group(1))
ECNAME = {}
for line in open(f'{IN}/kegg/ko01000.keg', encoding='utf-8'):
    m = re.match(r'^D\s+(\d+\.\d+\.\d+\.\d+)\s+(.*)$', line)
    if m: ECNAME['EC:' + m.group(1)] = m.group(2).strip()
rows = []
for pw in T['pathway'].index:
    ecs = sorted({e for r in P2R.get(pw, []) for e in R2E.get(r, [])} & set(CPM['EC'].index)); desc = T['pathway'].loc[pw, 'description']
    for e in ecs: rows.append(dict(pathway=pw, description=desc, level='EC', feature=e, name=ECNAME.get(e, ''), via_EC='', tested=e in T['EC'].index, mean_cpm=float(CPM['EC'][e])))
    kos = {}
    for e in ecs:
        for k in E2K.get(e, []):
            if k in CPM['KO'].index: kos.setdefault(k, []).append(e)
    for k, via in sorted(kos.items()): rows.append(dict(pathway=pw, description=desc, level='KO', feature=k, name=KNAME.get(k, ''), via_EC=';'.join(sorted(via)), tested=k in T['KO'].index, mean_cpm=float(CPM['KO'][k])))
M = pd.DataFrame(rows); write_table(M, '112_pathway_members')
s = M.groupby(['pathway', 'level']).agg(n=('feature', 'size'), tested=('tested', 'sum')).unstack(fill_value=0)
print('pathways', M.pathway.nunique(), 'of', len(T['pathway']), '| without any EC', len(T['pathway']) - M.pathway.nunique()); print(s.describe().round(1).to_string())
