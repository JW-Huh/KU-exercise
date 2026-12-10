"""p01_import.py — read the input files, aggregate ASVs to family/genus/species, rarefy, and build the
three normalisations (rarefied relative abundance, CLR after multiplicative zero replacement, robust CLR)."""
import pickle
from p00_setup import *

RARE_SEED = 123
PREV_CUT = 0.20     # features kept for CLR-based analyses: present in >= 20 % of the 86 samples
LEVELS = ['Family', 'Genus', 'Species', 'ASV']

def load_inputs():
    asv = pd.read_csv(f'{IN}/01_asv_counts.tsv', sep='\t', index_col=0)
    tax = pd.read_csv(f'{IN}/02_asv_taxonomy.tsv', sep='\t', index_col=0)
    sm = pd.read_csv(f'{IN}/03_sample_metadata.tsv', sep='\t', index_col=0)
    subj = pd.read_csv(f'{IN}/04_subjects.tsv', sep='\t', index_col=0)
    clin = pd.read_csv(f'{IN}/05_clinical_wide.tsv', sep='\t', index_col=0)
    dic = pd.read_csv(f'{IN}/06_clinical_dictionary.tsv', sep='\t')
    sm = sm.loc[asv.columns]
    subj = subj.loc[[s for s in subj.index]]
    return asv, tax, sm, subj, clin, dic

def aggregate(asv, tax, level):
    if level == 'ASV': return asv.copy()
    return asv.groupby(tax.loc[asv.index, f'{level}_label'].values).sum()

def rarefy(counts, depth, seed=RARE_SEED):
    rng = np.random.default_rng(seed); out = np.zeros(counts.shape, dtype=int)
    for j in range(counts.shape[1]):
        col = counts.values[:, j]; pool = np.repeat(np.arange(len(col)), col)
        out[:, j] = np.bincount(rng.choice(pool, size=depth, replace=False), minlength=len(col))
    return pd.DataFrame(out, index=counts.index, columns=counts.columns)

def mult_replace(counts, delta=0.5):
    """Multiplicative simple replacement (Martín-Fernández 2003): zeros -> delta counts, non-zeros shrunk
    proportionally so that each sample total is preserved. counts: features x samples."""
    X = counts.values.astype(float).T  # samples x features
    tot = X.sum(axis=1, keepdims=True); Z = X == 0
    nz = Z.sum(axis=1, keepdims=True)
    R = np.where(Z, delta, X * (1 - delta * nz / tot))
    return pd.DataFrame(R, index=counts.columns, columns=counts.index)

def clr(counts, prev=PREV_CUT):
    keep = (counts > 0).mean(axis=1) >= prev
    R = mult_replace(counts[keep]); L = np.log(R)
    return L.sub(L.mean(axis=1), axis=0)                       # samples x features

def rclr(counts, prev=PREV_CUT):
    keep = (counts > 0).mean(axis=1) >= prev
    X = counts[keep].T.astype(float); L = np.log(X.where(X > 0))
    return L.sub(L.mean(axis=1, skipna=True), axis=0)          # NaN where the count was zero

def build():
    asv, tax, sm, subj, clin, dic = load_inputs()
    depth = int(asv.sum().min()); rare_asv = rarefy(asv, depth)
    D = dict(asv=asv, tax=tax, sm=sm, subj=subj, clin=clin, dic=dic, depth=depth, counts={}, rare={}, rel={}, clr={}, rclr={})
    for lv in LEVELS:
        cnt = aggregate(asv, tax, lv); rc = aggregate(rare_asv, tax, lv)
        D['counts'][lv] = cnt; D['rare'][lv] = rc; D['rel'][lv] = (rc / rc.sum()).T
        D['clr'][lv] = clr(cnt); D['rclr'][lv] = rclr(cnt)
        print(f'{lv}: {cnt.shape[0]} features; CLR set {D["clr"][lv].shape[1]} (prev>={PREV_CUT})')
    # clinical matrices
    vars_ = list(dic.Variable)
    D['clin_vars'] = vars_
    D['before'] = clin[[v + '_1' for v in vars_]].set_axis(vars_, axis=1)
    D['after'] = clin[[v + '_2' for v in vars_]].set_axis(vars_, axis=1)
    D['delta'] = D['after'] - D['before']
    pickle.dump(D, open(f'{OUT}/_data.pkl', 'wb'))
    summary = pd.DataFrame({'level': LEVELS, 'n_features': [D['counts'][l].shape[0] for l in LEVELS],
                            'n_CLR_set': [D['clr'][l].shape[1] for l in LEVELS]})
    summary['rarefaction_depth'] = depth
    write_table(summary, '01_feature_summary')
    return D

if __name__ == '__main__':
    D = build()
    print('depth', D['depth'], 'samples', D['asv'].shape[1], 'subjects', D['subj'].shape[0])
