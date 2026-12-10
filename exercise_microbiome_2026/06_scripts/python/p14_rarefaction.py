"""p14_rarefaction.py — alpha diversity as rarefaction curves (observed ASVs and Shannon against subsampling depth).

Richness after CLR / robust-CLR transformation is dominated by sequencing depth and by DADA2 noise removal, so alpha diversity
is presented here only as classical rarefaction curves on the raw ASV counts: each sample is subsampled without replacement at
increasing depths (DEPTHS), the index is averaged over N_REP draws, and curves are averaged within groups (mean ± 95% CI band).
Two figures:  (1) Control / MICT / HIIT x baseline / week 12 (6 curves);  (2) Control / Exercise x baseline / week 12 (4 curves);
(the responder curves were removed with Fig. 6).  Fig. 2A = FigS3A_rarefaction_observed_6_groups.  Outputs: 05_output/14_rarefaction_curves.tsv, panels FigS3A_ / FigS3B_."""
import pickle, sys
from p00_setup import *
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb'))
subj, sm = D['subj'], D['sm']; ids = subj.index; grp = subj.Group; asv = D['asv']
DEPTHS = [500, 1000, 2000, 4000, 7000, 10000, 14000, 18000, 21770, 26000, 30000, 36000, 42000, 50000]
N_REP = 5                                      # subsampling draws per sample and depth
TIME_LS = {'Before': (0, (3, 2)), 'After': 'solid'}

def rarefaction_table(seed=1):
    rng = np.random.default_rng(seed); rows = []
    for s in asv.columns:
        col = asv[s].values; tot = int(col.sum()); pool = np.repeat(np.arange(len(col)), col)
        for d in DEPTHS:
            if d > tot: continue
            obs = []; sh = []
            for _ in range(N_REP):
                c = np.bincount(rng.choice(pool, size=d, replace=False), minlength=len(col)); p = c[c > 0] / d
                obs.append(int((c > 0).sum())); sh.append(float(-(p * np.log(p)).sum()))
            rows.append(dict(sample=s, depth=d, observed=np.mean(obs), shannon=np.mean(sh)))
    return pd.DataFrame(rows)
_pk = f'{OUT}/_rarefaction.pkl'
if os.path.exists(_pk): RC = pickle.load(open(_pk, 'rb'))
else: RC = rarefaction_table(); pickle.dump(RC, open(_pk, 'wb'))
RC = RC.merge(sm[['SubjectID', 'Time', 'Group']], left_on='sample', right_index=True); write_table(RC, '14_rarefaction_curves')

def curve(ax, sub, label, color, ls, index='observed', band=True):
    t = RC[RC['sample'].isin(sub)].groupby('depth')[index].agg(['mean', 'std', 'count']).reset_index(); t = t[t['count'] == len(sub)]   # stop at the shallowest sample of the group
    se = t['std'] / np.sqrt(t['count'])
    ax.plot(t.depth, t['mean'], color=color, ls=ls, lw=1.1, label=label); ax.scatter(t.depth, t['mean'], s=5, color=color, zorder=3)
    if band: ax.fill_between(t.depth, t['mean'] - se, t['mean'] + se, color=color, alpha=0.12, lw=0)

def draw_curves(fig, spec, groups, index='observed', title=None, legend=True):
    """One axis with a curve per (group, time); dashed = baseline, solid = week 12. groups: dict label -> (colour, subject ids)."""
    ax = fig.add_subplot(spec)
    for label, (color, sub) in groups.items():
        for tm, pre in [('Before', 'B'), ('After', 'A')]: curve(ax, [pre + i for i in sub], f"{label}, {'baseline' if tm == 'Before' else 'week 12'}", color, TIME_LS[tm], index)
    ax.axvline(D['depth'], color='#999999', lw=0.5, ls=':'); ax.text(D['depth'], 0.99, f' rarefaction depth {D["depth"]:,}', transform=ax.get_xaxis_transform(), fontsize=4.8, color='#777777', va='top')
    ax.set_xlabel('Reads subsampled per sample', fontsize=6); ax.set_ylabel({'observed': 'Observed ASVs', 'shannon': 'Shannon index (ASV)'}[index], fontsize=6)
    ax.set_xscale('log'); ax.set_xticks([500, 1000, 2000, 5000, 10000, 20000, 50000]); ax.set_xticklabels(['500', '1k', '2k', '5k', '10k', '20k', '50k'])
    if title: ax.set_title(title, fontsize=6.5)
    if legend: ax.legend(fontsize=5, frameon=False, loc='lower right', handlelength=2.2, title='mean ± SE', title_fontsize=5)
    ax.spines[['top', 'right']].set_visible(False); return ax

def group_sets(mode):
    if mode == 'three': return {g: (COL[g], ids[grp == g]) for g in GROUPS}
    if mode == 'two': return {'Control': (COL['Control'], ids[grp == 'Control']), 'Exercise': (COL['Exercise'], ids[grp != 'Control'])}

def figure_six(index='observed'):
    fig = new_fig(90, 62); draw_curves(fig, fig.add_gridspec(1, 1)[0], group_sets('three'), index); return fig
def figure_four(index='observed'):
    fig = new_fig(90, 62); draw_curves(fig, fig.add_gridspec(1, 1)[0], group_sets('two'), index); return fig
if __name__ == '__main__':
    for index in ['observed', 'shannon']:
        save_panel(figure_six(index), f'FigS3A_rarefaction_{index}_6_groups'); save_panel(figure_four(index), f'FigS3B_rarefaction_{index}_control_vs_exercise')
    print('rarefaction panels written')
