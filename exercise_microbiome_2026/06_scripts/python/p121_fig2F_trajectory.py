"""p121_fig2F_trajectory.py — Fig. 2F: within-participant change of the gut community, drawn like Fig. 1C (2026-11-19).

The paired trajectory test of the text (p03: genus level, Aitchison distance; PCoA of all 86 samples; each woman's week-12 minus baseline
coordinates on the first five axes; PERMANOVA on the Euclidean distances among these vectors) had no panel.  This draws the first two
of the five axes: one thin arrow per woman from a common origin, bold arrows = arm means.  The statistics in the panel are read from
05_output/03_beta_permanova_all_designs.tsv, not recomputed, and the script asserts that its own vectors reproduce that test.
Output: 03_figure_panels/Figure2/Fig2F_trajectory_change_vectors.(svg|jpg)   (+ .pdf, used for the draft composite of the submission folder)
"""
import pickle
import matplotlib.patheffects as pe
from scipy.spatial.distance import pdist, squareform
from p00_setup import *

D = pickle.load(open(f'{OUT}/_data.pkl', 'rb')); subj = D['subj']; ids = subj.index; grp = subj.Group
LEVEL, METRIC = 'Genus', 'Aitchison'

def vectors():
    C = D['clr'][LEVEL]; Dm = pd.DataFrame(squareform(pdist(C.values)), index=C.index, columns=C.index)
    co, expl = pcoa(Dm, 10); delta = co.loc['A' + ids].values - co.loc['B' + ids].values
    Dd = pd.DataFrame(squareform(pdist(delta[:, :5])), index=ids, columns=ids)
    pr = permanova(Dd, np.where(grp == 'Control', 'Control', 'Exercise'), 9999)
    return pd.DataFrame(delta[:, :2], index=ids, columns=['d1', 'd2']).assign(Group=grp.values), expl, pr

def draw(w=74, h=66):
    V, expl, pr = vectors()
    B = pd.read_csv(f'{OUT}/03_beta_permanova_all_designs.tsv', sep='\t'); b = B[(B.level == LEVEL) & (B.metric == METRIC)].iloc[0]
    assert abs(pr['P'] - b.P_deltaPos_ExC) < 1e-9 and abs(pr['R2'] - b.R2_deltaPos_ExC) < 1e-9, 'vectors do not reproduce the tabulated test'
    fig = new_fig(w, h); ax = fig.add_axes([0.17, 0.15, 0.8, 0.8]); z = {'Control': 1, 'MICT': 2, 'HIIT': 3}
    for g in GROUPS:
        for _, r in V[V.Group == g].iterrows():
            ax.annotate('', xy=(r.d1, r.d2), xytext=(0, 0), arrowprops=dict(arrowstyle='-|>,head_width=0.15,head_length=0.3', lw=0.6, color=COL[g], alpha=0.45), zorder=z[g])
    for g in GROUPS:
        m = V.loc[V.Group == g, ['d1', 'd2']].mean()
        ax.annotate('', xy=(m.d1, m.d2), xytext=(0, 0), arrowprops=dict(arrowstyle='-|>,head_width=0.32,head_length=0.6', lw=2.0, color=COL[g], path_effects=[pe.withStroke(linewidth=3.0, foreground='white')]), zorder=5)
        ax.plot([], [], color=COL[g], lw=1.8, label=g)
    ax.scatter([0], [0], s=12, color='black', zorder=6)
    x0, x1 = min(V.d1.min(), 0), max(V.d1.max(), 0); y0, y1 = min(V.d2.min(), 0), max(V.d2.max(), 0); rx, ry = x1 - x0, y1 - y0
    ax.set_xlim(x0 - 0.08 * rx, x1 + 0.08 * rx); ax.set_ylim(y0 - 0.08 * ry, y1 + 0.30 * ry)
    ax.axhline(0, lw=0.4, color='#AAAAAA', ls=':'); ax.axvline(0, lw=0.4, color='#AAAAAA', ls=':')
    ax.set_xlabel(f'Δ PCo1 ({expl[0] * 100:.1f}%)'); ax.set_ylabel(f'Δ PCo2 ({expl[1] * 100:.1f}%)')
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5)); ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    txt = ('PERMANOVA, change vectors (5 axes)\n' + f'Exercise vs control: R² = {b.R2_deltaPos_ExC:.3f}, {fmt_p(b.P_deltaPos_ExC)}\n' + f'MICT vs HIIT: {fmt_p(b.P_deltaPos_HvM)}')
    ax.text(0.03, 0.985, txt, transform=ax.transAxes, fontsize=5.6, va='top', linespacing=1.25)
    ax.legend(loc='lower left', fontsize=6, handlelength=1.2, frameon=False, borderaxespad=0.2)
    folder = os.path.join(PANELS, 'Figure2'); os.makedirs(folder, exist_ok=True)
    fig.savefig(os.path.join(folder, 'Fig2F_trajectory_change_vectors.pdf'), format='pdf', bbox_inches='tight', pad_inches=0.02)
    save_panel(fig, 'Fig2F_trajectory_change_vectors', folder=folder)
    print('axes', [round(float(e) * 100, 1) for e in expl[:2]], '| Ex vs C R2 %.3f P %.3f | HvM P %.3f' % (b.R2_deltaPos_ExC, b.P_deltaPos_ExC, b.P_deltaPos_HvM))
    print(V.groupby('Group')[['d1', 'd2']].mean().round(2).to_string())

if __name__ == '__main__':
    draw()
