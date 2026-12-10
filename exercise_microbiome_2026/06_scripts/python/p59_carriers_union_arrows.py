"""p59_carriers_union_arrows.py — PI 2026-10-20 22:44: keep every pair drawn before (previous Fig. 4A key 1–30, the Fig. 4B gallery incl.
L. eligens–glucose) and add the pairs that newly enter the carriers-only top 30; all with carriers-only statistics (p58).
Numbering: 1–30 = previous Fig. 4A key (unchanged), then L. eligens–glucose, F. prausnitzii–LDL and the new entrants (31…).
Output: 03_figure_panels/Figure4/arrows_carriers_all_1020/NN_taxon__variable + sheets Fig4B_alt_arrows_carriers_all_*; 05_output/59_arrows_union.tsv."""
import os, re
import p58_carriers_only_arrows as Q
from p00_setup import *

T = Q.T.set_index(['level', 'taxon', 'variable'])
old = T[T.consensus].reset_index(); old['diag'] = -np.log10(old.P_C) - np.log10(old.P_delta); old = old.sort_values('diag', ascending=False)
old = pd.concat([old[old.C_w > 0].head(15), old[old.C_w < 0].head(15)]).sort_values('diag', ascending=False)
keys = list(zip(old.level, old.taxon, old.variable)); src = ['previous Fig. 4A key'] * len(keys)
for k, s in [(('Species', 'Lachnospira eligens', 'Glucose'), 'Fig. 4B (g)'), (('Species', 'Faecalibacterium prausnitzii_C_71358', 'LDL'), 'Fig. 4B (d)')] + [((r.level, r.taxon, r.variable), 'new carriers-only top 30') for r in Q.L.itertuples()]:
    if k not in keys: keys.append(k); src.append(s)
U = T.loc[keys].reset_index(); U['source'] = src; U['key'] = np.arange(1, len(U) + 1)
ex = [Q.exact_signflip(r.level, r.taxon, r.variable) for r in U.itertuples()]; U['P_exact'] = [e[0] for e in ex]
FOLDER = os.path.join(PANELS, 'Figure4', 'arrows_carriers_all_1020'); os.makedirs(FOLDER, exist_ok=True)
for r in U.itertuples():
    fig = new_fig(62, 66); ax = fig.add_subplot(fig.add_gridspec(1, 1, left=0.2, right=0.97, top=0.82, bottom=0.15)[0]); Q.panel(ax, r)
    save_panel(fig, f"{r.key:02d}_{re.sub(r'[^A-Za-z0-9_]+', '_', r.taxon)}__{r.variable}", folder=FOLDER); plt.close(fig)
def sheet(sub, name):
    fig = new_fig(215, 158); gs = fig.add_gridspec(3, 5, left=0.05, right=0.99, top=0.95, bottom=0.08, wspace=0.55, hspace=0.62)
    for i, r in enumerate(sub.itertuples()):
        ax = fig.add_subplot(gs[i // 5, i % 5]); Q.panel(ax, r, fs_title=5.2, fs_axis=6.2, fs_tick=5.0); ax.text(-0.33, 1.27, f'{r.key}', transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
    fig.text(0.05, 0.012, 'Carriers only: women in whom the taxon was undetected at both visits are not drawn and not counted. C_w with exact sign-flip P; Δρ, partial Spearman of the changes | age, baseline BMI, arm. '
             'Keys 1–30 = previous Fig. 4A key; 31 onwards = L. eligens–glucose, F. prausnitzii–LDL and pairs new to the carriers-only top 30.', fontsize=5.3, va='bottom', color='#333333')
    save_panel(fig, name, folder=os.path.join(PANELS, 'Figure4')); plt.close(fig)
for i in range(0, len(U), 15): sheet(U.iloc[i:i + 15], f'Fig4B_alt_arrows_carriers_all_{i + 1}_{min(i + 15, len(U))}')
write_table(U[['key', 'source', 'level', 'taxon', 'variable', 'n_used', 'n_same', 'C_w', 'P_exact', 'n_never', 'rho_delta_c', 'P_delta_c', 'n_delta_c', 'consensus_c', 'rho_delta', 'P_delta']], '59_arrows_union')
print(U[['key', 'source', 'taxon', 'variable', 'C_w', 'P_exact', 'rho_delta_c', 'P_delta_c', 'n_delta_c', 'consensus_c']].to_string(index=False))
