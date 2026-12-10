"""p83_theta_rule_v7.py — one explicit rule for the working θ of every change network (PI 2026-10-30: do not cling to a θ; pick the threshold whose
signed modules are best, with the number of modules kept in check).

Rule, applied to the θ scans of p75 (05_output/75_theta_scan_<net>.tsv):
  admissible   the graph is one picture (largest connected component ≥ 95 % of the nodes), has at least as many edges as nodes, and the signed
               partition has 3–6 modules (p75 lowers the resolution until ≤ 5 modules of ≥ 3 nodes; more than 6 means the graph has already
               broken into pieces that the resolution cannot merge);
  score        mean rank of partition stability (ARI) and sign consistency (+ within / − between), the two quantities that say the modules are
               reproducible and mean what they are meant to mean; Z against the rewired null is reported but not scored (it never leaves ±2 for
               the species network and is dominated by the null's variance at these sizes);
  tie          the most inclusive network (smallest θ).
Output 05_output/83_theta_rule_v7.tsv (one row per network: θ*, the admissible range and the scan values at θ*) and the scan figure
Figure5/network_theta_scan/theta_rule_<net> (p85 copies it to supp/) with the admissible band and θ* marked."""
import sys
from p00_setup import *

NETS = [n for n in ['species', 'genus', 'drho_species'] if os.path.exists(f'{OUT}/75_theta_scan_{n}.tsv')]
TITLE = {'species': 'species, SPIEC-EASI', 'genus': 'genus, SPIEC-EASI', 'drho_species': 'species, Δ–Δ Spearman'}

def choose(S):
    ok = S[(S.largest_component_share >= 0.95) & (S.edges >= S.nodes) & S.n_modules.between(3, 6)].copy()
    if ok.empty: ok = S[(S.largest_component_share >= 0.85) & (S.edges >= S.nodes)].copy()
    ok['score'] = ok[['ARI', 'sign_consistency']].rank(ascending=False).mean(1)
    best = ok.sort_values(['score', 'theta']).iloc[0]; return best, ok

def plot(S, ok, best, net):
    fig = new_fig(180, 60); gs = fig.add_gridspec(1, 4, left=0.05, right=0.99, top=0.8, bottom=0.18, wspace=0.4)
    for k, (col, yl) in enumerate([('edges', 'edges (nodes dashed)'), ('n_modules', 'signed modules'), ('ARI', 'partition stability (ARI)'), ('sign_consistency', '+ within / − between')]):
        ax = fig.add_subplot(gs[0, k]); ax.axvspan(ok.theta.min(), ok.theta.max(), color='#EAF2EA', zorder=0)
        ax.plot(S.theta, S[col], color='#2A6F97', lw=0.9, marker='o', ms=2)
        if col == 'edges': ax.plot(S.theta, S.nodes, color='#2A6F97', lw=0.7, ls='--')
        if col == 'n_modules': ax.axhspan(2.5, 6.5, color='#F6E7E5', zorder=0)
        ax.axvline(best.theta, color='#C8382C', lw=0.8, ls='--'); ax.set_xlabel('stability threshold θ', fontsize=5.4); ax.set_ylabel(yl, fontsize=5.4); ax.tick_params(labelsize=4.8, length=2)
        for s in ['top', 'right']: ax.spines[s].set_visible(False)
    fig.text(0.05, 0.93, f'{TITLE.get(net, net)} change network, exercisers: θ* = {best.theta:.2f} (red). Green band: admissible θ (one component ≥ 95 %, edges ≥ nodes, 3–6 modules); '
             f'θ* has the best mean rank of ARI and sign consistency, ties to the smallest θ.', fontsize=5.6)
    save_panel(fig, f'theta_rule_{net}', folder=os.path.join(PANELS, 'Figure5', 'network_theta_scan')); plt.close(fig)

if __name__ == '__main__':
    rows = []
    for net in NETS:
        S = pd.read_csv(f'{OUT}/75_theta_scan_{net}.tsv', sep='\t'); best, ok = choose(S); plot(S, ok, best, net)
        rows.append(dict(network=net, theta_star=best.theta, admissible_min=ok.theta.min(), admissible_max=ok.theta.max(), n_admissible=len(ok),
                         nodes=int(best.nodes), edges=int(best.edges), taxon_clinical=int(best.taxon_clinical), n_modules=int(best.n_modules), ARI=best.ARI,
                         sign_consistency=best.sign_consistency, Z_Q=best.Z_Q, largest_component_share=best.largest_component_share))
    T = pd.DataFrame(rows); write_table(T, '83_theta_rule_v7'); print(T.round(3).to_string(index=False))
