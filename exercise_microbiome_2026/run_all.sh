#!/usr/bin/env bash
# run_all.sh — runs the analysis scripts in dependency order (see README.md, section 2).
#
#   bash run_all.sh            core chain: every main-figure panel, Supplementary Fig. S1-S2, cited statistics
#   RUN_SLOW=1 bash run_all.sh also the permutation / subsampling steps behind Supplementary Tables S6 and S15
#                              (p49, p52, p105, p107, p78, the neighbouring thresholds of p73) and the three workbooks
#
# PYTHON   interpreter (default: python); Python 3.12 with the packages of requirements.txt
# EXMB_PAPER  folder that receives the supplementary workbooks (default: ./_paper, ignored by git)
#
# The steps of the core chain were run one by one in this order on 2026-11-19 (README, section 6).
# The script as a whole, and the steps marked "not re-run", were not executed in that verification.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${PYTHON:-python}"
RUN_SLOW="${RUN_SLOW:-0}"
export EXMB_PAPER="${EXMB_PAPER:-$ROOT/_paper}"
export MPLBACKEND=Agg
mkdir -p "$EXMB_PAPER/07_tables" "$ROOT/logs"

run() {   # run <folder> <script> [args...]
  local dir="$1" script="$2"; shift 2
  local tag="${script%.py}${1:+_$1}"
  echo "[$(date +%H:%M:%S)] $script $*"
  ( cd "$ROOT/$dir" && "$PYTHON" -X utf8 "$script" "$@" ) > "$ROOT/logs/$tag.log" 2>&1
}
PY=06_scripts/python
V9=v9_functional_categories/scripts

# ---- 1. import, clinical response (Fig. 1, Table 1), diversity ------------------------------------------------
run $PY p01_import.py
run $PY p02_clinical.py
run $PY p03_diversity.py

# ---- 2. Figure 2 -------------------------------------------------------------------------------------------
run $PY p14_rarefaction.py
run $PY p15_beta_methods.py
run $PY p17_ternary.py
run $PY p18_lefse.py
run $PY p121_fig2F_trajectory.py     # Fig. 2F

# ---- 3. Figure 3, Supplementary Fig. S1, differential abundance, responder analyses ----------------------------
run $PY p05_networks.py            # SparCC with permutation P at three levels, about 6 min
run $PY p04_taxa.py                # writes 04_differential_abundance_all_levels.tsv, read by p16
run $PY p16_networks2.py
run $PY p20_clusters.py
run $PY p24_cochange.py
run $PY p25_signatures.py
run $PY p06_associations.py        # only for the improvement scores read by p13 (_assoc.pkl)
run $PY p13_responders.py

# ---- 4. Figure 4 -------------------------------------------------------------------------------------------
run $PY p41_concordance_v4.py      # sign-flip randomisation and calibration, about 5 min
run $PY p41d_arm_adjusted_delta.py
run $PY p45_pi_feedback_1019.py
# 45_lowprev_groups.tsv (Supplementary Table S6e) is written by p45.item6b(), which no script calls:
( cd "$ROOT/$PY" && "$PYTHON" -X utf8 -c "import pickle, p45_pi_feedback_1019 as P; P.item6b(pickle.load(open(P.OUT + '/_p45.pkl', 'rb'))['PR6'])" ) > "$ROOT/logs/p45_item6b.log" 2>&1
run $PY p46_figure4_final.py
run $PY p58_carriers_only_arrows.py
run $PY p59_carriers_union_arrows.py
P41B_SCREEN_ONLY=1 run $PY p41b_concordance_v4_figures.py     # Fig. 4A-B; without the variable it also draws the older arrow galleries (not re-run)
run $PY p62_origin_and_rank_views.py
run $PY p64_kleb_copro_insulin.py
run $PY p65_fig5_control_contrast.py    # exercisers versus controls for the displayed pairs (about 3 min)

# ---- 5. Figure 5 -------------------------------------------------------------------------------------------
run $PY p74_network_levels.py species
run $PY p75_signed_modules.py species                          # theta scan with rewired null graphs, about 5 min
run $PY p73_network_variants.py 0.47 --net=_net74_species.pkl --method=spieceasi --root=network_species --signed --pos=12_fig5_node_positions.tsv   # geometry of the composed Fig. 5 kept

# ---- 6. Supplementary Fig. S2 (predicted function) ---------------------------------------------------------------
run $PY p97_picrust_contrasts.py
run $PY p112_pathway_members.py
run $PY p103_ko_functional_categories.py                       # 2,000 label permutations, about 3 min
run $PY p113_draw_figure6_v8.py screens
run $V9 p114_sensitivity_tests.py
run $V9 p117_figure6_flow.py B
run $PY p100_supp_table_S7_predicted_function.py               # Supplementary Table S7 -> $EXMB_PAPER/07_tables

# ---- 7. slow steps: Supplementary Tables S6 and S15 (not re-run in the verification of 2026-11-19) ----------------
if [ "$RUN_SLOW" = "1" ]; then
  run $PY p49_cw_permutation.py
  run $PY p50_residual_coupling.py
  run $PY p51_two_questions.py
  run $PY p52_ci_graph_43.py
  run $PY p74_network_levels.py genus
  run $PY p75_signed_modules.py genus
  run $PY p84_drho_species.py
  run $PY p83_theta_rule_v7.py
  run $PY p73_network_variants.py 0.45,0.5,0.53,0.55 --net=_net74_species.pkl --method=spieceasi --root=network_species --signed
  run $PY p73_network_variants.py 0.45,0.5,0.55 --net=_net74_genus.pkl --method=spieceasi --root=network_genus --signed
  run $PY p73_network_variants.py 0.62 --net=_net74_drho_species.pkl --method=drho --root=network_drho_species --signed
  run $PY p79_arm_centring.py species
  run $PY p79_arm_centring.py genus
  run $PY p78_partition_compare.py
  run $PY p105_group_networks.py                               # about 8 min
  run $PY p107_network_reproducibility.py
  run $PY p80_network_text_numbers.py
  run $PY p82_supp_table_S15_networks.py                       # Supplementary Table S15 -> $EXMB_PAPER/07_tables
  # p55 also needs $EXMB_PAPER/07_tables/Supplementary_Tables.xlsx (sheets S6d, S6e, S6j*; not in the repository)
  if [ -f "$EXMB_PAPER/07_tables/Supplementary_Tables.xlsx" ]; then run $PY p55_supp_table_S6_v5.py; else echo "p55 skipped: Supplementary_Tables.xlsx not found in $EXMB_PAPER/07_tables"; fi
fi
echo "done; compare the regenerated tables with the tracked ones:  git status --short 05_output"
