#==============================================================================#
#  91_compare_stage2.R  -  check the R tables of stage 2 against the Python tables
#  Result: logs/stage2_check.txt
#
#  Three kinds of column are treated differently
#    strict            deterministic numbers: must agree within 1e-6
#    permutation P     9,999 permutations drawn by a different random generator: within 0.02
#    PCoA axis scores  the sign of an axis is arbitrary; rows whose sign is flipped in R are flipped
#                      back before the comparison
#  Rarefaction curves are averages of five random draws per sample and depth: observed ASVs within 10%
#  (single samples at 500-2,000 reads vary by up to 9%; group means agree within 2%), Shannon within 5%.
#  LEfSe values pass through an iterative matrix completion: within 1e-4.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage2.R).")
ARMS4 <- c("Control", "MICT", "HIIT", "Exercise"); CTR <- c("MICT_vs_C", "HIIT_vs_C", "HIIT_vs_MICT", "Ex_vs_C")
fix_shift <- function(r, p) {                                     # flip the rows whose axis has the opposite sign
  f <- which(sign(r$shift_Exercise) != sign(p$shift_Exercise))
  for (g in ARMS4) r[f, paste0("shift_", g)] <- -r[f, paste0("shift_", g)]
  r
}
fix_ancova <- function(r, p) {
  f <- which(sign(r$est_Ex_vs_C) != sign(p$est_Ex_vs_C))
  for (k in CTR) { e <- paste0("est_", k); lo <- paste0("lo_", k); hi <- paste0("hi_", k)
    r[f, e] <- -r[f, e]; tmp <- r[f, lo]; r[f, lo] <- -r[f, hi]; r[f, hi] <- -tmp }
  r
}
permP <- c("^P_time_" = 0.02, "^P_group_" = 0.02, "^P_3groups_" = 0.02, "^P_exAfter" = 0.02, "^P_deltaPos" = 0.02)
res <- c(
  compare_table("03_alpha_diversity_tests", c("level", "index"), skip = "^Ppaired_"),
  compare_table("03_alpha_diversity_Ex_vs_C_standardized", c("level", "index")),
  compare_table("03_beta_permanova_all_designs", c("level", "metric"), loose = permP),
  compare_table("03_pco_axis_shifts_all", c("level", "metric", "axis"), fix = fix_shift, loose = c("^P_(Control|MICT|HIIT|Exercise)$" = 0.05)),
  compare_table("15_pco_week12_ancova", c("level", "metric", "axis"), fix = fix_ancova),
  compare_table("14_rarefaction_curves", c("sample", "depth"), loose = c("^observed$" = 0.10, "^shannon$" = 0.05)),
  compare_table("17_ternary_week12_Species", "feature"),
  compare_table("17_ternary_week12_Species_annotated", "feature"),
  compare_table("18_lefse_rclr", c("level", "comparison", "feature"), tol = 1e-4,
                ref_filter = function(p) p[p$design == "week12", ]),
  paired_rule_report(list("03_alpha_diversity_tests" = c("level", "index")), "paired_wilcoxon_R_vs_python_stage2"))
write_check("2", res, c("strict tolerance 1e-6; permutation P (9,999 permutations) within 0.02; rarefaction curves within 10% (observed) and 5% (Shannon); LEfSe within 1e-4",
                        sprintf("rarefied table from Python: %s; LEfSe subsamples from Python: %s",
                                if (exists("USE_PYTHON_RAREFIED")) USE_PYTHON_RAREFIED else NA, if (exists("USE_PYTHON_DRAWS")) USE_PYTHON_DRAWS else NA)))
