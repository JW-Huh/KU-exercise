#==============================================================================#
#  93_compare_stage4.R  -  check the R tables of stage 4 against the Python tables
#  Result: logs/stage4_check.txt
#  Not compared: the retired kappa columns of the Python tables, and columns that exist only in R.
#  Within-arm permutation results (E0, P_perm, q_perm) are random: wider tolerance.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage4.R).")
KAPPA <- "kappa|^DCI$|^E0$|_kw$"
res <- c(
  compare_table("41_screen_pairs", c("level", "taxon", "variable"), skip = KAPPA),
  compare_table("49_cw_permutation", c("level", "taxon", "variable"), loose = c("^E0$" = 0.02, "^P_perm$" = 0.04, "^q_perm$" = 1)),
  compare_table("58_screen_carriers_only", c("level", "taxon", "variable"), skip = KAPPA),
  compare_table("59_arrows_union", c("level", "taxon", "variable")),
  compare_table("64_kleb_copro_insulin", c("taxon", "analysis", "group"), skip = "^note$",
                ref_filter = function(p) p[!grepl("^origin|^carriers-only", p$analysis), ]))
S <- readRDS(file.path(OUT_DIR, "_screen_perm.rds")); k <- S[S$assessable == "True" & S$perm_assessable == "True", ]; k <- k[order(k$P_perm), ]
res <- c(res, "", "pairs with the smallest within-arm permutation P (R run):",
         sprintf("    %-34s %-10s C_w %.2f  E0 %.2f  P_perm %.5f  q_perm %.3f", utils::head(k$taxon, 4), utils::head(k$variable, 4), utils::head(k$C_w, 4), utils::head(k$E0, 4), utils::head(k$P_perm, 4), utils::head(k$q_perm, 4)))
write_check("4", res, c("strict tolerance 1e-6; within-arm permutation: E0 within 0.02, P_perm within 0.04",
                        sprintf("sign-flip P of the paper (Monte Carlo) used for selection: %s", if (exists("USE_PYTHON_SCREEN_P")) USE_PYTHON_SCREEN_P else NA)))
