#==============================================================================#
#  90_compare_stage1.R  -  check the R tables of stage 1 against the Python tables
#  Result: logs/stage1_check.txt. compare_table() is defined in 00_setup.R.
#  Within-group Wilcoxon P values are reported separately (they depend on PAIRED_RULE, see 00_setup.R).
#  The dictionary columns (Name, Unit, Label ...) are text copied from the input and are not compared.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage1.R).")
res <- c(
  compare_table("01_feature_summary", "level"),
  compare_table("02_clinical_ancova_and_paired", "Variable", skip = "^(Name|Unit|Domain|Benefit_direction|Label|Domain_order)$|^[Pq]paired_"),
  compare_table("02_table1_baseline", "Variable"),
  compare_table("02_clinical_trajectory_tests", "comparison", loose = c("^P$" = 0.02)),
  compare_table("02_composite_indices_tests", "Index", skip = "^Ppaired_"),
  compare_table("02_composite_index_change_per_participant", "SubjectID"),
  paired_rule_report(list("02_clinical_ancova_and_paired" = "Variable", "02_composite_indices_tests" = "Index"), "paired_wilcoxon_R_vs_python_stage1"))
write_check("1", res, "tolerance 1e-6 (absolute or relative); permutation P (9,999 permutations) within 0.02")
