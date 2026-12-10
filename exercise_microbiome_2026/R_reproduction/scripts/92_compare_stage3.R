#==============================================================================#
#  92_compare_stage3.R  -  check the R tables of stage 3 against the Python tables
#  Result: logs/stage3_check.txt
#  Within-group Wilcoxon P and q values depend on PAIRED_RULE and are reported separately.
#  Columns not computed in R (taxonomy string, greedy-modularity modules) are skipped.
#  Permutation results of the co-change blocks (5,000 label permutations) use wider tolerances.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage3.R).")
res <- c(
  compare_table("04_differential_abundance_all_levels", c("level", "feature"), skip = "^[Pq]paired_|^taxonomy$"),
  compare_table("16_corr_sparcc_Species", "taxon", ref_filter = function(p) { names(p)[1] <- "taxon"; p }),
  compare_table("16_dendrogram_clusters_Species", "taxon", skip = "^module_sparcc_greedy$"),
  compare_table("24_cochange_pairs", c("taxon1", "taxon2")),
  compare_table("24_cochange_block_tests", "block", loose = c("^null_" = 0.005, "^P$" = 0.03)),
  compare_table("25_signature_cluster_membership", c("row", "cluster")),
  compare_table("20_cluster_tests", c("score", "cluster"), skip = "^Ppaired_", ref_filter = function(p) p[p$level == "Species", ]),
  paired_rule_report(list("04_differential_abundance_all_levels" = c("level", "feature")), "paired_wilcoxon_R_vs_python_stage3"))
write_check("3", res, c("strict tolerance 1e-6; co-change permutation: null quantiles within 0.005, P within 0.03",
                        sprintf("SparCC matrix from Python: %s", if (exists("USE_PYTHON_SPARCC")) USE_PYTHON_SPARCC else NA)))
