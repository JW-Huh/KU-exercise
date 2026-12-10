#==============================================================================#
#  08_taxa_da.R  -  change of every taxon: within-group tests and ANCOVA contrasts
#  (R counterpart of the table part of p04_taxa.py; Supplementary Table S4, side tiles of Fig. 3A)
#
#  For every feature of the CLR set at four levels (Family, Genus, Species, ASV):
#    dCLR_<arm>      mean change in CLR abundance (week 12 minus baseline), with a normal 95% interval
#    Ppaired_<arm>   paired Wilcoxon signed-rank test (rule set by PAIRED_RULE in 00_setup.R)
#    est_/lo_/hi_/P_ baseline-adjusted ANCOVA contrasts (MICT, HIIT and pooled exercise vs control; HIIT vs MICT)
#    P_delta_ExC, P_delta_HvM   Mann-Whitney test on the changes
#    q...            Benjamini-Hochberg across the features of one level, separately for every test
#  Output: 04_differential_abundance_all_levels.tsv, _taxa.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage3.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); subj <- D$subj
ids <- rownames(subj); grp <- subj$Group; names(grp) <- ids; sB <- paste0("B", ids); sA <- paste0("A", ids)
ARMS <- c(GROUPS, "Exercise"); arm_mask <- function(g) if (g == "Exercise") grp != "Control" else grp == g

da_table <- function(level) {
  C <- D$clr[[level]]; cnt <- D$counts[[level]]; rel <- D$rel[[level]]
  rows <- lapply(colnames(C), function(f) {
    b <- C[sB, f]; a <- C[sA, f]; d <- a - b
    r <- list(level = level, feature = f, prevalence = mean(cnt[f, ] > 0), mean_rel_pct = if (f %in% colnames(rel)) 100 * mean(rel[, f]) else NA_real_)
    for (g in ARMS) {
      m <- arm_mask(g); pt <- paired_test(a[m], b[m]); half <- 1.96 * stats::sd(d[m]) / sqrt(sum(m))
      r[[paste0("dCLR_", g)]] <- pt$mean_change; r[[paste0("Ppaired_", g)]] <- pt$p_wilcoxon
      r[[paste0("dCLR_lo_", g)]] <- mean(d[m]) - half; r[[paste0("dCLR_hi_", g)]] <- mean(d[m]) + half
    }
    ct <- ancova_contrasts(a, b, grp)
    for (k in CONTRASTS) { r[[paste0("est_", k)]] <- ct[k, "est"]; r[[paste0("lo_", k)]] <- ct[k, "lo"]; r[[paste0("hi_", k)]] <- ct[k, "hi"]; r[[paste0("P_", k)]] <- ct[k, "P"] }
    r$P_delta_ExC <- mwu_p(d[grp != "Control"], d[grp == "Control"]); r$P_delta_HvM <- mwu_p(d[grp == "HIIT"], d[grp == "MICT"])
    as.data.frame(r, stringsAsFactors = FALSE)
  })
  T1 <- do.call(rbind, rows)
  for (cn in grep("^P", colnames(T1), value = TRUE)) T1[[paste0("q", substring(cn, 2))]] <- bh(T1[[cn]])
  T1
}
DA <- do.call(rbind, lapply(c("Family", "Genus", "Species", "ASV"), da_table)); rownames(DA) <- NULL
write_table(DA, "04_differential_abundance_all_levels"); saveRDS(DA, file.path(OUT_DIR, "_taxa.rds"))
for (lv in c("Genus", "Species")) { x <- DA[DA$level == lv, ]
  say("%s: %d features; exercise vs control P < 0.05: %d, q < 0.05: %d", lv, nrow(x), sum(x$P_Ex_vs_C < 0.05), sum(x$q_Ex_vs_C < 0.05)) }
say("08_taxa_da.R finished")
