#==============================================================================#
#  11_cluster_scores.R  -  what the clusters contain and how their abundance changed
#  (R counterpart of the table parts of p25_signatures.py and p20_clusters.py; Fig. 3B and 3C)
#
#  A. Literature-defined taxon sets (annotation/literature_taxon_sets.tsv; genus lists) among the
#     member species of every cluster: number of species, share of the cluster, and their summed
#     mean relative abundance.
#  B. Cluster scores per sample, seven definitions; the paper uses the mean robust CLR of the members.
#     Tests: paired Wilcoxon per arm, baseline-adjusted ANCOVA contrasts, and week-12 comparisons
#     without adjustment (Kruskal-Wallis, Mann-Whitney). The P values printed in Fig. 3C are the
#     pairwise Mann-Whitney tests at week 12.
#  Output: 25_signature_cluster_membership.tsv, 20_cluster_tests.tsv, 20_cluster_week12_pairwise.tsv, _cluster_scores.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage3.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); CLU <- readRDS(file.path(OUT_DIR, "_clusters.rds"))
subj <- D$subj; ids <- rownames(subj); grp <- subj$Group; names(grp) <- ids; sB <- paste0("B", ids); sA <- paste0("A", ids)
ARMS <- c(GROUPS, "Exercise"); arm_mask <- function(g) if (g == "Exercise") grp != "Control" else grp == g
CLS <- sort(setdiff(unique(CLU$labels), "unassigned")); MEM <- lapply(setNames(CLS, CLS), function(cc) names(CLU$labels)[CLU$labels == cc])

## ---- A. literature sets among the cluster members ---------------------------
sets <- read_tsv(file.path(R_DIR, "annotation", "literature_taxon_sets.tsv")); relS <- D$rel[["Species"]]
ROWS <- data.frame(index = c("But_Prop", "But_Prop", "CM_risk", "CM_risk", "ET_B"), side = c("butyrate", "propionate", "protective", "risk", "bacteroides"),
                   row = c("Butyrate producers", "Propionate producers", "Cardiometabolic-protective", "Cardiometabolic-risk",
                           "Bacteroides-enterotype species (Bacteroides s.l.)"), stringsAsFactors = FALSE)
MB <- do.call(rbind, lapply(seq_len(nrow(ROWS)), function(i) do.call(rbind, lapply(CLS, function(cc) {
  gl <- sets$genus[sets$index == ROWS$index[i] & sets$side == ROWS$side[i]]; hits <- MEM[[cc]][CLU$genus_of[MEM[[cc]]] %in% gl]
  data.frame(row = ROWS$row[i], cluster = cc, n_species = length(hits), n_cluster = length(MEM[[cc]]), share = length(hits) / length(MEM[[cc]]),
             mean_aggregate_rel_pct = if (length(hits)) 100 * mean(rowSums(relS[, intersect(hits, colnames(relS)), drop = FALSE])) else 0, stringsAsFactors = FALSE) }))))
write_table(MB, "25_signature_cluster_membership")

## ---- B. cluster scores -------------------------------------------------------
C <- D$clr[["Species"]]; RC <- D$rclr[["Species"]]
mu <- colMeans(C[sB, ]); sdv <- apply(C[sB, ], 2, stats::sd); Z <- sweep(sweep(C, 2, mu), 2, sdv, "/")
SC <- list()
for (cc in CLS) { mem <- MEM[[cc]]; inrel <- intersect(mem, colnames(relS))
  mrc <- rowMeans(RC[, mem, drop = FALSE], na.rm = TRUE); mrc[is.nan(mrc)] <- 0
  Xc <- sweep(C[, mem], 2, colMeans(C[, mem])); sv <- svd(Xc); pc <- sv$u[, 1] * sv$d[1]; pc <- pc * sign(stats::cor(pc, rowMeans(C[, mem])))
  SC[[cc]] <- data.frame(mean_clr = rowMeans(C[, mem]), z_comp = rowMeans(Z[, mem]), log_sum_rel = log10(100 * rowSums(relS[rownames(C), inrel, drop = FALSE]) + 0.01),
                         median_clr = apply(C[, mem], 1, stats::median), mean_rclr = mrc, pc1 = pc / sqrt(length(mem)),
                         frac_present = rowMeans(relS[rownames(C), inrel, drop = FALSE] > 0), row.names = rownames(C))
}
SCORES <- colnames(SC[[1]])
CT <- do.call(rbind, lapply(SCORES, function(sc) do.call(rbind, lapply(CLS, function(cc) {
  b <- SC[[cc]][sB, sc]; a <- SC[[cc]][sA, sc]; sd0 <- stats::sd(b, na.rm = TRUE)
  r <- list(level = "Species", score = sc, cluster = cc, n_taxa = length(MEM[[cc]]), sd_baseline = sd0)
  for (g in ARMS) { m <- arm_mask(g); pt <- paired_test(a[m], b[m]); d <- (a - b)[m]; half <- 1.96 * stats::sd(d) / sqrt(sum(m))
    r[[paste0("d_", g)]] <- pt$mean_change; r[[paste0("dSD_", g)]] <- pt$mean_change / sd0; r[[paste0("Ppaired_", g)]] <- pt$p_wilcoxon
    r[[paste0("dSD_lo_", g)]] <- (mean(d) - half) / sd0; r[[paste0("dSD_hi_", g)]] <- (mean(d) + half) / sd0 }
  ct <- ancova_contrasts(a, b, grp)
  for (k in CONTRASTS) { r[[paste0("est_", k)]] <- ct[k, "est"]; r[[paste0("estSD_", k)]] <- ct[k, "est"] / sd0
    r[[paste0("loSD_", k)]] <- ct[k, "lo"] / sd0; r[[paste0("hiSD_", k)]] <- ct[k, "hi"] / sd0; r[[paste0("P_", k)]] <- ct[k, "P"] }
  r$P_KW_week12 <- kw_p(a, grp); r$P_MW_week12_Ex_vs_C <- mwu_p(a[grp != "Control"], a[grp == "Control"])
  as.data.frame(r, stringsAsFactors = FALSE) }))))
write_table(CT, "20_cluster_tests")
MAIN_SCORE <- "mean_rclr"
PW <- do.call(rbind, lapply(CLS, function(cc) { a <- SC[[cc]][sA, MAIN_SCORE]
  data.frame(cluster = cc, comparison = c("MICT vs Control", "HIIT vs MICT", "HIIT vs Control"),
             P_MWU = c(mwu_p(a[grp == "MICT"], a[grp == "Control"]), mwu_p(a[grp == "HIIT"], a[grp == "MICT"]), mwu_p(a[grp == "HIIT"], a[grp == "Control"]))) }))
write_table(PW, "20_cluster_week12_pairwise")
x <- CT[CT$score == MAIN_SCORE, ]
print(data.frame(cluster = x$cluster, n = x$n_taxa, MICT_vs_C_SD = round(x$estSD_MICT_vs_C, 2), P = signif(x$P_MICT_vs_C, 2),
                 HIIT_vs_C_SD = round(x$estSD_HIIT_vs_C, 2), P.1 = signif(x$P_HIIT_vs_C, 2)))
saveRDS(list(MEM = MEM, MB = MB, SC = SC, CT = CT, PW = PW, MAIN_SCORE = MAIN_SCORE), file.path(OUT_DIR, "_cluster_scores.rds"))
say("11_cluster_scores.R finished")
