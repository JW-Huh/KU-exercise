#==============================================================================#
#  10_cochange.R  -  do species that co-occur also change together within women?
#  (R counterpart of the table part of p24_cochange.py; Fig. 3A upper triangle)
#
#  Co-change of two species = Spearman correlation of their 12-week CLR changes across the 43 women.
#  Mean co-change within and between the co-abundance clusters is compared with 5,000 permutations
#  of the cluster labels (two-sided). The block means are also given per arm.
#  Output: 24_cochange_pairs.tsv, 24_cochange_block_tests.tsv, _cochange.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage3.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); CLU <- readRDS(file.path(OUT_DIR, "_clusters.rds"))
ids <- rownames(D$subj); grp <- D$subj$Group; NPERM <- 5000
taxa <- CLU$taxa; lab <- unname(CLU$labels[taxa]); CLS <- sort(setdiff(unique(lab), "unassigned"))
X <- D$clr[["Species"]]; dX <- X[paste0("A", ids), taxa] - X[paste0("B", ids), taxa]; rownames(dX) <- ids
Rch <- stats::cor(dX, method = "spearman")
PAIRS <- do.call(rbind, lapply(seq_along(CLS), function(i) data.frame(a = CLS[i], b = CLS[i:length(CLS)], stringsAsFactors = FALSE)))
block_means <- function(R, lab) {
  vapply(seq_len(nrow(PAIRS)), function(k) {
    ia <- which(lab == PAIRS$a[k]); ib <- which(lab == PAIRS$b[k]); S <- R[ia, ib, drop = FALSE]
    if (PAIRS$a[k] == PAIRS$b[k]) mean(S[upper.tri(S)]) else mean(S) }, 1)
}
obs <- block_means(Rch, lab)
set.seed(11); null <- t(vapply(seq_len(NPERM), function(i) block_means(Rch, sample(lab)), obs))
BT <- data.frame(block = paste(PAIRS$a, PAIRS$b, sep = "\u2013"), within = ifelse(PAIRS$a == PAIRS$b, "True", "False"), rho = obs,
                 null_lo = apply(null, 2, stats::quantile, 0.025), null_med = apply(null, 2, stats::median), null_hi = apply(null, 2, stats::quantile, 0.975),
                 P = vapply(seq_along(obs), function(k) min(1, 2 * min((sum(null[, k] >= obs[k]) + 1) / (NPERM + 1), (sum(null[, k] <= obs[k]) + 1) / (NPERM + 1))), 1),
                 stringsAsFactors = FALSE)
for (g in c(GROUPS, "Exercise")) { m <- if (g == "Exercise") grp != "Control" else grp == g
  BT[[paste0("rho_", g)]] <- block_means(stats::cor(dX[m, ], method = "spearman"), lab) }
write_table(BT, "24_cochange_block_tests"); print(data.frame(block = BT$block, rho = round(BT$rho, 3), P = signif(BT$P, 2)))
iu <- which(upper.tri(Rch), arr.ind = TRUE)
PR <- data.frame(taxon1 = taxa[iu[, 1]], taxon2 = taxa[iu[, 2]], cl1 = lab[iu[, 1]], cl2 = lab[iu[, 2]],
                 r_cooccurrence = CLU$R[taxa, taxa][iu], rho_cochange = Rch[iu], stringsAsFactors = FALSE)
PR$same_cluster <- ifelse(PR$cl1 == PR$cl2, "True", "False")
write_table(PR, "24_cochange_pairs")
ct <- stats::cor.test(PR$r_cooccurrence, PR$rho_cochange, method = "spearman", exact = FALSE)
say("co-occurrence vs co-change across %d species pairs: Spearman rho = %.3f", nrow(PR), unname(ct$estimate))
saveRDS(list(Rch = Rch, BT = BT, PR = PR, dX = dX), file.path(OUT_DIR, "_cochange.rds"))
say("10_cochange.R finished")
