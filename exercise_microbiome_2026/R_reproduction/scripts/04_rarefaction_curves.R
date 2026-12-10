#==============================================================================#
#  04_rarefaction_curves.R  -  rarefaction curves (Figure 2A)
#  (R counterpart of p14_rarefaction.py)
#
#  Each sample is subsampled without replacement at increasing depths. Observed ASVs and the
#  Shannon index are averaged over N_REP draws. The curves in Fig. 2A are group means (+/- SE).
#  The draws are random, so these values agree with the Python table only approximately.
#  Output: 14_rarefaction_curves.tsv, _rarefaction.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage2.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); asv <- D$asv; sm <- D$sm
DEPTHS <- c(500, 1000, 2000, 4000, 7000, 10000, 14000, 18000, 21770, 26000, 30000, 36000, 42000, 50000)
N_REP <- 5
set.seed(1); rows <- list(); nf <- nrow(asv)
for (s in colnames(asv)) {
  col <- asv[, s]; tot <- sum(col); pool <- rep.int(seq_len(nf), col)
  for (d in DEPTHS[DEPTHS <= tot]) {
    obs <- numeric(N_REP); sh <- numeric(N_REP)
    for (i in seq_len(N_REP)) {
      cnt <- tabulate(sample(pool, d, replace = FALSE), nbins = nf); p <- cnt[cnt > 0] / d
      obs[i] <- sum(cnt > 0); sh[i] <- -sum(p * log(p))
    }
    rows[[length(rows) + 1]] <- data.frame(sample = s, depth = d, observed = mean(obs), shannon = mean(sh))
  }
}
RC <- do.call(rbind, rows)
RC <- cbind(RC, sm[RC$sample, c("SubjectID", "Time", "Group")]); rownames(RC) <- NULL
write_table(RC, "14_rarefaction_curves"); saveRDS(RC, file.path(OUT_DIR, "_rarefaction.rds"))
say("04_rarefaction_curves.R finished: %d sample x depth rows", nrow(RC))
