#==============================================================================#
#  06_lefse.R  -  LEfSe-style discriminant analysis on robust CLR values (Figure 2E)
#  (R counterpart of p18_lefse.py; week-12 design)
#
#  The recipe follows LEfSe (Segata et al. 2011) with robust CLR values as input:
#    1. features   taxa present in >= 20% of all samples and in >= 25% of the samples compared
#    2. screening  Mann-Whitney U test between the two arms at week 12, zeros ranked lowest; keep P < 0.05
#    3. effect     linear discriminant analysis on the retained taxa jointly (Ledoit-Wolf shrinkage of the
#                  within-class covariance), on 30 subsamples of 2/3 of each arm. Per taxon the score is
#                  (|difference of arm means| + |unit LDA coefficient x separation of the arms|) / 2,
#                  averaged over the subsamples. Zeros are filled by rank-3 matrix completion for this step.
#    4. direction  arm with the higher mean
#  Robust CLR is computed from the rarefied table so that presence or absence does not follow depth.
#  Comparisons: Control vs MICT, Control vs HIIT (Fig. 2E) and MICT vs HIIT.
#
#  The subsamples of step 3 are random. With USE_PYTHON_DRAWS = TRUE (default) the 30 subsamples drawn
#  by the Python pipeline are read from reference_python/, which reproduces the scores of the paper.
#  Set USE_PYTHON_DRAWS <- FALSE to draw them in R; scores then change by up to about 0.15 units,
#  and taxa close to the display threshold of 0.5 can enter or leave the figure.
#
#  Output: 18_lefse_rclr.tsv, _lefse.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage2.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); subj <- D$subj; tax <- D$tax
ids <- rownames(subj); grp <- subj$Group; names(grp) <- ids
ALPHA <- 0.05; MIN_PREV <- 0.25; MIN_EFFECT <- 0.5; N_BOOT <- 30; FRACT <- 2 / 3; RANK <- 3; PREV_CUT <- 0.20
LEVELS_RUN <- c("Genus", "Species"); COMPARISONS <- list(c("Control", "MICT"), c("Control", "HIIT"), c("MICT", "HIIT"))
if (!exists("USE_PYTHON_DRAWS")) USE_PYTHON_DRAWS <- TRUE
.bf <- file.path(REF_DIR, "_lefse_bootstrap_rows_seed1.tsv")
BOOT <- if (isTRUE(USE_PYTHON_DRAWS) && file.exists(.bf)) read_tsv(.bf) else NULL
say("LDA subsamples: %s", if (is.null(BOOT)) "drawn in R (set.seed 1)" else "read from reference_python (the draws used in the paper)")

## ---- robust CLR from the rarefied table, and its completed version ----------
rclr_of <- function(counts, prev = PREV_CUT) {
  keep <- rowMeans(counts > 0) >= prev; X <- t(counts[keep, , drop = FALSE]); L <- log(X); L[X == 0] <- NA
  L - rowMeans(L, na.rm = TRUE)
}
# fill the missing (zero-count) entries by iterative rank-k SVD
complete <- function(R, rank = RANK, n_iter = 200, tol = 1e-6) {
  M <- is.na(R); Fm <- R; cm <- colMeans(R, na.rm = TRUE); Fm[M] <- cm[col(R)[M]]
  for (it in seq_len(n_iter)) {
    sv <- svd(Fm); k <- seq_len(rank)
    low <- sv$u[, k, drop = FALSE] %*% (sv$d[k] * t(sv$v[, k, drop = FALSE]))
    new <- Fm; new[M] <- low[M]; d <- if (any(M)) max(abs(new - Fm)[M]) else 0; Fm <- new
    if (d < tol) break
  }
  Fm
}
RC <- lapply(setNames(LEVELS_RUN, LEVELS_RUN), function(lv) rclr_of(D$rare[[lv]]))
RCF <- lapply(RC, complete)

## ---- statistics -------------------------------------------------------------
mwu_censored <- function(a, b) { lo <- min(c(a, b), na.rm = TRUE) - 1; a[is.na(a)] <- lo; b[is.na(b)] <- lo; mwu_p(a, b) }
# Ledoit-Wolf shrunk covariance of one class (computed on standardized columns, then rescaled),
# as in scikit-learn's LinearDiscriminantAnalysis(solver = "lsqr", shrinkage = "auto")
lw_cov <- function(X) {
  n <- nrow(X); p <- ncol(X); mu0 <- colMeans(X); sc <- sqrt(colMeans(sweep(X, 2, mu0)^2)); sc[sc == 0] <- 1
  Z <- sweep(sweep(X, 2, mu0), 2, sc, "/"); Z2 <- Z^2; tr <- colSums(Z2) / n; mu <- sum(tr) / p
  beta_ <- sum(crossprod(Z2)); delta_ <- sum(crossprod(Z)^2) / n^2
  beta <- (beta_ / n - delta_) / (p * n); delta <- (delta_ - 2 * mu * sum(tr) + p * mu^2) / p
  beta <- min(beta, delta); sh <- if (beta == 0) 0 else beta / delta
  S <- (1 - sh) * crossprod(Z) / n; diag(S) <- diag(S) + sh * mu
  S * outer(sc, sc)
}
lda_direction <- function(X, y) {
  X0 <- X[y == 0, , drop = FALSE]; X1 <- X[y == 1, , drop = FALSE]
  S <- nrow(X0) / nrow(X) * lw_cov(X0) + nrow(X1) / nrow(X) * lw_cov(X1)
  as.numeric(solve(S, colMeans(X1) - colMeans(X0)))
}
lefse_scores <- function(X, y, seed = 1) {
  i0 <- which(y == 0); i1 <- which(y == 1); acc <- numeric(ncol(X)); nb <- 0
  draws <- if (!is.null(BOOT)) BOOT[BOOT$n_1 == length(i0) & BOOT$n_2 == length(i1), ] else NULL
  if (!is.null(draws) && nrow(draws) != N_BOOT) draws <- NULL
  if (is.null(draws)) set.seed(seed)
  for (b in seq_len(N_BOOT)) {
    s <- if (!is.null(draws)) as.integer(strsplit(draws$rows[b], ",")[[1]]) else
      c(sample(i0, max(2, round(length(i0) * FRACT))), sample(i1, max(2, round(length(i1) * FRACT))))
    Xs <- X[s, , drop = FALSE]; ys <- y[s]
    w <- if (ncol(X) == 1) 1 else tryCatch(lda_direction(Xs, ys), error = function(e) NULL)
    if (is.null(w)) next
    wu <- w / (sqrt(sum(w^2)) + 1e-12); ld <- as.numeric(Xs %*% wu)
    eff <- abs(mean(ld[ys == 0]) - mean(ld[ys == 1]))
    gm <- abs(colMeans(Xs[ys == 0, , drop = FALSE]) - colMeans(Xs[ys == 1, , drop = FALSE]))
    acc <- acc + (gm + abs(wu * eff)) / 2; nb <- nb + 1
  }
  acc / max(nb, 1)
}
lefse <- function(lv, g1, g2) {
  s1 <- ids[grp == g1]; s2 <- ids[grp == g2]; rows <- paste0("A", c(s1, s2))
  raw <- RC[[lv]][rows, , drop = FALSE]; full <- RCF[[lv]][rows, , drop = FALSE]; y <- c(rep(0, length(s1)), rep(1, length(s2)))
  prev <- colMeans(!is.na(raw)); feats <- colnames(raw)[prev >= MIN_PREV]
  P <- vapply(feats, function(f) mwu_censored(raw[y == 0, f], raw[y == 1, f]), 1); q <- bh(P)
  sig <- feats[P < ALPHA]; if (!length(sig)) return(NULL)
  score <- lefse_scores(full[, sig, drop = FALSE], y)
  m1 <- colMeans(full[y == 0, sig, drop = FALSE]); m2 <- colMeans(full[y == 1, sig, drop = FALSE])
  T <- data.frame(level = lv, design = "week12", comparison = paste(g1, "vs", g2), feature = sig, n_1 = length(s1), n_2 = length(s2),
                  prevalence = unname(prev[sig]), mean_rclr_1 = unname(m1), mean_rclr_2 = unname(m2), diff_2_minus_1 = unname(m2 - m1),
                  P_MWU = unname(P[sig]), q_BH = unname(q[sig]), LDA_score_rclr = score, enriched_in = ifelse(m2 - m1 > 0, g2, g1),
                  stringsAsFactors = FALSE)
  T[order(-T$LDA_score_rclr), ]
}
LE <- do.call(rbind, unlist(lapply(LEVELS_RUN, function(lv) lapply(COMPARISONS, function(cp) lefse(lv, cp[1], cp[2]))), recursive = FALSE))
rownames(LE) <- NULL
# number of ASVs behind each taxon and the share of its most abundant ASV. "Unclassified ..." labels pool
# every unnamed ASV of a genus or family, so they are kept in the table but not drawn (shown = False).
asv_share <- function(lv, f) { a <- rownames(tax)[tax[[paste0(lv, "_label")]] == f]; tot <- rowSums(D$asv[a, , drop = FALSE])
  c(length(a), if (sum(tot) > 0) max(tot) / sum(tot) else NA_real_) }
sh <- t(mapply(asv_share, LE$level, LE$feature)); LE$n_ASV <- sh[, 1]; LE$top_ASV_share <- sh[, 2]
LE$shown <- ifelse(!startsWith(LE$feature, "Unclassified "), "True", "False")
write_table(LE, "18_lefse_rclr")
GENUS_OF <- tapply(tax$Genus_label, tax$Species_label, function(x) { u <- unique(x); u[which.max(tabulate(match(x, u)))] })
saveRDS(list(LE = LE, GENUS_OF = GENUS_OF, MIN_EFFECT = MIN_EFFECT), file.path(OUT_DIR, "_lefse.rds"))
print(table(LE$level, LE$comparison))
say("06_lefse.R finished")
