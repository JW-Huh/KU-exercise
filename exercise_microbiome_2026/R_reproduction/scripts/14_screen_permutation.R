#==============================================================================#
#  14_screen_permutation.R  -  is the agreement more than two parallel responses to exercise?
#  (R counterpart of the table part of p49_cw_permutation.py)
#
#  Exercise moved some variables in most women. Two such variables agree in direction even when
#  they are unrelated. To separate this from coupling within a woman, the clinical change vector is
#  shuffled among the women of the same arm (MICT within MICT, HIIT within HIIT). Every variable
#  keeps its own response to exercise but loses its pairing with the taxon.
#    E0       mean C_w of the shuffled data = agreement produced by the two responses alone
#    P_perm   two-sided permutation P of the observed C_w (9,999 shuffles; 99,999 when P < 0.02)
#  P_perm is not assessable when fewer than three women move against the majority on either axis.
#  The smallest possible P_perm is 2 / 100,000 = 0.00002 (no shuffle as extreme as the observation).
#
#  Shuffles are random, so E0 and P_perm agree with the Python table only approximately.
#  Output: 49_cw_permutation.tsv, _screen_perm.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage4.R).")
S <- readRDS(file.path(OUT_DIR, "_screen.rds")); T41 <- S$T; DX <- S$DX; YD <- S$YD; ZX <- S$ZX; ZY <- S$ZY; ST <- S$ST; TAXA <- S$TAXA; VARS <- S$VARS
B0 <- 9999; B1 <- 99999; REFINE <- 0.02; MIN_MINOR <- 3
set.seed(49)
strat_perms <- function(st, B) {                      # n x B matrix of row indices, permuted within arm
  idx <- matrix(seq_along(st), length(st), B)
  for (s in unique(st)) { pos <- which(st == s); idx[pos, ] <- replicate(B, pos[sample.int(length(pos))]) }
  idx
}
perm_cw <- function(y, zy, B) {
  m <- is.finite(y); X <- DX[m, , drop = FALSE]; y <- y[m]; zx <- ZX[m, , drop = FALSE]; zy <- zy[m]; st <- ST[m]
  sx <- sign(X); sy <- sign(y); Wt <- sqrt(zx * zy); cw <- colSums(Wt * sx * sy) / colSums(Wt)
  A <- sx * sqrt(zx); Bm <- sqrt(zx); ynum <- sy * sqrt(zy); yden <- sqrt(zy)        # C_w = A'ynum / Bm'yden for any ordering of y
  ge <- numeric(ncol(X)); le <- ge; s1 <- ge; done <- 0
  while (done < B) {
    b <- min(20000, B - done); I <- strat_perms(st, b)
    dp <- crossprod(A, matrix(ynum[I], nrow(I))) / crossprod(Bm, matrix(yden[I], nrow(I)))      # taxa x shuffles
    ge <- ge + rowSums(dp >= cw - 1e-12, na.rm = TRUE); le <- le + rowSums(dp <= cw + 1e-12, na.rm = TRUE); s1 <- s1 + rowSums(dp, na.rm = TRUE); done <- done + b
  }
  P <- pmin(1, 2 * pmin((1 + ge) / (B + 1), (1 + le) / (B + 1)))
  xu <- colSums(sx > 0 & Wt > 0); xd <- colSums(sx < 0 & Wt > 0); yu <- sum(sy > 0 & zy > 0); yd <- sum(sy < 0 & zy > 0)
  list(cw = cw, P = P, E0 = s1 / B, assess = pmin(xu, xd) >= MIN_MINOR & min(yu, yd) >= MIN_MINOR)
}
rows <- vector("list", length(VARS))
for (j in seq_along(VARS)) {
  r <- perm_cw(YD[, j], ZY[, j], B0); fine <- r$assess & r$P < REFINE
  if (any(fine)) { r2 <- perm_cw(YD[, j], ZY[, j], B1); r$P[fine] <- r2$P[fine] }
  rows[[j]] <- data.frame(level = TAXA$level, taxon = TAXA$taxon, variable = VARS[j], C_w_check = r$cw, E0 = r$E0,
                          P_perm = ifelse(r$assess, r$P, NA_real_), perm_assessable = r$assess, stringsAsFactors = FALSE)
}
Q <- do.call(rbind, rows)
M <- merge(T41, Q, by = c("level", "taxon", "variable"), sort = FALSE)
stopifnot(max(abs(M$C_w - M$C_w_check), na.rm = TRUE) < 1e-9)
# shared response to exercise of a pair: the smaller of |mean change| / SD of change of the two variables
sh <- function(d) { d <- d[is.finite(d) & d != 0]; if (length(d) > 2) abs(mean(d)) / stats::sd(d) else 0 }
SHV <- setNames(apply(YD, 2, sh), VARS); SHT <- setNames(apply(DX, 2, sh), TAXA$taxon)
M$shared_shift <- pmin(SHV[M$variable], SHT[M$taxon]); M$P_flip <- M$P_C
a <- M$assessable == "True" & M$perm_assessable; M$q_perm <- NA_real_; M$q_perm[a] <- bh(M$P_perm[a])
M$perm_assessable <- ifelse(M$perm_assessable, "True", "False")
M <- M[, c("level", "taxon", "variable", "label", "n_used", "n_same", "A", "P_A", "C_w", "P_flip", "E0", "P_perm", "perm_assessable", "shared_shift",
           "rho_delta", "P_delta", "consensus", "assessable", "mean_rel_pct", "q_perm")]
write_table(M, "49_cw_permutation"); saveRDS(M, file.path(OUT_DIR, "_screen_perm.rds"))
k <- M[a, ]
say("%d pairs assessable for both tests; sign-flip P < 0.05: %d; of these, permutation P < 0.05: %d; smallest q_perm = %.3f (%d pairs with q < 0.05)",
    nrow(k), sum(k$P_flip < 0.05), sum(k$P_flip < 0.05 & k$P_perm < 0.05), min(k$q_perm), sum(k$q_perm < 0.05))
print(utils::head(k[order(k$P_perm), c("taxon", "variable", "C_w", "E0", "P_perm", "q_perm")], 5), row.names = FALSE)
say("14_screen_permutation.R finished")
