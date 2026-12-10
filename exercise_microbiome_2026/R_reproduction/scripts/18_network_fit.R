#==============================================================================#
#  18_network_fit.R  -  conditional-dependence network of changes (SPIEC-EASI, MB + StARS)
#  (R counterpart of p74_network_levels.py and the model part of p42_spieceasi_leiden.py; Fig. 5)
#
#  Nodes: the 71 prevalent species of Fig. 3 plus the species of the 30 key pairs of Fig. 4A (75 species)
#  and the 39 clinical variables. One value per woman and node: the 12-week change. Every column is
#  winsorised at +/- 3 robust SD and standardised within the group that is fitted.
#
#  SPIEC-EASI with neighbourhood selection (Meinshausen-Buhlmann): each node is regressed on all
#  other nodes with a lasso penalty along a path of 50 penalties; two nodes are linked when either
#  regression selects the other. An edge therefore means that two changes stay associated after
#  all other changes are taken into account.
#  StARS: the model is refitted on 50 random subsamples of 80% of the women. theta of an edge = share
#  of subsamples in which it is selected. The penalty is the weakest one whose mean edge
#  instability 2 theta (1 - theta) stays below 0.05. Edges with theta >= 0.47 are kept (next script).
#  The sign of an edge is its sign in the subsample fits in which it is selected (subsamples with a positive
#  minus subsamples with a negative symmetrised coefficient). The coefficient of the fit to all women gives the
#  strength of an edge only; it is exactly zero for some edges that are selected in about half of the subsamples.
#  Exercisers (n = 28) and controls (n = 15) are fitted separately, each with its own penalty.
#
#  The subsamples are random. With USE_PYTHON_NETWORK = TRUE (default) the theta, coefficient and sign matrices of
#  the paper are read from reference_python/ and used downstream; the matrices fitted here in R (glmnet) are
#  saved next to them and their agreement is printed. Set USE_PYTHON_NETWORK <- FALSE to use the R fit.
#
#  Output: 74_node_set_species.tsv, _network.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage5.R).")
if (!requireNamespace("glmnet", quietly = TRUE)) stop("Package 'glmnet' is needed for this stage: install.packages('glmnet')")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); CLU <- readRDS(file.path(OUT_DIR, "_clusters.rds")); SCR <- readRDS(file.path(OUT_DIR, "_screen.rds")); CAR <- readRDS(file.path(OUT_DIR, "_carriers.rds"))
subj <- D$subj; ids <- rownames(subj)
N_LAMBDA <- 50; LAMBDA_MIN_RATIO <- 0.01; N_SUB <- 50; STARS_THRESH <- 0.05
if (!exists("USE_PYTHON_NETWORK")) USE_PYTHON_NETWORK <- TRUE

## ---- node set --------------------------------------------------------------------
U <- CAR$U[CAR$U$key <= 30, ]; U <- U[!duplicated(U$taxon), ]
TAXA <- CLU$taxa; NODE <- data.frame(node = TAXA, level = "Species", source = "Fig. 3 co-abundance set", stringsAsFactors = FALSE)
for (i in which(U$level == "Species")) if (!(U$taxon[i] %in% TAXA)) { TAXA <- c(TAXA, U$taxon[i])
  NODE <- rbind(NODE, data.frame(node = U$taxon[i], level = "Species", source = sprintf("Fig. 4A key %d; abundance filter waived", U$key[i]))) }
VARS <- SCR$VARS; NAMES <- c(TAXA, VARS); KIND <- c(rep("taxon", length(TAXA)), rep("clinical", length(VARS)))
write_table(NODE, "74_node_set_species"); say("nodes: %d species + %d clinical variables = %d", length(TAXA), length(VARS), length(NAMES))

## ---- changes, winsorised and standardised within the group -------------------------
delta_table <- function(g_ids) {
  C <- D$clr[["Species"]]; cnt <- D$counts[["Species"]]; sA <- paste0("A", g_ids); sB <- paste0("B", g_ids)
  X <- C[sA, TAXA] - C[sB, TAXA]; X[t(cnt[TAXA, sA] == 0 & cnt[TAXA, sB] == 0)] <- 0
  M <- cbind(X, as.matrix(D$delta[g_ids, VARS])); dimnames(M) <- list(g_ids, NAMES)
  for (j in seq_len(ncol(M))) { x <- M[, j]; x[!is.finite(x)] <- stats::median(x[is.finite(x)])
    med <- stats::median(x); mad <- 1.4826 * stats::median(abs(x - med)); if (mad > 0) x <- pmin(pmax(x, med - 3 * mad), med + 3 * mad)
    s <- stats::sd(x); M[, j] <- (x - mean(x)) / (if (s > 0) s else 1) }
  M
}

## ---- MB neighbourhood selection and StARS ------------------------------------------
lambda_path <- function(M) { S <- abs(crossprod(M) / nrow(M)); diag(S) <- 0; lmax <- max(S); exp(seq(log(lmax), log(lmax * LAMBDA_MIN_RATIO), length.out = N_LAMBDA)) }
mb_path <- function(M, lambdas) {                    # B[k, j, ] = lasso coefficients of node j on all other nodes at lambdas[k]
  p <- ncol(M); B <- array(0, c(length(lambdas), p, p))
  for (j in seq_len(p)) {
    f <- glmnet::glmnet(M[, -j, drop = FALSE], M[, j], lambda = lambdas, standardize = FALSE, intercept = FALSE, thresh = 1e-10, maxit = 1e5)
    b <- as.matrix(f$beta); if (ncol(b) < length(lambdas)) b <- cbind(b, matrix(b[, ncol(b)], nrow(b), length(lambdas) - ncol(b)))
    B[, j, -j] <- t(b)
  }
  B
}
adjacency <- function(Bk) { A <- Bk != 0 | t(Bk) != 0; diag(A) <- FALSE; A }
fit_group <- function(g_ids, seed) {
  set.seed(seed); M <- delta_table(g_ids); lambdas <- lambda_path(M); n <- nrow(M); p <- ncol(M); b <- floor(0.8 * n)
  freq <- array(0, c(length(lambdas), p, p)); net <- freq          # net: subsamples with a positive minus subsamples with a negative symmetrised coefficient
  for (s in seq_len(N_SUB)) { Bs <- mb_path(M[sample.int(n, b), , drop = FALSE], lambdas)
    for (k in seq_along(lambdas)) { freq[k, , ] <- freq[k, , ] + adjacency(Bs[k, , ]); net[k, , ] <- net[k, , ] + sign(Bs[k, , ] + t(Bs[k, , ])) } }
  theta <- freq / N_SUB; ut <- upper.tri(theta[1, , ])
  inst <- vapply(seq_along(lambdas), function(k) mean(2 * theta[k, , ][ut] * (1 - theta[k, , ][ut])), 1); mono <- cummax(inst)
  ok <- which(mono <= STARS_THRESH); k_star <- if (length(ok)) max(ok) else 1
  Bk <- mb_path(M, lambdas)[k_star, , ]; th <- theta[k_star, , ]; be <- (Bk + t(Bk)) / 2; sg <- sign(net[k_star, , ]); dimnames(th) <- dimnames(be) <- dimnames(sg) <- list(NAMES, NAMES)
  list(theta = th, beta = be, sign = sg, lambda = lambdas[k_star], k_star = k_star, instability = inst, lambdas = lambdas, M = M)
}
old <- glmnet::glmnet.control(); glmnet::glmnet.control(fdev = 0, devmax = 1)      # do not stop the path early when the fit saturates (n < p)
EXI <- ids[subj$Group != "Control"]; COI <- ids[subj$Group == "Control"]
t0 <- Sys.time(); OWN <- list(exercisers = fit_group(EXI, 42), controls = fit_group(COI, 43))
glmnet::glmnet.control(fdev = old$fdev, devmax = old$devmax)
ut <- upper.tri(OWN$exercisers$theta)
for (g in names(OWN)) say("R fit, %s: lambda* = %.3f; edges with theta >= 0.47: %d; theta >= 0.5: %d", g, OWN[[g]]$lambda, sum(OWN[[g]]$theta[ut] >= 0.47), sum(OWN[[g]]$theta[ut] >= 0.5))
say("fitted in %.0f s", as.numeric(difftime(Sys.time(), t0, units = "secs")))

## ---- matrices used downstream ---------------------------------------------------------
read_mat <- function(f) { m <- as.matrix(read_tsv(file.path(REF_DIR, f), row_names = TRUE)); m[NAMES, NAMES] }
have <- all(file.exists(file.path(REF_DIR, sprintf("_net74_species_%s_%s.tsv", rep(c("theta", "beta", "sign"), 2), rep(c("exercisers", "controls"), each = 3)))))
if (isTRUE(USE_PYTHON_NETWORK) && have) {
  NET <- lapply(setNames(c("exercisers", "controls"), c("exercisers", "controls")), function(g)
    list(theta = read_mat(sprintf("_net74_species_theta_%s.tsv", g)), beta = read_mat(sprintf("_net74_species_beta_%s.tsv", g)), sign = read_mat(sprintf("_net74_species_sign_%s.tsv", g))))
  for (g in names(NET)) { a <- NET[[g]]$theta[ut] >= 0.47; b <- OWN[[g]]$theta[ut] >= 0.47
    say("%s: network of the paper is used (%d edges at theta >= 0.47). R fit: %d edges, %d shared (%d with the same sign); correlation of theta = %.3f", g, sum(a), sum(b), sum(a & b),
        sum(a & b & NET[[g]]$sign[ut] == OWN[[g]]$sign[ut]), stats::cor(NET[[g]]$theta[ut], OWN[[g]]$theta[ut])) }
} else { NET <- lapply(OWN, function(x) x[c("theta", "beta", "sign")]); say("the network fitted in R is used") }
saveRDS(list(NET = NET, OWN = OWN, NAMES = NAMES, KIND = setNames(KIND, NAMES), TAXA = TAXA, VARS = VARS, NODE = NODE), file.path(OUT_DIR, "_network.rds"))
say("18_network_fit.R finished")
