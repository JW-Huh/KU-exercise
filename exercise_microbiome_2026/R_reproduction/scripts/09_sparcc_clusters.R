#==============================================================================#
#  09_sparcc_clusters.R  -  co-occurrence (SparCC) and co-abundance clusters of prevalent species
#  (R counterpart of the SparCC part of p05_networks.py and the clustering part of p16_networks2.py;
#   Fig. 3A lower triangle, Supplementary Fig. S1, Supplementary Table S5)
#
#  Steps
#    A. prevalent species: present in >= 50% of the 86 samples and mean relative abundance >= 0.1%
#    B. SparCC correlation (Friedman & Alm 2012): 20 Dirichlet draws of the composition of every
#       sample, iterative exclusion of the 10 strongest pairs (|r| >= 0.1), median over the draws
#    C. Ward clustering on the distance sqrt(2 (1 - r)); number of clusters K = 3..8 chosen by the
#       mean silhouette width (minus 0.02 for each cluster with fewer than four species);
#       clusters are numbered C1, C2, ... in dendrogram leaf order
#    D. the same clustering on Spearman and covariate-adjusted Spearman correlations of CLR values
#       (sensitivity; adjusted for age, BMI and fasting glucose)
#
#  The Dirichlet draws of step B are random. With USE_PYTHON_SPARCC = TRUE (default) the SparCC matrix of the
#  paper is read from reference_python/ and used for everything downstream; the matrix computed here in R
#  is written next to it and its agreement is printed. Set USE_PYTHON_SPARCC <- FALSE to use the R matrix.
#
#  Output: 16_corr_sparcc_Species.tsv (the matrix used), 16_corr_sparcc_Species_Rdraws.tsv,
#          16_dendrogram_clusters_Species.tsv, _clusters.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage3.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); subj <- D$subj; sm <- D$sm; tax <- D$tax
LEVEL <- "Species"; PREV_NET <- 0.5; ABUND_NET <- 0.001
N_DIR <- 20; X_ITER <- 10; TH <- 0.1; MIN_CLUSTER <- 4; K_RANGE <- 3:8
if (!exists("USE_PYTHON_SPARCC")) USE_PYTHON_SPARCC <- TRUE

## ---- A. prevalent species ---------------------------------------------------
cnt <- D$counts[[LEVEL]]; relc <- sweep(cnt, 2, colSums(cnt), "/")
taxa <- rownames(cnt)[rowMeans(cnt > 0) >= PREV_NET & rowMeans(relc) >= ABUND_NET]
say("%d prevalent species", length(taxa))

## ---- B. SparCC --------------------------------------------------------------
basis_corr <- function(Fr, excluded) {             # Fr: samples x taxa fractions; excluded: logical taxa x taxa
  L <- log(Fr); Dn <- ncol(L); S <- stats::cov(L); v <- diag(S)
  Tm <- outer(v, v, "+") - 2 * S                   # variation matrix: var(log x_i - log x_j)
  Te <- Tm; Te[excluded] <- 0; n_ex <- rowSums(excluded)
  M <- matrix(1, Dn, Dn); M[excluded] <- 0; diag(M) <- Dn - 1 - n_ex
  w2 <- pmax(solve(M, rowSums(Te)), 1e-12); w <- sqrt(w2)      # basis variances
  R <- (outer(w2, w2, "+") - Tm) / (2 * outer(w, w)); diag(R) <- 1
  pmin(pmax(R, -1), 1)
}
sparcc_once <- function(Fr) {
  Dn <- ncol(Fr); excluded <- matrix(FALSE, Dn, Dn); R <- basis_corr(Fr, excluded)
  for (it in seq_len(X_ITER)) {
    A <- abs(R); diag(A) <- 0; A[excluded] <- 0; k <- which.max(A)
    if (A[k] < TH) break
    ij <- arrayInd(k, dim(A)); excluded[ij[1], ij[2]] <- TRUE; excluded[ij[2], ij[1]] <- TRUE
    if (max(rowSums(excluded)) >= Dn - 3) break
    R <- basis_corr(Fr, excluded)
  }
  R
}
sparcc <- function(X, seed = 1) {                  # X: samples x taxa counts
  set.seed(seed); Rs <- array(NA_real_, c(ncol(X), ncol(X), N_DIR))
  for (k in seq_len(N_DIR)) {
    G <- matrix(stats::rgamma(length(X), shape = X + 1), nrow(X))      # Dirichlet(x + 1) = normalised gamma draws
    Rs[, , k] <- sparcc_once(G / rowSums(G))
  }
  R <- apply(Rs, c(1, 2), stats::median); dimnames(R) <- list(colnames(X), colnames(X)); R
}
R_own <- sparcc(t(cnt[taxa, ]))
write_table(cbind(taxon = rownames(R_own), as.data.frame(R_own, check.names = FALSE)), "16_corr_sparcc_Species_Rdraws")
.pf <- file.path(REF_DIR, "16_corr_sparcc_Species.tsv")
if (isTRUE(USE_PYTHON_SPARCC) && file.exists(.pf)) {
  Rp <- as.matrix(read_tsv(.pf, row_names = TRUE)); stopifnot(setequal(rownames(Rp), taxa)); Rp <- Rp[taxa, taxa]
  ut <- upper.tri(Rp)
  say("SparCC: matrix of the paper is used. Agreement of the R draws with it: r = %.4f, largest difference %.3f, mean absolute difference %.4f",
      stats::cor(Rp[ut], R_own[ut]), max(abs(Rp[ut] - R_own[ut])), mean(abs(Rp[ut] - R_own[ut])))
  Rco <- Rp
} else { Rco <- R_own; say("SparCC: the matrix computed in R is used") }
write_table(cbind(taxon = rownames(Rco), as.data.frame(Rco, check.names = FALSE)), "16_corr_sparcc_Species")

## ---- C. clustering ----------------------------------------------------------
# leaf order as drawn by scipy (the child that was formed earlier is placed first)
leaf_order <- function(hc) {
  n <- length(hc$order)
  walk <- function(i) { ch <- hc$merge[i, ]; idx <- ifelse(ch < 0, -ch - 1, n + ch - 1); ch <- ch[order(idx)]
    unlist(lapply(ch, function(cc) if (cc < 0) -cc else walk(cc))) }
  walk(n - 1)
}
mean_silhouette <- function(Dm, lab) {
  s <- vapply(seq_along(lab), function(i) {
    own <- lab == lab[i]; if (sum(own) == 1) return(0)
    a <- sum(Dm[i, own]) / (sum(own) - 1); b <- min(vapply(setdiff(unique(lab), lab[i]), function(cc) mean(Dm[i, lab == cc]), 1))
    (b - a) / max(a, b) }, 1)
  mean(s)
}
cluster_taxa <- function(R) {
  Dm <- sqrt(pmax(2 * (1 - R), 0)); diag(Dm) <- 0; hc <- stats::hclust(stats::as.dist(Dm), method = "ward.D2"); best <- NULL
  for (k in K_RANGE) {
    lab <- stats::cutree(hc, k); sizes <- table(lab); ok <- sum(sizes >= MIN_CLUSTER); if (ok < 2) next
    s <- mean_silhouette(Dm, lab) - 0.02 * (length(sizes) - ok)
    if (is.null(best) || s > best$s + 1e-9) best <- list(s = s, k = k, lab = lab)
  }
  lab <- best$lab; sizes <- table(lab); keep <- as.integer(names(sizes)[sizes >= MIN_CLUSTER]); lo <- leaf_order(hc)
  first <- vapply(keep, function(cc) min(which(lab[lo] == cc)), 1); ord <- keep[order(first)]
  cl <- ifelse(lab %in% keep, paste0("C", match(lab, ord)), "unassigned"); names(cl) <- rownames(R)
  list(labels = cl, k = best$k, silhouette = best$s, hc = hc, leaf_order = rownames(R)[lo])
}
CL <- cluster_taxa(Rco)
say("clusters: K = %d (silhouette %.3f): %s", CL$k, CL$silhouette, paste(names(table(CL$labels)), table(CL$labels), sep = " = ", collapse = ", "))

## ---- D. sensitivity: Spearman and covariate-adjusted Spearman on CLR ---------
C <- D$clr[[LEVEL]][, taxa]
R_sp <- stats::cor(C, method = "spearman")
cov_m <- cbind(1, Age = subj[sm[rownames(C), "SubjectID"], "Age"],
               BMI = ifelse(sm[rownames(C), "Time"] == "Before", D$before[sm[rownames(C), "SubjectID"], "BMI"], D$after[sm[rownames(C), "SubjectID"], "BMI"]),
               Glucose = ifelse(sm[rownames(C), "Time"] == "Before", D$before[sm[rownames(C), "SubjectID"], "Glucose"], D$after[sm[rownames(C), "SubjectID"], "Glucose"]))
R_pa <- stats::cor(stats::lm.fit(cov_m, C)$residuals, method = "spearman")

## ---- annotation and table ---------------------------------------------------
most_common <- function(x) { x <- x[!is.na(x)]; u <- sort(unique(x)); u[which.max(tabulate(match(x, u)))] }
scfa <- read_tsv(file.path(R_DIR, "annotation", "scfa_producers.tsv"))
genus_of <- vapply(taxa, function(t) sub("^Unclassified ", "", most_common(tax$Genus_label[tax$Species_label == t])), "")
TAB <- data.frame(taxon = taxa, cluster_dendrogram = unname(CL$labels[taxa]),
                  phylum = vapply(taxa, function(t) most_common(tax$Phylum[tax$Species_label == t]), ""),
                  family = vapply(taxa, function(t) most_common(tax$Family_label[tax$Species_label == t]), ""),
                  scfa = ifelse(is.na(scfa$scfa[match(genus_of, scfa$genus)]), NA, scfa$scfa[match(genus_of, scfa$genus)]),
                  cluster_spearman = unname(cluster_taxa(R_sp)$labels[taxa]), cluster_partial = unname(cluster_taxa(R_pa)$labels[taxa]),
                  stringsAsFactors = FALSE)
write_table(TAB, "16_dendrogram_clusters_Species")
saveRDS(list(taxa = taxa, R = Rco, R_own = R_own, labels = CL$labels, leaf_order = CL$leaf_order, k = CL$k, silhouette = CL$silhouette,
             table = TAB, genus_of = genus_of), file.path(OUT_DIR, "_clusters.rds"))
say("09_sparcc_clusters.R finished")
