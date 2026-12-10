#==============================================================================#
#  00_setup.R  -  shared settings of the R reproduction edition
#
#  Exercise-microbiome RCT (43 women; Control 15 / MICT 15 / HIIT 13; 86 stool samples).
#  The numbers in the paper come from the Python pipeline (Analysis/06_scripts/python).
#  This R edition repeats the same analyses so that readers who work in R can follow
#  and re-run them. Every stage ends with a check script (9x_compare_*.R) that compares
#  the R tables with the Python tables in reference_python/.
#
#  What this file provides
#    1. paths (found automatically; nothing to edit)
#    2. packages
#    3. colours, fonts, plotting theme
#    4. panel export (svg + png)
#    5. statistics helpers (ANCOVA contrasts, paired test, PCoA, PERMANOVA, Gower)
#    6. table helpers (read / write)
#    7. comparison of R tables with the Python tables
#
#  This file is kept in plain ASCII; non-ASCII symbols are written as \u escapes.
#==============================================================================#

## ---- 1. paths --------------------------------------------------------------
# ROOT = the "Analysis" folder (the one that contains 04_input).
# It is found by walking up from this script or from the working directory.
.find_root <- function() {
  starts <- character(0)
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) starts <- c(starts, dirname(sub("^--file=", "", a[1])))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
    if (!is.null(of)) starts <- c(starts, dirname(of))
  }
  starts <- c(starts, getwd())
  for (s in starts) {
    d <- tryCatch(normalizePath(s, winslash = "/", mustWork = FALSE), error = function(e) s)
    for (k in 1:8) {
      if (dir.exists(file.path(d, "04_input"))) return(d)
      up <- dirname(d); if (identical(up, d)) break; d <- up
    }
  }
  stop("Cannot find the Analysis folder (the folder that contains 04_input). ",
       "Set the working directory to Analysis/R_reproduction with setwd() and try again.")
}
ROOT <- .find_root()
IN_DIR    <- file.path(ROOT, "04_input")                       # input tables (never modified)
R_DIR     <- file.path(ROOT, "R_reproduction")
SCRIPT_DIR <- file.path(R_DIR, "scripts")
OUT_DIR   <- file.path(R_DIR, "output")                        # R result tables (.tsv) and caches (.rds)
PANEL_DIR <- file.path(R_DIR, "panels")                        # R figure panels (svg + png)
LOG_DIR   <- file.path(R_DIR, "logs")
REF_DIR   <- file.path(R_DIR, "reference_python")              # Python result tables used for the checks
for (d in c(OUT_DIR, PANEL_DIR, LOG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## ---- 2. packages -----------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))
HAVE_SVGLITE <- requireNamespace("svglite", quietly = TRUE)

## ---- 3. colours, groups, theme ---------------------------------------------
GROUPS <- c("Control", "MICT", "HIIT")
COL <- c(Control = "#8C8C8C", MICT = "#E6872E", HIIT = "#6F63B5", Exercise = "#4B3F8F")
FONT <- "sans"            # Arial on Windows, Helvetica on macOS
BASE_SIZE <- 7            # pt

theme_pub <- function(base_size = BASE_SIZE) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          axis.text = element_text(colour = "black", size = base_size - 0.5),
          axis.title = element_text(size = base_size),
          plot.title = element_text(size = base_size + 1, hjust = 0.5),
          legend.text = element_text(size = base_size - 0.5), legend.title = element_text(size = base_size - 0.5),
          legend.key.size = unit(3, "mm"), legend.background = element_blank(),
          strip.background = element_blank(), plot.margin = margin(2, 2, 2, 2, "mm"))
}
theme_set(theme_pub())

## ---- 4. panel export -------------------------------------------------------
# Each panel is written as <name>.svg (editable in Illustrator) and <name>.png (preview). Sizes in mm.
save_panel <- function(p, name, width_mm, height_mm, dir = PANEL_DIR, dpi = 300) {
  if (HAVE_SVGLITE) {
    ggsave(file.path(dir, paste0(name, ".svg")), p, device = svglite::svglite,
           width = width_mm, height = height_mm, units = "mm")
  }
  ggsave(file.path(dir, paste0(name, ".png")), p, width = width_mm, height = height_mm,
         units = "mm", dpi = dpi, bg = "white")
  invisible(name)
}
fmt_p <- function(p, prefix = "P") {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, paste(prefix, "< 0.001"),
         ifelse(p < 0.01, sprintf("%s = %.3f", prefix, p), sprintf("%s = %.2f", prefix, p))))
}

## ---- 5. statistics ---------------------------------------------------------
bh <- function(p) p.adjust(p, method = "BH")           # Benjamini-Hochberg; NA values are ignored
sd1 <- function(x) stats::sd(x, na.rm = TRUE)

# Baseline-adjusted ANCOVA:  after ~ before + group.
# Three-group model gives MICT_vs_C, HIIT_vs_C and HIIT_vs_MICT; a second model with the two
# exercise arms pooled gives Ex_vs_C. Returns a data frame with est, se, lo, hi (95% CI), P.
CONTRASTS <- c("MICT_vs_C", "HIIT_vs_C", "HIIT_vs_MICT", "Ex_vs_C")
ancova_contrasts <- function(after, before, group) {
  d <- data.frame(a = as.numeric(after), b = as.numeric(before), g = factor(group, levels = GROUPS))
  d <- d[stats::complete.cases(d), ]
  d$ex <- factor(ifelse(d$g == "Control", "Control", "Exercise"), levels = c("Control", "Exercise"))
  na_out <- data.frame(contrast = CONTRASTS, est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, P = NA_real_)
  out <- tryCatch({
    m3 <- stats::lm(a ~ b + g, data = d); m2 <- stats::lm(a ~ b + ex, data = d)
    s3 <- summary(m3)$coefficients; s2 <- summary(m2)$coefficients
    t3 <- stats::qt(0.975, m3$df.residual); t2 <- stats::qt(0.975, m2$df.residual)
    V <- stats::vcov(m3); est_hm <- unname(stats::coef(m3)["gHIIT"] - stats::coef(m3)["gMICT"])
    se_hm <- sqrt(V["gHIIT", "gHIIT"] + V["gMICT", "gMICT"] - 2 * V["gHIIT", "gMICT"])
    p_hm <- 2 * stats::pt(abs(est_hm / se_hm), m3$df.residual, lower.tail = FALSE)
    est <- c(s3["gMICT", 1], s3["gHIIT", 1], est_hm, s2["exExercise", 1])
    se  <- c(s3["gMICT", 2], s3["gHIIT", 2], se_hm, s2["exExercise", 2])
    P   <- c(s3["gMICT", 4], s3["gHIIT", 4], p_hm, s2["exExercise", 4])
    tc  <- c(t3, t3, t3, t2)
    data.frame(contrast = CONTRASTS, est = est, se = se, lo = est - tc * se, hi = est + tc * se, P = P)
  }, error = function(e) na_out)
  rownames(out) <- out$contrast
  out
}

# Wilcoxon signed-rank test (two-sided). Software differs when there are tied or zero differences,
# so the rule is a setting:
#   PAIRED_RULE = "R"      (default) stats::wilcox.test(d, digits.rank = 7). In R >= 4.6.0 this is the exact
#                          conditional test also with ties and zeros. digits.rank = 7 makes differences that
#                          are equal up to floating-point error (0.4 - 0.3 vs 0.3 - 0.2) count as ties.
#                          R < 4.6.0 uses a normal approximation with ties or zeros and gives other values.
#   PAIRED_RULE = "scipy"  the rule of scipy.stats.wilcoxon (Python pipeline): zeros dropped; exact without
#                          ties and zeros; with ties or zeros, enumeration when N <= 13, otherwise the normal
#                          approximation without continuity correction.
# The two rules agree whenever there are no ties and no zeros (all CLR-based tests, most clinical variables).
if (!exists("PAIRED_RULE")) PAIRED_RULE <- "R"
signed_rank_p_R <- function(d) {
  d <- d[!is.na(d)]; if (!any(d != 0)) return(NA_real_)
  tryCatch(suppressWarnings(stats::wilcox.test(d, digits.rank = 7)$p.value), error = function(e) NA_real_)
}
signed_rank_p <- function(d) if (identical(PAIRED_RULE, "R")) signed_rank_p_R(d) else signed_rank_p_scipy(d)
signed_rank_p_scipy <- function(d) {
  d <- d[!is.na(d)]; N <- length(d); x <- d[d != 0]; n <- length(x)
  if (n == 0) return(NA_real_)
  r <- rank(abs(x)); rp <- sum(r[x > 0]); ties <- anyDuplicated(r) > 0
  if (!ties && n == N && N <= 50)
    return(min(1, 2 * min(stats::psignrank(rp - 1, n, lower.tail = FALSE), stats::psignrank(rp, n))))
  if (N <= 13) {
    s <- 0; for (ri in r) s <- c(s, s + ri)                      # rank sums of all 2^n sign assignments
    return(min(1, 2 * min(mean(s >= rp - 1e-9), mean(s <= rp + 1e-9))))
  }
  tc <- as.numeric(table(r)); se <- sqrt((n * (n + 1) * (2 * n + 1) - sum(tc^3 - tc) / 2) / 24)
  2 * stats::pnorm(-abs((rp - n * (n + 1) / 4) / se))
}
paired_test <- function(after, before) {
  d <- as.numeric(after) - as.numeric(before); d <- d[!is.na(d)]
  if (length(d) < 3 || all(d == 0)) return(list(n = length(d), mean_change = NA_real_, median_change = NA_real_, p_wilcoxon = NA_real_, dz = NA_real_))
  s <- stats::sd(d)
  list(n = length(d), mean_change = mean(d), median_change = stats::median(d), p_wilcoxon = signed_rank_p(d),
       dz = if (s > 0) mean(d) / s else NA_real_)
}
# Mann-Whitney U test (two-sided, normal approximation with tie and continuity correction), as scipy.stats.mannwhitneyu
# does for groups larger than 8.
mwu_p <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  tryCatch(suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = TRUE)$p.value), error = function(e) NA_real_)
}
kw_p <- function(x, group) {
  ok <- !is.na(x)
  tryCatch(stats::kruskal.test(x[ok], factor(group[ok], levels = GROUPS))$p.value, error = function(e) NA_real_)
}

# Gower distance for numeric variables: range-normalised Manhattan distance averaged over the
# variables that are observed in both rows.
gower <- function(X) {
  X <- as.matrix(X); rg <- apply(X, 2, function(v) max(v, na.rm = TRUE) - min(v, na.rm = TRUE)); rg[rg == 0] <- 1
  Z <- sweep(X, 2, rg, "/"); n <- nrow(Z); D <- matrix(0, n, n, dimnames = list(rownames(X), rownames(X)))
  for (i in seq_len(n)) D[i, ] <- rowMeans(abs(sweep(Z, 2, Z[i, ], "-")), na.rm = TRUE)
  D
}

# PCoA (classical scaling). Axes with eigenvalue <= 1e-10 are dropped; expl = share of the positive eigenvalues.
pcoa <- function(D, k = 10) {
  D <- as.matrix(D); n <- nrow(D); A <- -0.5 * D^2
  J <- diag(n) - matrix(1 / n, n, n); B <- J %*% A %*% J; B <- (B + t(B)) / 2
  e <- eigen(B, symmetric = TRUE); pos <- e$values > 1e-10
  w <- e$values[pos]; v <- e$vectors[, pos, drop = FALSE]
  k <- min(k, length(w)); pts <- sweep(v[, seq_len(k), drop = FALSE], 2, sqrt(w[seq_len(k)]), "*")
  dimnames(pts) <- list(rownames(D), paste0("PCo", seq_len(k)))
  list(points = pts, expl = (w / sum(w))[seq_len(k)])
}

# One-way PERMANOVA (pseudo-F on a distance matrix; Anderson 2001).
# strata: optional vector; labels are then permuted only within each stratum.
permanova <- function(D, groups, nperm = 999, strata = NULL, seed = 1) {
  set.seed(seed)
  D <- as.matrix(D); n <- nrow(D); codes <- as.integer(factor(groups)); a <- max(codes)
  A <- -0.5 * D^2; J <- diag(n) - matrix(1 / n, n, n); G <- J %*% A %*% J; sst <- sum(diag(G))
  stat <- function(cd) {
    ssa <- 0
    for (i in seq_len(a)) { m <- which(cd == i); ssa <- ssa + sum(G[m, m]) / length(m) }
    c(F = (ssa / (a - 1)) / ((sst - ssa) / (n - a)), R2 = ssa / sst)
  }
  s0 <- stat(codes); cnt <- 0
  st <- if (is.null(strata)) NULL else as.integer(factor(strata))
  for (b in seq_len(nperm)) {
    if (is.null(st)) pc <- sample(codes) else {
      pc <- codes
      for (s in unique(st)) { m <- which(st == s); if (length(m) > 1) pc[m] <- codes[m][sample.int(length(m))] }
    }
    if (stat(pc)[["F"]] >= s0[["F"]] - 1e-12) cnt <- cnt + 1
  }
  list(R2 = s0[["R2"]], F = s0[["F"]], P = (cnt + 1) / (nperm + 1), n = n)
}

## ---- 5b. statistics of the taxon-clinical screen (stages 4 and 5) ---------------
Z_CAP <- 3
# magnitude of a change relative to the typical change of that variable: |d| / median non-zero |d|, capped at Z_CAP
zscale <- function(d) { a <- abs(d); nz <- a[is.finite(a) & a > 0]; m <- if (length(nz)) stats::median(nz) else 1; pmin(a / m, Z_CAP) }
half_sums <- function(w) { s <- 0; for (x in w) s <- c(s + x, s - x); s }
# exact two-sided sign-flip P of T = sum(s w): share of the 2^n sign patterns with |T'| >= |T|
exact_signflip <- function(su, w) {
  Tobs <- abs(sum(su * w)); nn <- length(w); h <- nn %/% 2
  a <- half_sums(w[seq_len(h)]); b <- sort(half_sums(w[(h + 1):nn])); eps <- 1e-9 * max(1, Tobs)
  cnt <- sum(length(b) - findInterval(Tobs - a - eps, b, left.open = TRUE)) + sum(findInterval(-Tobs - a + eps, b))
  cnt / 2^nn
}
# Partial Spearman of every column of X with every column of Y given Z: ranks residualised on the covariates
# (covariates with more than two distinct values are ranked). Missing values are dropped pair by pair.
partial_spearman_block <- function(X, Y, Z) {
  Z <- as.matrix(Z); k <- ncol(Z); p <- ncol(X); q <- ncol(Y)
  Zr <- cbind(1, apply(Z, 2, function(z) if (length(unique(z)) > 2) rank(z) else z)); okz <- stats::complete.cases(Zr)
  rho <- matrix(NA_real_, p, q); P <- rho; N <- matrix(0L, p, q)
  for (j in seq_len(q)) for (i in seq_len(p)) {
    m <- okz & !is.na(Y[, j]) & !is.na(X[, i]); nj <- sum(m); N[i, j] <- nj
    if (nj < 6 + k) next
    E <- stats::lm.fit(Zr[m, , drop = FALSE], cbind(rank(X[m, i]), rank(Y[m, j])))$residuals
    E <- sweep(E, 2, colMeans(E)); s <- sqrt(colMeans(E^2)); if (any(s == 0)) next
    r <- mean(E[, 1] * E[, 2]) / (s[1] * s[2]); df <- nj - 2 - k
    rho[i, j] <- r; P[i, j] <- 2 * stats::pt(abs(r * sqrt(df / max(1 - r^2, 1e-12))), df, lower.tail = FALSE)
  }
  list(rho = rho, P = P, n = N)
}


## ---- 6. tables -------------------------------------------------------------
read_tsv <- function(path, row_names = FALSE) {
  x <- utils::read.delim(path, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE,
                         fileEncoding = "UTF-8", na.strings = c("", "NA", "NaN", "nan"))
  if (row_names) { rownames(x) <- x[[1]]; x <- x[, -1, drop = FALSE] }
  x
}
write_table <- function(df, name, folder = OUT_DIR) {
  path <- file.path(folder, paste0(name, ".tsv"))
  con <- file(path, open = "w", encoding = "UTF-8")
  utils::write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  close(con)
  invisible(path)
}
## ---- 7. comparison with the Python tables ----------------------------------
# compare_table() reads the R table (output/) and the Python table (reference_python/) of the same name,
# matches rows on the key column(s) and compares every shared column.
#   tol         tolerance for numbers (a value passes if the absolute OR the relative difference is below it)
#   loose       named vector: regular expression of column names = wider tolerance (permutation P, random draws)
#   skip        regular expression of columns that are not compared
#   ref_filter  function applied to the Python table first (to keep only the rows that R also computes)
#   fix         function(r, p) applied to the matched tables (used to undo the arbitrary sign of PCoA axes)
compare_table <- function(name, key, tol = 1e-6, loose = NULL, skip = NULL, ref_filter = NULL, fix = NULL) {
  fr <- file.path(OUT_DIR, paste0(name, ".tsv")); fp <- file.path(REF_DIR, paste0(name, ".tsv"))
  if (!file.exists(fr)) return(sprintf("[MISSING] %s: R table not found", name))
  if (!file.exists(fp)) return(sprintf("[NO REF ] %s: no Python table to compare with", name))
  r <- read_tsv(fr); p <- read_tsv(fp); out <- character(0)
  if (!is.null(ref_filter)) p <- ref_filter(p)
  kr <- do.call(paste, c(r[key], sep = " | ")); kp <- do.call(paste, c(p[key], sep = " | "))
  only_r <- setdiff(kr, kp); only_p <- setdiff(kp, kr)
  if (length(only_r)) out <- c(out, sprintf("    %d rows only in R: %s", length(only_r), paste(utils::head(only_r, 6), collapse = "; ")))
  if (length(only_p)) out <- c(out, sprintf("    %d rows only in Python: %s", length(only_p), paste(utils::head(only_p, 6), collapse = "; ")))
  keys <- intersect(kp, kr); r <- r[match(keys, kr), , drop = FALSE]; p <- p[match(keys, kp), , drop = FALSE]
  if (!is.null(fix)) r <- fix(r, p)
  miss_r <- setdiff(colnames(p), colnames(r)); miss_p <- setdiff(colnames(r), colnames(p))
  if (!is.null(skip)) miss_r <- miss_r[!grepl(skip, miss_r)]
  if (length(miss_r)) out <- c(out, sprintf("    columns missing in R: %s", paste(miss_r, collapse = ", ")))
  if (length(miss_p)) out <- c(out, sprintf("    columns only in R (not compared): %s", paste(miss_p, collapse = ", ")))
  tol_of <- function(cn) { if (length(loose)) for (pt in names(loose)) if (grepl(pt, cn)) return(loose[[pt]]); tol }
  nbad <- 0; ncmp <- 0; worst <- 0; nloose <- 0
  for (cn in setdiff(intersect(colnames(p), colnames(r)), key)) {
    if (!is.null(skip) && grepl(skip, cn)) next
    a <- r[[cn]]; b <- p[[cn]]; ncmp <- ncmp + 1
    if (is.logical(a) && all(is.na(a))) a <- as.numeric(a)
    if (is.logical(b) && all(is.na(b))) b <- as.numeric(b)
    if (is.numeric(a) && is.numeric(b)) {
      tl <- tol_of(cn); d <- abs(a - b); rel <- d / pmax(abs(b), 1e-12)
      bad <- xor(is.na(a), is.na(b)) | (!is.na(d) & d > tl & rel > tl)
      if (tl > tol) nloose <- nloose + 1 else worst <- max(worst, suppressWarnings(max(pmin(d, rel), na.rm = TRUE)), na.rm = TRUE)
      if (any(bad)) {
        i <- which(bad)[which.max(replace(d[bad], is.na(d[bad]), Inf))]
        out <- c(out, sprintf("    DIFF %-24s %3d rows (tol %g); largest at [%s]: R = %s, Python = %s", cn, sum(bad), tl, keys[i],
                              format(a[i], digits = 8), format(b[i], digits = 8)))
        nbad <- nbad + 1
      }
    } else {
      a <- as.character(a); b <- as.character(b); bad <- xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & a != b)
      if (any(bad)) {
        i <- which(bad)[1]
        out <- c(out, sprintf("    DIFF %-24s %3d rows (text); first at [%s]: R = '%s', Python = '%s'", cn, sum(bad), keys[i], a[i], b[i]))
        nbad <- nbad + 1
      }
    }
  }
  status <- if (nbad == 0 && !length(only_r) && !length(only_p) && !length(miss_r)) "[ OK ]" else "[DIFF]"
  c(sprintf("%s %s: %d rows, %d columns compared (%d with a wider tolerance), %d differ; largest difference in the strict columns %.2g",
            status, name, length(keys), ncmp, nloose, nbad, worst), out)
}
# Lists every within-group P that differs between the two rules of the signed-rank test.
paired_rule_report <- function(tables, file = "paired_wilcoxon_R_vs_python") {
  out <- list()
  for (nm in names(tables)) {
    key <- tables[[nm]]; fr <- file.path(OUT_DIR, paste0(nm, ".tsv")); fp <- file.path(REF_DIR, paste0(nm, ".tsv"))
    if (!file.exists(fr) || !file.exists(fp)) next
    r <- read_tsv(fr); p <- read_tsv(fp); kr <- do.call(paste, c(r[key], sep = " | ")); kp <- do.call(paste, c(p[key], sep = " | "))
    k <- intersect(kp, kr); r <- r[match(k, kr), ]; p <- p[match(k, kp), ]
    for (cn in grep("^Ppaired_", intersect(colnames(r), colnames(p)), value = TRUE)) {
      d <- which(!is.na(r[[cn]]) & !is.na(p[[cn]]) & abs(r[[cn]] - p[[cn]]) > 1e-6)
      if (length(d)) out[[length(out) + 1]] <- data.frame(table = nm, row = k[d], arm = sub("^Ppaired_", "", cn), P_R = r[[cn]][d], P_python = p[[cn]][d],
                                                           crosses_0.05 = (r[[cn]][d] < 0.05) != (p[[cn]][d] < 0.05), stringsAsFactors = FALSE)
    }
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame()
  if (nrow(res)) write_table(res, file)
  c(sprintf("within-group Wilcoxon (PAIRED_RULE = %s): %d P values differ from the Python tables, %d cross 0.05%s", PAIRED_RULE, nrow(res),
            if (nrow(res)) sum(res$crosses_0.05) else 0, if (nrow(res)) sprintf("; listed in output/%s.tsv", file) else ""),
    if (nrow(res) && any(res$crosses_0.05)) sprintf("    crosses 0.05: %s, %s: R %.4f, Python %.4f", res$row[res$crosses_0.05], res$arm[res$crosses_0.05], res$P_R[res$crosses_0.05], res$P_python[res$crosses_0.05]))
}
write_check <- function(stage, lines, notes = character(0)) {
  hdr <- c(sprintf("Stage %s check: R tables vs Python tables", stage), format(Sys.time(), "%Y-%m-%d %H:%M:%S"), R.version.string,
           sprintf("ggplot2 %s", as.character(utils::packageVersion("ggplot2"))), notes, "")
  writeLines(c(hdr, lines), file.path(LOG_DIR, sprintf("stage%s_check.txt", stage)))
  cat(c(hdr, lines), sep = "\n")
}
say <- function(...) cat(sprintf(...), "\n", sep = "")
say("00_setup.R loaded. ROOT = %s", ROOT)
