#==============================================================================#
#  01_import.R  -  read the inputs and build the abundance and clinical matrices
#  (R counterpart of 06_scripts/python/p01_import.py)
#
#  Input  (04_input/)
#    01_asv_counts.tsv          ASV x sample read counts (5,569 ASVs x 86 samples)
#    02_asv_taxonomy.tsv        taxonomy with Family_label / Genus_label / Species_label
#    03_sample_metadata.tsv     SampleID, SubjectID, Time (Before/After), Group
#    04_subjects.tsv            SubjectID, Group, Age, Height
#    05_clinical_wide.tsv       <Variable>_1 = baseline, <Variable>_2 = week 12
#    06_clinical_dictionary.tsv 78 clinical variables (name, unit, domain, label)
#
#  Output (R_reproduction/output/)
#    _data.rds                  list D used by every later script
#    01_feature_summary.tsv     number of features per level
#
#  Three versions of the abundance tables are built for Family, Genus, Species and ASV:
#    rel   relative abundance after rarefaction to the minimum depth (alpha diversity, bar plots)
#    clr   centred log-ratio after multiplicative zero replacement (default for all statistics)
#    rclr  robust CLR (zeros stay missing; used for robust Aitchison distance)
#  CLR tables keep the features present in at least 20% of the 86 samples.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage1.R).")

RARE_SEED <- 123
PREV_CUT  <- 0.20
LEVELS    <- c("Family", "Genus", "Species", "ASV")

## ---- read ------------------------------------------------------------------
asv  <- as.matrix(read_tsv(file.path(IN_DIR, "01_asv_counts.tsv"), row_names = TRUE))      # ASV x sample
tax  <- read_tsv(file.path(IN_DIR, "02_asv_taxonomy.tsv"), row_names = TRUE)
sm   <- read_tsv(file.path(IN_DIR, "03_sample_metadata.tsv"), row_names = TRUE)
subj <- read_tsv(file.path(IN_DIR, "04_subjects.tsv"), row_names = TRUE)
clin <- read_tsv(file.path(IN_DIR, "05_clinical_wide.tsv"), row_names = TRUE)
dic  <- read_tsv(file.path(IN_DIR, "06_clinical_dictionary.tsv"))
storage.mode(asv) <- "numeric"
sm   <- sm[colnames(asv), , drop = FALSE]          # samples in the order of the count table
tax  <- tax[rownames(asv), , drop = FALSE]
clin <- clin[rownames(subj), , drop = FALSE]       # participants in the order of 04_subjects.tsv
stopifnot(!anyNA(sm$SubjectID), !anyNA(clin$Group))

## ---- functions -------------------------------------------------------------
# sum ASV counts within a taxonomic label (features x samples)
aggregate_level <- function(counts, level) {
  if (level == "ASV") return(counts)
  rowsum(counts, group = tax[rownames(counts), paste0(level, "_label")], reorder = TRUE)
}
# rarefaction: draw `depth` reads per sample without replacement
rarefy <- function(counts, depth, seed = RARE_SEED) {
  set.seed(seed); out <- counts; out[] <- 0
  for (j in seq_len(ncol(counts))) {
    pool <- rep.int(seq_len(nrow(counts)), counts[, j])
    out[, j] <- tabulate(sample(pool, depth, replace = FALSE), nbins = nrow(counts))
  }
  out
}
# multiplicative simple replacement (Martin-Fernandez 2003): zeros -> delta counts, the other
# counts are shrunk proportionally so that each sample total is kept. Returns samples x features.
mult_replace <- function(counts, delta = 0.5) {
  X <- t(counts); tot <- rowSums(X); Z <- X == 0; nz <- rowSums(Z)
  R <- X * (1 - delta * nz / tot); R[Z] <- delta
  R
}
clr <- function(counts, prev = PREV_CUT) {
  keep <- rowMeans(counts > 0) >= prev
  L <- log(mult_replace(counts[keep, , drop = FALSE]))
  L - rowMeans(L)                                    # samples x features
}
rclr <- function(counts, prev = PREV_CUT) {
  keep <- rowMeans(counts > 0) >= prev
  X <- t(counts[keep, , drop = FALSE]); L <- log(X); L[X == 0] <- NA
  L - rowMeans(L, na.rm = TRUE)                      # NA where the count was zero
}

## ---- build -----------------------------------------------------------------
depth <- min(colSums(asv))                           # minimum sequencing depth across the 86 samples
# Rarefaction is a random draw. To reproduce the numbers of the paper exactly, the draw made by the
# Python pipeline (seed 123) is read from reference_python/. Set USE_PYTHON_RAREFIED <- FALSE before
# running to let R draw its own rarefied table; results that use it then differ slightly.
if (!exists("USE_PYTHON_RAREFIED")) USE_PYTHON_RAREFIED <- TRUE
.rf <- file.path(REF_DIR, "_rarefied_asv_counts_seed123.tsv")
if (isTRUE(USE_PYTHON_RAREFIED) && file.exists(.rf)) {
  rare_asv <- as.matrix(read_tsv(.rf, row_names = TRUE)); storage.mode(rare_asv) <- "numeric"
  rare_asv <- rare_asv[rownames(asv), colnames(asv)]
  stopifnot(all(colSums(rare_asv) == depth))
  say("rarefied table: read from reference_python (the draw used in the paper)")
} else {
  rare_asv <- rarefy(asv, depth)
  say("rarefied table: drawn in R (set.seed %d)", RARE_SEED)
}
D <- list(asv = asv, tax = tax, sm = sm, subj = subj, clin = clin, dic = dic, depth = depth,
          counts = list(), rare = list(), rel = list(), clr = list(), rclr = list())
for (lv in LEVELS) {
  cnt <- aggregate_level(asv, lv); rc <- aggregate_level(rare_asv, lv)
  D$counts[[lv]] <- cnt; D$rare[[lv]] <- rc
  D$rel[[lv]]  <- t(sweep(rc, 2, colSums(rc), "/"))  # samples x features
  D$clr[[lv]]  <- clr(cnt); D$rclr[[lv]] <- rclr(cnt)
  say("%s: %d features; CLR set %d (prevalence >= %.0f%%)", lv, nrow(cnt), ncol(D$clr[[lv]]), 100 * PREV_CUT)
}

## ---- clinical matrices (participants x 78 variables) ----------------------
vars <- dic$Variable
before <- clin[, paste0(vars, "_1")]; colnames(before) <- vars
after  <- clin[, paste0(vars, "_2")]; colnames(after)  <- vars
D$clin_vars <- vars; D$before <- before; D$after <- after; D$delta <- after - before

saveRDS(D, file.path(OUT_DIR, "_data.rds"))
summary_tab <- data.frame(level = LEVELS,
                          n_features = vapply(LEVELS, function(l) nrow(D$counts[[l]]), 1),
                          n_CLR_set  = vapply(LEVELS, function(l) ncol(D$clr[[l]]), 1),
                          rarefaction_depth = depth)
write_table(summary_tab, "01_feature_summary")
say("depth %d | samples %d | participants %d", depth, ncol(asv), nrow(subj))
