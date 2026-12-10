#==============================================================================#
#  05_ternary.R  -  ternary table of week-12 abundance (Figure 2D)
#  (R counterpart of the table part of p17_ternary.py)
#
#  For every species the mean rarefied relative abundance at week 12 in each arm is divided by the
#  sum of the three arm means. A species in the centre of the Control-MICT-HIIT triangle is equally
#  abundant in the three arms; a species near a vertex is enriched in that arm.
#  Species shown: present in >= 20% of the week-12 samples and mean relative abundance >= 0.05%.
#  Numbered in the figure: species near a vertex (largest fraction >= 0.6), on an edge (smallest
#  fraction <= 0.08), and all members of four families drawn in red.
#  Output: 17_ternary_week12_Species.tsv, 17_ternary_week12_Species_annotated.tsv, _ternary.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage2.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); sm <- D$sm; tax <- D$tax
MIN_PREV <- 0.2; MIN_REL <- 0.0005; VERTEX_MIN <- 0.6; EDGE_MAX <- 0.08
RED_FAMILIES <- c("Veillonellaceae", "Enterobacteriaceae_A", "Dialisteraceae", "Burkholderiaceae_A_595427")
most_common <- function(x) { u <- unique(x); u[which.max(tabulate(match(x, u)))] }

ternary_table <- function(level = "Species") {
  rel <- D$rel[[level]]; cnt <- D$counts[[level]]; sA <- rownames(sm)[sm$Time == "After"]
  fam <- tapply(tax$Family_label, tax[[paste0(level, "_label")]], most_common)
  prev <- rowMeans(cnt[, sA, drop = FALSE] > 0)[colnames(rel)]; mrel <- colMeans(rel[sA, , drop = FALSE])
  keep <- colnames(rel)[prev >= MIN_PREV & mrel >= MIN_REL]
  m <- sapply(GROUPS, function(g) colMeans(rel[sA[sm[sA, "Group"] == g], keep, drop = FALSE]))   # features x arms
  tot <- rowSums(m); ok <- tot > 0; m <- m[ok, , drop = FALSE]; keep <- keep[ok]; fr <- m / tot[ok]
  T <- data.frame(feature = keep, name = keep, family = unname(fam[keep]), mean_rel_week12 = unname(mrel[keep]),
                  prevalence_week12 = unname(prev[keep]), frac_Control = fr[, "Control"], frac_MICT = fr[, "MICT"],
                  frac_HIIT = fr[, "HIIT"], stringsAsFactors = FALSE)
  T$skew <- apply(fr, 1, max) - 1 / 3; T$dominant_arm <- GROUPS[apply(fr, 1, which.max)]
  T <- T[order(-T$mean_rel_week12), ]; rownames(T) <- NULL; T
}
annotated_table <- function(T) {
  fr <- as.matrix(T[, c("frac_Control", "frac_MICT", "frac_HIIT")])
  T$fmax <- apply(fr, 1, max); T$fmin <- apply(fr, 1, min); T$arm_min <- GROUPS[apply(fr, 1, which.min)]
  T$vertex <- T$fmax >= VERTEX_MIN; T$edge <- T$fmin <= EDGE_MAX; T$red_family <- T$family %in% RED_FAMILIES
  T$location <- vapply(seq_len(nrow(T)), function(i) {
    w <- character(0)
    if (T$vertex[i]) w <- c(w, sprintf("near %s vertex", T$dominant_arm[i]))
    if (T$edge[i]) { a <- setdiff(GROUPS, T$arm_min[i]); w <- c(w, sprintf("on %s\u2013%s edge (absent in %s)", a[1], a[2], T$arm_min[i])) }
    if (!length(w)) w <- "interior"
    paste(w, collapse = "; ") }, character(1))
  A <- T[T$vertex | T$edge | T$red_family, ]
  A$grp <- ifelse(A$vertex, match(A$dominant_arm, GROUPS) - 1, ifelse(A$edge, 3, 4))
  A <- A[order(A$grp, -A$mean_rel_week12), ]; A$no <- seq_len(nrow(A)); rownames(A) <- NULL; A
}
TT <- ternary_table("Species"); write_table(TT, "17_ternary_week12_Species")
AN <- annotated_table(TT)
out <- AN[, c("no", "feature", "name", "family", "location", "red_family", "mean_rel_week12", "prevalence_week12", "frac_Control", "frac_MICT", "frac_HIIT")]
out$red_family <- ifelse(out$red_family, "True", "False")          # written as in the Python table
write_table(out, "17_ternary_week12_Species_annotated")
saveRDS(list(TT = TT, AN = AN), file.path(OUT_DIR, "_ternary.rds"))
say("05_ternary.R finished: %d species in the triangle, %d numbered", nrow(TT), nrow(AN))
