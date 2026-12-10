#==============================================================================#
#  03_diversity.R  -  alpha and beta diversity (statistics behind Figure 2A-C)
#  (R counterpart of p03_diversity.py and of the table part of p15_beta_methods.py)
#
#  Steps
#    A. alpha diversity on the rarefied tables: observed features, Shannon, evenness, inverse Simpson
#       at four levels; paired Wilcoxon per arm and baseline-adjusted ANCOVA
#    B. beta diversity at four levels with three distances
#         Bray-Curtis        on rarefied relative abundance
#         Aitchison          Euclidean distance on CLR values
#         robust Aitchison   Euclidean distance on robust CLR values (zeros set to 0 after centring)
#       PCoA of all 86 samples, then PERMANOVA (9,999 permutations) for several designs
#    C. shift of each participant along PCo1-10 (week 12 minus baseline)
#    D. association of each axis with exercise at week 12 (baseline-adjusted ANCOVA; Fig. 2C)
#
#  Used in the paper: genus level, robust Aitchison distance (Fig. 2B-C; week-12 PERMANOVA across
#  the three arms). The other levels and distances are kept as sensitivity analyses.
#
#  Output: 03_alpha_diversity_tests, 03_alpha_diversity_Ex_vs_C_standardized,
#          03_beta_permanova_all_designs, 03_pco_axis_shifts_all, 15_pco_week12_ancova, _diversity.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage2.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds"))
subj <- D$subj; sm <- D$sm; ids <- rownames(subj); grp <- subj$Group; names(grp) <- ids
LEVELS <- c("Family", "Genus", "Species", "ASV"); METRICS <- c("Bray-Curtis", "Aitchison", "robust Aitchison")
ARMS <- c(GROUPS, "Exercise"); NPERM <- 9999
MAIN_LEVEL <- "Genus"; MAIN_METRIC <- "robust Aitchison"          # shown in Fig. 2B-C
sB <- paste0("B", ids); sA <- paste0("A", ids)                    # baseline and week-12 sample of each participant
arm_mask <- function(g) if (g == "Exercise") grp != "Control" else grp == g
stopifnot(all(c(sB, sA) %in% rownames(sm)))

## ---- A. alpha diversity ----------------------------------------------------
alpha_indices <- function(counts) {                               # counts: features x samples (rarefied)
  p <- sweep(counts, 2, colSums(counts), "/"); obs <- colSums(counts > 0)
  sh <- -colSums(ifelse(p > 0, p * log(p), 0))
  data.frame(Observed = obs, Shannon = sh, Evenness = sh / log(obs), InvSimpson = 1 / colSums(p^2), row.names = colnames(counts))
}
ALPHA <- lapply(setNames(LEVELS, LEVELS), function(lv) alpha_indices(D$rare[[lv]]))
INDICES <- c("Observed", "Shannon", "Evenness", "InvSimpson")
al <- list(); als <- list()
for (lv in LEVELS) for (ix in INDICES) {
  b <- ALPHA[[lv]][sB, ix]; a <- ALPHA[[lv]][sA, ix]; r <- list(level = lv, index = ix)
  for (g in ARMS) { m <- arm_mask(g); pt <- paired_test(a[m], b[m]); r[[paste0("change_", g)]] <- pt$mean_change; r[[paste0("Ppaired_", g)]] <- pt$p_wilcoxon }
  ct <- ancova_contrasts(a, b, grp)
  for (k in CONTRASTS) { r[[paste0("est_", k)]] <- ct[k, "est"]; r[[paste0("P_", k)]] <- ct[k, "P"] }
  al[[length(al) + 1]] <- as.data.frame(r, stringsAsFactors = FALSE)
  s <- stats::sd(b); cs <- ancova_contrasts(a / s, b / s, grp)   # the same contrast in baseline-SD units
  als[[length(als) + 1]] <- data.frame(level = lv, index = ix, est = cs["Ex_vs_C", "est"], lo = cs["Ex_vs_C", "lo"],
                                       hi = cs["Ex_vs_C", "hi"], P = cs["Ex_vs_C", "P"])
}
AL <- do.call(rbind, al); write_table(AL, "03_alpha_diversity_tests")
write_table(do.call(rbind, als), "03_alpha_diversity_Ex_vs_C_standardized")
say("alpha diversity: smallest exercise-vs-control P over 16 level x index combinations = %.3f", min(AL$P_Ex_vs_C))

## ---- B. distances, PCoA, PERMANOVA ----------------------------------------
bray <- function(X) { M <- as.matrix(stats::dist(X, method = "manhattan")); M / outer(rowSums(X), rowSums(X), "+") }
distances <- function(lv) {
  R <- D$rclr[[lv]]; R[is.na(R)] <- 0
  list("Bray-Curtis" = bray(D$rel[[lv]]), "Aitchison" = as.matrix(stats::dist(D$clr[[lv]])), "robust Aitchison" = as.matrix(stats::dist(R)))
}
DIST <- lapply(setNames(LEVELS, LEVELS), distances)
PCO <- list(); beta <- list()
sW12 <- rownames(sm)[sm$Time == "After"]; sW0 <- rownames(sm)[sm$Time == "Before"]
for (lv in LEVELS) for (mt in METRICS) {
  Dm <- DIST[[lv]][[mt]]; pc <- pcoa(Dm, 10); PCO[[paste(lv, mt, sep = "|")]] <- pc; co <- pc$points
  r <- list(level = lv, metric = mt)
  for (g in ARMS) {                                               # time effect within an arm; permutations within participant
    m <- rownames(sm)[if (g == "Exercise") sm$Exercise == "Exercise" else sm$Group == g]
    pr <- permanova(Dm[m, m], sm[m, "Time"], NPERM, strata = sm[m, "SubjectID"])
    r[[paste0("P_time_", g)]] <- pr$P; r[[paste0("R2_time_", g)]] <- pr$R2
  }
  pr <- permanova(Dm[sW12, sW12], sm[sW12, "Exercise"], NPERM); r$P_group_week12 <- pr$P; r$R2_group_week12 <- pr$R2
  r$P_3groups_week12 <- permanova(Dm[sW12, sW12], sm[sW12, "Group"], NPERM)$P
  r$P_group_baseline <- permanova(Dm[sW0, sW0], sm[sW0, "Exercise"], NPERM)$P
  r$P_exAfter_vs_rest <- permanova(Dm, ifelse(sm$Exercise == "Exercise" & sm$Time == "After", "ExAfter", "Rest"), NPERM)$P
  # within-participant change vectors on the first five axes
  dv <- co[sA, 1:5, drop = FALSE] - co[sB, 1:5, drop = FALSE]; Dd <- as.matrix(stats::dist(dv)); dimnames(Dd) <- list(ids, ids)
  pr <- permanova(Dd, ifelse(grp == "Control", "Control", "Exercise"), NPERM); r$P_deltaPos_ExC <- pr$P; r$R2_deltaPos_ExC <- pr$R2
  r$P_deltaPos_3groups <- permanova(Dd, grp, NPERM)$P
  ex <- ids[grp != "Control"]; r$P_deltaPos_HvM <- permanova(Dd[ex, ex], grp[ex], NPERM)$P
  # distance between the two samples of the same participant
  wd <- Dm[cbind(sB, sA)]
  r$P_withinDist_3groups <- kw_p(wd, grp); r$P_withinDist_ExC <- mwu_p(wd[grp != "Control"], wd[grp == "Control"])
  r$expl1 <- pc$expl[1]; r$expl2 <- pc$expl[2]
  beta[[length(beta) + 1]] <- as.data.frame(r, stringsAsFactors = FALSE)
  say("%-8s %-17s week 12, 3 arms P = %.3f | exercise vs control P = %.3f | change vectors Ex vs C P = %.3f",
      lv, mt, r$P_3groups_week12, r$P_group_week12, r$P_deltaPos_ExC)
}
BETA <- do.call(rbind, beta); write_table(BETA, "03_beta_permanova_all_designs")

## ---- C. shift along each axis ----------------------------------------------
shift <- list()
for (lv in LEVELS) for (mt in METRICS) {
  pc <- PCO[[paste(lv, mt, sep = "|")]]; co <- pc$points
  for (k in seq_len(min(10, ncol(co)))) {
    sh <- co[sA, k] - co[sB, k]; s <- stats::sd(co[, k])
    r <- list(level = lv, metric = mt, axis = colnames(co)[k], expl = pc$expl[k], axis_sd = s)
    for (g in ARMS) { d <- sh[arm_mask(g)]
      r[[paste0("shift_", g)]] <- mean(d) / s; r[[paste0("se_", g)]] <- stats::sd(d) / sqrt(length(d)) / s; r[[paste0("P_", g)]] <- signed_rank_p(d) }
    r$P_ExC <- mwu_p(sh[grp != "Control"], sh[grp == "Control"]); r$P_HvM <- mwu_p(sh[grp == "HIIT"], sh[grp == "MICT"])
    r$P_MvC <- mwu_p(sh[grp == "MICT"], sh[grp == "Control"]);   r$P_HvC <- mwu_p(sh[grp == "HIIT"], sh[grp == "Control"])
    shift[[length(shift) + 1]] <- as.data.frame(r, stringsAsFactors = FALSE)
  }
}
SHIFT <- do.call(rbind, shift); write_table(SHIFT, "03_pco_axis_shifts_all")

## ---- D. week-12 association of each axis with exercise ---------------------
pa <- list()
for (lv in c("Genus", "Species")) for (mt in c("Aitchison", "robust Aitchison", "Bray-Curtis")) {
  pc <- PCO[[paste(lv, mt, sep = "|")]]; co <- pc$points
  for (k in seq_len(min(10, ncol(co)))) {
    s <- stats::sd(co[, k]); ct <- ancova_contrasts(co[sA, k] / s, co[sB, k] / s, grp)
    r <- list(level = lv, metric = mt, axis = colnames(co)[k], expl = pc$expl[k])
    for (cc in c("MICT_vs_C", "HIIT_vs_C", "HIIT_vs_MICT", "Ex_vs_C")) {
      r[[paste0("est_", cc)]] <- ct[cc, "est"]; r[[paste0("lo_", cc)]] <- ct[cc, "lo"]; r[[paste0("hi_", cc)]] <- ct[cc, "hi"]; r[[paste0("P_", cc)]] <- ct[cc, "P"] }
    pa[[length(pa) + 1]] <- as.data.frame(r, stringsAsFactors = FALSE)
  }
}
PA <- do.call(rbind, pa); write_table(PA, "15_pco_week12_ancova")

## ---- week-12 PERMANOVA of the main metric (text of Fig. 2B) ---------------
Dm <- DIST[[MAIN_LEVEL]][[MAIN_METRIC]][sW12, sW12]
W12 <- list(three = permanova(Dm, sm[sW12, "Group"], NPERM), exc = permanova(Dm, sm[sW12, "Exercise"], NPERM))
say("%s, %s, week 12: 3 arms R2 = %.3f, P = %.3f; exercise vs control R2 = %.3f, P = %.3f", MAIN_LEVEL, MAIN_METRIC,
    W12$three$R2, W12$three$P, W12$exc$R2, W12$exc$P)

saveRDS(list(ALPHA = ALPHA, AL = AL, DIST = DIST, PCO = PCO, BETA = BETA, SHIFT = SHIFT, PA = PA, W12 = W12,
             MAIN_LEVEL = MAIN_LEVEL, MAIN_METRIC = MAIN_METRIC), file.path(OUT_DIR, "_diversity.rds"))
say("03_diversity.R finished")
