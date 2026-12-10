#==============================================================================#
#  02_clinical.R  -  clinical response to 12 weeks of exercise (Figure 1, Table 1)
#  (R counterpart of 06_scripts/python/p02_clinical.py)
#
#  Steps
#    A. derived variables (grip strength mean, PWV mean, postural sway mean, CRF)
#    B. every variable: baseline-adjusted ANCOVA (4 contrasts), paired Wilcoxon per arm,
#       baseline Kruskal-Wallis, Benjamini-Hochberg q per contrast
#    C. Table 1 (baseline characteristics)
#    D. clinical trajectories: Gower distance on the 78 variables -> PCoA -> week 12 minus baseline;
#       PERMANOVA (9,999 permutations) on the 78 standardized changes
#    E. seven a-priori composite indices (positive = improvement)
#
#  Output (R_reproduction/output/)
#    02_clinical_ancova_and_paired.tsv, 02_table1_baseline.tsv, 02_clinical_trajectory_tests.tsv,
#    02_composite_indices_tests.tsv, 02_composite_index_change_per_participant.tsv,
#    02_composite_index_components.tsv, 02_composite_index_change_correlations.tsv, _clinical.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage1.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds"))
subj <- D$subj; dic <- D$dic
before <- D$before; after <- D$after
ids <- rownames(subj); grp <- subj$Group; names(grp) <- ids
ARMS <- c(GROUPS, "Exercise")                                   # "Exercise" = MICT and HIIT pooled
arm_mask <- function(g) if (g == "Exercise") grp != "Control" else grp == g

## ---- A. derived variables --------------------------------------------------
add_derived <- function(df) {
  df$Grip_mean <- rowMeans(df[, c("Grip_strength_R", "Grip_strength_L")], na.rm = TRUE)
  df$PWV_mean  <- rowMeans(df[, c("PWV_R", "PWV_L")], na.rm = TRUE)
  df$Sway_mean <- rowMeans(df[, c("EOSS_PL", "ECSS_PL", "EOUS_PL", "ECUS_PL")], na.rm = TRUE)
  df
}
before <- add_derived(before); after <- add_derived(after)
# CRF = cardiorespiratory fitness counted once: mean of the baseline-standardized VO2peak and time to exhaustion
crf <- function(df) {
  z <- function(v) (df[[v]] - mean(before[[v]], na.rm = TRUE)) / sd1(before[[v]])
  (z("VO2peak") + z("Time_to_exhaustion")) / 2
}
crf_b <- crf(before); crf_a <- crf(after); before$CRF <- crf_b; after$CRF <- crf_a
delta <- after - before
extra <- data.frame(
  Variable = c("Grip_mean", "PWV_mean", "Sway_mean", "CRF"),
  Name = c("Handgrip strength (mean of both hands)", "Brachial\u2013ankle PWV (mean of both sides)",
           "Postural sway (mean path length of 4 tests)",
           "Cardiorespiratory fitness (mean z of VO2peak and time to exhaustion)"),
  Unit = c("kg", "cm/s", "cm", "z"), Domain = c("Fitness", "Cardiovascular", "Fitness", "Fitness"),
  Benefit_direction = c(1, -1, -1, 1), Label = c("Grip strength", "PWV", "Postural sway", "CRF"),
  Domain_order = c(2, 6, 2, 2), stringsAsFactors = FALSE)
dic_all <- rbind(dic[, colnames(extra)], extra)

## ---- B. ANCOVA and paired tests for every variable -------------------------
rows <- list()
for (v in dic_all$Variable) {
  sd0 <- sd1(before[[v]])
  ct <- ancova_contrasts(after[[v]], before[[v]], grp)
  r <- list(Variable = v)
  for (k in CONTRASTS) {
    r[[paste0("est_", k)]] <- ct[k, "est"]; r[[paste0("se_", k)]] <- ct[k, "se"]
    r[[paste0("lo_", k)]]  <- ct[k, "lo"];  r[[paste0("hi_", k)]] <- ct[k, "hi"]; r[[paste0("P_", k)]] <- ct[k, "P"]
    r[[paste0("smd_", k)]] <- ct[k, "est"] / sd0                 # effect in baseline-SD units
    r[[paste0("smd_lo_", k)]] <- ct[k, "lo"] / sd0; r[[paste0("smd_hi_", k)]] <- ct[k, "hi"] / sd0
  }
  for (g in ARMS) {
    m <- arm_mask(g); pt <- paired_test(after[m, v], before[m, v])
    r[[paste0("change_", g)]] <- pt$mean_change; r[[paste0("Ppaired_", g)]] <- pt$p_wilcoxon; r[[paste0("dz_", g)]] <- pt$dz
    r[[paste0("mean0_", g)]] <- mean(before[m, v], na.rm = TRUE); r[[paste0("mean1_", g)]] <- mean(after[m, v], na.rm = TRUE)
    r[[paste0("sd0_", g)]] <- sd1(before[m, v]); r[[paste0("sd1_", g)]] <- sd1(after[m, v])
  }
  r$baseline_SD <- sd0
  r$P_baseline_KW <- kw_p(before[[v]], grp)
  rows[[v]] <- as.data.frame(r, stringsAsFactors = FALSE, check.names = FALSE)
}
CL <- do.call(rbind, rows)
CL <- merge(CL, dic_all, by = "Variable", sort = FALSE)
for (k in CONTRASTS) CL[[paste0("q_", k)]] <- bh(CL[[paste0("P_", k)]])           # FDR across all variables, per contrast
for (g in ARMS) CL[[paste0("qpaired_", g)]] <- bh(CL[[paste0("Ppaired_", g)]])
CL <- CL[order(CL$Domain_order, CL$Variable, method = "radix"), ]; rownames(CL) <- NULL
write_table(CL, "02_clinical_ancova_and_paired")
say("variables with q < 0.05 | Exercise vs control: %d | MICT: %d | HIIT: %d | HIIT vs MICT: %d",
    sum(CL$q_Ex_vs_C < 0.05, na.rm = TRUE), sum(CL$q_MICT_vs_C < 0.05, na.rm = TRUE),
    sum(CL$q_HIIT_vs_C < 0.05, na.rm = TRUE), sum(CL$q_HIIT_vs_MICT < 0.05, na.rm = TRUE))

## ---- C. Table 1 ------------------------------------------------------------
t1_vars <- c("Age", "Height", "Weight", "BMI", "Body_fat_pct", "Waist_circumference", "SBP", "DBP",
             "VO2peak", "Glucose", "HbA1c", "LDL", "TG", "CRP")
T1 <- do.call(rbind, lapply(t1_vars, function(v) {
  x <- if (v %in% colnames(subj)) subj[[v]] else before[[v]]
  r <- data.frame(Variable = v, stringsAsFactors = FALSE)
  for (g in GROUPS) r[[g]] <- sprintf("%.1f \u00b1 %.1f", mean(x[grp == g], na.rm = TRUE), sd1(x[grp == g]))
  r$P <- kw_p(x, grp); r
}))
write_table(T1, "02_table1_baseline")

## ---- D. clinical trajectories ---------------------------------------------
V78 <- dic$Variable
allv <- rbind(as.matrix(before[, V78]), as.matrix(after[, V78]))
rownames(allv) <- c(paste0("B", ids), paste0("A", ids))
G <- gower(allv)
pc <- pcoa(G, 5); co <- pc$points; co_expl <- pc$expl
n <- length(ids)
traj <- as.data.frame(co[(n + 1):(2 * n), , drop = FALSE] - co[1:n, , drop = FALSE])   # week 12 minus baseline
rownames(traj) <- ids; traj$Group <- grp
# 78 changes, each standardized across the 43 participants (missing -> 0), Euclidean distance
Zd <- scale(as.matrix(delta[, V78])); Zd[is.na(Zd)] <- 0
Dz <- as.matrix(stats::dist(Zd)); dimnames(Dz) <- list(ids, ids)
angle <- function(a, b) { a <- as.numeric(a); b <- as.numeric(b)
  acos(max(-1, min(1, sum(a * b) / sqrt(sum(a^2)) / sqrt(sum(b^2))))) * 180 / pi }
mean_vec <- sapply(GROUPS, function(g) colMeans(traj[grp == g, c("PCo1", "PCo2")]))   # 2 x 3
ex_mean <- colMeans(traj[grp != "Control", c("PCo1", "PCo2")])
PAIRS <- list(c("Control", "MICT"), c("Control", "HIIT"), c("MICT", "HIIT"))
TR <- do.call(rbind, lapply(PAIRS, function(p) {
  m <- grp %in% p; pm <- permanova(Dz[m, m], grp[m], 9999)
  data.frame(comparison = paste(p[1], "vs", p[2]), angle_deg = angle(mean_vec[, p[1]], mean_vec[, p[2]]), R2 = pm$R2, P = pm$P)
}))
pm_ex <- permanova(Dz, ifelse(grp == "Control", "Control", "Exercise"), 9999)
pm_3  <- permanova(Dz, grp, 9999)
TR <- rbind(TR,
  data.frame(comparison = "Exercise (pooled) vs Control", angle_deg = angle(mean_vec[, "Control"], ex_mean), R2 = pm_ex$R2, P = pm_ex$P),
  data.frame(comparison = "3 groups (omnibus)", angle_deg = NA_real_, R2 = pm_3$R2, P = pm_3$P))
write_table(TR, "02_clinical_trajectory_tests"); print(TR)

## ---- E. a-priori composite indices (higher change = improvement) -----------
# Each index = mean of baseline-standardized components, each signed so that + means better health.
INDEX <- list(
  "Cardiometabolic risk" = c(MAP = -1, TG = -1, Glucose = -1, Waist_circumference = -1, HDL = 1),
  "Vascular function"    = c(FMD = 1, PWV_mean = -1),
  "Inflammation"         = c(CRP = -1, IL_6 = -1, TNF_alpha = -1, Fibrinogen = -1),
  "Adipokines"           = c(Leptin = -1, Adiponectin = 1),
  "Glycaemic control"    = c(Glucose = -1, HbA1c = -1, Insulin = -1),
  "Fitness"              = c(CRF = 1, Sit_ups = 1, Grip_mean = 1),
  "Body composition"     = c(Body_fat_pct = -1, Waist_circumference = -1, Skeletal_muscle_mass = 1))
z_index <- function(df, comp) {
  z <- sapply(names(comp), function(v) (df[[v]] - mean(before[[v]], na.rm = TRUE)) / sd1(before[[v]]) * comp[[v]])
  rowSums(matrix(z, nrow = nrow(df))) / length(comp)                # NA if any component is missing
}
idx_before <- as.data.frame(lapply(INDEX, function(cp) z_index(before, cp)), check.names = FALSE)
idx_after  <- as.data.frame(lapply(INDEX, function(cp) z_index(after, cp)), check.names = FALSE)
rownames(idx_before) <- rownames(idx_after) <- ids
idx_delta <- idx_after - idx_before
IX <- do.call(rbind, lapply(names(INDEX), function(k) {
  ct <- ancova_contrasts(idx_after[[k]], idx_before[[k]], grp); r <- list(Index = k)
  for (cc in c("MICT_vs_C", "HIIT_vs_C", "HIIT_vs_MICT", "Ex_vs_C")) {
    r[[paste0("est_", cc)]] <- ct[cc, "est"]; r[[paste0("lo_", cc)]] <- ct[cc, "lo"]
    r[[paste0("hi_", cc)]] <- ct[cc, "hi"]; r[[paste0("P_", cc)]] <- ct[cc, "P"]
  }
  for (g in ARMS) {
    m <- arm_mask(g); pt <- paired_test(idx_after[m, k], idx_before[m, k])
    r[[paste0("change_", g)]] <- pt$mean_change; r[[paste0("Ppaired_", g)]] <- pt$p_wilcoxon
  }
  as.data.frame(r, stringsAsFactors = FALSE, check.names = FALSE)
}))
write_table(IX, "02_composite_indices_tests")
write_table(cbind(SubjectID = ids, idx_delta), "02_composite_index_change_per_participant")
print(data.frame(Index = IX$Index, est_Ex_vs_C = round(IX$est_Ex_vs_C, 3), P_Ex_vs_C = signif(IX$P_Ex_vs_C, 3),
                 P_HIIT_vs_MICT = signif(IX$P_HIIT_vs_MICT, 3)))

# component audit: signed z-change of every component by arm, and the Exercise-vs-control contrast
# of each index after leaving that component out
lab <- setNames(dic_all$Label, dic_all$Variable); comp_rows <- list()
for (k in names(INDEX)) for (v in names(INDEX[[k]])) {
  comp <- INDEX[[k]]; sgn <- comp[[v]]; mu <- mean(before[[v]], na.rm = TRUE); s <- sd1(before[[v]])
  zb <- (before[[v]] - mu) / s * sgn; za <- (after[[v]] - mu) / s * sgn
  r <- list(Index = k, component = v, label = lab[[v]], sign = sgn)
  for (g in GROUPS) r[[paste0("z_change_", g)]] <- mean((za - zb)[grp == g], na.rm = TRUE)
  ct <- ancova_contrasts(za, zb, grp); r$est_Ex_vs_C <- ct["Ex_vs_C", "est"]; r$P_Ex_vs_C <- ct["Ex_vs_C", "P"]
  loo <- comp[names(comp) != v]
  if (length(loo)) {
    c2 <- ancova_contrasts(z_index(after, loo), z_index(before, loo), grp)
    r$loo_est_Ex_vs_C <- c2["Ex_vs_C", "est"]; r$loo_P_Ex_vs_C <- c2["Ex_vs_C", "P"]
  } else { r$loo_est_Ex_vs_C <- NA_real_; r$loo_P_Ex_vs_C <- NA_real_ }
  comp_rows[[length(comp_rows) + 1]] <- as.data.frame(r, stringsAsFactors = FALSE, check.names = FALSE)
}
write_table(do.call(rbind, comp_rows), "02_composite_index_components")
cm <- round(stats::cor(idx_delta, method = "spearman", use = "pairwise.complete.obs"), 2)
write_table(cbind(Index = rownames(cm), as.data.frame(cm, check.names = FALSE)), "02_composite_index_change_correlations")

saveRDS(list(CL = CL, T1 = T1, before = before, after = after, delta = delta, dic_all = dic_all, grp = grp,
             traj = traj, TR = TR, co_expl = co_expl, PAIRS = PAIRS, idx_before = idx_before, idx_after = idx_after,
             idx_delta = idx_delta, IX = IX, INDEX = INDEX), file.path(OUT_DIR, "_clinical.rds"))
say("02_clinical.R finished: tables written to %s", OUT_DIR)
