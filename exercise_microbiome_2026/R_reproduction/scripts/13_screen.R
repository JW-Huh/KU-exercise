#==============================================================================#
#  13_screen.R  -  screen of taxon changes against clinical changes in the exercisers (Fig. 4A-B)
#  (R counterpart of p41_concordance_v4.py and p41d_arm_adjusted_delta.py, without the retired kappa statistics)
#
#  181 taxa (named genera and species; detected in >= 30% of the 28 exercisers at either visit; mean
#  relative abundance >= 0.02%) x 39 clinical variables (29-variable panel + 10 haematology) = 7,059 pairs.
#  For every pair, among the exercisers:
#    A        share of women whose two changes have the same sign; exact binomial test against 1/2
#    C_w      magnitude-weighted sign agreement, sum(s_i w_i) / sum(w_i), s_i = sign(dx_i) sign(dy_i),
#             w_i = sqrt(z_x,i z_y,i), z = |change| / median non-zero |change| of that axis, capped at 3.
#             A woman whose taxon was undetected at both visits has dx = 0 and is not used.
#    P_C      sign-flip test of C_w ("the two directions are unrelated"), two-sided.
#             P_C_exact enumerates all 2^n sign patterns (meet in the middle); it is deterministic.
#    delta-rho  partial Spearman correlation of the two changes given age, baseline BMI and arm
#    consensus  P_C < 0.05 and delta-rho P < 0.05 with the same sign
#  A pair is assessable when at least 10 women are used.
#
#  The paper used a Monte-Carlo sign-flip P (99,999 draws). With USE_PYTHON_SCREEN_P = TRUE (default) those
#  P values are read from reference_python/ so that the same pairs are selected; set it to FALSE to select
#  on the exact P. The two differ by less than 0.006, which moves one borderline pair (91 vs 90 consensus pairs).
#
#  Output: 41_screen_pairs.tsv, _screen.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage4.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); subj <- D$subj; dic <- D$dic
PREV <- 0.30; MREL <- 0.0002; MIN_USED <- 10; SEL_P <- 0.05          # Z_CAP (= 3) is set in 00_setup.R
if (!exists("USE_PYTHON_SCREEN_P")) USE_PYTHON_SCREEN_P <- TRUE
CLIN_PANEL <- c("Glucose", "HbA1c", "Insulin", "TC", "TG", "HDL", "LDL", "FFA", "CRP", "IL_6", "TNF_alpha", "Fibrinogen", "Leptin", "Adiponectin", "Resistin",
                "Weight", "BMI", "Body_fat_mass", "Body_fat_pct", "Muscle_mass", "Skeletal_muscle_mass", "Waist_circumference",
                "SBP", "DBP", "FMD", "PWV_R", "PWV_L", "VO2peak", "Grip_strength_R")
HEMA <- c("WBC", "RBC", "Hb", "Hct", "Lymphocyte", "Monocyte", "Eosinophil", "Basophil", "Platelet", "Erythropoietin")
VARS <- c(CLIN_PANEL, intersect(HEMA, colnames(D$delta)))
W <- rownames(subj)[subj$Group != "Control"]; ST <- subj[W, "Group"]; n <- length(W); sB <- paste0("B", W); sA <- paste0("A", W)

## ---- taxa ---------------------------------------------------------------------
# "named": not "Unclassified ...", and no placeholder token such as sp900066565, CAG-41 or UBA1417
named <- function(t) { tk <- strsplit(t, " ")[[1]]
  !(tk[1] %in% c("Unclassified", "Uncl.")) && !any(grepl("^(sp[0-9]+|[A-Z]{1,6}[-_]?[0-9][A-Za-z0-9_-]*)$", tk)) }
TAXA <- do.call(rbind, lapply(c("Genus", "Species"), function(lv) {
  cnt <- D$counts[[lv]]; rel <- D$rel[[lv]]; f <- colnames(D$clr[[lv]])
  prev <- rowMeans(cnt[f, sB, drop = FALSE] > 0 | cnt[f, sA, drop = FALSE] > 0); mr <- colMeans(rel[c(sB, sA), f, drop = FALSE])
  keep <- vapply(f, named, TRUE) & prev >= PREV & mr >= MREL
  data.frame(level = lv, taxon = f[keep], prevalence = unname(prev[keep]), mean_rel_pct = 100 * unname(mr[keep]), stringsAsFactors = FALSE) }))
taxon_delta <- function(level, taxon) {             # CLR change; 0 when the taxon was undetected at both visits
  d <- D$clr[[level]][sA, taxon] - D$clr[[level]][sB, taxon]; cnt <- D$counts[[level]]
  d[cnt[taxon, sA] == 0 & cnt[taxon, sB] == 0] <- 0; unname(d) }
absent_both <- function(level, taxon) { cnt <- D$counts[[level]]; unname(cnt[taxon, sA] == 0 & cnt[taxon, sB] == 0) }
DX <- sapply(seq_len(nrow(TAXA)), function(i) taxon_delta(TAXA$level[i], TAXA$taxon[i]))
AB <- sapply(seq_len(nrow(TAXA)), function(i) absent_both(TAXA$level[i], TAXA$taxon[i]))
YD <- as.matrix(D$delta[W, VARS]); age <- subj[W, "Age"]; bmi <- D$before[W, "BMI"]; hiit <- as.numeric(ST == "HIIT")
say("exercisers n = %d; %d taxa x %d variables = %d pairs", n, nrow(TAXA), length(VARS), nrow(TAXA) * length(VARS))

## ---- statistics ----------------------------------------------------------------
# zscale(), exact_signflip() and partial_spearman_block() are defined in 00_setup.R (section 5b)
ZX <- apply(DX, 2, zscale); ZY <- apply(YD, 2, zscale)
p <- nrow(TAXA); q <- length(VARS)
AG <- lapply(c("n_used", "n_same", "A", "P_A", "C_w", "P_C_exact", "w_same", "w_tot"), function(x) matrix(NA_real_, p, q)); names(AG) <- c("n_used", "n_same", "A", "P_A", "C_w", "P_C_exact", "w_same", "w_tot")
for (j in seq_len(q)) { y <- YD[, j]; ok <- is.finite(y)
  for (t in seq_len(p)) {
    s <- sign(DX[, t]) * sign(y); u <- ok & s != 0 & !is.na(s); nu <- sum(u); su <- s[u]; w <- sqrt(ZX[u, t] * ZY[u, j])
    AG$n_used[t, j] <- nu; AG$n_same[t, j] <- sum(su > 0); AG$w_same[t, j] <- sum(w[su > 0]); AG$w_tot[t, j] <- sum(w)
    if (nu < MIN_USED) next
    AG$A[t, j] <- sum(su > 0) / nu; AG$P_A[t, j] <- stats::binom.test(sum(su > 0), nu, 0.5)$p.value
    AG$C_w[t, j] <- sum(su * w) / sum(w); AG$P_C_exact[t, j] <- exact_signflip(su, w)
  } }
PS3 <- partial_spearman_block(DX, YD, cbind(age, bmi, hiit))        # given age, baseline BMI and arm (used in the paper)
PS2 <- partial_spearman_block(DX, YD, cbind(age, bmi))              # given age and baseline BMI only (earlier version)

## ---- table ---------------------------------------------------------------------
ti <- rep(seq_len(p), times = q); vj <- rep(seq_len(q), each = p); bool <- function(x) ifelse(!is.na(x) & x, "True", "False")
T41 <- data.frame(level = TAXA$level[ti], taxon = TAXA$taxon[ti], prevalence = TAXA$prevalence[ti], mean_rel_pct = TAXA$mean_rel_pct[ti], variable = VARS[vj],
                  label = dic$Label[match(VARS[vj], dic$Variable)], domain = dic$Domain[match(VARS[vj], dic$Variable)], n = n,
                  n_used = AG$n_used[cbind(ti, vj)], n_same = AG$n_same[cbind(ti, vj)], A = AG$A[cbind(ti, vj)], P_A = AG$P_A[cbind(ti, vj)],
                  C_w = AG$C_w[cbind(ti, vj)], P_C_exact = AG$P_C_exact[cbind(ti, vj)], w_same = AG$w_same[cbind(ti, vj)], w_tot = AG$w_tot[cbind(ti, vj)],
                  rho_delta = PS3$rho[cbind(ti, vj)], P_delta = PS3$P[cbind(ti, vj)], rho_delta_ageBMI = PS2$rho[cbind(ti, vj)], P_delta_ageBMI = PS2$P[cbind(ti, vj)],
                  stringsAsFactors = FALSE)
T41$P_C <- T41$P_C_exact; .pf <- file.path(REF_DIR, "41_screen_pairs.tsv")
if (isTRUE(USE_PYTHON_SCREEN_P) && file.exists(.pf)) {
  ref <- read_tsv(.pf); i <- match(paste(T41$level, T41$taxon, T41$variable), paste(ref$level, ref$taxon, ref$variable)); stopifnot(!anyNA(i))
  T41$P_C <- ref$P_C[i]
  say("sign-flip P: Monte-Carlo values of the paper are used for selection; largest difference from the exact P = %.4f; P < 0.05 in %d (Monte Carlo) and %d (exact) pairs",
      max(abs(T41$P_C - T41$P_C_exact), na.rm = TRUE), sum(T41$P_C < 0.05, na.rm = TRUE), sum(T41$P_C_exact < 0.05, na.rm = TRUE))
} else say("sign-flip P: exact values are used for selection")
T41$assessable <- T41$n_used >= MIN_USED
a <- T41$assessable; T41$q_C <- NA_real_; T41$q_C[a] <- bh(T41$P_C[a]); T41$q_A <- NA_real_; T41$q_A[a] <- bh(T41$P_A[a]); T41$q_delta <- bh(T41$P_delta)
rank_min <- function(x) { r <- rank(x, ties.method = "min", na.last = "keep"); r[is.na(r)] <- sum(!is.na(x)) + 1; r }
T41$rank_C <- rank_min(T41$P_C); T41$rank_delta <- rank_min(T41$P_delta); T41$rank_consensus <- pmax(T41$rank_C, T41$rank_delta)
same <- !is.na(T41$C_w) & !is.na(T41$rho_delta) & sign(T41$C_w) == sign(T41$rho_delta)
cons <- same & !is.na(T41$P_C) & T41$P_C < SEL_P & !is.na(T41$P_delta) & T41$P_delta < SEL_P
cons_exact <- same & !is.na(T41$P_C_exact) & T41$P_C_exact < SEL_P & !is.na(T41$P_delta) & T41$P_delta < SEL_P
T41$same_sign <- bool(same); T41$consensus <- bool(cons); T41$consensus_exact <- bool(cons_exact)
T41$direction <- ifelse(!is.na(T41$C_w) & T41$C_w > 0, "same", "opposite")
T41$selected <- bool((!is.na(T41$P_C) & T41$P_C < SEL_P) | (!is.na(T41$P_delta) & T41$P_delta < SEL_P))
T41$assessable <- bool(a)
T41 <- T41[order(T41$rank_consensus), ]; rownames(T41) <- NULL
write_table(T41, "41_screen_pairs")
say("assessable %d; C_w P < 0.05: %d; delta-rho P < 0.05: %d; consensus: %d (with the exact sign-flip P: %d); smallest q: C_w %.3f, delta-rho %.3f",
    sum(a), sum(T41$P_C < SEL_P, na.rm = TRUE), sum(T41$P_delta[T41$assessable == "True"] < SEL_P, na.rm = TRUE), sum(cons), sum(cons_exact),
    min(T41$q_C, na.rm = TRUE), min(T41$q_delta, na.rm = TRUE))
saveRDS(list(T = T41, TAXA = TAXA, VARS = VARS, W = W, ST = ST, DX = DX, YD = YD, ZX = ZX, ZY = ZY, AB = AB, age = age, bmi = bmi, hiit = hiit),
        file.path(OUT_DIR, "_screen.rds"))
say("13_screen.R finished")
