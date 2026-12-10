#==============================================================================#
#  16_kleb_copro.R  -  insulin change by baseline carriage of Klebsiella and Coprobacillus (Fig. 4E)
#  (R counterpart of the table part of p64_kleb_copro_insulin.py)
#
#  Carriage = detected at baseline in the rarefied table. Insulin change (week 12 minus baseline)
#  is compared between carriers and non-carriers among the 28 exercisers (Mann-Whitney), and among
#  women carrying neither, one or both taxa (Kruskal-Wallis; each group against "neither").
#  An adjusted contrast (change ~ carriage + baseline insulin + baseline BMI) is given because
#  carriers started with higher insulin.
#  Mann-Whitney P values follow scipy: exact when a group has <= 8 women and there are no ties.
#  Output: 64_kleb_copro_insulin.tsv, _kleb_copro.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage4.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); subj <- D$subj; ids <- rownames(subj); GRP <- subj$Group; EX <- GRP != "Control"
TX <- list(K = c("Genus", "Klebsiella_724518"), C = c("Species", "Coprobacillus cateniformis"))
det <- function(x, pre) unname(D$rare[[x[1]]][x[2], paste0(pre, ids)] > 0)
KB <- det(TX$K, "B"); KA <- det(TX$K, "A"); CB <- det(TX$C, "B"); CA <- det(TX$C, "A")
YB <- D$before[ids, "Insulin"]; DY <- D$delta[ids, "Insulin"]; BMI <- D$before[ids, "BMI"]
mwu_scipy <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]; if (!length(x) || !length(y)) return(NA_real_)
  exact <- min(length(x), length(y)) <= 8 && !anyDuplicated(c(x, y))
  suppressWarnings(stats::wilcox.test(x, y, exact = exact, correct = TRUE, digits.rank = Inf)$p.value) }
ols_term <- function(y, X) { f <- summary(stats::lm(y ~ X))$coefficients; c(beta = f[2, 1], P = f[2, 4]) }
rows <- list(); rec <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
for (k in names(TX)) { car <- if (k == "K") KB else CB; t <- TX[[k]][2]
  rec(taxon = t, analysis = "baseline insulin, all 43", group = NA, n_carrier = sum(car), n_non = sum(!car), median_carrier = stats::median(YB[car]), median_non = stats::median(YB[!car]),
      mean_carrier = mean(YB[car]), mean_non = mean(YB[!car]), P = mwu_scipy(YB[car], YB[!car]), beta_adj = NA, P_adj = NA, P_global = NA)
  o <- ols_term(DY[EX], cbind(as.numeric(car[EX]), YB[EX], BMI[EX]))
  rec(taxon = t, analysis = "delta insulin, exercisers", group = NA, n_carrier = sum(car & EX), n_non = sum(!car & EX), median_carrier = stats::median(DY[car & EX]), median_non = stats::median(DY[!car & EX]),
      mean_carrier = mean(DY[car & EX]), mean_non = mean(DY[!car & EX]), P = mwu_scipy(DY[car & EX], DY[!car & EX]), beta_adj = o[["beta"]], P_adj = o[["P"]], P_global = NA)
  rec(taxon = t, analysis = "delta insulin, controls", group = NA, n_carrier = sum(car & !EX), n_non = sum(!car & !EX), median_carrier = stats::median(DY[car & !EX]), median_non = stats::median(DY[!car & !EX]),
      mean_carrier = mean(DY[car & !EX]), mean_non = mean(DY[!car & !EX]), P = if (sum(car & !EX) >= 3) mwu_scipy(DY[car & !EX], DY[!car & !EX]) else NA, beta_adj = NA, P_adj = NA, P_global = NA)
}
NCAR <- KB + CB
SETS <- list("4 groups" = list(Neither = !KB & !CB, "Klebsiella only" = KB & !CB, "Coprobacillus only" = !KB & CB, Both = KB & CB),
             "3 groups" = list(Neither = NCAR == 0, One = NCAR == 1, Both = NCAR == 2), "2 groups" = list(Neither = NCAR == 0, "At least one" = NCAR >= 1))
for (nm in names(SETS)) { G <- lapply(SETS[[nm]], function(m) DY[m & EX])
  pk <- if (length(G) > 2) stats::kruskal.test(G)$p.value else mwu_scipy(G[[1]], G[[2]])
  for (g in names(G)) rec(taxon = "Klebsiella + Coprobacillus", analysis = paste0("delta insulin, exercisers, ", nm), group = g, n_carrier = length(G[[g]]), n_non = NA,
                          median_carrier = stats::median(G[[g]]), median_non = NA, mean_carrier = mean(G[[g]]), mean_non = NA,
                          P = if (g != "Neither") mwu_scipy(G[[g]], G[[1]]) else NA, beta_adj = NA, P_adj = NA, P_global = pk)
  if (nm == "3 groups") rec(taxon = "Klebsiella + Coprobacillus", analysis = "delta insulin, exercisers, 3 groups", group = "One vs Both", n_carrier = length(G[[3]]), n_non = NA, median_carrier = NA, median_non = NA,
                            mean_carrier = NA, mean_non = NA, P = mwu_scipy(G[[2]], G[[3]]), beta_adj = NA, P_adj = NA, P_global = NA)
}
o <- ols_term(DY[EX], cbind(NCAR[EX], YB[EX], BMI[EX]))
rec(taxon = "Klebsiella + Coprobacillus", analysis = "trend: \u0394 insulin ~ number carried + baseline insulin + BMI (exercisers)", group = NA, n_carrier = sum(EX), n_non = NA, median_carrier = NA, median_non = NA,
    mean_carrier = NA, mean_non = NA, P = NA, beta_adj = o[["beta"]], P_adj = o[["P"]], P_global = NA)
KC <- do.call(rbind, rows); write_table(KC, "64_kleb_copro_insulin")
saveRDS(list(KC = KC, KB = KB, KA = KA, CB = CB, CA = CA, NCAR = NCAR, DY = DY, YB = YB, EX = EX, GRP = GRP), file.path(OUT_DIR, "_kleb_copro.rds"))
print(KC[KC$analysis == "delta insulin, exercisers" | grepl("3 groups", KC$analysis), c("taxon", "group", "n_carrier", "n_non", "median_carrier", "median_non", "P", "P_global")], row.names = FALSE)
say("lost by week 12 among baseline carriers (exercisers): Klebsiella %d of %d, Coprobacillus %d of %d", sum(KB & !KA & EX), sum(KB & EX), sum(CB & !CA & EX), sum(CB & EX))
say("16_kleb_copro.R finished")
