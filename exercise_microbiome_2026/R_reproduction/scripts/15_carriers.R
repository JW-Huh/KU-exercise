#==============================================================================#
#  15_carriers.R  -  statistics among carriers, and the pairs shown in Fig. 4
#  (R counterpart of the table parts of p58_carriers_only_arrows.py and p59_carriers_union_arrows.py)
#
#  A woman in whom the taxon was undetected at both visits has no change to speak of. For the pairs
#  that are displayed, delta-rho is therefore re-estimated without these women ("carriers only").
#  C_w is unaffected (such a woman already has weight 0).
#    consensus_c   C_w sign-flip P < 0.05 and carriers-only delta-rho P < 0.05, same sign
#  The displayed set (59_arrows_union) = the 15 + 15 strongest consensus pairs of each sign, two pairs
#  shown in earlier versions of the figure, and the pairs that enter the carriers-only top 30.
#  Output: 58_screen_carriers_only.tsv, 59_arrows_union.tsv, _carriers.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage4.R).")
S <- readRDS(file.path(OUT_DIR, "_screen.rds")); T41 <- S$T; TAXA <- S$TAXA; VARS <- S$VARS
DXn <- S$DX; DXn[S$AB] <- NA
PSc <- partial_spearman_block(DXn, S$YD, cbind(S$age, S$bmi, S$hiit))
ti <- match(paste(T41$level, T41$taxon), paste(TAXA$level, TAXA$taxon)); vj <- match(T41$variable, VARS)
T41$rho_delta_c <- PSc$rho[cbind(ti, vj)]; T41$P_delta_c <- PSc$P[cbind(ti, vj)]; T41$n_delta_c <- PSc$n[cbind(ti, vj)]; T41$n_never <- colSums(S$AB)[ti]
cc <- T41$assessable == "True" & !is.na(T41$P_C) & T41$P_C < 0.05 & !is.na(T41$P_delta_c) & T41$P_delta_c < 0.05 & sign(T41$C_w) == sign(T41$rho_delta_c)
T41$consensus_c <- ifelse(!is.na(cc) & cc, "True", "False")
write_table(T41[order(T41$P_C), ], "58_screen_carriers_only")
A <- T41[T41$assessable == "True", ]
say("delta-rho P < 0.05: all women %d -> carriers only %d; consensus %d -> %d", sum(A$P_delta < 0.05, na.rm = TRUE), sum(A$P_delta_c < 0.05, na.rm = TRUE),
    sum(T41$consensus == "True"), sum(T41$consensus_c == "True"))
top30 <- function(X, pcol) { X$diag <- -log10(X$P_C) - log10(X[[pcol]]); X <- X[order(-X$diag), ]
  X <- rbind(utils::head(X[X$C_w > 0, ], 15), utils::head(X[X$C_w < 0, ], 15)); X[order(-X$diag), ] }
L <- top30(T41[T41$consensus_c == "True", ], "P_delta_c"); old <- top30(T41[T41$consensus == "True", ], "P_delta")
key <- function(X) paste(X$level, X$taxon, X$variable, sep = "|")
keys <- key(old); src <- rep("previous Fig. 4A key", length(keys))
extra <- rbind(data.frame(k = "Species|Lachnospira eligens|Glucose", s = "Fig. 4B (g)"), data.frame(k = "Species|Faecalibacterium prausnitzii_C_71358|LDL", s = "Fig. 4B (d)"),
               data.frame(k = key(L), s = "new carriers-only top 30"))
for (i in seq_len(nrow(extra))) if (!(extra$k[i] %in% keys)) { keys <- c(keys, extra$k[i]); src <- c(src, extra$s[i]) }
U <- T41[match(keys, key(T41)), ]; U$source <- src; U$key <- seq_len(nrow(U)); U$P_exact <- U$P_C_exact
U <- U[, c("key", "source", "level", "taxon", "variable", "n_used", "n_same", "C_w", "P_exact", "n_never", "rho_delta_c", "P_delta_c", "n_delta_c", "consensus_c", "rho_delta", "P_delta")]
rownames(U) <- NULL; write_table(U, "59_arrows_union")
saveRDS(list(T = T41, L = L, U = U), file.path(OUT_DIR, "_carriers.rds"))
print(utils::head(U[, c("key", "taxon", "variable", "n_same", "n_used", "C_w", "P_exact", "rho_delta_c", "P_delta_c")], 12), row.names = FALSE)
say("15_carriers.R finished: %d displayed pairs", nrow(U))
