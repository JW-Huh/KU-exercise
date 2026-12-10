#==============================================================================#
#  19_network_edges.R  -  edges, their fate in controls, modules, and group contrasts (Fig. 5)
#  (R counterpart of the table parts of p73_network_variants.py, p75_signed_modules.py and p65_fig5_control_contrast.py)
#
#  A. Network of the exercisers: edges with selection stability theta >= 0.47; nodes without an edge are dropped.
#  B. Fate of every edge in the control network (controls fitted with their own penalty):
#       lost      theta in controls < 0.2
#       weakened  0.2 <= theta < 0.5, same sign
#       retained  theta >= 0.5, same sign
#       reversed  not lost, opposite sign
#     The sign of an edge is its sign in the subsample fits of each group (18_network_fit.R), not the sign of the
#     coefficient of the fit to all women, which is exactly zero for some edges.
#     maintained = retained or weakened. Counted by kind of edge (taxon-clinical, taxon-taxon, clinical-clinical).
#  C. Modules by signed modularity (Gomez 2009; Traag & Bruggeman 2009): edge weight = theta, positive edges
#     are rewarded inside a module and negative edges between modules. Louvain moves with 20 random starts;
#     the resolution is lowered from 1 until at most five modules of >= 3 nodes remain; if more remain at the lowest
#     resolution, the smallest module is merged with the module with which it shares the largest net positive weight.
#  D. The 30 key pairs of Fig. 4A in both groups: Spearman correlation of the two changes among carriers,
#     exercisers vs controls compared by Fisher's z test; also for all women (change = 0 when undetected at both visits).
#
#  Output: 73_edge_fate_species_theta0.47.tsv, 73_modules_species_theta0.47.tsv, 80_network_fate_by_kind_species.tsv,
#          65_fig5_control_contrast.tsv, _network_edges.rds
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage5.R).")
D <- readRDS(file.path(OUT_DIR, "_data.rds")); NW <- readRDS(file.path(OUT_DIR, "_network.rds")); CAR <- readRDS(file.path(OUT_DIR, "_carriers.rds"))
THETA_MIN <- 0.47; LOST_AT <- 0.2; KEEP_AT <- 0.5; MAX_MOD <- 5; MIN_SIZE <- 3; RESTARTS <- 20
NAMES <- NW$NAMES; KIND <- NW$KIND; dic <- D$dic
th <- NW$NET$exercisers$theta; be <- NW$NET$exercisers$beta; tho <- NW$NET$controls$theta; beo <- NW$NET$controls$beta
sg <- NW$NET$exercisers$sign; sgo <- NW$NET$controls$sign                 # sign of every pair in the subsample fits

## ---- A, B. edges and their fate ---------------------------------------------------
iu <- which(upper.tri(th) & th >= THETA_MIN - 1e-9, arr.ind = TRUE); iu <- iu[order(iu[, 1], iu[, 2]), , drop = FALSE]
ekind <- function(a, b) ifelse(KIND[a] == "taxon" & KIND[b] == "taxon", "taxon\u2013taxon", ifelse(KIND[a] == "clinical" & KIND[b] == "clinical", "clinical\u2013clinical", "taxon\u2013clinical"))
E <- data.frame(u = NAMES[iu[, 1]], v = NAMES[iu[, 2]], stringsAsFactors = FALSE); E$kind <- unname(ekind(E$u, E$v))
E$theta_ref <- th[iu]; E$beta_ref <- be[iu]; E$sign_ref <- sg[iu]; E$sign_ref[E$sign_ref == 0] <- ifelse(E$beta_ref[E$sign_ref == 0] >= 0, 1, -1)
E$theta_other <- tho[iu]; E$beta_other <- beo[iu]; E$sign_other <- sgo[iu]; E$sign_other[E$sign_other == 0] <- sign(E$beta_other[E$sign_other == 0])
E$change <- E$sign_ref * (E$beta_other - E$beta_ref)
E$fate <- ifelse(E$theta_other < LOST_AT, "lost", ifelse(E$theta_other < KEEP_AT, "weakened", "retained"))
E$fate[E$fate != "lost" & E$sign_other != 0 & E$sign_other != E$sign_ref] <- "reversed"
E$maintained <- ifelse(E$fate %in% c("retained", "weakened"), "True", "False")
write_table(E, "73_edge_fate_species_theta0.47")
nodes <- sort(unique(c(E$u, E$v)), method = "radix")
FK <- do.call(rbind, lapply(c("clinical\u2013clinical", "taxon\u2013clinical", "taxon\u2013taxon", "all"), function(k) { x <- if (k == "all") E else E[E$kind == k, ]
  data.frame(kind = k, lost = sum(x$fate == "lost"), retained = sum(x$fate == "retained"), reversed = sum(x$fate == "reversed"), weakened = sum(x$fate == "weakened"),
             all = nrow(x), maintained = sum(x$maintained == "True")) }))
write_table(FK, "80_network_fate_by_kind_species")
ut <- upper.tri(th); Kc <- sum(tho[ut] >= LOST_AT); k_ov <- sum(E$theta_other >= LOST_AT)
say("network of the exercisers at theta >= %.2f: %d nodes (%d taxa, %d clinical), %d edges", THETA_MIN, length(nodes), sum(KIND[nodes] == "taxon"), sum(KIND[nodes] == "clinical"), nrow(E))
print(FK, row.names = FALSE)
say("edges also present in controls (theta >= 0.2): %d of %d; expected by chance %.1f; hypergeometric P = %.2g", k_ov, nrow(E), nrow(E) * Kc / sum(ut),
    stats::phyper(k_ov - 1, Kc, sum(ut) - Kc, nrow(E), lower.tail = FALSE))
tc <- FK[FK$kind == "taxon\u2013clinical", ]; wd <- FK[FK$kind %in% c("taxon\u2013taxon", "clinical\u2013clinical"), ]
ft <- stats::fisher.test(matrix(c(tc$maintained, tc$all - tc$maintained, sum(wd$maintained), sum(wd$all) - sum(wd$maintained)), 2))
say("maintained in controls: taxon-clinical %d of %d vs within-domain %d of %d; Fisher exact P = %.2g", tc$maintained, tc$all, sum(wd$maintained), sum(wd$all), ft$p.value)

## ---- C. signed modules ---------------------------------------------------------------
Wp <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes)); Wn <- Wp
for (i in seq_len(nrow(E))) { if (E$sign_ref[i] > 0) Wp[E$u[i], E$v[i]] <- Wp[E$v[i], E$u[i]] <- E$theta_ref[i] else Wn[E$u[i], E$v[i]] <- Wn[E$v[i], E$u[i]] <- E$theta_ref[i] }
signed_Q <- function(Wp, Wn, comm, gamma = 1) {
  kp <- rowSums(Wp); kn <- rowSums(Wn); mp <- max(sum(Wp) / 2, 1e-12); mn <- max(sum(Wn) / 2, 1e-12); same <- outer(comm, comm, "==")
  qp <- if (sum(Wp) > 0) sum((Wp - gamma * outer(kp, kp) / (2 * mp)) * same) else 0
  qn <- if (sum(Wn) > 0) sum((Wn - gamma * outer(kn, kn) / (2 * mn)) * same) else 0
  (qp - qn) / (2 * mp + 2 * mn)
}
local_moving <- function(Wp, Wn, comm, gamma) {
  n <- length(comm); kp <- rowSums(Wp); kn <- rowSums(Wn); mp <- max(sum(Wp) / 2, 1e-12); mn <- max(sum(Wn) / 2, 1e-12); idx <- seq_len(n)
  Kp <- numeric(n); Kn <- numeric(n); for (i in idx) { Kp[comm[i]] <- Kp[comm[i]] + kp[i]; Kn[comm[i]] <- Kn[comm[i]] + kn[i] }
  improved <- TRUE; moved <- FALSE
  while (improved) { improved <- FALSE
    for (i in sample.int(n)) {
      ci <- comm[i]; Kp[ci] <- Kp[ci] - kp[i]; Kn[ci] <- Kn[ci] - kn[i]
      cands <- sort(unique(c(ci, comm[(Wp[i, ] > 0 | Wn[i, ] > 0) & idx != i])))
      g <- vapply(cands, function(cc) { m <- comm == cc & idx != i
        (sum(Wp[i, m]) - gamma * kp[i] * Kp[cc] / (2 * mp)) - (sum(Wn[i, m]) - gamma * kn[i] * Kn[cc] / (2 * mn)) }, 1)
      best <- ci; bg <- g[cands == ci]; empties <- setdiff(idx, comm[-i])
      if (max(g) > bg + 1e-12) { best <- cands[which.max(g)]; bg <- max(g) }
      if (0 > bg + 1e-12 && length(empties)) { best <- if (ci %in% empties) ci else empties[1]; bg <- 0 }
      comm[i] <- best; Kp[best] <- Kp[best] + kp[i]; Kn[best] <- Kn[best] + kn[i]
      if (best != ci) { improved <- TRUE; moved <- TRUE }
    } }
  list(comm = comm, moved = moved)
}
refine <- function(Wp, comm) {                          # split a module into the parts connected by its positive edges
  out <- integer(length(comm)); nxt <- 0L
  for (cc in sort(unique(comm))) { idx <- which(comm == cc); seen <- rep(FALSE, length(idx))
    for (s in seq_along(idx)) if (!seen[s]) { nxt <- nxt + 1L; q <- s; seen[s] <- TRUE
      while (length(q)) { a <- q[1]; q <- q[-1]; nb <- which(Wp[idx[a], idx] > 0 & !seen); seen[nb] <- TRUE; q <- c(q, nb) }
      out[idx[seen & out[idx] == 0]] <- nxt } }
  out
}
signed_louvain <- function(Wp, Wn, gamma, seed, levels = 10) {
  set.seed(seed); n <- nrow(Wp); node_comm <- seq_len(n); Ap <- Wp; An <- Wn; members <- as.list(seq_len(n))
  for (lv in seq_len(levels)) {
    r <- local_moving(Ap, An, seq_len(nrow(Ap)), gamma); comm <- match(r$comm, sort(unique(r$comm)))
    for (g in seq_along(members)) node_comm[members[[g]]] <- comm[g]
    if (!r$moved) break
    k <- max(comm); P <- matrix(0, nrow(Ap), k); P[cbind(seq_len(nrow(Ap)), comm)] <- 1
    Ap <- t(P) %*% Ap %*% P; An <- t(P) %*% An %*% P; members <- lapply(seq_len(k), function(cc) which(node_comm == cc))
  }
  refine(Wp, node_comm)
}
merge_small <- function(Wp, comm, min_size = MIN_SIZE) {
  for (it in 1:10) { sizes <- tabulate(comm); big <- which(sizes >= min_size); changed <- FALSE
    for (i in seq_along(comm)) { if (sizes[comm[i]] >= min_size) next
      w <- vapply(big, function(b) sum(Wp[i, comm == b]), 1)
      if (length(w) && any(w > 0)) { b <- big[which.max(w)]; if (b != comm[i]) { comm[i] <- b; changed <- TRUE } } }
    if (!changed) break }
  sizes <- tabulate(comm); big <- which(sizes >= min_size); ord <- big[order(-sizes[big])]; m <- match(comm, ord); m[is.na(m)] <- 0L; m     # 0 = unassigned
}
signed_modules <- function(Wp, Wn) {
  for (g in c(1, 0.9, 0.8, 0.7, 0.6, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1)) {
    best <- NULL; bq <- -Inf
    for (s in seq_len(RESTARTS)) { cm <- signed_louvain(Wp, Wn, g, seed = s - 1); q <- signed_Q(Wp, Wn, cm, g); if (q > bq) { best <- cm; bq <- q } }
    mem <- merge_small(Wp, best); if (length(setdiff(unique(mem), 0)) <= MAX_MOD) break
  }
  # still more than MAX_MOD modules at the lowest resolution: the smallest module is merged with the module with which it shares the
  # largest net positive weight (positive minus negative), while such a module exists (as in p75_signed_modules.py)
  repeat { ids <- sort(setdiff(unique(mem), 0)); if (length(ids) <= MAX_MOD) break
    mods <- ids[order(vapply(ids, function(m) sum(mem == m), 1))]; merged <- FALSE      # ascending size, ties by module number
    for (m in mods) { others <- setdiff(ids, m); nw <- vapply(others, function(o) sum(Wp[mem == m, mem == o]) - sum(Wn[mem == m, mem == o]), 1)
      if (any(nw > 0)) { mem[mem == m] <- others[which.max(nw)]; merged <- TRUE; break } }
    if (!merged) break }
  sz <- table(mem[mem > 0]); ord <- as.integer(names(sz))[order(-as.integer(sz))]; mem <- ifelse(mem > 0, match(mem, ord), 0L)      # modules numbered by size
  lab <- mem; lab[lab == 0] <- max(lab) + seq_len(sum(lab == 0))
  list(mem = mem, gamma = g, Q = signed_Q(Wp, Wn, lab, 1))
}
SM <- signed_modules(Wp, Wn); mem <- setNames(SM$mem, nodes)
deg <- function(k) vapply(nodes, function(v) { nb <- c(E$v[E$u == v], E$u[E$v == v]); as.numeric(if (is.null(k)) length(nb) else sum(KIND[nb] == k)) }, 1)
NT <- data.frame(node = nodes, kind = unname(KIND[nodes]), label = ifelse(KIND[nodes] == "clinical", dic$Label[match(nodes, dic$Variable)], nodes),
                 module = ifelse(mem > 0, paste0("M", mem), "unassigned"), degree = deg(NULL), degree_clinical = deg("clinical"), degree_taxon = deg("taxon"), stringsAsFactors = FALSE)
write_table(NT, "73_modules_species_theta0.47")
say("signed modules: %d modules at resolution %.2f, signed Q = %.3f; sizes: %s", length(setdiff(unique(mem), 0)), SM$gamma, SM$Q, paste(names(table(NT$module)), table(NT$module), sep = " = ", collapse = ", "))
for (m in sort(setdiff(unique(NT$module), "unassigned"))) say("  %s clinical: %s", m, paste(NT$label[NT$module == m & NT$kind == "clinical"], collapse = ", "))

## ---- D. key pairs in exercisers and controls -------------------------------------------
subj <- D$subj; ids <- rownames(subj); EX <- subj$Group != "Control"; U <- CAR$U[CAR$U$key <= 30, ]
pair_data <- function(lv, t, v) { C <- D$clr[[lv]]; cnt <- D$counts[[lv]]; sA <- paste0("A", ids); sB <- paste0("B", ids)
  dx <- unname(C[sA, t] - C[sB, t]); dx[cnt[t, sA] == 0 & cnt[t, sB] == 0] <- NA; list(dx = dx, dy = D$delta[ids, v]) }
spear <- function(x, y) { k <- is.finite(x) & is.finite(y); if (sum(k) < 6) return(c(NA, NA, sum(k)))
  ct <- suppressWarnings(stats::cor.test(x[k], y[k], method = "spearman", exact = FALSE)); c(unname(ct$estimate), ct$p.value, sum(k)) }
fisher_z <- function(a, b) 2 * stats::pnorm(-abs((atanh(a[1]) - atanh(b[1])) / sqrt(1 / (a[3] - 3) + 1 / (b[3] - 3))))
FZ <- do.call(rbind, lapply(seq_len(nrow(U)), function(i) { d <- pair_data(U$level[i], U$taxon[i], U$variable[i])
  a <- spear(d$dx[EX], d$dy[EX]); b <- spear(d$dx[!EX], d$dy[!EX])                       # carriers only
  x0 <- d$dx; x0[is.na(x0)] <- 0; a0 <- spear(x0[EX], d$dy[EX]); b0 <- spear(x0[!EX], d$dy[!EX])   # all women (change = 0 when undetected at both visits)
  data.frame(key = U$key[i], level = U$level[i], taxon = U$taxon[i], variable = U$variable[i], n_ex = a[3], rho_ex = a[1], P_rho_ex = a[2], n_ctrl = b[3], rho_ctrl = b[1], P_rho_ctrl = b[2],
             d_rho = a[1] - b[1], P_d_rho = fisher_z(a, b), n_ex_all = a0[3], rho_ex_all = a0[1], n_ctrl_all = b0[3], rho_ctrl_all = b0[1], P_d_rho_all = fisher_z(a0, b0), stringsAsFactors = FALSE) }))
write_table(FZ, "65_fig5_control_contrast")
print(utils::head(FZ[order(FZ$P_d_rho), c("key", "taxon", "variable", "rho_ex", "n_ex", "rho_ctrl", "n_ctrl", "P_d_rho", "rho_ex_all", "rho_ctrl_all", "P_d_rho_all")], 8), row.names = FALSE, digits = 3)
saveRDS(list(E = E, NT = NT, FK = FK, mem = mem, SM = SM, FZ = FZ, nodes = nodes, THETA_MIN = THETA_MIN), file.path(OUT_DIR, "_network_edges.rds"))
say("19_network_edges.R finished")
