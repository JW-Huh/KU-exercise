#==============================================================================#
#  12_figure3_panels.R  -  Figure 3 panels drawn from the results of 08-11
#
#    Fig3A  co-occurrence (SparCC, below the diagonal) and co-change (Spearman of 12-week CLR changes,
#           above the diagonal) of the prevalent species, ordered by the dendrogram; side tiles: cluster,
#           reported SCFA product, and exercise-vs-control difference (baseline-adjusted, log2 units)
#    Fig3B  literature-defined taxon sets among the members of each cluster
#    Fig3C  cluster scores at week 12 (mean robust CLR of the members) by arm; Mann-Whitney P
#    FigS1  dendrogram of the prevalent species (Supplementary Fig. S1)
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage3.R).")
D3 <- readRDS(file.path(OUT_DIR, "_data.rds")); CLU <- readRDS(file.path(OUT_DIR, "_clusters.rds")); CO <- readRDS(file.path(OUT_DIR, "_cochange.rds"))
CSC <- readRDS(file.path(OUT_DIR, "_cluster_scores.rds")); DA <- readRDS(file.path(OUT_DIR, "_taxa.rds"))
CLUSTER_COL <- c(C1 = "#0F8B8D", C2 = "#4A5DAC", C3 = "#B5307F", C4 = "#8A6D3B", C5 = "#555555", unassigned = "#BBBBBB")
SCFA_COL <- c(butyrate = "#1B7837", propionate = "#7B3294")
# species label without the numeric suffixes of GTDB (Blautia_A_141781 obeum -> Blautia obeum)
clean_name <- function(x) gsub("_[A-Z](?=[ _]|$)", "", gsub("_[0-9]{4,}", "", x), perl = TRUE)

## ---- Fig. 3A ----------------------------------------------------------------
draw_mirror <- function(label_size = 1.25) {
  ord <- CLU$leaf_order; n <- length(ord); lab <- CLU$labels[ord]
  M <- CLU$R[ord, ord]; U <- CO$Rch[ord, ord]; M[upper.tri(M)] <- U[upper.tri(U)]; diag(M) <- NA
  d <- data.frame(x = rep(seq_len(n), each = n), y = n + 1 - rep(seq_len(n), times = n), r = as.vector(M))   # row 1 at the top
  ex <- DA[DA$level == "Species", ]; ex <- ex[match(ord, ex$feature), ]
  side <- rbind(data.frame(x = n + 2, y = n:1, key = lab, kind = "cluster"),
                data.frame(x = n + 3.2, y = n:1, key = CLU$table$scfa[match(ord, CLU$table$taxon)], kind = "scfa"))
  side <- side[!is.na(side$key), ]
  fc <- data.frame(x = n + 4.4, y = n:1, v = pmax(pmin(ex$est_Ex_vs_C / log(2), 2), -2),
                   mark = ifelse(ex$P_Ex_vs_C < 0.01, "\u25cf", ifelse(ex$P_Ex_vs_C < 0.05, "\u25cb", ifelse(ex$P_Ex_vs_C < 0.1, "*", ""))))
  runs <- rle(unname(lab)); end <- cumsum(runs$lengths); start <- end - runs$lengths + 1
  box <- data.frame(xmin = start - 0.5, xmax = end + 0.5, ymin = n + 1 - end - 0.5, ymax = n + 1 - start + 0.5, cl = runs$values)
  box <- box[box$cl != "unassigned", ]
  ggplot() +
    geom_tile(data = d, aes(x, y, fill = r)) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.6, 0.6), oob = scales::squish, na.value = "grey92",
                         name = "below: SparCC r\nabove: co-change \u03c1") +
    geom_rect(data = box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, colour = "black", linewidth = 0.35) +
    geom_text(data = box, aes((xmin + xmax) / 2, ymax + 1.2, label = cl, colour = cl), size = 2.3, fontface = "bold", show.legend = FALSE) +
    ggnewscale_tile(side, CLUSTER_COL, SCFA_COL) +
    geom_point(data = fc, aes(x, y, size = abs(v)), shape = 22, fill = ifelse(fc$v > 0, "#1B7837", "#B2182B"), colour = NA, show.legend = FALSE) +
    geom_text(data = fc[fc$mark != "", ], aes(x + 1.3, y, label = mark), size = 1.4) +
    scale_size_area(max_size = 1.6) +
    scale_y_continuous(breaks = n:1, labels = clean_name(ord), expand = expansion(add = c(0.5, 2.5))) +
    scale_x_continuous(breaks = c(n + 2, n + 3.2, n + 4.4), labels = c("cluster", "SCFA", "Ex\u2013C"), expand = expansion(add = c(0.5, 2))) +
    coord_equal(clip = "off") + labs(x = NULL, y = NULL) +
    theme(axis.text.y = element_text(size = label_size * 2.845, face = "italic"), axis.text.x = element_text(size = 4.5, angle = 90, hjust = 1, vjust = 0.5),
          axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "right", legend.key.size = unit(3, "mm"))
}
# side tiles drawn with fixed colours (no second fill scale needed)
ggnewscale_tile <- function(side, ccol, scol) {
  col <- ifelse(side$kind == "cluster", ccol[side$key], scol[side$key])
  list(annotate("tile", x = side$x, y = side$y, width = 1, height = 1, fill = unname(col)),
       scale_colour_manual(values = ccol))
}

## ---- Fig. 3B ----------------------------------------------------------------
draw_membership <- function() {
  m <- CSC$MB; m$row <- factor(m$row, levels = rev(unique(m$row)))
  ggplot(m, aes(cluster, row)) +
    geom_point(data = m[m$n_species > 0, ], aes(size = share, fill = cluster), shape = 21, stroke = 0.25, alpha = 0.85) +
    geom_text(data = m[m$n_species > 0, ], aes(label = n_species), size = 1.9, fontface = "bold", colour = "white") +
    geom_text(data = m[m$n_species == 0, ], label = "\u2013", size = 2.2, colour = "#999999") +
    geom_text(data = m[m$n_species > 0, ], aes(label = sprintf("%.1f%%", mean_aggregate_rel_pct)), size = 1.8, nudge_x = 0.36, hjust = 0, colour = "#333333") +
    scale_size_area(max_size = 9, name = "share of the\ncluster's species") + scale_fill_manual(values = CLUSTER_COL, guide = "none") +
    scale_x_discrete(labels = function(x) sprintf("%s\n(n = %d)", x, m$n_cluster[match(x, m$cluster)]), expand = expansion(add = c(0.5, 0.9))) +
    labs(x = NULL, y = NULL, caption = "number: member species in the set; %: their summed mean relative abundance") +
    theme(legend.position = "right", plot.caption = element_text(size = 5))
}

## ---- Fig. 3C ----------------------------------------------------------------
draw_cluster_scores <- function(score = CSC$MAIN_SCORE) {
  subj <- D3$subj; ids <- rownames(subj); sA <- paste0("A", ids)
  d <- do.call(rbind, lapply(names(CSC$SC), function(cc) data.frame(facet = sprintf("%s (%d species)", cc, length(CSC$MEM[[cc]])), cl = cc,
                                                                    Group = factor(subj$Group, levels = GROUPS), value = CSC$SC[[cc]][sA, score])))
  rg <- do.call(rbind, lapply(split(d, d$cl), function(x) data.frame(cl = x$cl[1], facet = x$facet[1], top = max(x$value), span = diff(range(x$value)))))
  pw <- CSC$PW; i <- match(pw$cluster, rg$cl); pw$facet <- rg$facet[i]; pw$top <- rg$top[i]; pw$span <- rg$span[i]
  pos <- list("MICT vs Control" = c(1, 2, 0.08), "HIIT vs MICT" = c(2, 3, 0.20), "HIIT vs Control" = c(1, 3, 0.32))
  pw$x0 <- vapply(pw$comparison, function(k) pos[[k]][1], 1); pw$x1 <- vapply(pw$comparison, function(k) pos[[k]][2], 1)
  pw$y <- pw$top + vapply(pw$comparison, function(k) pos[[k]][3], 1) * pw$span; pw$label <- fmt_p(pw$P_MWU)
  set.seed(1)
  ggplot(d, aes(Group, value, colour = Group)) +
    geom_boxplot(aes(fill = Group), alpha = 0.25, width = 0.55, outlier.shape = NA, linewidth = 0.3) +
    geom_jitter(width = 0.16, height = 0, size = 0.7, alpha = 0.85) +
    geom_segment(data = pw, aes(x = x0, xend = x1, y = y, yend = y), colour = "black", linewidth = 0.25, inherit.aes = FALSE) +
    geom_text(data = pw, aes((x0 + x1) / 2, y + 0.035 * span, label = label), size = 1.8, colour = "black", inherit.aes = FALSE) +
    facet_wrap(~facet, scales = "free_y") +
    scale_colour_manual(values = COL[GROUPS]) + scale_fill_manual(values = COL[GROUPS]) +
    labs(x = NULL, y = "Cluster score at week 12\n(mean robust CLR of the members)") + theme(legend.position = "none", strip.text = element_text(face = "bold"))
}

## ---- Supplementary Fig. S1 --------------------------------------------------
# Dendrogram of the Ward clustering with the leaves coloured by cluster (drawn from the hclust merge heights).
draw_dendrogram <- function() {
  Dm <- sqrt(pmax(2 * (1 - CLU$R), 0)); diag(Dm) <- 0; hc <- stats::hclust(stats::as.dist(Dm), method = "ward.D2")
  ord <- CLU$leaf_order; n <- length(ord); xpos <- setNames(seq_len(n), ord); lab <- rownames(CLU$R)
  node_x <- numeric(n - 1); node_h <- hc$height; seg <- list()
  for (i in seq_len(n - 1)) {
    ch <- hc$merge[i, ]; cx <- vapply(ch, function(cc) if (cc < 0) xpos[[lab[-cc]]] else node_x[cc], 1); chh <- vapply(ch, function(cc) if (cc < 0) 0 else node_h[cc], 1)
    node_x[i] <- mean(cx)
    seg[[i]] <- data.frame(x = c(cx[1], cx[2], cx[1]), xend = c(cx[1], cx[2], cx[2]), y = c(chh[1], chh[2], node_h[i]), yend = rep(node_h[i], 3))
  }
  seg <- do.call(rbind, seg); leaf <- data.frame(x = seq_len(n), taxon = ord, cl = CLU$labels[ord])
  ggplot() + geom_segment(data = seg, aes(x = y, xend = yend, y = x, yend = xend), linewidth = 0.25) +
    geom_point(data = leaf, aes(0, x, colour = cl), size = 0.9) +
    scale_colour_manual(values = CLUSTER_COL, name = "cluster") +
    scale_y_continuous(breaks = leaf$x, labels = clean_name(leaf$taxon), expand = expansion(add = 0.8)) + scale_x_reverse() +
    labs(x = "Ward linkage height (distance sqrt(2(1 - r)))", y = NULL) +
    theme(axis.text.y = element_text(size = 4, face = "italic"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), legend.position = "right")
}

## ---- write the panels -------------------------------------------------------
if (!exists("SAVE_PANELS") || isTRUE(SAVE_PANELS)) {
  save_panel(draw_mirror(), "Fig3A_cooccurrence_cochange", 180, 150)
  save_panel(draw_membership(), "Fig3B_cluster_membership", 100, 62)
  save_panel(draw_cluster_scores(), "Fig3C_cluster_scores_week12", 130, 62)
  save_panel(draw_dendrogram(), "FigS1_dendrogram_species", 120, 170)
  say("Figure 3 panels written to %s", PANEL_DIR)
}
