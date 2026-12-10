#==============================================================================#
#  20_figure5_panels.R  -  Figure 5 panels drawn from the results of 18-19
#
#    Fig5A        network of the exercisers (theta >= 0.47): circles = taxa, squares = clinical variables,
#                 node colour = module, edge colour = sign of the edge (its sign in the subsample fits), edge width = theta
#    Fig5A_inset  the same edges in controls on the same layout: lost edges grey, maintained edges coloured
#    Fig5B-D      neighbourhoods of Ruthenibacterium lactatiformans, total cholesterol and monocytes
#    Fig5_fate    number of edges by kind and fate in controls
#  The layout is a force-directed (Fruchterman-Reingold) layout computed here; node positions therefore
#  differ from the published figure, which was arranged by hand afterwards.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage5.R).")
D5 <- readRDS(file.path(OUT_DIR, "_data.rds")); NW5 <- readRDS(file.path(OUT_DIR, "_network.rds")); NE <- readRDS(file.path(OUT_DIR, "_network_edges.rds")); CAR5 <- readRDS(file.path(OUT_DIR, "_carriers.rds"))
MODCOL <- c(M1 = "#8FB4DA", M2 = "#F3B580", M3 = "#A6D3A0", M4 = "#E89A98", M5 = "#C3B1E1", M6 = "#93D3D6", M7 = "#D8C59A", M8 = "#E3A9CF", unassigned = "#E4E4E4"); EDGECOL <- c(positive = "#2A9D8F", negative = "#D1605E", lost = "#DCDCDC")
clean_node <- function(x) gsub("_[A-Z](?=[ _]|$)", "", gsub("_[0-9]{4,}", "", x), perl = TRUE)
node_label <- function(v) { d <- D5$dic; ifelse(v %in% d$Variable, d$Label[match(v, d$Variable)], clean_node(v)) }

# Fruchterman-Reingold layout (base R); el = two-column matrix of node indices
fr_layout <- function(n, el, iters = 600, seed = 3) {
  set.seed(seed); pos <- matrix(stats::runif(2 * n, -1, 1), n, 2); k <- sqrt(4 / n); temp <- 0.25
  for (it in seq_len(iters)) {
    dx <- outer(pos[, 1], pos[, 1], "-"); dy <- outer(pos[, 2], pos[, 2], "-"); d <- sqrt(dx^2 + dy^2); diag(d) <- Inf; d <- pmax(d, 1e-3)
    fx <- rowSums(dx / d * k^2 / d); fy <- rowSums(dy / d * k^2 / d)
    ex <- pos[el[, 1], 1] - pos[el[, 2], 1]; ey <- pos[el[, 1], 2] - pos[el[, 2], 2]; ed <- pmax(sqrt(ex^2 + ey^2), 1e-3); f <- ed^2 / k
    ax <- ex / ed * f; ay <- ey / ed * f
    fx <- fx - tapply(c(ax, -ax), factor(c(el[, 1], el[, 2]), levels = seq_len(n)), sum, default = 0); fy <- fy - tapply(c(ay, -ay), factor(c(el[, 1], el[, 2]), levels = seq_len(n)), sum, default = 0)
    fx <- fx - 0.6 * pos[, 1]; fy <- fy - 0.6 * pos[, 2]                    # weak pull to the centre keeps components together
    fl <- pmax(sqrt(fx^2 + fy^2), 1e-9); pos <- pos + cbind(fx / fl, fy / fl) * pmin(fl, temp); temp <- temp * 0.992
  }
  pos
}
LAYOUT <- local({ el <- cbind(match(NE$E$u, NE$nodes), match(NE$E$v, NE$nodes)); p <- fr_layout(length(NE$nodes), el); data.frame(node = NE$nodes, x = p[, 1], y = p[, 2], stringsAsFactors = FALSE) })

net_frame <- function() {
  N <- merge(NE$NT, LAYOUT, by = "node"); key_taxa <- unique(CAR5$U$taxon[CAR5$U$key <= 30])
  N$show <- N$kind == "clinical" | N$node %in% key_taxa; N$lab <- node_label(N$node)
  E <- NE$E; i <- match(E$u, N$node); j <- match(E$v, N$node); E$x <- N$x[i]; E$y <- N$y[i]; E$xend <- N$x[j]; E$yend <- N$y[j]
  list(N = N, E = E)
}
draw_nodes <- function(N, labels = TRUE, size = 1.6) {
  l <- list(geom_point(data = N[N$kind == "taxon", ], aes(x, y, fill = module), shape = 21, size = size, stroke = 0.2, colour = "#333333"),
            geom_point(data = N[N$kind == "clinical", ], aes(x, y, fill = module), shape = 22, size = size * 1.15, stroke = 0.2, colour = "#333333"),
            scale_fill_manual(values = MODCOL, name = "module"))
  if (labels) l <- c(l, list(geom_text(data = N[N$show & N$kind == "clinical", ], aes(x, y, label = lab), size = 1.5, vjust = -1.0),
                             geom_text(data = N[N$show & N$kind == "taxon", ], aes(x, y, label = lab), size = 1.5, vjust = -1.0, fontface = "italic")))
  l
}
draw_network <- function() {
  f <- net_frame(); E <- f$E; E$sign <- ifelse(E$sign_ref > 0, "positive", "negative")
  ggplot() + geom_segment(data = E, aes(x = x, y = y, xend = xend, yend = yend, colour = sign, linewidth = theta_ref), alpha = 0.85) +
    scale_colour_manual(values = EDGECOL[c("positive", "negative")], name = "partial coefficient") + scale_linewidth(range = c(0.15, 0.7), name = "\u03b8") +
    draw_nodes(f$N) + coord_equal(clip = "off") + theme_void(base_size = BASE_SIZE, base_family = FONT) +
    labs(caption = sprintf("exercisers (n = 28): %d nodes, %d edges with \u03b8 \u2265 %.2f; circles: taxa, squares: clinical variables", nrow(f$N), nrow(E), NE$THETA_MIN)) +
    theme(legend.key.size = unit(3, "mm"), plot.caption = element_text(size = 5))
}
draw_network_control <- function() {
  f <- net_frame(); E <- f$E; E$cls <- ifelse(E$fate == "lost", "lost", ifelse(E$sign_other < 0, "negative", "positive")); E <- E[order(E$cls != "lost"), ]
  ggplot() + geom_segment(data = E, aes(x = x, y = y, xend = xend, yend = yend, colour = cls), linewidth = ifelse(E$cls == "lost", 0.15, 0.5)) +
    scale_colour_manual(values = EDGECOL, name = "in controls") + draw_nodes(f$N, labels = FALSE, size = 1.1) + coord_equal(clip = "off") + theme_void(base_size = BASE_SIZE, base_family = FONT) +
    labs(caption = sprintf("controls (n = 15): %d of %d edges maintained (\u03b8 \u2265 0.2, same sign); lost edges grey", sum(E$maintained == "True"), nrow(E))) +
    theme(legend.key.size = unit(3, "mm"), plot.caption = element_text(size = 5))
}
# neighbourhood of one node: the node in the centre, its neighbours on a circle, theta on every edge
draw_hub <- function(hub) {
  E <- NE$E[NE$E$u == hub | NE$E$v == hub, ]; if (!nrow(E)) return(ggplot() + theme_void() + labs(title = paste(node_label(hub), "has no edge")))
  E$nb <- ifelse(E$u == hub, E$v, E$u); E <- E[order(-E$theta_ref), ]; n <- nrow(E); a <- 2 * pi * (seq_len(n) - 1) / n + pi / 2
  E$x <- cos(a); E$y <- sin(a); E$sign <- ifelse(E$sign_ref > 0, "positive", "negative"); E$kind_nb <- unname(NW5$KIND[E$nb]); E$module <- NE$NT$module[match(E$nb, NE$NT$node)]
  E$lab <- node_label(E$nb); hubk <- unname(NW5$KIND[hub]); hm <- NE$NT$module[NE$NT$node == hub]
  ggplot(E) + geom_segment(aes(x = 0, y = 0, xend = x, yend = y, colour = sign, linewidth = theta_ref)) +
    geom_label(aes(x / 2, y / 2, label = sprintf("%.2f", theta_ref)), size = 1.6, label.padding = unit(0.5, "mm")) +
    geom_point(data = E[E$kind_nb == "taxon", ], aes(x, y, fill = module), shape = 21, size = 2.6, stroke = 0.25) + geom_point(data = E[E$kind_nb == "clinical", ], aes(x, y, fill = module), shape = 22, size = 2.9, stroke = 0.25) +
    annotate("point", x = 0, y = 0, shape = if (hubk == "taxon") 21 else 22, size = 4, fill = MODCOL[[hm]], stroke = 0.35) +
    geom_text(aes(1.22 * x, 1.22 * y, label = lab, fontface = ifelse(kind_nb == "taxon", "italic", "plain")), size = 1.8) +
    annotate("text", x = 0, y = -0.2, label = node_label(hub), size = 2.2, fontface = if (hubk == "taxon") "bold.italic" else "bold") +
    scale_colour_manual(values = EDGECOL[c("positive", "negative")], guide = "none") + scale_fill_manual(values = MODCOL, guide = "none") + scale_linewidth(range = c(0.3, 1), guide = "none") +
    coord_equal(xlim = c(-1.8, 1.8), ylim = c(-1.6, 1.6), clip = "off") + theme_void(base_size = BASE_SIZE, base_family = FONT) +
    labs(caption = "number on an edge: selection stability \u03b8; green positive, red negative") + theme(plot.caption = element_text(size = 5))
}
draw_fate <- function() {
  E <- NE$E; E$fate <- factor(E$fate, levels = c("retained", "weakened", "reversed", "lost"))
  ggplot(E, aes(y = kind, fill = fate)) + geom_bar(width = 0.65) +
    scale_fill_manual(values = c(retained = "#2A9D8F", weakened = "#A9DBD6", reversed = "#C0392B", lost = "#DCDCDC"), name = "in controls", drop = FALSE) +
    labs(x = "Edges of the exercisers' network", y = NULL) + theme(legend.position = "right")
}

## ---- write the panels -------------------------------------------------------
if (!exists("SAVE_PANELS") || isTRUE(SAVE_PANELS)) {
  save_panel(draw_network(), "Fig5A_network_exercisers", 180, 160); save_panel(draw_network_control(), "Fig5A_inset_controls", 110, 100)
  for (h in c("Ruthenibacterium lactatiformans", "TC", "Monocyte")) if (h %in% NE$nodes) save_panel(draw_hub(h), paste0("Fig5BCD_hub_", gsub("[^A-Za-z0-9]+", "_", h)), 80, 75)
  save_panel(draw_fate(), "Fig5_edge_fate", 100, 40)
  say("Figure 5 panels written to %s", PANEL_DIR)
}
