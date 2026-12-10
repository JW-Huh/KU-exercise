#==============================================================================#
#  17_figure4_panels.R  -  Figure 4 panels drawn from the results of 13-16
#
#    Fig4A    screen: every assessable pair placed by the signed -log10 P of delta-rho (x) and of C_w (y)
#    Fig4B    key of the 30 strongest consensus pairs (15 per sign): C_w as a bar, E0 as a diamond
#    Fig4C-D  origin-centred arrows of one pair: every carrier's arrow runs from (0, 0) to
#             (change in CLR abundance, change in the clinical variable); one file per displayed pair
#    Fig4E    insulin change by baseline carriage of Klebsiella and Coprobacillus
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage4.R).")
D4 <- readRDS(file.path(OUT_DIR, "_data.rds")); SCR <- readRDS(file.path(OUT_DIR, "_screen.rds")); CAR <- readRDS(file.path(OUT_DIR, "_carriers.rds"))
PERM <- readRDS(file.path(OUT_DIR, "_screen_perm.rds")); KCI <- readRDS(file.path(OUT_DIR, "_kleb_copro.rds"))
SAMECOL <- "#1A7A4C"; OPPCOL <- "#C8382C"; GREYC <- "#9A9A9A"
clean_taxon <- function(x) gsub("_[A-Z](?=[ _]|$)", "", gsub("_[0-9]{4,}", "", x), perl = TRUE)
var_label <- function(v) { d <- D4$dic; d$Label[match(v, d$Variable)] }

## ---- Fig. 4A -------------------------------------------------------------------
draw_screen <- function() {
  T <- SCR$T; T <- T[T$assessable == "True" & !is.na(T$P_delta), ]
  T$x <- sign(T$rho_delta) * -log10(T$P_delta); T$y <- sign(T$C_w) * -log10(T$P_C)
  T$cls <- ifelse(T$consensus == "True", ifelse(T$C_w > 0, "consensus, same direction", "consensus, opposite direction"), "other pairs")
  U <- CAR$U[CAR$U$key <= 30, ]; lab <- merge(U[, c("key", "level", "taxon", "variable")], T[, c("level", "taxon", "variable", "x", "y")])
  L5 <- -log10(0.05)
  ggplot(T[order(T$cls == "other pairs", decreasing = TRUE), ], aes(x, y, colour = cls)) +
    geom_hline(yintercept = c(-L5, L5), linetype = "dashed", linewidth = 0.25, colour = "#666666") + geom_vline(xintercept = c(-L5, L5), linetype = "dashed", linewidth = 0.25, colour = "#666666") +
    geom_point(size = 0.5, alpha = 0.7, stroke = 0) +
    geom_text(data = lab, aes(x, y, label = key), size = 1.7, colour = "black", fontface = "bold", nudge_x = 0.12, nudge_y = 0.12, inherit.aes = FALSE) +
    scale_colour_manual(values = c("consensus, same direction" = SAMECOL, "consensus, opposite direction" = OPPCOL, "other pairs" = "#C9C9C9"), name = NULL) +
    labs(x = "\u0394\u03c1 (partial Spearman of the changes): signed \u2212log10 P", y = "C_w (weighted direction agreement): signed \u2212log10 P",
         caption = sprintf("%s assessable pairs; %d consensus pairs; numbers = key of panel B", format(nrow(T), big.mark = ","), sum(T$consensus == "True"))) +
    coord_equal() + guides(colour = guide_legend(override.aes = list(size = 1.5))) + theme(legend.position = "bottom", plot.caption = element_text(size = 5))
}

## ---- Fig. 4B -------------------------------------------------------------------
draw_key <- function() {
  U <- CAR$U[CAR$U$key <= 30, ]; U <- merge(U, PERM[, c("level", "taxon", "variable", "E0", "P_perm")], all.x = TRUE); U <- U[order(U$key), ]
  U$name <- sprintf("%d  %s \u2013 %s", U$key, clean_taxon(U$taxon), var_label(U$variable)); U$name <- factor(U$name, levels = rev(U$name))
  U$txt <- sprintf("%d/%d   \u0394\u03c1 %.2f", ifelse(U$C_w > 0, U$n_same, U$n_used - U$n_same), U$n_used, U$rho_delta_c)
  ggplot(U, aes(C_w, name)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "#999999") +
    geom_col(aes(fill = C_w > 0), width = 0.65) + geom_point(aes(E0, name), shape = 23, fill = "white", size = 1.1, stroke = 0.3) +
    geom_text(aes(x = 1.08, label = txt), hjust = 0, size = 1.7) +
    scale_fill_manual(values = c("TRUE" = SAMECOL, "FALSE" = OPPCOL), guide = "none") + scale_x_continuous(limits = c(-1, 1.75), breaks = c(-1, -0.5, 0, 0.5, 1)) +
    labs(x = "C_w (bar); diamond: C_w expected from the two responses to exercise alone", y = NULL,
         caption = "right: women in the stated direction / women used; carriers-only \u0394\u03c1") +
    theme(axis.text.y = element_text(size = 4.6), axis.ticks.y = element_blank(), plot.caption = element_text(size = 5), axis.title.x = element_text(size = 5.5))
}

## ---- Fig. 4C-D -----------------------------------------------------------------
draw_origin <- function(level, taxon, variable) {
  W <- SCR$W; sA <- paste0("A", W); sB <- paste0("B", W); cnt <- D4$counts[[level]]
  dx <- unname(D4$clr[[level]][sA, taxon] - D4$clr[[level]][sB, taxon]); never <- unname(cnt[taxon, sA] == 0 & cnt[taxon, sB] == 0); dx[never] <- 0
  dy <- D4$delta[W, variable]; ok <- is.finite(dy) & !never
  d <- data.frame(x = dx[ok], y = dy[ok], Group = factor(SCR$ST[ok], levels = c("MICT", "HIIT")), w = sqrt(zscale(dx) * zscale(dy))[ok])
  d$s <- sign(d$x) * sign(d$y); d$col <- ifelse(d$s > 0, "same", ifelse(d$s < 0, "opposite", "no change")); d <- d[order(d$w), ]
  mx <- 1.1 * max(abs(d$x), 1e-9); my <- 1.1 * max(abs(d$y), 1e-9)
  r <- CAR$T[CAR$T$level == level & CAR$T$taxon == taxon & CAR$T$variable == variable, ]
  ttl <- if (nrow(r)) sprintf("%s %d/%d;  C_w %.2f, %s\n\u0394\u03c1 %.2f, %s (n = %d)", ifelse(r$C_w > 0, "same", "opposite"), ifelse(r$C_w > 0, r$n_same, r$n_used - r$n_same), r$n_used,
                              r$C_w, fmt_p(r$P_C_exact), r$rho_delta_c, fmt_p(r$P_delta_c), r$n_delta_c) else NULL
  bg <- data.frame(xmin = c(0, -mx, -mx, 0), xmax = c(mx, 0, 0, mx), ymin = c(0, -my, 0, -my), ymax = c(my, 0, my, 0), f = c("same", "same", "opp", "opp"))
  ggplot(d) +
    geom_rect(data = bg, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = f), show.legend = FALSE) + scale_fill_manual(values = c(same = "#E3F1E8", opp = "#F7E3E1")) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = GREYC) + geom_vline(xintercept = 0, linewidth = 0.25, colour = GREYC) +
    geom_segment(aes(x = 0, y = 0, xend = x, yend = y, colour = col), linewidth = 0.3, arrow = arrow(length = unit(1.1, "mm"), type = "closed"), show.legend = FALSE) +
    scale_colour_manual(values = c(same = SAMECOL, opposite = OPPCOL, "no change" = GREYC)) +
    ggplot2::geom_point(aes(x, y), shape = 21, size = 1.1, stroke = 0.2, fill = unname(COL[as.character(d$Group)]), colour = "white") +
    scale_x_continuous(limits = c(-mx, mx), expand = c(0, 0)) + scale_y_continuous(limits = c(-my, my), expand = c(0, 0)) +
    labs(x = bquote(italic(.(clean_taxon(taxon))) ~ "(" * Delta * "CLR)"), y = paste0("\u0394 ", var_label(variable)), title = ttl) +
    theme(plot.title = element_text(size = 5.5, hjust = 0.5), aspect.ratio = 1)
}

## ---- Fig. 4E -------------------------------------------------------------------
draw_insulin_carriage <- function() {
  K <- KCI; ex <- K$EX
  d <- rbind(data.frame(panel = "Klebsiella", g = ifelse(K$KB, "Carrier", "Non-carrier"), y = K$DY, Group = K$GRP)[ex, ],
             data.frame(panel = "Coprobacillus cateniformis", g = ifelse(K$CB, "Carrier", "Non-carrier"), y = K$DY, Group = K$GRP)[ex, ],
             data.frame(panel = "Number of the two taxa carried", g = c("Neither", "One", "Both")[K$NCAR + 1], y = K$DY, Group = K$GRP)[ex, ])
  d$panel <- factor(d$panel, levels = unique(d$panel)); d$g <- factor(d$g, levels = c("Non-carrier", "Carrier", "Neither", "One", "Both"))
  kc <- K$KC; pv <- c(kc$P[kc$taxon == "Klebsiella_724518" & kc$analysis == "delta insulin, exercisers"], kc$P[kc$taxon == "Coprobacillus cateniformis" & kc$analysis == "delta insulin, exercisers"],
                     kc$P_global[kc$analysis == "delta insulin, exercisers, 3 groups" & kc$group %in% "Neither"])
  ann <- data.frame(panel = factor(levels(d$panel), levels = levels(d$panel)), label = c(paste("Mann-Whitney", fmt_p(pv[1])), paste("Mann-Whitney", fmt_p(pv[2])), paste("Kruskal-Wallis", fmt_p(pv[3]))))
  set.seed(3)
  ggplot(d, aes(g, y)) + geom_hline(yintercept = 0, colour = "#D0D0D0", linewidth = 0.3) +
    geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.3, colour = "#555555") + geom_jitter(aes(colour = Group), width = 0.14, height = 0, size = 0.8, alpha = 0.9) +
    geom_text(data = ann, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.4, size = 1.9, inherit.aes = FALSE) +
    facet_wrap(~panel, scales = "free_x") + scale_colour_manual(values = COL[c("MICT", "HIIT")], name = NULL) +
    labs(x = "Carriage at baseline (exercisers)", y = "\u0394 Insulin (\u00b5U/mL)") + theme(legend.position = "bottom", strip.text = element_text(face = "italic"))
}

## ---- write the panels -------------------------------------------------------
if (!exists("SAVE_PANELS") || isTRUE(SAVE_PANELS)) {
  save_panel(draw_screen(), "Fig4A_screen", 110, 120); save_panel(draw_key(), "Fig4B_key_top30", 120, 110)
  od <- file.path(PANEL_DIR, "Fig4CD_origin"); dir.create(od, showWarnings = FALSE)
  for (i in seq_len(nrow(CAR$U))) { u <- CAR$U[i, ]
    save_panel(draw_origin(u$level, u$taxon, u$variable), sprintf("%02d_%s__%s", u$key, gsub("[^A-Za-z0-9_]+", "_", u$taxon), u$variable), 55, 60, dir = od) }
  save_panel(draw_insulin_carriage(), "Fig4E_insulin_by_carriage", 150, 65)
  say("Figure 4 panels written to %s (origin plots of the %d displayed pairs in Fig4CD_origin/)", PANEL_DIR, nrow(CAR$U))
}
