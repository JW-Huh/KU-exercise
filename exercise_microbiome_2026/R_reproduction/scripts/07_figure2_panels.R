#==============================================================================#
#  07_figure2_panels.R  -  Figure 2 panels drawn from the results of 03-06
#
#    Fig2A  rarefaction curves of observed ASVs, three arms x two visits
#    Fig2B  week-12 samples on PCo1-PCo2 (genus level, robust Aitchison), with the week-12 PERMANOVA
#    Fig2C  PCo1-10: variance explained and association with exercise at week 12
#    Fig2D  ternary plot of week-12 species abundance
#    Fig2E  LEfSe-style effect sizes, each exercise arm vs control at week 12
#  (The trajectory panel, formerly Fig. 2F, is not part of the final figure and is not drawn.)
#
#  The file defines functions and loads the results. Panels are written to R_reproduction/panels/
#  unless SAVE_PANELS is FALSE.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage2.R).")
D2 <- readRDS(file.path(OUT_DIR, "_data.rds")); DV <- readRDS(file.path(OUT_DIR, "_diversity.rds"))
RCV <- readRDS(file.path(OUT_DIR, "_rarefaction.rds")); TN <- readRDS(file.path(OUT_DIR, "_ternary.rds")); LF <- readRDS(file.path(OUT_DIR, "_lefse.rds"))
MARKS2 <- c(Control = 21, MICT = 24, HIIT = 22)
tint <- function(col, f) { v <- grDevices::col2rgb(col)[, 1] / 255; grDevices::rgb(1 - f * (1 - v[1]), 1 - f * (1 - v[2]), 1 - f * (1 - v[3])) }

## ---- Fig. 2A: rarefaction curves -------------------------------------------
draw_rarefaction <- function(index = "observed") {
  d <- RCV; d$value <- d[[index]]; d$key <- paste(d$Group, d$Time)
  n_all <- tapply(d$sample[d$depth == min(d$depth)], d$key[d$depth == min(d$depth)], length)
  ag <- do.call(rbind, lapply(split(d, list(d$key, d$depth), drop = TRUE), function(x)
    data.frame(Group = x$Group[1], Time = x$Time[1], key = x$key[1], depth = x$depth[1], mean = mean(x$value),
               se = stats::sd(x$value) / sqrt(nrow(x)), n = nrow(x))))
  ag <- ag[ag$n == n_all[ag$key], ]                                # stop at the shallowest sample of the group
  ag$Group <- factor(ag$Group, levels = GROUPS); ag$Visit <- factor(ifelse(ag$Time == "Before", "baseline", "week 12"), levels = c("baseline", "week 12"))
  ggplot(ag, aes(depth, mean, colour = Group, fill = Group, linetype = Visit, group = key)) +
    geom_vline(xintercept = D2$depth, colour = "#999999", linewidth = 0.25, linetype = "dotted") +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.45) + geom_point(size = 0.5) +
    scale_colour_manual(values = COL[GROUPS]) + scale_fill_manual(values = COL[GROUPS]) +
    scale_linetype_manual(values = c(baseline = "dashed", "week 12" = "solid")) +
    scale_x_log10(breaks = c(500, 1000, 2000, 5000, 10000, 20000, 50000), labels = c("500", "1k", "2k", "5k", "10k", "20k", "50k")) +
    labs(x = "Reads subsampled per sample", y = if (index == "observed") "Observed ASVs" else "Shannon index (ASV)",
         caption = sprintf("mean \u00b1 SE; dotted line: rarefaction depth %s", format(D2$depth, big.mark = ","))) +
    theme(legend.position = "right", legend.title = element_blank(), plot.caption = element_text(size = 5))
}

## ---- Fig. 2B: week-12 PCoA --------------------------------------------------
draw_pcoa_week12 <- function(lv = DV$MAIN_LEVEL, mt = DV$MAIN_METRIC, axes = c("PCo1", "PCo2")) {
  pc <- DV$PCO[[paste(lv, mt, sep = "|")]]; sm <- D2$sm; sA <- rownames(sm)[sm$Time == "After"]
  d <- data.frame(x = pc$points[sA, axes[1]], y = pc$points[sA, axes[2]], Group = factor(sm[sA, "Group"], levels = GROUPS))
  cen <- aggregate(cbind(x, y) ~ Group, d, mean)
  ell <- do.call(rbind, lapply(GROUPS, function(g) {            # 1-SD covariance ellipse of each arm
    z <- d[d$Group == g, c("x", "y")]; e <- eigen(stats::cov(z)); th <- seq(0, 2 * pi, length.out = 100)
    xy <- cbind(cos(th), sin(th)) %*% diag(sqrt(e$values)) %*% t(e$vectors)
    data.frame(x = xy[, 1] + mean(z$x), y = xy[, 2] + mean(z$y), Group = g) }))
  ell$Group <- factor(ell$Group, levels = GROUPS)
  pa <- DV$PA[DV$PA$level == lv & DV$PA$metric == mt, ]; rownames(pa) <- pa$axis; W <- DV$W12
  txt <- sprintf("week-12 PERMANOVA: 3 groups R\u00b2 = %.2f, %s\nexercise vs control R\u00b2 = %.2f, %s",
                 W$three$R2, fmt_p(W$three$P), W$exc$R2, fmt_p(W$exc$P))
  ggplot(d, aes(x, y, colour = Group, fill = Group, shape = Group)) +
    geom_polygon(data = ell, aes(x, y, group = Group, fill = Group, colour = Group), alpha = 0.12, linewidth = 0.3, inherit.aes = FALSE) +
    geom_point(size = 1.3, alpha = 0.8, stroke = 0) +
    geom_point(data = cen, size = 3, colour = "black", stroke = 0.4) +
    annotate("text", x = -Inf, y = Inf, label = txt, hjust = -0.03, vjust = 1.2, size = 1.85, lineheight = 1) +
    scale_colour_manual(values = COL[GROUPS]) + scale_fill_manual(values = COL[GROUPS]) + scale_shape_manual(values = MARKS2) +
    labs(x = sprintf("%s (%.1f%%); Ex\u2013C %s", axes[1], 100 * pa[axes[1], "expl"], fmt_p(pa[axes[1], "P_Ex_vs_C"])),
         y = sprintf("%s (%.1f%%); Ex\u2013C %s", axes[2], 100 * pa[axes[2], "expl"], fmt_p(pa[axes[2], "P_Ex_vs_C"]))) +
    theme(legend.position = "right", legend.title = element_blank())
}

## ---- Fig. 2C: variance explained and association with exercise --------------
draw_pco_bars <- function(lv = DV$MAIN_LEVEL, mt = DV$MAIN_METRIC) {
  pa <- DV$PA[DV$PA$level == lv & DV$PA$metric == mt, ]; pa$axis <- factor(pa$axis, levels = rev(pa$axis))
  cls <- ifelse(pa$P_Ex_vs_C < 0.05, "P < 0.05", ifelse(pa$P_Ex_vs_C < 0.1, "P < 0.1", "NS"))
  P1 <- "Variance explained (%)"; P2 <- "-log10 P (exercise vs control, baseline-adjusted)"
  d <- rbind(data.frame(axis = pa$axis, panel = P1, value = 100 * pa$expl, cls = "variance"),
             data.frame(axis = pa$axis, panel = P2, value = -log10(pa$P_Ex_vs_C), cls = cls))
  d$panel <- factor(d$panel, levels = c(P1, P2))
  vl <- data.frame(panel = factor(P2, levels = c(P1, P2)), x = -log10(c(0.05, 0.1)), lt = c("P = 0.05", "P = 0.1"))
  fills <- c(variance = "#BDBDBD", "P < 0.05" = tint(COL[["Exercise"]], 1), "P < 0.1" = tint(COL[["Exercise"]], 0.58), "NS" = tint(COL[["Exercise"]], 0.26))
  ggplot(d, aes(value, axis, fill = cls)) + geom_col(width = 0.7) +
    geom_vline(data = vl, aes(xintercept = x, linetype = lt), linewidth = 0.3) +
    facet_wrap(~panel, scales = "free_x", strip.position = "bottom") +
    scale_fill_manual(values = fills, breaks = c("P < 0.05", "P < 0.1", "NS"), name = NULL) +
    scale_linetype_manual(values = c("P = 0.05" = "dashed", "P = 0.1" = "dotted"), name = NULL) +
    labs(x = NULL, y = NULL) +
    theme(strip.placement = "outside", strip.text = element_text(size = 6), legend.position = "right", axis.ticks.y = element_blank())
}

## ---- Fig. 2D: ternary plot --------------------------------------------------
FAMILY_COL <- c(Bacteroidaceae = "#3B6FB6", Rikenellaceae = "#7FA8D6", Tannerellaceae = "#A9C4E3", Barnesiellaceae = "#C5D8EE", Marinifilaceae = "#C5D8EE",
  Lachnospiraceae = "#2E8B57", Ruminococcaceae = "#5CB85C", Oscillospiraceae_88309 = "#98D27D", Acutalibacteraceae = "#C6E3A5", Butyricicoccaceae = "#1B5E3A",
  Clostridiaceae_222000 = "#8FBF8F", Peptostreptococcaceae_256921 = "#9AA86B", UBA1381 = "#BFD9A8",
  Bifidobacteriaceae = "#17A2A8", Coriobacteriaceae = "#8FD3D6", Akkermansiaceae = "#2AA198",
  Selenomonadaceae_42771 = "#E0A030", Acidaminococcaceae = "#C9B36A", Megasphaeraceae = "#E8C070", Dialisteraceae = "#D9534F", Veillonellaceae = "#C0392B",
  Coprobacillaceae = "#8E6BB8", Erysipelotrichaceae = "#A98AD1", Streptococcaceae = "#B58ED6", Lactobacillaceae = "#C7A8E8", "CAG-288" = "#D3C1EA",
  Burkholderiaceae_A_595427 = "#E8907A", Enterobacteriaceae_A = "#B2182B", Fusobacteriaceae_993521 = "#8B0000", Campylobacteraceae = "#A50F15",
  Peptoniphilaceae = "#C2452D", Desulfovibrionaceae = "#A0522D")
PATHOBIONT_FAM <- c("Fusobacteriaceae_993521", "Campylobacteraceae", "Enterobacteriaceae_A", "Dialisteraceae", "Veillonellaceae", "Peptoniphilaceae")
fam_short <- function(f) ifelse(f == "CAG-288", f, sub("_[A-Z0-9_]+$", "", f))
draw_ternary <- function(top_n = 10, numbered = TRUE) {
  T2 <- TN$TT; AN <- TN$AN
  txy <- function(cc, hh) data.frame(x = 0.5 * cc + hh, y = cc * sqrt(3) / 2)     # Control top, MICT bottom left, HIIT bottom right
  T2 <- cbind(T2, txy(T2$frac_Control, T2$frac_HIIT))
  fam_ab <- sort(tapply(T2$mean_rel_week12, T2$family, sum), decreasing = TRUE)
  shown <- c(names(fam_ab)[seq_len(min(top_n, length(fam_ab)))], setdiff(intersect(PATHOBIONT_FAM, names(fam_ab)), names(fam_ab)[seq_len(top_n)]))
  T2$fam <- ifelse(T2$family %in% shown, fam_short(T2$family), "Other families")
  fcol <- c(setNames(ifelse(shown %in% names(FAMILY_COL), FAMILY_COL[shown], "#C8C8C8"), fam_short(shown)), "Other families" = "#C8C8C8")
  T2$fam <- factor(T2$fam, levels = names(fcol)); T2 <- T2[order(T2$fam == "Other families", decreasing = TRUE), ]
  tri <- rbind(txy(0, 0), txy(0, 1), txy(1, 0), txy(0, 0))
  grid <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8), function(t) rbind(
    cbind(txy(t, 0), setNames(txy(t, 1 - t), c("xe", "ye"))), cbind(txy(1 - t, 0), setNames(txy(0, 1 - t), c("xe", "ye"))),
    cbind(txy(1 - t, t), setNames(txy(0, t), c("xe", "ye"))))))
  vtx <- cbind(txy(c(1, 0, 0), c(0, 0, 1)), lab = GROUPS, dy = c(0.04, -0.045, -0.045))
  p <- ggplot() +
    geom_segment(data = grid, aes(x = x, y = y, xend = xe, yend = ye), colour = "#DDDDDD", linewidth = 0.2) +
    geom_path(data = tri, aes(x, y), linewidth = 0.4) +
    annotate("point", x = 0.5, y = sqrt(3) / 6, shape = 3, colour = "#777777", size = 1.5) +
    geom_point(data = T2, aes(x, y, size = mean_rel_week12, fill = fam), shape = 21, colour = "white", stroke = 0.15, alpha = 0.8) +
    geom_text(data = vtx, aes(x, y + dy, label = lab, colour = lab), size = 2.6, fontface = "bold", show.legend = FALSE) +
    scale_fill_manual(values = fcol, name = "Family", drop = FALSE) + scale_colour_manual(values = COL[GROUPS]) +
    scale_size_area(max_size = 6, breaks = c(0.001, 0.01, 0.05), labels = c("0.1%", "1%", "5%"), name = "Mean abundance\n(week 12)") +
    guides(fill = guide_legend(override.aes = list(size = 2), ncol = 1)) +
    coord_equal(clip = "off") + theme_void(base_size = BASE_SIZE, base_family = FONT) +
    theme(legend.key.size = unit(3, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6))
  if (numbered) {
    lab <- merge(AN[, c("feature", "no")], T2[, c("feature", "x", "y")], by = "feature")
    p <- p + geom_text(data = lab, aes(x, y, label = no), size = 1.7, fontface = "bold", colour = "#222222")
  }
  p
}

## ---- Fig. 2E: LEfSe effect sizes -------------------------------------------
# Rows: species with P < 0.05 and score >= 0.5 against control in MICT and/or HIIT, plus the genera
# that have no species-level row. Right = higher in the exercise arm, left = higher in control.
lefse_rows <- function(lv) {
  L <- LF$LE; L <- L[L$level == lv & L$LDA_score_rclr >= LF$MIN_EFFECT & L$shown == "True" & L$comparison %in% c("Control vs MICT", "Control vs HIIT"), ]
  L$arm <- sub("Control vs ", "", L$comparison); L$signed <- ifelse(L$enriched_in == L$arm, L$LDA_score_rclr, -L$LDA_score_rclr); L
}
draw_lefse <- function() {
  S <- lefse_rows("Species"); G <- lefse_rows("Genus")
  covered <- unique(LF$GENUS_OF[S$feature]); G <- G[!(G$feature %in% covered), ]
  S$label <- sprintf('italic("%s")', S$feature); G$label <- sprintf('italic("%s")~"(genus)"', G$feature)
  L <- rbind(S, G); if (!nrow(L)) return(ggplot() + theme_void())
  tot <- sort(tapply(L$signed, L$label, sum)); L$y <- match(L$label, names(tot))
  L <- L[order(L$y, match(L$arm, c("MICT", "HIIT"))), ]
  L$x0 <- NA_real_; L$x1 <- NA_real_
  for (yy in unique(L$y)) for (sgn in c(1, -1)) {                  # stack segments of the same sign
    i <- which(L$y == yy & sign(L$signed) == sgn); if (!length(i)) next
    cs <- cumsum(L$signed[i]); L$x0[i] <- c(0, utils::head(cs, -1)); L$x1[i] <- cs
  }
  ctrl_col <- function(g) { a <- grDevices::col2rgb(COL[["Control"]])[, 1]; b <- grDevices::col2rgb(COL[[g]])[, 1]; v <- (0.65 * a + 0.35 * b) / 255; grDevices::rgb(v[1], v[2], v[3]) }
  keys <- c("higher in MICT (vs control)", "higher in HIIT (vs control)", "higher in control (vs MICT)", "higher in control (vs HIIT)")
  L$key <- ifelse(L$signed > 0, paste0("higher in ", L$arm, " (vs control)"), paste0("higher in control (vs ", L$arm, ")"))
  L$key <- factor(L$key, levels = keys); L$ptxt <- sub("P = ", "", sub("P < ", "<", fmt_p(L$P_MWU)))
  ggplot(L) +
    geom_rect(aes(xmin = x0, xmax = x1, ymin = y - 0.36, ymax = y + 0.36, fill = key)) +
    geom_text(aes((x0 + x1) / 2, y, label = ptxt), colour = "white", size = 1.5) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = setNames(c(COL[["MICT"]], COL[["HIIT"]], ctrl_col("MICT"), ctrl_col("HIIT")), keys), drop = FALSE, name = NULL) +
    scale_y_continuous(breaks = seq_along(tot), labels = parse(text = names(tot)), expand = expansion(add = 0.6)) +
    labs(x = "LDA effect size (rCLR units); number in bar = P", y = NULL) + guides(fill = guide_legend(ncol = 2)) +
    theme(legend.position = "bottom", axis.ticks.y = element_blank(), axis.line.y = element_blank(), legend.text = element_text(size = 5))
}

## ---- write the panels -------------------------------------------------------
if (!exists("SAVE_PANELS") || isTRUE(SAVE_PANELS)) {
  save_panel(draw_rarefaction("observed"), "Fig2A_rarefaction_observed", 95, 62)
  save_panel(draw_pcoa_week12(), "Fig2B_PCoA_week12_genus_robustAitchison", 90, 62)
  save_panel(draw_pco_bars(), "Fig2C_PCo_variance_and_P", 110, 58)
  save_panel(draw_ternary(), "Fig2D_ternary_week12_species", 140, 100)
  nrow_le <- length(unique(c(lefse_rows("Species")$feature, lefse_rows("Genus")$feature)))
  save_panel(draw_lefse(), "Fig2E_LEfSe_week12", 100, 32 + 4.4 * max(3, nrow_le))
  say("Figure 2 panels written to %s", PANEL_DIR)
}
