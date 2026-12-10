#==============================================================================#
#  02b_figure1_panels.R  -  Figure 1 panels drawn from the results of 02_clinical.R
#
#    Fig1B  body weight before and after, by arm (paired Wilcoxon P per arm; ANCOVA P below)
#    Fig1C  clinical trajectories (Gower PCoA; arrows = week 12 minus baseline, common origin)
#    Fig1D  composite indices, radar of the mean change per arm
#    FigS   forest plot of all 78 variables (baseline-adjusted difference vs control)
#  Fig. 1A (study design) is a hand-drawn schematic and is not produced here.
#
#  The file only defines functions and loads the results. Panels are written to
#  R_reproduction/panels/ unless SAVE_PANELS is set to FALSE before sourcing (the notebook does this).
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage1.R).")
C2 <- readRDS(file.path(OUT_DIR, "_clinical.rds"))
MARKS <- c(Control = 21, MICT = 24, HIIT = 22)

## ---- Fig. 1B: before / after boxes with paired lines -----------------------
draw_paired_box <- function(var, ylabel) {
  grp <- C2$grp; r <- C2$CL[C2$CL$Variable == var, ]
  d <- rbind(data.frame(id = names(grp), Group = grp, time = "Before", value = C2$before[[var]]),
             data.frame(id = names(grp), Group = grp, time = "After",  value = C2$after[[var]]))
  d$x <- (match(d$Group, GROUPS) - 1) * 2.6 + (d$time == "After")
  d$fillkey <- ifelse(d$time == "After", d$Group, "none")
  fills <- c(setNames(scales::alpha(unname(COL[GROUPS]), 0.55), GROUPS), none = "white")
  top <- max(d$value, na.rm = TRUE); rg <- diff(range(d$value, na.rm = TRUE))
  ann <- data.frame(Group = GROUPS, x = (seq_along(GROUPS) - 1) * 2.6 + 0.5,
                    p = fmt_p(unlist(r[paste0("Ppaired_", GROUPS)])))
  ggplot(d, aes(x, value)) +
    geom_line(aes(group = id, colour = Group), linewidth = 0.25, alpha = 0.45) +
    geom_boxplot(aes(group = x, colour = Group, fill = fillkey), width = 0.55, outlier.shape = NA, linewidth = 0.3) +
    geom_point(aes(colour = Group, fill = fillkey), shape = 21, size = 0.9, stroke = 0.3) +
    geom_text(data = ann, aes(x, top + 0.08 * rg, label = p), size = 1.9, inherit.aes = FALSE) +
    geom_text(data = ann, aes(x, top + 0.18 * rg, label = Group, colour = Group), size = 2.5, fontface = "bold", inherit.aes = FALSE) +
    scale_colour_manual(values = COL[GROUPS]) + scale_fill_manual(values = fills) +
    scale_x_continuous(breaks = c(0, 1, 2.6, 3.6, 5.2, 6.2), labels = rep(c("Before", "After"), 3)) +
    labs(y = ylabel, x = sprintf("Exercise vs control (ANCOVA): %s;  HIIT vs MICT: %s",
                                 fmt_p(r$P_Ex_vs_C), fmt_p(r$P_HIIT_vs_MICT))) +
    theme(legend.position = "none", axis.title.x = element_text(size = 5.8))
}

## ---- Fig. 1C: trajectories from a common origin ----------------------------
draw_trajectory <- function() {
  tr <- C2$traj; tr$Group <- factor(tr$Group, levels = GROUPS)
  mv <- aggregate(cbind(PCo1, PCo2) ~ Group, data = tr, FUN = mean)
  lines <- c("PERMANOVA, 78 standardized changes",
             sapply(C2$PAIRS, function(p) { t <- C2$TR[C2$TR$comparison == paste(p[1], "vs", p[2]), ]
               sprintf("%s vs %s: %s (%.0f\u00b0)", p[1], p[2], fmt_p(t$P), t$angle_deg) }))
  ggplot(tr) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "#AAAAAA", linetype = "dotted") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "#AAAAAA", linetype = "dotted") +
    geom_segment(aes(x = 0, y = 0, xend = PCo1, yend = PCo2, colour = Group), alpha = 0.45, linewidth = 0.25,
                 arrow = arrow(length = unit(1, "mm"), type = "closed")) +
    geom_segment(data = mv, aes(x = 0, y = 0, xend = PCo1, yend = PCo2), colour = "white", linewidth = 1.5) +
    geom_segment(data = mv, aes(x = 0, y = 0, xend = PCo1, yend = PCo2, colour = Group), linewidth = 0.9,
                 arrow = arrow(length = unit(2, "mm"), type = "closed")) +
    annotate("point", x = 0, y = 0, size = 1) +
    annotate("text", x = -Inf, y = Inf, label = paste(lines, collapse = "\n"), hjust = -0.03, vjust = 1.15, size = 1.9, lineheight = 1) +
    scale_colour_manual(values = COL[GROUPS], name = "bold arrow = group mean") + coord_equal() +
    labs(x = sprintf("\u0394 PCo1 (%.1f%%)", 100 * C2$co_expl[1]), y = sprintf("\u0394 PCo2 (%.1f%%)", 100 * C2$co_expl[2])) +
    theme(legend.position = "right")
}

## ---- Fig. 1D: radar of the composite indices -------------------------------
# Drawn in Cartesian coordinates: radius = index change - rmin, first axis at 12 o'clock, clockwise.
draw_indices_radar <- function(rmin = -0.3, rmax = 1.0, label_r = 1.3) {
  nm <- names(C2$INDEX); n <- length(nm); ang <- 2 * pi * (seq_len(n) - 1) / n; grp <- C2$grp
  xy <- function(r, a) data.frame(x = (r - rmin) * sin(a), y = (r - rmin) * cos(a))
  poly <- do.call(rbind, lapply(GROUPS, function(g) {
    v <- sapply(nm, function(k) mean(C2$idx_delta[grp == g, k], na.rm = TRUE)); cbind(xy(v, ang), Group = g) }))
  poly$Group <- factor(poly$Group, levels = GROUPS)
  th <- seq(0, 2 * pi, length.out = 361)
  ring <- function(r) cbind(xy(rep(r, length(th)), th), r = r)
  rings <- do.call(rbind, lapply(c(0.5, rmax), ring))
  spokes <- cbind(xy(rep(rmax, n), ang), x0 = 0, y0 = 0)
  IX <- C2$IX; rownames(IX) <- IX$Index
  lab <- sapply(nm, function(k) {
    s <- sprintf("%s\nEx\u2013C, %s", k, fmt_p(IX[k, "P_Ex_vs_C"]))
    if (IX[k, "P_HIIT_vs_MICT"] < 0.1) s <- paste0(s, sprintf("\nH\u2013M, %s", fmt_p(IX[k, "P_HIIT_vs_MICT"])))
    s })
  labs_df <- cbind(xy(rep(rmax * label_r, n), ang), label = lab)
  ticks <- cbind(xy(c(0, 0.5, 1.0), pi / n), label = c("0", "0.5", "1.0"))
  ggplot() +
    geom_path(data = rings, aes(x, y, group = r), colour = "#D9D9D9", linewidth = 0.3) +
    geom_segment(data = spokes, aes(x = x0, y = y0, xend = x, yend = y), colour = "#D9D9D9", linewidth = 0.3) +
    geom_path(data = ring(0), aes(x, y), colour = "black", linewidth = 0.3, linetype = "dashed") +
    geom_polygon(data = poly, aes(x, y, group = Group, colour = Group, fill = Group), alpha = 0.12, linewidth = 0.7) +
    geom_point(data = poly, aes(x, y, colour = Group), size = 1) +
    geom_text(data = ticks, aes(x, y, label = label), size = 1.8, colour = "#333333") +
    geom_text(data = labs_df, aes(x, y, label = label), size = 2, lineheight = 0.95) +
    scale_colour_manual(values = COL[GROUPS]) + scale_fill_manual(values = COL[GROUPS]) +
    coord_equal(clip = "off") + theme_void(base_size = BASE_SIZE, base_family = FONT) +
    theme(legend.position = "bottom", legend.title = element_blank(), legend.key.size = unit(3, "mm"),
          plot.margin = margin(8, 12, 2, 12, "mm"))
}

## ---- Supplementary: forest plot of the clinical variables ------------------
# Baseline-adjusted difference vs control in baseline-SD units (95% CI). Filled symbol = FDR q < 0.05.
draw_forest <- function(vars = NULL) {
  CL <- C2$CL; DERIVED <- c("Grip_mean", "PWV_mean", "Sway_mean", "CRF")
  if (!is.null(vars)) CL <- CL[match(vars, CL$Variable), ] else CL <- CL[!(CL$Variable %in% DERIVED), ]   # default: the 78 measured variables
  CL$y <- rev(seq_len(nrow(CL)))
  long <- do.call(rbind, lapply(c("MICT", "HIIT"), function(g) { k <- paste0(g, "_vs_C")
    data.frame(y = CL$y + ifelse(g == "MICT", 0.18, -0.18), Group = g, est = CL[[paste0("smd_", k)]],
               lo = CL[[paste0("smd_lo_", k)]], hi = CL[[paste0("smd_hi_", k)]],
               sig = ifelse(!is.na(CL[[paste0("q_", k)]]) & CL[[paste0("q_", k)]] < 0.05, g, "open")) }))
  sep <- CL$y[c(diff(CL$Domain_order) != 0, FALSE)] - 0.5
  ggplot(long) +
    geom_hline(yintercept = sep, colour = "#BBBBBB", linewidth = 0.25) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y, colour = Group), linewidth = 0.35) +
    geom_point(aes(est, y, colour = Group, shape = Group, fill = sig), size = 1.1, stroke = 0.35) +
    scale_shape_manual(values = MARKS[c("MICT", "HIIT")]) + scale_colour_manual(values = COL[c("MICT", "HIIT")]) +
    scale_fill_manual(values = c(COL[c("MICT", "HIIT")], open = "white"), guide = "none") +
    scale_y_continuous(breaks = CL$y, labels = CL$Label, expand = expansion(add = 0.8)) +
    labs(x = "Difference vs control at week 12\n(baseline-adjusted, in baseline-SD units, 95% CI)", y = NULL,
         caption = "filled: FDR q < 0.05; open: q \u2265 0.05") +
    theme(legend.position = "bottom", legend.title = element_blank(), axis.ticks.y = element_blank())
}

## ---- write the panels ------------------------------------------------------
if (!exists("SAVE_PANELS") || isTRUE(SAVE_PANELS)) {
  save_panel(draw_paired_box("Weight", "Body weight (kg)"), "Fig1B_body_weight", 70, 48)
  save_panel(draw_trajectory(), "Fig1C_clinical_trajectories", 95, 62)
  save_panel(draw_indices_radar(), "Fig1D_composite_indices_radar", 90, 90)
  save_panel(draw_forest(), "FigS_clinical_forest_all78", 90, 230)
  say("Figure 1 panels written to %s", PANEL_DIR)
}
