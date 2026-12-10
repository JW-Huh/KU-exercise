#==============================================================================#
#  21_figureS2B_panel.R  -  Supplementary Fig. S2B: functional categories over- or under-represented
#                           among the KEGG orthologs that differ between groups
#
#  How to run (from Analysis/R_reproduction)
#    source("scripts/00_setup.R"); source("scripts/21_figureS2B_panel.R")
#  Input
#    Analysis/v9_functional_categories/tables/sensitivity_tests_KO.tsv   (Python: p114_sensitivity_tests.py)
#    The label-randomisation test (2,000 permutations) is NOT repeated here; this script only draws the panel
#    from that table, as the Python script p117_figure6_flow.py (draw_B) does.
#  What is drawn
#    x      excess share = share of the category with P < 0.05 (baseline-adjusted ANCOVA) minus the share
#           over all categorised orthologs (dashed line at 0), in percentage points
#    colour -log10 P of the excess (capped at 3); black outline and * for P < 0.05, ** for q < 0.05
#           across the categories of a comparison
#    size   number of orthologs in the category (in brackets after its name)
#    bar    functional group of the category
#  Panel size
#    A level with more than N_REF categories (KO: 18) is drawn with a smaller row pitch, so that the panel
#    keeps the size of a panel with N_REF = 12 categories (184 x 80.4 mm) and fits Supplementary Fig. S2
#    without a change of proportions. Set N_REF <- NA for the former layout (3.7 mm per category).
#  Differences from the Python panel: the two lines of each panel title have one font size, and the
#  hints under the axes ("less than average", "more") are left out.
#  This file is kept in plain ASCII; non-ASCII symbols are written as \u escapes.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first.")
LEVEL <- "KO"                      # "KO" (figure) or "EC"
ROW_MM <- 3.7; N_REF <- 12         # row pitch (mm) and the number of categories whose panel height is kept
CONTRASTS <- c(MICT_vs_C = "MICT vs control", HIIT_vs_C = "HIIT vs control", HIIT_vs_MICT = "HIIT vs MICT")
UPCOL <- c("Ecological interaction" = "#71BE81", "Biomolecule metabolism" = "#DB9261", "Energy metabolism" = "#E6B750",
           "Information processing" = "#7BAADD", "Cellular processes" = "#A991CF")
FS <- 5.6; P_CAP <- 3

.f <- file.path(ROOT, "v9_functional_categories", "tables", paste0("sensitivity_tests_", LEVEL, ".tsv"))
if (!file.exists(.f)) stop("Not found: ", .f, "  (written by v9_functional_categories/scripts/p114_sensitivity_tests.py)")
S2 <- read_tsv(.f); S2 <- S2[S2$contrast %in% names(CONTRASTS), ]
cats <- unique(S2$assigned_category)                      # the table keeps the order of the figure (group, then category)
stopifnot(all(S2$upper_category %in% names(UPCOL)), all(table(S2$assigned_category) == length(CONTRASTS)))
n_cat <- length(cats); unit_name <- if (LEVEL == "KO") "KOs" else "EC numbers"
row_mm <- if (is.na(N_REF)) ROW_MM else ROW_MM * min(1, N_REF / n_cat)
k_size <- min(1, 1.25 * (row_mm / ROW_MM)^2)              # dot areas follow the row pitch
W_MM <- 184; H_MM <- 36 + row_mm * n_cat

n_of <- tapply(S2$n, S2$assigned_category, function(v) v[1])
S2$y <- n_cat + 1 - match(S2$assigned_category, cats)     # first category at the top
ov <- tapply(S2$overall_pct, S2$contrast, function(v) v[1])
S2$panel <- factor(S2$contrast, levels = names(CONTRASTS),
                   labels = sprintf("%s\nP < 0.05 in %.0f %% of all %s", CONTRASTS, ov[names(CONTRASTS)], unit_name))
S2$logp <- pmin(-log10(S2$P_excess), P_CAP); S2$sig <- S2$P_excess < 0.05
S2$mark <- ifelse(!S2$sig, "", ifelse(S2$q_excess < 0.05, "**", "*"))
area <- function(n) k_size * (7 + n / if (LEVEL == "KO") 5.5 else 3.2)   # marker area in pt^2, as in the Python panel
diam <- function(n) sqrt(area(n)) / ggplot2::.pt                         # ggplot point size (mm)
S2$d <- diam(S2$n)
lim <- ceiling(max(abs(S2$excess_pct)) / 5) * 5 + 3
S2$xmark <- S2$excess_pct + ifelse(S2$excess_pct > 0, 1, -1) * (S2$d / 2 / 30 * 2 * lim + lim * 0.035)   # 30 mm = width of one panel
bands <- data.frame(y = seq(1, n_cat, by = 2))                 # every second row is shaded
sw <- data.frame(y = n_cat + 1 - seq_len(n_cat), group = factor(S2$upper_category[match(cats, S2$assigned_category)], levels = names(UPCOL)),
                 panel = factor(levels(S2$panel)[1], levels = levels(S2$panel)))
sw$xmin <- -lim - 4.6 / 30 * 2 * lim; sw$xmax <- -lim - 1.0 / 30 * 2 * lim
sz_breaks <- if (LEVEL == "KO") c(50, 150, 250) else c(20, 50, 100, 150)

p_S2B <- ggplot(S2) +
  geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5), fill = "#F6F6F6", colour = NA) +
  geom_rect(data = sw, aes(xmin = xmin, xmax = xmax, ymin = y - 0.36, ymax = y + 0.36, fill = group), colour = NA) +
  geom_segment(aes(x = 0, xend = excess_pct, y = y, yend = y), colour = "#BDBDBD", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "#C8382C", linewidth = 0.3, linetype = "22") +
  geom_point(data = S2[!S2$sig, ], aes(excess_pct, y, size = d, colour = logp), shape = 16) +
  geom_point(data = S2[!S2$sig, ], aes(excess_pct, y, size = d), shape = 1, colour = "#777777", stroke = 0.15) +
  geom_point(data = S2[S2$sig, ], aes(excess_pct, y, size = d, colour = logp), shape = 16) +
  geom_point(data = S2[S2$sig, ], aes(excess_pct, y, size = d), shape = 1, colour = "black", stroke = 0.35) +
  geom_text(data = S2[S2$sig, ], aes(xmark, y, label = mark, hjust = ifelse(excess_pct > 0, 0, 1)), vjust = 0.78,
            size = (FS + if (row_mm >= ROW_MM) 1.2 else 0.4) / ggplot2::.pt, fontface = "bold", family = FONT) +
  facet_wrap(~panel, nrow = 1) +
  scale_colour_gradient(low = "#F7E5E7", high = "#A74253", limits = c(0, P_CAP), breaks = 0:3, name = expression(-log[10] ~ italic(P))) +
  scale_size_identity(guide = "legend", breaks = diam(sz_breaks), labels = sz_breaks, name = unit_name) +
  scale_fill_manual(values = UPCOL, name = NULL, drop = FALSE) +
  scale_y_continuous(breaks = n_cat + 1 - seq_len(n_cat), labels = sprintf("%s  (%d)", cats, as.integer(n_of[cats]))) +
  coord_cartesian(xlim = c(-lim, lim), ylim = c(0.4, n_cat + 0.6), expand = FALSE, clip = "off") +   # limits here, not in the scales: the group bars lie left of the first panel
  labs(x = sprintf("Excess share of %s with P < 0.05 (%% points)", unit_name), y = NULL) +
  guides(colour = guide_colourbar(order = 1, barwidth = unit(2.2, "mm"), barheight = unit(15, "mm")),
         size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "#AAAAAA", colour = "#555555", stroke = 0.2)),
         fill = guide_legend(order = 3)) +
  theme_pub() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = FS - 0.3, margin = margin(r = 7, unit = "mm")), axis.text.x = element_text(size = FS),
        axis.title.x = element_text(size = FS, margin = margin(t = 2, unit = "mm")),
        strip.text = element_text(size = FS + 0.6, lineheight = 1.05, margin = margin(b = 1.2, unit = "mm")),
        strip.clip = "off", panel.spacing.x = unit(7, "mm"),
        legend.title = element_text(size = FS - 0.8), legend.text = element_text(size = FS - 1), legend.key.height = unit(max(2.6, row_mm), "mm"),
        legend.spacing.y = unit(1.5, "mm"), plot.margin = margin(2, 2, 2, 2, "mm"))

save_panel(p_S2B, paste0("FigS2B_category_sensitivity_", LEVEL), W_MM, H_MM)
write_table(S2[, c("contrast", "assigned_category", "upper_category", "n", "share_pct", "overall_pct", "excess_pct", "P_excess", "q_excess")],
            paste0("S2B_category_excess_", LEVEL))
say("FigS2B (%s): %d categories, row pitch %.2f mm, panel %.0f x %.1f mm; P < 0.05 in %d cells, q < 0.05 in %d",
    LEVEL, n_cat, row_mm, W_MM, H_MM, sum(S2$sig), sum(S2$q_excess < 0.05))
