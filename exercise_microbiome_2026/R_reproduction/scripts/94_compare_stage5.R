#==============================================================================#
#  94_compare_stage5.R  -  check the R tables of stage 5 against the Python tables
#  Result: logs/stage5_check.txt
#  Module labels come from a randomised optimiser; they are compared by the adjusted Rand index.
#==============================================================================#
if (!exists("ROOT")) stop("Run scripts/00_setup.R first (or simply run run_stage5.R).")
res <- c(
  compare_table("74_node_set_species", "node"),
  compare_table("73_edge_fate_species_theta0.47", c("u", "v")),
  compare_table("80_network_fate_by_kind_species", "kind"),
  compare_table("73_modules_species_theta0.47", "node", skip = "^(label|module|module_name|label_tier)$"),
  compare_table("65_fig5_control_contrast", c("level", "taxon", "variable"), skip = "partial|Cw|same_|^S_|^d_S|^P_d_S|^d_Cw|^P_d_Cw|^spec_|^ctrl_pattern$|^label$|^n_used_"))
ari <- function(a, b) { tb <- table(a, b); cs <- function(x) sum(choose(x, 2)); n <- cs(sum(tb)); ex <- cs(rowSums(tb)) * cs(colSums(tb)) / n
  (cs(tb) - ex) / ((cs(rowSums(tb)) + cs(colSums(tb))) / 2 - ex) }
fr <- file.path(OUT_DIR, "73_modules_species_theta0.47.tsv"); fp <- file.path(REF_DIR, "73_modules_species_theta0.47.tsv")
if (file.exists(fr) && file.exists(fp)) { r <- read_tsv(fr); p <- read_tsv(fp); k <- intersect(r$node, p$node); a <- r$module[match(k, r$node)]; b <- p$module[match(k, p$node)]
  res <- c(res, "", sprintf("modules, R vs Python: adjusted Rand index = %.3f over %d nodes; R sizes: %s; Python sizes: %s", ari(a, b), length(k),
                            paste(names(table(a)), table(a), sep = "=", collapse = " "), paste(names(table(b)), table(b), sep = "=", collapse = " "))) }
write_check("5", res, c("strict tolerance 1e-6", sprintf("theta and coefficient matrices of the paper used: %s", if (exists("USE_PYTHON_NETWORK")) USE_PYTHON_NETWORK else NA)))
