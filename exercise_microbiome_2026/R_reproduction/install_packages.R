# install_packages.R - installs the CRAN packages used by the R reproduction edition (only the missing ones).
# ggplot2 (figures), svglite (svg export), rmarkdown/knitr (notebooks), glmnet (lasso of the network in stage 5).
pk <- c("ggplot2", "svglite", "rmarkdown", "knitr", "glmnet")
miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  message("Installing: ", paste(miss, collapse = ", "))
  install.packages(miss, repos = "https://cloud.r-project.org")
} else message("All packages are already installed.")
