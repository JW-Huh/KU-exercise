#==============================================================================#
#  run_stage4.R  -  Stage 4 of the R reproduction: taxon-clinical screen in the exercisers, Figure 4
#
#  How to run
#    RStudio : open this file and press "Source"
#    Windows : double-click run_stage4.cmd
#  What it does (about 3 minutes)
#    scripts/00_setup.R, 01_import.R     settings and data
#    scripts/13_screen.R                C_w and delta-rho for 181 taxa x 39 clinical variables
#    scripts/14_screen_permutation.R    within-arm permutation: agreement beyond the shared response to exercise
#    scripts/15_carriers.R              carriers-only statistics and the displayed pairs
#    scripts/16_kleb_copro.R            insulin change by baseline carriage of Klebsiella and Coprobacillus
#    scripts/17_figure4_panels.R        Figure 4 panels (svg + png)
#    scripts/93_compare_stage4.R        comparison with the Python results -> logs/stage4_check.txt
#    notebooks/Figure4.Rmd              rendered to html when rmarkdown and pandoc are available
#  Everything printed here is also saved in logs/stage4_log.txt.
#==============================================================================#
.here <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub("^--file=", "", a[1]), winslash = "/", mustWork = FALSE)))
  for (i in rev(seq_len(sys.nframe()))) { of <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL); if (!is.null(of)) return(dirname(normalizePath(of, winslash = "/", mustWork = FALSE))) }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(p)) return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
  }
  getwd()
})
if (!file.exists(file.path(.here, "scripts", "00_setup.R")))
  stop("Cannot locate the R_reproduction folder. Use setwd() to go to Analysis/R_reproduction, then source('run_stage4.R').")
setwd(.here)
if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("svglite", quietly = TRUE))
  source(file.path(.here, "install_packages.R"))

dir.create(file.path(.here, "logs"), showWarnings = FALSE)
.log <- file(file.path(.here, "logs", "stage4_log.txt"), open = "wt", encoding = "UTF-8")
sink(.log, split = TRUE)
.steps <- c("scripts/00_setup.R", "scripts/01_import.R", "scripts/13_screen.R", "scripts/14_screen_permutation.R", "scripts/15_carriers.R", "scripts/16_kleb_copro.R", "scripts/17_figure4_panels.R", "scripts/93_compare_stage4.R")
.ok <- TRUE
for (.s in .steps) {
  cat("\n=====", .s, "=====\n"); .t0 <- Sys.time()
  .r <- tryCatch(withCallingHandlers(source(file.path(.here, .s), local = FALSE, encoding = "UTF-8"),
                                     warning = function(w) { cat("WARNING:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") }),
                 error = function(e) { cat("ERROR in", .s, ":", conditionMessage(e), "\n"); cat("call:", paste(deparse(conditionCall(e)), collapse = " "), "\n"); NULL })
  if (is.null(.r)) { .ok <- FALSE; break }
  cat(sprintf("done in %.1f s\n", as.numeric(difftime(Sys.time(), .t0, units = "secs"))))
}
if (.ok) {
  cat("\n===== notebooks/Figure4.Rmd =====\n")
  if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
    tryCatch({ rmarkdown::render(file.path(.here, "notebooks", "Figure4.Rmd"), quiet = TRUE, envir = new.env())
               cat("notebook written: notebooks/Figure4.html\n") },
             error = function(e) cat("ERROR while rendering the notebook:", conditionMessage(e), "\n"))
  } else cat("skipped (rmarkdown or pandoc not available; open the .Rmd in RStudio and press Knit)\n")
}
cat("\n===== session =====\n"); print(utils::sessionInfo())
cat(if (.ok) "\nSTAGE 4 FINISHED\n" else "\nSTAGE 4 STOPPED WITH AN ERROR (see above)\n")
sink(); close(.log)
