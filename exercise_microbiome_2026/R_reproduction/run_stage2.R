#==============================================================================#
#  run_stage2.R  -  Stage 2 of the R reproduction: diversity, ternary plot, LEfSe, Figure 2
#
#  How to run
#    RStudio : open this file and press "Source"
#    Windows : double-click run_stage2.cmd
#  What it does (stage 1 is run again first; it takes a few seconds)
#    scripts/00_setup.R ... 90_compare_stage1.R   stage 1
#    scripts/03_diversity.R           alpha and beta diversity, PERMANOVA, axis tests
#    scripts/04_rarefaction_curves.R  rarefaction curves
#    scripts/05_ternary.R             ternary table of week-12 abundance
#    scripts/06_lefse.R               LEfSe-style discriminant analysis
#    scripts/07_figure2_panels.R      Figure 2 panels (svg + png)
#    scripts/91_compare_stage2.R      comparison with the Python results -> logs/stage2_check.txt
#    notebooks/Figure2.Rmd            rendered to html when rmarkdown and pandoc are available
#  Everything printed here is also saved in logs/stage2_log.txt.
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
  stop("Cannot locate the R_reproduction folder. Use setwd() to go to Analysis/R_reproduction, then source('run_stage2.R').")
setwd(.here)
if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("svglite", quietly = TRUE))
  source(file.path(.here, "install_packages.R"))

dir.create(file.path(.here, "logs"), showWarnings = FALSE)
.log <- file(file.path(.here, "logs", "stage2_log.txt"), open = "wt", encoding = "UTF-8")
sink(.log, split = TRUE)
.steps <- c("scripts/00_setup.R", "scripts/01_import.R", "scripts/02_clinical.R", "scripts/02b_figure1_panels.R", "scripts/90_compare_stage1.R",
            "scripts/03_diversity.R", "scripts/04_rarefaction_curves.R", "scripts/05_ternary.R", "scripts/06_lefse.R",
            "scripts/07_figure2_panels.R", "scripts/91_compare_stage2.R")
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
  cat("\n===== notebooks/Figure2.Rmd =====\n")
  if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
    tryCatch({ rmarkdown::render(file.path(.here, "notebooks", "Figure2.Rmd"), quiet = TRUE, envir = new.env())
               cat("notebook written: notebooks/Figure2.html\n") },
             error = function(e) cat("ERROR while rendering the notebook:", conditionMessage(e), "\n"))
  } else cat("skipped (rmarkdown or pandoc not available; open the .Rmd in RStudio and press Knit)\n")
}
cat("\n===== session =====\n"); print(utils::sessionInfo())
cat(if (.ok) "\nSTAGE 2 FINISHED\n" else "\nSTAGE 2 STOPPED WITH AN ERROR (see above)\n")
sink(); close(.log)
