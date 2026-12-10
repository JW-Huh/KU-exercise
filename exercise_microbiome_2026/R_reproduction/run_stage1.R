#==============================================================================#
#  run_stage1.R  -  Stage 1 of the R reproduction: import, clinical response, Figure 1
#
#  How to run
#    RStudio : open this file and press "Source"
#    Windows : double-click run_stage1.cmd
#  What it does
#    1. scripts/00_setup.R            paths, theme, statistics helpers
#    2. scripts/01_import.R           abundance tables and clinical matrices
#    3. scripts/02_clinical.R         ANCOVA, paired tests, Table 1, trajectories, composite indices
#    4. scripts/02b_figure1_panels.R  Figure 1 panels (svg + png)
#    5. scripts/90_compare_stage1.R   comparison with the Python results -> logs/stage1_check.txt
#    6. notebooks/Figure1.Rmd         rendered to html when rmarkdown and pandoc are available
#  Everything printed here is also saved in logs/stage1_log.txt.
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
  stop("Cannot locate the R_reproduction folder. Use setwd() to go to Analysis/R_reproduction, then source('run_stage1.R').")
setwd(.here)
if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("svglite", quietly = TRUE))
  source(file.path(.here, "install_packages.R"))

dir.create(file.path(.here, "logs"), showWarnings = FALSE)
.log <- file(file.path(.here, "logs", "stage1_log.txt"), open = "wt", encoding = "UTF-8")
sink(.log, split = TRUE)
.steps <- c("scripts/00_setup.R", "scripts/01_import.R", "scripts/02_clinical.R", "scripts/02b_figure1_panels.R", "scripts/90_compare_stage1.R")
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
  cat("\n===== notebooks/Figure1.Rmd =====\n")
  if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
    tryCatch({ rmarkdown::render(file.path(.here, "notebooks", "Figure1.Rmd"), quiet = TRUE, envir = new.env())
               cat("notebook written: notebooks/Figure1.html\n") },
             error = function(e) cat("ERROR while rendering the notebook:", conditionMessage(e), "\n"))
  } else cat("skipped (rmarkdown or pandoc not available; open the .Rmd in RStudio and press Knit)\n")
}
cat("\n===== session =====\n"); print(utils::sessionInfo())
cat(if (.ok) "\nSTAGE 1 FINISHED\n" else "\nSTAGE 1 STOPPED WITH AN ERROR (see above)\n")
sink(); close(.log)
