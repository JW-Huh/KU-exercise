#==============================================================================#
#  run_stage5.R  -  Stage 5 of the R reproduction: conditional-dependence network of changes, Figure 5
#
#  How to run
#    RStudio : open this file and press "Source"
#    Windows : double-click run_stage5.cmd
#  Needs the results of stages 3 and 4 (run_stage3.R and run_stage4.R) and the package glmnet.
#  What it does (about 2 minutes)
#    scripts/00_setup.R                 settings
#    scripts/18_network_fit.R           SPIEC-EASI (MB + StARS) on the changes, exercisers and controls
#    scripts/19_network_edges.R         edges at theta >= 0.47, fate in controls, signed modules, Fisher z contrasts
#    scripts/20_figure5_panels.R        Figure 5 panels (svg + png)
#    scripts/94_compare_stage5.R        comparison with the Python results -> logs/stage5_check.txt
#    notebooks/Figure5.Rmd              rendered to html when rmarkdown and pandoc are available
#  Everything printed here is also saved in logs/stage5_log.txt.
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
  stop("Cannot locate the R_reproduction folder. Use setwd() to go to Analysis/R_reproduction, then source('run_stage5.R').")
setwd(.here)
if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("svglite", quietly = TRUE) || !requireNamespace("glmnet", quietly = TRUE))
  source(file.path(.here, "install_packages.R"))

dir.create(file.path(.here, "logs"), showWarnings = FALSE)
.log <- file(file.path(.here, "logs", "stage5_log.txt"), open = "wt", encoding = "UTF-8")
sink(.log, split = TRUE)
.steps <- c("scripts/00_setup.R", "scripts/18_network_fit.R", "scripts/19_network_edges.R", "scripts/20_figure5_panels.R", "scripts/94_compare_stage5.R")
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
  cat("\n===== notebooks/Figure5.Rmd =====\n")
  if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
    tryCatch({ rmarkdown::render(file.path(.here, "notebooks", "Figure5.Rmd"), quiet = TRUE, envir = new.env())
               cat("notebook written: notebooks/Figure5.html\n") },
             error = function(e) cat("ERROR while rendering the notebook:", conditionMessage(e), "\n"))
  } else cat("skipped (rmarkdown or pandoc not available; open the .Rmd in RStudio and press Knit)\n")
}
cat("\n===== session =====\n"); print(utils::sessionInfo())
cat(if (.ok) "\nSTAGE 5 FINISHED\n" else "\nSTAGE 5 STOPPED WITH AN ERROR (see above)\n")
sink(); close(.log)
