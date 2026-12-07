#!/usr/bin/env Rscript
##############################
# MasterScript.R -- draw every figure in the manuscript
##############################
# Each figure resolves its own paths, so this only runs them in turn and reports which
# succeeded.
# Usage: Rscript MasterScript.R
##############################
ROOT <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))

figures <- c(
  "figure_02_mtbls79_pareto",
  "figure_03_cb_validation",
  "figure_04_aed_validation",
  "supplementary/figureS1_qq_normality",
  "supplementary/figureS2_clustering_mechanism",
  "supplementary/figureS3_ringing_comparison",
  "supplementary/figureS4_calibration_cdf",
  "supplementary/figureS5_detection_probability")

ok <- logical(length(figures))
for (i in seq_along(figures)) {
  script <- file.path(ROOT, figures[i], "build_figure.R")
  cat(sprintf("[%d/%d] %s\n", i, length(figures), figures[i]))
  status <- system2("Rscript", script, stdout = NULL, stderr = NULL)
  ok[i] <- status == 0
  cat(if (ok[i]) "  done\n" else "  FAILED\n")
}
cat(sprintf("\n%d of %d figures drawn\n", sum(ok), length(ok)))
if (any(!ok)) {
  cat("failed:\n"); cat(paste0("  ", figures[!ok], collapse = "\n"), "\n")
  quit(status = 1)
}
