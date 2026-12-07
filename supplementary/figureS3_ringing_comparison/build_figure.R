#!/usr/bin/env Rscript
##############################
# Figure S3: ringing artefact removal, PeakFuseR vs DIMSpy
##############################
# Clustered peaks above zero as called by PeakFuseR, below zero as called by DIMSpy.
# Reads the cached peak lists in data/.
#
# Usage: Rscript build_figure.R
##############################
# DIMSpy's peak list holds only what it kept, so its discards come from a second run with
# ringing_thres = 0 and nothing else changed. Peaks are matched between the two runs within
# 1 ppm: the filter acts before the cross-scan averaging, so 45 of 27,425 survivors shift by
# up to 0.685 ppm, while no two distinct peaks are closer than 1.977 ppm.
#
# PeakFuseR: collapse_ppm 5, min_fraction 0.15, snr_threshold 0, min_abs_log_snr 5.
# DIMSpy combo514: process_scans ppm 2, snr_thres 0, ringing_thres 0.001, min_fraction 0.1.
suppressPackageStartupMessages(library(data.table))
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
data_dir <- file.path(FIG_DIR, "data")

##############################
# Params
##############################
stem <- "batch04_C01_rep01_238"
window_ppm <- 50      # drawn either side of the parent
parent_lnsnr <- 7       # a parent must be at least this intense
n_panels <- 4
pf_col <- "dodgerblue3"; ds_col <- "firebrick3"; drop_col <- "grey70"

##############################
# Load one replicate's peak lists from each program
##############################
res <- readRDS(file.path(data_dir, paste0(stem, "_intermediates.RDS")))
pf <- as.data.table(res$ringing)        # clusters, with the ringing flag
raw <- as.data.table(res$raw)            # per-scan ions, common to both
# DIMSpy flags its min_fraction filter rather than applying it, so read only what passes
ds <- fread(file.path(data_dir, paste0(stem, "_combo514_step1.csv")))[fraction_flag == 1]
ds[, log_snr := log(snr)]
ds_all <- fread(file.path(data_dir, paste0(stem, "_noring_step1.csv")))[fraction_flag == 1]
setorder(ds_all, mz); setorder(ds, mz)
near <- function(q, ref, ppm = 1) {
  i <- findInterval(q, ref)
  d <- pmin(abs(q - ref[pmax(i, 1L)]), abs(q - ref[pmin(i + 1L, length(ref))]))
  d / q * 1e6 <= ppm
}
ds_drop <- ds_all[!near(mz, ds$mz)]
ds_drop[, log_snr := log(snr)]
cat(sprintf("  %s: PeakFuseR %s clusters (%s flagged as ringing) | DIMSpy %s peaks\n",
            sub("batch04_", "", stem), format(nrow(pf), big.mark = ","),
            format(sum(pf$is_ringing == 1), big.mark = ","), format(nrow(ds), big.mark = ",")))
cat(sprintf("  DIMSpy removed %s peaks as ringing (%.1f%% of %s before the filter)\n",
            format(nrow(ds_drop), big.mark = ","), 100 * nrow(ds_drop) / nrow(ds_all),
            format(nrow(ds_all), big.mark = ",")))

##############################
# Parents where DIMSpy retains satellites and PeakFuseR keeps only the parent
##############################
parents <- pf[is_ringing != 1 & log_snr >= parent_lnsnr][order(-log_snr)]
examples <- rbindlist(lapply(seq_len(nrow(parents)), function(i) {
  p <- parents[i]; w <- p$mz * window_ppm * 1e-6
  sat <- ds[abs(mz - p$mz) <= w & abs(mz - p$mz) > p$mz * 1.5e-6]
  kept <- pf[abs(mz - p$mz) <= w & is_ringing != 1]
  if (nrow(sat) < 2 || nrow(kept) != 1) return(NULL)
  data.table(mz = p$mz, lnsnr = p$log_snr, n_sat = nrow(sat),
             max_pct = 100 * max(sat$snr) / exp(p$log_snr),
             n_drop = nrow(pf[abs(mz - p$mz) <= w & is_ringing == 1]))
}))
setorder(examples, -n_drop)
examples <- examples[!duplicated(round(mz, 2))][seq_len(n_panels)]
cat(sprintf("  drawing the %d parents with the most ringing-flagged neighbours\n", nrow(examples)))

##############################
# Draw: PeakFuseR above the axis, DIMSpy below
##############################
draw <- function() {
  par(mfrow = c(2, 2), mar = c(4.4, 4.4, 2.8, 1.0), mgp = c(2.6, 0.7, 0), las = 1)
  for (i in seq_len(nrow(examples))) {
    e <- examples[i]; w <- e$mz * window_ppm * 1e-6
    lo <- e$mz - w; hi <- e$mz + w
    a <- pf[mz >= lo & mz <= hi]; b <- ds[mz >= lo & mz <= hi]
    yl <- max(c(a$log_snr, b$log_snr)) * 1.15
    ppm_of <- function(x) (x - e$mz) / e$mz * 1e6
    plot(NA, xlim = c(-window_ppm, window_ppm), ylim = c(-yl, yl),
         xlab = "Offset from parent (ppm)", ylab = "lnSNR", cex.lab = 1.2, cex.axis = 1.1)
    abline(h = 0, col = "grey40")
    drop <- a[is_ringing == 1]; keep <- a[is_ringing != 1]
    rw <- raw[mz >= lo & mz <= hi]
    points(ppm_of(rw$mz), rw$log_snr, pch = 46, col = "grey45")
    points(ppm_of(rw$mz), -rw$log_snr, pch = 46, col = "grey45")
    if (nrow(drop)) segments(ppm_of(drop$mz), 0, ppm_of(drop$mz), drop$log_snr,
                             col = drop_col, lwd = 2)
    if (nrow(keep)) segments(ppm_of(keep$mz), 0, ppm_of(keep$mz), keep$log_snr,
                             col = pf_col, lwd = 3.5)
    bd <- ds_drop[mz >= lo & mz <= hi]
    if (nrow(bd)) segments(ppm_of(bd$mz), 0, ppm_of(bd$mz), -bd$log_snr, col = drop_col, lwd = 2)
    if (nrow(b)) segments(ppm_of(b$mz), 0, ppm_of(b$mz), -b$log_snr, col = ds_col, lwd = 3.5)
    mtext(sprintf("m/z %.4f", e$mz), side = 3, line = 0.5, font = 2, cex = 0.95)
    if (i == 1) {
      legend("topright", bty = "n", cex = 1.0, seg.len = 1.4,
             lwd = c(3.5, NA, 2), pch = c(NA, 16, NA), pt.cex = c(NA, 0.45, NA),
             col = c(pf_col, "grey45", drop_col),
             legend = c("PeakFuseR kept", "raw ions", "not retained"))
      legend("bottomright", bty = "n", cex = 1.0, seg.len = 1.4,
             lwd = c(3.5, 2), col = c(ds_col, drop_col),
             legend = c("DIMSpy kept", "not retained"))
    }
  }
}
out <- file.path(FIG_DIR, "figureS3_ringing_comparison")
pdf(paste0(out, ".pdf"), width = 9.4, height = 8.2, pointsize = 13); draw(); invisible(dev.off())
png(paste0(out, ".png"), width = 9.4, height = 8.2, units = "in", res = 200, pointsize = 13)
draw(); invisible(dev.off())

##############################
# Summary
##############################
for (i in seq_len(nrow(examples))) {
  e <- examples[i]
  w <- e$mz * window_ppm * 1e-6
  nd <- nrow(ds_drop[mz >= e$mz - w & mz <= e$mz + w])
  cat(sprintf("  m/z %.4f (lnSNR %.2f): PeakFuseR dropped %d as ringing, kept 1 | DIMSpy dropped %d, kept %d satellites, tallest %.1f%% of parent\n",
              e$mz, e$lnsnr, e$n_drop, nd, e$n_sat, e$max_pct))
}
cat("  wrote figureS3_ringing_comparison.pdf and .png\n")
