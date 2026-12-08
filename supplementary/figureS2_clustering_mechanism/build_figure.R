#!/usr/bin/env Rscript
##############################
# Figure S2: clustering mechanism, PeakFuseR vs DIMSpy
##############################
# One narrow m/z window (351.1636-351.1830) in two technical replicates. Both programs given
# the same raw file. Reads the cached intermediates and DIMSpy peak lists in data/.
#
# Usage: Rscript build_figure.R
##############################
# DIMSpy flags its min_fraction filter rather than applying it, so its peak lists are read
# with fraction_flag == 1.
#
# Both programs at the operating point selected in Figure 2.
# PeakFuseR combo 10407: collapse_ppm 5, min_fraction 0.15, snr_threshold 0,
#   coef_mode per_subset, metric BIC, var_percentile 75.
# DIMSpy combo 514: process_scans ppm 2, snr_thres 0, ringing_thres 0.001, min_fraction 0.1.
suppressPackageStartupMessages(library(data.table))
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
data_dir <- file.path(FIG_DIR, "data")

##############################
# Params
##############################
win <- c(351.1636, 351.1830)
reps <- list(
  list(f = "aed_2a_G07_intermediates.RDS", lab = "Replicate 1", t = "2a_G07",
       ds = "AgarBlox_OPT004_2a_G07_08Jan21_Pos_Stich_1kV_prod_step1.csv"),
  list(f = "aed_2a_E07_intermediates.RDS", lab = "Replicate 2", t = "2a_E07",
       ds = "AgarBlox_OPT004_2a_E07_08Jan21_Pos_Stich_1kV_prod_step1.csv"))
pf_col <- "dodgerblue3"; ds_col <- "firebrick3"; gs_col <- "mediumorchid"

load_rep <- function(j) {
  r <- readRDS(file.path(data_dir, j$f))
  list(raw = as.data.table(r$raw), coefs = r$coefs,
       fin = data.table(mz = r$output$mz, log_snr = r$output$log_snr),
       ds = fread(file.path(data_dir, j$ds))[fraction_flag == 1],
       lab = j$lab, t = j$t)
}
D <- lapply(reps, load_rep)
# a little either side, so the three groups fill the panel and the fitted widths read
# at a comparable scale to the rest of the supplement
pad <- (win[2] - win[1]) * 0.30
lo <- win[1] - pad; hi <- win[2] + pad

##############################
# Plotting commands
##############################
# Contours are clipped at lnSNR 0: DIMSpy fits no Gaussian, so shading its half would imply
# a model it does not have.
# Every gap is drawn and labelled. A gap of a couple of ppm is narrower than its own label
# and lands among the peak bars, so those are moved out to deep_lnsnr, past the ends of the
# bars, where there is room for both the arrow and the text.
tight_ppm <- 5
deep_lnsnr <- 1.2
gaps <- function(x, ycen, col, above, off) {
  if (length(x) < 2) return(invisible(NULL))
  x <- sort(x)
  for (i in seq_len(length(x) - 1L)) {
    d <- (x[i+1L] - x[i]) / x[i] * 1e6
    tight <- d < tight_ppm
    y <- if (tight) (if (above) deep_lnsnr else -deep_lnsnr) else ycen
    arrows(x[i], y, x[i+1L], y, col = "grey15", lwd = 1.4,
           length = 0.05, angle = 25, code = 3)
    step <- if (tight) off * 1.9 else off
    text((x[i] + x[i+1L]) / 2, y + if (above) step else -step,
         sprintf("%.1f ppm", d), cex = 0.68, col = col)
  }
}
ellipse <- function(mx, my, sx, sy, k, col) {
  th <- seq(0, 2*pi, length.out = 240)
  polygon(mx + k*sx*cos(th), pmax(my + k*sy*sin(th), 0), col = col, border = NA)
}
draw <- function() {
  yl <- max(sapply(D, function(d) {
    rw <- d$raw[mz >= lo & mz <= hi]; dp <- d$ds[mz >= lo & mz <= hi]
    max(c(rw$log_snr, if (nrow(dp)) log(dp$snr) else 0), 0) })) * 1.3
  par(mfrow = c(1, 2), mgp = c(2.6, 0.7, 0), las = 1, lend = 1)
  for (d in D) {
    first <- d$t == "2a_G07"
    par(mar = if (first) c(4.4, 4.4, 2.8, 1.6) else c(4.4, 4.4, 2.8, 2.8))
    a <- d$coefs[1]; b <- d$coefs[2]
    fp <- d$fin[mz >= lo & mz <= hi][order(mz)]
    dp <- d$ds[mz >= lo & mz <= hi]
    rw <- d$raw[mz >= lo & mz <= hi]
    plot(NA, xlim = c(lo, hi), ylim = c(-yl, yl), xlab = "m/z",
         ylab = "lnSNR", xaxt = "n", yaxt = "n", cex.lab = 1.2)
    axis(1, at = pretty(c(lo, hi), 4), labels = sprintf("%.4f", pretty(c(lo, hi), 4)),
         cex.axis = 1.1)
    axis(2, at = pretty(c(-yl, yl), 6), labels = abs(pretty(c(-yl, yl), 6)), cex.axis = 1.1)
    # rings out to 3 sigma: the fitted m/z width is a few tenths of a ppm
    rings <- c(3, 2.25, 1.5, 0.75)
    for (i in seq_len(nrow(fp))) for (k in rings)
      ellipse(fp$mz[i], fp$log_snr[i], a * fp$mz[i], b, k,
              adjustcolor(gs_col, c(0.14, 0.24, 0.36, 0.46)[match(k, rings)]))
    abline(h = 0, col = "grey40")
    segments(fp$mz, 0, fp$mz, fp$log_snr, col = pf_col, lwd = 3)
    if (nrow(dp)) segments(dp$mz, 0, dp$mz, -log(dp$snr), col = ds_col, lwd = 3)
    gaps(fp$mz, yl * 0.045, pf_col, TRUE, yl * 0.035)
    if (nrow(dp)) gaps(dp$mz, -yl * 0.045, ds_col, FALSE, yl * 0.035)
    points(rw$mz, rw$log_snr, pch = 16, cex = 0.5, col = "grey20")
    points(rw$mz, -rw$log_snr, pch = 16, cex = 0.5, col = "grey20")
    if (first) {
      legend("topright", bty = "n", cex = 0.92, seg.len = 1.4, lwd = 3.5, col = pf_col,
             legend = "PeakFuseR kept")
      legend("bottomright", bty = "n", cex = 0.92, seg.len = 1.4, lwd = 3.5, col = ds_col,
             legend = "DIMSpy kept")
      legend("topleft", bty = "n", cex = 0.92, y.intersp = 1.15,
             pch = c(15, 16), pt.cex = c(1.6, 0.7),
             col = c(adjustcolor(gs_col, 0.3), "grey20"),
             legend = c("Gaussian contour", "raw ions"))
    }
    mtext(d$lab, side = 3, line = 0.5, font = 2, cex = 0.95)
  }
}
out <- file.path(FIG_DIR, "figureS2_clustering_mechanism")
pdf(paste0(out, ".pdf"), width = 14.5, height = 5.4, pointsize = 13); draw(); invisible(dev.off())
png(paste0(out, ".png"), width = 14.5, height = 5.4, units = "in", res = 200, pointsize = 13)
draw(); invisible(dev.off())

##############################
# Summary
##############################
for (d in D) {
  fp <- d$fin[mz >= lo & mz <= hi][order(mz)]
  dp <- d$ds[mz >= lo & mz <= hi]
  cat(sprintf("  %s: PeakFuseR %d vs DIMSpy %d | raw ions %d | DIMSpy at %s\n",
      d$t, nrow(fp), nrow(dp), nrow(d$raw[mz >= lo & mz <= hi]),
      if (nrow(dp)) paste(sprintf("%.4f", sort(dp$mz)), collapse = ", ") else "nothing"))
}
a <- D[[1]]$fin[mz >= lo & mz <= hi][order(mz)]$mz
b <- D[[2]]$fin[mz >= lo & mz <= hi][order(mz)]$mz
cat(sprintf("  PeakFuseR replicate agreement: max %.2f ppm across %d matched peaks\n",
            max(abs(a - b) / a * 1e6), length(a)))
cat("  wrote figureS2_clustering_mechanism.pdf and .png\n")
