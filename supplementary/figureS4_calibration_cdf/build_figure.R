#!/usr/bin/env Rscript
##############################
# Figure S4: Step 2 calibration brings batches together
##############################
# Empirical CDF of the per-replicate ppm offset, before and after the Step 2 correction,
# split by batch. Reads the cache prepare_data.R writes to data/.
#
# 182 AED sample files across two acquisition batches (1a, 11 Jan 21; 2a, 08 Jan 21), each
# contributing the median signed deviation of its peaks from the global reference. This
# shows the files brought onto a common scale, which is what Step 3 needs to match features
# across them; it is not a statement about absolute mass accuracy.
#
# Usage: Rscript build_figure.R
suppressPackageStartupMessages(library(data.table))

FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
data_dir <- file.path(FIG_DIR, "data")
cache <- file.path(data_dir, "step2_panels_cache.rds")
out <- file.path(FIG_DIR, "figureS4_calibration_cdf")

x <- readRDS(cache)
st <- as.data.table(x$stems); dv <- as.data.table(x$dev)
# five failed injections contribute no deviation: no peak lands near a reference feature
dropped <- dv[n == 0]
dv <- dv[n > 0]
d <- dv[, .(dev = dev[1]), by = .(file, plate)]   # one row per file already
d <- merge(d, st[, .(file = .I, ppm_shift)], by = "file")
d[, post := dev - ppm_shift]

cat(sprintf("  %d files plotted, %d excluded with no peaks near the reference\n",
            nrow(d), nrow(dropped)))
lab <- c("1a" = "Batch 1", "2a" = "Batch 2")
col <- c("1a" = "#1f77b4", "2a" = "#d95f02")
xr <- range(c(d$dev, d$post)) * 1.05

panel <- function(column, title) {
  plot(NA, xlim = xr, ylim = c(0, 1), xlab = "Median mass deviation from reference (ppm)",
       ylab = "Cumulative fraction of replicates", cex.lab = 1.2, cex.axis = 1.1)
  abline(v = 0, col = "grey70", lty = 2)
  for (p in names(lab)) {
    v <- sort(d[plate == p][[column]])
    e <- ecdf(v)
    xs <- unique(v)
    # one step per file, so the gap between the curves is the batch effect itself
    lines(c(xr[1], xs, xr[2]), c(0, e(xs), 1), type = "s", col = col[p], lwd = 3)
  }
  mtext(title, side = 3, line = 0.5, font = 2, cex = 0.95)
}
draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.4, 4.6, 2.6, 1.2), mgp = c(2.6, 0.7, 0), las = 1)
  panel("dev", "Before offset correction")
  legend("topleft", bty = "n", cex = 1.0, lwd = 3, seg.len = 1.4,
         col = col[names(lab)], legend = lab)
  panel("post", "After offset correction")
}
for (dev_fn in list(
  function() pdf(paste0(out, ".pdf"), width = 10.5, height = 4.8, pointsize = 13),
  function() png(paste0(out, ".png"), width = 10.5, height = 4.8, units = "in",
                 res = 200, pointsize = 13))) {
  dev_fn(); draw(); invisible(dev.off())
}

g <- function(k) abs(diff(d[, median(get(k)), by = plate]$V1))
cat(sprintf("  %d files: %s\n", nrow(d),
            paste(sprintf("%s n=%d", names(lab), d[, .N, by = plate]$N), collapse = ", ")))
cat(sprintf("  batch gap  %.3f ppm -> %.3f ppm  (%.0f%% closed)\n",
            g("dev"), g("post"), 100 * (1 - g("post") / g("dev"))))
cat(sprintf("  spread     SD %.3f -> SD %.3f\n", sd(d$dev), sd(d$post)))
cat("  wrote", paste0(basename(out), c(".pdf", ".png")), "\n")
