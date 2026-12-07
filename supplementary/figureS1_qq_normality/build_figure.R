#!/usr/bin/env Rscript
##############################
# Figure S1: m/z normal, SNR log-normal
##############################
# Q-Q plots of within-bin standardised m/z and lnSNR against standard normal quantiles,
# pooled across bins. Input peaklist in data/.
#
# Points are selected as initialize_var_coefs_fast selects them: 0.05 Da bins, kept only
# when a bin holds a few points well inside it, spanning under 10 ppm, all above the lnSNR
# floor. Such a bin is one well separated ion measured several times, which is the quantity
# the Gaussian model describes.
#
# Usage: Rscript build_figure.R [input.csv] [output_prefix]
library(data.table)

FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
data_dir <- file.path(FIG_DIR, "data")

##############################
# Params -- the defaults are call_peaks()'s own
##############################
a <- commandArgs(TRUE)
in_csv <- if (length(a) >= 1) a[1] else
  file.path(data_dir, "AgarBlox_OPT004_1a_A01QC6_11Jan21_Pos_Stich_1kV.csv")
out_prefix <- if (length(a) >= 2) a[2] else file.path(FIG_DIR, "figureS1_qq_normality")
interval_size <- 0.05          # bin width in Da
min_uniq_points_thresh <- 2             # a bin needs MORE than this many points
max_uniq_points_thresh <- 25            # and no more than this
clus_ppm_thresh <- 10            # internal spread of a bin, ppm
clus_log_snr_thresh <- 1.1 * log(3)  # lnSNR floor: every point in the bin must exceed it
edge_margin_divisor <- 10            # points must sit this far inside the bin edges
n_quant <- 2000L         # quantiles drawn per panel
pf_col <- "dodgerblue3"

##############################
# Read and select bins
##############################
d <- fread(in_csv)
setnames(d, tolower(names(d)))
stopifnot(all(c("mz", "snr") %in% names(d)))
d <- d[is.finite(mz) & is.finite(snr) & snr > 0]
d[, log_snr := log(snr)]
setorder(d, mz)

rng <- seq(min(d$mz), max(d$mz), by = interval_size)
d[, window := findInterval(mz, rng, rightmost.closed = FALSE, all.inside = TRUE)]
w <- d[, .(count = .N, min_mz = min(mz), max_mz = max(mz), mean_mz = mean(mz),
           spread_ppm = (max(mz) - min(mz)) / mean(mz) * 1e6,
           min_log_snr = min(log_snr)), by = window]
w[, `:=`(lower_edge = rng[window], upper_edge = rng[window + 1])]
w[is.na(upper_edge), upper_edge := max_mz]
keep <- w[count > min_uniq_points_thresh & count <= max_uniq_points_thresh &
            spread_ppm < clus_ppm_thresh &
            min_mz > lower_edge + interval_size / edge_margin_divisor &
            max_mz < upper_edge - interval_size / edge_margin_divisor &
            min_log_snr >= clus_log_snr_thresh]

##############################
# Standardize within bin and pool
##############################
# each bin is one ion, so its own mean and spread put every ion on a common scale
sel <- d[window %in% keep$window]
std <- function(x) { 
  s <- sd(x)
  if (!is.finite(s) || s == 0) rep(NA_real_, length(x)) else (x - mean(x)) / s 
  }
sel[, `:=`(z_mz = std(mz), z_ln = std(log_snr)), by = window]
r <- sel[is.finite(z_mz) & is.finite(z_ln)]

##############################
# Plotting command
##############################
qq_panel <- function(v, lab) {
  qqnorm(v, main = "", pch = 16, cex = 0.4, col = pf_col,
         xlim = c(-4.5, 4.5), ylim = c(-4.5, 4.5),
         xlab = "Theoretical normal quantiles", ylab = "Observed quantiles")
  abline(0, 1, lwd = 2)
  mtext(lab, side = 3, line = 0.4, font = 2)
}
pdf(paste0(out_prefix, ".pdf"), width = 8.6, height = 4.4, pointsize = 11)
par(mfrow = c(1, 2), mar = c(4.4, 4.6, 2.6, 1.0), mgp = c(2.7, 0.7, 0), las = 1)
qq_panel(r$z_mz, "m/z dimension")
qq_panel(r$z_ln, "lnSNR dimension")
dev.off()
