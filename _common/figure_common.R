##############################
# Shared paths, config and helpers for the paper 1 figures
##############################
# Each figure directory has its own build script and its own data/ subdirectory. 
# A build script sets FIG_DIR to its own directory and sources this file.
out <- FIG_DIR
data_dir <- file.path(FIG_DIR, "data")

##############################
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(DECIPHER))
##############################
# Paths
##############################

cb_csv <- file.path(data_dir, "cb_recovery_null.csv")
cb_tolmean_csv <- file.path(data_dir, "cb_recovery_tolmean.csv")

# Figure 4 inputs
fasta <- file.path(data_dir, "strep_community_final_genbank.fasta")
idmap_csv <- file.path(data_dir, "aed_sample_id_map.csv")
npatlas <- file.path(data_dir, "NPAtlas_download_2024_09.tsv")

# PeakFuseR Steps 2-4 output, copied into this figure's data directory. Step 4 has already
# removed the background and dropped the blank row, so these are the 23 strain pairs the
# figures compare.
peakfuser_root <- file.path(data_dir, "peakfuser")
peakfuser_dir <- file.path(peakfuser_root, "step4_conf0.99")
peakfuser_stem <- "step2_qc"
peakfuser_mat_rds <- file.path(peakfuser_dir, paste0(peakfuser_stem, "_matrix_mean_log_snr.RDS"))
peakfuser_ndet_rds <- file.path(peakfuser_dir, paste0(peakfuser_stem, "_ndetected.RDS"))
peakfuser_rep_rds <- file.path(peakfuser_dir, paste0(peakfuser_stem, "_replicate_matrix_lnsnr.RDS"))
# The same matrix before Step 4 removed the background, for the pre-background removal curve in Panel D.
# This output still carries the pooled blank as its own row.
peakfuser_pre_dir <- file.path(peakfuser_root, "step3_deferred")
peakfuser_pre_rds <- file.path(peakfuser_pre_dir, paste0(peakfuser_stem, "_matrix_mean_log_snr.RDS"))
peakfuser_pre_ndet_rds <- file.path(peakfuser_pre_dir, paste0(peakfuser_stem, "_ndetected.RDS"))
peakfuser_qc_csv <- file.path(peakfuser_root, "step2_qc.csv")
dimspy_dir <- file.path(data_dir, "dimspy_trained_blankfilt")
# Two replicate-by-feature matrices are too large for this repository and are deposited
# separately; see the README. They are read only for the singleton filter of Figure 4.
require_zenodo <- function(path) {
  if (!file.exists(path))
    stop("\n  missing: ", path,
         "\n  Download the archive from the DOI in the README, unpack it, and put this file",
         "\n  at the path above. Every other figure runs without it.", call. = FALSE)
  path
}
dimspy_rep_rds <- file.path(data_dir, "dimspy_repmat", "dimspy_repmat_trained_blankfilt.RDS")

# For Panel C ONLY, DIMSpy's per-replicate lnSNR values here come from its own align_samples run
# over each file as a separate class label, because there is no other way to get DIMSpy to
# return a replicate vs feature matrix. As a result, this matrix is more dense.
dimspy_rep_perwell_rds <- file.path(data_dir, "dimspy_repmat",
                                    "dimspy_repmat_perwell_blankfilt.RDS")

# DIMSpy before filter_blank_peaks, for Panel D's pre-background-removal curve
dimspy_pre_dir <- file.path(data_dir, "dimspy_trained_noblankfilt")
dimspy_pre_rep_rds <- file.path(data_dir, "dimspy_repmat", "dimspy_repmat_trained_noblankfilt.RDS")

##############################
# Config
##############################
peakfuser_col <- "dodgerblue3"
dimspy_col <- "firebrick3"

# figure size
fig_width <- 7.1      # two-column print width; draw at final size
font_size <- 9        # pt at final size, so no shrinking on placement
fig3_height <- 3.4
fig4_height <- 7.1

# drawing constants
line_w <- 1.6 
series_lwd <- line_w + 1 # width of the Panel D spline curves, which sit over shaded bands
series_cex <- 1 # marker size
point_size <- 0.5 # size of individual strain points 
group_gap <- 0.18 # left/right offset of each pipeline from the tick
panel_letter_cex <- 1.2 # A/B/C/D sub plot labels a little larger

# analysis settings
top_n <- c(100, 500, 1000, 5000, 10000, 50000, 100000)

# Panels A and D have one extra variant, every feature each pipeline produced.
top_n_all <- c(top_n, Inf)
mz_bins <- list(c(70,200), c(200,400), c(400,600), c(600,800),
                c(800,1000), c(1000,1200), c(1200,1500), c(1500,2000))
adducts <- c(1.007276, 22.989218, 18.033823, -17.003289)  # [M+H], [M+Na], [M+NH4], [M+H-H2O]
fig4d_ppm <- as.numeric(Sys.getenv("FIG4D_PPM", "4")) 
fig4d_min_adducts <- 2  # Fig 4D: a compound counts if >= this many adducts match the m/z
fig4d_mz_max <- as.numeric(Sys.getenv("FIG4D_MZ_MAX", "2000"))
fig4d_spline_df <- 8 # fixed df
fig4d_boot <- 400  # number of bootstrap resamples behind the Fig 4D confidence band
fig4d_band_conf <- 0.95 # confidence level for bootstrapping Figure 4D
fig4d_ylim <- c(0, 1)  # a fraction of strains, so the axis spans the whole possible range
neighbour_ppm <- 4   # "oversplit" threshold; above both tools' own merge windows

# order columns of a strain x feature matrix, best first
rank_features <- function(mat) {
  order(apply(mat, 2, max), decreasing = TRUE)
}
cb_conc <- c(0.07, 0.33, 0.67, 3.33, 6.67, 33.33, 66.67) # cocktail concentrations adjusted for CB dataset (uM)

##############################
# Helper functions
##############################

# Detecting whether a close neighbour is mutually exclusive
# or co-occurring for Figure 4B
close_neighbour_split <- function(mz, det, ppm) {
  n <- length(mz)
  gap <- diff(mz) / head(mz, -1) * 1e6
  left <- c(Inf, gap)
  right <- c(gap, Inf)
  nearest <- ifelse(left <= right, seq_len(n) - 1L, seq_len(n) + 1L)
  nearest_gap <- pmin(left, right)
  close <- which(nearest_gap < ppm)
  lab <- integer(n) # 0 no close neighbour, 1 exclusive, 2 co-occurring
  if (length(close)) {
    shares <- vapply(close, function(i) any(det[, i] & det[, nearest[i]]), logical(1))
    lab[close] <- ifelse(shares, 2L, 1L)
  }
  lab
}

# per strain, mean between-strain minus mean within-strain Jaccard distance
strain_separation <- function(reps, strain) {
  brightest <- order(apply(reps, 2, max), decreasing = TRUE)
  strains <- sort(unique(strain))
  lapply(top_n_all, function(n) {
    keep <- brightest[seq_len(min(n, ncol(reps)))]
    dmat <- as.matrix(dist(as.matrix(reps[, keep, drop = FALSE]) > 0, method = "binary"))
    sapply(strains, function(s) {
      members <- which(strain == s)
      between <- mean(dmat[members, -members])
      within <- dmat[members, members]
      between - mean(within[upper.tri(within)])
    })
  })
}

# slanted (45 degree) tick labels under the current panel
axis_45 <- function(at, labels) {
  axis(1, at = at, labels = FALSE)
  usr <- par("usr")
  text(at, usr[3] - diff(usr[3:4]) * 0.05, labels, srt = 45, adj = 1, xpd = NA,
       cex = 0.9)
}

# y-axis range with a little headroom, more on top so a corner legend clears the data
padded_range <- function(values) {
  r <- range(values, na.rm = TRUE)
  c(r[1] - diff(r) * 0.04, r[2] + diff(r) * 0.20)
}

# Pointwise confidence band for a smoothing spline
spline_band <- function(x, y, grid, df, nknots, n_boot, conf) {
  fits <- replicate(n_boot, {
    i <- sample(length(x), replace = TRUE)
    predict(smooth.spline(x[i], y[i], df = df, nknots = nknots), grid)$y
  })
  alpha <- (1 - conf) / 2
  band <- apply(fits, 1, quantile, probs = c(alpha, 1 - alpha))
  rownames(band) <- c("lo", "hi")
  band
}

# Confidence interval on the Figure 4A rank correlations: Fisher z transformation,
# z = atanh(rho), with standard error 1/sqrt(n - 3). The interval is formed on the z
# scale, where the sampling distribution is approximately normal, and mapped back with
# tanh, which is what makes it asymmetric about rho. n is the number of strain pairs
fisher_ci <- function(rho, n, conf = 0.95) {
  se <- 1 / sqrt(n - 3)
  zc <- qnorm(1 - (1 - conf) / 2)
  c(tanh(atanh(rho) - zc * se), tanh(atanh(rho) + zc * se))
}
