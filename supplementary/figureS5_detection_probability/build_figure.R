#!/usr/bin/env Rscript
##############################
# Figure S5: probability of detection vs mean lnSNR
##############################
# One sample group's features: the fraction of its replicate injections that detected each
# feature, against the feature's mean lnSNR. Reads the Step 3 matrices in data/.
#
# Usage: Rscript build_figure.R
##############################
# A feature enters the matrix only if at least one replicate detected it, so the observed
# mean K/N overstates the detection probability: the zero class is missing. Each lnSNR bin
# is therefore fitted with a zero-truncated binomial, and the fitted p is what the sigmoid
# is drawn through.
suppressPackageStartupMessages(library(Matrix))
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
data_dir <- file.path(FIG_DIR, "data")

##############################
# Params
##############################
group <- "15/83"   # N = 3, so the rising limb is resolved rather than only the plateau
bin_probs <- c(0.002, 0.005, 0.01, 0.02, 0.03, seq(0.05, 0.95, 0.05), 0.97, 0.99, 0.995)
col_obs <- "grey35"; col_p <- "dodgerblue3"; col_fit <- "firebrick3"

##############################
# Load and bin by lnSNR
##############################
M <- readRDS(file.path(data_dir, "step2_qc_matrix_mean_log_snr.RDS"))
K <- readRDS(file.path(data_dir, "step2_qc_ndetected.RDS"))
g <- which(rownames(M) == group)
idx <- which(M[g, ] != 0)
log_snr <- M[g, idx]
k <- K[g, idx]
N <- max(k)
breaks <- c(0, quantile(log_snr, bin_probs))
bins <- .bincode(log_snr, c(breaks, Inf))
x <- tapply(log_snr, bins, mean)
frac_obs <- tapply(k, bins, mean) / N

##############################
# Correct each bin for the missing zero class, then fit
##############################
truncated_p <- function(k, N) {
  if (all(k == N)) return(1)
  log_likelihood <- function(p) sum(dbinom(k, N, p, log = TRUE)) - length(k) * log(1 - (1 - p)^N)
  optimize(log_likelihood, c(1e-9, 1 - 1e-9), maximum = TRUE)$maximum
}
p <- tapply(k, bins, truncated_p, N = N)
prob_fn <- function(theta, x) ((1 / (1 + theta[1] * x^-theta[2]))^theta[3]) / (1 + theta[4] * x^-theta[5])
# theta[3] reaching zero cancels the first factor and optim reports convergence anyway,
# so the fit is the best of many starts
sse <- function(th) { v <- prob_fn(th, x); if (any(!is.finite(v))) return(1e6); sum((p - v)^2) }
set.seed(1)
fit <- optim(c(10, 4, 10, 2, 1), sse, method = "L-BFGS-B", lower = rep(1e-3, 5), upper = rep(1000, 5))
for (i in 1:300) {
  start <- c(runif(1, 0.1, 120), runif(1, 0.5, 20), runif(1, 0.01, 20),
             runif(1, 0.001, 20), runif(1, 0.5, 10))
  f <- try(optim(start, sse, method = "L-BFGS-B", lower = rep(1e-3, 5), upper = rep(1000, 5)),
           silent = TRUE)
  if (!inherits(f, "try-error") && f$value < fit$value) fit <- f
}

##############################
# Draw
##############################
x0 <- c(0, x); p0 <- c(0, p); xs <- seq(0, max(x), length.out = 800)
draw <- function() {
  par(mar = c(4.2, 4.6, 2.6, 1.2), mgp = c(3, 0.7, 0))
  plot(x0, c(0, frac_obs), type = "o", pch = 16, col = col_obs, ylim = c(0, 1),
       xlim = c(0, max(x)), xlab = "", ylab = "Fraction of replicates detecting the feature")
  lines(x0, p0, type = "o", pch = 16, col = col_p)
  lines(xs, prob_fn(fit$par, xs), col = col_fit, lwd = 2.5)
  mtext(expression("Mean lnSNR (" * bar(lnSNR) * ")"), side = 1, line = 2.4)
  legend("topleft", bty = "n", pch = c(16, 16, NA), lwd = c(1, 1, 2.5),
         col = c(col_obs, col_p, col_fit), cex = 0.95,
         legend = c(expression("Observed mean " * italic(K) * "/" * italic(N)),
                    expression("Corrected " * italic(p)),
                    expression("Fitted probability (" * widehat(italic(p)) * ")")))
}
out <- file.path(FIG_DIR, "figureS5_detection_probability")
pdf(paste0(out, ".pdf"), width = 5.6, height = 4.9, pointsize = 11); draw(); invisible(dev.off())
png(paste0(out, ".png"), width = 5.6, height = 4.9, units = "in", res = 200, pointsize = 11)
draw(); invisible(dev.off())
cat(sprintf("  group %s: N = %d replicates, %s features, %d lnSNR bins\n",
            group, N, format(length(idx), big.mark = ","), length(x)))
cat(sprintf("  fit SSE %.5f, theta3 %.3f\n", fit$value, fit$par[3]))
cat(sprintf("  corrected p spans %.3f to %.3f; observed K/N spans %.3f to %.3f\n",
            min(p), max(p), min(frac_obs), max(frac_obs)))
cat("  wrote", paste0(basename(out), c(".pdf", ".png")), "\n")
