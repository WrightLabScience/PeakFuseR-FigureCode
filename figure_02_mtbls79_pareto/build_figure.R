#!/usr/bin/env Rscript
##############################
# build_figure.R -- Figure 2: Pareto front of species association vs feature count
##############################
# SD-weighted mean of the absolute Spearman correlation between principal components
# and the species labels in the MTBLS79 dataset (i.e., cow, mix or sheep) 
# against the number of features retained, for every parameter combination of both pipelines.
# The post-hoc lnSNR-sum filter is swept after the grid search.
#
# Usage: Rscript build_figure.R
##############################
suppressPackageStartupMessages(library(data.table))
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
source(file.path(FIG_DIR, "..", "common", "figure_common.R"))

##############################
# Params
##############################
measure <- "pca_spear_wt"
# pca_species() weights each PC's |rho| by pca$sdev -- the standard deviation
y_label1 <- expression("SD-weighted mean |Spearman " * rho * "|")
y_label2 <- "between PC scores and species labels"
op_pf <- list(id = "c10407_cal5_top1000_md1.RDS", variant = "blank_conf0.99")
op_ds <- list(id = "d514_rp5_mp3_ap1.5.tar.gz", variant = "fold10_n1")
pipe_col <- c(PeakFuseR = peakfuser_col, DIMSpy = dimspy_col)
cloud_alpha <- c(PeakFuseR = 0.030, DIMSpy = 0.060)
out_png <- file.path(FIG_DIR, "figure2_mtbls79_spearman.png")

##############################
# Data
##############################
a <- as.data.table(readRDS(file.path(FIG_DIR, "data", "front234_metric_selection_ladder.RDS")))
a <- a[is.finite(get(measure)) & n_features > 0]
a[, x := log10(n_features)]
setnames(a, measure, "y")

# A point is on the Pareto front when nothing with MORE features scores higher
pareto_front <- function(x, y) {
  o <- order(x)
  xs <- x[o]
  ys <- y[o]
  o[rev(cummax(rev(ys))) <= ys]
}
fronts <- lapply(split(a, a$pipeline), function(z) z[pareto_front(z$x, z$y)][order(x)])

op <- rbind(a[id == op_pf$id & variant == op_pf$variant],
            a[id == op_ds$id & variant == op_ds$variant], fill = TRUE)
stopifnot(uniqueN(op$pipeline) == 2L)
# op holds one row per lnSNR filter; filter 1 refers to the unfiltered output and is the marked operating point
op1 <- op[snr_filter == 1]

##############################
# Draw
##############################
ticks <- c(1e3, 1e4, 1e5, 1e6)
png(out_png, width = 3.5, height = 3.4, units = "in", res = 300,
    pointsize = font_size)
par(mar = c(3.4, 5.0, 0.8, 0.8), mgp = c(2.0, 0.55, 0), las = 1, tcl = -0.3,
    cex.axis = 0.9, pty = "s")
plot(NA, xlim = range(a$x), ylim = range(a$y), xaxt = "n",
     xlab = "Number of features retained", ylab = "")
axis(1, at = log10(ticks), labels = format(ticks, big.mark = ",", scientific = FALSE))
minor <- log10(as.numeric(outer(2:9, ticks)))
axis(1, at = minor[minor >= min(a$x) & minor <= max(a$x)], labels = FALSE, tcl = -0.15)
mtext(y_label1, side = 2, line = 3.8, las = 0)
mtext(y_label2, side = 2, line = 2.8, las = 0)
# cloud first, every point, heavily transparent
for (p in c("DIMSpy", "PeakFuseR")) {
  z <- a[pipeline == p]
  points(z$x, z$y, pch = 16, cex = 0.12,
         col = adjustcolor(pipe_col[[p]], cloud_alpha[[p]]))
}
# fronts over the top
for (p in c("DIMSpy", "PeakFuseR")) {
  f <- fronts[[p]]
  lines(f$x, f$y, col = pipe_col[[p]], lwd = line_w)
  points(f$x, f$y, pch = 21, cex = 0.45, lwd = 0.4, bg = pipe_col[[p]], col = "white")
}
# chosen operating points
points(op1$x, op1$y, pch = 24, cex = 1.0, lwd = 1.1, col = "black",
       bg = pipe_col[op1$pipeline])
usr0 <- par("usr")
frac <- 0.17                       # arrow length, as a fraction of each axis
arrow_x <- c(4.98, 4.98 + frac * diff(usr0[1:2]))
arrow_y <- c(0.268, 0.268 + frac * diff(usr0[3:4]))
arrows(arrow_x[1], arrow_y[1], arrow_x[2], arrow_y[2], length = 0.09, lwd = 1.6)
# the label rides along the arrow, so its angle is measured on the device: in user units a
# log x axis and the square plot region would both distort it
usr <- par("usr"); pin <- par("pin")
better_ang <- atan2(diff(arrow_y) / diff(usr[3:4]) * pin[2],
                    diff(arrow_x) / diff(usr[1:2]) * pin[1]) * 180 / pi
text(mean(arrow_x), mean(arrow_y), "Better", font = 3, cex = 0.95,
     srt = better_ang, adj = c(0.5, -0.6))
legend("bottomleft", bty = "n", inset = c(0.02, 0.02), cex = 0.85,
       legend = c("PeakFuseR", "DIMSpy", "operating point"),
       col = c(peakfuser_col, dimspy_col, "black"),
       pch = c(21, 21, 24), pt.bg = c(peakfuser_col, dimspy_col, "white"),
       pt.cex = c(0.45, 0.45, 1.0), pt.lwd = c(0.4, 0.4, 1.1),
       lwd = c(line_w, line_w, NA))
dev.off()