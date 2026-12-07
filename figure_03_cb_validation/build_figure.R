#!/usr/bin/env Rscript
##############################
# build_figure.R -- Figure 3: CB cocktail recovery against a decoy mass
##############################
# A: fraction of recoverable compounds matched across the dilution series at pick_ppm.
# B: the same fraction as the matching tolerance widens.
# Both panels show the true adduct masses and the mean over decoy masses, and share one y
# scale, so B carries tick marks without labels. prepare_data_matrix.R builds the CSVs.
#
# Bars are 95% bootstrap intervals over the compound panel; panel B reads its own table.
suppressPackageStartupMessages(library(data.table))
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
source(file.path(FIG_DIR, "..", "_common", "figure_common.R"))

rec <- as.data.table(read.csv(cb_csv, stringsAsFactors = FALSE))
rec_tol <- as.data.table(read.csv(cb_tolmean_csv, stringsAsFactors = FALSE))
pick_ppm <- 4
tolerances <- sort(unique(rec$tol))
rec[, uM := cb_conc[match(conc, sort(unique(conc)))]]
pipe_col <- c(PeakFuseR = peakfuser_col, DIMSpy = dimspy_col)
pipe_pch <- c(PeakFuseR = 16, DIMSpy = 17)
y_ticks <- seq(0, 1, by = 0.2)   # a fraction, so never labelled above 1
# headroom differs by variant; the two panels of one figure use the same limits so the
# curves are directly comparable, but each carries its own axis because panel B is a mean

# slanted tick labels placed a fixed fraction below the axis, so the two panels -- which share
# ylim and therefore usr -- put their labels at the same height
axis_slant <- function(at) {
  axis(1, at = at, labels = FALSE)
  usr <- par("usr")
  text(at, usr[3] - diff(usr[3:4]) * 0.05, at, srt = 45, adj = 1, xpd = NA, cex = 0.9)
}
# a zero-height bar has no defined angle and R would skip it with a warning
err_bars <- function(x, lo, hi, col, lwd) {
  k <- which(hi > lo)
  if (length(k))
    arrows(x[k], lo[k], x[k], hi[k], angle = 90, code = 3, length = 0.025,
           col = col, lwd = lwd)
}
series <- function(d, pipe, col_true, col_null) {
  z <- d[pipeline == pipe][order(x)]
  err_bars(z$x, z$true_lo, z$true_hi, pipe_col[[pipe]], 1.0)
  lines(z$x, z[[col_true]], type = "b", col = pipe_col[[pipe]], lwd = line_w,
        pch = pipe_pch[[pipe]], cex = 1.2)
  if (!is.null(col_null)) {
    err_bars(z$x, z$null_lo, z$null_hi, pipe_col[[pipe]], 1.0)
    lines(z$x, z[[col_null]], type = "b", col = pipe_col[[pipe]], lwd = line_w,
          pch = pipe_pch[[pipe]], cex = 1.2, lty = 3)
  }
}

draw <- function(out_png, show_pre, ylim_shared) {
  png(out_png, width = fig_width, height = fig3_height, units = "in", res = 300,
      pointsize = font_size)
  par(mfrow = c(1, 2), mgp = c(2.0, 0.55, 0), las = 1, tcl = -0.3, cex.axis = 0.9)

  par(mar = c(4.0, 3.4, 1.2, 0.4))
  a <- rec[stage == "post" & tol == pick_ppm][, x := uM]
  plot(NA, xlim = range(cb_conc) * c(0.7, 1.5), ylim = ylim_shared, log = "x",
       xaxt = "n", yaxt = "n", xlab = "",
       ylab = sprintf("Fraction of compounds recovered at %g ppm", pick_ppm))
  axis(2, at = y_ticks)
  axis_slant(cb_conc)
  mtext(expression("Concentration of each compound ("*mu*"M)"), side = 1, line = 2.9)
  if (show_pre)
    for (p in names(pipe_col)) {
      z <- rec[stage == "pre" & tol == pick_ppm & pipeline == p][order(uM)]
      lines(z$uM, z$true, type = "b", col = pipe_col[[p]], lwd = line_w,
            pch = pipe_pch[[p]], cex = 1.2, lty = 2)
    }
  for (p in c("DIMSpy", "PeakFuseR")) series(a, p, "true", "null")
  legend("topleft", bty = "n", cex = 0.95, col = "grey30",
         lwd = line_w, lty = c(1, 3), seg.len = 2.4,
         legend = c("true mass", "mean of decoy masses"))
  legend("topright", bty = "n", cex = 0.95, pch = pipe_pch, pt.cex = 1.2,
         col = pipe_col, legend = names(pipe_col))
  mtext("A", side = 3, adj = 0, line = 0.2, font = 2, cex = panel_letter_cex)

  par(mar = c(4.0, 3.2, 1.2, 0.8))
  b <- rec_tol[stage == "post"][, x := tol]
  plot(NA, xlim = range(tolerances), ylim = ylim_shared, log = "x", xaxt = "n", yaxt = "n",
       xlab = "", ylab = "Mean fraction of compounds recovered")
  axis(2, at = y_ticks)
  axis(1, at = tolerances)
  # both axis labels are expressions so they share a baseline across the panels
  mtext(expression("Matching tolerance (ppm)"), side = 1, line = 2.9)
  if (show_pre)
    for (p in names(pipe_col)) {
      z <- rec_tol[stage == "pre" & pipeline == p][order(tol)]
      lines(z$tol, z$true, type = "b", col = pipe_col[[p]], lwd = line_w,
            pch = pipe_pch[[p]], cex = 1.2, lty = 2)
    }
  for (p in c("DIMSpy", "PeakFuseR")) series(b, p, "true", "null")
  if (show_pre)
    legend("topleft", bty = "n", cex = 0.95, col = "grey30",
           lwd = line_w, lty = c(2, 1), seg.len = 2.4,
           legend = c("pre background removal", "post background removal"))
  mtext("B", side = 3, adj = 0, line = 0.2, font = 2, cex = panel_letter_cex)
  invisible(dev.off())
  cat("  wrote", basename(out_png), "\n")
}
# headroom above 1 is for the legends, which sit over the top of the panel: the widest
# bootstrap interval reaches 1.0, so the legend needs to clear that
draw(file.path(out, "figure3_cb_validation.png"), show_pre = FALSE, ylim_shared = c(0, 1.14))
draw(file.path(out, "figure3_cb_validation_prepost.png"), show_pre = TRUE, ylim_shared = c(0, 1.26))
