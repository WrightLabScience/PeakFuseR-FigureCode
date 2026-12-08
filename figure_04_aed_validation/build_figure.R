#!/usr/bin/env Rscript
##############################
# Figure 4: AED validation
##############################
# A rpoB phylogenetic congruence
# B over-splitting by m/z bin
# C replicate clustering (between minus within-strain Jaccard distance)
# D NPAtlas Streptomyces compound detection.
#
# Usage: Rscript build_figure.R

FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))

source(file.path(FIG_DIR, "..", "common", "figure_common.R"))

##############################
# Figure 4: load and prepare the two feature matrices
##############################
idmap <- read.csv(idmap_csv, stringsAsFactors = FALSE)

# PeakFuseR: strain x feature (mean lnSNR) and replicate x feature, keeping only the
# features seen in more than one replicate overall (drop global singletons)
peakfuser_mat <- as.matrix(readRDS(peakfuser_mat_rds))
peakfuser_ndet <- as.matrix(readRDS(peakfuser_ndet_rds))
peakfuser_mat <- peakfuser_mat[, order(as.numeric(colnames(peakfuser_mat)))]
peakfuser_ndet <- peakfuser_ndet[, order(as.numeric(colnames(peakfuser_ndet)))]
peakfuser_keep <- colSums(peakfuser_ndet) > 1
peakfuser_mat <- peakfuser_mat[, peakfuser_keep]
peakfuser_mz <- as.numeric(colnames(peakfuser_mat))
peakfuser_reps <- readRDS(peakfuser_rep_rds)
peakfuser_reps <- peakfuser_reps[, order(as.numeric(colnames(peakfuser_reps)))]
peakfuser_reps <- peakfuser_reps[, peakfuser_keep]

# Each pipeline's own background removal is already applied
# DIMSpy: SNR matrix -> lnSNR floored at ~0 (like PeakFuseR), same singleton filter
dimspy_mz <- read.csv(file.path(dimspy_dir, "col_labels.csv"))$mz
mz_order <- order(dimspy_mz)
dimspy_mz <- dimspy_mz[mz_order]
dimspy_mat <- as.matrix(readMM(file.path(dimspy_dir, "matrix_snr.mtx")))[, mz_order]
dimspy_mat[dimspy_mat > 0] <- pmax(log(dimspy_mat[dimspy_mat > 0]), 1e-10)
dimspy_group <- read.csv(file.path(dimspy_dir, "row_labels.csv"))$sample_group
dimspy_rep_data <- readRDS(require_zenodo(dimspy_rep_rds))
dimspy_reps <- dimspy_rep_data$R
dimspy_reps@x <- pmax(dimspy_reps@x, 1e-10)
dimspy_keep <- colSums(dimspy_reps != 0) > 1
dimspy_mat <- dimspy_mat[, dimspy_keep]
dimspy_mz <- dimspy_mz[dimspy_keep]

# DIMSpy pre-background-removal, treated identically so the only difference is the filter
dimspy_pre_mz <- read.csv(file.path(dimspy_pre_dir, "col_labels.csv"))$mz
pre_mz_order <- order(dimspy_pre_mz)
dimspy_pre_mz <- dimspy_pre_mz[pre_mz_order]
dimspy_pre_mat <- as.matrix(readMM(file.path(dimspy_pre_dir, "matrix_snr.mtx")))
dimspy_pre_mat <- dimspy_pre_mat[, pre_mz_order]
dimspy_pre_mat[dimspy_pre_mat > 0] <- pmax(log(dimspy_pre_mat[dimspy_pre_mat > 0]), 1e-10)
dimspy_pre_reps <- readRDS(require_zenodo(dimspy_pre_rep_rds))$R
dimspy_pre_keep <- colSums(dimspy_pre_reps != 0) > 1
dimspy_pre_mat <- dimspy_pre_mat[, dimspy_pre_keep]
dimspy_pre_mz <- dimspy_pre_mz[dimspy_pre_keep]

# strain of each PeakFuseR replicate row
# blanks are strain -1 and are not part of the replicate matrix.
qc <- read.csv(peakfuser_qc_csv, stringsAsFactors = FALSE)
qc <- qc[qc$passes_qc & qc$strain1 != -1L, ]
stem_strain <- data.frame(stem = sub("_step1$", "", tools::file_path_sans_ext(basename(qc$replicate_file))),
  strain = qc$strain1)
peakfuser_rep_stem <- sub("_step1$", "", rownames(peakfuser_reps))
peakfuser_rep_strain <- stem_strain$strain[match(peakfuser_rep_stem, stem_strain$stem)]

##############################
# Figure 4A: congruence with the rpoB phylogeny
##############################
genes <- AlignTranslation(readDNAStringSet(fasta), verbose = FALSE)
tree_dist <- DistanceMatrix(genes, correction="TN93+F", verbose = FALSE)

peakfuser_by_strain <- peakfuser_mat
pf_strain_id <- as.integer(sub("/.*", "", rownames(peakfuser_mat)))
rownames(peakfuser_by_strain) <- idmap$sample_label[match(pf_strain_id, idmap$strain_id)]
dimspy_by_strain <- dimspy_mat
ds_strain_id <- as.integer(sub("samples_([0-9]+)_.*", "\\1", dimspy_group))
rownames(dimspy_by_strain) <- idmap$sample_label[match(ds_strain_id, idmap$strain_id)]

shared <- sort(Reduce(intersect, list(rownames(peakfuser_by_strain),
                                      rownames(dimspy_by_strain),
                                      rownames(tree_dist))))
pair_mask <- lower.tri(tree_dist[shared, shared])   # each strain pair once
tree_pairs <- tree_dist[shared, shared][pair_mask]

peakfuser_bright <- rank_features(peakfuser_by_strain[shared, ])
dimspy_bright <- rank_features(dimspy_by_strain[shared, ])
congruence_peakfuser <- numeric(length(top_n_all))
congruence_dimspy <- numeric(length(top_n_all))
for (i in seq_along(top_n_all)) {
  peakfuser_top <- peakfuser_bright[seq_len(min(top_n_all[i], ncol(peakfuser_by_strain)))]
  dimspy_top <- dimspy_bright[seq_len(min(top_n_all[i], ncol(dimspy_by_strain)))]
  peakfuser_ms <- as.matrix(dist(peakfuser_by_strain[shared, peakfuser_top]))
  dimspy_ms <- as.matrix(dist(dimspy_by_strain[shared, dimspy_top]))
  congruence_peakfuser[i] <- cor(peakfuser_ms[pair_mask], tree_pairs, method = "spearman")
  congruence_dimspy[i] <- cor(dimspy_ms[pair_mask], tree_pairs, method = "spearman")
}

n_strain_pairs <- sum(pair_mask)
ci_peakfuser <- sapply(congruence_peakfuser, fisher_ci, n = n_strain_pairs)
ci_dimspy <- sapply(congruence_dimspy, fisher_ci, n = n_strain_pairs)

##############################
# Figure 4B: oversplitting -- fraction of features with a close m/z neighbour, by m/z bin
##############################
# each bin's features split into mutually exclusive and co-occurring close pairs
split_in_bin <- function(mz, mat, b) {
  k <- mz >= b[1] & mz < b[2]
  close_neighbour_split(mz[k], mat[, k, drop = FALSE] > 0, neighbour_ppm)
}
pf_lab <- lapply(mz_bins, function(b) split_in_bin(peakfuser_mz, peakfuser_mat, b))
ds_lab <- lapply(mz_bins, function(b) split_in_bin(dimspy_mz, dimspy_mat, b))
pf_excl <- sapply(pf_lab, function(l) mean(l == 1L))
pf_cooc <- sapply(pf_lab, function(l) mean(l == 2L))
ds_excl <- sapply(ds_lab, function(l) mean(l == 1L))
ds_cooc <- sapply(ds_lab, function(l) mean(l == 2L))

##############################
# Figure 4D: for every Streptomyces compound in NPAtlas, the fraction of strains in which
# that compound was detected, against its monoisotopic mass. A compound counts as detected
# in a given strain only when at least fig4d_min_adducts of its adducts each match a feature
# within fig4d_ppm that the strain itself reports at any SNR. Compounds
# with fewer than fig4d_min_adducts inside the acquisition window are dropped.
##############################
np <- read.delim(npatlas, quote = "", stringsAsFactors = FALSE)
np <- np[np$compound_accurate_mass > 0, ]
strep_mass <- sort(unique(np$compound_accurate_mass[np$genus == "Streptomyces"]))
np_grid <- outer(strep_mass, adducts, "+")
in_window <- np_grid >= 70 & np_grid <= fig4d_mz_max
keep <- rowSums(in_window) >= fig4d_min_adducts
strep_mass <- strep_mass[keep]
np_grid <- np_grid[keep, , drop = FALSE]
in_window <- in_window[keep, , drop = FALSE]

# compound x strain: how many of a compound's adducts does that strain detect? 
adducts_seen <- function(feat_mz, mat, grid, valid, ppm) {
  seen <- matrix(0L, nrow(grid), nrow(mat))
  for (k in seq_len(ncol(grid))) {
    tgt <- grid[, k]
    tol <- tgt * ppm * 1e-6
    lo <- findInterval(tgt - tol, feat_mz)
    hi <- findInterval(tgt + tol, feat_mz)
    for (i in seq_len(nrow(grid))) {
      if (!valid[i, k] || hi[i] <= lo[i]) next
      idx <- (lo[i] + 1L):hi[i]
      idx <- idx[which.min(abs(feat_mz[idx] - tgt[i]))]
      seen[i, ] <- seen[i, ] + (mat[, idx] != 0)
    }
  }
  seen
}

# pre-background-removal
peakfuser_pre <- as.matrix(readRDS(peakfuser_pre_rds))
peakfuser_pre <- peakfuser_pre[rownames(peakfuser_pre) != "blank", , drop = FALSE]
peakfuser_pre_ndet <- as.matrix(readRDS(peakfuser_pre_ndet_rds))
peakfuser_pre_ndet <- peakfuser_pre_ndet[rownames(peakfuser_pre_ndet) != "blank", ,
                                         drop = FALSE]
pre_ord <- order(as.numeric(colnames(peakfuser_pre)))
peakfuser_pre <- peakfuser_pre[, pre_ord]
peakfuser_pre_ndet <- peakfuser_pre_ndet[, pre_ord]
pre_keep <- colSums(peakfuser_pre_ndet) > 1
peakfuser_pre <- peakfuser_pre[, pre_keep]
peakfuser_pre_mz <- as.numeric(colnames(peakfuser_pre))

seen_peakfuser <- adducts_seen(peakfuser_mz, peakfuser_mat, np_grid, in_window, fig4d_ppm)
seen_pf_pre <- adducts_seen(peakfuser_pre_mz, peakfuser_pre, np_grid, in_window, fig4d_ppm)
frac_pf_pre <- rowMeans(seen_pf_pre >= fig4d_min_adducts)
seen_dimspy <- adducts_seen(dimspy_mz, dimspy_mat, np_grid, in_window, fig4d_ppm)
seen_ds_pre <- adducts_seen(dimspy_pre_mz, dimspy_pre_mat, np_grid, in_window, fig4d_ppm)
frac_ds_pre <- rowMeans(seen_ds_pre >= fig4d_min_adducts)
frac_peakfuser <- rowMeans(seen_peakfuser >= fig4d_min_adducts)
frac_dimspy <- rowMeans(seen_dimspy >= fig4d_min_adducts)

# Spline fit runs over every catalogued compound.
fig4d_nknots <- .nknots.smspl(length(unique(strep_mass)))
sp_peakfuser <- smooth.spline(strep_mass, frac_peakfuser,
                              df = fig4d_spline_df, nknots = fig4d_nknots)
sp_dimspy <- smooth.spline(strep_mass, frac_dimspy,
                           df = fig4d_spline_df, nknots = fig4d_nknots)
sp_pf_pre <- smooth.spline(strep_mass, frac_pf_pre,
                           df = fig4d_spline_df, nknots = fig4d_nknots)
sp_ds_pre <- smooth.spline(strep_mass, frac_ds_pre,
                           df = fig4d_spline_df, nknots = fig4d_nknots)
sp_grid <- seq(min(strep_mass), max(strep_mass), length.out = 400)
sp_fit_peakfuser <- predict(sp_peakfuser, sp_grid)$y
sp_fit_dimspy <- predict(sp_dimspy, sp_grid)$y
sp_fit_pf_pre <- predict(sp_pf_pre, sp_grid)$y
sp_fit_ds_pre <- predict(sp_ds_pre, sp_grid)$y
set.seed(7)
band_peakfuser <- spline_band(strep_mass, frac_peakfuser, sp_grid,
                              fig4d_spline_df, fig4d_nknots, fig4d_boot, fig4d_band_conf)
band_dimspy <- spline_band(strep_mass, frac_dimspy, sp_grid,
                              fig4d_spline_df, fig4d_nknots, fig4d_boot, fig4d_band_conf)
band_pf_pre <- spline_band(strep_mass, frac_pf_pre, sp_grid,
                              fig4d_spline_df, fig4d_nknots, fig4d_boot, fig4d_band_conf)
band_ds_pre <- spline_band(strep_mass, frac_ds_pre, sp_grid,
                              fig4d_spline_df, fig4d_nknots, fig4d_boot, fig4d_band_conf)

##############################
# Figure 4C: replicate clustering -- between minus within-strain distance
##############################
gap_peakfuser <- strain_separation(peakfuser_reps, peakfuser_rep_strain)
# Panel C uses DIMSpy's per-replicate matrix, from its own align_samples over one replicate per class label.
dimspy_perwell <- readRDS(dimspy_rep_perwell_rds)
dimspy_perwell_R <- dimspy_perwell$R
dimspy_perwell_R@x <- pmax(dimspy_perwell_R@x, 1e-10)
# Same global-singleton cut as peakfuser_keep above. dimspy_keep cannot be reused: it indexes
# the group matrix's columns, so the filter is derived from this matrix itself.
dimspy_perwell_keep <- colSums(dimspy_perwell_R != 0) > 1
dimspy_perwell_R <- dimspy_perwell_R[, dimspy_perwell_keep]
cat("  panel C DIMSpy per-well:", nrow(dimspy_perwell_R), "wells x",
    format(ncol(dimspy_perwell_R), big.mark = ","), "features after the singleton cut\n")
gap_dimspy <- strain_separation(dimspy_perwell_R, dimspy_perwell$strain)

##############################
# Draw Figure 4 (2 x 2)
##############################
rank_label <- "Top-N features (by lnSNR)"
x_top <- seq_along(top_n)
x_top_all <- seq_along(top_n_all)
lab_top_all <- c(format(top_n, scientific = FALSE), "All")
x_bins <- seq_along(mz_bins)
bin_lab <- sapply(mz_bins, function(b) paste0(b[1], "-", b[2]))
mass_xlim <- c(70, fig4d_mz_max)
mass_ticks <- seq(200, 1800, by = 200)

fig4_stem <- sprintf("figure4_aed_validation_simple_%gppm_mz%g", fig4d_ppm, fig4d_mz_max)
png(file.path(out, paste0(fig4_stem, ".png")), width = fig_width, height = fig4_height,
    units = "in", res = 300, pointsize = font_size)
par(mfrow = c(2, 2), mar = c(5.0, 3.6, 2.0, 0.6), mgp = c(2.0, 0.55, 0), las = 1,
    tcl = -0.3, cex.axis = 0.9)

# Panel A
plot(NA, xlim = range(x_top_all) + c(-0.5, 0.5),
     ylim = padded_range(c(congruence_peakfuser, congruence_dimspy, ci_peakfuser, ci_dimspy)),
     xaxt = "n", xlab = "",
     ylab = expression("Correlation with "*italic("rpoB")*" distance (Spearman's "*italic(rho)*")"))
axis_45(x_top_all, lab_top_all)
mtext(rank_label, side = 1, line = 3.9)
abline(h = 0, lty = 2, col = "black")
arrows(x_top_all, ci_dimspy[1, ], x_top_all, ci_dimspy[2, ], angle = 90, code = 3,
       length = 0.03, col = dimspy_col, lwd = 1)
arrows(x_top_all, ci_peakfuser[1, ], x_top_all, ci_peakfuser[2, ], angle = 90, code = 3,
       length = 0.03, col = peakfuser_col, lwd = 1)
lines(x_top_all, congruence_dimspy, type = "b", col = dimspy_col, lwd = line_w, pch = 17)
lines(x_top_all, congruence_peakfuser, type = "b", col = peakfuser_col, lwd = line_w, pch = 16)
legend("topleft", inset = c(0.03, 0.01), bty = "n", lwd = line_w, pch = c(16, 17),
       col = c(peakfuser_col, dimspy_col), legend = c("PeakFuseR", "DIMSpy"))
mtext("A", side = 3, adj = 0, line = 0.5, font = 2, cex = panel_letter_cex)

# Panel B -- Oversplit features
b_range <- range(c(pf_excl, pf_cooc, ds_excl, ds_cooc))
b_ylim <- c(b_range[1] - diff(b_range) * 0.04, b_range[2] + diff(b_range) * 0.42)
plot(NA, xlim = range(x_bins) + c(-0.5, 0.5),
     ylim = b_ylim,
     xaxt = "n", yaxt = "n", xlab = "",
     ylab = sprintf("Fraction of m/z features within %g ppm of another feature", neighbour_ppm))
axis(2, at = seq(0, 1, 0.2))
axis_45(x_bins, bin_lab)
mtext("m/z bin", side = 1, line = 3.9)
lines(x_bins, ds_cooc, type = "b", col = dimspy_col, lwd = line_w, pch = 17)
lines(x_bins, ds_excl, type = "b", col = dimspy_col, lwd = line_w, pch = 2, lty = 3)
lines(x_bins, pf_cooc, type = "b", col = peakfuser_col, lwd = line_w, pch = 16)
lines(x_bins, pf_excl, type = "b", col = peakfuser_col, lwd = line_w, pch = 1, lty = 3)
legend("topleft", inset = c(0.03, 0.01), bty = "n", lwd = line_w,
       col = c(peakfuser_col, peakfuser_col, dimspy_col, dimspy_col),
       pch = c(16, 1, 17, 2), lty = c(1, 3, 1, 3), seg.len = 2.6,
       legend = c("PeakFuseR, co-occurring", "PeakFuseR, mutually exclusive",
                  "DIMSpy, co-occurring", "DIMSpy, mutually exclusive"))
mtext("B", side = 3, adj = 0, line = 0.5, font = 2, cex = panel_letter_cex)

# Panel C -- One point per strain: the mean Jaccard distance from
# that strain's replicates to every other strain's replicates MINUS the mean distance
# among its own replicates. The bar is the median across strains.
plot(NA, xlim = range(x_top_all) + c(-0.5, 0.5),
     ylim = padded_range(unlist(c(gap_peakfuser, gap_dimspy))),
     xaxt = "n", xlab = "",
     ylab = "Mean inter-strain minus mean intra-strain Jaccard distance")
axis_45(x_top_all, lab_top_all)
mtext(rank_label, side = 1, line = 3.9)
abline(h = 0, lty = 2, col = "black")
set.seed(1)
for (i in x_top_all) {
  peakfuser_vals <- gap_peakfuser[[i]]
  dimspy_vals <- gap_dimspy[[i]]
  peakfuser_x <- i - group_gap
  dimspy_x <- i + group_gap
  points(jitter(rep(peakfuser_x, length(peakfuser_vals)), amount = group_gap / 2),
         peakfuser_vals,
         col = adjustcolor(peakfuser_col, 0.6), pch = 16, cex = point_size)
  points(jitter(rep(dimspy_x, length(dimspy_vals)), amount = group_gap / 2), dimspy_vals,
         col = adjustcolor(dimspy_col, 0.6), pch = 16, cex = point_size)
  segments(peakfuser_x - group_gap, median(peakfuser_vals, na.rm = TRUE),
           peakfuser_x + group_gap, median(peakfuser_vals, na.rm = TRUE),
           col = peakfuser_col, lwd = line_w + 1)
  segments(dimspy_x - group_gap, median(dimspy_vals, na.rm = TRUE),
           dimspy_x + group_gap, median(dimspy_vals, na.rm = TRUE),
           col = dimspy_col, lwd = line_w + 1)
}
legend("topleft", inset = c(0.03, 0.01), bty = "n", pch = 16,
       col = c(peakfuser_col, dimspy_col), legend = c("PeakFuseR", "DIMSpy"))
mtext("C", side = 3, adj = 0, line = 0.5, font = 2, cex = panel_letter_cex)

# Panel D -- per Streptomyces NPAtlas compound, the fraction of strains detecting it at
# >= fig4d_min_adducts adducts, against the compound's monoisotopic mass. Shaded bands are
# the bootstrap confidence bands on the two splines.
plot(NA, xlim = mass_xlim,
     ylim = fig4d_ylim,
     xaxt = "n", xlab = "",
     ylab = sprintf("Fraction of strains detecting a compound (%g ppm)", fig4d_ppm))
axis_45(mass_ticks, mass_ticks)
mtext(expression(italic("Streptomyces")*" NPAtlas compound monoisotopic mass"),
      side = 1, line = 3.9)
polygon(c(sp_grid, rev(sp_grid)),
        c(band_pf_pre["lo", ], rev(band_pf_pre["hi", ])),
        col = adjustcolor(peakfuser_col, 0.18), border = NA)
polygon(c(sp_grid, rev(sp_grid)),
        c(band_ds_pre["lo", ], rev(band_ds_pre["hi", ])),
        col = adjustcolor(dimspy_col, 0.18), border = NA)
polygon(c(sp_grid, rev(sp_grid)),
        c(band_dimspy["lo", ], rev(band_dimspy["hi", ])),
        col = adjustcolor(dimspy_col, 0.30), border = NA)
polygon(c(sp_grid, rev(sp_grid)),
        c(band_peakfuser["lo", ], rev(band_peakfuser["hi", ])),
        col = adjustcolor(peakfuser_col, 0.30), border = NA)
lines(sp_grid, sp_fit_ds_pre, col = dimspy_col, lwd = series_lwd, lty = 3)
lines(sp_grid, sp_fit_dimspy, col = dimspy_col, lwd = series_lwd)
lines(sp_grid, sp_fit_pf_pre, col = peakfuser_col, lwd = series_lwd, lty = 3)
lines(sp_grid, sp_fit_peakfuser, col = peakfuser_col, lwd = series_lwd)
legend("topleft", inset = c(0.03, 0.01), bty = "n", pch = c(16, NA, 16, NA),
       lwd = series_lwd, lty = c(1, 3, 1, 3), pt.cex = series_cex,
       col = c(peakfuser_col, peakfuser_col, dimspy_col, dimspy_col),
       legend = c("PeakFuseR, post background removal",
                  "PeakFuseR, pre background removal",
                  "DIMSpy, post background removal",
                  "DIMSpy, pre background removal"))
mtext("D", side = 3, adj = 0, line = 0.5, font = 2, cex = panel_letter_cex)
invisible(dev.off())
