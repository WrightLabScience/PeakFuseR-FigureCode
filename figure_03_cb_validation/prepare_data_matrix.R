#!/usr/bin/env Rscript
##############################
# prepare_data_matrix.R -- Compound cocktail recovery against a mass-shifted null
##############################
# Both pipelines are read from their own Steps 2-4 output matrices.

# A compound counts as recovered in a group when at least min_adducts of its five adducts each
# match a reported feature within the tolerance. When several features fall inside a window
# only the nearest m/z is taken.
#
# The mass decoy repeats the identical search with every adduct mass displaced by
# shift_da. Several displacements are used and averaged.
# Confidence intervals resample the compound panel with replacement.
suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
setwd(FIG_DIR)

##############################
# Params
##############################
top_adducts <- c("AdductH", "AdductNa", "Adduct2Na_H", "AdductH_H2O", "Adduct2H")
min_adducts <- 2L # adducts a compound must match to count
tolerances <- c(1, 2, 4, 8, 16) # ppm, swept in the right-hand panel
pick_ppm <- 4  # tolerance used for the dilution-series panel
shift_das <- c(-0.3, -0.2, -0.1, 0.1, 0.2, 0.3)  # mass decoys
n_boot <- 2000 # compound resamples per point
boot_conf <- 0.95
boot_seed <- 20261204
search_ppm <- max(tolerances) # widest window
concs <- c(1, 5, 10, 50, 100, 500, 1000) # mix group labels
out_csv <- "data/cb_recovery_null.csv"
out_shifts <- "data/cb_recovery_per_shift.csv"
out_tolmean <- "data/cb_recovery_tolmean.csv" # panel B: averaged over concentrations
out_pure <- "data/cb_recovery_pure.csv"   # panel A: the single-compound well reference

##############################
# Compound reference
##############################
# plate metadata is needed only to map compounds to their own pure-well ids
meta <- as.data.table(readRDS("data/panel2_sample_meta.RDS"))
adducts <- as.data.table(readRDS("data/panel2_adducts_long.RDS"))
adducts <- adducts[adduct %in% top_adducts, .(compound, mz)]
species <- sort(unique(adducts$compound))

# adduct table and plate metadata spell the compounds differently: case, one "chlor0" typo,
# and "sucrose/D trehalose" is one adduct entry with two wells (isomers of equal mass)
norm_name <- function(x) tolower(trimws(gsub("chlor0", "chloro", x)))
id_lookup <- unique(meta[category == "single", .(compound_id, key = norm_name(compound_name))])

##############################
# Matrices, pre and post each pipeline's own background removal
##############################
read_npy_bool <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  readBin(con, "raw", 6L); ver <- as.integer(readBin(con, "raw", 2L))
  hlen <- if (ver[1] >= 2L) readBin(con, "integer", 1L, size = 4L, endian = "little")
          else readBin(con, "integer", 1L, size = 2L, endian = "little")
  hdr <- rawToChar(readBin(con, "raw", hlen))
  readBin(con, "logical", n = as.integer(sub(".*'shape': \\((\\d+).*", "\\1", hdr)), size = 1L)
}
by_mz <- function(m, mz) { o <- order(mz); list(m = m[, o, drop = FALSE], mz = mz[o]) }
load_peakfuser <- function(path) { m <- readRDS(path); by_mz(m, as.numeric(colnames(m))) }
pf_post <- load_peakfuser("data/peakfuser/step4_conf0.99/step2_qc_matrix_mean_log_snr.RDS")
pf_pre <- load_peakfuser("data/peakfuser/step3/step2_qc_matrix_mean_log_snr.RDS")

ds_raw <- readMM("data/dimspy/matrix_snr.mtx")
rownames(ds_raw) <- fread("data/dimspy/row_labels.csv")$sample_group
ds_mz <- fread("data/dimspy/col_labels.csv")$mz
npz <- tempfile("npz_"); dir.create(npz); on.exit(unlink(npz, recursive = TRUE))
unzip("data/dimspy/keep_masks.npz", exdir = npz)
blank_keep <- read_npy_bool(list.files(npz, pattern = "\\.npy$", full.names = TRUE)[1])
ds_post <- by_mz(ds_raw[, blank_keep, drop = FALSE], ds_mz[blank_keep])
ds_pre <- by_mz(ds_raw, ds_mz)
cat("  PeakFuseR", format(ncol(pf_pre$m), big.mark = ","), "->",
    format(ncol(pf_post$m), big.mark = ","), "features | DIMSpy",
    format(ncol(ds_pre$m), big.mark = ","), "->", format(ncol(ds_post$m), big.mark = ","), "\n")

##############################
# Nearest feature to each adduct mass, in ppm
##############################
# findInterval brackets the window. The signed error of the nearest feature inside it is
# returned, or NA when the window is empty.
nearest_ppm <- function(feature_mz, query_mz) {
  tol <- query_mz * search_ppm * 1e-6
  lo <- findInterval(query_mz - tol, feature_mz)
  hi <- findInterval(query_mz + tol, feature_mz)
  out <- rep(NA_real_, length(query_mz))
  for (i in which(hi > lo)) {
    idx <- (lo[i] + 1L):hi[i]
    j <- idx[which.min(abs(feature_mz[idx] - query_mz[i]))]
    out[i] <- (feature_mz[j] - query_mz[i]) / query_mz[i] * 1e6
  }
  out
}
detected_mz <- function(cfg, row) cfg$mz[which(cfg$m[row, ] != 0)]
adducts_per_compound <- function(err, tol) {
  n <- tapply(!is.na(err) & abs(err) <= tol, adducts$compound, sum)[species]
  n[is.na(n)] <- 0L
  n
}

##############################
# Reference: compounds recovered from their own single-compound wells
##############################
# The single wells were inoculated at 66.67 uM, matching the highest mixture concentration.
# These wells are not part of the dilution series and set no denominator: every fraction in
# this script is over all of the compounds. A compound counts as recovered only when both of
# its replicate wells reach min_adducts at pick_ppm.
# the ppm error of the nearest feature is fixed per well, so every tolerance is thresholded
# from one pass and the panel can pick any of them
pure_err <- function(cfg, pattern, strip) {
  rows <- grep(pattern, rownames(cfg$m), value = TRUE)
  e <- lapply(rows, function(r) nearest_ppm(detected_mz(cfg, r), adducts$mz))
  names(e) <- sub(strip, "\\1", rows)
  e
}
pure_found <- function(e, tol, rule) {
  cnt <- sapply(e, function(x) adducts_per_compound(x, tol))
  colnames(cnt) <- names(e)
  vapply(species, function(sp) {
    ids <- as.character(id_lookup$compound_id[id_lookup$key %in% norm_name(strsplit(sp, "/")[[1]])])
    v <- cnt[sp, colnames(cnt) %in% ids]
    length(v) > 0 && rule(v >= min_adducts)
  }, logical(1))
}
pf_pure <- pure_err(pf_post, "^p[0-9]", "^p([0-9]+)/.*$")
ds_pure <- pure_err(ds_post, "^single_", "^single_([0-9]+)_.*$")
pure_ref <- rbindlist(lapply(tolerances, function(t)
  data.table(pipeline = c("PeakFuseR", "DIMSpy"), tol = t, uM = 66.67,
             fraction = c(mean(pure_found(pf_pure, t, all)),
                          mean(pure_found(ds_pure, t, all))))))
for (t in tolerances)
  cat(sprintf("  single wells at %2g ppm: PeakFuseR %2d (either %2d) | DIMSpy %2d (either %2d) of %d\n",
      t, sum(pure_found(pf_pure, t, all)), sum(pure_found(pf_pure, t, any)),
      sum(pure_found(ds_pure, t, all)), sum(pure_found(ds_pure, t, any)), length(species)))

##############################
# Recovery against the true masses and the mass-shifted null
##############################
# per compound, did it reach min_adducts -- the bootstrap resamples these
hit <- function(err, tol) adducts_per_compound(err, tol) >= min_adducts
# one index matrix per point, so true and null are resampled as pairs and the difference
# keeps their correlation
boot_quantiles <- function(h_true, null_rate) {
  n <- length(h_true)
  idx <- matrix(sample.int(n, n * n_boot, replace = TRUE), nrow = n_boot)
  bt <- rowMeans(matrix(h_true[idx], nrow = n_boot))
  bn <- rowMeans(matrix(null_rate[idx], nrow = n_boot))
  pr <- c((1 - boot_conf) / 2, 1 - (1 - boot_conf) / 2)
  data.table(true_lo = quantile(bt, pr[1]), true_hi = quantile(bt, pr[2]),
             null_lo = quantile(bn, pr[1]), null_hi = quantile(bn, pr[2]),
             corr_lo = quantile(bt - bn, pr[1]), corr_hi = quantile(bt - bn, pr[2]))
}
runs <- list(
  list(pipeline = "PeakFuseR", stage = "pre", cfg = pf_pre, rows = paste0("m", concs, "/m", concs)),
  list(pipeline = "PeakFuseR", stage = "post", cfg = pf_post, rows = paste0("m", concs, "/m", concs)),
  list(pipeline = "DIMSpy", stage = "pre", cfg = ds_pre, rows = paste0("samples_", concs, "_", concs)),
  list(pipeline = "DIMSpy", stage = "post", cfg = ds_post, rows = paste0("samples_", concs, "_", concs)))
set.seed(boot_seed)
per_shift <- list()
tol_mean <- list()
res <- rbindlist(lapply(runs, function(r) {
  stopifnot(all(r$rows %in% rownames(r$cfg$m)))
  errs <- lapply(seq_along(concs), function(i) {
    pm <- detected_mz(r$cfg, r$rows[i])
    list(true = nearest_ppm(pm, adducts$mz),
         null = lapply(shift_das, function(sd) nearest_ppm(pm, adducts$mz + sd)))
  })
  rbindlist(lapply(tolerances, function(t) {
    ne <- length(species)
    # compound x concentration: one resample serves every concentration
    ht <- vapply(errs, function(e) hit(e$true, t), logical(ne))
    hn <- vapply(errs, function(e) rowMeans(vapply(e$null, hit, logical(ne), tol = t)),
                 numeric(ne))
    per_shift[[length(per_shift) + 1L]] <<- rbindlist(lapply(seq_along(concs), function(i)
      data.table(pipeline = r$pipeline, stage = r$stage, conc = concs[i], tol = t,
                 shift_da = shift_das,
                 null = colMeans(vapply(errs[[i]]$null, hit, logical(ne), tol = t)))))
    tol_mean[[length(tol_mean) + 1L]] <<- cbind(
      data.table(pipeline = r$pipeline, stage = r$stage, tol = t,
                 true = mean(ht), null = mean(hn), corrected = mean(ht) - mean(hn)),
      boot_quantiles(rowMeans(ht), rowMeans(hn)),
      data.table(n_compounds = ne, n_shifts = length(shift_das)))
    rbindlist(lapply(seq_along(concs), function(i)
      cbind(data.table(pipeline = r$pipeline, stage = r$stage, conc = concs[i], tol = t,
                       true = mean(ht[, i]), null = mean(hn[, i]),
                       corrected = mean(ht[, i]) - mean(hn[, i])),
            boot_quantiles(ht[, i], hn[, i]),
            data.table(n_compounds = ne, n_shifts = length(shift_das)))))
  }))
}))
fwrite(res, out_csv)
fwrite(rbindlist(per_shift), out_shifts)
fwrite(rbindlist(tol_mean), out_tolmean)
fwrite(pure_ref, out_pure)
cat("  wrote", out_csv, "and", out_shifts, "\n")
cat(sprintf("  %d shifts (%s Da), %d bootstrap resamples of %d compounds\n",
            length(shift_das), paste(shift_das, collapse = ", "), n_boot, length(species)))
