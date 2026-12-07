#!/usr/bin/env Rscript
##############################
# prepare_data.R -- Step 2 calibration cache for Figure S4
##############################
# Builds step2_panels_cache.rds from the AED Step 1 outputs of PeakFuseR 1.1.1.
# Calibration is at the selected operating point: calibration_ppm 5, top 1000 anchors.
#
# Run: Rscript prepare_data.R
##############################
suppressPackageStartupMessages({ library(data.table); library(devtools) })
FIG_DIR <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))

##############################
# Paths
##############################
# This script rebuilds the cache from pipeline output that is not part of this repository.
# It is not needed to draw the figure. Point these at a local Step 1 run and a PeakFuseR
# checkout to use it.
BASE <- Sys.getenv("PEAKFUSER_ANALYSIS_DIR", unset = NA)
PKG <- Sys.getenv("PEAKFUSER_PKG_DIR", unset = NA)
if (is.na(BASE) || is.na(PKG))
  stop("set PEAKFUSER_ANALYSIS_DIR and PEAKFUSER_PKG_DIR; see the README", call. = FALSE)
STEP1 <- file.path(BASE, "paper1_analysis_PeakFuseR_1_1_1/aed/outputs/step1")
IDS <- file.path(BASE, "paper1_analysis_Nimbus_4_1_0/aed/config/aed_sample_ids.RDS")
CACHE <- file.path(FIG_DIR, "data", "step2_panels_cache.rds")

##############################
# Params
##############################
STRAIN <- 10L                  # the sample whose replicates panels A and B show
MZ_MIN <- 70; MZ_MAX <- 1000
TOP_N_PEAKS <- 1000          # peaks taken per file into the reference
MIN_FREQ_FRAC <- 0.1
CAL_PPM <- 5                  # calibration_ppm at the selected operating point
TOP_CAL <- 1000               # top_calibration_peaks at the selected operating point
DEV_PPM <- 2

suppressMessages(load_all(PKG, quiet = TRUE))
ids <- as.data.table(readRDS(IDS))
stems <- ids[samp_type == "samples", .(stem = as.character(file_stem),
                                       strain = as.integer(strain1))]
stems[, strain_key := paste(strain, strain, sep = "/")]
stems[, samp_type := "samples"]
stems[, plate := ifelse(grepl("_1a_", stem), "1a", "2a")]
stems[, path := file.path(STEP1, paste0(stem, "_step1.RDS"))]
stems <- stems[file.exists(path)]
message(nrow(stems), " sample files, ", uniqueN(stems$plate), " acquisition batches")

ref <- build_global_reference(stems$path, top_n_peaks = TOP_N_PEAKS,
                              min_frequency_fraction = MIN_FREQ_FRAC)
message("reference features: ", length(ref$mz))

per_file <- vector("list", nrow(stems))
shifts <- numeric(nrow(stems))
for (i in seq_len(nrow(stems))) {
  r <- readRDS(stems$path[i])
  cal <- calibrate_to_reference(r$mz, r$log_snr, ref$mz, ref$frequency,
                                ppm = CAL_PPM, top_n = TOP_CAL)
  shifts[i] <- cal$ppm_shift
  j <- findInterval(r$mz, ref$mz)
  lo <- ref$mz[pmax(j, 1L)]; hi <- ref$mz[pmin(j + 1L, length(ref$mz))]
  near <- ifelse(abs(r$mz - lo) < abs(r$mz - hi), lo, hi)
  d <- (near - r$mz) / r$mz * 1e6
  keep <- abs(d) < DEV_PPM & r$mz >= MZ_MIN & r$mz <= MZ_MAX
  # One value per file: the median deviation of its peaks from the reference.
  per_file[[i]] <- data.table(dev = median(d[keep]), n = sum(keep), file = i)
  if (i %% 25 == 0) message("  ", i, "/", nrow(stems))
}
stems[, ppm_shift := shifts]
dev_binned <- rbindlist(per_file)
dev_binned[, plate := stems$plate[file]]

rp <- stems[strain == STRAIN]
spec <- lapply(seq_len(nrow(rp)), function(k) {
  r <- readRDS(rp$path[k])
  data.table(mz = r$mz, log_snr = r$log_snr, file = k)
})
dir.create(dirname(CACHE), showWarnings = FALSE, recursive = TRUE)
saveRDS(list(ref = ref, stems = stems, dev = dev_binned, spec = rbindlist(spec),
             reps = rp, params = list(cal_ppm = CAL_PPM, top_cal = TOP_CAL,
             top_n_peaks = TOP_N_PEAKS, min_freq_frac = MIN_FREQ_FRAC, step1 = STEP1)),
        CACHE)
cat("  cached to", basename(CACHE), "\n")
cat(sprintf("  %d files | %d reference features | median |ppm_shift| %.3f\n",
            nrow(stems), length(ref$mz), median(abs(stems$ppm_shift))))
