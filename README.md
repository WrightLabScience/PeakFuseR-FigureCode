# Online Information for "PeakFuseR: data-adaptive Gaussian model-based clustering for direct infusion metabolomics"

This repository holds the scripts and data that regenerate every figure in the manuscript,
by Nishant Panicker and Erik S. Wright.

Three datasets appear across the figures:

- **MTBLS79**, a published direct infusion benchmark. The "batch04" samples, 21 groups after
  excluding poor quality files: 9 cow, 8 sheep and 4 pooled QC, 3 technical replicates each
  and 3 blanks. Seven overlapping SIM windows of 100 m/z from 70 to 590 m/z.
- **A defined compound mixture**, a dilution series of 35 compounds from 0.07 to 66.67 µM
  acquired alongside wells holding each compound in isolation. Seven concentrations, up to
  14 replicates each and 20 blanks. Sixteen SIM windows of 100 m/z from 70 to 1200 m/z.
- **An exometabolomics dataset** of 23 soil-isolated *Streptomyces* strains, up to 8
  biological replicates and 8 blanks. Twelve SIM windows of 200 m/z from 70 to 2000 m/z.
  rpoB sequences are GenBank MN117030-MN117052.

## Installation

Results in the manuscript were computed with R 4.5.2. The figures are drawn with base R
graphics and need only two packages:

```r
install.packages(c("data.table", "Matrix"))
```

No figure needs PeakFuseR itself. One preparation script does, and only if you choose to
rebuild its cache; see Rebuilding the cached inputs. The package (v1.1.2) is at
https://github.com/WrightLabScience/PeakFuseR.

## Reproducing the figures

```
.
├── MasterScript.R
├── _common/
│   └── figure_common.R
├── figure_01_peakfuser_schematic/
├── figure_02_mtbls79_pareto/
├── figure_03_cb_validation/
├── figure_04_aed_validation/
└── supplementary/
    ├── figureS1_qq_normality/
    ├── figureS2_clustering_mechanism/
    ├── figureS3_ringing_comparison/
    ├── figureS4_calibration_cdf/
    └── figureS5_detection_probability/
```

Every figure folder holds a `build_figure.R` that reads only from its own `data/` and writes
its PDF and PNG beside the script. Each resolves its own path, so a folder can be run on its
own from anywhere:

```
Rscript figure_02_mtbls79_pareto/build_figure.R
```

To draw all of them, run `Rscript MasterScript.R` from the top of the repository.

Two folders also hold a preparation script that rebuilds their cached input from pipeline
output. These are **not** needed to draw the figures and take considerably longer than the
figure itself; the caches they write are already in `data/`.

## Main figures

### figure_01_peakfuser_schematic

The pipeline schematic, drawn by hand rather than from data.

**Figures:** `Figure1_SchematicForPeakFuseR_v13.svg`

### figure_02_mtbls79_pareto

Pareto front of species association against feature count, over the full parameter grid of
both programs on MTBLS79. Species association is the SD-weighted mean absolute Spearman
correlation between principal component scores and the species labels. The operating point
each program selected is marked.

**Data:** `front234_metric_selection_ladder.RDS`: one row per parameter combination, variant
and post-hoc lnSNR filter, carrying the feature count and the SD-weighted mean Spearman
correlation between PC scores and species labels.

**Figures:** `figure2_mtbls79_spearman.png`

### figure_03_cb_validation

Recovery of the defined compound mixture against a decoy-mass null. A compound counts as 
recovered when at least two of its five positive-mode adducts match a reported feature within the tolerance. 
The denominator is the 23 of 35 compounds that reached two matched adducts in their own single-compound wells
at 4 ppm.

**Data:**
- `panel2_adducts_long.RDS`: the five positive-mode adduct masses of each of the 35 compounds.
- `panel2_sample_meta.RDS`: plate metadata, used to map each compound to its pure well.
- `peakfuser/`: PeakFuseR Step 3 and Step 4 matrices.
- `dimspy/`: DIMSpy's matrix, labels and blank-filter masks.
- `cb_recovery_null.csv`, `cb_recovery_tolmean.csv`, `cb_recovery_per_shift.csv`: written by
  `prepare_data_matrix.R` and read by the figure.

**Figures:** `figure3_cb_validation.png`, `figure3_cb_validation_prepost.png`

### figure_04_aed_validation

Four panels on the exometabolomics dataset.

- **A** Congruence with the rpoB phylogeny: pairwise TN93+F corrected distances from the aligned rpoB
  sequences, against Euclidean distances between strain exometabolomes in lnSNR space.
- **B** Oversplitting: the fraction of features whose nearest m/z neighbour lies within
  4 ppm, by m/z bin, split into co-occurring and mutually exclusive pairs. Mutually exclusive
  features closer than 4 ppm indicate cluster-boundary oversplitting.
- **C** Strain separation: for each strain, the mean inter-strain minus mean intra-strain
  Jaccard distance in lnSNR space. A positive value means biologically distinct samples sit
  further apart than replicates of the same sample.
- **D** For every *Streptomyces* compound in NPAtlas, the fraction of strains detecting it
  against its monoisotopic mass.

**Data:**
- `peakfuser/`, `dimspy_trained_blankfilt/`, `dimspy_trained_noblankfilt/`: the feature
  matrices of each program, before and after background removal.
- `dimspy_repmat/`: replicate-by-feature matrices, used for the singleton filter. **These
  two files are deposited separately and are not in this repository** (see Large files).
- `strep_community_final_genbank.fasta`: rpoB sequences of the 23 strains.
- `NPAtlas_download_2024_09.tsv`: the NPAtlas release panel D searches.
- `aed_sample_id_map.csv`: maps file stems to strains.

**Figures:** `figure4_aed_validation_simple_4ppm_mz2000.png`

The matching tolerance of panel D is set by `FIG4D_PPM`, which defaults to 4 and appears in
the output filename.

## Supplementary figures

### figureS1_qq_normality

Q-Q plots of within-bin standardised m/z and lnSNR against the normal, on one input peak
list. Needs no clustering and runs in seconds.

**Data:** `AgarBlox_OPT004_1a_A01QC6_11Jan21_Pos_Stich_1kV.csv`

**Figures:** `figureS1_qq_normality.pdf`

### figureS2_clustering_mechanism

One narrow m/z window in two technical replicates, showing how each program groups the same
raw ions.

**Data:** `aed_2a_G07_intermediates.RDS`, `aed_2a_E07_intermediates.RDS` (PeakFuseR Step 1
intermediates) and the two `*_prod_step1.csv` DIMSpy peak lists.

**Figures:** `figureS2_clustering_mechanism.pdf`, `.png`

### figureS3_ringing_comparison

Satellite peaks flanking an intense parent ion, and what each program keeps.

**Data:** `batch04_C01_rep01_238_intermediates.RDS` (PeakFuseR), and two DIMSpy peak lists:
`_combo514_step1.csv` at the selected operating point and `_noring_step1.csv` with the
ringing filter disabled, whose difference gives DIMSpy's own discarded peaks.

**Figures:** `figureS3_ringing_comparison.pdf`, `.png`

### figureS4_calibration_cdf

Empirical CDF of the per-replicate mass offset by acquisition batch, before and after the
Step 2 correction.

**Data:** `step2_panels_cache.rds`, written by `prepare_data.R` from Step 1 output.

**Figures:** `figureS4_calibration_cdf.pdf`, `.png`

### figureS5_detection_probability

Probability that a replicate detects a feature, against the feature's mean lnSNR, with the
zero-truncation correction.

**Data:** `step2_qc_matrix_mean_log_snr.RDS`, `step2_qc_ndetected.RDS`

**Figures:** `figureS5_detection_probability.pdf`, `.png`

## _common

`figure_common.R` holds the paths, colours and type sizes the figures share, so the panels
of different figures match.

## Large files

Two replicate-by-feature matrices, `dimspy_repmat_trained_blankfilt.RDS` (126 MB) and
`dimspy_repmat_trained_noblankfilt.RDS` (159 MB), exceed what this repository can hold and
are deposited at [Zenodo DOI PLACEHOLDER, NEEDS TO BE ADDED].

Download the archive, unpack it, and put both files in
`figure_04_aed_validation/data/dimspy_repmat/`. Figure 4 reports the path it wants if either
is missing. **Every other figure runs without them**.

Figure 4 reads these two matrices only to drop features seen in a single replicate.

## Licence

MIT. See `LICENSE`.
