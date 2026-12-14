library(dplyr)
library(tidyr)

source_dir <- "outputs/robust-genomics"

paper_dir <- "papers/05-robust-genomic-inference"

publication_dir <- file.path(
  paper_dir,
  "data"
)

figure_dir <- file.path(
  paper_dir,
  "figures"
)

dir.create(
  publication_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ==========================================================
# 1. Inventory completed research
# ==========================================================

csv_files <- list.files(
  source_dir,
  pattern = "\\.csv$",
  full.names = TRUE
)

figure_files <- list.files(
  source_dir,
  pattern = "\\.(png|pdf)$",
  full.names = TRUE
)

analysis_files <- list.files(
  file.path(paper_dir, "analysis"),
  pattern = "\\.R$",
  full.names = TRUE
)

cat("\nResearch inventory:\n")

print(
  data.frame(
    CSVFiles = length(csv_files),
    Figures = length(figure_files),
    AnalysisScripts = length(analysis_files)
  )
)

cat("\nAvailable research datasets:\n")

print(basename(csv_files))

# ==========================================================
# 2. Load principal research results
# ==========================================================

read_result <- function(filename) {
  
  path <- file.path(
    source_dir,
    filename
  )
  
  stopifnot(file.exists(path))
  
  read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

geometry <- read_result(
  "information-geometry-summary.csv"
)

donor <- read_result(
  "donor-validation-summary.csv"
)

development <- read_result(
  "seqc-scale-estimates.csv"
)

external <- read_result(
  "seqc-external-performance.csv"
)

external_overall <- read_result(
  "seqc-external-overall-performance.csv"
)

external_consistency <- read_result(
  "seqc-external-consistency.csv"
)

external_comparisons <- read_result(
  "seqc-external-comparisons.csv"
)

ercc <- read_result(
  "seqc-ercc-scale-estimates.csv"
)

ercc_performance <- read_result(
  "seqc-ercc-performance.csv"
)

ercc_overall <- read_result(
  "seqc-ercc-overall-performance.csv"
)

ercc_preparation <- read_result(
  "seqc-ercc-preparation-results.csv"
)

ercc_sensitivity <- read_result(
  "seqc-ercc-threshold-sensitivity.csv"
)

# ==========================================================
# 3. Validate frozen calibration
# ==========================================================

development_fit <- development |>
  filter(Method == "Mixture constrained")

stopifnot(
  nrow(development_fit) == 2,
  all(development_fit$ScaleA > 0)
)

frozen_a <- exp(
  mean(log(development_fit$ScaleA))
)

frozen_cd <-
  (0.75 * frozen_a + 0.25) /
  (0.25 * frozen_a + 0.75)

# ==========================================================
# 4. Recalculate headline performance measures
# ==========================================================

get_rmse <- function(method) {
  
  value <- external_overall$PooledRMSE[
    external_overall$Method == method
  ]
  
  stopifnot(length(value) == 1)
  
  value
}

external_rmse <- get_rmse(
  "Mixture external"
)

local_rmse <- get_rmse(
  "Mixture local"
)

tmm_rmse <- get_rmse("TMM")

total_rmse <- get_rmse(
  "Total count"
)

median_rmse <- get_rmse(
  "Median of ratios"
)

get_ercc_rmse <- function(
    method,
    contrast
) {
  
  value <- ercc_overall$PooledRMSE[
    ercc_overall$Method == method &
      ercc_overall$Contrast == contrast
  ]
  
  stopifnot(length(value) == 1)
  
  value
}

ercc_mean_scale <- exp(
  mean(log(ercc$ERCCScaleAB))
)

# ==========================================================
# 5. Publication headline results
# ==========================================================

headline_results <- data.frame(
  
  Metric = c(
    
    "Development laboratories",
    
    "External validation laboratories",
    
    "External validation genes",
    
    "Frozen scale AB",
    
    "Frozen scale CD",
    
    "External mixture RMSE",
    
    "Local mixture RMSE",
    
    "External improvement versus TMM",
    
    "External improvement versus total count",
    
    "External improvement versus median ratios",
    
    "External calibration penalty",
    
    "Geometric mean ERCC scale",
    
    "ERCC difference from frozen scale",
    
    "Median absolute laboratory difference",
    
    "ERCC AB improvement versus total count",
    
    "ERCC CD improvement versus total count",
    
    "Maximum donor error understatement factor"
  ),
  
  Value = c(
    
    nrow(development_fit),
    
    n_distinct(external$Laboratory),
    
    unique(external$Genes)[1],
    
    frozen_a,
    
    frozen_cd,
    
    external_rmse,
    
    local_rmse,
    
    100 * (1 - external_rmse / tmm_rmse),
    
    100 * (1 - external_rmse / total_rmse),
    
    100 * (1 - external_rmse / median_rmse),
    
    100 * (external_rmse / local_rmse - 1),
    
    ercc_mean_scale,
    
    100 * (ercc_mean_scale / frozen_a - 1),
    
    median(abs(ercc$DifferenceABPercentage)),
    
    100 * (
      1 -
        get_ercc_rmse("Frozen mixture", "A/B") /
        get_ercc_rmse("Total count", "A/B")
    ),
    
    100 * (
      1 -
        get_ercc_rmse("Frozen mixture", "C/D") /
        get_ercc_rmse("Total count", "C/D")
    ),
    
    max(
      donor$ErrorUnderstatementFactor,
      na.rm = TRUE
    )
  ),
  
  Unit = c(
    
    "Laboratories",
    "Laboratories",
    "Genes",
    "Ratio",
    "Ratio",
    "Log2 RMSE",
    "Log2 RMSE",
    "Percent",
    "Percent",
    "Percent",
    "Percent",
    "Ratio",
    "Percent",
    "Percent",
    "Percent",
    "Percent",
    "Ratio"
  )
)

cat("\nPublication headline results:\n")

print(
  headline_results,
  row.names = FALSE
)

# ==========================================================
# 6. Independent validation checks
# ==========================================================

ercc_comparison <- ercc_performance |>
  dplyr::select(
    Laboratory,
    Method,
    Contrast,
    RMSE
  ) |>
  pivot_wider(
    names_from = Method,
    values_from = RMSE
  )

validation <- data.frame(
  
  Check = c(
    
    "Two development laboratories",
    
    "Four external validation laboratories",
    
    "Common held-out gene universe",
    
    "Frozen scale retained across laboratories",
    
    "Frozen estimator improves on TMM everywhere",
    
    "Frozen estimator improves on total count everywhere",
    
    "Frozen estimator improves on median ratios everywhere",
    
    "External pooled RMSE within one percent of local",
    
    "Six ERCC laboratories",
    
    "All ERCC scale estimates above one",
    
    "ERCC frozen calibration improves all contrasts",
    
    "Seven count thresholds per laboratory",
    
    "Finite headline results"
  ),
  
  Passed = c(
    
    nrow(development_fit) == 2,
    
    n_distinct(external$Laboratory) == 4,
    
    length(unique(external$Genes)) == 1,
    
    all(
      abs(ercc$FrozenScaleAB - frozen_a) <
        1e-6
    ),
    
    all(
      external_comparisons$ExternalGainVsTMM > 0
    ),
    
    all(
      external_comparisons$ExternalGainVsTotal > 0
    ),
    
    all(
      external_comparisons$ExternalGainVsMedian > 0
    ),
    
    abs(external_rmse / local_rmse - 1) < 0.01,
    
    nrow(ercc) == 6,
    
    all(ercc$ERCCScaleAB > 1),
    
    all(
      ercc_comparison$`Frozen mixture` <
        ercc_comparison$`Total count`
    ),
    
    all(
      table(ercc_sensitivity$Laboratory) == 7
    ),
    
    all(is.finite(headline_results$Value))
  )
)

cat("\nPublication validation:\n")

print(
  validation,
  row.names = FALSE
)

stopifnot(all(validation$Passed))

# ==========================================================
# 7. Unified laboratory calibration dataset
# ==========================================================

development_local <- development_fit |>
  transmute(
    Laboratory,
    LocalScaleA = ScaleA,
    Role = "Development"
  )

validation_local <- external_consistency |>
  transmute(
    Laboratory,
    LocalScaleA,
    Role = "External validation"
  )

laboratory_calibration <- bind_rows(
  development_local,
  validation_local
) |>
  left_join(
    
    ercc |>
      dplyr::select(
        Laboratory,
        ERCCScaleAB,
        ERCCScaleCD,
        EligibleAB,
        EligibleCD
      ),
    
    by = "Laboratory"
  ) |>
  mutate(
    
    FrozenScaleA = frozen_a,
    
    LocalDifferencePercentage =
      100 * (LocalScaleA / frozen_a - 1),
    
    ERCCDifferencePercentage =
      100 * (ERCCScaleAB / frozen_a - 1)
  )

stopifnot(
  nrow(laboratory_calibration) == 6,
  !anyNA(laboratory_calibration)
)

cat("\nUnified laboratory calibration:\n")

print(
  as.data.frame(laboratory_calibration),
  row.names = FALSE
)

# ==========================================================
# 8. Threshold sensitivity summary
# ==========================================================

threshold_summary <- ercc_sensitivity |>
  group_by(Laboratory) |>
  summarise(
    
    Thresholds = n(),
    
    MinimumScale = min(ScaleAB),
    
    MaximumScale = max(ScaleAB),
    
    RelativeRangePercentage =
      100 * (MaximumScale / MinimumScale - 1),
    
    .groups = "drop"
  )

cat("\nThreshold sensitivity summary:\n")

print(
  as.data.frame(threshold_summary),
  row.names = FALSE
)

# ==========================================================
# 9. Preparation variability summary
# ==========================================================

preparation_comparison <- ercc_preparation |>
  group_by(Laboratory) |>
  summarise(
    
    StandardPreparations =
      sum(Replicate <= 4),
    
    MedianStandardScale =
      median(ScaleAB[Replicate <= 4]),
    
    MinimumStandardScale =
      min(ScaleAB[Replicate <= 4]),
    
    MaximumStandardScale =
      max(ScaleAB[Replicate <= 4]),
    
    Replicate5Scale = if (
      any(Replicate == 5)
    ) {
      
      ScaleAB[Replicate == 5][1]
      
    } else {
      
      NA_real_
    },
    
    .groups = "drop"
  ) |>
  mutate(
    
    Replicate5DifferencePercentage =
      100 * (
        Replicate5Scale /
          MedianStandardScale - 1
      )
  )

# ==========================================================
# 10. Select publication datasets
# ==========================================================

# Retain aggregate results and mathematical audits.
# Exclude large gene-level and donor-level datasets
# from the public browser assets.

excluded_pattern <- paste(
  
  "gene-results",
  
  "gene-partition",
  
  "donor-validation-results",
  
  "ercc-transcript-results",
  
  sep = "|"
)

publication_files <- csv_files[
  !grepl(
    excluded_pattern,
    basename(csv_files)
  )
]

# Avoid copying unexpectedly large files.

maximum_file_size <- 2 * 1024^2

publication_files <- publication_files[
  file.info(publication_files)$size <=
    maximum_file_size
]

copied <- file.copy(
  
  publication_files,
  
  publication_dir,
  
  overwrite = TRUE
)

stopifnot(all(copied))

# ==========================================================
# 11. Export derived publication datasets
# ==========================================================

derived <- list(
  
  "publication-headline-results.csv" =
    headline_results,
  
  "publication-validation.csv" =
    validation,
  
  "publication-laboratory-calibration.csv" =
    laboratory_calibration,
  
  "publication-threshold-summary.csv" =
    threshold_summary,
  
  "publication-preparation-comparison.csv" =
    preparation_comparison
)

for (filename in names(derived)) {
  
  write.csv(
    
    derived[[filename]],
    
    file.path(
      publication_dir,
      filename
    ),
    
    row.names = FALSE
  )
}

# ==========================================================
# 12. Preserve research figures
# ==========================================================

if (length(figure_files) > 0) {
  
  copied_figures <- file.copy(
    
    figure_files,
    
    figure_dir,
    
    overwrite = TRUE
  )
  
  stopifnot(all(copied_figures))
}

# ==========================================================
# 13. Reproducibility manifest
# ==========================================================

published_files <- list.files(
  
  publication_dir,
  
  pattern = "\\.csv$",
  
  full.names = TRUE
)

published_files <- published_files[
  basename(published_files) !=
    "publication-manifest.csv"
]

manifest <- data.frame(
  
  File = basename(published_files),
  
  Bytes = file.info(
    published_files
  )$size,
  
  MD5 = unname(
    tools::md5sum(published_files)
  ),
  
  stringsAsFactors = FALSE
)

write.csv(
  
  manifest,
  
  file.path(
    publication_dir,
    "publication-manifest.csv"
  ),
  
  row.names = FALSE
)

writeLines(
  
  capture.output(sessionInfo()),
  
  file.path(
    publication_dir,
    "session-info.txt"
  )
)

cat("\nPublication datasets:\n")

print(
  manifest[, c("File", "Bytes")],
  row.names = FALSE
)

cat("\nPublication summary:\n")

print(
  
  data.frame(
    
    PublishedCSVs = nrow(manifest),
    
    TotalKilobytes =
      sum(manifest$Bytes) / 1024,
    
    ResearchFigures =
      length(figure_files),
    
    ValidationChecks =
      nrow(validation),
    
    PassedChecks =
      sum(validation$Passed)
  ),
  
  row.names = FALSE
)

cat(
  "\nPublication data preparation completed.\n"
)