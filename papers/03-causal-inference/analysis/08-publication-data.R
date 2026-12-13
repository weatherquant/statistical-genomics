library(dplyr)

source_dir <- "outputs/causal-inference"

stroke_dir <- file.path(
  source_dir,
  "stroke"
)

publication_dir <-
  "papers/03-causal-inference/data"

dir.create(
  publication_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Validate the principal research results
# ----------------------------------------------------------

confounding <- read.csv(
  file.path(
    source_dir,
    "confounding-performance.csv"
  )
)

collider <- read.csv(
  file.path(
    source_dir,
    "collider-performance.csv"
  )
)

simpson <- read.csv(
  file.path(
    source_dir,
    "simpson-performance.csv"
  )
)

causal <- read.csv(
  file.path(
    source_dir,
    "causal-performance.csv"
  )
)

stroke_benchmark <- read.csv(
  file.path(
    stroke_dir,
    "stroke-benchmark.csv"
  )
)

stroke_selection <- read.csv(
  file.path(
    stroke_dir,
    "stroke-selection-performance.csv"
  )
)

stroke_estimates <- read.csv(
  file.path(
    stroke_dir,
    "stroke-selection-estimates.csv"
  )
)

stopifnot(
  nrow(confounding) == 14,
  nrow(collider) == 12,
  nrow(simpson) == 6,
  nrow(causal) == 36,
  nrow(stroke_benchmark) == 5,
  nrow(stroke_selection) == 25,
  nrow(stroke_estimates) == 5000,
  
  all(
    stroke_selection$Experiments == 200
  ),
  
  all(
    is.finite(stroke_estimates$Estimate)
  )
)

primary_benchmark <- stroke_benchmark |>
  filter(
    Variable == "DeathDependency6m"
  ) |>
  pull(RiskDifference)

stopifnot(
  length(primary_benchmark) == 1,
  
  abs(
    primary_benchmark -
      (-0.012507019)
  ) < 1e-7
)

# ----------------------------------------------------------
# 2. Verify clinical direction reversals
# ----------------------------------------------------------

biased_unadjusted <- stroke_estimates |>
  filter(
    Strength > 0,
    Method == "Unadjusted"
  )

stopifnot(
  nrow(biased_unadjusted) == 800,
  
  all(
    biased_unadjusted$DirectionReversed
  )
)

# ----------------------------------------------------------
# 3. Identify publication datasets
# ----------------------------------------------------------

simulation_files <- c(
  "confounding-performance.csv",
  "confounding-theory.csv",
  "confounding-simulations.csv",
  
  "collider-theory.csv",
  "collider-performance.csv",
  "collider-verification.csv",
  "collider-example.csv",
  "collider-example-summary.csv",
  
  "simpson-composition.csv",
  "simpson-scenarios.csv",
  "simpson-performance.csv",
  "simpson-simulations.csv",
  "simpson-area-sensitivity.csv",
  
  "causal-scenarios.csv",
  "causal-estimates.csv",
  "causal-performance.csv",
  "causal-overlap-summary.csv",
  "causal-overlap-example.csv"
)

stroke_files <- c(
  "stroke-variable-audit.csv",
  "stroke-coding-audit.csv",
  "stroke-allocation.csv",
  "stroke-patient-summary.csv",
  
  "stroke-endpoints.csv",
  "stroke-benchmark.csv",
  "stroke-outcome-distribution.csv",
  "stroke-prognosis.csv",
  "stroke-subgroups.csv",
  "stroke-treatment-comparison.csv",
  
  "stroke-selection-scenarios.csv",
  "stroke-selection-estimates.csv",
  "stroke-selection-performance.csv",
  "stroke-selection-diagnostics.csv",
  "stroke-selection-summary.csv"
)

source_files <- c(
  file.path(
    source_dir,
    simulation_files
  ),
  
  file.path(
    stroke_dir,
    stroke_files
  )
)

missing_files <- source_files[
  !file.exists(source_files)
]

if (length(missing_files) > 0) {
  
  print(missing_files)
  
  stop(
    "Required publication files are missing."
  )
}

# ----------------------------------------------------------
# 4. Optional extreme-error diagnostics
# ----------------------------------------------------------

optional_files <- file.path(
  source_dir,
  c(
    "causal-error-distribution.csv",
    "causal-error-concentration.csv",
    "causal-error-summary.csv",
    "causal-extreme-case.csv"
  )
)

source_files <- c(
  source_files,
  
  optional_files[
    file.exists(optional_files)
  ]
)

# ----------------------------------------------------------
# 5. Copy publication datasets
# ----------------------------------------------------------

destination_files <- file.path(
  publication_dir,
  basename(source_files)
)

copied <- file.copy(
  source_files,
  destination_files,
  overwrite = TRUE
)

stopifnot(
  all(copied)
)

# ----------------------------------------------------------
# 6. Calculate publication metrics
# ----------------------------------------------------------

severe <- stroke_selection |>
  filter(
    Scenario == "Severe imbalance"
  )

unadjusted <- severe |>
  filter(Method == "Unadjusted")

aipw <- severe |>
  filter(Method == "AIPW")

selection_diagnostics <- read.csv(
  file.path(
    stroke_dir,
    "stroke-selection-summary.csv"
  )
)

severe_diagnostics <- selection_diagnostics |>
  filter(
    Scenario == "Severe imbalance"
  )

effective_size <-
  severe_diagnostics$MeanEffectiveAspirinSize +
  severe_diagnostics$MeanEffectiveControlSize

metrics <- tibble(
  Metric = c(
    "ClinicalPatients",
    "KnownPrimaryOutcomes",
    "SimulationPopulations",
    "ClinicalExperiments",
    "BiasedUnadjustedExperiments",
    "UnadjustedDirectionReversals",
    "TrialRiskDifference",
    "SevereUnadjustedEstimate",
    "SevereAIPWEstimate",
    "SevereMeanErrorReduction",
    "SevereEffectiveSampleSize",
    "SevereEffectiveSizeReduction"
  ),
  
  Value = c(
    19435,
    19285,
    
    1400 + 1200 + 1200 + 1200,
    
    nrow(stroke_estimates) / 5,
    
    nrow(biased_unadjusted),
    
    sum(
      biased_unadjusted$DirectionReversed
    ),
    
    primary_benchmark,
    
    unadjusted$MeanEstimate,
    
    aipw$MeanEstimate,
    
    1 -
      abs(aipw$MeanError) /
      abs(unadjusted$MeanError),
    
    effective_size,
    
    1 -
      effective_size /
      severe_diagnostics$MeanPatients
  )
)

write.csv(
  metrics,
  
  file.path(
    publication_dir,
    "publication-metrics.csv"
  ),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Create reproducibility manifest
# ----------------------------------------------------------

publication_files <- c(
  destination_files,
  
  file.path(
    publication_dir,
    "publication-metrics.csv"
  )
)

manifest <- tibble(
  File = basename(publication_files),
  
  Rows = vapply(
    publication_files,
    
    function(f) {
      nrow(read.csv(f))
    },
    
    integer(1)
  ),
  
  Bytes = file.info(
    publication_files
  )$size,
  
  MD5 = unname(
    tools::md5sum(publication_files)
  )
)

write.csv(
  manifest,
  
  file.path(
    publication_dir,
    "publication-manifest.csv"
  ),
  
  row.names = FALSE
)

cat("\nPublication metrics:\n")

print(
  as.data.frame(metrics),
  row.names = FALSE
)

cat("\nPublication data manifest:\n")

print(
  as.data.frame(manifest),
  row.names = FALSE
)

cat(
  "\nPublication datasets prepared:",
  nrow(manifest),
  "\n"
)

cat(
  "\nPublication data preparation completed.\n"
)