library(dplyr)

output_dir <- "outputs/replication"

multistart_dir <- file.path(
  output_dir,
  "multistart"
)

publication_dir <- paste0(
  "papers/02-scientific-replication/",
  "data"
)

dir.create(
  publication_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Identify revised scenarios
# ----------------------------------------------------------

revised_scenarios <- c(
  "Sparse signals",
  "Weak effects"
)

# ----------------------------------------------------------
# 2. Consolidate original and revised results
# ----------------------------------------------------------

consolidate <- function(filename) {
  
  original <- read.csv(
    file.path(output_dir, filename)
  )
  
  revised <- read.csv(
    file.path(multistart_dir, filename)
  )
  
  stopifnot(
    setequal(
      unique(revised$Scenario),
      revised_scenarios
    )
  )
  
  bind_rows(
    
    original |>
      dplyr::filter(
        !Scenario %in% revised_scenarios
      ) |>
      mutate(
        Optimisation = "Single-start"
      ),
    
    revised |>
      mutate(
        Optimisation = "Multistart"
      )
  )
}

performance <- consolidate(
  "sensitivity-performance.csv"
)

robustness <- consolidate(
  "sensitivity-robustness.csv"
)

convergence <- consolidate(
  "sensitivity-convergence.csv"
)

principal <- consolidate(
  "sensitivity-principal-results.csv"
)

# ----------------------------------------------------------
# 3. Verify consolidated results
# ----------------------------------------------------------

stopifnot(
  nrow(principal) == 9,
  n_distinct(principal$Scenario) == 9,
  all(principal$Simulations == 100),
  sum(convergence$Simulations) == 900,
  sum(convergence$Converged) == 900,
  all(principal$BrierImprovement > 0)
)

nominal_robustness <- robustness |>
  dplyr::filter(
    Subset == "Nominal discoveries"
  )

stopifnot(
  nrow(nominal_robustness) == 9,
  all(nominal_robustness$WinRate == 1),
  all(nominal_robustness$Lower > 0)
)

# ----------------------------------------------------------
# 4. Preserve optimisation comparisons
# ----------------------------------------------------------

compare_optimisation <- function(filename) {
  
  original <- read.csv(
    file.path(output_dir, filename)
  ) |>
    dplyr::filter(
      Scenario %in% revised_scenarios
    ) |>
    mutate(
      Optimisation = "Single-start"
    )
  
  revised <- read.csv(
    file.path(multistart_dir, filename)
  ) |>
    mutate(
      Optimisation = "Multistart"
    )
  
  bind_rows(original, revised)
}

optimisation_comparison <- compare_optimisation(
  "sensitivity-convergence.csv"
)

optimisation_calibration <- compare_optimisation(
  "sensitivity-principal-results.csv"
)

# ----------------------------------------------------------
# 5. Export consolidated datasets
# ----------------------------------------------------------

exports <- list(
  
  "sensitivity-performance.csv" =
    performance,
  
  "sensitivity-robustness.csv" =
    robustness,
  
  "sensitivity-convergence.csv" =
    convergence,
  
  "sensitivity-principal-results.csv" =
    principal,
  
  "optimisation-comparison.csv" =
    optimisation_comparison,
  
  "optimisation-calibration.csv" =
    optimisation_calibration
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(publication_dir, filename),
    row.names = FALSE
  )
}

# ----------------------------------------------------------
# 6. Copy existing analytical results
# ----------------------------------------------------------

publication_files <- c(
  
  "discovery-performance.csv",
  "simulation-verification.csv",
  "mixture-parameters.csv",
  "estimation-accuracy.csv",
  "shrinkage-curve.csv",
  "predictive-accuracy.csv",
  "predictive-calibration.csv",
  "predictive-curve.csv",
  "predictive-formula-verification.csv",
  "sensitivity-scenarios.csv"
)

source_files <- file.path(
  output_dir,
  publication_files
)

stopifnot(
  all(file.exists(source_files))
)

copied <- file.copy(
  source_files,
  publication_dir,
  overwrite = TRUE
)

stopifnot(all(copied))

# ----------------------------------------------------------
# 7. Prepare individual discovery explorer
# ----------------------------------------------------------

individual_results <- read.csv(
  file.path(
    output_dir,
    "predictive-results.csv"
  )
)

individual_discoveries <- individual_results |>
  dplyr::filter(NominalDiscovery) |>
  dplyr::select(
    Hypothesis,
    GenuineEffect,
    TrueEffect,
    DiscoveryEstimate,
    ReplicationEstimate,
    DiscoveryP,
    DiscoveryQ,
    Replicated,
    GaussianShrinkage,
    EmpiricalBayes,
    EBSignalProbability,
    EBPosteriorSD,
    Naive,
    EBPlugin,
    EBPredictive
  )

stopifnot(
  nrow(individual_discoveries) == 1669,
  sum(individual_discoveries$Replicated) == 511
)

write.csv(
  individual_discoveries,
  file.path(
    publication_dir,
    "individual-discoveries.csv"
  ),
  row.names = FALSE
)

# ----------------------------------------------------------
# 8. Final publication verification
# ----------------------------------------------------------

cat("\nFinal sensitivity results:\n")

print(
  as.data.frame(
    principal |>
      dplyr::select(
        Scenario,
        Optimisation,
        Simulations,
        MeanObservedRate,
        MeanPredictedRate,
        RMSEImprovement,
        BrierImprovement
      )
  ),
  row.names = FALSE
)

files <- list.files(
  publication_dir,
  pattern = "\\.csv$",
  full.names = TRUE
)

stopifnot(length(files) == 17)

cat("\nPublication data files:\n")

print(
  data.frame(
    File = basename(files),
    Kilobytes = round(
      file.info(files)$size / 1024,
      2
    )
  ),
  row.names = FALSE
)

cat(
  "\nPublication data successfully prepared.\n"
)

cat(
  "Total datasets:", length(files), "\n"
)