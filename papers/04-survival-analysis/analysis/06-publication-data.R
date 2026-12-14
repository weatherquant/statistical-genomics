library(dplyr)
library(tidyr)

# ==========================================================
# THE MATHEMATICS OF SURVIVAL
# Publication data preparation
# ==========================================================

source_dir <- "outputs/survival"

publication_dir <- paste0(
  "papers/04-survival-analysis/",
  "data"
)

dir.create(
  publication_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Publication inventory
# ----------------------------------------------------------

all_files <- list.files(
  source_dir,
  pattern = "\\.csv$",
  full.names = TRUE
)

excluded_files <- c(
  "dynamic-bootstrap-results.csv",
  "dynamic-predictions.csv",
  "dynamic-prediction-changes.csv",
  "colon-schoenfeld-residuals.csv",
  "colon-rmst-validation.csv"
)

stopifnot(
  length(all_files) == 49,
  
  all(
    excluded_files %in%
      basename(all_files)
  )
)

publication_files <- all_files[
  !basename(all_files) %in%
    excluded_files
]

stopifnot(
  length(publication_files) == 44
)

read_result <- function(filename) {
  
  path <- file.path(
    source_dir,
    filename
  )
  
  stopifnot(file.exists(path))
  
  read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

approximately_equal <- function(
    observed,
    expected,
    tolerance = 1e-5
) {
  
  stopifnot(
    length(observed) ==
      length(expected),
    
    all(is.finite(observed)),
    
    all(
      abs(observed - expected) <
        tolerance
    )
  )
}

# ----------------------------------------------------------
# 2. Load principal research results
# ----------------------------------------------------------

lung_summary <- read_result(
  "lung-dataset-summary.csv"
)

lung_landmarks <- read_result(
  "lung-survival-landmarks.csv"
)

lung_conditional <- read_result(
  "lung-conditional-survival.csv"
)

lung_rmst <- read_result(
  "lung-restricted-mean-survival.csv"
)

pbc_curves <- read_result(
  "pbc-competing-risk-curves.csv"
)

pbc_landmarks <- read_result(
  "pbc-competing-risk-landmarks.csv"
)

dynamic_results <- read_result(
  "dynamic-performance.csv"
)

dynamic_uncertainty <- read_result(
  "dynamic-predictive-uncertainty.csv"
)

dynamic_changes <- read_result(
  "dynamic-change-summary.csv"
)

colon_rmst <- read_result(
  "colon-rmst-summary.csv"
)

colon_benefit <- read_result(
  "colon-rmst-benefit.csv"
)

colon_absolute <- read_result(
  "colon-absolute-benefit.csv"
)

colon_validation <- read_result(
  "colon-integration-validation.csv"
)

heart_audit <- read_result(
  "heart-time-audit.csv"
)

heart_cox <- read_result(
  "heart-cox-summary.csv"
)

heart_risk_sets <- read_result(
  "heart-risk-sets.csv"
)

heart_rates <- read_result(
  "heart-rate-ratios.csv"
)

# ----------------------------------------------------------
# 3. Validate conditional survival results
# ----------------------------------------------------------

stopifnot(
  nrow(lung_summary) == 1,
  
  nrow(lung_landmarks) == 16,
  
  nrow(lung_conditional) == 100,
  
  nrow(lung_rmst) == 12
)

valid_conditional <- lung_conditional |>
  filter(Supported)

stopifnot(
  all(
    valid_conditional$ConditionalSurvival >= 0
  ),
  
  all(
    valid_conditional$ConditionalSurvival <= 1
  )
)

overall_conditional <- lung_conditional |>
  filter(
    Group == "All patients",
    
    DaysAlreadySurvived %in%
      c(0, 180, 360, 540)
  ) |>
  arrange(DaysAlreadySurvived)

approximately_equal(
  overall_conditional$ConditionalSurvival,
  
  c(
    0.7216707,
    0.6014435,
    0.5885332,
    0.4877387
  )
)

cat(
  "\nConditional survival validation passed.\n"
)

# ----------------------------------------------------------
# 4. Validate competing risks
# ----------------------------------------------------------

probability_error <- max(
  abs(
    pbc_curves$DeathCIF +
      pbc_curves$TransplantCIF +
      pbc_curves$EventFree -
      1
  )
)

stopifnot(
  probability_error < 1e-8,
  
  all(pbc_curves$DeathCIF >= -1e-10),
  
  all(pbc_curves$TransplantCIF >= -1e-10),
  
  all(
    pbc_curves$NaiveDeath >=
      pbc_curves$DeathCIF - 1e-10
  ),
  
  all(
    pbc_curves$NaiveTransplant >=
      pbc_curves$TransplantCIF - 1e-10
  )
)

pbc_ten_year <- pbc_landmarks |>
  filter(
    Group == "All patients",
    Years == 10
  )

approximately_equal(
  pbc_ten_year$DeathCIF,
  0.526953779
)

approximately_equal(
  pbc_ten_year$TransplantCIF,
  0.083829769
)

approximately_equal(
  pbc_ten_year$NaiveDeath,
  0.557832332
)

cat(
  "\nCompeting risk validation passed.\n"
)

cat(
  "Maximum probability identity error:",
  probability_error,
  "\n"
)

# ----------------------------------------------------------
# 5. Validate dynamic clinical prognosis
# ----------------------------------------------------------

stopifnot(
  nrow(dynamic_results) == 12,
  
  nrow(dynamic_uncertainty) == 20,
  
  nrow(dynamic_changes) == 4,
  
  all(dynamic_results$BrierScore >= 0),
  
  all(dynamic_results$AUC >= 0),
  
  all(dynamic_results$AUC <= 1)
)

dynamic_comparison <- dynamic_results |>
  dplyr::select(
    Landmark,
    Method,
    BrierScore
  ) |>
  pivot_wider(
    names_from = Method,
    values_from = BrierScore
  ) |>
  arrange(Landmark) |>
  mutate(
    UpdatedImprovement =
      100 * (Baseline - Updated) /
      Baseline,
    
    AdditionalTrajectoryGain =
      Updated - Trajectory
  )

stopifnot(
  all(
    dynamic_comparison$Updated <
      dynamic_comparison$Baseline
  ),
  
  all(
    dynamic_comparison$Trajectory >
      dynamic_comparison$Updated
  )
)

approximately_equal(
  dynamic_comparison$UpdatedImprovement,
  
  c(
    16.960211,
    10.521786,
    1.461225,
    18.614937
  ),
  
  tolerance = 1e-4
)

trajectory_intervals <-
  dynamic_uncertainty |>
  filter(
    Comparison ==
      "AdditionalTrajectoryGain"
  )

stopifnot(
  nrow(trajectory_intervals) == 4,
  
  all(trajectory_intervals$Lower < 0),
  
  all(trajectory_intervals$Upper > 0)
)

cat(
  "\nDynamic prognosis validation passed.\n"
)

print(
  as.data.frame(dynamic_comparison),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Validate clinical treatment benefit
# ----------------------------------------------------------

colon_five_year <- colon_benefit |>
  filter(
    Treatment == "Combined treatment",
    Years == 5
  )

approximately_equal(
  colon_five_year$GainMonths[
    colon_five_year$Endpoint ==
      "Overall survival"
  ],
  
  3.66215980
)

approximately_equal(
  colon_five_year$GainMonths[
    colon_five_year$Endpoint ==
      "Disease-free survival"
  ],
  
  7.53710198
)

stopifnot(
  max(
    colon_validation$MaximumAbsoluteError
  ) < 1e-8
)

colon_five_year_absolute <-
  colon_absolute |>
  filter(
    Treatment == "Combined treatment",
    Years == 5
  )

approximately_equal(
  colon_five_year_absolute$GainPP[
    colon_five_year_absolute$Endpoint ==
      "Overall survival"
  ],
  
  10.8346157
)

approximately_equal(
  colon_five_year_absolute$GainPP[
    colon_five_year_absolute$Endpoint ==
      "Disease-free survival"
  ],
  
  16.7486833
)

cat(
  "\nClinical treatment benefit validation passed.\n"
)

# ----------------------------------------------------------
# 7. Derive restricted clinical state occupancy
# ----------------------------------------------------------

# The difference between overall and disease-free
# restricted mean survival estimates represents
# estimated time alive following recurrence,
# subject to compatible endpoint and censoring
# assumptions.

colon_states <- colon_rmst |>
  filter(Supported) |>
  dplyr::select(
    Endpoint,
    Treatment,
    Years,
    RMSTMonths
  ) |>
  pivot_wider(
    names_from = Endpoint,
    values_from = RMSTMonths
  ) |>
  filter(
    !is.na(`Overall survival`),
    
    !is.na(`Disease-free survival`)
  ) |>
  transmute(
    Treatment,
    
    Years,
    
    HorizonMonths = Years * 12,
    
    AliveDiseaseFree =
      `Disease-free survival`,
    
    AliveFollowingRecurrence =
      `Overall survival` -
      `Disease-free survival`,
    
    TimeAfterDeath =
      HorizonMonths -
      `Overall survival`
  )

stopifnot(
  all(
    colon_states$AliveDiseaseFree >=
      -1e-8
  ),
  
  all(
    colon_states$AliveFollowingRecurrence >=
      -1e-8
  ),
  
  all(
    colon_states$TimeAfterDeath >=
      -1e-8
  )
)

state_identity_error <- max(
  abs(
    colon_states$AliveDiseaseFree +
      colon_states$AliveFollowingRecurrence +
      colon_states$TimeAfterDeath -
      colon_states$HorizonMonths
  )
)

stopifnot(
  state_identity_error < 1e-8
)

cat(
  "\nFive-year clinical state estimates:\n"
)

print(
  colon_states |>
    filter(Years == 5) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 8. Validate immortal time bias
# ----------------------------------------------------------

approximately_equal(
  heart_audit$TotalPersonDays,
  31954
)

approximately_equal(
  heart_audit$MisclassifiedDays,
  2668.5
)

approximately_equal(
  heart_audit$CorrectWaitingDays,
  5955.5
)

approximately_equal(
  heart_audit$CorrectTransplantDays,
  25998.5
)

approximately_equal(
  heart_cox$HazardRatio[
    heart_cox$Model ==
      "Naive adjusted"
  ],
  
  0.1818649
)

approximately_equal(
  heart_cox$HazardRatio[
    heart_cox$Model ==
      "Time-dependent adjusted"
  ],
  
  0.9898016
)

stopifnot(
  sum(heart_risk_sets$Deaths) == 75,
  
  sum(
    heart_risk_sets$Deaths[
      heart_risk_sets$MisclassifiedAtRisk > 0
    ]
  ) == 64,
  
  max(
    heart_risk_sets$MisclassifiedAtRisk
  ) == 69
)

cat(
  "\nImmortal time bias validation passed.\n"
)

# ----------------------------------------------------------
# 9. Construct exact person-time sensitivity experiment
# ----------------------------------------------------------

waiting_days <-
  heart_audit$CorrectWaitingDays

transplant_days <-
  heart_audit$CorrectTransplantDays

immortal_days <-
  heart_audit$MisclassifiedDays

waiting_deaths <- 30

transplant_deaths <- 45

correct_rate_ratio <-
  (transplant_deaths / transplant_days) /
  (waiting_deaths / waiting_days)

heart_sensitivity <- tibble(
  FractionMisclassified =
    seq(0, 1, length.out = 201)
) |>
  mutate(
    MisclassifiedDays =
      FractionMisclassified *
      immortal_days,
    
    WaitingDays =
      waiting_days -
      MisclassifiedDays,
    
    TransplantDays =
      transplant_days +
      MisclassifiedDays,
    
    WaitingDeaths =
      waiting_deaths,
    
    TransplantDeaths =
      transplant_deaths,
    
    WaitingMortalityRate =
      100 * WaitingDeaths *
      365.25 / WaitingDays,
    
    TransplantMortalityRate =
      100 * TransplantDeaths *
      365.25 / TransplantDays,
    
    RateRatio =
      TransplantMortalityRate /
      WaitingMortalityRate,
    
    ApparentRateReduction =
      100 * (1 - RateRatio),
    
    DistortionFactor =
      (1 - MisclassifiedDays /
         waiting_days) /
      (1 + MisclassifiedDays /
         transplant_days),
    
    TheoreticalRateRatio =
      correct_rate_ratio *
      DistortionFactor,
    
    ExaggerationPP =
      100 * (
        correct_rate_ratio -
          RateRatio
      )
  )

rate_identity_error <- max(
  abs(
    heart_sensitivity$RateRatio -
      heart_sensitivity$TheoreticalRateRatio
  )
)

stopifnot(
  rate_identity_error < 1e-12,
  
  all(
    diff(heart_sensitivity$RateRatio) <= 0
  ),
  
  all(
    abs(
      heart_sensitivity$WaitingDays +
        heart_sensitivity$TransplantDays -
        heart_audit$TotalPersonDays
    ) < 1e-8
  )
)

approximately_equal(
  first(heart_sensitivity$RateRatio),
  
  heart_rates$RateRatio[
    heart_rates$Method ==
      "Time-dependent classification"
  ]
)

approximately_equal(
  last(heart_sensitivity$RateRatio),
  
  heart_rates$RateRatio[
    heart_rates$Method ==
      "Retrospective classification"
  ]
)

cat(
  "\nPerson-time sensitivity experiment:\n"
)

print(
  heart_sensitivity |>
    slice(1, 101, 201) |>
    dplyr::select(
      MisclassifiedDays,
      WaitingMortalityRate,
      TransplantMortalityRate,
      RateRatio,
      ApparentRateReduction,
      ExaggerationPP
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Consolidate publication files
# ----------------------------------------------------------

copied <- file.copy(
  from = publication_files,
  
  to = publication_dir,
  
  overwrite = TRUE
)

stopifnot(all(copied))

write.csv(
  colon_states,
  
  file.path(
    publication_dir,
    "colon-clinical-states.csv"
  ),
  
  row.names = FALSE
)

write.csv(
  heart_sensitivity,
  
  file.path(
    publication_dir,
    "heart-immortal-time-sensitivity.csv"
  ),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 11. Publication validation report
# ----------------------------------------------------------

validation_report <- tibble(
  Validation = c(
    "Conditional survival",
    "Competing risk probability identity",
    "Dynamic prediction performance",
    "Trajectory uncertainty",
    "Clinical treatment benefit",
    "Restricted survival integration",
    "Clinical state occupancy identity",
    "Immortal person-time",
    "Cox treatment comparisons",
    "Risk-set classification",
    "Mortality rate distortion identity"
  ),
  
  Passed = TRUE
)

write.csv(
  validation_report,
  
  file.path(
    publication_dir,
    "publication-validation.csv"
  ),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 12. Reproducibility manifest
# ----------------------------------------------------------

expected_files <- c(
  basename(publication_files),
  
  "colon-clinical-states.csv",
  
  "heart-immortal-time-sensitivity.csv",
  
  "publication-validation.csv"
)

final_files <- file.path(
  publication_dir,
  expected_files
)

stopifnot(
  all(file.exists(final_files))
)

manifest <- bind_rows(
  lapply(
    final_files,
    
    function(path) {
      
      d <- read.csv(path)
      
      filename <- basename(path)
      
      section <- case_when(
        startsWith(filename, "lung-") ~
          "Conditional survival",
        
        startsWith(filename, "pbc-") ~
          "Competing risks",
        
        startsWith(filename, "dynamic-") ~
          "Dynamic clinical prognosis",
        
        startsWith(filename, "colon-") ~
          "Clinical treatment benefit",
        
        startsWith(filename, "heart-") ~
          "Immortal time bias",
        
        TRUE ~ "Publication validation"
      )
      
      tibble(
        File = filename,
        
        Section = section,
        
        Rows = nrow(d),
        
        Columns = ncol(d),
        
        Bytes = file.info(path)$size,
        
        MD5 = unname(
          tools::md5sum(path)
        ),
        
        Origin = ifelse(
          filename %in%
            basename(publication_files),
          
          "Analysis output",
          
          "Publication derivation"
        )
      )
    }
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

# Check for unexpected files without deleting them.

unexpected_files <- setdiff(
  list.files(
    publication_dir,
    pattern = "\\.csv$"
  ),
  
  c(
    expected_files,
    "publication-manifest.csv"
  )
)

if (length(unexpected_files) > 0) {
  
  warning(
    paste(
      "Unexpected publication files:",
      
      paste(
        unexpected_files,
        collapse = ", "
      )
    )
  )
}

# ----------------------------------------------------------
# 13. Final publication summary
# ----------------------------------------------------------

cat(
  "\nPublication inventory:\n"
)

print(
  manifest |>
    group_by(Section) |>
    summarise(
      Files = n(),
      
      Rows = sum(Rows),
      
      SizeKB = round(
        sum(Bytes) / 1024,
        2
      ),
      
      .groups = "drop"
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

cat(
  "\nValidation report:\n"
)

print(
  as.data.frame(validation_report),
  row.names = FALSE
)

cat(
  "\nOriginal research CSVs:",
  length(all_files),
  "\n"
)

cat(
  "Copied research CSVs:",
  length(publication_files),
  "\n"
)

cat(
  "Derived publication datasets: 2\n"
)

cat(
  "Publication CSVs including manifest:",
  nrow(manifest) + 1,
  "\n"
)

cat(
  "Publication data size (KB):",
  round(sum(manifest$Bytes) / 1024, 2),
  "\n"
)

cat(
  "\nPublication data preparation completed.\n"
)