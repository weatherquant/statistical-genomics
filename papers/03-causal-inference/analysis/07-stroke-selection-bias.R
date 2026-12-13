library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2034)

output_dir <- "outputs/causal-inference/stroke"

# ----------------------------------------------------------
# 1. Load the clinical analysis population
# ----------------------------------------------------------

stroke <- readRDS(
  "data/processed/stroke/clinical-analysis.rds"
) |>
  filter(
    !is.na(DeathDependency6m)
  ) |>
  mutate(
    Y = DeathDependency6m,
    
    AgeScaled = (AGE - 70) / 10,
    
    BPScaled = (RSBP - 160) / 20,
    
    DelayScaled = (RDELAY - 19) / 10,
    
    Sex = factor(SEX),
    
    StrokeType = factor(STYPE)
  )

stopifnot(
  nrow(stroke) == 19285,
  all(stroke$Y %in% c(0, 1)),
  all(stroke$T %in% c(0, 1))
)

# ----------------------------------------------------------
# 2. Full-trial reference
# ----------------------------------------------------------

reference <- stroke |>
  group_by(T) |>
  summarise(
    Patients = n(),
    Risk = mean(Y),
    .groups = "drop"
  )

benchmark <-
  reference$Risk[reference$T == 1] -
  reference$Risk[reference$T == 0]

cat("\nFull-trial reference risk difference:\n")
print(benchmark)

# ----------------------------------------------------------
# 3. Construct a baseline clinical selection index
# ----------------------------------------------------------

# This index controls our artificial selection process.
# It is not a validated medical risk score.

stroke <- stroke |>
  mutate(
    SelectionIndex =
      0.45 * AgeScaled +
      0.85 * (Consciousness == "Drowsy") +
      1.60 * (Consciousness == "Unconscious") +
      0.15 * PositiveDeficits +
      0.15 * UnassessableDeficits +
      0.30 * (AtrialFibrillation == "Y"),
    
    SelectionIndex = as.numeric(
      scale(SelectionIndex)
    )
  )

stopifnot(
  all(is.finite(stroke$SelectionIndex))
)

# ----------------------------------------------------------
# 4. Selection scenarios
# ----------------------------------------------------------

scenarios <- tibble(
  Scenario = c(
    "Random selection",
    "Mild imbalance",
    "Moderate imbalance",
    "Strong imbalance",
    "Severe imbalance"
  ),
  
  Strength = c(
    0, 0.25, 0.5, 1, 2
  )
)

B <- 200

# ----------------------------------------------------------
# 5. Clinical outcome model
# ----------------------------------------------------------

outcome_formula <- Y ~
  AgeScaled +
  I(AgeScaled^2) +
  Consciousness +
  Sex +
  BPScaled +
  I(BPScaled^2) +
  DelayScaled +
  AtrialFibrillation +
  PositiveDeficits +
  UnassessableDeficits +
  Heparin

model_variables <- all.vars(
  outcome_formula
)

stopifnot(
  all(
    complete.cases(
      stroke[, model_variables]
    )
  )
)

# ----------------------------------------------------------
# 6. Estimate risk within each original trial arm
# ----------------------------------------------------------

estimate_arm <- function(
    full_arm,
    selected_arm
) {
  
  stopifnot(
    nrow(selected_arm) > 0
  )
  
  # Clinical outcome prediction
  model <- glm(
    outcome_formula,
    data = selected_arm,
    family = binomial()
  )
  
  stopifnot(model$converged)
  
  prediction_full <- predict(
    model,
    newdata = full_arm,
    type = "response"
  )
  
  prediction_selected <- predict(
    model,
    newdata = selected_arm,
    type = "response"
  )
  
  # Known artificial selection probabilities
  weights <- 1 / selected_arm$SelectionProbability
  
  clipped_weights <- 1 / pmax(
    selected_arm$SelectionProbability,
    0.05
  )
  
  # Original trial-arm population size
  N <- nrow(full_arm)
  
  outcome_regression <- mean(
    prediction_full
  )
  
  ipw <- sum(
    weights * selected_arm$Y
  ) / sum(weights)
  
  aipw <- outcome_regression +
    sum(
      weights *
        (selected_arm$Y - prediction_selected)
    ) / N
  
  clipped_aipw <- outcome_regression +
    sum(
      clipped_weights *
        (selected_arm$Y - prediction_selected)
    ) / N
  
  estimates <- c(
    "Unadjusted" = mean(selected_arm$Y),
    
    "Outcome regression" =
      outcome_regression,
    
    "IPW" = ipw,
    
    "AIPW" = aipw,
    
    "Clipped AIPW" = clipped_aipw
  )
  
  stopifnot(
    all(is.finite(estimates))
  )
  
  list(
    Estimates = estimates,
    
    EffectiveSize =
      sum(weights)^2 / sum(weights^2),
    
    MaximumWeight = max(weights)
  )
}

# ----------------------------------------------------------
# 7. Run a single constructed clinical experiment
# ----------------------------------------------------------

run_experiment <- function(
    data,
    strength,
    scenario,
    iteration
) {
  
  full_data <- data |>
    mutate(
      SelectionProbability = plogis(
        0.4 +
          strength *
          (2 * T - 1) *
          SelectionIndex
      ),
      
      Selected = rbinom(
        n(),
        size = 1,
        prob = SelectionProbability
      ) == 1
    )
  
  selected <- full_data |>
    filter(Selected)
  
  full1 <- full_data |>
    filter(T == 1)
  
  full0 <- full_data |>
    filter(T == 0)
  
  selected1 <- selected |>
    filter(T == 1)
  
  selected0 <- selected |>
    filter(T == 0)
  
  arm1 <- estimate_arm(
    full1,
    selected1
  )
  
  arm0 <- estimate_arm(
    full0,
    selected0
  )
  
  effects <-
    arm1$Estimates -
    arm0$Estimates
  
  estimates <- tibble(
    Scenario = scenario,
    Strength = strength,
    Iteration = iteration,
    
    Method = names(effects),
    
    Estimate = as.numeric(effects),
    
    Benchmark = benchmark,
    
    Error = Estimate - Benchmark,
    
    DirectionReversed =
      Estimate * Benchmark < 0
  )
  
  diagnostics <- tibble(
    Scenario = scenario,
    Strength = strength,
    Iteration = iteration,
    
    Patients = nrow(selected),
    
    AspirinPatients = nrow(selected1),
    
    ControlPatients = nrow(selected0),
    
    AgeDifference =
      mean(selected1$AGE) -
      mean(selected0$AGE),
    
    SevereDifference =
      mean(
        selected1$Consciousness != "Fully alert"
      ) -
      mean(
        selected0$Consciousness != "Fully alert"
      ),
    
    SelectionIndexDifference =
      mean(selected1$SelectionIndex) -
      mean(selected0$SelectionIndex),
    
    EffectiveAspirinSize =
      arm1$EffectiveSize,
    
    EffectiveControlSize =
      arm0$EffectiveSize,
    
    MaximumWeight = max(
      arm1$MaximumWeight,
      arm0$MaximumWeight
    )
  )
  
  list(
    Estimates = estimates,
    Diagnostics = diagnostics
  )
}

# ----------------------------------------------------------
# 8. Monte Carlo experiments
# ----------------------------------------------------------

start_time <- Sys.time()

all_estimates <- list()
all_diagnostics <- list()

counter <- 0

checkpoint_file <- file.path(
  output_dir,
  "stroke-selection-checkpoint.rds"
)

for (s in seq_len(nrow(scenarios))) {
  
  cat(
    "\nRunning:",
    scenarios$Scenario[s],
    "\n"
  )
  
  for (b in seq_len(B)) {
    
    counter <- counter + 1
    
    experiment <- run_experiment(
      data = stroke,
      
      strength = scenarios$Strength[s],
      
      scenario = scenarios$Scenario[s],
      
      iteration = b
    )
    
    all_estimates[[counter]] <-
      experiment$Estimates
    
    all_diagnostics[[counter]] <-
      experiment$Diagnostics
    
    if (b %% 50 == 0) {
      
      saveRDS(
        list(
          Estimates = bind_rows(all_estimates),
          Diagnostics = bind_rows(all_diagnostics),
          Scenario = scenarios$Scenario[s],
          Iteration = b,
          Counter = counter,
          RandomSeed = .Random.seed
        ),
        checkpoint_file
      )
      
      cat(
        "Completed",
        b,
        "of",
        B,
        "- checkpoint saved\n"
      )
    }
  }
}

results <- bind_rows(all_estimates)

diagnostics <- bind_rows(all_diagnostics)

stopifnot(
  nrow(results) == 5 * B * 5,
  nrow(diagnostics) == 5 * B
)

# ----------------------------------------------------------
# 9. Evaluate recovery of the clinical benchmark
# ----------------------------------------------------------

performance <- results |>
  group_by(
    Scenario,
    Strength,
    Method
  ) |>
  summarise(
    Experiments = n(),
    
    MeanEstimate = mean(Estimate),
    
    MedianEstimate = median(Estimate),
    
    Benchmark = first(Benchmark),
    
    MeanError = mean(Error),
    
    EmpiricalSD = sd(Estimate),
    
    MAE = mean(abs(Error)),
    
    RMSE = sqrt(mean(Error^2)),
    
    P05 = quantile(Estimate, 0.05),
    
    P95 = quantile(Estimate, 0.95),
    
    DirectionReversalRate =
      mean(DirectionReversed),
    
    .groups = "drop"
  )

diagnostic_summary <- diagnostics |>
  group_by(
    Scenario,
    Strength
  ) |>
  summarise(
    MeanPatients = mean(Patients),
    
    MeanAgeDifference =
      mean(AgeDifference),
    
    MeanSevereDifference =
      mean(SevereDifference),
    
    MeanEffectiveAspirinSize =
      mean(EffectiveAspirinSize),
    
    MeanEffectiveControlSize =
      mean(EffectiveControlSize),
    
    MedianMaximumWeight =
      median(MaximumWeight),
    
    .groups = "drop"
  )

cat("\nRecovery of the clinical benchmark:\n")

print(
  performance |>
    dplyr::select(
      Scenario,
      Method,
      MeanEstimate,
      MeanError,
      RMSE,
      DirectionReversalRate
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

cat("\nClinical selection diagnostics:\n")

print(
  as.data.frame(diagnostic_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Research graphics
# ----------------------------------------------------------

method_colours <- c(
  "Unadjusted" = "#933B52",
  "Outcome regression" = "#164E63",
  "IPW" = "#D97706",
  "AIPW" = "#0D9488",
  "Clipped AIPW" = "#64748B"
)

p1 <- ggplot(
  performance,
  aes(
    Strength,
    100 * MeanEstimate,
    colour = Method
  )
) +
  geom_hline(
    yintercept = 100 * benchmark,
    linetype = "dashed",
    colour = "#164E63"
  ) +
  geom_hline(
    yintercept = 0,
    colour = "#64748B",
    linewidth = 0.4
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Can statistical adjustment recover the trial?",
    subtitle = "Dashed line: original randomised estimate",
    x = "Strength of patient selection",
    y = "Risk difference (percentage points)",
    colour = NULL
  ) +
  theme_research()

p2 <- ggplot(
  performance,
  aes(
    Strength,
    100 * RMSE,
    colour = Method
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Error relative to the clinical benchmark",
    x = "Strength of patient selection",
    y = "RMSE (percentage points)",
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  diagnostic_summary,
  aes(
    Strength,
    MeanAgeDifference
  )
) +
  geom_line(
    colour = "#164E63",
    linewidth = 1
  ) +
  geom_point(
    colour = "#164E63",
    size = 3
  ) +
  labs(
    title = "Induced differences in patient age",
    x = "Strength of patient selection",
    y = "Age difference (years)"
  ) +
  theme_research()

p4 <- ggplot(
  performance,
  aes(
    Strength,
    DirectionReversalRate,
    colour = Method
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_colour_manual(
    values = method_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "How often does the apparent effect reverse?",
    x = "Strength of patient selection",
    y = "Experiments reversing the benchmark",
    colour = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_layout(
    guides = "collect"
  ) +
  plot_annotation(
    title = "Recovering clinical evidence from biased populations",
    subtitle = "International Stroke Trial"
  )

figure <- figure &
  theme(
    legend.position = "bottom"
  )

print(figure)

# ----------------------------------------------------------
# 11. Export results
# ----------------------------------------------------------

exports <- list(
  "stroke-selection-scenarios.csv" =
    scenarios,
  
  "stroke-selection-estimates.csv" =
    results,
  
  "stroke-selection-performance.csv" =
    performance,
  
  "stroke-selection-diagnostics.csv" =
    diagnostics,
  
  "stroke-selection-summary.csv" =
    diagnostic_summary
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

ggsave(
  file.path(
    output_dir,
    "07-stroke-selection-bias.png"
  ),
  figure,
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "07-stroke-selection-bias.pdf"
  ),
  figure,
  width = 15,
  height = 11
)

cat("\nTotal runtime:\n")

print(
  Sys.time() - start_time
)

cat("\nClinical selection experiments completed.\n")