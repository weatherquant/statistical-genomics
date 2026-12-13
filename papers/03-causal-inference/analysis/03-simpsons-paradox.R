library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2031)

output_dir <- "outputs/causal-inference"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Structural recovery probabilities
# ----------------------------------------------------------

tau <- 0.10

mild_control <- 0.80
severe_control <- 0.30

mild_treatment <- mild_control + tau
severe_treatment <- severe_control + tau

baseline_gap <- mild_control - severe_control

# ----------------------------------------------------------
# 2. Analytical composition surface
# ----------------------------------------------------------

composition <- expand.grid(
  TreatmentMild = seq(0, 1, by = 0.01),
  ControlMild = seq(0, 1, by = 0.01)
) |>
  as_tibble() |>
  mutate(
    
    TreatmentRecovery =
      TreatmentMild * mild_treatment +
      (1 - TreatmentMild) * severe_treatment,
    
    ControlRecovery =
      ControlMild * mild_control +
      (1 - ControlMild) * severe_control,
    
    ObservedEffect =
      TreatmentRecovery - ControlRecovery,
    
    CompositionBias =
      baseline_gap *
      (TreatmentMild - ControlMild),
    
    PredictedEffect =
      tau + CompositionBias,
    
    Reversal = ObservedEffect < -1e-12
  )

stopifnot(
  max(
    abs(
      composition$ObservedEffect -
        composition$PredictedEffect
    )
  ) < 1e-12
)

reversal_area <- 0.5 *
  max(0, 1 - tau / baseline_gap)^2

cat("\nAnalytical reversal area:",
    reversal_area, "\n")

cat("Grid reversal proportion:",
    mean(composition$Reversal), "\n")

# ----------------------------------------------------------
# 3. Population composition scenarios
# ----------------------------------------------------------

scenarios <- tibble(
  
  Scenario = c(
    "Balanced",
    "Mild imbalance",
    "Reversal boundary",
    "Moderate reversal",
    "Strong reversal",
    "Opposite imbalance"
  ),
  
  TreatmentMild = c(
    0.50, 0.45, 0.40,
    0.30, 0.20, 0.80
  ),
  
  ControlMild = c(
    0.50, 0.55, 0.60,
    0.70, 0.80, 0.20
  )
) |>
  mutate(
    
    TrueEffect = tau,
    
    CompositionBias =
      baseline_gap *
      (TreatmentMild - ControlMild),
    
    ExpectedObservedEffect =
      tau + CompositionBias
  )

print(as.data.frame(scenarios),
      row.names = FALSE)

# ----------------------------------------------------------
# 4. Simulate observational populations
# ----------------------------------------------------------

n_group <- 5000
B <- 200

simulate_once <- function(
    scenario,
    iteration
) {
  
  # Fix treatment group sizes.
  treatment <- rep(
    c(0, 1),
    each = n_group
  )
  
  mild_probability <- ifelse(
    treatment == 1,
    scenario$TreatmentMild,
    scenario$ControlMild
  )
  
  mild <- rbinom(
    length(treatment),
    size = 1,
    prob = mild_probability
  )
  
  recovery_probability <-
    severe_control +
    baseline_gap * mild +
    tau * treatment
  
  recovery <- rbinom(
    length(treatment),
    size = 1,
    prob = recovery_probability
  )
  
  data <- tibble(
    T = treatment,
    Mild = mild,
    Y = recovery
  )
  
  # Observed marginal association.
  observed <-
    mean(data$Y[data$T == 1]) -
    mean(data$Y[data$T == 0])
  
  # Estimate recovery within each stratum.
  cells <- data |>
    group_by(T, Mild) |>
    summarise(
      Recovery = mean(Y),
      Count = n(),
      .groups = "drop"
    )
  
  stopifnot(nrow(cells) == 4)
  
  mu1_mild <- cells$Recovery[
    cells$T == 1 & cells$Mild == 1
  ]
  
  mu0_mild <- cells$Recovery[
    cells$T == 0 & cells$Mild == 1
  ]
  
  mu1_severe <- cells$Recovery[
    cells$T == 1 & cells$Mild == 0
  ]
  
  mu0_severe <- cells$Recovery[
    cells$T == 0 & cells$Mild == 0
  ]
  
  effect_mild <- mu1_mild - mu0_mild
  
  effect_severe <-
    mu1_severe - mu0_severe
  
  # Standardise to the pooled population.
  target_mild <- mean(data$Mild)
  
  standardised <-
    target_mild * effect_mild +
    (1 - target_mild) * effect_severe
  
  # Exact empirical decomposition.
  w1 <- mean(data$Mild[data$T == 1])
  w0 <- mean(data$Mild[data$T == 0])
  
  within_effect <-
    w1 * effect_mild +
    (1 - w1) * effect_severe
  
  composition_effect <-
    (w1 - w0) *
    (mu0_mild - mu0_severe)
  
  decomposition_error <-
    observed -
    within_effect -
    composition_effect
  
  tibble(
    
    Scenario = scenario$Scenario,
    
    Iteration = iteration,
    
    TrueEffect = tau,
    
    ObservedEffect = observed,
    
    StandardisedEffect = standardised,
    
    MildEffect = effect_mild,
    
    SevereEffect = effect_severe,
    
    WithinEffect = within_effect,
    
    CompositionEffect = composition_effect,
    
    DecompositionError = decomposition_error,
    
    ObservedReversal = observed < 0,
    
    StandardisedReversal = standardised < 0
  )
}

# ----------------------------------------------------------
# 5. Monte Carlo experiment
# ----------------------------------------------------------

results_list <- vector(
  "list",
  nrow(scenarios) * B
)

counter <- 0

for (i in seq_len(nrow(scenarios))) {
  
  scenario <- scenarios[i, ]
  
  cat("\nRunning:",
      scenario$Scenario, "\n")
  
  for (iteration in seq_len(B)) {
    
    counter <- counter + 1
    
    results_list[[counter]] <-
      simulate_once(
        scenario,
        iteration
      )
  }
  
  cat("Completed", B, "simulations\n")
}

results <- bind_rows(results_list)

stopifnot(
  nrow(results) == nrow(scenarios) * B,
  
  max(
    abs(results$DecompositionError)
  ) < 1e-12
)

# ----------------------------------------------------------
# 6. Statistical performance
# ----------------------------------------------------------

performance <- results |>
  group_by(Scenario) |>
  summarise(
    
    Simulations = n(),
    
    MeanObservedEffect =
      mean(ObservedEffect),
    
    MeanStandardisedEffect =
      mean(StandardisedEffect),
    
    MeanMildEffect =
      mean(MildEffect),
    
    MeanSevereEffect =
      mean(SevereEffect),
    
    MeanCompositionEffect =
      mean(CompositionEffect),
    
    ObservedRMSE =
      sqrt(mean((ObservedEffect - tau)^2)),
    
    StandardisedRMSE =
      sqrt(mean((StandardisedEffect - tau)^2)),
    
    ObservedReversalRate =
      mean(ObservedReversal),
    
    StandardisedReversalRate =
      mean(StandardisedReversal),
    
    MaximumDecompositionError =
      max(abs(DecompositionError)),
    
    .groups = "drop"
  ) |>
  left_join(
    scenarios,
    by = "Scenario"
  ) |>
  mutate(
    
    AnalyticalError =
      MeanObservedEffect -
      ExpectedObservedEffect
  )

cat("\nSimulation performance:\n")

print(
  as.data.frame(performance),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Reversal area sensitivity
# ----------------------------------------------------------

area_sensitivity <- expand.grid(
  
  TreatmentEffect = seq(
    0.01, 0.20, by = 0.01
  ),
  
  BaselineGap = seq(
    0.10, 0.70, by = 0.01
  )
  
) |>
  as_tibble() |>
  mutate(
    
    ReversalArea =
      0.5 * pmax(
        0,
        1 - TreatmentEffect / BaselineGap
      )^2
  )

# ----------------------------------------------------------
# 8. Research visualisations
# ----------------------------------------------------------

p1 <- ggplot(
  composition,
  aes(
    TreatmentMild,
    ControlMild,
    fill = ObservedEffect
  )
) +
  geom_raster() +
  geom_contour(
    aes(
      x = TreatmentMild,
      y = ControlMild,
      z = ObservedEffect
    ),
    inherit.aes = FALSE,
    breaks = 0,
    colour = "black",
    linewidth = 0.7
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +
  scale_fill_gradient2(
    low = "#D97706",
    mid = "white",
    high = "#0D9488",
    midpoint = 0,
    labels = scales::label_percent()
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_equal() +
  labs(
    title = "The reversal boundary",
    x = "Mild cases in treatment group",
    y = "Mild cases in control group",
    fill = "Observed effect"
  ) +
  theme_research()

plot_data <- results |>
  dplyr::select(
    Scenario,
    ObservedEffect,
    StandardisedEffect
  ) |>
  pivot_longer(
    cols = c(
      ObservedEffect,
      StandardisedEffect
    ),
    names_to = "Method",
    values_to = "Estimate"
  ) |>
  mutate(
    
    Scenario = factor(
      Scenario,
      levels = scenarios$Scenario
    ),
    
    Method = recode(
      Method,
      ObservedEffect = "Unadjusted",
      StandardisedEffect = "Standardised"
    )
  )

p2 <- ggplot(
  plot_data,
  aes(
    Scenario,
    Estimate,
    fill = Method
  )
) +
  geom_hline(
    yintercept = tau,
    colour = "#164E63",
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = 0,
    colour = "#64748B"
  ) +
  geom_boxplot(
    outlier.alpha = 0.2
  ) +
  scale_fill_manual(
    values = c(
      Unadjusted = "#D97706",
      Standardised = "#0D9488"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_flip() +
  labs(
    title = "Recovering the treatment effect",
    x = NULL,
    y = "Estimated recovery difference",
    fill = NULL
  ) +
  theme_research()

p3 <- ggplot(
  performance,
  aes(
    ExpectedObservedEffect,
    MeanObservedEffect
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  geom_point(
    colour = "#164E63",
    size = 3
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_equal() +
  labs(
    title = "Analytical verification",
    x = "Predicted observational effect",
    y = "Mean simulated effect"
  ) +
  theme_research()

p4 <- ggplot(
  area_sensitivity,
  aes(
    TreatmentEffect,
    BaselineGap,
    fill = ReversalArea
  )
) +
  geom_raster() +
  scale_fill_gradient(
    low = "white",
    high = "#D97706",
    labels = scales::label_percent()
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Susceptibility to effect reversal",
    x = "True treatment benefit",
    y = "Baseline recovery gap",
    fill = "Reversal area"
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Simpson's paradox and population composition",
    subtitle = paste(
      B,
      "simulations per scenario"
    )
  )

print(figure)

# ----------------------------------------------------------
# 9. Export results
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "03-simpsons-paradox.png"
  ),
  figure,
  width = 14,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "03-simpsons-paradox.pdf"
  ),
  figure,
  width = 14,
  height = 10
)

exports <- list(
  
  "simpson-composition.csv" =
    composition,
  
  "simpson-scenarios.csv" =
    scenarios,
  
  "simpson-simulations.csv" =
    results,
  
  "simpson-performance.csv" =
    performance,
  
  "simpson-area-sensitivity.csv" =
    area_sensitivity
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat("\nSimpson's paradox analysis completed.\n")