library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2032)

output_dir <- "outputs/causal-inference"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Simulation settings
# ----------------------------------------------------------

n <- 5000
B <- 200
tau <- 0.5

scenarios <- tibble(
  Scenario = c(
    "Both models correct",
    "Outcome model incorrect",
    "Treatment model incorrect",
    "Both models incorrect",
    "Poor overlap",
    "Unmeasured confounding"
  ),
  CorrectOutcome = c(
    TRUE, FALSE, TRUE,
    FALSE, TRUE, TRUE
  ),
  CorrectTreatment = c(
    TRUE, TRUE, FALSE,
    FALSE, TRUE, TRUE
  ),
  TreatmentStrength = c(
    0.7, 0.7, 0.7,
    0.7, 2.5, 0.7
  ),
  HiddenConfounding = c(
    0, 0, 0, 0, 0, 1
  )
)

# ----------------------------------------------------------
# 2. Generate observational populations
# ----------------------------------------------------------

generate_data <- function(n, scenario) {
  
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  
  # U is deliberately unobserved by the estimators.
  u <- rnorm(n)
  
  eta <-
    -0.2 +
    scenario$TreatmentStrength *
    (x1 + 0.5 * x2 + 0.5 * x1^2) +
    scenario$HiddenConfounding * u
  
  propensity <- plogis(eta)
  
  treatment <- rbinom(
    n,
    size = 1,
    prob = propensity
  )
  
  baseline <-
    0.5 +
    x1 +
    0.5 * x2 +
    0.8 * x1^2 +
    scenario$HiddenConfounding * u
  
  outcome <-
    baseline +
    tau * treatment +
    rnorm(n)
  
  data.frame(
    X1 = x1,
    X2 = x2,
    T = treatment,
    Y = outcome,
    TruePropensity = propensity
  )
}

# ----------------------------------------------------------
# 3. Estimate treatment effects
# ----------------------------------------------------------

estimate_effects <- function(data, scenario) {
  
  # Correct specification includes the nonlinear term.
  outcome_formula <- if (
    scenario$CorrectOutcome
  ) {
    Y ~ T + X1 + X2 + I(X1^2)
  } else {
    Y ~ T + X1 + X2
  }
  
  treatment_formula <- if (
    scenario$CorrectTreatment
  ) {
    T ~ X1 + X2 + I(X1^2)
  } else {
    T ~ X1 + X2
  }
  
  outcome_model <- lm(
    outcome_formula,
    data = data
  )
  
  treatment_model <- glm(
    treatment_formula,
    data = data,
    family = binomial()
  )
  
  stopifnot(treatment_model$converged)
  
  # Predict outcomes under both treatment choices.
  treated_data <- data
  treated_data$T <- 1
  
  control_data <- data
  control_data$T <- 0
  
  m1 <- predict(
    outcome_model,
    newdata = treated_data
  )
  
  m0 <- predict(
    outcome_model,
    newdata = control_data
  )
  
  raw_e <- predict(
    treatment_model,
    type = "response"
  )
  
  # Minimal numerical protection.
  e <- pmin(
    pmax(raw_e, 1e-6),
    1 - 1e-6
  )
  
  # Deliberate clipping for comparison.
  e_clip <- pmin(
    pmax(raw_e, 0.05),
    0.95
  )
  
  t <- data$T
  y <- data$Y
  
  unadjusted <-
    mean(y[t == 1]) -
    mean(y[t == 0])
  
  outcome_regression <- mean(m1 - m0)
  
  # Normalised inverse probability weighting.
  ipw <- function(p) {
    
    w1 <- t / p
    w0 <- (1 - t) / (1 - p)
    
    sum(w1 * y) / sum(w1) -
      sum(w0 * y) / sum(w0)
  }
  
  aipw <- function(p) {
    
    mean(
      m1 - m0 +
        t * (y - m1) / p -
        (1 - t) * (y - m0) /
        (1 - p)
    )
  }
  
  weights <-
    t / e +
    (1 - t) / (1 - e)
  
  ess <- function(w) {
    sum(w)^2 / sum(w^2)
  }
  
  ess_treated <- ess(
    weights[t == 1]
  )
  
  ess_control <- ess(
    weights[t == 0]
  )
  
  estimates <- tibble(
    Method = c(
      "Unadjusted",
      "Outcome regression",
      "IPW",
      "AIPW",
      "Clipped IPW",
      "Clipped AIPW"
    ),
    Estimate = c(
      unadjusted,
      outcome_regression,
      ipw(e),
      aipw(e),
      ipw(e_clip),
      aipw(e_clip)
    )
  )
  
  diagnostics <- tibble(
    MinimumPropensity = min(raw_e),
    MaximumPropensity = max(raw_e),
    
    ExtremePropensityRate = mean(
      raw_e < 0.05 |
        raw_e > 0.95
    ),
    
    MaximumWeight = max(weights),
    
    EffectiveTreatedSize =
      ess_treated,
    
    EffectiveControlSize =
      ess_control,
    
    TreatedSize = sum(t == 1),
    ControlSize = sum(t == 0),
    
    EffectiveTreatedFraction =
      ess_treated / sum(t == 1),
    
    EffectiveControlFraction =
      ess_control / sum(t == 0)
  )
  
  list(
    Estimates = estimates,
    Diagnostics = diagnostics
  )
}

# ----------------------------------------------------------
# 4. Monte Carlo experiments
# ----------------------------------------------------------

results_list <- vector(
  "list",
  nrow(scenarios) * B
)

diagnostics_list <- results_list

counter <- 0

start_time <- Sys.time()

for (i in seq_len(nrow(scenarios))) {
  
  scenario <- scenarios[i, ]
  
  cat(
    "\nRunning:",
    scenario$Scenario,
    "\n"
  )
  
  for (iteration in seq_len(B)) {
    
    counter <- counter + 1
    
    data <- generate_data(
      n,
      scenario
    )
    
    fit <- estimate_effects(
      data,
      scenario
    )
    
    results_list[[counter]] <-
      fit$Estimates |>
      mutate(
        Scenario = scenario$Scenario,
        Iteration = iteration,
        TrueEffect = tau,
        Error = Estimate - tau
      )
    
    diagnostics_list[[counter]] <-
      fit$Diagnostics |>
      mutate(
        Scenario = scenario$Scenario,
        Iteration = iteration
      )
    
    if (iteration %% 50 == 0) {
      cat(
        "Completed",
        iteration,
        "of", B, "\n"
      )
    }
  }
}

results <- bind_rows(results_list)

diagnostics <- bind_rows(
  diagnostics_list
)

stopifnot(
  nrow(results) ==
    nrow(scenarios) * B * 6,
  
  all(is.finite(results$Estimate))
)

# ----------------------------------------------------------
# 5. Evaluate estimator accuracy
# ----------------------------------------------------------

performance <- results |>
  group_by(Scenario, Method) |>
  summarise(
    
    Simulations = n(),
    
    MeanEstimate = mean(Estimate),
    
    Bias = mean(Error),
    
    EmpiricalSD = sd(Estimate),
    
    MAE = mean(abs(Error)),
    
    RMSE = sqrt(mean(Error^2)),
    
    MonteCarloSE =
      sd(Estimate) / sqrt(n()),
    
    WrongDirectionRate =
      mean(Estimate < 0),
    
    .groups = "drop"
  ) |>
  mutate(
    BiasLower =
      Bias - 1.96 * MonteCarloSE,
    
    BiasUpper =
      Bias + 1.96 * MonteCarloSE
  )

cat("\nEstimator performance:\n")

print(
  as.data.frame(performance),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Treatment overlap diagnostics
# ----------------------------------------------------------

overlap_summary <- diagnostics |>
  group_by(Scenario) |>
  summarise(
    
    MeanExtremePropensityRate =
      mean(ExtremePropensityRate),
    
    MedianMaximumWeight =
      median(MaximumWeight),
    
    MeanEffectiveTreatedFraction =
      mean(EffectiveTreatedFraction),
    
    MeanEffectiveControlFraction =
      mean(EffectiveControlFraction),
    
    .groups = "drop"
  )

cat("\nOverlap diagnostics:\n")

print(
  as.data.frame(overlap_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Illustrative propensity distributions
# ----------------------------------------------------------

set.seed(2033)

example_list <- lapply(
  c("Both models correct", "Poor overlap"),
  
  function(s) {
    
    scenario <- scenarios |>
      dplyr::filter(Scenario == s)
    
    data <- generate_data(
      5000,
      scenario
    )
    
    fit <- glm(
      T ~ X1 + X2 + I(X1^2),
      data = data,
      family = binomial()
    )
    
    tibble(
      Scenario = s,
      
      Treatment = ifelse(
        data$T == 1,
        "Treated",
        "Untreated"
      ),
      
      Propensity = predict(
        fit,
        type = "response"
      )
    )
  }
)

overlap_example <- bind_rows(
  example_list
)

# ----------------------------------------------------------
# 8. Research graphics
# ----------------------------------------------------------

method_colours <- c(
  "Unadjusted" = "#D97706",
  "Outcome regression" = "#164E63",
  "IPW" = "#64748B",
  "AIPW" = "#0D9488",
  "Clipped IPW" = "#933B52",
  "Clipped AIPW" = "#5B8C85"
)

plot_performance <- performance |>
  mutate(
    Scenario = factor(
      Scenario,
      levels = scenarios$Scenario
    )
  )

p1 <- ggplot(
  plot_performance,
  aes(
    Method,
    MeanEstimate,
    colour = Method
  )
) +
  geom_hline(
    yintercept = tau,
    linetype = "dashed",
    colour = "#164E63"
  ) +
  geom_point(size = 2.5) +
  geom_errorbar(
    aes(
      ymin = MeanEstimate -
        1.96 * MonteCarloSE,
      ymax = MeanEstimate +
        1.96 * MonteCarloSE
    ),
    width = 0.15
  ) +
  facet_wrap(
    ~ Scenario,
    ncol = 3
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  coord_flip() +
  labs(
    title = "Recovering the causal effect",
    subtitle = "Monte Carlo means and uncertainty",
    x = NULL,
    y = "Estimated treatment effect"
  ) +
  theme_research() +
  theme(legend.position = "none")

p2 <- ggplot(
  plot_performance,
  aes(
    Method,
    RMSE,
    fill = Method
  )
) +
  geom_col() +
  facet_wrap(
    ~ Scenario,
    ncol = 3
  ) +
  scale_fill_manual(
    values = method_colours
  ) +
  coord_flip() +
  labs(
    title = "Estimation accuracy",
    x = NULL,
    y = "Root mean squared error"
  ) +
  theme_research() +
  theme(legend.position = "none")

p3 <- ggplot(
  overlap_example,
  aes(
    Propensity,
    fill = Treatment,
    colour = Treatment
  )
) +
  geom_density(alpha = 0.20) +
  facet_wrap(~ Scenario) +
  scale_fill_manual(
    values = c(
      Treated = "#0D9488",
      Untreated = "#64748B"
    )
  ) +
  scale_colour_manual(
    values = c(
      Treated = "#0D9488",
      Untreated = "#64748B"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  labs(
    title = "Can we find comparable patients?",
    x = "Estimated treatment probability",
    y = "Density",
    fill = NULL,
    colour = NULL
  ) +
  theme_research()

figure <- (
  p1 / p2 / p3
) +
  plot_layout(
    heights = c(2, 2, 1)
  ) +
  plot_annotation(
    title = "Causal estimation under imperfect assumptions"
  )

print(figure)

# ----------------------------------------------------------
# 9. Export research results
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "04-causal-estimation.png"
  ),
  figure,
  width = 16,
  height = 17,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "04-causal-estimation.pdf"
  ),
  figure,
  width = 16,
  height = 17
)

exports <- list(
  
  "causal-scenarios.csv" =
    scenarios,
  
  "causal-estimates.csv" =
    results,
  
  "causal-performance.csv" =
    performance,
  
  "causal-diagnostics.csv" =
    diagnostics,
  
  "causal-overlap-summary.csv" =
    overlap_summary,
  
  "causal-overlap-example.csv" =
    overlap_example
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat("\nElapsed time:\n")

print(Sys.time() - start_time)

cat("\nCausal estimation analysis completed.\n")