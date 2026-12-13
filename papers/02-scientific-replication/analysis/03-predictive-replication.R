library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/replication"

results <- read.csv(
  file.path(output_dir, "bayesian-results.csv")
)

parameters <- read.csv(
  file.path(output_dir, "mixture-parameters.csv")
)

stopifnot(nrow(results) == 20000)

# ----------------------------------------------------------
# 1. Experimental assumptions
# ----------------------------------------------------------

se1 <- 0.25
se2 <- 0.25

alpha <- 0.05

critical_z <- qnorm(1 - alpha / 2)

critical_effect <- critical_z * se2

pi_hat <- parameters$Estimated[
  parameters$Parameter == "Signal proportion"
]

tau_hat <- parameters$Estimated[
  parameters$Parameter == "Signal standard deviation"
]

stopifnot(
  length(pi_hat) == 1,
  length(tau_hat) == 1,
  pi_hat > 0,
  pi_hat < 1,
  tau_hat > 0
)

# ----------------------------------------------------------
# 2. Analytical prediction functions
# ----------------------------------------------------------

plugin_probability <- function(
    estimate,
    discovery_direction,
    se2,
    alpha
) {
  
  pnorm(
    discovery_direction * estimate / se2 -
      qnorm(1 - alpha / 2)
  )
}

bayesian_probability <- function(
    x,
    se1,
    se2,
    pi_signal,
    tau,
    alpha
) {
  
  log_null <- log1p(-pi_signal) +
    dnorm(x, 0, se1, log = TRUE)
  
  log_signal <- log(pi_signal) +
    dnorm(
      x,
      0,
      sqrt(se1^2 + tau^2),
      log = TRUE
    )
  
  q_signal <- plogis(
    log_signal - log_null
  )
  
  posterior_mean <-
    tau^2 / (tau^2 + se1^2) * x
  
  posterior_variance <-
    tau^2 * se1^2 / (tau^2 + se1^2)
  
  predictive_sd <- sqrt(
    posterior_variance + se2^2
  )
  
  signal_replication <- pnorm(
    (
      sign(x) * posterior_mean -
        qnorm(1 - alpha / 2) * se2
    ) / predictive_sd
  )
  
  (1 - q_signal) * alpha / 2 +
    q_signal * signal_replication
}

# ----------------------------------------------------------
# 3. Generate predictions
#
# Replication observations are not used here.
# ----------------------------------------------------------

results <- results |>
  mutate(
    
    Naive = plugin_probability(
      DiscoveryEstimate,
      sign(DiscoveryEstimate),
      se2,
      alpha
    ),
    
    GaussianPlugin = plugin_probability(
      GaussianShrinkage,
      sign(DiscoveryEstimate),
      se2,
      alpha
    ),
    
    EBPlugin = plugin_probability(
      EmpiricalBayes,
      sign(DiscoveryEstimate),
      se2,
      alpha
    ),
    
    OraclePredictive = bayesian_probability(
      DiscoveryEstimate,
      se1,
      se2,
      0.10,
      0.50,
      alpha
    ),
    
    EBPredictive = bayesian_probability(
      DiscoveryEstimate,
      se1,
      se2,
      pi_hat,
      tau_hat,
      alpha
    )
  )

methods <- c(
  "Naive",
  "GaussianPlugin",
  "EBPlugin",
  "OraclePredictive",
  "EBPredictive"
)

stopifnot(
  all(
    vapply(
      results[methods],
      function(x) {
        all(is.finite(x) & x >= 0 & x <= 1)
      },
      logical(1)
    )
  )
)

# ----------------------------------------------------------
# 4. Verify the analytical predictive formula
#
# Compare the closed-form expression with numerical
# integration over the posterior distribution.
# ----------------------------------------------------------

verification_grid <- c(
  -1.5, -1.0, -0.6, -0.2,
  0.2,  0.6,  1.0,  1.5
)

numerical_probability <- function(x) {
  
  log_null <- log1p(-pi_hat) +
    dnorm(x, 0, se1, log = TRUE)
  
  log_signal <- log(pi_hat) +
    dnorm(
      x,
      0,
      sqrt(se1^2 + tau_hat^2),
      log = TRUE
    )
  
  q <- plogis(log_signal - log_null)
  
  m <- tau_hat^2 /
    (tau_hat^2 + se1^2) * x
  
  v <- tau_hat^2 * se1^2 /
    (tau_hat^2 + se1^2)
  
  integrand <- function(beta) {
    
    pnorm(
      sign(x) * beta / se2 - critical_z
    ) *
      dnorm(
        beta,
        mean = m,
        sd = sqrt(v)
      )
  }
  
  integral <- integrate(
    integrand,
    lower = -Inf,
    upper = Inf,
    rel.tol = 1e-10
  )$value
  
  (1 - q) * alpha / 2 +
    q * integral
}

formula_verification <- data.frame(
  DiscoveryEstimate = verification_grid,
  
  Analytical = bayesian_probability(
    verification_grid,
    se1,
    se2,
    pi_hat,
    tau_hat,
    alpha
  ),
  
  Numerical = vapply(
    verification_grid,
    numerical_probability,
    numeric(1)
  )
)

formula_verification$AbsoluteError <- abs(
  formula_verification$Analytical -
    formula_verification$Numerical
)

stopifnot(
  max(formula_verification$AbsoluteError) < 1e-7
)

print(formula_verification)

# ----------------------------------------------------------
# 5. Evaluate predictive accuracy
# ----------------------------------------------------------

evaluate_predictions <- function(
    data,
    subset_name
) {
  
  outcome <- as.numeric(data$Replicated)
  
  bind_rows(
    lapply(
      methods,
      function(method) {
        
        probability <- data[[method]]
        
        clipped <- pmin(
          pmax(probability, 1e-12),
          1 - 1e-12
        )
        
        data.frame(
          
          Subset = subset_name,
          
          Method = method,
          
          Hypotheses = nrow(data),
          
          ObservedRate = mean(outcome),
          
          MeanPredicted = mean(probability),
          
          CalibrationBias =
            mean(probability - outcome),
          
          BrierScore =
            mean((probability - outcome)^2),
          
          LogLoss = -mean(
            outcome * log(clipped) +
              (1 - outcome) * log1p(-clipped)
          )
        )
      }
    )
  )
}

accuracy <- bind_rows(
  
  evaluate_predictions(
    results,
    "All hypotheses"
  ),
  
  evaluate_predictions(
    dplyr::filter(
      results,
      NominalDiscovery
    ),
    "Nominal discoveries"
  ),
  
  evaluate_predictions(
    dplyr::filter(
      results,
      AdjustedDiscovery
    ),
    "BH discoveries"
  )
)

accuracy <- accuracy |>
  group_by(Subset) |>
  mutate(
    
    BrierImprovement =
      1 - BrierScore /
      BrierScore[Method == "Naive"],
    
    LogLossImprovement =
      1 - LogLoss /
      LogLoss[Method == "Naive"]
    
  ) |>
  ungroup()

print(
  as.data.frame(accuracy),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Calibration analysis
# ----------------------------------------------------------

calibration_data <- results |>
  dplyr::filter(NominalDiscovery) |>
  dplyr::select(
    Hypothesis,
    Replicated,
    all_of(methods)
  ) |>
  pivot_longer(
    cols = all_of(methods),
    names_to = "Method",
    values_to = "Probability"
  ) |>
  mutate(
    Bin = cut(
      Probability,
      breaks = seq(0, 1, by = 0.1),
      include.lowest = TRUE
    )
  ) |>
  group_by(Method, Bin) |>
  summarise(
    
    Hypotheses = n(),
    
    Successes = sum(Replicated),
    
    MeanPredicted = mean(Probability),
    
    ObservedRate = mean(Replicated),
    
    .groups = "drop"
  )

# Wilson confidence intervals for observed bin rates

z <- qnorm(0.975)

calibration_data <- calibration_data |>
  mutate(
    
    Denominator = 1 + z^2 / Hypotheses,
    
    Centre = (
      ObservedRate + z^2 / (2 * Hypotheses)
    ) / Denominator,
    
    HalfWidth = z * sqrt(
      ObservedRate * (1 - ObservedRate) /
        Hypotheses +
        z^2 / (4 * Hypotheses^2)
    ) / Denominator,
    
    Lower = pmax(0, Centre - HalfWidth),
    
    Upper = pmin(1, Centre + HalfWidth)
  )

# ----------------------------------------------------------
# 7. Predictive probability curves
# ----------------------------------------------------------

grid <- seq(0, 2, length.out = 1001)

prediction_curve <- data.frame(
  
  DiscoveryEstimate = grid,
  
  Naive = pnorm(
    grid / se2 - critical_z
  ),
  
  OraclePredictive = bayesian_probability(
    grid,
    se1,
    se2,
    0.10,
    0.50,
    alpha
  ),
  
  EBPredictive = bayesian_probability(
    grid,
    se1,
    se2,
    pi_hat,
    tau_hat,
    alpha
  )
)

# ----------------------------------------------------------
# 8. Research graphics
# ----------------------------------------------------------

method_colours <- c(
  Naive = "#D97706",
  GaussianPlugin = "#64748B",
  EBPlugin = "#933B52",
  OraclePredictive = "#164E63",
  EBPredictive = "#0D9488"
)

p1 <- prediction_curve |>
  pivot_longer(
    cols = -DiscoveryEstimate,
    names_to = "Method",
    values_to = "Probability"
  ) |>
  ggplot(
    aes(
      x = DiscoveryEstimate,
      y = Probability,
      colour = Method
    )
  ) +
  geom_line(linewidth = 1.1) +
  geom_vline(
    xintercept = critical_z * se1,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Predicting scientific replication",
    subtitle = "Dashed line: original significance threshold",
    x = "Absolute discovery estimate",
    y = "Replication probability",
    colour = NULL
  ) +
  theme_research()

p2 <- calibration_data |>
  dplyr::filter(
    Method %in% c(
      "Naive",
      "EBPlugin",
      "EBPredictive"
    ),
    Hypotheses >= 10
  ) |>
  ggplot(
    aes(
      x = MeanPredicted,
      y = ObservedRate,
      colour = Method
    )
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_errorbar(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    width = 0.015,
    alpha = 0.6
  ) +
  geom_point(
    aes(size = Hypotheses)
  ) +
  geom_line(alpha = 0.7) +
  scale_colour_manual(
    values = method_colours
  ) +
  scale_x_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  coord_equal() +
  labs(
    title = "Are predicted probabilities reliable?",
    subtitle = "Nominal discoveries; bins with at least 10 observations",
    x = "Predicted replication probability",
    y = "Observed replication frequency",
    colour = NULL,
    size = "Hypotheses"
  ) +
  theme_research()

p3 <- accuracy |>
  ggplot(
    aes(
      x = Method,
      y = BrierScore,
      fill = Method
    )
  ) +
  geom_col(width = 0.7) +
  facet_wrap(~Subset) +
  scale_fill_manual(
    values = method_colours
  ) +
  labs(
    title = "Predictive accuracy",
    subtitle = "Lower Brier scores indicate better probability predictions",
    x = NULL,
    y = "Brier score"
  ) +
  theme_research() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      size = 9
    )
  )

figure <- (p1 | p2) / p3

print(figure)

# ----------------------------------------------------------
# 9. Export reproducible results
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "03-predictive-replication.png"
  ),
  figure,
  width = 14,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "03-predictive-replication.pdf"
  ),
  figure,
  width = 14,
  height = 10
)

exports <- list(
  
  "predictive-results.csv" =
    results,
  
  "predictive-accuracy.csv" =
    accuracy,
  
  "predictive-calibration.csv" =
    calibration_data,
  
  "predictive-curve.csv" =
    prediction_curve,
  
  "predictive-formula-verification.csv" =
    formula_verification
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat(
  "\nPredictive replication analysis completed.\n"
)