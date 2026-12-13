library(dplyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/replication"

results <- read.csv(
  file.path(output_dir, "simulation-results.csv")
)

stopifnot(nrow(results) == 20000)

x <- results$DiscoveryEstimate
se <- 0.25

# ----------------------------------------------------------
# 1. Numerically stable mixture likelihood
# ----------------------------------------------------------

log_add <- function(a, b) {
  
  m <- pmax(a, b)
  
  m + log(exp(a - m) + exp(b - m))
}

mixture_loglik <- function(par, x, se) {
  
  pi_signal <- plogis(par[1])
  tau <- exp(par[2])
  
  log_null <- log1p(-pi_signal) +
    dnorm(x, 0, se, log = TRUE)
  
  log_signal <- log(pi_signal) +
    dnorm(
      x,
      0,
      sqrt(se^2 + tau^2),
      log = TRUE
    )
  
  -sum(log_add(log_null, log_signal))
}

# ----------------------------------------------------------
# 2. Estimate empirical Bayes parameters
# ----------------------------------------------------------

fit <- optim(
  par = c(qlogis(0.20), log(0.40)),
  fn = mixture_loglik,
  x = x,
  se = se,
  method = "L-BFGS-B",
  lower = c(qlogis(0.0001), log(0.001)),
  upper = c(qlogis(0.9999), log(10))
)

stopifnot(
  fit$convergence == 0,
  is.finite(fit$value)
)

pi_hat <- plogis(fit$par[1])
tau_hat <- exp(fit$par[2])

parameters <- data.frame(
  Parameter = c(
    "Signal proportion",
    "Signal standard deviation"
  ),
  True = c(0.10, 0.50),
  Estimated = c(pi_hat, tau_hat)
)

print(parameters)

# ----------------------------------------------------------
# 3. Posterior calculations
# ----------------------------------------------------------

posterior <- function(x, se, pi_signal, tau) {
  
  log_null <- log1p(-pi_signal) +
    dnorm(x, 0, se, log = TRUE)
  
  log_signal <- log(pi_signal) +
    dnorm(
      x,
      0,
      sqrt(se^2 + tau^2),
      log = TRUE
    )
  
  probability <- exp(
    log_signal - log_add(log_null, log_signal)
  )
  
  shrinkage <- tau^2 / (tau^2 + se^2)
  
  conditional_mean <- shrinkage * x
  
  conditional_variance <-
    se^2 * tau^2 / (se^2 + tau^2)
  
  list(
    SignalProbability = probability,
    
    ConditionalMean = conditional_mean,
    
    ConditionalVariance = conditional_variance,
    
    PosteriorMean =
      probability * conditional_mean,
    
    PosteriorVariance =
      probability * conditional_variance +
      probability * (1 - probability) *
      conditional_mean^2
  )
}

oracle <- posterior(
  x, se, 0.10, 0.50
)

empirical <- posterior(
  x, se, pi_hat, tau_hat
)

# ----------------------------------------------------------
# 4. Continuous Gaussian shrinkage benchmark
# ----------------------------------------------------------

gaussian_variance <- max(
  mean(x^2) - se^2,
  0
)

gaussian_shrinkage <-
  gaussian_variance /
  (gaussian_variance + se^2)

# ----------------------------------------------------------
# 5. Store competing estimators
# ----------------------------------------------------------

results <- results |>
  mutate(
    Unadjusted = DiscoveryEstimate,
    
    GaussianShrinkage =
      gaussian_shrinkage * DiscoveryEstimate,
    
    OracleBayes = oracle$PosteriorMean,
    
    EmpiricalBayes = empirical$PosteriorMean,
    
    OracleSignalProbability =
      oracle$SignalProbability,
    
    EBSignalProbability =
      empirical$SignalProbability,
    
    EBPosteriorSD =
      sqrt(empirical$PosteriorVariance)
  )

stopifnot(
  all(results$EBSignalProbability >= 0),
  all(results$EBSignalProbability <= 1),
  
  all(
    abs(results$EmpiricalBayes) <=
      abs(results$DiscoveryEstimate) + 1e-12
  )
)

# ----------------------------------------------------------
# 6. Compare estimation accuracy
# ----------------------------------------------------------

estimators <- c(
  "Unadjusted",
  "GaussianShrinkage",
  "OracleBayes",
  "EmpiricalBayes"
)

evaluate <- function(data, subset_name) {
  
  bind_rows(
    lapply(
      estimators,
      function(method) {
        
        estimate <- data[[method]]
        error <- estimate - data$TrueEffect
        
        data.frame(
          Subset = subset_name,
          Method = method,
          Hypotheses = nrow(data),
          
          Bias = mean(error),
          
          DirectionalBias = mean(
            sign(data$DiscoveryEstimate) * error
          ),
          
          MAE = mean(abs(error)),
          
          RMSE = sqrt(mean(error^2))
        )
      }
    )
  )
}

accuracy <- bind_rows(
  
  evaluate(
    results,
    "All hypotheses"
  ),
  
  evaluate(
    filter(results, NominalDiscovery),
    "Nominal discoveries"
  ),
  
  evaluate(
    filter(results, AdjustedDiscovery),
    "BH discoveries"
  )
)

accuracy <- accuracy |>
  group_by(Subset) |>
  mutate(
    RMSEImprovement =
      1 - RMSE / RMSE[Method == "Unadjusted"]
  ) |>
  ungroup()

print(
  as.data.frame(accuracy),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Visualise nonlinear shrinkage
# ----------------------------------------------------------

grid <- seq(-2, 2, length.out = 1001)

grid_oracle <- posterior(
  grid, se, 0.10, 0.50
)

grid_eb <- posterior(
  grid, se, pi_hat, tau_hat
)

shrinkage_curve <- data.frame(
  Observed = grid,
  Unadjusted = grid,
  GaussianShrinkage =
    gaussian_shrinkage * grid,
  OracleBayes =
    grid_oracle$PosteriorMean,
  EmpiricalBayes =
    grid_eb$PosteriorMean,
  SignalProbability =
    grid_eb$SignalProbability
)

p1 <- ggplot(
  shrinkage_curve,
  aes(x = Observed)
) +
  geom_line(
    aes(y = Unadjusted),
    colour = "#64748B",
    linetype = "dashed"
  ) +
  geom_line(
    aes(y = GaussianShrinkage),
    colour = "#D97706",
    linewidth = 0.9
  ) +
  geom_line(
    aes(y = EmpiricalBayes),
    colour = "#0D9488",
    linewidth = 1.2
  ) +
  labs(
    title = "Nonlinear empirical Bayes shrinkage",
    subtitle = paste(
      "Dashed: unadjusted | Orange: Gaussian",
      "| Teal: empirical Bayes"
    ),
    x = "Original estimate",
    y = "Adjusted estimate"
  ) +
  theme_research()

p2 <- ggplot(
  shrinkage_curve,
  aes(
    x = Observed,
    y = SignalProbability
  )
) +
  geom_line(
    colour = "#164E63",
    linewidth = 1.2
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Posterior probability of a genuine effect",
    x = "Original estimate",
    y = "Signal probability"
  ) +
  theme_research()

p3 <- ggplot(
  accuracy,
  aes(
    x = Method,
    y = RMSE,
    fill = Method
  )
) +
  geom_col(width = 0.65) +
  facet_wrap(~Subset) +
  scale_fill_manual(
    values = c(
      Unadjusted = "#64748B",
      GaussianShrinkage = "#D97706",
      OracleBayes = "#164E63",
      EmpiricalBayes = "#0D9488"
    )
  ) +
  labs(
    title = "Estimation accuracy against known truth",
    x = NULL,
    y = "Root mean squared error"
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
# 8. Export reproducible results
# ----------------------------------------------------------

ggsave(
  file.path(output_dir, "02-bayesian-shrinkage.png"),
  figure,
  width = 13,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(output_dir, "02-bayesian-shrinkage.pdf"),
  figure,
  width = 13,
  height = 10
)

write.csv(
  parameters,
  file.path(output_dir, "mixture-parameters.csv"),
  row.names = FALSE
)

write.csv(
  accuracy,
  file.path(output_dir, "estimation-accuracy.csv"),
  row.names = FALSE
)

write.csv(
  results,
  file.path(output_dir, "bayesian-results.csv"),
  row.names = FALSE
)

write.csv(
  shrinkage_curve,
  file.path(output_dir, "shrinkage-curve.csv"),
  row.names = FALSE
)

cat("\nBayesian shrinkage analysis completed.\n")