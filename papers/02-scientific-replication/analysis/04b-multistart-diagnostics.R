library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2027)

output_dir <- "outputs/replication"

G <- 10000
B <- 100

alpha <- 0.05
critical_z <- qnorm(1 - alpha / 2)

# ----------------------------------------------------------
# 1. Define experimental scenarios
# ----------------------------------------------------------

scenarios <- tibble::tribble(
  ~Scenario, ~Pi, ~Tau, ~Distribution, ~SE1, ~SE2,
  
  "Baseline",
  0.10, 0.50, "Normal", 0.25, 0.25,
  
  "Sparse signals",
  0.01, 0.50, "Normal", 0.25, 0.25,
  
  "Dense signals",
  0.30, 0.50, "Normal", 0.25, 0.25,
  
  "Weak effects",
  0.10, 0.25, "Normal", 0.25, 0.25,
  
  "Strong effects",
  0.10, 1.00, "Normal", 0.25, 0.25,
  
  "Heavy-tailed effects",
  0.10, 0.50, "Student-t", 0.25, 0.25,
  
  "Asymmetric effects",
  0.10, 0.50, "Asymmetric", 0.25, 0.25,
  
  "Smaller replication",
  0.10, 0.50, "Normal", 0.25, 0.35,
  
  "Larger replication",
  0.10, 0.50, "Normal", 0.25, 0.125
)

scenarios <- scenarios |>
  dplyr::filter(
    Scenario %in% c(
      "Sparse signals",
      "Weak effects"
    )
  )

output_dir <- "outputs/replication/multistart"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 2. Numerically stable mixture likelihood
# ----------------------------------------------------------

log_add <- function(a, b) {
  
  m <- pmax(a, b)
  
  m + log(exp(a - m) + exp(b - m))
}

negative_loglik <- function(par, x, se) {
  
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
# 3. Fit empirical Bayes mixture
# ----------------------------------------------------------

fit_mixture <- function(x, se) {
  
  lower <- c(
    qlogis(0.0001),
    log(0.001)
  )
  
  upper <- c(
    qlogis(0.9999),
    log(10)
  )
  
  starts <- expand.grid(
    Pi = c(0.005, 0.02, 0.10, 0.30),
    Tau = c(0.10, 0.25, 0.50, 1.00)
  )
  
  fits <- lapply(
    seq_len(nrow(starts)),
    function(i) {
      
      tryCatch(
        
        optim(
          par = c(
            qlogis(starts$Pi[i]),
            log(starts$Tau[i])
          ),
          
          fn = negative_loglik,
          
          x = x,
          se = se,
          
          method = "L-BFGS-B",
          
          lower = lower,
          upper = upper,
          
          control = list(
            maxit = 1000,
            factr = 1e7
          )
        ),
        
        error = function(e) NULL
      )
    }
  )
  
  valid <- vapply(
    fits,
    function(fit) {
      
      !is.null(fit) &&
        fit$convergence == 0 &&
        is.finite(fit$value)
    },
    logical(1)
  )
  
  null_objective <- -sum(
    dnorm(x, 0, se, log = TRUE)
  )
  
  if (!any(valid)) {
    
    return(list(
      Pi = 0,
      Tau = 0,
      Converged = FALSE,
      Objective = null_objective
    ))
  }
  
  valid_fits <- fits[valid]
  
  objectives <- vapply(
    valid_fits,
    function(fit) fit$value,
    numeric(1)
  )
  
  best <- valid_fits[[
    which.min(objectives)
  ]]
  
  if (null_objective <= best$value) {
    
    return(list(
      Pi = 0,
      Tau = 0,
      Converged = TRUE,
      Objective = null_objective
    ))
  }
  
  list(
    Pi = plogis(best$par[1]),
    Tau = exp(best$par[2]),
    Converged = TRUE,
    Objective = best$value
  )
}

# ----------------------------------------------------------
# 4. Generate genuine underlying effects
# ----------------------------------------------------------

generate_effects <- function(
    n,
    tau,
    distribution
) {
  
  if (distribution == "Normal") {
    
    return(
      rnorm(n, 0, tau)
    )
  }
  
  if (distribution == "Student-t") {
    
    # Student-t with 3 degrees of freedom.
    # Rescaled to have standard deviation tau.
    
    return(
      rt(n, df = 3) *
        tau / sqrt(3)
    )
  }
  
  if (distribution == "Asymmetric") {
    
    # Predominantly positive effects.
    # Same expected squared effect as baseline,
    # but a nonzero population mean.
    
    magnitude <- abs(
      rnorm(n, 0, tau)
    )
    
    direction <- sample(
      c(-1, 1),
      size = n,
      replace = TRUE,
      prob = c(0.20, 0.80)
    )
    
    return(magnitude * direction)
  }
  
  stop("Unknown effect distribution.")
}

# ----------------------------------------------------------
# 5. Bayesian posterior and prediction
# ----------------------------------------------------------

bayesian_estimates <- function(
    x,
    se1,
    se2,
    pi_signal,
    tau
) {
  
  if (pi_signal == 0 || tau == 0) {
    
    return(list(
      Estimate = rep(0, length(x)),
      Probability = rep(
        alpha / 2,
        length(x)
      )
    ))
  }
  
  log_null <- log1p(-pi_signal) +
    dnorm(x, 0, se1, log = TRUE)
  
  log_signal <- log(pi_signal) +
    dnorm(
      x,
      0,
      sqrt(se1^2 + tau^2),
      log = TRUE
    )
  
  q <- plogis(
    log_signal - log_null
  )
  
  m <- tau^2 /
    (tau^2 + se1^2) * x
  
  v <- tau^2 * se1^2 /
    (tau^2 + se1^2)
  
  posterior_mean <- q * m
  
  predictive_probability <-
    (1 - q) * alpha / 2 +
    q * pnorm(
      (
        sign(x) * m -
          critical_z * se2
      ) / sqrt(v + se2^2)
    )
  
  list(
    Estimate = posterior_mean,
    Probability = predictive_probability
  )
}

# ----------------------------------------------------------
# 6. Evaluation functions
# ----------------------------------------------------------

evaluate_method <- function(
    estimate,
    probability,
    beta,
    discovery,
    outcome,
    selected,
    method,
    subset_name
) {
  
  if (!any(selected)) {
    
    return(
      tibble(
        Method = method,
        Subset = subset_name,
        Hypotheses = 0,
        RMSE = NA_real_,
        DirectionalBias = NA_real_,
        ObservedRate = NA_real_,
        MeanPredicted = NA_real_,
        CalibrationBias = NA_real_,
        BrierScore = NA_real_,
        LogLoss = NA_real_
      )
    )
  }
  
  error <- estimate[selected] -
    beta[selected]
  
  p <- probability[selected]
  y <- outcome[selected]
  
  clipped <- pmin(
    pmax(p, 1e-12),
    1 - 1e-12
  )
  
  tibble(
    Method = method,
    
    Subset = subset_name,
    
    Hypotheses = sum(selected),
    
    RMSE = sqrt(mean(error^2)),
    
    DirectionalBias = mean(
      sign(discovery[selected]) * error
    ),
    
    ObservedRate = mean(y),
    
    MeanPredicted = mean(p),
    
    CalibrationBias = mean(p - y),
    
    BrierScore = mean((p - y)^2),
    
    LogLoss = -mean(
      y * log(clipped) +
        (1 - y) * log1p(-clipped)
    )
  )
}

# ----------------------------------------------------------
# 7. Conduct one independent simulation
# ----------------------------------------------------------

simulate_once <- function(scenario, iteration) {
  
  is_signal <- rbinom(
    G,
    size = 1,
    prob = scenario$Pi
  ) == 1
  
  beta <- numeric(G)
  
  beta[is_signal] <- generate_effects(
    sum(is_signal),
    scenario$Tau,
    scenario$Distribution
  )
  
  x <- rnorm(
    G,
    beta,
    scenario$SE1
  )
  
  y <- rnorm(
    G,
    beta,
    scenario$SE2
  )
  
  p_discovery <- 2 * pnorm(
    -abs(x / scenario$SE1)
  )
  
  nominal <- p_discovery < alpha
  
  adjusted <- p.adjust(
    p_discovery,
    method = "BH"
  ) < alpha
  
  replicated <-
    abs(y / scenario$SE2) > critical_z &
    x * y > 0
  
  # Fit the model using discovery observations only.
  
  fit <- fit_mixture(
    x,
    scenario$SE1
  )
  
  eb <- bayesian_estimates(
    x,
    scenario$SE1,
    scenario$SE2,
    fit$Pi,
    fit$Tau
  )
  
  gaussian_variance <- max(
    mean(x^2) - scenario$SE1^2,
    0
  )
  
  gaussian <- x *
    gaussian_variance /
    (gaussian_variance + scenario$SE1^2)
  
  naive_probability <- pnorm(
    abs(x) / scenario$SE2 -
      critical_z
  )
  
  gaussian_probability <- pnorm(
    sign(x) * gaussian / scenario$SE2 -
      critical_z
  )
  
  eb_plugin_probability <- pnorm(
    sign(x) * eb$Estimate / scenario$SE2 -
      critical_z
  )
  
  estimators <- list(
    
    Naive = list(
      Estimate = x,
      Probability = naive_probability
    ),
    
    GaussianPlugin = list(
      Estimate = gaussian,
      Probability = gaussian_probability
    ),
    
    EBPlugin = list(
      Estimate = eb$Estimate,
      Probability = eb_plugin_probability
    ),
    
    EBPredictive = eb
  )
  
  subsets <- list(
    
    "All hypotheses" = rep(TRUE, G),
    
    "Nominal discoveries" = nominal,
    
    "BH discoveries" = adjusted
  )
  
  metrics <- bind_rows(
    lapply(
      names(subsets),
      function(subset_name) {
        
        bind_rows(
          lapply(
            names(estimators),
            function(method) {
              
              evaluate_method(
                
                estimate =
                  estimators[[method]]$Estimate,
                
                probability =
                  estimators[[method]]$Probability,
                
                beta = beta,
                
                discovery = x,
                
                outcome = replicated,
                
                selected =
                  subsets[[subset_name]],
                
                method = method,
                
                subset_name = subset_name
              )
            }
          )
        )
      }
    )
  )
  
  metrics |>
    mutate(
      Scenario = scenario$Scenario,
      
      Iteration = iteration,
      
      TruePi = scenario$Pi,
      
      EffectScale = scenario$Tau,
      
      EstimatedPi = fit$Pi,
      
      EstimatedTau = fit$Tau,
      
      Converged = fit$Converged
    )
}

# ----------------------------------------------------------
# 8. Run the complete Monte Carlo experiment
# ----------------------------------------------------------

simulation_results <- vector(
  "list",
  nrow(scenarios) * B
)

counter <- 0

start_time <- Sys.time()

for (s in seq_len(nrow(scenarios))) {
  
  scenario <- scenarios[s, ]
  
  cat(
    "\nRunning:",
    scenario$Scenario,
    "\n"
  )
  
  for (b in seq_len(B)) {
    
    counter <- counter + 1
    
    simulation_results[[counter]] <-
      simulate_once(scenario, b)
    
    if (b %% 25 == 0) {
      
      cat(
        "  Completed",
        b,
        "of",
        B,
        "\n"
      )
    }
  }
}

simulation_results <- bind_rows(
  simulation_results
)

stopifnot(
  nrow(simulation_results) ==
    nrow(scenarios) * B * 3 * 4
)

cat("\nElapsed time:\n")

print(
  Sys.time() - start_time
)

# ----------------------------------------------------------
# 9. Optimisation diagnostics
# ----------------------------------------------------------

fit_diagnostics <- simulation_results |>
  distinct(
    Scenario,
    Iteration,
    TruePi,
    EffectScale,
    EstimatedPi,
    EstimatedTau,
    Converged
  )

convergence_summary <- fit_diagnostics |>
  group_by(Scenario) |>
  summarise(
    
    Simulations = n(),
    
    Converged = sum(Converged),
    
    MeanEstimatedPi =
      mean(EstimatedPi),
    
    MeanEstimatedTau =
      mean(EstimatedTau),
    
    .groups = "drop"
  )

print(
  as.data.frame(convergence_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Summarise performance across experiments
# ----------------------------------------------------------

performance_summary <- simulation_results |>
  dplyr::filter(
    Converged,
    Hypotheses > 0
  ) |>
  group_by(
    Scenario,
    Subset,
    Method
  ) |>
  summarise(
    
    Simulations = n(),
    
    MeanHypotheses =
      mean(Hypotheses),
    
    MeanRMSE =
      mean(RMSE),
    
    MeanDirectionalBias =
      mean(DirectionalBias),
    
    MeanObservedRate =
      mean(ObservedRate),
    
    MeanPredictedRate =
      mean(MeanPredicted),
    
    MeanCalibrationBias =
      mean(CalibrationBias),
    
    MeanBrier =
      mean(BrierScore),
    
    MeanLogLoss =
      mean(LogLoss),
    
    .groups = "drop"
  ) |>
  group_by(
    Scenario,
    Subset
  ) |>
  mutate(
    
    RMSEImprovement =
      1 - MeanRMSE /
      MeanRMSE[Method == "Naive"],
    
    BrierImprovement =
      1 - MeanBrier /
      MeanBrier[Method == "Naive"],
    
    LogLossImprovement =
      1 - MeanLogLoss /
      MeanLogLoss[Method == "Naive"]
    
  ) |>
  ungroup()

# ----------------------------------------------------------
# 11. Paired Monte Carlo comparisons
#
# Positive Brier gain means EB performs better.
# ----------------------------------------------------------

paired_comparison <- simulation_results |>
  dplyr::filter(
    Converged,
    Hypotheses > 0,
    Method %in% c(
      "Naive",
      "EBPredictive"
    )
  ) |>
  dplyr::select(
    Scenario,
    Iteration,
    Subset,
    Method,
    BrierScore
  ) |>
  pivot_wider(
    names_from = Method,
    values_from = BrierScore
  ) |>
  mutate(
    BrierGain = Naive - EBPredictive
  )

robustness_summary <- paired_comparison |>
  group_by(
    Scenario,
    Subset
  ) |>
  summarise(
    
    Simulations = n(),
    
    MeanBrierGain =
      mean(BrierGain),
    
    MonteCarloSE =
      sd(BrierGain) / sqrt(n()),
    
    Lower =
      MeanBrierGain -
      qt(0.975, df = n() - 1) *
      MonteCarloSE,
    
    Upper =
      MeanBrierGain +
      qt(0.975, df = n() - 1) *
      MonteCarloSE,
    
    WinRate =
      mean(BrierGain > 0),
    
    .groups = "drop"
  )

# ----------------------------------------------------------
# 12. Principal results
# ----------------------------------------------------------

principal_results <- performance_summary |>
  dplyr::filter(
    Subset == "Nominal discoveries",
    Method == "EBPredictive"
  ) |>
  dplyr::select(
    Scenario,
    Simulations,
    MeanHypotheses,
    MeanObservedRate,
    MeanPredictedRate,
    MeanCalibrationBias,
    RMSEImprovement,
    BrierImprovement,
    LogLossImprovement
  )

cat("\nPrincipal sensitivity results:\n")

print(
  as.data.frame(principal_results),
  row.names = FALSE
)

cat("\nPaired Monte Carlo comparisons:\n")

print(
  as.data.frame(
    robustness_summary |>
      dplyr::filter(
        Subset == "Nominal discoveries"
      )
  ),
  row.names = FALSE
)

# ----------------------------------------------------------
# 13. Research graphics
# ----------------------------------------------------------

scenario_order <- rev(
  scenarios$Scenario
)

plot_data <- principal_results |>
  mutate(
    Scenario = factor(
      Scenario,
      levels = scenario_order
    )
  )

p1 <- ggplot(
  plot_data,
  aes(
    x = BrierImprovement,
    y = Scenario
  )
) +
  geom_vline(
    xintercept = 0,
    colour = "#64748B"
  ) +
  geom_col(
    aes(fill = BrierImprovement > 0),
    width = 0.65
  ) +
  scale_fill_manual(
    values = c(
      "TRUE" = "#0D9488",
      "FALSE" = "#D97706"
    )
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Does Bayesian prediction remain useful?",
    subtitle = "Improvement relative to naive prediction",
    x = "Reduction in mean Brier score",
    y = NULL
  ) +
  theme_research() +
  theme(
    legend.position = "none"
  )

calibration_plot <- performance_summary |>
  dplyr::filter(
    Subset == "Nominal discoveries",
    Method %in% c(
      "Naive",
      "EBPredictive"
    )
  )

p2 <- ggplot(
  calibration_plot,
  aes(
    x = MeanObservedRate,
    y = MeanPredictedRate,
    colour = Method
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = c(
      Naive = "#D97706",
      EBPredictive = "#0D9488"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  coord_equal() +
  labs(
    title = "Calibration across experimental scenarios",
    subtitle = "Each point represents one scenario",
    x = "Observed replication frequency",
    y = "Predicted replication probability",
    colour = NULL
  ) +
  theme_research()

robustness_plot <- robustness_summary |>
  dplyr::filter(
    Subset == "Nominal discoveries"
  ) |>
  mutate(
    Scenario = factor(
      Scenario,
      levels = scenario_order
    )
  )

p3 <- ggplot(
  robustness_plot,
  aes(
    x = MeanBrierGain,
    y = Scenario
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_segment(
    aes(
      x = Lower,
      xend = Upper,
      yend = Scenario
    ),
    colour = "#164E63",
    linewidth = 0.9
  ) +
  geom_point(
    colour = "#0D9488",
    size = 3
  ) +
  labs(
    title = "Robustness across independent simulations",
    subtitle = paste(
      "Mean paired improvement with",
      "95% Monte Carlo intervals"
    ),
    x = "Naive Brier score minus EB Brier score",
    y = NULL
  ) +
  theme_research()

figure <- (p1 | p2) / p3

print(figure)

# ----------------------------------------------------------
# 14. Export results
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "04-sensitivity-analysis.png"
  ),
  figure,
  width = 14,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "04-sensitivity-analysis.pdf"
  ),
  figure,
  width = 14,
  height = 11
)

exports <- list(
  
  "sensitivity-scenarios.csv" =
    scenarios,
  
  "sensitivity-simulations.csv" =
    simulation_results,
  
  "sensitivity-performance.csv" =
    performance_summary,
  
  "sensitivity-robustness.csv" =
    robustness_summary,
  
  "sensitivity-principal-results.csv" =
    principal_results,
  
  "sensitivity-convergence.csv" =
    convergence_summary
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat(
  "\nSensitivity analysis completed.\n"
)