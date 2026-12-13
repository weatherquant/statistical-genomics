library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2028)

output_dir <- "outputs/causal-inference"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Structural model parameters
# ----------------------------------------------------------

beta <- 0.50
gamma <- 1.50
rho <- -0.60

sigma_error <- 1

sample_sizes <- c(
  100,
  500,
  1000,
  5000,
  10000,
  50000,
  100000
)

B <- 200

theoretical_bias <- gamma * rho

theoretical_association <-
  beta + theoretical_bias

cat("\nTrue causal effect:", beta)
cat("\nTheoretical bias:", theoretical_bias)
cat("\nApparent association:",
    theoretical_association, "\n")

# ----------------------------------------------------------
# 2. Generate observational data
# ----------------------------------------------------------

generate_data <- function(n) {
  
  z <- rnorm(n)
  
  x <- rho * z +
    sqrt(1 - rho^2) * rnorm(n)
  
  y <- beta * x +
    gamma * z +
    rnorm(n, sd = sigma_error)
  
  data.frame(
    X = x,
    Z = z,
    Y = y
  )
}

# ----------------------------------------------------------
# 3. Estimate adjusted and unadjusted models
# ----------------------------------------------------------

simulate_once <- function(n, iteration) {
  
  data <- generate_data(n)
  
  unadjusted <- lm(
    Y ~ X,
    data = data
  )
  
  adjusted <- lm(
    Y ~ X + Z,
    data = data
  )
  
  extract_results <- function(model, method) {
    
    estimate <- coef(model)[["X"]]
    
    standard_error <-
      sqrt(vcov(model)["X", "X"])
    
    critical_value <- qt(
      0.975,
      df = df.residual(model)
    )
    
    lower <- estimate -
      critical_value * standard_error
    
    upper <- estimate +
      critical_value * standard_error
    
    tibble(
      SampleSize = n,
      Iteration = iteration,
      Method = method,
      Estimate = estimate,
      StandardError = standard_error,
      Lower = lower,
      Upper = upper,
      Error = estimate - beta,
      Covered = lower <= beta &
        upper >= beta,
      WrongDirection = estimate * beta < 0,
      SignificantWrongDirection =
        upper < 0 & beta > 0
    )
  }
  
  bind_rows(
    extract_results(
      unadjusted,
      "Unadjusted"
    ),
    
    extract_results(
      adjusted,
      "Adjusted"
    )
  )
}

# ----------------------------------------------------------
# 4. Monte Carlo experiment
# ----------------------------------------------------------

results_list <- vector(
  "list",
  length(sample_sizes) * B
)

counter <- 0

start_time <- Sys.time()

for (n in sample_sizes) {
  
  cat(
    "\nSample size:",
    format(n, big.mark = ","),
    "\n"
  )
  
  for (b in seq_len(B)) {
    
    counter <- counter + 1
    
    results_list[[counter]] <-
      simulate_once(n, b)
  }
  
  cat("Completed", B, "simulations\n")
}

results <- bind_rows(results_list)

stopifnot(
  nrow(results) ==
    length(sample_sizes) * B * 2
)

# ----------------------------------------------------------
# 5. Summarise statistical performance
# ----------------------------------------------------------

performance <- results |>
  group_by(
    SampleSize,
    Method
  ) |>
  summarise(
    Simulations = n(),
    
    MeanEstimate = mean(Estimate),
    
    Bias = mean(Error),
    
    EmpiricalSD = sd(Estimate),
    
    MeanStandardError =
      mean(StandardError),
    
    RMSE = sqrt(mean(Error^2)),
    
    Coverage = mean(Covered),
    
    WrongDirectionRate =
      mean(WrongDirection),
    
    SignificantWrongDirectionRate =
      mean(SignificantWrongDirection),
    
    .groups = "drop"
  )

print(
  as.data.frame(performance),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Analytical sampling approximation
# ----------------------------------------------------------

residual_variance_unadjusted <-
  sigma_error^2 +
  gamma^2 * (1 - rho^2)

theory <- tibble(
  SampleSize = sample_sizes,
  
  UnadjustedLimit =
    theoretical_association,
  
  AdjustedLimit = beta,
  
  UnadjustedSE = sqrt(
    residual_variance_unadjusted /
      sample_sizes
  ),
  
  AdjustedSE = sqrt(
    sigma_error^2 /
      (
        sample_sizes *
          (1 - rho^2)
      )
  )
) |>
  mutate(
    UnadjustedRMSE = sqrt(
      theoretical_bias^2 +
        UnadjustedSE^2
    ),
    
    AdjustedRMSE = AdjustedSE,
    
    UnadjustedCoverage =
      pnorm(
        1.96 -
          theoretical_bias /
          UnadjustedSE
      ) -
      pnorm(
        -1.96 -
          theoretical_bias /
          UnadjustedSE
      )
  )

print(
  as.data.frame(theory),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Research visualisations
# ----------------------------------------------------------

method_colours <- c(
  Unadjusted = "#D97706",
  Adjusted = "#0D9488"
)

p1 <- ggplot(
  performance,
  aes(
    x = SampleSize,
    y = MeanEstimate,
    colour = Method
  )
) +
  geom_hline(
    yintercept = beta,
    colour = "#164E63",
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = theoretical_association,
    colour = "#D97706",
    linetype = "dotted"
  ) +
  geom_errorbar(
    aes(
      ymin = MeanEstimate -
        1.96 * MeanStandardError,
      ymax = MeanEstimate +
        1.96 * MeanStandardError
    ),
    width = 0
  ) +
  geom_line() +
  geom_point(size = 2.5) +
  scale_x_log10(
    labels = scales::label_comma()
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Convergence to different effects",
    subtitle = "Mean estimates and typical 95% intervals",
    x = "Sample size",
    y = "Estimated effect",
    colour = NULL
  ) +
  theme_research()

p2 <- ggplot(
  performance,
  aes(
    x = SampleSize,
    y = RMSE,
    colour = Method
  )
) +
  geom_hline(
    yintercept = abs(theoretical_bias),
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_line() +
  geom_point(size = 2.5) +
  scale_x_log10(
    labels = scales::label_comma()
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "The irreducible confounding bias",
    x = "Sample size",
    y = "Root mean squared error",
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  performance,
  aes(
    x = SampleSize,
    y = Coverage,
    colour = Method
  )
) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_line() +
  geom_point(size = 2.5) +
  scale_x_log10(
    labels = scales::label_comma()
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Confidence interval coverage",
    subtitle = "Does the interval contain the causal effect?",
    x = "Sample size",
    y = "Coverage probability",
    colour = NULL
  ) +
  theme_research()

p4 <- ggplot(
  performance,
  aes(
    x = SampleSize,
    y = SignificantWrongDirectionRate,
    colour = Method
  )
) +
  geom_line() +
  geom_point(size = 2.5) +
  scale_x_log10(
    labels = scales::label_comma()
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Confidence in the wrong direction",
    subtitle = "Statistically significant negative estimates",
    x = "Sample size",
    y = "Proportion of experiments",
    colour = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Statistical precision versus causal validity",
    subtitle = paste(
      "Monte Carlo investigation:",
      B,
      "experiments per sample size"
    )
  )

print(figure)

# ----------------------------------------------------------
# 8. Export results
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "01-confounding-bias.png"
  ),
  figure,
  width = 14,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "01-confounding-bias.pdf"
  ),
  figure,
  width = 14,
  height = 10
)

write.csv(
  results,
  file.path(
    output_dir,
    "confounding-simulations.csv"
  ),
  row.names = FALSE
)

write.csv(
  performance,
  file.path(
    output_dir,
    "confounding-performance.csv"
  ),
  row.names = FALSE
)

write.csv(
  theory,
  file.path(
    output_dir,
    "confounding-theory.csv"
  ),
  row.names = FALSE
)

cat("\nElapsed time:\n")

print(Sys.time() - start_time)

cat("\nConfounding analysis completed.\n")