library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2029)

output_dir <- "outputs/causal-inference"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Structural parameters
# ----------------------------------------------------------

a <- 1
b <- 1

noise_levels <- c(
  0.10,
  0.25,
  0.50,
  1.00,
  2.00,
  4.00
)

n <- 5000
B <- 200

# ----------------------------------------------------------
# 2. Analytical results
# ----------------------------------------------------------

theory <- tibble(
  ColliderNoise = noise_levels
) |>
  mutate(
    MarginalCorrelation = 0,
    
    ConditionalCovariance =
      -a * b /
      (a^2 + b^2 + ColliderNoise^2),
    
    PartialCorrelation =
      -a * b /
      sqrt(
        (a^2 + ColliderNoise^2) *
          (b^2 + ColliderNoise^2)
      ),
    
    UnadjustedCoefficient = 0,
    
    AdjustedCoefficient =
      -a * b /
      (b^2 + ColliderNoise^2)
  )

cat("\nAnalytical results:\n")

print(
  as.data.frame(theory),
  row.names = FALSE
)

# ----------------------------------------------------------
# 3. Generate independent variables and a collider
# ----------------------------------------------------------

generate_data <- function(n, sigma_c) {
  
  x <- rnorm(n)
  y <- rnorm(n)
  
  collider <- a * x +
    b * y +
    rnorm(n, sd = sigma_c)
  
  tibble(
    X = x,
    Y = y,
    C = collider
  )
}

# ----------------------------------------------------------
# 4. Conduct one experiment
# ----------------------------------------------------------

simulate_once <- function(
    sigma_c,
    iteration
) {
  
  data <- generate_data(
    n,
    sigma_c
  )
  
  unadjusted <- lm(
    Y ~ X,
    data = data
  )
  
  adjusted <- lm(
    Y ~ X + C,
    data = data
  )
  
  residual_x <- residuals(
    lm(X ~ C, data = data)
  )
  
  residual_y <- residuals(
    lm(Y ~ C, data = data)
  )
  
  marginal_correlation <- cor(
    data$X,
    data$Y
  )
  
  partial_correlation <- cor(
    residual_x,
    residual_y
  )
  
  extract_results <- function(
    model,
    method,
    correlation
  ) {
    
    estimate <- coef(model)[["X"]]
    
    se <- sqrt(
      vcov(model)["X", "X"]
    )
    
    critical <- qt(
      0.975,
      df.residual(model)
    )
    
    lower <- estimate - critical * se
    upper <- estimate + critical * se
    
    tibble(
      ColliderNoise = sigma_c,
      
      Iteration = iteration,
      
      Method = method,
      
      Estimate = estimate,
      
      StandardError = se,
      
      Correlation = correlation,
      
      Lower = lower,
      
      Upper = upper,
      
      Significant = lower > 0 |
        upper < 0,
      
      SignificantNegative = upper < 0,
      
      CoversTrueEffect =
        lower <= 0 & upper >= 0
    )
  }
  
  bind_rows(
    
    extract_results(
      unadjusted,
      "Unadjusted",
      marginal_correlation
    ),
    
    extract_results(
      adjusted,
      "Collider adjusted",
      partial_correlation
    )
  )
}

# ----------------------------------------------------------
# 5. Monte Carlo experiments
# ----------------------------------------------------------

results_list <- vector(
  "list",
  length(noise_levels) * B
)

counter <- 0

for (sigma_c in noise_levels) {
  
  cat(
    "\nCollider noise:",
    sigma_c,
    "\n"
  )
  
  for (iteration in seq_len(B)) {
    
    counter <- counter + 1
    
    results_list[[counter]] <-
      simulate_once(
        sigma_c,
        iteration
      )
  }
  
  cat(
    "Completed",
    B,
    "simulations\n"
  )
}

results <- bind_rows(
  results_list
)

stopifnot(
  nrow(results) ==
    length(noise_levels) * B * 2
)

# ----------------------------------------------------------
# 6. Summarise simulation results
# ----------------------------------------------------------

performance <- results |>
  group_by(
    ColliderNoise,
    Method
  ) |>
  summarise(
    
    Simulations = n(),
    
    MeanEstimate = mean(Estimate),
    
    EmpiricalSD = sd(Estimate),
    
    MeanStandardError =
      mean(StandardError),
    
    MeanCorrelation =
      mean(Correlation),
    
    RMSE = sqrt(mean(Estimate^2)),
    
    SignificantRate =
      mean(Significant),
    
    SignificantNegativeRate =
      mean(SignificantNegative),
    
    Coverage =
      mean(CoversTrueEffect),
    
    .groups = "drop"
  )

cat("\nSimulation results:\n")

print(
  as.data.frame(performance),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Verify analytical predictions
# ----------------------------------------------------------

verification <- performance |>
  dplyr::filter(
    Method == "Collider adjusted"
  ) |>
  left_join(
    theory,
    by = "ColliderNoise"
  ) |>
  mutate(
    
    CoefficientError =
      MeanEstimate -
      AdjustedCoefficient,
    
    CorrelationError =
      MeanCorrelation -
      PartialCorrelation
  ) |>
  dplyr::select(
    ColliderNoise,
    MeanEstimate,
    AdjustedCoefficient,
    CoefficientError,
    MeanCorrelation,
    PartialCorrelation,
    CorrelationError
  )

cat("\nAnalytical verification:\n")

print(
  as.data.frame(verification),
  row.names = FALSE
)

# ----------------------------------------------------------
# 8. Generate a visual example
# ----------------------------------------------------------

set.seed(2030)

example <- generate_data(
  10000,
  0.50
)

# Conditioning on a narrow collider interval
# approximates conditioning on C = 0.

example <- example |>
  mutate(
    Selected = abs(C) <= 0.20
  )

selected_example <- example |>
  dplyr::filter(Selected)

example_summary <- tibble(
  
  PopulationSize = nrow(example),
  
  SelectedSize =
    nrow(selected_example),
  
  PopulationCorrelation =
    cor(example$X, example$Y),
  
  SelectedCorrelation =
    cor(
      selected_example$X,
      selected_example$Y
    ),
  
  TheoreticalConditionalCorrelation =
    -a * b /
    sqrt(
      (a^2 + 0.50^2) *
        (b^2 + 0.50^2)
    )
)

cat("\nCollider selection example:\n")

print(
  as.data.frame(example_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 9. Research graphics
# ----------------------------------------------------------

method_colours <- c(
  "Unadjusted" = "#0D9488",
  "Collider adjusted" = "#D97706"
)

p1 <- ggplot(
  example,
  aes(X, Y)
) +
  geom_point(
    colour = "#64748B",
    alpha = 0.12,
    size = 0.7
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    colour = "#0D9488"
  ) +
  coord_cartesian(
    xlim = c(-4, 4),
    ylim = c(-4, 4)
  ) +
  labs(
    title = "Independent variables",
    subtitle = "Complete simulated population",
    x = "X",
    y = "Y"
  ) +
  theme_research()

p2 <- ggplot(
  selected_example,
  aes(X, Y)
) +
  geom_point(
    colour = "#D97706",
    alpha = 0.4,
    size = 1.2
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    colour = "#933B52"
  ) +
  coord_cartesian(
    xlim = c(-4, 4),
    ylim = c(-4, 4)
  ) +
  labs(
    title = "Conditioning creates dependence",
    subtitle = "Observations with |C| <= 0.20",
    x = "X",
    y = "Y"
  ) +
  theme_research()

p3 <- ggplot(
  performance,
  aes(
    ColliderNoise,
    MeanEstimate,
    colour = Method
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_line() +
  geom_point(size = 3) +
  geom_line(
    data = theory,
    aes(
      x = ColliderNoise,
      y = AdjustedCoefficient
    ),
    inherit.aes = FALSE,
    colour = "#164E63",
    linetype = "dashed"
  ) +
  scale_x_log10(
    breaks = noise_levels
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Adjustment introduces systematic bias",
    subtitle = "Dashed blue line: analytical prediction",
    x = "Collider noise",
    y = "Estimated effect",
    colour = NULL
  ) +
  theme_research()

p4 <- ggplot(
  performance,
  aes(
    ColliderNoise,
    SignificantRate,
    colour = Method
  )
) +
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_line() +
  geom_point(size = 3) +
  scale_x_log10(
    breaks = noise_levels
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Spurious causal discoveries",
    subtitle = "Significant associations despite zero causal effect",
    x = "Collider noise",
    y = "Significant result frequency",
    colour = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "When statistical adjustment creates bias",
    subtitle = paste(
      B,
      "independent experiments per scenario"
    )
  )

print(figure)

# ----------------------------------------------------------
# 10. Export research results
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "02-collider-bias.png"
  ),
  figure,
  width = 14,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "02-collider-bias.pdf"
  ),
  figure,
  width = 14,
  height = 10
)

exports <- list(
  
  "collider-theory.csv" =
    theory,
  
  "collider-simulations.csv" =
    results,
  
  "collider-performance.csv" =
    performance,
  
  "collider-verification.csv" =
    verification,
  
  "collider-example.csv" =
    example,
  
  "collider-example-summary.csv" =
    example_summary
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat("\nCollider bias analysis completed.\n")