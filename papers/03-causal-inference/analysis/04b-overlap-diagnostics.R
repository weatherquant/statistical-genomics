library(dplyr)
library(ggplot2)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/causal-inference"

results <- read.csv(
  file.path(output_dir, "causal-estimates.csv")
)

diagnostics <- read.csv(
  file.path(output_dir, "causal-diagnostics.csv")
)

poor_overlap <- results |>
  filter(Scenario == "Poor overlap")

# ----------------------------------------------------------
# 1. Distribution of estimates
# ----------------------------------------------------------

distribution <- poor_overlap |>
  group_by(Method) |>
  summarise(
    Simulations = n(),
    Minimum = min(Estimate),
    P01 = quantile(Estimate, 0.01),
    P05 = quantile(Estimate, 0.05),
    P25 = quantile(Estimate, 0.25),
    Median = median(Estimate),
    P75 = quantile(Estimate, 0.75),
    P95 = quantile(Estimate, 0.95),
    P99 = quantile(Estimate, 0.99),
    Maximum = max(Estimate),
    MAE = mean(abs(Error)),
    RMSE = sqrt(mean(Error^2)),
    .groups = "drop"
  )

# ----------------------------------------------------------
# 2. Concentration of squared estimation errors
# ----------------------------------------------------------

concentration <- poor_overlap |>
  group_by(Method) |>
  arrange(desc(Error^2), .by_group = TRUE) |>
  mutate(
    Rank = row_number(),
    SquaredError = Error^2,
    ErrorShare = SquaredError / sum(SquaredError),
    CumulativeErrorShare = cumsum(ErrorShare)
  ) |>
  ungroup()

error_summary <- concentration |>
  group_by(Method) |>
  summarise(
    LargestErrorShare = first(ErrorShare),
    
    TopFiveErrorShare =
      sum(head(ErrorShare, 5)),
    
    TopTenErrorShare =
      sum(head(ErrorShare, 10)),
    
    FullRMSE = sqrt(mean(SquaredError)),
    
    RMSEExcludingWorst =
      sqrt(mean(SquaredError[Rank > 1])),
    
    .groups = "drop"
  )

# ----------------------------------------------------------
# 3. Investigate the extreme AIPW experiment
# ----------------------------------------------------------

worst_iteration <- concentration |>
  filter(Method == "AIPW", Rank == 1) |>
  pull(Iteration)

extreme_case <- poor_overlap |>
  filter(Iteration == worst_iteration) |>
  left_join(
    diagnostics,
    by = c("Scenario", "Iteration")
  )

cat("\nDistribution of estimates:\n")
print(as.data.frame(distribution), row.names = FALSE)

cat("\nConcentration of estimation errors:\n")
print(as.data.frame(error_summary), row.names = FALSE)

cat("\nExtreme experiment:\n")
print(as.data.frame(extreme_case), row.names = FALSE)

# ----------------------------------------------------------
# 4. Error concentration graphic
# ----------------------------------------------------------

figure <- concentration |>
  filter(
    Method %in% c(
      "AIPW",
      "Clipped AIPW",
      "Outcome regression",
      "IPW"
    )
  ) |>
  ggplot(
    aes(
      Rank,
      CumulativeErrorShare,
      colour = Method
    )
  ) +
  geom_line(linewidth = 1) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  scale_colour_manual(
    values = c(
      "AIPW" = "#D97706",
      "Clipped AIPW" = "#0D9488",
      "Outcome regression" = "#164E63",
      "IPW" = "#933B52"
    )
  ) +
  labs(
    title = "Concentration of estimation errors",
    subtitle = "Poor-overlap simulation",
    x = "Experiments ranked by largest error",
    y = "Cumulative share of squared error",
    colour = NULL
  ) +
  theme_research()

print(figure)

ggsave(
  file.path(
    output_dir,
    "04b-error-concentration.png"
  ),
  figure,
  width = 10,
  height = 6,
  dpi = 180
)

# ----------------------------------------------------------
# 5. Export publication data
# ----------------------------------------------------------

exports <- list(
  "causal-error-distribution.csv" = distribution,
  "causal-error-concentration.csv" = concentration,
  "causal-error-summary.csv" = error_summary,
  "causal-extreme-case.csv" = extreme_case
)

for (filename in names(exports)) {
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

cat("\nOverlap diagnostics completed.\n")