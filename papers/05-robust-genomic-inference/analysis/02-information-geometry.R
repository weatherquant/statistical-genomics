library(dplyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

# Reproduce the previous analysis if necessary.

required_objects <- c(
  "Sigma", "mu", "one",
  "signature_results",
  "break_even_summary"
)

if (!all(vapply(
  required_objects,
  exists,
  logical(1),
  inherits = FALSE,
  envir = .GlobalEnv
))) {
  source(
    "papers/05-robust-genomic-inference/analysis/01-covariance-geometry.R"
  )
}

output_dir <- "outputs/robust-genomics"

# ==========================================================
# 1. Information geometry
# ==========================================================

v <- solve(Sigma, mu)
u <- solve(Sigma, one)

A <- sum(mu * v)
B <- sum(one * v)
C <- sum(one * u)

R2 <- B^2 / (A * C)

stopifnot(
  A > 0,
  C > 0,
  R2 > 0,
  R2 < 1
)

VC <- 1 / A

VI <- 1 / (A - B^2 / C)

tau_star <- 1 / sqrt(C * (1 - R2))

geometry_summary <- data.frame(
  Genes = length(mu),
  
  TotalSignalInformation = A,
  
  CommonDirectionInformation = B^2 / C,
  
  InvariantSignalInformation =
    A - B^2 / C,
  
  CommonDirectionAlignment = R2,
  
  InformationRetained = 1 - R2,
  
  ConventionalVariance = VC,
  
  InvariantVariance = VI,
  
  VarianceMultiplier = VI / VC,
  
  ScalePrecision = C,
  
  BreakEvenScaleSD = tau_star,
  
  BreakEvenMultiplicativePercentage =
    100 * (2^tau_star - 1)
)

cat("\nInformation geometry:\n")

print(
  geometry_summary,
  row.names = FALSE
)

# ==========================================================
# 2. Validate analytical identities
# ==========================================================

identity_audit <- data.frame(
  Identity = c(
    "Conventional variance",
    "Invariant variance",
    "Variance multiplier",
    "Break-even uncertainty"
  ),
  
  Error = c(
    abs(
      VC -
        break_even_summary$
        ConventionalSamplingVariance
    ),
    
    abs(
      VI -
        break_even_summary$
        InvariantSamplingVariance
    ),
    
    abs(
      VI / VC -
        1 / (1 - R2)
    ),
    
    abs(
      tau_star -
        break_even_summary$
        BreakEvenScaleSD
    )
  )
)

stopifnot(
  max(identity_audit$Error) < 1e-10
)

# ==========================================================
# 3. Validate optimal partial invariance
# ==========================================================

analytical_comparison <- signature_results |>
  filter(Method == "Scale-aware") |>
  mutate(
    Kappa = ScaleSD^2 * C,
    
    AnalyticalVariance =
      VC * (1 + Kappa) /
      (1 + Kappa * (1 - R2)),
    
    NumericalVariance = TotalVariance,
    
    AbsoluteError = abs(
      AnalyticalVariance -
        NumericalVariance
    ),
    
    AnalyticalScaleLoading =
      B / (
        A * (1 + Kappa * (1 - R2))
      ),
    
    ScaleLoadingError = abs(
      AnalyticalScaleLoading -
        ScaleLoading
    )
  )

stopifnot(
  max(
    analytical_comparison$AbsoluteError
  ) < 1e-10,
  
  max(
    analytical_comparison$ScaleLoadingError
  ) < 1e-10
)

cat("\nAnalytical identity audit:\n")

print(
  identity_audit,
  row.names = FALSE
)

cat("\nPartial invariance validation:\n")

print(
  data.frame(
    MaximumVarianceError = max(
      analytical_comparison$AbsoluteError
    ),
    
    MaximumScaleLoadingError = max(
      analytical_comparison$ScaleLoadingError
    )
  ),
  row.names = FALSE
)

# ==========================================================
# 4. Universal information geometry
# ==========================================================

geometry_grid <- expand.grid(
  Alignment = seq(
    0, 0.95,
    by = 0.01
  ),
  
  Kappa = 10^seq(
    -3, 3,
    length.out = 121
  )
) |>
  mutate(
    InformationRetained =
      1 - Alignment,
    
    ConventionalVarianceRatio =
      1 + Kappa * Alignment,
    
    InvariantVarianceRatio =
      1 / (1 - Alignment),
    
    OptimalVarianceRatio =
      (1 + Kappa) /
      (1 + Kappa * (1 - Alignment)),
    
    RelativeScaleLoading =
      1 /
      (1 + Kappa * (1 - Alignment)),
    
    OptimalGainOverConventional =
      1 -
      OptimalVarianceRatio /
      ConventionalVarianceRatio,
    
    OptimalGainOverInvariant =
      1 -
      OptimalVarianceRatio /
      InvariantVarianceRatio
  )

stopifnot(
  all(
    geometry_grid$OptimalVarianceRatio <=
      geometry_grid$
      ConventionalVarianceRatio + 1e-10
  ),
  
  all(
    geometry_grid$OptimalVarianceRatio <=
      geometry_grid$
      InvariantVarianceRatio + 1e-10
  )
)

# ==========================================================
# 5. Evaluate informative scenarios
# ==========================================================

scenario_results <- expand.grid(
  Alignment = c(
    0.10, 0.25, 0.50, 0.75, 0.90
  ),
  
  Kappa = c(
    0.1, 1, 10, 100
  )
) |>
  mutate(
    Conventional =
      1 + Kappa * Alignment,
    
    Invariant =
      1 / (1 - Alignment),
    
    Optimal =
      (1 + Kappa) /
      (1 + Kappa * (1 - Alignment)),
    
    OptimalGainPercentage =
      100 * (
        1 - Optimal / Conventional
      ),
    
    RelativeScaleLoading =
      1 /
      (1 + Kappa * (1 - Alignment))
  )

cat("\nGeneralised scenario analysis:\n")

print(
  as.data.frame(scenario_results),
  row.names = FALSE
)

# ==========================================================
# 6. Research graphics
# ==========================================================

p1 <- ggplot(
  geometry_grid,
  
  aes(
    Alignment,
    Kappa,
    fill = OptimalGainOverConventional
  )
) +
  geom_raster() +
  scale_y_log10() +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#164E63",
    labels = scales::label_percent()
  ) +
  labs(
    title = "Value of scale-aware optimisation",
    
    subtitle =
      "Variance reduction relative to conventional estimation",
    
    x = "Signal alignment with common scale",
    
    y = "Dimensionless scale uncertainty",
    
    fill = "Reduction"
  ) +
  theme_research()

# Use a regular grid in log uncertainty
# for the raster representation.

p2 <- ggplot(
  geometry_grid |>
    filter(
      round(Alignment, 2) %in%
        c(0.10, 0.25, 0.50, 0.75, 0.90)
    ),
  
  aes(
    Kappa,
    RelativeScaleLoading,
    
    colour = factor(
      round(Alignment, 2)
    )
  )
) +
  geom_line(linewidth = 1.1) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "The transition towards scale invariance",
    
    x = "Dimensionless scale uncertainty",
    
    y = "Remaining relative scale exposure",
    
    colour = "Signal alignment"
  ) +
  theme_research()

figure <- p1 / p2 +
  plot_annotation(
    title = "The information geometry of genomic inference",
    
    subtitle = paste(
      "Analytical characterisation of",
      "precision and robustness"
    )
  )

print(figure)

# ==========================================================
# 7. Export results
# ==========================================================

exports <- list(
  "information-geometry-summary.csv" =
    geometry_summary,
  
  "information-geometry-validation.csv" =
    identity_audit,
  
  "partial-invariance-validation.csv" =
    analytical_comparison,
  
  "universal-information-geometry.csv" =
    geometry_grid,
  
  "information-geometry-scenarios.csv" =
    scenario_results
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
    "02-information-geometry.png"
  ),
  
  figure,
  
  width = 12,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "02-information-geometry.pdf"
  ),
  
  figure,
  
  width = 12,
  height = 10
)

cat(
  "\nInformation geometry analysis completed.\n"
)