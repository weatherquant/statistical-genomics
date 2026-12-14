library(Matrix)
library(quadprog)
library(dplyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

set.seed(2037)

# ==========================================================
# 1. Orthogonal decomposition of genomic effects
# ==========================================================

G <- 200

one <- rep(1, G)

I_G <- diag(G)

P <- I_G - tcrossprod(one) / G

beta <- rnorm(G, mean = 0.3, sd = 0.5)

relative_component <- as.vector(P %*% beta)

common_component <- mean(beta) * one

reconstructed_beta <-
  relative_component + common_component

projection_audit <- data.frame(
  Genes = G,
  
  SymmetryError =
    max(abs(P - t(P))),
  
  IdempotenceError =
    max(abs(P %*% P - P)),
  
  CommonDirectionError =
    max(abs(P %*% one)),
  
  ReconstructionError =
    max(abs(beta - reconstructed_beta)),
  
  OrthogonalityError =
    abs(sum(
      relative_component *
        common_component
    )),
  
  ProjectionRank =
    as.integer(Matrix::rankMatrix(P))
)

stopifnot(
  projection_audit$SymmetryError < 1e-10,
  
  projection_audit$IdempotenceError < 1e-10,
  
  projection_audit$CommonDirectionError < 1e-10,
  
  projection_audit$ReconstructionError < 1e-10,
  
  projection_audit$OrthogonalityError < 1e-10,
  
  projection_audit$ProjectionRank == G - 1
)

cat("\nProjection geometry audit:\n")

print(
  projection_audit,
  row.names = FALSE
)

# ==========================================================
# 2. Demonstrate compositional invariance
# ==========================================================

baseline_abundance <- exp(
  rnorm(G, mean = 5, sd = 1)
)

treated_abundance <-
  baseline_abundance * 2^beta

composition <- function(x) {
  x / sum(x)
}

p0 <- composition(
  baseline_abundance
)

p1 <- composition(
  treated_abundance
)

theta <- log2(p1 / p0)

delta <- log2(
  sum(treated_abundance) /
    sum(baseline_abundance)
)

scale_multipliers <- c(
  0.25, 0.5, 1, 2, 4, 10
)

invariance_results <- bind_rows(
  lapply(
    scale_multipliers,
    
    function(k) {
      
      scaled_abundance <-
        k * treated_abundance
      
      scaled_beta <- log2(
        scaled_abundance /
          baseline_abundance
      )
      
      scaled_theta <- log2(
        composition(scaled_abundance) /
          p0
      )
      
      data.frame(
        ScaleMultiplier = k,
        
        AbsoluteEffectShift =
          mean(scaled_beta - beta),
        
        ExpectedEffectShift =
          log2(k),
        
        CompositionError =
          max(abs(
            composition(scaled_abundance) -
              p1
          )),
        
        RelativeEffectError =
          max(abs(
            scaled_theta - theta
          )),
        
        ProjectedEffectError =
          max(abs(
            P %*% scaled_beta -
              P %*% beta
          ))
      )
    }
  )
)

stopifnot(
  max(abs(beta - theta - delta)) < 1e-10,
  
  max(
    invariance_results$CompositionError
  ) < 1e-10,
  
  max(
    invariance_results$RelativeEffectError
  ) < 1e-10,
  
  max(
    invariance_results$ProjectedEffectError
  ) < 1e-10
)

cat("\nCompositional invariance audit:\n")

print(
  as.data.frame(invariance_results),
  row.names = FALSE
)

# ==========================================================
# 3. Spectral decomposition of shared uncertainty
# ==========================================================

sigma <- 0.20

tau <- 0.25

Sigma_sampling <- sigma^2 * I_G

Sigma_scale <- tau^2 * tcrossprod(one)

Sigma_total <-
  Sigma_sampling + Sigma_scale

observed_eigenvalues <- eigen(
  Sigma_total,
  symmetric = TRUE,
  only.values = TRUE
)$values

expected_eigenvalues <- c(
  sigma^2 + G * tau^2,
  
  rep(sigma^2, G - 1)
)

spectral_audit <- data.frame(
  Genes = G,
  
  LargestEigenvalue =
    max(observed_eigenvalues),
  
  ExpectedLargestEigenvalue =
    sigma^2 + G * tau^2,
  
  SmallestEigenvalue =
    min(observed_eigenvalues),
  
  MaximumEigenvalueError =
    max(abs(
      observed_eigenvalues -
        expected_eigenvalues
    )),
  
  CommonDirectionVarianceShare =
    max(observed_eigenvalues) /
    sum(observed_eigenvalues),
  
  ConditionNumber =
    max(observed_eigenvalues) /
    min(observed_eigenvalues)
)

stopifnot(
  spectral_audit$MaximumEigenvalueError <
    1e-8
)

cat("\nSpectral decomposition audit:\n")

print(
  spectral_audit,
  row.names = FALSE
)

# ==========================================================
# 4. General correlated sampling covariance
# ==========================================================

# Construct a positive-definite covariance matrix
# containing heterogeneous gene variances and
# several shared biological factors.

K <- 5

loadings <- matrix(
  rnorm(G * K, sd = 0.08),
  
  nrow = G,
  ncol = K
)

gene_sd <- runif(
  G,
  min = 0.10,
  max = 0.30
)

Sigma <- diag(gene_sd^2) +
  tcrossprod(loadings)

stopifnot(
  min(
    eigen(
      Sigma,
      symmetric = TRUE,
      only.values = TRUE
    )$values
  ) > 0
)

# ==========================================================
# 5. Optimal scale-invariant signature
# ==========================================================

# Construct a heterogeneous biological response.

mu <- rnorm(
  G,
  mean = 0.25,
  sd = 0.30
)

# Ordinary optimal signal-to-noise direction.

v <- solve(Sigma, mu)

u <- solve(Sigma, one)

w_unconstrained <-
  v / sum(mu * v)

# Constrained optimal direction.
#
# Normalisation:
#   w' mu = 1
#
# Scale invariance:
#   w' one = 0

adjustment <- sum(v) / sum(u)

w_direction <- v - adjustment * u

w_invariant <-
  w_direction / sum(mu * w_direction)

# Independent numerical solution.
#
# Minimise:
#   w' Sigma w
#
# Subject to:
#   w' mu = 1
#   w' one = 0

qp <- quadprog::solve.QP(
  Dmat = 2 * Sigma,
  
  dvec = rep(0, G),
  
  Amat = cbind(mu, one),
  
  bvec = c(1, 0),
  
  meq = 2
)

w_qp <- qp$solution

quadratic_variance <- function(w, covariance) {
  
  as.numeric(
    crossprod(
      w,
      covariance %*% w
    )
  )
}

optimisation_audit <- data.frame(
  Genes = G,
  
  UnconstrainedWeightSum =
    sum(w_unconstrained),
  
  InvariantWeightSum =
    sum(w_invariant),
  
  InvariantSignal =
    sum(w_invariant * mu),
  
  AnalyticalVariance =
    quadratic_variance(
      w_invariant,
      Sigma
    ),
  
  NumericalVariance =
    quadratic_variance(
      w_qp,
      Sigma
    ),
  
  MaximumWeightDifference =
    max(abs(w_invariant - w_qp))
)

stopifnot(
  abs(sum(w_invariant)) < 1e-10,
  
  abs(sum(w_invariant * mu) - 1) <
    1e-10,
  
  optimisation_audit$MaximumWeightDifference <
    1e-8
)

cat("\nConstrained optimisation audit:\n")

print(
  optimisation_audit,
  row.names = FALSE
)

# ==========================================================
# 6. Cost and benefit of scale invariance
# ==========================================================

# A scale-invariant signature may sacrifice
# precision when scale is known.
#
# We want to determine when that sacrifice
# becomes worthwhile.

V_unconstrained <- quadratic_variance(
  w_unconstrained,
  Sigma
)

V_invariant <- quadratic_variance(
  w_invariant,
  Sigma
)

scale_loading <- sum(
  w_unconstrained
)

stopifnot(
  V_invariant >= V_unconstrained - 1e-10
)

break_even_tau <- if (
  abs(scale_loading) > 1e-12
) {
  
  sqrt(
    max(
      0,
      V_invariant - V_unconstrained
    )
  ) / abs(scale_loading)
  
} else {
  
  NA_real_
}

# ==========================================================
# 7. Compare three signature strategies
# ==========================================================

# Strategy A:
# Ignore scale uncertainty.
#
# Strategy B:
# Optimise for a specified scale variance.
#
# Strategy C:
# Eliminate common scale exposure entirely.

scale_grid <- seq(
  0,
  max(0.6, 1.5 * break_even_tau,
      na.rm = TRUE),
  length.out = 121
)

signature_results <- bind_rows(
  lapply(
    scale_grid,
    
    function(tau) {
      
      covariance <-
        Sigma + tau^2 * tcrossprod(one)
      
      # Optimal weights conditional on
      # correctly specified scale uncertainty.
      
      direction <- solve(
        covariance,
        mu
      )
      
      w_aware <-
        direction / sum(mu * direction)
      
      weights <- list(
        "Conventional" =
          w_unconstrained,
        
        "Scale-aware" =
          w_aware,
        
        "Scale-invariant" =
          w_invariant
      )
      
      bind_rows(
        lapply(
          names(weights),
          
          function(method) {
            
            w <- weights[[method]]
            
            sampling_variance <-
              quadratic_variance(
                w,
                Sigma
              )
            
            scale_variance <-
              tau^2 * sum(w)^2
            
            total_variance <-
              sampling_variance +
              scale_variance
            
            direct_variance <-
              quadratic_variance(
                w,
                covariance
              )
            
            data.frame(
              ScaleSD = tau,
              
              Method = method,
              
              Signal = sum(w * mu),
              
              ScaleLoading = sum(w),
              
              SamplingVariance =
                sampling_variance,
              
              ScaleVariance =
                scale_variance,
              
              TotalVariance =
                total_variance,
              
              TotalSD =
                sqrt(total_variance),
              
              SignalToNoise =
                abs(sum(w * mu)) /
                sqrt(total_variance),
              
              VarianceIdentityError =
                abs(
                  total_variance -
                    direct_variance
                )
            )
          }
        )
      )
    }
  )
)

stopifnot(
  max(
    signature_results$VarianceIdentityError
  ) < 1e-8,
  
  max(
    abs(signature_results$Signal - 1)
  ) < 1e-8
)

invariant_results <- signature_results |>
  filter(Method == "Scale-invariant")

stopifnot(
  max(
    invariant_results$ScaleVariance
  ) < 1e-10
)

comparison <- signature_results |>
  dplyr::select(
    ScaleSD,
    Method,
    TotalVariance
  ) |>
  tidyr::pivot_wider(
    names_from = Method,
    values_from = TotalVariance
  )

stopifnot(
  all(
    comparison$`Scale-aware` <=
      comparison$Conventional + 1e-10
  ),
  
  all(
    comparison$`Scale-aware` <=
      comparison$`Scale-invariant` + 1e-10
  )
)

# ==========================================================
# 8. Verify the analytical break-even point
# ==========================================================

break_even_summary <- data.frame(
  ConventionalSamplingVariance =
    V_unconstrained,
  
  InvariantSamplingVariance =
    V_invariant,
  
  PrecisionCostPercentage =
    100 * (
      V_invariant / V_unconstrained - 1
    ),
  
  ConventionalScaleLoading =
    scale_loading,
  
  BreakEvenScaleSD =
    break_even_tau,
  
  BreakEvenIdentityError =
    if (is.finite(break_even_tau)) {
      
      abs(
        V_unconstrained +
          break_even_tau^2 *
          scale_loading^2 -
          V_invariant
      )
      
    } else {
      
      NA_real_
    }
)

if (is.finite(break_even_tau)) {
  
  stopifnot(
    break_even_summary$
      BreakEvenIdentityError < 1e-10
  )
}

cat("\nCost of scale invariance:\n")

print(
  break_even_summary,
  row.names = FALSE
)

# ==========================================================
# 9. High-dimensional spectral experiment
# ==========================================================

# Use analytical eigenvalues rather than
# constructing enormous dense matrices.

spectral_grid <- expand.grid(
  Genes = c(
    10, 50, 100, 500,
    1000, 5000, 10000, 20000
  ),
  
  ScaleSD = seq(
    0,
    0.6,
    by = 0.01
  )
) |>
  mutate(
    SamplingSD = sigma,
    
    LargestEigenvalue =
      sigma^2 + Genes * ScaleSD^2,
    
    SmallestEigenvalue =
      sigma^2,
    
    TotalVariance =
      Genes * (sigma^2 + ScaleSD^2),
    
    CommonDirectionVarianceShare =
      LargestEigenvalue / TotalVariance,
    
    ConditionNumber =
      LargestEigenvalue /
      SmallestEigenvalue,
    
    IndependentMeanSD =
      sigma / sqrt(Genes),
    
    ScaleAwareMeanSD =
      sqrt(
        sigma^2 / Genes +
          ScaleSD^2
      ),
    
    UnderstatementFactor =
      ScaleAwareMeanSD /
      IndependentMeanSD
  )

# ==========================================================
# 10. Research graphics
# ==========================================================

method_colours <- c(
  "Conventional" = "#D97706",
  
  "Scale-aware" = "#164E63",
  
  "Scale-invariant" = "#0D9488"
)

p1 <- ggplot(
  signature_results,
  
  aes(
    ScaleSD,
    TotalSD,
    colour = Method
  )
) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "The cost of ignoring shared uncertainty",
    
    subtitle = "All signatures have equal target signal",
    
    x = "Shared scale uncertainty",
    
    y = "Signature estimation uncertainty",
    
    colour = NULL
  ) +
  theme_research()

if (is.finite(break_even_tau)) {
  
  p1 <- p1 +
    geom_vline(
      xintercept = break_even_tau,
      
      linetype = "dashed",
      
      colour = "#64748B"
    )
}

p2 <- ggplot(
  signature_results,
  
  aes(
    ScaleSD,
    ScaleLoading,
    colour = Method
  )
) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Exposure to biological scale",
    
    subtitle = "Zero exposure provides exact invariance",
    
    x = "Shared scale uncertainty",
    
    y = "Sum of signature weights",
    
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  spectral_grid,
  
  aes(
    Genes,
    ScaleSD,
    fill = CommonDirectionVarianceShare
  )
) +
  geom_tile() +
  scale_x_log10() +
  scale_fill_gradient(
    low = "#F1F5F9",
    
    high = "#164E63",
    
    labels = scales::label_percent()
  ) +
  labs(
    title = "Concentration of genomic uncertainty",
    
    x = "Number of genes",
    
    y = "Shared scale uncertainty",
    
    fill = "Variance share"
  ) +
  theme_research()

p4 <- ggplot(
  spectral_grid |>
    filter(
      ScaleSD %in%
        c(0, 0.10, 0.25, 0.50)
    ),
  
  aes(
    Genes,
    UnderstatementFactor,
    
    colour = factor(ScaleSD)
  )
) +
  geom_line(linewidth = 1) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "False precision in large signatures",
    
    x = "Number of genes",
    
    y = "Uncertainty understatement factor",
    
    colour = "Scale uncertainty"
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "The geometry of genomic uncertainty",
    
    subtitle = paste(
      "Analytical covariance models and",
      "constrained statistical optimisation"
    )
  )

print(figure)

# ==========================================================
# 11. Export research results
# ==========================================================

exports <- list(
  "projection-audit.csv" =
    projection_audit,
  
  "compositional-invariance.csv" =
    invariance_results,
  
  "spectral-audit.csv" =
    spectral_audit,
  
  "optimisation-audit.csv" =
    optimisation_audit,
  
  "signature-break-even.csv" =
    break_even_summary,
  
  "signature-performance.csv" =
    signature_results,
  
  "spectral-sensitivity.csv" =
    spectral_grid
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
    "01-covariance-geometry.png"
  ),
  
  figure,
  
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "01-covariance-geometry.pdf"
  ),
  
  figure,
  
  width = 15,
  height = 11
)

cat(
  "\nCovariance geometry analysis completed.\n"
)