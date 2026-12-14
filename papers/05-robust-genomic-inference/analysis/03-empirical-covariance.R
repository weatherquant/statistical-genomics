library(airway)
library(SummarizedExperiment)
library(edgeR)
library(dplyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

# ==========================================================
# 1. Prepare paired RNA-seq data
# ==========================================================

data(airway)

metadata <- as.data.frame(
  colData(airway)
)

keep_samples <- metadata$albut == "untrt"

counts <- assay(airway)[
  , keep_samples, drop = FALSE
]

metadata <- metadata[
  keep_samples, , drop = FALSE
]

stopifnot(
  ncol(counts) == 8,
  length(unique(metadata$cell)) == 4,
  all(table(metadata$cell) == 2)
)

group <- factor(metadata$dex)

dge <- edgeR::DGEList(
  counts = counts,
  group = group
)

keep_genes <- edgeR::filterByExpr(
  dge,
  group = group
)

dge <- dge[
  keep_genes,
  ,
  keep.lib.sizes = FALSE
]

dge <- edgeR::calcNormFactors(
  dge,
  method = "TMM"
)

log_expression <- edgeR::cpm(
  dge,
  log = TRUE,
  prior.count = 2
)

donors <- unique(
  as.character(metadata$cell)
)

paired_effects <- vapply(
  donors,
  
  function(donor) {
    
    treated <- which(
      metadata$cell == donor &
        metadata$dex == "trt"
    )
    
    untreated <- which(
      metadata$cell == donor &
        metadata$dex == "untrt"
    )
    
    stopifnot(
      length(treated) == 1,
      length(untreated) == 1
    )
    
    log_expression[, treated] -
      log_expression[, untreated]
  },
  
  numeric(nrow(log_expression))
)

rownames(paired_effects) <-
  rownames(log_expression)

colnames(paired_effects) <- donors

G <- nrow(paired_effects)
n <- ncol(paired_effects)

mu <- rowMeans(paired_effects)

X <- sweep(
  paired_effects,
  1,
  mu,
  "-"
)

one <- rep(1, G)

gene_variance <- rowSums(X^2) /
  (n - 1)

# ==========================================================
# 2. Audit the high-dimensional problem
# ==========================================================

singular_values <- svd(
  X,
  nu = 0,
  nv = 0
)$d

empirical_rank <- sum(
  singular_values >
    max(singular_values) * 1e-10
)

nonzero_eigenvalues <-
  singular_values^2 / (n - 1)

dataset_audit <- data.frame(
  Genes = G,
  
  Donors = n,
  
  CovarianceParameters =
    as.double(G) * (G + 1) / 2,
  
  MaximumCovarianceRank = n - 1,
  
  ObservedCovarianceRank =
    empirical_rank,
  
  UnidentifiedCovarianceDimensions =
    G - empirical_rank,
  
  DenseCovarianceGB =
    as.double(G)^2 * 8 / 1e9,
  
  ObservationMatrixMB =
    as.double(G) * n * 8 / 1e6,
  
  MedianGeneVariance =
    median(gene_variance)
)

cat("\nEmpirical covariance audit:\n")

print(
  dataset_audit,
  row.names = FALSE
)

stopifnot(
  empirical_rank <= n - 1
)

# ==========================================================
# 3. Stabilise diagonal variance estimates
# ==========================================================

# A deliberately simple regularisation target.
# The floor prevents near-zero empirical variances
# from dominating the signature weights.

variance_floor <- 0.10 *
  median(gene_variance)

stopifnot(
  is.finite(variance_floor),
  variance_floor > 0
)

target_variance <- pmax(
  gene_variance,
  variance_floor
)

# ==========================================================
# 4. Efficient inverse covariance operator
# ==========================================================

make_inverse_operator <- function(
    X,
    target_variance,
    lambda
) {
  
  stopifnot(
    lambda > 0,
    lambda <= 1,
    all(target_variance > 0)
  )
  
  n <- ncol(X)
  
  diagonal_inverse <-
    1 / (lambda * target_variance)
  
  U <- sqrt(
    (1 - lambda) / (n - 1)
  ) * X
  
  DU <- U * diagonal_inverse
  
  small_matrix <-
    diag(n) + crossprod(U, DU)
  
  small_chol <- chol(small_matrix)
  
  function(b) {
    
    b <- as.matrix(b)
    
    Db <- b * diagonal_inverse
    
    rhs <- crossprod(U, Db)
    
    solution <- backsolve(
      small_chol,
      
      forwardsolve(
        t(small_chol),
        rhs
      )
    )
    
    Db - DU %*% solution
  }
}

# ==========================================================
# 5. Independently validate Woodbury inversion
# ==========================================================

set.seed(2038)

subset_index <- sample(
  seq_len(G),
  min(200, G)
)

Xs <- X[
  subset_index, , drop = FALSE
]

ds <- target_variance[subset_index]

bs <- cbind(
  mu[subset_index],
  one[subset_index]
)

lambda_values <- c(
  0.01, 0.05, 0.10,
  0.25, 0.50, 0.75, 1
)

inverse_validation <- bind_rows(
  lapply(
    lambda_values,
    
    function(lambda) {
      
      dense_covariance <-
        (1 - lambda) *
        tcrossprod(Xs) / (n - 1) +
        lambda * diag(ds)
      
      dense_solution <- solve(
        dense_covariance,
        bs
      )
      
      inverse_operator <-
        make_inverse_operator(
          Xs,
          ds,
          lambda
        )
      
      efficient_solution <-
        inverse_operator(bs)
      
      data.frame(
        Lambda = lambda,
        
        MaximumAbsoluteError =
          max(abs(
            dense_solution -
              efficient_solution
          )),
        
        RelativeError =
          sqrt(sum(
            (dense_solution -
               efficient_solution)^2
          )) /
          sqrt(sum(dense_solution^2))
      )
    }
  )
)

stopifnot(
  max(
    inverse_validation$RelativeError
  ) < 1e-8
)

cat("\nWoodbury inversion validation:\n")

print(
  as.data.frame(inverse_validation),
  row.names = FALSE
)

# ==========================================================
# 6. Transcriptome-wide information geometry
# ==========================================================

geometry_results <- bind_rows(
  lapply(
    lambda_values,
    
    function(lambda) {
      
      inverse_operator <-
        make_inverse_operator(
          X,
          target_variance,
          lambda
        )
      
      inverse_products <-
        inverse_operator(
          cbind(mu, one)
        )
      
      v <- inverse_products[, 1]
      u <- inverse_products[, 2]
      
      A <- sum(mu * v)
      B <- sum(one * v)
      C <- sum(one * u)
      
      R2 <- B^2 / (A * C)
      
      stopifnot(
        A > 0,
        C > 0,
        R2 >= 0,
        R2 < 1
      )
      
      w_conventional <- v / A
      
      w_invariant <-
        (v - B / C * u) /
        (A - B^2 / C)
      
      stopifnot(
        abs(sum(w_invariant)) < 1e-8,
        
        abs(
          sum(w_invariant * mu) - 1
        ) < 1e-8
      )
      
      data.frame(
        Lambda = lambda,
        
        Genes = G,
        
        SignalInformation = A,
        
        ScalePrecision = C,
        
        CommonDirectionAlignment = R2,
        
        InformationRetained = 1 - R2,
        
        ConventionalVariance = 1 / A,
        
        InvariantVariance =
          1 / (A - B^2 / C),
        
        VarianceMultiplier =
          1 / (1 - R2),
        
        ConventionalScaleLoading =
          sum(w_conventional),
        
        InvariantScaleLoading =
          sum(w_invariant),
        
        BreakEvenScaleSD =
          if (abs(B) > 1e-12) {
            1 / sqrt(C * (1 - R2))
          } else {
            NA_real_
          },
        
        ConventionalWeightL1 =
          sum(abs(w_conventional)),
        
        InvariantWeightL1 =
          sum(abs(w_invariant))
      )
    }
  )
) |>
  mutate(
    BreakEvenMultiplicativePercentage =
      100 * (2^BreakEvenScaleSD - 1)
  )

cat("\nEmpirical information geometry:\n")

print(
  as.data.frame(geometry_results),
  row.names = FALSE
)

# ==========================================================
# 7. Scale uncertainty sensitivity
# ==========================================================

scale_grid <- c(
  0, 0.005, 0.01, 0.02,
  0.05, 0.10, 0.20, 0.50
)

sensitivity_results <- bind_rows(
  lapply(
    seq_len(nrow(geometry_results)),
    
    function(i) {
      
      g <- geometry_results[i, ]
      
      r <- g$CommonDirectionAlignment
      
      kappa <- scale_grid^2 *
        g$ScalePrecision
      
      data.frame(
        Lambda = g$Lambda,
        
        ScaleSD = scale_grid,
        
        Kappa = kappa,
        
        ConventionalVarianceRatio =
          1 + kappa * r,
        
        InvariantVarianceRatio =
          1 / (1 - r),
        
        OptimalVarianceRatio =
          (1 + kappa) /
          (1 + kappa * (1 - r)),
        
        OptimalGain =
          kappa^2 * r * (1 - r) /
          (
            1 + kappa +
              kappa^2 * r * (1 - r)
          ),
        
        MaximumPossibleGain =
          (kappa / (kappa + 2))^2
      )
    }
  )
)

stopifnot(
  all(
    sensitivity_results$OptimalGain <=
      sensitivity_results$
      MaximumPossibleGain + 1e-10
  )
)

# ==========================================================
# 8. Research graphics
# ==========================================================

p1 <- ggplot(
  geometry_results,
  
  aes(
    Lambda,
    CommonDirectionAlignment
  )
) +
  geom_line(
    colour = "#164E63",
    linewidth = 1.1
  ) +
  geom_point(
    colour = "#164E63",
    size = 2.5
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Sensitivity of genomic information geometry",
    
    subtitle =
      "Dependence on covariance regularisation",
    
    x = "Regularisation strength",
    
    y = "Signal aligned with common scale"
  ) +
  theme_research()

p2 <- ggplot(
  geometry_results,
  
  aes(
    Lambda,
    BreakEvenMultiplicativePercentage
  )
) +
  geom_line(
    colour = "#D97706",
    linewidth = 1.1
  ) +
  geom_point(
    colour = "#D97706",
    size = 2.5
  ) +
  labs(
    title = "Break-even scale uncertainty",
    
    x = "Regularisation strength",
    
    y = "Multiplicative scale uncertainty (%)"
  ) +
  theme_research()

p3 <- ggplot(
  sensitivity_results |>
    filter(ScaleSD > 0),
  
  aes(
    ScaleSD,
    OptimalGain,
    colour = factor(Lambda)
  )
) +
  geom_line(linewidth = 1) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Modelled value of scale-aware estimation",
    
    x = "Shared scale uncertainty (log2 units)",
    
    y = "Variance reduction",
    
    colour = "Regularisation"
  ) +
  theme_research()

figure <- (p1 | p2) / p3 +
  plot_annotation(
    title = "High-dimensional genomic information geometry",
    
    subtitle = paste(
      "Airway RNA-seq data:",
      G,
      "genes and",
      n,
      "paired donors"
    )
  )

print(figure)

# ==========================================================
# 9. Export research results
# ==========================================================

exports <- list(
  "empirical-covariance-audit.csv" =
    dataset_audit,
  
  "woodbury-validation.csv" =
    inverse_validation,
  
  "empirical-information-geometry.csv" =
    geometry_results,
  
  "empirical-scale-sensitivity.csv" =
    sensitivity_results,
  
  "empirical-covariance-spectrum.csv" =
    data.frame(
      Dimension = seq_along(
        nonzero_eigenvalues
      ),
      
      Eigenvalue =
        nonzero_eigenvalues
    )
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
    "03-empirical-covariance.png"
  ),
  
  figure,
  
  width = 14,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "03-empirical-covariance.pdf"
  ),
  
  figure,
  
  width = 14,
  height = 10
)

cat(
  "\nEmpirical covariance analysis completed.\n"
)