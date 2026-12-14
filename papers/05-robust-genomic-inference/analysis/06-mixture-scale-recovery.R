library(dplyr)
library(tidyr)
library(edgeR)
library(DESeq2)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

set.seed(2040)

# ==========================================================
# 1. Load prepared SEQC data
# ==========================================================

seqc_data <- readRDS(
  "data/processed/calibrated-rnaseq/seqc-aggregated.rds"
)

annotation <- seqc_data$Annotation
counts <- seqc_data$Counts
metadata <- seqc_data$Metadata

# Primary analysis: locally prepared libraries.
# Retain vendor-prepared replicate 5 for later validation.

keep <- metadata$Replicate %in%
  as.character(1:4)

counts <- counts[, keep, drop = FALSE]
metadata <- metadata[keep, , drop = FALSE]

human_counts <- counts[
  !annotation$IsERCC,
  ,
  drop = FALSE
]

stopifnot(
  ncol(human_counts) == 32,
  all(table(
    metadata$Laboratory,
    metadata$Sample
  ) == 4)
)

# ==========================================================
# 2. Construct laboratory-level expression profiles
# ==========================================================

sample_names <- c("A", "B", "C", "D")

laboratories <- unique(
  metadata$Laboratory
)

profiles <- list()

for (lab in laboratories) {
  
  pooled <- vapply(
    sample_names,
    
    function(sample) {
      
      rowSums(
        human_counts[
          ,
          metadata$Laboratory == lab &
            metadata$Sample == sample,
          drop = FALSE
        ]
      )
    },
    
    numeric(nrow(human_counts))
  )
  
  rownames(pooled) <- rownames(human_counts)
  
  colnames(pooled) <- sample_names
  
  proportions <- sweep(
    pooled,
    2,
    colSums(pooled),
    "/"
  )
  
  profiles[[lab]] <- list(
    Counts = pooled,
    Proportions = proportions
  )
}

# ==========================================================
# 3. Define common eligible genes
# ==========================================================

# Require adequate pooled counts in every sample
# at both laboratories.
#
# This is a development benchmark, not an untouched
# external laboratory validation.

eligible <- Reduce(
  intersect,
  
  lapply(
    profiles,
    
    function(x) {
      
      rownames(x$Counts)[
        apply(x$Counts >= 100, 1, all)
      ]
    }
  )
)

training_genes <- sample(
  eligible,
  floor(0.7 * length(eligible))
)

testing_genes <- setdiff(
  eligible,
  training_genes
)

stopifnot(
  length(intersect(
    training_genes,
    testing_genes
  )) == 0
)

gene_split <- data.frame(
  EntrezID = eligible,
  
  Partition = ifelse(
    eligible %in% training_genes,
    "Training",
    "Testing"
  )
)

cat("\nGene partition:\n")

print(table(gene_split$Partition))

# ==========================================================
# 4. Define mathematical mixture relationships
# ==========================================================

mixture_function <- function(x) {
  
  r <- 2^x
  
  log2(
    (3 * r + 1) /
      (r + 3)
  )
}

mixture_derivative <- function(x) {
  
  r <- 2^x
  
  8 * r /
    ((3 * r + 1) * (r + 3))
}

# Construct sample scales from the underlying
# A/B scale under ideal linear mixing.

implied_scales <- function(a) {
  
  c(
    A = a,
    B = 1,
    C = 0.75 * a + 0.25,
    D = 0.25 * a + 0.75
  )
}

# ==========================================================
# 5. Estimate scale independently from C and D
# ==========================================================

fit_mixture_fraction <- function(
    p,
    genes,
    mixture
) {
  
  p <- p[genes, , drop = FALSE]
  
  objective <- function(alpha) {
    
    predicted <-
      alpha * p[, "A"] +
      (1 - alpha) * p[, "B"]
    
    residual <-
      log2(p[, mixture]) -
      log2(predicted)
    
    mean(residual^2)
  }
  
  fit <- optimize(
    objective,
    interval = c(0.0001, 0.9999),
    tol = 1e-10
  )
  
  alpha <- fit$minimum
  
  a <- if (mixture == "C") {
    
    alpha / (3 * (1 - alpha))
    
  } else {
    
    3 * alpha / (1 - alpha)
  }
  
  c(
    Alpha = alpha,
    ScaleA = a,
    Objective = fit$objective
  )
}

# ==========================================================
# 6. Joint constrained scale estimation
# ==========================================================

fit_joint_scale <- function(p, genes) {
  
  p <- p[genes, , drop = FALSE]
  
  objective <- function(log_scale) {
    
    a <- 2^log_scale
    
    scales <- implied_scales(a)
    
    corrected <- sweep(
      p,
      2,
      scales,
      "*"
    )
    
    predicted_c <-
      0.75 * corrected[, "A"] +
      0.25 * corrected[, "B"]
    
    predicted_d <-
      0.25 * corrected[, "A"] +
      0.75 * corrected[, "B"]
    
    error_c <-
      log2(corrected[, "C"]) -
      log2(predicted_c)
    
    error_d <-
      log2(corrected[, "D"]) -
      log2(predicted_d)
    
    mean(
      (error_c^2 + error_d^2) / 2
    )
  }
  
  fit <- optimize(
    objective,
    interval = c(-5, 5),
    tol = 1e-10
  )
  
  list(
    Scale = implied_scales(
      2^fit$minimum
    ),
    
    LogScaleA = fit$minimum,
    
    Objective = fit$objective
  )
}

# ==========================================================
# 7. Define conventional normalisation benchmarks
# ==========================================================

normalisation_scales <- function(
    pooled,
    genes
) {
  
  training <- pooled[
    genes, , drop = FALSE
  ]
  
  # Preserve full endogenous library sizes.
  
  library_sizes <- colSums(pooled)
  
  dge <- DGEList(
    counts = training,
    lib.size = library_sizes
  )
  
  dge <- calcNormFactors(
    dge,
    method = "TMM"
  )
  
  tmm <- 1 / dge$samples$norm.factors
  
  names(tmm) <- colnames(pooled)
  
  # Median-of-ratios factors estimated
  # using training genes only.
  
  mor <- DESeq2::estimateSizeFactorsForMatrix(
    training
  )
  
  names(mor) <- colnames(pooled)
  
  mor <- library_sizes / mor
  
  list(
    
    "Total count" =
      setNames(
        rep(1, 4),
        sample_names
      ),
    
    "TMM" =
      tmm / tmm["B"],
    
    "Median of ratios" =
      mor / mor["B"]
  )
}

# ==========================================================
# 8. Evaluate experimental mixture reconstruction
# ==========================================================

evaluate_method <- function(
    p,
    scales,
    genes,
    laboratory,
    method,
    partition
) {
  
  corrected <- sweep(
    p[genes, , drop = FALSE],
    2,
    scales,
    "*"
  )
  
  predicted_c <-
    0.75 * corrected[, "A"] +
    0.25 * corrected[, "B"]
  
  predicted_d <-
    0.25 * corrected[, "A"] +
    0.75 * corrected[, "B"]
  
  x <- log2(
    corrected[, "A"] /
      corrected[, "B"]
  )
  
  y <- log2(
    corrected[, "C"] /
      corrected[, "D"]
  )
  
  data.frame(
    
    Laboratory = laboratory,
    
    Method = method,
    
    Partition = partition,
    
    EntrezID = genes,
    
    AB = x,
    
    CD = y,
    
    ExpectedCD =
      mixture_function(x),
    
    ResidualCD =
      y - mixture_function(x),
    
    ResidualC =
      log2(corrected[, "C"]) -
      log2(predicted_c),
    
    ResidualD =
      log2(corrected[, "D"]) -
      log2(predicted_d),
    
    MixtureSensitivity =
      mixture_derivative(x),
    
    row.names = NULL
  )
}

# ==========================================================
# 9. Fit and evaluate all methods
# ==========================================================

scale_results <- list()
consistency_results <- list()
gene_results <- list()

for (lab in laboratories) {
  
  pooled <- profiles[[lab]]$Counts
  p <- profiles[[lab]]$Proportions
  
  fit_c <- fit_mixture_fraction(
    p,
    training_genes,
    "C"
  )
  
  fit_d <- fit_mixture_fraction(
    p,
    training_genes,
    "D"
  )
  
  joint <- fit_joint_scale(
    p,
    training_genes
  )
  
  consistency_results[[lab]] <-
    data.frame(
      
      Laboratory = lab,
      
      AlphaC = fit_c["Alpha"],
      
      AlphaD = fit_d["Alpha"],
      
      ScaleFromC = fit_c["ScaleA"],
      
      ScaleFromD = fit_d["ScaleA"],
      
      JointScale = joint$Scale["A"],
      
      ScaleDisagreementPercentage =
        100 * (
          fit_c["ScaleA"] /
            fit_d["ScaleA"] - 1
        ),
      
      row.names = NULL
    )
  
  methods <- normalisation_scales(
    pooled,
    training_genes
  )
  
  methods[["Mixture constrained"]] <-
    joint$Scale
  
  for (method in names(methods)) {
    
    scales <- methods[[method]]
    
    stopifnot(
      all(is.finite(scales)),
      all(scales > 0),
      abs(scales["B"] - 1) < 1e-10
    )
    
    scale_results[[
      length(scale_results) + 1
    ]] <- data.frame(
      
      Laboratory = lab,
      
      Method = method,
      
      ScaleA = scales["A"],
      
      ScaleB = scales["B"],
      
      ScaleC = scales["C"],
      
      ScaleD = scales["D"],
      
      LogScaleAB =
        log2(scales["A"] / scales["B"]),
      
      LogScaleCD =
        log2(scales["C"] / scales["D"]),
      
      row.names = NULL
    )
    
    partitions <- list(
      Training = training_genes,
      Testing = testing_genes
    )
    
    for (partition in names(partitions)) {
      
      gene_results[[
        length(gene_results) + 1
      ]] <- evaluate_method(
        
        p = p,
        
        scales = scales,
        
        genes = partitions[[partition]],
        
        laboratory = lab,
        
        method = method,
        
        partition = partition
      )
    }
  }
}

scale_results <- bind_rows(scale_results)

consistency_results <- bind_rows(
  consistency_results
)

gene_results <- bind_rows(gene_results)

# ==========================================================
# 10. Summarise empirical performance
# ==========================================================

performance_summary <- gene_results |>
  group_by(
    Laboratory,
    Method,
    Partition
  ) |>
  summarise(
    
    Genes = n(),
    
    RMSE_C =
      sqrt(mean(ResidualC^2)),
    
    RMSE_D =
      sqrt(mean(ResidualD^2)),
    
    JointRMSE =
      sqrt(mean(
        (ResidualC^2 + ResidualD^2) / 2
      )),
    
    RMSE_CD =
      sqrt(mean(ResidualCD^2)),
    
    MedianAbsoluteErrorCD =
      median(abs(ResidualCD)),
    
    MeanErrorCD =
      mean(ResidualCD),
    
    BoundViolations =
      sum(abs(CD) > log2(3)),
    
    BoundViolationRate =
      mean(abs(CD) > log2(3)),
    
    SensitivityVariance =
      var(MixtureSensitivity),
    
    .groups = "drop"
  )

cat("\nEstimated normalisation scales:\n")

print(
  as.data.frame(scale_results),
  row.names = FALSE
)

cat("\nIndependent mixture consistency:\n")

print(
  as.data.frame(consistency_results),
  row.names = FALSE
)

cat("\nHeld-out gene performance:\n")

print(
  as.data.frame(
    performance_summary |>
      filter(Partition == "Testing") |>
      dplyr::select(
        Laboratory,
        Method,
        Genes,
        JointRMSE,
        RMSE_CD,
        MeanErrorCD,
        BoundViolationRate
      )
  ),
  
  row.names = FALSE
)

# ==========================================================
# 11. Numerical identification diagnostics
# ==========================================================

identification_results <- gene_results |>
  filter(
    Method == "Mixture constrained",
    Partition == "Training"
  ) |>
  group_by(Laboratory) |>
  group_modify(
    
    function(data, key) {
      
      J <- cbind(
        -data$MixtureSensitivity,
        1
      )
      
      information <- crossprod(J)
      
      G <- nrow(J)
      
      sensitivity_variance <- mean(
        (
          data$MixtureSensitivity -
            mean(data$MixtureSensitivity)
        )^2
      )
      
      determinant <- det(information)
      
      theoretical <-
        G^2 * sensitivity_variance
      
      eigenvalues <- eigen(
        information,
        symmetric = TRUE,
        only.values = TRUE
      )$values
      
      data.frame(
        
        Genes = G,
        
        MeanSensitivity =
          mean(data$MixtureSensitivity),
        
        SensitivityVariance =
          sensitivity_variance,
        
        Determinant =
          determinant,
        
        TheoreticalDeterminant =
          theoretical,
        
        RelativeIdentityError =
          abs(determinant - theoretical) /
          max(abs(theoretical), 1e-12),
        
        ConditionNumber =
          max(eigenvalues) /
          min(eigenvalues)
      )
    }
  ) |>
  ungroup()

stopifnot(
  max(
    identification_results$
      RelativeIdentityError
  ) < 1e-8
)

cat("\nLocal identification diagnostics:\n")

print(
  as.data.frame(identification_results),
  row.names = FALSE
)

# ==========================================================
# 12. Research graphics
# ==========================================================

method_colours <- c(
  "Total count" = "#64748B",
  "TMM" = "#164E63",
  "Median of ratios" = "#D97706",
  "Mixture constrained" = "#0D9488"
)

theory <- data.frame(
  AB = seq(-15, 15, length.out = 500)
)

theory$CD <- mixture_function(theory$AB)

plot_genes <- gene_results |>
  filter(Partition == "Testing")

p1 <- ggplot(
  plot_genes,
  
  aes(AB, CD)
) +
  geom_point(
    alpha = 0.12,
    size = 0.5,
    colour = "#164E63"
  ) +
  geom_line(
    data = theory,
    
    aes(AB, CD),
    
    colour = "#D97706",
    linewidth = 1
  ) +
  geom_hline(
    yintercept = c(
      -log2(3),
      log2(3)
    ),
    
    linetype = "dashed",
    colour = "#933B52"
  ) +
  facet_grid(Laboratory ~ Method) +
  labs(
    title = "Observed and theoretical RNA mixture relationships",
    
    subtitle =
      "Evaluation using held-out genes",
    
    x = "A/B log2 expression ratio",
    
    y = "C/D log2 expression ratio"
  ) +
  theme_research()

p2 <- ggplot(
  performance_summary |>
    filter(Partition == "Testing"),
  
  aes(
    Method,
    JointRMSE,
    fill = Method
  )
) +
  geom_col(width = 0.7) +
  facet_wrap(~ Laboratory) +
  scale_fill_manual(
    values = method_colours
  ) +
  coord_flip() +
  labs(
    title = "Held-out mixture reconstruction error",
    
    x = NULL,
    
    y = "Joint log2 RMSE"
  ) +
  theme_research() +
  theme(legend.position = "none")

p3 <- ggplot(
  scale_results,
  
  aes(
    Method,
    ScaleA,
    colour = Laboratory
  )
) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed"
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 3
  ) +
  coord_flip() +
  labs(
    title = "Recovered relative RNA scale",
    
    x = NULL,
    
    y = "Sample A relative to B",
    
    colour = "Laboratory"
  ) +
  theme_research()

figure <- p1 / (p2 | p3) +
  plot_layout(
    heights = c(1.5, 1)
  ) +
  plot_annotation(
    title = "Recovering genomic scale through experimental constraints",
    
    subtitle =
      "SEQC reference RNA mixtures"
  )

print(figure)

# ==========================================================
# 13. Export results
# ==========================================================

exports <- list(
  
  "seqc-gene-partition.csv" =
    gene_split,
  
  "seqc-scale-estimates.csv" =
    scale_results,
  
  "seqc-mixture-consistency.csv" =
    consistency_results,
  
  "seqc-mixture-performance.csv" =
    performance_summary,
  
  "seqc-mixture-gene-results.csv" =
    gene_results,
  
  "seqc-identification-diagnostics.csv" =
    identification_results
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
    "06-mixture-scale-recovery.png"
  ),
  
  figure,
  
  width = 18,
  height = 12,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "06-mixture-scale-recovery.pdf"
  ),
  
  figure,
  
  width = 18,
  height = 12
)

cat(
  "\nExperimental mixture scale recovery completed.\n"
)