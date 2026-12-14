library(airway)
library(SummarizedExperiment)
library(edgeR)
library(dplyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

set.seed(2039)

# ==========================================================
# 1. Load original sequencing measurements
# ==========================================================

data(airway)

metadata <- as.data.frame(colData(airway))

keep_samples <- metadata$albut == "untrt"

counts <- assay(airway)[
  , keep_samples, drop = FALSE
]

metadata <- metadata[
  keep_samples, , drop = FALSE
]

donors <- unique(as.character(metadata$cell))

stopifnot(
  length(donors) == 4,
  all(table(metadata$cell) == 2)
)

# ==========================================================
# 2. Efficient inverse covariance operator
# ==========================================================

make_inverse_operator <- function(X, d, lambda) {
  
  n <- ncol(X)
  
  dinv <- 1 / (lambda * d)
  
  U <- sqrt(
    (1 - lambda) / (n - 1)
  ) * X
  
  DU <- U * dinv
  
  R <- chol(
    diag(n) + crossprod(U, DU)
  )
  
  function(b) {
    
    b <- as.matrix(b)
    
    Db <- b * dinv
    
    rhs <- crossprod(U, Db)
    
    z <- backsolve(
      R,
      forwardsolve(t(R), rhs)
    )
    
    Db - DU %*% z
  }
}

# ==========================================================
# 3. Paired donor expression responses
# ==========================================================

get_paired_effects <- function(expression, meta) {
  
  ids <- unique(as.character(meta$cell))
  
  result <- vapply(
    ids,
    
    function(id) {
      
      treated <- which(
        meta$cell == id &
          meta$dex == "trt"
      )
      
      untreated <- which(
        meta$cell == id &
          meta$dex == "untrt"
      )
      
      stopifnot(
        length(treated) == 1,
        length(untreated) == 1
      )
      
      expression[, treated] -
        expression[, untreated]
    },
    
    numeric(nrow(expression))
  )
  
  rownames(result) <- rownames(expression)
  
  result
}

# ==========================================================
# 4. Leave-one-donor-out validation
# ==========================================================

lambda_grid <- c(
  0.01, 0.05, 0.10,
  0.25, 0.50, 0.75, 1
)

scale_grid <- c(
  0, 0.01, 0.05, 0.10, 0.25
)

fold_results <- list()

fold_audits <- list()

for (held_out in donors) {
  
  cat("\nHeld-out donor:", held_out, "\n")
  
  train_index <- metadata$cell != held_out
  
  test_index <- !train_index
  
  train_meta <- metadata[
    train_index, , drop = FALSE
  ]
  
  test_meta <- metadata[
    test_index, , drop = FALSE
  ]
  
  # Gene filtering uses training donors only.
  
  train_dge <- DGEList(
    counts = counts[
      , train_index, drop = FALSE
    ],
    
    group = factor(train_meta$dex)
  )
  
  keep_genes <- filterByExpr(
    train_dge,
    group = factor(train_meta$dex)
  )
  
  train_dge <- train_dge[
    keep_genes,
    ,
    keep.lib.sizes = FALSE
  ]
  
  test_dge <- DGEList(
    counts = counts[
      keep_genes,
      test_index,
      drop = FALSE
    ]
  )
  
  # Select a normalisation reference using
  # training samples only.
  
  reference_index <- which.min(
    abs(
      log(train_dge$samples$lib.size) -
        median(
          log(train_dge$samples$lib.size)
        )
    )
  )
  
  train_dge <- calcNormFactors(
    train_dge,
    
    method = "TMM",
    
    refColumn = reference_index
  )
  
  # Normalise held-out samples against the
  # fixed training reference.
  
  reference_counts <- train_dge$counts[
    , reference_index
  ]
  
  reference_factor <-
    train_dge$samples$norm.factors[
      reference_index
    ]
  
  test_factors <- vapply(
    seq_len(ncol(test_dge)),
    
    function(j) {
      
      pair_counts <- cbind(
        reference_counts,
        test_dge$counts[, j]
      )
      
      pair_dge <- calcNormFactors(
        DGEList(counts = pair_counts),
        
        method = "TMM",
        
        refColumn = 1
      )
      
      factors <- pair_dge$samples$norm.factors
      
      reference_factor *
        factors[2] / factors[1]
    },
    
    numeric(1)
  )
  
  test_dge$samples$norm.factors <-
    test_factors
  
  # Use a fixed CPM pseudocount rather than
  # independently scaled log-CPM priors.
  
  train_expression <- log2(
    cpm(train_dge, log = FALSE) + 0.5
  )
  
  test_expression <- log2(
    cpm(test_dge, log = FALSE) + 0.5
  )
  
  train_effects <- get_paired_effects(
    train_expression,
    train_meta
  )
  
  test_effect <- as.vector(
    get_paired_effects(
      test_expression,
      test_meta
    )
  )
  
  G <- nrow(train_effects)
  
  n <- ncol(train_effects)
  
  stopifnot(
    n == 3,
    length(test_effect) == G
  )
  
  mu <- rowMeans(train_effects)
  
  X <- sweep(
    train_effects,
    1,
    mu,
    "-"
  )
  
  one <- rep(1, G)
  
  gene_variance <- rowSums(X^2) / (n - 1)
  
  variance_floor <- 0.1 *
    median(gene_variance)
  
  stopifnot(variance_floor > 0)
  
  d <- pmax(
    gene_variance,
    variance_floor
  )
  
  fold_audits[[held_out]] <- data.frame(
    HeldOutDonor = held_out,
    
    TrainingDonors = n,
    
    Genes = G,
    
    EmpiricalRank = qr(X)$rank,
    
    MedianGeneVariance =
      median(gene_variance),
    
    VarianceFloor = variance_floor
  )
  
  # ========================================================
  # 5. Construct signatures from training donors
  # ========================================================
  
  for (lambda in lambda_grid) {
    
    inverse <- make_inverse_operator(
      X,
      d,
      lambda
    )
    
    products <- inverse(
      cbind(mu, one)
    )
    
    v <- products[, 1]
    
    u <- products[, 2]
    
    A <- sum(mu * v)
    
    B <- sum(one * v)
    
    C <- sum(one * u)
    
    stopifnot(
      A > 0,
      C > 0,
      A - B^2 / C > 0
    )
    
    w_conventional <- v / A
    
    w_invariant <-
      (v - B / C * u) /
      (A - B^2 / C)
    
    sampling_variance <- function(w) {
      
      (1 - lambda) *
        sum(crossprod(X, w)^2) / (n - 1) +
        lambda * sum(d * w^2)
    }
    
    for (tau in scale_grid) {
      
      # Scale-aware solution from
      # Sherman-Morrison identity.
      
      direction <- v -
        (tau^2 * B /
           (1 + tau^2 * C)) * u
      
      w_aware <- direction /
        sum(mu * direction)
      
      weights <- list(
        "Conventional" = w_conventional,
        
        "Scale-aware" = w_aware,
        
        "Scale-invariant" = w_invariant
      )
      
      for (method in names(weights)) {
        
        w <- weights[[method]]
        
        training_score <- sum(w * mu)
        
        test_score <- sum(w * test_effect)
        
        scale_loading <- sum(w)
        
        stopifnot(
          abs(training_score - 1) < 1e-8
        )
        
        if (method == "Scale-invariant") {
          
          stopifnot(
            abs(scale_loading) < 1e-8
          )
        }
        
        V <- sampling_variance(w)
        
        # Prediction error relative to the
        # training response mean.
        #
        # Under fixed weights and independent
        # identically distributed donors:
        #
        # Var(new donor - training mean)
        #   = V * (1 + 1/n)
        #
        # Here the weights are estimated from
        # training data, so this is only a
        # naive plug-in benchmark.
        
        predicted_variance <-
          V * (1 + 1 / n)
        
        observed_error <- test_score - 1
        
        # Conditional stress test:
        # expected squared error after adding
        # an independent, zero-mean common
        # shift to the held-out response.
        
        stress_mse <- observed_error^2 +
          tau^2 * scale_loading^2
        
        fold_results[[
          length(fold_results) + 1
        ]] <- data.frame(
          
          HeldOutDonor = held_out,
          
          Genes = G,
          
          Lambda = lambda,
          
          ScaleSD = tau,
          
          Method = method,
          
          TrainingScore = training_score,
          
          TestScore = test_score,
          
          TestError = observed_error,
          
          SquaredError = observed_error^2,
          
          PredictedVariance =
            predicted_variance,
          
          PredictedSD =
            sqrt(predicted_variance),
          
          StandardisedError =
            observed_error /
            sqrt(predicted_variance),
          
          ScaleLoading = scale_loading,
          
          StressMSE = stress_mse,
          
          WeightL1 = sum(abs(w))
        )
      }
    }
  }
}

fold_results <- bind_rows(fold_results)

fold_audits <- bind_rows(fold_audits)

stopifnot(
  nrow(fold_results) ==
    length(donors) *
    length(lambda_grid) *
    length(scale_grid) * 3,
  
  all(is.finite(fold_results$TestScore))
)

# ==========================================================
# 6. Summarise held-out prediction errors
# ==========================================================

validation_summary <- fold_results |>
  group_by(
    Lambda,
    ScaleSD,
    Method
  ) |>
  summarise(
    
    Donors = n(),
    
    MeanTestScore = mean(TestScore),
    
    MeanError = mean(TestError),
    
    RMSE = sqrt(mean(SquaredError)),
    
    MeanPredictedSD =
      sqrt(mean(PredictedVariance)),
    
    ErrorUnderstatementFactor =
      sqrt(
        mean(SquaredError) /
          mean(PredictedVariance)
      ),
    
    StressRMSE =
      sqrt(mean(StressMSE)),
    
    MeanAbsoluteScaleLoading =
      mean(abs(ScaleLoading)),
    
    MeanWeightL1 = mean(WeightL1),
    
    .groups = "drop"
  )

cat("\nTraining fold audit:\n")

print(
  as.data.frame(fold_audits),
  row.names = FALSE
)

cat("\nValidation without added scale uncertainty:\n")

print(
  as.data.frame(
    validation_summary |>
      filter(
        ScaleSD == 0,
        Method != "Scale-aware"
      ) |>
      dplyr::select(
        Lambda,
        Method,
        MeanTestScore,
        RMSE,
        MeanPredictedSD,
        ErrorUnderstatementFactor
      )
  ),
  
  row.names = FALSE
)

cat("\nValidation under scale stress:\n")

print(
  as.data.frame(
    validation_summary |>
      filter(
        Lambda == 0.5,
        ScaleSD %in% c(0, 0.05, 0.25)
      ) |>
      dplyr::select(
        ScaleSD,
        Method,
        RMSE,
        StressRMSE,
        MeanAbsoluteScaleLoading
      )
  ),
  
  row.names = FALSE
)

# ==========================================================
# 7. Research graphics
# ==========================================================

method_colours <- c(
  "Conventional" = "#D97706",
  "Scale-aware" = "#164E63",
  "Scale-invariant" = "#0D9488"
)

baseline <- validation_summary |>
  filter(
    ScaleSD == 0,
    Method != "Scale-aware"
  )

error_comparison <- baseline |>
  dplyr::select(
    Lambda,
    Method,
    RMSE,
    MeanPredictedSD
  ) |>
  tidyr::pivot_longer(
    cols = c(RMSE, MeanPredictedSD),
    
    names_to = "ErrorType",
    
    values_to = "Error"
  ) |>
  mutate(
    ErrorType = recode(
      ErrorType,
      
      RMSE = "Observed held-out error",
      
      MeanPredictedSD =
        "Model-predicted error"
    )
  )

p1 <- ggplot(
  error_comparison,
  
  aes(
    Lambda,
    Error,
    colour = ErrorType
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~ Method) +
  scale_colour_manual(
    values = c(
      "Observed held-out error" = "#D97706",
      "Model-predicted error" = "#164E63"
    )
  ) +
  labs(
    title = "Estimated precision versus observed error",
    
    x = "Covariance regularisation",
    
    y = "Prediction error (log scale)",
    
    colour = NULL
  ) +
  theme_research()

p2 <- ggplot(
  fold_results |>
    filter(
      ScaleSD == 0,
      Method == "Scale-invariant"
    ),
  
  aes(
    Lambda,
    TestScore,
    colour = HeldOutDonor
  )
) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed"
  ) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    title = "Does the signature generalise to new donors?",
    
    subtitle = "Training response is normalised to one",
    
    x = "Covariance regularisation",
    
    y = "Held-out donor response",
    
    colour = "Donor"
  ) +
  theme_research()

p3 <- ggplot(
  validation_summary |>
    filter(Lambda == 0.5),
  
  aes(
    ScaleSD,
    StressRMSE,
    colour = Method
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Sensitivity to additional common scale error",
    
    subtitle = "Conditional analytical stress test",
    
    x = "Additional scale uncertainty",
    
    y = "Stressed prediction error",
    
    colour = NULL
  ) +
  theme_research()

figure <- p1 / (p2 | p3) +
  plot_annotation(
    title = "Out-of-sample genomic signature validation",
    
    subtitle =
      "Four leave-one-donor-out validation folds"
  )

print(figure)

# ==========================================================
# 8. Export results
# ==========================================================

exports <- list(
  
  "donor-validation-folds.csv" =
    fold_audits,
  
  "donor-validation-results.csv" =
    fold_results,
  
  "donor-validation-summary.csv" =
    validation_summary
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
    "04-donor-validation.png"
  ),
  
  figure,
  
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "04-donor-validation.pdf"
  ),
  
  figure,
  
  width = 15,
  height = 11
)

cat(
  "\nIndependent donor validation completed.\n"
)