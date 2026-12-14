library(seqc)
library(dplyr)
library(tidyr)
library(edgeR)
library(DESeq2)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

# ==========================================================
# 1. Load existing estimator functions
# ==========================================================

required_functions <- c(
  "implied_scales",
  "fit_joint_scale",
  "fit_mixture_fraction",
  "normalisation_scales",
  "evaluate_method",
  "mixture_function",
  "mixture_derivative"
)

available <- vapply(
  required_functions,
  exists,
  logical(1),
  mode = "function"
)

if (!all(available)) {
  
  source(
    paste0(
      "papers/05-robust-genomic-inference/",
      "analysis/06-mixture-scale-recovery.R"
    )
  )
}

sample_names <- c("A", "B", "C", "D")

# ==========================================================
# 2. Freeze development calibration
# ==========================================================

development_scales <- read.csv(
  file.path(
    output_dir,
    "seqc-scale-estimates.csv"
  )
)

development_partition <- read.csv(
  file.path(
    output_dir,
    "seqc-gene-partition.csv"
  ),
  colClasses = "character"
)

development_fit <- development_scales |>
  filter(Method == "Mixture constrained")

stopifnot(
  nrow(development_fit) == 2,
  all(development_fit$ScaleA > 0)
)

external_scale_a <- exp(
  mean(log(development_fit$ScaleA))
)

external_scales <- implied_scales(
  external_scale_a
)

training_genes_fixed <-
  development_partition$EntrezID[
    development_partition$Partition ==
      "Training"
  ]

testing_genes_fixed <-
  development_partition$EntrezID[
    development_partition$Partition ==
      "Testing"
  ]

cat("\nFrozen external calibration:\n")

print(external_scales)

# ==========================================================
# 3. Prepare previously unused laboratories
# ==========================================================

validation_laboratories <- c(
  "AGR",
  "CNL",
  "COH",
  "NVS"
)

prepare_external_lab <- function(lab) {
  
  dataset_name <- paste0(
    "ILM_refseq_gene_",
    lab
  )
  
  data_environment <- new.env()
  
  data(
    list = dataset_name,
    package = "seqc",
    envir = data_environment
  )
  
  dataset <- get(
    dataset_name,
    envir = data_environment
  )
  
  stopifnot(
    identical(
      names(dataset)[1:4],
      c(
        "EntrezID",
        "Symbol",
        "GeneLength",
        "IsERCC"
      )
    )
  )
  
  annotation <- dataset[, 1:4]
  
  counts <- as.matrix(
    dataset[, -(1:4)]
  )
  
  rownames(counts) <- as.character(
    annotation$EntrezID
  )
  
  stopifnot(
    !anyDuplicated(rownames(counts)),
    !anyNA(annotation$IsERCC),
    all(is.finite(counts)),
    all(counts >= 0)
  )
  
  pattern <- paste0(
    "^([ABCD])_([1-4])_",
    "(L[0-9]+)_(FlowCell[^_]+)$"
  )
  
  keep <- grepl(
    pattern,
    colnames(counts)
  )
  
  counts <- counts[
    !annotation$IsERCC,
    keep,
    drop = FALSE
  ]
  
  identifiers <- colnames(counts)
  
  samples <- sub(
    "_.*$",
    "",
    identifiers
  )
  
  replicates <- sub(
    "^[ABCD]_([^_]+)_.*$",
    "\\1",
    identifiers
  )
  
  design <- table(
    samples,
    replicates
  )
  
  cat("\nLaboratory:", lab, "\n")
  
  print(design)
  
  stopifnot(
    all(sample_names %in% samples),
    all(as.character(1:4) %in% replicates),
    all(design > 0)
  )
  
  pooled <- vapply(
    sample_names,
    
    function(sample) {
      
      rowSums(
        counts[
          ,
          samples == sample,
          drop = FALSE
        ]
      )
    },
    
    numeric(nrow(counts))
  )
  
  rownames(pooled) <- rownames(counts)
  
  colnames(pooled) <- sample_names
  
  proportions <- sweep(
    pooled,
    2,
    colSums(pooled),
    "/"
  )
  
  list(
    
    Counts = pooled,
    
    Proportions = proportions,
    
    Audit = data.frame(
      
      Laboratory = lab,
      
      HumanFeatures = nrow(counts),
      
      Measurements = ncol(counts),
      
      ReplicateUnits =
        nrow(design) * ncol(design),
      
      TotalHumanCounts = sum(counts)
    )
  )
}

validation_profiles <- lapply(
  validation_laboratories,
  prepare_external_lab
)

names(validation_profiles) <-
  validation_laboratories

# ==========================================================
# 4. Establish a common evaluation universe
# ==========================================================

# Preserve the original training/testing split.
#
# The additional eligibility condition ensures
# log ratios are defined and adequately measured
# at every validation laboratory.

common_eligible <- Reduce(
  
  intersect,
  
  lapply(
    validation_profiles,
    
    function(x) {
      
      rownames(x$Counts)[
        apply(
          x$Counts >= 100,
          1,
          all
        )
      ]
    }
  )
)

training_genes <- intersect(
  training_genes_fixed,
  common_eligible
)

testing_genes <- intersect(
  testing_genes_fixed,
  common_eligible
)

stopifnot(
  length(training_genes) > 0,
  length(testing_genes) > 0,
  length(intersect(
    training_genes,
    testing_genes
  )) == 0
)

partition_audit <- data.frame(
  
  Partition = c("Training", "Testing"),
  
  OriginalGenes = c(
    length(training_genes_fixed),
    length(testing_genes_fixed)
  ),
  
  RetainedGenes = c(
    length(training_genes),
    length(testing_genes)
  )
) |>
  mutate(
    RetainedPercentage =
      100 * RetainedGenes / OriginalGenes
  )

cat("\nExternal validation gene partition:\n")

print(
  partition_audit,
  row.names = FALSE
)

# ==========================================================
# 5. Fit local estimators and evaluate frozen scale
# ==========================================================

scale_results <- list()

gene_results <- list()

consistency_results <- list()

for (lab in validation_laboratories) {
  
  pooled <- validation_profiles[[lab]]$Counts
  
  p <- validation_profiles[[lab]]$Proportions
  
  # Local fitting is restricted to training genes.
  
  local_fit <- fit_joint_scale(
    p,
    training_genes
  )
  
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
  
  consistency_results[[lab]] <-
    data.frame(
      
      Laboratory = lab,
      
      ScaleFromC = fit_c["ScaleA"],
      
      ScaleFromD = fit_d["ScaleA"],
      
      LocalScaleA =
        local_fit$Scale["A"],
      
      ExternalScaleA =
        external_scale_a,
      
      LocalExternalDifference =
        100 * (
          local_fit$Scale["A"] /
            external_scale_a - 1
        ),
      
      CDDisagreement =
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
  
  methods[["Mixture local"]] <-
    local_fit$Scale
  
  methods[["Mixture external"]] <-
    external_scales
  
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
        log2(scales["A"]),
      
      LogScaleCD =
        log2(scales["C"] / scales["D"]),
      
      row.names = NULL
    )
    
    gene_results[[
      length(gene_results) + 1
    ]] <- evaluate_method(
      
      p = p,
      
      scales = scales,
      
      genes = testing_genes,
      
      laboratory = lab,
      
      method = method,
      
      partition = "Testing"
    )
  }
}

scale_results <- bind_rows(
  scale_results
)

gene_results <- bind_rows(
  gene_results
)

consistency_results <- bind_rows(
  consistency_results
)

stopifnot(
  
  nrow(gene_results) ==
    length(validation_laboratories) *
    5 * length(testing_genes),
  
  all(is.finite(
    gene_results$ResidualC
  )),
  
  all(is.finite(
    gene_results$ResidualD
  ))
)

# ==========================================================
# 6. External validation performance
# ==========================================================

performance <- gene_results |>
  group_by(
    Laboratory,
    Method
  ) |>
  summarise(
    
    Genes = n(),
    
    JointRMSE = sqrt(
      mean(
        (ResidualC^2 + ResidualD^2) / 2
      )
    ),
    
    RMSE_CD =
      sqrt(mean(ResidualCD^2)),
    
    MeanErrorCD =
      mean(ResidualCD),
    
    MedianAbsoluteErrorCD =
      median(abs(ResidualCD)),
    
    BoundViolationRate =
      mean(abs(CD) > log2(3)),
    
    .groups = "drop"
  )

comparisons <- performance |>
  dplyr::select(
    Laboratory,
    Method,
    JointRMSE
  ) |>
  pivot_wider(
    names_from = Method,
    values_from = JointRMSE
  ) |>
  mutate(
    
    ExternalGainVsTMM =
      100 * (
        1 - `Mixture external` / TMM
      ),
    
    ExternalGainVsTotal =
      100 * (
        1 - `Mixture external` /
          `Total count`
      ),
    
    ExternalGainVsMedian =
      100 * (
        1 - `Mixture external` /
          `Median of ratios`
      ),
    
    ExternalCostVsLocal =
      100 * (
        `Mixture external` /
          `Mixture local` - 1
      )
  )

cat("\nLocal and external scale agreement:\n")

print(
  as.data.frame(consistency_results),
  row.names = FALSE
)

cat("\nExternal laboratory performance:\n")

print(
  as.data.frame(performance),
  row.names = FALSE
)

cat("\nFrozen calibration improvements (%):\n")

print(
  as.data.frame(
    comparisons |>
      dplyr::select(
        Laboratory,
        ExternalGainVsTMM,
        ExternalGainVsTotal,
        ExternalGainVsMedian,
        ExternalCostVsLocal
      )
  ),
  row.names = FALSE
)

# ==========================================================
# 7. Summarise performance across laboratories
# ==========================================================

overall_performance <- performance |>
  group_by(Method) |>
  summarise(
    
    Laboratories = n(),
    
    MeanLaboratoryRMSE =
      mean(JointRMSE),
    
    PooledRMSE =
      sqrt(mean(JointRMSE^2)),
    
    MinimumRMSE =
      min(JointRMSE),
    
    MaximumRMSE =
      max(JointRMSE),
    
    MeanBoundViolationRate =
      mean(BoundViolationRate),
    
    .groups = "drop"
  )

cat("\nOverall external performance:\n")

print(
  as.data.frame(overall_performance),
  row.names = FALSE
)

# ==========================================================
# 8. Research graphics
# ==========================================================

method_colours <- c(
  "Total count" = "#64748B",
  "TMM" = "#164E63",
  "Median of ratios" = "#D97706",
  "Mixture local" = "#0D9488",
  "Mixture external" = "#933B52"
)

p1 <- ggplot(
  performance,
  
  aes(
    Method,
    JointRMSE,
    fill = Method
  )
) +
  geom_col(width = 0.75) +
  facet_wrap(~ Laboratory) +
  scale_fill_manual(
    values = method_colours
  ) +
  coord_flip() +
  labs(
    title = "Independent laboratory validation",
    
    subtitle =
      "Reconstruction error on held-out genes",
    
    x = NULL,
    
    y = "Joint log2 RMSE"
  ) +
  theme_research() +
  theme(legend.position = "none")

p2 <- ggplot(
  consistency_results,
  
  aes(
    Laboratory,
    LocalScaleA
  )
) +
  geom_hline(
    yintercept = external_scale_a,
    
    colour = "#933B52",
    
    linetype = "dashed",
    
    linewidth = 1
  ) +
  geom_segment(
    aes(
      xend = Laboratory,
      y = ScaleFromC,
      yend = ScaleFromD
    ),
    
    colour = "#64748B",
    
    linewidth = 1.5
  ) +
  geom_point(
    colour = "#0D9488",
    size = 3
  ) +
  labs(
    title = "Reproducibility of recovered scale",
    
    subtitle = paste(
      "Dashed line: frozen BGI/Mayo estimate",
      round(external_scale_a, 4)
    ),
    
    x = "Validation laboratory",
    
    y = "Relative scale of A versus B"
  ) +
  theme_research()

p3 <- ggplot(
  comparisons,
  
  aes(
    Laboratory,
    ExternalGainVsTMM
  )
) +
  geom_hline(
    yintercept = 0
  ) +
  geom_col(
    fill = "#164E63",
    width = 0.65
  ) +
  labs(
    title = "Benefit of transferring calibration",
    
    subtitle =
      "Frozen external estimator versus local TMM",
    
    x = "Validation laboratory",
    
    y = "RMSE reduction (%)"
  ) +
  theme_research()

figure <- p1 / (p2 | p3) +
  plot_layout(
    heights = c(1.5, 1)
  ) +
  plot_annotation(
    title = "Transferability of experimental RNA scale calibration",
    
    subtitle =
      "Four previously unused SEQC sequencing laboratories"
  )

print(figure)

# ==========================================================
# 9. Export research outputs
# ==========================================================

laboratory_audit <- bind_rows(
  lapply(
    validation_profiles,
    function(x) x$Audit
  )
)

exports <- list(
  
  "seqc-external-laboratory-audit.csv" =
    laboratory_audit,
  
  "seqc-external-partition-audit.csv" =
    partition_audit,
  
  "seqc-external-scale-estimates.csv" =
    scale_results,
  
  "seqc-external-consistency.csv" =
    consistency_results,
  
  "seqc-external-gene-results.csv" =
    gene_results,
  
  "seqc-external-performance.csv" =
    performance,
  
  "seqc-external-comparisons.csv" =
    comparisons,
  
  "seqc-external-overall-performance.csv" =
    overall_performance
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
    "07-external-laboratory-validation.png"
  ),
  
  figure,
  
  width = 16,
  height = 12,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "07-external-laboratory-validation.pdf"
  ),
  
  figure,
  
  width = 16,
  height = 12
)

cat(
  "\nExternal laboratory validation completed.\n"
)