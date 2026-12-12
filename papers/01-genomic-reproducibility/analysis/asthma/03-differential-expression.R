# ============================================================
# Asthma genomic reproducibility research
# 03 - Differential expression and normalisation sensitivity
# ============================================================

library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

source("R/visualisation/theme_research.R")

data("airway", package = "airway")

output_dir <- "outputs/asthma"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Extract and validate data
# ------------------------------------------------------------

counts <- assay(airway)

metadata <- as.data.frame(colData(airway))

metadata$cell <- factor(metadata$cell)

metadata$dex <- factor(
  metadata$dex,
  levels = c("untrt", "trt")
)

stopifnot(
  identical(colnames(counts), rownames(metadata)),
  all(table(metadata$cell, metadata$dex) == 1)
)

# ------------------------------------------------------------
# 2. Establish a common testing universe
# ------------------------------------------------------------

# Provisional expression filter:
# At least 10 counts in at least four samples.
#
# Apply identically across all normalisation methods.

keep <- rowSums(counts >= 10) >= 4

filter_summary <- data.frame(
  TotalFeatures = nrow(counts),
  ExpressedFeatures = sum(rowSums(counts) > 0),
  RetainedFeatures = sum(keep),
  ExcludedFeatures = sum(!keep)
)

print(filter_summary)

counts_filtered <- counts[keep, , drop = FALSE]

# ------------------------------------------------------------
# 3. Load previously estimated normalisation factors
# ------------------------------------------------------------

normalisation <- read.csv(
  file.path(
    output_dir,
    "normalisation-summary.csv"
  ),
  stringsAsFactors = FALSE
)

sample_index <- match(
  colnames(counts_filtered),
  normalisation$Sample
)

stopifnot(
  !anyNA(sample_index),
  !anyDuplicated(normalisation$Sample)
)

normalisation <- normalisation[sample_index, ]

stopifnot(
  identical(
    normalisation$Sample,
    colnames(counts_filtered)
  )
)

method_columns <- c(
  "Total count" = "TotalCount",
  "Upper quartile" = "UpperQuartile",
  "Median of ratios" = "MedianRatio",
  "TMM" = "TMM"
)

method_colours <- c(
  "Total count" = "#D97706",
  "Upper quartile" = "#64748B",
  "Median of ratios" = "#164E63",
  "TMM" = "#0D9488"
)

# ------------------------------------------------------------
# 4. Reusable model-fitting function
# ------------------------------------------------------------

fit_differential_expression <- function(
    counts,
    metadata,
    factors,
    method
) {
  
  stopifnot(
    length(factors) == ncol(counts),
    all(is.finite(factors)),
    all(factors > 0)
  )
  
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ cell + dex
  )
  
  # Supply externally estimated size factors.
  # DESeq2 will retain these during model fitting.
  
  sizeFactors(dds) <- factors
  
  dds <- DESeq(
    dds,
    test = "Wald",
    fitType = "parametric",
    minReplicatesForReplace = Inf,
    quiet = TRUE
  )
  
  # Disable independent filtering to maintain a
  # common prefiltered testing universe.
  
  res <- results(
    dds,
    contrast = c("dex", "trt", "untrt"),
    alpha = 0.05,
    independentFiltering = FALSE
  )
  
  result_table <- as.data.frame(res)
  
  result_table$Gene <- rownames(result_table)
  result_table$Method <- method
  
  result_table$Significant <-
    !is.na(result_table$padj) &
    result_table$padj < 0.05
  
  list(
    model = dds,
    results = result_table
  )
}

# ------------------------------------------------------------
# 5. Fit all four normalisation specifications
# ------------------------------------------------------------

fits <- setNames(
  vector("list", length(method_columns)),
  names(method_columns)
)

for (method in names(method_columns)) {
  
  cat(
    "\nFitting model:",
    method,
    "\n"
  )
  
  factors <- normalisation[[
    method_columns[[method]]
  ]]
  
  fits[[method]] <- fit_differential_expression(
    counts = counts_filtered,
    metadata = metadata,
    factors = factors,
    method = method
  )
}

all_results <- bind_rows(
  lapply(fits, function(x) x$results)
)

# ------------------------------------------------------------
# 6. Summarise differential expression discoveries
# ------------------------------------------------------------

discovery_summary <- all_results |>
  group_by(Method) |>
  summarise(
    Features = n(),
    
    ValidPValues = sum(!is.na(pvalue)),
    
    MissingPValues = sum(is.na(pvalue)),
    
    Upregulated = sum(
      Significant & log2FoldChange > 0,
      na.rm = TRUE
    ),
    
    Downregulated = sum(
      Significant & log2FoldChange < 0,
      na.rm = TRUE
    ),
    
    SignificantZeroEffect = sum(
      Significant & log2FoldChange == 0,
      na.rm = TRUE
    ),
    
    Significant = sum(Significant),
    
    .groups = "drop"
  )

stopifnot(
  all(
    discovery_summary$Significant ==
      discovery_summary$Upregulated +
      discovery_summary$Downregulated +
      discovery_summary$SignificantZeroEffect
  )
)

print(
  as.data.frame(discovery_summary),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Compare against median-of-ratios
# ------------------------------------------------------------

reference <- all_results |>
  filter(Method == "Median of ratios") |>
  select(
    Gene,
    ReferenceEffect = log2FoldChange,
    ReferencePValue = pvalue,
    ReferenceSignificant = Significant
  )

comparison <- all_results |>
  left_join(reference, by = "Gene") |>
  mutate(
    EffectDifference =
      log2FoldChange - ReferenceEffect,
    
    Comparable =
      !is.na(pvalue) &
      !is.na(ReferencePValue) &
      is.finite(log2FoldChange) &
      is.finite(ReferenceEffect),
    
    DirectionChanged =
      log2FoldChange * ReferenceEffect < 0,
    
    DiscoveryChanged =
      Significant != ReferenceSignificant
  )

sensitivity_summary <- comparison |>
  filter(Comparable) |>
  group_by(Method) |>
  summarise(
    ComparableGenes = n(),
    
    MeanDisplacement =
      mean(EffectDifference),
    
    MedianDisplacement =
      median(EffectDifference),
    
    RMSE = sqrt(
      mean(EffectDifference^2)
    ),
    
    SpearmanCorrelation = cor(
      log2FoldChange,
      ReferenceEffect,
      method = "spearman"
    ),
    
    DirectionChanges =
      sum(DirectionChanged),
    
    DiscoveryChanges =
      sum(DiscoveryChanged),
    
    GainedDiscoveries = sum(
      Significant & !ReferenceSignificant
    ),
    
    LostDiscoveries = sum(
      !Significant & ReferenceSignificant
    ),
    
    .groups = "drop"
  )

print(
  as.data.frame(sensitivity_summary),
  digits = 5,
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Discovery-set overlap
# ------------------------------------------------------------

discovery_sets <- lapply(
  fits,
  function(x) {
    x$results$Gene[x$results$Significant]
  }
)

methods <- names(discovery_sets)

jaccard <- matrix(
  NA_real_,
  nrow = length(methods),
  ncol = length(methods),
  dimnames = list(methods, methods)
)

for (a in methods) {
  
  for (b in methods) {
    
    intersection <- intersect(
      discovery_sets[[a]],
      discovery_sets[[b]]
    )
    
    union_set <- union(
      discovery_sets[[a]],
      discovery_sets[[b]]
    )
    
    jaccard[a, b] <- if (
      length(union_set) == 0
    ) {
      NA_real_
    } else {
      length(intersection) /
        length(union_set)
    }
  }
}

print(round(jaccard, 4))

# ------------------------------------------------------------
# 9. Visualise discovery counts
# ------------------------------------------------------------

discovery_long <- discovery_summary |>
  select(
    Method,
    Upregulated,
    Downregulated
  ) |>
  pivot_longer(
    cols = c(
      Upregulated,
      Downregulated
    ),
    names_to = "Direction",
    values_to = "Discoveries"
  )

p_discoveries <- ggplot(
  discovery_long,
  aes(
    x = Method,
    y = Discoveries,
    fill = Direction
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      Upregulated = "#0D9488",
      Downregulated = "#933B52"
    )
  ) +
  labs(
    title = "Differential expression discoveries",
    subtitle = "Paired negative binomial models",
    x = NULL,
    y = "Significant genes",
    fill = NULL
  ) +
  theme_research()

# ------------------------------------------------------------
# 10. Distribution of effect displacement
# ------------------------------------------------------------

p_effects <- comparison |>
  filter(
    Comparable,
    Method != "Median of ratios"
  ) |>
  ggplot(
    aes(
      x = EffectDifference,
      colour = Method,
      fill = Method
    )
  ) +
  geom_density(
    alpha = 0.12,
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  scale_fill_manual(
    values = method_colours
  ) +
  labs(
    title = "Normalisation-induced effect displacement",
    subtitle = "Relative to median-of-ratios",
    x = "Difference in estimated log2 fold change",
    y = "Density",
    colour = NULL,
    fill = NULL
  ) +
  theme_research()

# ------------------------------------------------------------
# 11. Discovery overlap heatmap
# ------------------------------------------------------------

overlap_data <- as.data.frame(
  as.table(jaccard)
)

names(overlap_data) <- c(
  "MethodA",
  "MethodB",
  "Jaccard"
)

p_overlap <- ggplot(
  overlap_data,
  aes(
    x = MethodA,
    y = MethodB,
    fill = Jaccard
  )
) +
  geom_tile(colour = "white") +
  geom_text(
    aes(
      label = sprintf(
        "%.3f",
        Jaccard
      )
    ),
    size = 3.5
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#0D9488",
    limits = c(0, 1)
  ) +
  coord_equal() +
  labs(
    title = "Agreement between discovery sets",
    subtitle = "Jaccard similarity",
    x = NULL,
    y = NULL,
    fill = "Similarity"
  ) +
  theme_research() +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    )
  )

# ------------------------------------------------------------
# 12. Discovery gains and losses
# ------------------------------------------------------------

changes_long <- sensitivity_summary |>
  filter(Method != "Median of ratios") |>
  select(
    Method,
    GainedDiscoveries,
    LostDiscoveries
  ) |>
  pivot_longer(
    cols = c(
      GainedDiscoveries,
      LostDiscoveries
    ),
    names_to = "Change",
    values_to = "Genes"
  )

p_changes <- ggplot(
  changes_long,
  aes(
    x = Method,
    y = Genes,
    fill = Change
  )
) +
  geom_col(
    position = "dodge",
    width = 0.7
  ) +
  scale_fill_manual(
    values = c(
      GainedDiscoveries = "#0D9488",
      LostDiscoveries = "#933B52"
    ),
    labels = c(
      GainedDiscoveries = "Gained",
      LostDiscoveries = "Lost"
    )
  ) +
  labs(
    title = "Changes in statistical discoveries",
    subtitle = "Genes with valid tests under both methods",
    x = NULL,
    y = "Number of genes",
    fill = NULL
  ) +
  theme_research()

# ------------------------------------------------------------
# 13. Combined research figure
# ------------------------------------------------------------

research_plot <-
  (p_discoveries | p_effects) /
  (p_overlap | p_changes) +
  plot_annotation(
    title = paste(
      "Sensitivity of genomic discoveries",
      "to normalisation"
    ),
    subtitle = paste(
      "GSE52778 | Paired negative binomial",
      "regression | BH-adjusted p < 0.05"
    ),
    caption = paste(
      "Common expression filter.",
      "Median-of-ratios is a reference,",
      "not established biological truth."
    )
  )

print(research_plot)

ggsave(
  file.path(
    output_dir,
    "03-differential-expression.png"
  ),
  plot = research_plot,
  width = 14,
  height = 11,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(
    output_dir,
    "03-differential-expression.pdf"
  ),
  plot = research_plot,
  width = 14,
  height = 11,
  bg = "white"
)

# ------------------------------------------------------------
# 14. Save reproducible outputs
# ------------------------------------------------------------

write.csv(
  filter_summary,
  file.path(output_dir, "filter-summary.csv"),
  row.names = FALSE
)

write.csv(
  all_results,
  file.path(output_dir, "differential-expression.csv"),
  row.names = FALSE
)

write.csv(
  discovery_summary,
  file.path(output_dir, "discovery-summary.csv"),
  row.names = FALSE
)

write.csv(
  sensitivity_summary,
  file.path(output_dir, "sensitivity-summary.csv"),
  row.names = FALSE
)

write.csv(
  jaccard,
  file.path(output_dir, "discovery-overlap.csv")
)

saveRDS(
  fits,
  file.path(output_dir, "differential-expression-fits.rds")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "session-info.txt")
)

cat("\nDifferential expression analysis completed.\n")

# ------------------------------------------------------------
# 15. Decompose normalisation-induced displacement
# ------------------------------------------------------------

theoretical_displacement <- read.csv(
  file.path(
    output_dir,
    "method-displacement.csv"
  )
) |>
  select(
    Method,
    TheoreticalDisplacement = MeanDisplacement
  )

displacement_analysis <- comparison |>
  filter(Comparable) |>
  left_join(
    theoretical_displacement,
    by = "Method"
  ) |>
  mutate(
    ResidualDisplacement =
      EffectDifference - TheoreticalDisplacement
  )

displacement_summary <- displacement_analysis |>
  group_by(Method) |>
  summarise(
    Genes = n(),
    
    TheoreticalDisplacement =
      first(TheoreticalDisplacement),
    
    EmpiricalDisplacement =
      mean(EffectDifference),
    
    ResidualMean =
      mean(ResidualDisplacement),
    
    ResidualSD =
      sd(ResidualDisplacement),
    
    ResidualRMSE =
      sqrt(mean(ResidualDisplacement^2)),
    
    MaximumAbsoluteResidual =
      max(abs(ResidualDisplacement)),
    
    SpearmanCorrelation =
      cor(
        log2FoldChange,
        ReferenceEffect,
        method = "spearman"
      ),
    
    .groups = "drop"
  )

print(
  as.data.frame(displacement_summary),
  digits = 10,
  row.names = FALSE
)

write.csv(
  displacement_summary,
  file.path(
    output_dir,
    "displacement-decomposition.csv"
  ),
  row.names = FALSE
)

p_residual <- displacement_analysis |>
  filter(Method != "Median of ratios") |>
  ggplot(
    aes(
      x = ReferenceEffect,
      y = ResidualDisplacement,
      colour = Method
    )
  ) +
  geom_point(
    alpha = 0.12,
    size = 0.7
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  facet_wrap(
    ~ Method,
    ncol = 1
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Residual normalisation displacement",
    subtitle = paste(
      "After removing the theoretical",
      "paired-estimator displacement"
    ),
    x = "Reference log2 fold change",
    y = "Residual displacement",
    colour = NULL
  ) +
  theme_research() +
  theme(legend.position = "none")

print(p_residual)

ggsave(
  file.path(
    output_dir,
    "03-residual-displacement.png"
  ),
  plot = p_residual,
  width = 10,
  height = 10,
  dpi = 300,
  bg = "white"
)

