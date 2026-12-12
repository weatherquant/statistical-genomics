# ============================================================
# Asthma genomic reproducibility research
# 01 - Data exploration and statistical diagnostics
#
# Source: Himes et al. (2014)
# GEO accession: GSE52778
# ============================================================

library(airway)
library(SummarizedExperiment)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

data("airway", package = "airway")

# ------------------------------------------------------------
# 1. Extract and validate the data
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
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts)),
  all(table(metadata$cell, metadata$dex) == 1)
)

# ------------------------------------------------------------
# 2. Dataset characteristics
# ------------------------------------------------------------

gene_means <- rowMeans(counts)

gene_variances <- apply(
  counts,
  1,
  var
)

gene_totals <- rowSums(counts)

expressed <- gene_totals > 0

dataset_summary <- data.frame(
  Statistic = c(
    "Genomic features",
    "Sequencing samples",
    "Biological donors",
    "Count observations",
    "All-zero features",
    "Expressed features",
    "Zero count observations",
    "Zero count proportion"
  ),
  Value = c(
    nrow(counts),
    ncol(counts),
    nlevels(metadata$cell),
    length(counts),
    sum(!expressed),
    sum(expressed),
    sum(counts == 0),
    mean(counts == 0)
  )
)

print(dataset_summary, row.names = FALSE)

# ------------------------------------------------------------
# 3. Sample characteristics
# ------------------------------------------------------------

sample_summary <- data.frame(
  Sample = rownames(metadata),
  Donor = metadata$cell,
  Treatment = metadata$dex,
  LibrarySize = colSums(counts),
  DetectedGenes = colSums(counts > 0),
  ZeroProportion = colMeans(counts == 0)
)

print(sample_summary, row.names = FALSE)

# ------------------------------------------------------------
# 4. Gene characteristics
# ------------------------------------------------------------

gene_summary <- data.frame(
  Gene = rownames(counts),
  Mean = gene_means,
  Variance = gene_variances,
  Total = gene_totals,
  DetectedSamples = rowSums(counts > 0)
)

# ------------------------------------------------------------
# 5. Sequencing library sizes
# ------------------------------------------------------------

p_library <- ggplot(
  sample_summary,
  aes(
    x = Donor,
    y = LibrarySize / 1e6,
    fill = Treatment
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  scale_fill_manual(
    values = c(
      untrt = "#164E63",
      trt = "#0D9488"
    ),
    labels = c("Untreated", "Dexamethasone")
  ) +
  labs(
    title = "Sequencing library sizes",
    subtitle = "Total assigned gene counts by donor and treatment",
    x = NULL,
    y = "Assigned counts (millions)",
    fill = NULL
  ) +
  theme_research()

# ------------------------------------------------------------
# 6. Detected genes
# ------------------------------------------------------------

p_detected <- ggplot(
  sample_summary,
  aes(
    x = Donor,
    y = DetectedGenes,
    fill = Treatment
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  scale_fill_manual(
    values = c(
      untrt = "#164E63",
      trt = "#0D9488"
    ),
    labels = c("Untreated", "Dexamethasone")
  ) +
  labs(
    title = "Detected genomic features",
    subtitle = "Features with at least one assigned count",
    x = NULL,
    y = "Detected features",
    fill = NULL
  ) +
  theme_research()

# ------------------------------------------------------------
# 7. Distribution of mean expression
# ------------------------------------------------------------

p_expression <- ggplot(
  subset(gene_summary, Mean > 0),
  aes(x = log10(Mean))
) +
  geom_histogram(
    bins = 80,
    fill = "#164E63",
    colour = "white",
    linewidth = 0.15
  ) +
  labs(
    title = "Distribution of gene expression",
    subtitle = "Excluding features with zero counts in every sample",
    x = "Log10 mean count",
    y = "Number of features"
  ) +
  theme_research()

# ------------------------------------------------------------
# 8. Empirical mean-variance relationship
# ------------------------------------------------------------

p_variance <- ggplot(
  subset(
    gene_summary,
    Mean > 0 & Variance > 0
  ),
  aes(x = Mean, y = Variance)
) +
  geom_point(
    colour = "#164E63",
    alpha = 0.08,
    size = 0.6
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    colour = "#D97706",
    linetype = "dashed",
    linewidth = 0.9
  ) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    title = "Empirical mean-variance relationship",
    subtitle = "Dashed line: theoretical Poisson variance",
    x = "Mean count (log scale)",
    y = "Sample variance (log scale)"
  ) +
  theme_research()

# ------------------------------------------------------------
# 9. Combined diagnostic visualisation
# ------------------------------------------------------------

diagnostic_plot <-
  (p_library | p_detected) /
  (p_expression | p_variance) +
  plot_annotation(
    title = "Human airway smooth muscle transcriptome",
    subtitle = "Exploratory diagnostics | GSE52778",
    caption = paste(
      "Source: Himes et al. (2014).",
      "Bioconductor airway dataset.",
      "Unnormalised count data."
    )
  )

print(diagnostic_plot)

# ------------------------------------------------------------
# 10. Save reproducible research outputs
# ------------------------------------------------------------

dir.create(
  "outputs/asthma",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "outputs/asthma/01-data-diagnostics.png",
  plot = diagnostic_plot,
  width = 13,
  height = 9,
  dpi = 300,
  bg = "white"
)

ggsave(
  "outputs/asthma/01-data-diagnostics.pdf",
  plot = diagnostic_plot,
  width = 13,
  height = 9,
  bg = "white"
)

write.csv(
  dataset_summary,
  "outputs/asthma/dataset-summary.csv",
  row.names = FALSE
)

write.csv(
  sample_summary,
  "outputs/asthma/sample-summary.csv",
  row.names = FALSE
)

write.csv(
  gene_summary,
  "outputs/asthma/gene-summary.csv",
  row.names = FALSE
)

cat("\nData exploration completed.\n")