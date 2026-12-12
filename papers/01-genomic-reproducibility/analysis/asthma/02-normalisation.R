# ============================================================
# Asthma genomic reproducibility research
# 02 - Comparison of normalisation estimators
# ============================================================

library(airway)
library(SummarizedExperiment)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(tidyr)
library(patchwork)

source("R/visualisation/theme_research.R")

data("airway", package = "airway")

counts <- assay(airway)
metadata <- as.data.frame(colData(airway))

metadata$cell <- factor(metadata$cell)

metadata$dex <- factor(
  metadata$dex,
  levels = c("untrt", "trt")
)

# Remove features with no observed expression

counts <- counts[rowSums(counts) > 0, ]

# ------------------------------------------------------------
# 1. Common scaling convention
# ------------------------------------------------------------

geometric_scale <- function(x) {
  
  stopifnot(
    all(is.finite(x)),
    all(x > 0)
  )
  
  x / exp(mean(log(x)))
}

# ------------------------------------------------------------
# 2. Total count normalisation
# ------------------------------------------------------------

sf_total <- geometric_scale(
  colSums(counts)
)

# ------------------------------------------------------------
# 3. Upper quartile normalisation
# ------------------------------------------------------------

sf_uq <- geometric_scale(
  apply(
    counts,
    2,
    quantile,
    probs = 0.75,
    names = FALSE
  )
)

# ------------------------------------------------------------
# 4. DESeq2 median-of-ratios normalisation
# ------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ cell + dex
)

dds <- estimateSizeFactors(dds)

sf_median <- geometric_scale(
  sizeFactors(dds)
)

# ------------------------------------------------------------
# 5. TMM normalisation
# ------------------------------------------------------------

dge <- DGEList(counts = counts)

dge <- calcNormFactors(
  dge,
  method = "TMM"
)

effective_library_sizes <-
  dge$samples$lib.size *
  dge$samples$norm.factors

sf_tmm <- geometric_scale(
  effective_library_sizes
)

# ------------------------------------------------------------
# 6. Compare estimated size factors
# ------------------------------------------------------------

normalisation_summary <- data.frame(
  Sample = colnames(counts),
  Donor = metadata$cell,
  Treatment = metadata$dex,
  TotalCount = sf_total,
  UpperQuartile = sf_uq,
  MedianRatio = sf_median,
  TMM = sf_tmm
)

print(
  normalisation_summary,
  digits = 4,
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Long-format comparison
# ------------------------------------------------------------

normalisation_long <- pivot_longer(
  normalisation_summary,
  cols = c(
    TotalCount,
    UpperQuartile,
    MedianRatio,
    TMM
  ),
  names_to = "Method",
  values_to = "SizeFactor"
)

normalisation_long$Method <- factor(
  normalisation_long$Method,
  levels = c(
    "TotalCount",
    "UpperQuartile",
    "MedianRatio",
    "TMM"
  ),
  labels = c(
    "Total count",
    "Upper quartile",
    "Median of ratios",
    "TMM"
  )
)

method_colours <- c(
  "Total count" = "#64748B",
  "Upper quartile" = "#D97706",
  "Median of ratios" = "#164E63",
  "TMM" = "#0D9488"
)

p_factors <- ggplot(
  normalisation_long,
  aes(
    x = Sample,
    y = SizeFactor,
    colour = Method,
    group = Method
  )
) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.8) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Comparison of normalisation estimators",
    subtitle = "Size factors scaled to geometric mean one",
    x = NULL,
    y = "Relative size factor",
    colour = NULL
  ) +
  theme_research() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

# ------------------------------------------------------------
# 8. Differences relative to median-of-ratios
# ------------------------------------------------------------

reference <- data.frame(
  Sample = colnames(counts),
  Reference = sf_median
)

comparison <- merge(
  normalisation_long,
  reference,
  by = "Sample"
)

comparison$Log2Difference <- log2(
  comparison$SizeFactor /
    comparison$Reference
)

p_difference <- ggplot(
  comparison,
  aes(
    x = Sample,
    y = Log2Difference,
    colour = Method
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.8
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Disagreement between estimators",
    subtitle = "Relative to DESeq2 median-of-ratios",
    x = NULL,
    y = "Log2 size factor ratio",
    colour = NULL
  ) +
  theme_research() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

# ------------------------------------------------------------
# 9. Combined research figure
# ------------------------------------------------------------

normalisation_plot <-
  (p_factors / p_difference) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "RNA sequencing normalisation",
    subtitle = "Human airway smooth muscle | GSE52778",
    caption = paste(
      "Source: Himes et al. (2014).",
      "Median-of-ratios is a comparison reference,",
      "not a known ground truth."
    )
  )

print(normalisation_plot)

# ------------------------------------------------------------
# 10. Save research outputs
# ------------------------------------------------------------

dir.create(
  "outputs/asthma",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "outputs/asthma/02-normalisation.png",
  plot = normalisation_plot,
  width = 12,
  height = 10,
  dpi = 300,
  bg = "white"
)

ggsave(
  "outputs/asthma/02-normalisation.pdf",
  plot = normalisation_plot,
  width = 12,
  height = 10,
  bg = "white"
)

write.csv(
  normalisation_summary,
  "outputs/asthma/normalisation-summary.csv",
  row.names = FALSE
)

cat("\nNormalisation comparison completed.\n")

# ------------------------------------------------------------
# 11. Within-donor normalisation sensitivity
# ------------------------------------------------------------

paired_normalisation <- normalisation_long |>
  dplyr::select(
    Donor,
    Treatment,
    Method,
    SizeFactor
  ) |>
  tidyr::pivot_wider(
    names_from = Treatment,
    values_from = SizeFactor
  ) |>
  dplyr::mutate(
    ExposureRatio = trt / untrt,
    Log2Exposure = log2(ExposureRatio)
  )

paired_normalisation <- paired_normalisation |>
  dplyr::group_by(Donor) |>
  dplyr::mutate(
    ReferenceRatio =
      ExposureRatio[Method == "Median of ratios"],
    
    EffectDisplacement =
      log2(ReferenceRatio / ExposureRatio)
  ) |>
  dplyr::ungroup()

print(
  as.data.frame(paired_normalisation),
  digits = 5,
  row.names = FALSE
)

# Average displacement across biological donors

method_displacement <- paired_normalisation |>
  dplyr::group_by(Method) |>
  dplyr::summarise(
    MeanDisplacement = mean(EffectDisplacement),
    Minimum = min(EffectDisplacement),
    Maximum = max(EffectDisplacement),
    RelativeFoldChange = 2^MeanDisplacement,
    PercentageShift = 100 * (RelativeFoldChange - 1),
    .groups = "drop"
  )

print(
  as.data.frame(method_displacement),
  digits = 5,
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Visualise normalisation-induced displacement
# ------------------------------------------------------------

p_displacement <- ggplot(
  paired_normalisation,
  aes(
    x = EffectDisplacement,
    y = Donor,
    colour = Method
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_point(
    size = 3.5,
    position = position_dodge(width = 0.5)
  ) +
  scale_colour_manual(
    values = method_colours
  ) +
  labs(
    title = "Normalisation-induced effect displacement",
    subtitle = paste(
      "Within-donor log-ratio estimator",
      "relative to median-of-ratios"
    ),
    x = "Displacement in estimated log2 fold change",
    y = "Biological donor",
    colour = NULL,
    caption = paste(
      "Negative values imply smaller estimated",
      "treatment fold changes relative to the reference."
    )
  ) +
  theme_research()

print(p_displacement)

ggsave(
  "outputs/asthma/02-effect-displacement.png",
  plot = p_displacement,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

write.csv(
  paired_normalisation,
  "outputs/asthma/paired-normalisation.csv",
  row.names = FALSE
)

write.csv(
  method_displacement,
  "outputs/asthma/method-displacement.csv",
  row.names = FALSE
)