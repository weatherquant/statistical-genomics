# ============================================================
# Asthma genomic reproducibility research
# 04 - Interactive empirical discovery explorer
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/asthma"

results <- read.csv(
  file.path(
    output_dir,
    "differential-expression.csv"
  ),
  stringsAsFactors = FALSE
)

displacements <- read.csv(
  file.path(
    output_dir,
    "method-displacement.csv"
  ),
  stringsAsFactors = FALSE
)

methods <- c(
  "Total count",
  "Upper quartile",
  "Median of ratios",
  "TMM"
)

stopifnot(
  nrow(results) == 64556,
  !anyDuplicated(results[c("Gene", "Method")]),
  setequal(unique(results$Method), methods),
  all(table(results$Gene) == 4),
  all(is.finite(results$log2FoldChange)),
  all(is.finite(results$lfcSE)),
  all(is.finite(results$padj)),
  all(results$padj >= 0 & results$padj <= 1)
)

# ------------------------------------------------------------
# 1. Reference gene effects
# ------------------------------------------------------------

reference <- results |>
  filter(Method == "Median of ratios") |>
  select(
    Gene,
    ReferenceEffect = log2FoldChange
  )

# ------------------------------------------------------------
# 2. Predict direction changes analytically
# ------------------------------------------------------------

prediction <- results |>
  left_join(reference, by = "Gene") |>
  left_join(
    displacements |>
      select(
        Method,
        TheoreticalDisplacement = MeanDisplacement
      ),
    by = "Method"
  ) |>
  mutate(
    PredictedEffect =
      ReferenceEffect + TheoreticalDisplacement,
    
    PredictedDirectionChange =
      ReferenceEffect * PredictedEffect < 0,
    
    ActualDirectionChange =
      ReferenceEffect * log2FoldChange < 0
  )

prediction_summary <- prediction |>
  group_by(Method) |>
  summarise(
    PredictedChanges =
      sum(PredictedDirectionChange),
    
    ActualChanges =
      sum(ActualDirectionChange),
    
    CorrectlyPredictedChanges =
      sum(
        PredictedDirectionChange &
          ActualDirectionChange
      ),
    
    FalsePositivePredictions =
      sum(
        PredictedDirectionChange &
          !ActualDirectionChange
      ),
    
    MissedChanges =
      sum(
        !PredictedDirectionChange &
          ActualDirectionChange
      ),
    
    .groups = "drop"
  )

print(
  as.data.frame(prediction_summary),
  row.names = FALSE
)

write.csv(
  prediction_summary,
  file.path(
    output_dir,
    "direction-change-prediction.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. Construct the displacement sensitivity curve
# ------------------------------------------------------------

effects <- reference$ReferenceEffect

shift_grid <- seq(
  -0.25,
  0.25,
  by = 0.001
)

sensitivity_curve <- data.frame(
  Displacement = shift_grid,
  
  DirectionChanges = vapply(
    shift_grid,
    function(delta) {
      sum(effects * (effects + delta) < 0)
    },
    numeric(1)
  )
)

sensitivity_curve$ProportionChanged <-
  sensitivity_curve$DirectionChanges /
  length(effects)

observed <- prediction_summary |>
  left_join(
    displacements,
    by = "Method"
  ) |>
  mutate(
    ProportionChanged =
      ActualChanges / length(effects)
  )

p_sensitivity <- ggplot(
  sensitivity_curve,
  aes(
    x = Displacement,
    y = 100 * ProportionChanged
  )
) +
  geom_line(
    colour = "#164E63",
    linewidth = 1
  ) +
  geom_point(
    data = observed,
    aes(
      x = MeanDisplacement,
      y = 100 * ProportionChanged,
      colour = Method
    ),
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      "Total count" = "#D97706",
      "Upper quartile" = "#64748B",
      "Median of ratios" = "#164E63",
      "TMM" = "#0D9488"
    )
  ) +
  labs(
    title = "Sensitivity of estimated effect direction",
    subtitle = paste(
      "Theoretical constant displacement",
      "and observed model results"
    ),
    x = "Systematic log2 effect displacement",
    y = "Genes changing estimated direction (%)",
    colour = NULL,
    caption = paste(
      "Curve derived from the empirical",
      "reference effect distribution."
    )
  ) +
  theme_research()

print(p_sensitivity)

ggsave(
  file.path(
    output_dir,
    "04-direction-sensitivity.png"
  ),
  plot = p_sensitivity,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------
# 4. Prepare browser-compatible research data
# ------------------------------------------------------------

explorer_dir <- file.path(
  "papers",
  "01-genomic-reproducibility",
  "data"
)

dir.create(
  explorer_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

explorer_data <- results |>
  select(
    Gene,
    Method,
    baseMean,
    log2FoldChange,
    lfcSE,
    pvalue,
    padj
  )

write.csv(
  explorer_data,
  file.path(
    explorer_dir,
    "asthma-gene-effects.csv"
  ),
  row.names = FALSE
)

write.csv(
  sensitivity_curve,
  file.path(
    explorer_dir,
    "asthma-displacement-curve.csv"
  ),
  row.names = FALSE
)

cat(
  "\nExplorer observations:",
  nrow(explorer_data),
  "\n"
)

cat(
  "\nExplorer data preparation completed.\n"
)