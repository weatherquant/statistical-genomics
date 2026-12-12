# ============================================================
# Statistical Genomics & Biostatistics
# 06 - Gene annotation and guided scientific examples
# ============================================================

library(dplyr)
library(tidyr)
library(AnnotationDbi)
library(org.Hs.eg.db)

output_dir <- "outputs/asthma"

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

# ------------------------------------------------------------
# 1. Load existing empirical results
# ------------------------------------------------------------

results <- read.csv(
  file.path(
    output_dir,
    "differential-expression.csv"
  ),
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(results) == 64556,
  !anyDuplicated(results[c("Gene", "Method")]),
  all(table(results$Gene) == 4)
)

alpha <- 0.05

gene_ids <- sort(unique(results$Gene))

# Remove Ensembl version suffixes if present

ensembl_ids <- sub(
  "\\.[0-9]+$",
  "",
  gene_ids
)

# ------------------------------------------------------------
# 2. Retrieve gene symbols and descriptions
# ------------------------------------------------------------

gene_symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = unique(ensembl_ids),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "asNA"
)

gene_names <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = unique(ensembl_ids),
  column = "GENENAME",
  keytype = "ENSEMBL",
  multiVals = "asNA"
)

annotation <- data.frame(
  Gene = gene_ids,
  Ensembl = ensembl_ids,
  Symbol = unname(gene_symbols[ensembl_ids]),
  GeneName = unname(gene_names[ensembl_ids]),
  stringsAsFactors = FALSE
)

annotation$Annotated <- !is.na(annotation$Symbol)

annotation$DisplayName <- ifelse(
  annotation$Annotated,
  paste0(
    annotation$Symbol,
    " (",
    annotation$Gene,
    ")"
  ),
  annotation$Gene
)

# ------------------------------------------------------------
# 3. Summarise annotation coverage
# ------------------------------------------------------------

annotation_summary <- data.frame(
  TotalGenes = nrow(annotation),
  
  AnnotatedGenes =
    sum(annotation$Annotated),
  
  UnannotatedGenes =
    sum(!annotation$Annotated),
  
  PercentageAnnotated =
    100 * mean(annotation$Annotated),
  
  AnnotationVersion =
    as.character(
      packageVersion("org.Hs.eg.db")
    )
)

print(annotation_summary)

# ------------------------------------------------------------
# 4. Characterise each gene's statistical response
# ------------------------------------------------------------

gene_profiles <- results |>
  group_by(Gene) |>
  summarise(
    Methods = n_distinct(Method),
    
    SignificantMethods =
      sum(padj < alpha),
    
    PositiveMethods =
      sum(log2FoldChange > 0),
    
    NegativeMethods =
      sum(log2FoldChange < 0),
    
    MinimumEffect =
      min(log2FoldChange),
    
    MaximumEffect =
      max(log2FoldChange),
    
    EffectRange =
      max(log2FoldChange) -
      min(log2FoldChange),
    
    MinimumAdjustedP =
      min(padj),
    
    MaximumAdjustedP =
      max(padj),
    
    MeanExpression =
      mean(baseMean),
    
    MeanEffect =
      mean(log2FoldChange),
    
    MeanStandardError =
      mean(lfcSE),
    
    .groups = "drop"
  ) |>
  left_join(
    annotation,
    by = "Gene"
  ) |>
  mutate(
    DirectionSensitive =
      PositiveMethods > 0 &
      NegativeMethods > 0,
    
    SignificanceSensitive =
      SignificantMethods > 0 &
      SignificantMethods < 4,
    
    RobustDiscovery =
      SignificantMethods == 4 &
      !DirectionSensitive,
    
    NoDiscovery =
      SignificantMethods == 0
  )

stopifnot(
  nrow(gene_profiles) == 16139,
  all(gene_profiles$Methods == 4)
)

# ------------------------------------------------------------
# 5. Summarise scientific response categories
# ------------------------------------------------------------

category_summary <- data.frame(
  Category = c(
    "Significant under all four methods",
    "Significant under some methods",
    "Not significant under any method",
    "Estimated direction changes",
    "Robust significant response"
  ),
  
  Genes = c(
    sum(gene_profiles$SignificantMethods == 4),
    sum(gene_profiles$SignificanceSensitive),
    sum(gene_profiles$NoDiscovery),
    sum(gene_profiles$DirectionSensitive),
    sum(gene_profiles$RobustDiscovery)
  )
)

category_summary$Percentage <-
  100 * category_summary$Genes /
  nrow(gene_profiles)

print(
  category_summary,
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Select guided scientific examples
# ------------------------------------------------------------

make_example <- function(
    candidates,
    category,
    explanation
) {
  
  candidates |>
    slice_head(n = 1) |>
    mutate(
      Category = category,
      Explanation = explanation
    ) |>
    dplyr::select(
      Category,
      Explanation,
      Gene,
      Symbol,
      GeneName,
      DisplayName,
      SignificantMethods,
      PositiveMethods,
      NegativeMethods,
      MinimumEffect,
      MaximumEffect,
      MeanExpression
    )
}

# Example A: Gene highlighted in the original paper

example_crispld2 <- gene_profiles |>
  filter(Symbol == "CRISPLD2") |>
  arrange(desc(MeanExpression), Gene) |>
  make_example(
    category = "Original research: CRISPLD2",
    explanation = paste(
      "The gene highlighted in the original",
      "Himes et al. research paper.",
      "Examine whether its estimated treatment",
      "response is consistent across methods."
    )
  )

# Example B: Robust discovery

example_robust <- gene_profiles |>
  filter(
    Annotated,
    RobustDiscovery
  ) |>
  arrange(
    MaximumAdjustedP,
    desc(MeanExpression),
    Gene
  ) |>
  make_example(
    category = "A robust discovery",
    explanation = paste(
      "A gene with strong statistical evidence",
      "and a consistent estimated direction",
      "under all four normalisation methods."
    )
  )

# Example C: Disputed discovery

example_disputed <- gene_profiles |>
  filter(
    Annotated,
    SignificanceSensitive,
    !DirectionSensitive
  ) |>
  arrange(
    MinimumAdjustedP,
    desc(MeanExpression),
    Gene
  ) |>
  make_example(
    category = "A disputed discovery",
    explanation = paste(
      "A gene whose estimated direction",
      "is consistent, but whose statistical",
      "significance depends on the selected",
      "normalisation method."
    )
  )

# Example D: Direction-sensitive gene

example_direction <- gene_profiles |>
  filter(
    Annotated,
    DirectionSensitive
  ) |>
  arrange(
    desc(MeanExpression),
    Gene
  ) |>
  make_example(
    category = "A direction-sensitive gene",
    explanation = paste(
      "A gene whose estimated treatment",
      "response changes from an increase",
      "to a decrease depending on the",
      "normalisation method."
    )
  )

# Example E: An uncertain response

example_uncertain <- gene_profiles |>
  filter(
    Annotated,
    NoDiscovery,
    !DirectionSensitive
  ) |>
  arrange(
    desc(abs(MeanEffect)),
    Gene
  ) |>
  make_example(
    category = "An uncertain response",
    explanation = paste(
      "A gene with a potentially substantial",
      "estimated treatment effect, but",
      "insufficient statistical evidence",
      "under all four methods."
    )
  )

guided_examples <- bind_rows(
  example_crispld2,
  example_robust,
  example_disputed,
  example_direction,
  example_uncertain
)

print(
  as.data.frame(
    guided_examples |>
      dplyr::select(
        Category,
        Symbol,
        Gene,
        SignificantMethods,
        MinimumEffect,
        MaximumEffect
      )
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Prepare annotated browser data
# ------------------------------------------------------------

annotated_results <- results |>
  dplyr::select(
    Gene,
    Method,
    baseMean,
    log2FoldChange,
    lfcSE,
    pvalue,
    padj
  ) |>
  left_join(
    annotation,
    by = "Gene"
  )

stopifnot(
  nrow(annotated_results) == nrow(results)
)

write.csv(
  annotation,
  file.path(
    explorer_dir,
    "asthma-gene-annotation.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  gene_profiles,
  file.path(
    explorer_dir,
    "asthma-gene-profiles.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  guided_examples,
  file.path(
    explorer_dir,
    "asthma-guided-examples.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  annotated_results,
  file.path(
    explorer_dir,
    "asthma-annotated-effects.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  category_summary,
  file.path(
    output_dir,
    "gene-category-summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  annotation_summary,
  file.path(
    output_dir,
    "annotation-summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Record annotation provenance
# ------------------------------------------------------------

write.csv(
  AnnotationDbi::metadata(org.Hs.eg.db),
  file.path(
    output_dir,
    "annotation-database-metadata.csv"
  ),
  row.names = FALSE
)

cat(
  "\nAnnotated observations:",
  nrow(annotated_results),
  "\n"
)

cat(
  "Guided scientific examples:",
  nrow(guided_examples),
  "\n"
)

cat(
  "\nGene annotation completed.\n"
)