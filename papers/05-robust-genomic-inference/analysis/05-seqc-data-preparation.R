library(seqc)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

processed_dir <- "data/processed/calibrated-rnaseq"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  processed_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ==========================================================
# 1. Load the two development laboratories
# ==========================================================

data("ILM_refseq_gene_BGI", package = "seqc")
data("ILM_refseq_gene_MAY", package = "seqc")

laboratories <- list(
  BGI = ILM_refseq_gene_BGI,
  MAY = ILM_refseq_gene_MAY
)

annotation_columns <- c(
  "EntrezID",
  "Symbol",
  "GeneLength",
  "IsERCC"
)

# ==========================================================
# 2. Parse and validate sequencing identifiers
# ==========================================================

prepare_laboratory <- function(dataset, laboratory) {
  
  stopifnot(
    identical(
      names(dataset)[1:4],
      annotation_columns
    )
  )
  
  annotation <- dataset[, annotation_columns]
  
  annotation$EntrezID <- as.character(
    annotation$EntrezID
  )
  
  annotation$Symbol <- as.character(
    annotation$Symbol
  )
  
  stopifnot(
    !anyDuplicated(annotation$EntrezID),
    !anyNA(annotation$IsERCC)
  )
  
  # Extract sequencing measurements.
  
  counts <- as.matrix(
    dataset[, -(1:4)]
  )
  
  # Audit all available sample types.
  
  sample_types <- sub(
    "_.*$",
    "",
    colnames(counts)
  )
  
  cat(
    "\nAvailable sample types:",
    laboratory,
    "\n"
  )
  
  print(table(sample_types))
  
  # Restrict this investigation to the four
  # reference RNA samples with known mixtures.
  
  keep_measurements <- sample_types %in%
    c("A", "B", "C", "D")
  
  cat(
    "\nExcluded measurements:",
    sum(!keep_measurements),
    "\n"
  )
  
  counts <- counts[
    , keep_measurements,
    drop = FALSE
  ]
  
  stopifnot(
    ncol(counts) > 0,
    all(
      c("A", "B", "C", "D") %in%
        sample_types[keep_measurements]
    )
  )
  
  stopifnot(
    is.numeric(counts),
    all(is.finite(counts)),
    all(counts >= 0),
    all(counts == floor(counts))
  )
  
  rownames(counts) <- annotation$EntrezID
  
  pattern <- paste0(
    "^([ABCD])_([^_]+)_",
    "(L[0-9]+)_(FlowCell[^_]+)$"
  )
  
  parsed <- regmatches(
    colnames(counts),
    regexec(pattern, colnames(counts))
  )
  
  valid <- lengths(parsed) == 5
  
  if (!all(valid)) {
    
    cat("\nUnrecognised identifiers:\n")
    
    print(colnames(counts)[!valid])
    
    stop(
      "Sample naming structure requires inspection."
    )
  }
  
  parsed <- do.call(rbind, parsed)
  
  metadata <- data.frame(
    Laboratory = laboratory,
    
    OriginalName = parsed[, 1],
    
    Sample = parsed[, 2],
    
    Replicate = parsed[, 3],
    
    Lane = parsed[, 4],
    
    FlowCell = parsed[, 5],
    
    stringsAsFactors = FALSE
  )
  
  metadata$PreparationID <- paste(
    metadata$Laboratory,
    metadata$Sample,
    metadata$Replicate,
    sep = "_"
  )
  
  metadata$MeasurementID <- paste(
    laboratory,
    metadata$OriginalName,
    sep = "_"
  )
  
  stopifnot(
    !anyDuplicated(metadata$MeasurementID)
  )
  
  colnames(counts) <- metadata$MeasurementID
  
  # Separate endogenous and external RNA.
  
  human <- !annotation$IsERCC
  
  ercc <- annotation$IsERCC
  
  stopifnot(
    any(human),
    any(ercc)
  )
  
  metadata$TotalReads <- colSums(counts)
  
  metadata$HumanReads <- colSums(
    counts[human, , drop = FALSE]
  )
  
  metadata$ERCCReads <- colSums(
    counts[ercc, , drop = FALSE]
  )
  
  metadata$ERCCFraction <-
    metadata$ERCCReads /
    metadata$TotalReads
  
  metadata$DetectedHumanGenes <- colSums(
    counts[human, , drop = FALSE] > 0
  )
  
  metadata$DetectedERCC <- colSums(
    counts[ercc, , drop = FALSE] > 0
  )
  
  stopifnot(
    all(metadata$TotalReads > 0),
    all(metadata$HumanReads > 0)
  )
  
  list(
    Annotation = annotation,
    Counts = counts,
    Metadata = metadata
  )
}

prepared <- lapply(
  names(laboratories),
  
  function(lab) {
    
    prepare_laboratory(
      laboratories[[lab]],
      lab
    )
  }
)

names(prepared) <- names(laboratories)

# ==========================================================
# 3. Align genomic features between laboratories
# ==========================================================

reference_annotation <-
  prepared$BGI$Annotation

for (lab in names(prepared)) {
  
  index <- match(
    reference_annotation$EntrezID,
    
    prepared[[lab]]$Annotation$EntrezID
  )
  
  stopifnot(
    !anyNA(index),
    !anyDuplicated(index)
  )
  
  prepared[[lab]]$Counts <-
    prepared[[lab]]$Counts[
      index, , drop = FALSE
    ]
  
  prepared[[lab]]$Annotation <-
    prepared[[lab]]$Annotation[
      index, , drop = FALSE
    ]
  
  stopifnot(
    identical(
      reference_annotation$EntrezID,
      prepared[[lab]]$Annotation$EntrezID
    ),
    
    identical(
      reference_annotation$IsERCC,
      prepared[[lab]]$Annotation$IsERCC
    )
  )
}

counts <- do.call(
  cbind,
  
  lapply(
    prepared,
    function(x) x$Counts
  )
)

metadata <- bind_rows(
  lapply(
    prepared,
    function(x) x$Metadata
  )
)

annotation <- reference_annotation

stopifnot(
  identical(
    colnames(counts),
    metadata$MeasurementID
  ),
  
  identical(
    rownames(counts),
    annotation$EntrezID
  )
)

# ==========================================================
# 4. Audit experimental hierarchy
# ==========================================================

design_audit <- metadata |>
  group_by(
    Laboratory,
    Sample,
    Replicate
  ) |>
  summarise(
    
    Measurements = n(),
    
    Lanes = n_distinct(Lane),
    
    FlowCells = n_distinct(FlowCell),
    
    TotalReads = sum(TotalReads),
    
    HumanReads = sum(HumanReads),
    
    ERCCReads = sum(ERCCReads),
    
    .groups = "drop"
  )

cat("\nExperimental design audit:\n")

print(
  as.data.frame(design_audit),
  row.names = FALSE
)

laboratory_summary <- metadata |>
  group_by(
    Laboratory,
    Sample
  ) |>
  summarise(
    
    Measurements = n(),
    
    ReplicateIdentifiers =
      n_distinct(Replicate),
    
    MedianReads = median(TotalReads),
    
    MedianERCCFraction =
      median(ERCCFraction),
    
    MinimumERCCFraction =
      min(ERCCFraction),
    
    MaximumERCCFraction =
      max(ERCCFraction),
    
    MedianDetectedGenes =
      median(DetectedHumanGenes),
    
    .groups = "drop"
  )

cat("\nLaboratory and sample summary:\n")

print(
  as.data.frame(laboratory_summary),
  row.names = FALSE
)

# ==========================================================
# 5. Inspect external RNA spike-ins
# ==========================================================

ercc_index <- annotation$IsERCC

ercc_annotation <- annotation[
  ercc_index, , drop = FALSE
]

ercc_counts <- counts[
  ercc_index, , drop = FALSE
]

ercc_audit <- data.frame(
  
  EntrezID = ercc_annotation$EntrezID,
  
  Symbol = ercc_annotation$Symbol,
  
  GeneLength = ercc_annotation$GeneLength,
  
  TotalReads = rowSums(ercc_counts),
  
  DetectionRate = rowMeans(
    ercc_counts > 0
  )
)

cat("\nFeature summary:\n")

print(
  data.frame(
    TotalFeatures = nrow(annotation),
    
    HumanFeatures = sum(
      !annotation$IsERCC
    ),
    
    ERCCFeatures = sum(
      annotation$IsERCC
    ),
    
    ERCCDetectedAtLeastOnce = sum(
      rowSums(ercc_counts) > 0
    ),
    
    Measurements = ncol(counts)
  ),
  
  row.names = FALSE
)

cat("\nFirst 12 ERCC features:\n")

print(
  head(ercc_audit, 12),
  row.names = FALSE
)

# ==========================================================
# 6. Aggregate technical sequencing measurements
# ==========================================================

# Provisional aggregation by laboratory,
# RNA sample and replicate identifier.
#
# These are NOT assumed to be independent
# biological samples.
#
# The original lane-level data are retained.

preparation_ids <- unique(
  metadata$PreparationID
)

aggregated_counts <- vapply(
  preparation_ids,
  
  function(id) {
    
    rowSums(
      counts[
        ,
        metadata$PreparationID == id,
        drop = FALSE
      ]
    )
  },
  
  numeric(nrow(counts))
)

rownames(aggregated_counts) <-
  annotation$EntrezID

colnames(aggregated_counts) <-
  preparation_ids

aggregated_metadata <- metadata |>
  group_by(
    PreparationID,
    Laboratory,
    Sample,
    Replicate
  ) |>
  summarise(
    
    Measurements = n(),
    
    Lanes = n_distinct(Lane),
    
    FlowCells = n_distinct(FlowCell),
    
    .groups = "drop"
  )

aggregated_metadata <-
  aggregated_metadata[
    match(
      preparation_ids,
      aggregated_metadata$PreparationID
    ),
    ,
    drop = FALSE
  ]

aggregated_metadata$TotalReads <-
  colSums(aggregated_counts)

aggregated_metadata$HumanReads <-
  colSums(
    aggregated_counts[
      !annotation$IsERCC,
      ,
      drop = FALSE
    ]
  )

aggregated_metadata$ERCCReads <-
  colSums(
    aggregated_counts[
      annotation$IsERCC,
      ,
      drop = FALSE
    ]
  )

aggregated_metadata$ERCCFraction <-
  aggregated_metadata$ERCCReads /
  aggregated_metadata$TotalReads

stopifnot(
  
  identical(
    colnames(aggregated_counts),
    aggregated_metadata$PreparationID
  ),
  
  all(
    rowSums(aggregated_counts) ==
      rowSums(counts)
  )
)

cat("\nAggregation audit:\n")

print(
  data.frame(
    OriginalMeasurements = ncol(counts),
    
    AggregatedUnits =
      ncol(aggregated_counts),
    
    TotalOriginalReads =
      sum(counts),
    
    TotalAggregatedReads =
      sum(aggregated_counts),
    
    MaximumFeatureCountDifference =
      max(abs(
        rowSums(counts) -
          rowSums(aggregated_counts)
      ))
  ),
  
  row.names = FALSE
)

# ==========================================================
# 7. Preliminary quality-control graphics
# ==========================================================

sample_colours <- c(
  A = "#164E63",
  B = "#0D9488",
  C = "#D97706",
  D = "#933B52"
)

p1 <- ggplot(
  metadata,
  
  aes(
    Sample,
    TotalReads / 1e6,
    fill = Sample
  )
) +
  geom_boxplot(
    outlier.alpha = 0.3
  ) +
  facet_wrap(~ Laboratory) +
  scale_fill_manual(
    values = sample_colours
  ) +
  labs(
    title = "Sequencing depth by laboratory",
    
    x = "Reference RNA sample",
    
    y = "Mapped counts (millions)"
  ) +
  theme_research() +
  theme(legend.position = "none")

p2 <- ggplot(
  metadata,
  
  aes(
    Sample,
    ERCCFraction,
    fill = Sample
  )
) +
  geom_boxplot(
    outlier.alpha = 0.3
  ) +
  facet_wrap(~ Laboratory) +
  scale_fill_manual(
    values = sample_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "External RNA representation",
    
    x = "Reference RNA sample",
    
    y = "Fraction of mapped counts from ERCC"
  ) +
  theme_research() +
  theme(legend.position = "none")

p3 <- ggplot(
  aggregated_metadata,
  
  aes(
    Replicate,
    ERCCFraction,
    colour = Sample,
    group = Sample
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  facet_wrap(~ Laboratory) +
  scale_colour_manual(
    values = sample_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "External RNA variation between replicate identifiers",
    
    x = "Replicate identifier",
    
    y = "ERCC fraction",
    
    colour = "RNA sample"
  ) +
  theme_research()

p4 <- ggplot(
  ercc_audit,
  
  aes(
    TotalReads + 1,
    DetectionRate
  )
) +
  geom_point(
    colour = "#164E63",
    alpha = 0.7,
    size = 2
  ) +
  scale_x_log10() +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  labs(
    title = "Detectability of external RNA controls",
    
    x = "Total mapped counts + 1",
    
    y = "Proportion of measurements detected"
  ) +
  theme_research()

figure <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title = "SEQC sequencing data and external RNA controls",
    
    subtitle = paste(
      "BGI and Mayo Clinic:",
      ncol(counts),
      "technical sequencing measurements"
    )
  )

print(figure)

# ==========================================================
# 8. Save reproducible analysis data
# ==========================================================

saveRDS(
  list(
    Annotation = annotation,
    Counts = counts,
    Metadata = metadata
  ),
  
  file.path(
    processed_dir,
    "seqc-lane-level.rds"
  )
)

saveRDS(
  list(
    Annotation = annotation,
    Counts = aggregated_counts,
    Metadata = aggregated_metadata
  ),
  
  file.path(
    processed_dir,
    "seqc-aggregated.rds"
  )
)

exports <- list(
  
  "seqc-design-audit.csv" =
    design_audit,
  
  "seqc-laboratory-summary.csv" =
    laboratory_summary,
  
  "seqc-measurement-metadata.csv" =
    metadata,
  
  "seqc-aggregated-metadata.csv" =
    aggregated_metadata,
  
  "seqc-ercc-audit.csv" =
    ercc_audit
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
    "05-seqc-data-preparation.png"
  ),
  
  figure,
  
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "05-seqc-data-preparation.pdf"
  ),
  
  figure,
  
  width = 15,
  height = 11
)

cat(
  "\nSEQC data preparation completed.\n"
)