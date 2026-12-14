library(seqc)
library(CpmERCCutoff)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/robust-genomics"

laboratories <- c(
  "BGI", "MAY", "AGR",
  "CNL", "COH", "NVS"
)

sample_names <- c("A", "B", "C", "D")

# ==========================================================
# 1. Load and validate ERCC reference concentrations
# ==========================================================

data(
  "exp_input",
  package = "CpmERCCutoff"
)

reference <- exp_input |>
  transmute(
    
    EntrezID = ercc_id,
    
    Subgroup = subgroup,
    
    ConcentrationA = ercc1_conc,
    
    ConcentrationB = ercc2_conc,
    
    ConcentrationC =
      0.75 * ercc1_conc +
      0.25 * ercc2_conc,
    
    ConcentrationD =
      0.25 * ercc1_conc +
      0.75 * ercc2_conc
  ) |>
  mutate(
    
    ExpectedAB =
      log2(ConcentrationA /
             ConcentrationB),
    
    ExpectedCD =
      log2(ConcentrationC /
             ConcentrationD)
  )

stopifnot(
  nrow(reference) == 92,
  
  !anyDuplicated(reference$EntrezID),
  
  all(table(reference$Subgroup) == 23),
  
  all(reference$ConcentrationA > 0),
  
  all(reference$ConcentrationB > 0)
)

cat("\nReference concentration audit:\n")

print(
  reference |>
    group_by(Subgroup) |>
    summarise(
      
      Transcripts = n(),
      
      MinimumAB =
        min(2^ExpectedAB),
      
      MaximumAB =
        max(2^ExpectedAB),
      
      MinimumCD =
        min(2^ExpectedCD),
      
      MaximumCD =
        max(2^ExpectedCD),
      
      .groups = "drop"
    )
)

# ==========================================================
# 2. Load frozen human-gene calibration
# ==========================================================

development <- read.csv(
  file.path(
    output_dir,
    "seqc-scale-estimates.csv"
  )
)

development <- development |>
  filter(Method == "Mixture constrained")

stopifnot(
  nrow(development) == 2
)

frozen_a <- exp(
  mean(log(development$ScaleA))
)

implied_scales <- function(a) {
  
  c(
    A = a,
    B = 1,
    C = 0.75 * a + 0.25,
    D = 0.25 * a + 0.75
  )
}

frozen_scales <- implied_scales(
  frozen_a
)

cat("\nFrozen mixture calibration:\n")

print(frozen_scales)

# ==========================================================
# 3. Prepare individual sequencing preparations
# ==========================================================

prepare_lab <- function(lab) {
  
  dataset_name <- paste0(
    "ILM_refseq_gene_",
    lab
  )
  
  env <- new.env()
  
  data(
    list = dataset_name,
    package = "seqc",
    envir = env
  )
  
  dataset <- get(
    dataset_name,
    envir = env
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
    
    all(is.finite(counts)),
    
    all(counts >= 0),
    
    !anyNA(annotation$IsERCC)
  )
  
  keep <- grepl(
    paste0(
      "^([ABCD])_([1-5])_",
      "(L[0-9]+)_(FlowCell[^_]+)$"
    ),
    colnames(counts)
  )
  
  counts <- counts[
    , keep,
    drop = FALSE
  ]
  
  ids <- colnames(counts)
  
  sample <- sub(
    "_.*$",
    "",
    ids
  )
  
  replicate <- sub(
    "^[ABCD]_([^_]+)_.*$",
    "\\1",
    ids
  )
  
  preparation <- paste(
    sample,
    replicate,
    sep = "_"
  )
  
  preparation_ids <- unique(
    preparation
  )
  
  aggregated <- vapply(
    
    preparation_ids,
    
    function(id) {
      
      rowSums(
        counts[
          ,
          preparation == id,
          drop = FALSE
        ]
      )
    },
    
    numeric(nrow(counts))
  )
  
  rownames(aggregated) <-
    rownames(counts)
  
  colnames(aggregated) <-
    preparation_ids
  
  metadata <- data.frame(
    
    Laboratory = lab,
    
    Preparation = preparation_ids,
    
    Sample = sub(
      "_.*$",
      "",
      preparation_ids
    ),
    
    Replicate = sub(
      "^.*_",
      "",
      preparation_ids
    ),
    
    stringsAsFactors = FALSE
  )
  
  metadata$PreparationType <- ifelse(
    
    metadata$Replicate == "5",
    
    "Replicate 5",
    
    "Replicates 1-4"
  )
  
  metadata$HumanReads <- colSums(
    aggregated[
      !annotation$IsERCC,
      ,
      drop = FALSE
    ]
  )
  
  stopifnot(
    all(metadata$HumanReads > 0)
  )
  
  ercc <- aggregated[
    annotation$IsERCC,
    ,
    drop = FALSE
  ]
  
  index <- match(
    reference$EntrezID,
    rownames(ercc)
  )
  
  stopifnot(
    !anyNA(index)
  )
  
  ercc <- ercc[
    index,
    ,
    drop = FALSE
  ]
  
  stopifnot(
    identical(
      rownames(ercc),
      reference$EntrezID
    )
  )
  
  list(
    
    Counts = ercc,
    
    Metadata = metadata
  )
}

prepared <- lapply(
  laboratories,
  prepare_lab
)

names(prepared) <- laboratories

# ==========================================================
# 4. Construct ERCC expression profiles
# ==========================================================

construct_profile <- function(
    object,
    replicates
) {
  
  metadata <- object$Metadata
  
  counts <- object$Counts
  
  selected <- metadata$Replicate %in%
    as.character(replicates)
  
  available <- table(
    factor(
      metadata$Sample[selected],
      levels = sample_names
    )
  )
  
  if (any(available == 0)) {
    
    return(NULL)
  }
  
  pooled <- vapply(
    
    sample_names,
    
    function(s) {
      
      rowSums(
        counts[
          ,
          selected &
            metadata$Sample == s,
          drop = FALSE
        ]
      )
    },
    
    numeric(nrow(counts))
  )
  
  rownames(pooled) <- rownames(counts)
  
  colnames(pooled) <- sample_names
  
  human_depth <- vapply(
    
    sample_names,
    
    function(s) {
      
      sum(
        metadata$HumanReads[
          selected &
            metadata$Sample == s
        ]
      )
    },
    
    numeric(1)
  )
  
  proportions <- sweep(
    pooled,
    2,
    human_depth,
    "/"
  )
  
  list(
    
    Counts = pooled,
    
    Proportions = proportions,
    
    HumanDepth = human_depth
  )
}

# ==========================================================
# 5. Estimate external scale
# ==========================================================

estimate_ercc_scale <- function(
    profile,
    minimum_count = 100
) {
  
  p <- profile$Proportions
  
  counts <- profile$Counts
  
  eligible_ab <-
    counts[, "A"] >= minimum_count &
    counts[, "B"] >= minimum_count
  
  eligible_cd <-
    counts[, "C"] >= minimum_count &
    counts[, "D"] >= minimum_count
  
  observed_ab <- rep(
    NA_real_,
    nrow(counts)
  )
  
  observed_cd <- observed_ab
  
  observed_ab[eligible_ab] <- log2(
    
    p[eligible_ab, "A"] /
      p[eligible_ab, "B"]
  )
  
  observed_cd[eligible_cd] <- log2(
    
    p[eligible_cd, "C"] /
      p[eligible_cd, "D"]
  )
  
  delta_ab <-
    reference$ExpectedAB -
    observed_ab
  
  delta_cd <-
    reference$ExpectedCD -
    observed_cd
  
  result <- reference |>
    mutate(
      
      CountA = counts[, "A"],
      
      CountB = counts[, "B"],
      
      CountC = counts[, "C"],
      
      CountD = counts[, "D"],
      
      EligibleAB = eligible_ab,
      
      EligibleCD = eligible_cd,
      
      ObservedAB = observed_ab,
      
      ObservedCD = observed_cd,
      
      DeltaAB = delta_ab,
      
      DeltaCD = delta_cd,
      
      IndividualScaleAB =
        2^delta_ab,
      
      IndividualScaleCD =
        2^delta_cd
    )
  
  stopifnot(
    sum(eligible_ab) >= 10,
    sum(eligible_cd) >= 10
  )
  
  list(
    
    Results = result,
    
    ScaleAB =
      2^median(
        delta_ab,
        na.rm = TRUE
      ),
    
    ScaleCD =
      2^median(
        delta_cd,
        na.rm = TRUE
      )
  )
}

# ==========================================================
# 6. Pooled laboratory-level estimates
# ==========================================================

pooled_results <- list()

scale_results <- list()

profiles <- list()

for (lab in laboratories) {
  
  profile <- construct_profile(
    prepared[[lab]],
    replicates = 1:4
  )
  
  stopifnot(!is.null(profile))
  
  profiles[[lab]] <- profile
  
  fit <- estimate_ercc_scale(
    profile,
    minimum_count = 100
  )
  
  pooled_results[[lab]] <-
    fit$Results |>
    mutate(
      Laboratory = lab
    )
  
  scale_results[[lab]] <-
    data.frame(
      
      Laboratory = lab,
      
      ERCCScaleAB = fit$ScaleAB,
      
      ERCCScaleCD = fit$ScaleCD,
      
      FrozenScaleAB = frozen_a,
      
      FrozenScaleCD =
        unname(
          frozen_scales["C"] /
            frozen_scales["D"]
        ),
      
      EligibleAB =
        sum(fit$Results$EligibleAB),
      
      EligibleCD =
        sum(fit$Results$EligibleCD),
      
      DifferenceABPercentage =
        100 * (
          fit$ScaleAB / frozen_a - 1
        ),
      
      DifferenceCDPercentage =
        100 * (
          fit$ScaleCD /
            (
              frozen_scales["C"] /
                frozen_scales["D"]
            ) - 1
        )
    )
}

pooled_results <- bind_rows(
  pooled_results
)

scale_results <- bind_rows(
  scale_results
)

cat("\nExternal ERCC calibration:\n")

print(
  as.data.frame(scale_results),
  row.names = FALSE
)

# ==========================================================
# 7. Compare concentration-ratio subgroups
# ==========================================================

subgroup_results <- pooled_results |>
  filter(EligibleAB) |>
  group_by(
    Laboratory,
    Subgroup
  ) |>
  summarise(
    
    Transcripts = n(),
    
    MedianScale =
      2^median(DeltaAB),
    
    LowerQuartile =
      2^quantile(
        DeltaAB,
        0.25,
        names = FALSE
      ),
    
    UpperQuartile =
      2^quantile(
        DeltaAB,
        0.75,
        names = FALSE
      ),
    
    MedianAbsoluteDeviation =
      mad(DeltaAB),
    
    .groups = "drop"
  )

cat("\nERCC subgroup consistency:\n")

print(
  as.data.frame(subgroup_results),
  row.names = FALSE
)

# ==========================================================
# 8. Evaluate known ERCC expression ratios
# ==========================================================

# The frozen mixture calibration has not
# been fitted to these ERCC measurements.
#
# ERCC-fitted performance is an in-sample
# descriptive benchmark.

performance_results <- list()

for (lab in laboratories) {
  
  result <- pooled_results |>
    filter(Laboratory == lab)
  
  estimates <- scale_results |>
    filter(Laboratory == lab)
  
  methods <- list(
    
    "Total count" = c(
      AB = 1,
      CD = 1
    ),
    
    "Frozen mixture" = c(
      
      AB = frozen_a,
      
      CD = unname(
        frozen_scales["C"] /
          frozen_scales["D"]
      )
    ),
    
    "ERCC fitted" = c(
      
      AB = estimates$ERCCScaleAB,
      
      CD = estimates$ERCCScaleCD
    )
  )
  
  for (method in names(methods)) {
    
    scales <- methods[[method]]
    
    error_ab <-
      result$ObservedAB +
      log2(scales["AB"]) -
      result$ExpectedAB
    
    error_cd <-
      result$ObservedCD +
      log2(scales["CD"]) -
      result$ExpectedCD
    
    performance_results[[
      length(performance_results) + 1
    ]] <- data.frame(
      
      Laboratory = lab,
      
      Method = method,
      
      Contrast = c("A/B", "C/D"),
      
      Transcripts = c(
        
        sum(is.finite(error_ab)),
        
        sum(is.finite(error_cd))
      ),
      
      RMSE = c(
        
        sqrt(mean(
          error_ab^2,
          na.rm = TRUE
        )),
        
        sqrt(mean(
          error_cd^2,
          na.rm = TRUE
        ))
      ),
      
      MedianAbsoluteError = c(
        
        median(
          abs(error_ab),
          na.rm = TRUE
        ),
        
        median(
          abs(error_cd),
          na.rm = TRUE
        )
      ),
      
      MeanError = c(
        
        mean(
          error_ab,
          na.rm = TRUE
        ),
        
        mean(
          error_cd,
          na.rm = TRUE
        )
      )
    )
  }
}

performance_results <- bind_rows(
  performance_results
)

cat("\nKnown ERCC ratio reconstruction:\n")

print(
  as.data.frame(performance_results),
  row.names = FALSE
)

# ==========================================================
# 9. Preparation-level variability
# ==========================================================

preparation_results <- list()

for (lab in laboratories) {
  
  for (replicate in 1:5) {
    
    profile <- construct_profile(
      
      prepared[[lab]],
      
      replicates = replicate
    )
    
    if (is.null(profile)) {
      
      next
    }
    
    fit <- estimate_ercc_scale(
      
      profile,
      
      minimum_count = 100
    )
    
    preparation_results[[
      length(preparation_results) + 1
    ]] <- data.frame(
      
      Laboratory = lab,
      
      Replicate = replicate,
      
      PreparationType = ifelse(
        
        replicate == 5,
        
        "Replicate 5",
        
        "Replicates 1-4"
      ),
      
      ScaleAB = fit$ScaleAB,
      
      ScaleCD = fit$ScaleCD,
      
      EligibleAB =
        sum(fit$Results$EligibleAB),
      
      EligibleCD =
        sum(fit$Results$EligibleCD),
      
      DifferenceABPercentage =
        100 * (
          fit$ScaleAB / frozen_a - 1
        )
    )
  }
}

preparation_results <- bind_rows(
  preparation_results
)

preparation_summary <-
  preparation_results |>
  filter(Replicate <= 4) |>
  group_by(Laboratory) |>
  summarise(
    
    Preparations = n(),
    
    MedianScaleAB =
      median(ScaleAB),
    
    MinimumScaleAB =
      min(ScaleAB),
    
    MaximumScaleAB =
      max(ScaleAB),
    
    LogScaleSD =
      sd(log2(ScaleAB)),
    
    .groups = "drop"
  )

cat("\nPreparation-level scale variability:\n")

print(
  as.data.frame(preparation_summary),
  row.names = FALSE
)

cat("\nReplicate 5 measurements:\n")

print(
  as.data.frame(
    preparation_results |>
      filter(Replicate == 5)
  ),
  
  row.names = FALSE
)

# ==========================================================
# 10. Sensitivity to low-abundance transcripts
# ==========================================================

thresholds <- c(
  10, 25, 50, 100,
  250, 500, 1000
)

sensitivity_results <- list()

for (lab in laboratories) {
  
  for (threshold in thresholds) {
    
    fit <- estimate_ercc_scale(
      
      profiles[[lab]],
      
      minimum_count = threshold
    )
    
    sensitivity_results[[
      length(sensitivity_results) + 1
    ]] <- data.frame(
      
      Laboratory = lab,
      
      MinimumCount = threshold,
      
      ScaleAB = fit$ScaleAB,
      
      ScaleCD = fit$ScaleCD,
      
      EligibleAB =
        sum(fit$Results$EligibleAB),
      
      EligibleCD =
        sum(fit$Results$EligibleCD)
    )
  }
}

sensitivity_results <- bind_rows(
  sensitivity_results
)

cat("\nCount-threshold sensitivity:\n")

print(
  as.data.frame(sensitivity_results),
  row.names = FALSE
)

# ==========================================================
# 11. Cross-laboratory summary
# ==========================================================

overall_summary <- data.frame(
  
  Laboratories =
    nrow(scale_results),
  
  FrozenScaleAB =
    frozen_a,
  
  GeometricMeanERCCScaleAB =
    exp(mean(log(
      scale_results$ERCCScaleAB
    ))),
  
  MinimumERCCScaleAB =
    min(scale_results$ERCCScaleAB),
  
  MaximumERCCScaleAB =
    max(scale_results$ERCCScaleAB),
  
  MedianAbsoluteDifferencePercentage =
    median(abs(
      scale_results$
        DifferenceABPercentage
    ))
)

cat("\nOverall calibration agreement:\n")

print(
  overall_summary,
  row.names = FALSE
)

overall_performance <-
  performance_results |>
  group_by(
    Method,
    Contrast
  ) |>
  summarise(
    
    Laboratories = n(),
    
    PooledRMSE = sqrt(
      
      sum(Transcripts * RMSE^2) /
        sum(Transcripts)
    ),
    
    MeanLaboratoryRMSE =
      mean(RMSE),
    
    .groups = "drop"
  )

cat("\nOverall ERCC reconstruction performance:\n")

print(
  as.data.frame(overall_performance),
  row.names = FALSE
)

# ==========================================================
# 12. Research graphics
# ==========================================================

method_colours <- c(
  
  "Total count" = "#64748B",
  
  "Frozen mixture" = "#0D9488",
  
  "ERCC fitted" = "#D97706"
)

p1 <- ggplot(
  
  scale_results,
  
  aes(
    Laboratory,
    ERCCScaleAB
  )
) +
  geom_hline(
    
    yintercept = frozen_a,
    
    colour = "#0D9488",
    
    linetype = "dashed",
    
    linewidth = 1
  ) +
  geom_hline(
    
    yintercept = 1,
    
    colour = "#64748B",
    
    linetype = "dotted"
  ) +
  geom_point(
    
    colour = "#164E63",
    
    size = 3
  ) +
  labs(
    
    title = "External RNA calibration",
    
    subtitle =
      "Dashed line: frozen human-gene mixture estimate",
    
    x = "Laboratory",
    
    y = "Relative scale of A versus B"
  ) +
  theme_research()

p2 <- ggplot(
  
  preparation_results,
  
  aes(
    Laboratory,
    ScaleAB,
    colour = PreparationType
  )
) +
  geom_hline(
    
    yintercept = frozen_a,
    
    colour = "#0D9488",
    
    linetype = "dashed"
  ) +
  geom_point(
    
    position = position_jitter(
      
      width = 0.12,
      
      height = 0,
      
      seed = 2041
    ),
    
    size = 2.5
  ) +
  scale_colour_manual(
    
    values = c(
      
      "Replicates 1-4" = "#164E63",
      
      "Replicate 5" = "#D97706"
    )
  ) +
  labs(
    
    title = "Variation between preparations",
    
    x = "Laboratory",
    
    y = "ERCC-derived scale",
    
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  
  performance_results,
  
  aes(
    Laboratory,
    RMSE,
    fill = Method
  )
) +
  geom_col(
    
    position = "dodge",
    
    width = 0.8
  ) +
  facet_wrap(~ Contrast) +
  scale_fill_manual(
    values = method_colours
  ) +
  labs(
    
    title = "Recovery of known ERCC ratios",
    
    x = "Laboratory",
    
    y = "Log2 reconstruction RMSE",
    
    fill = NULL
  ) +
  theme_research()

p4 <- ggplot(
  
  sensitivity_results,
  
  aes(
    MinimumCount,
    ScaleAB,
    colour = Laboratory
  )
) +
  geom_hline(
    
    yintercept = frozen_a,
    
    colour = "#0D9488",
    
    linetype = "dashed"
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(
    
    title = "Sensitivity to transcript abundance",
    
    x = "Minimum pooled count",
    
    y = "ERCC-derived scale",
    
    colour = "Laboratory"
  ) +
  theme_research()

figure <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    
    title =
      "Independent external RNA calibration",
    
    subtitle =
      "Six SEQC laboratories and 92 synthetic RNA controls"
  )

print(figure)

# ==========================================================
# 13. Export reproducible results
# ==========================================================

exports <- list(
  
  "seqc-ercc-reference.csv" =
    reference,
  
  "seqc-ercc-transcript-results.csv" =
    pooled_results,
  
  "seqc-ercc-scale-estimates.csv" =
    scale_results,
  
  "seqc-ercc-subgroup-results.csv" =
    subgroup_results,
  
  "seqc-ercc-performance.csv" =
    performance_results,
  
  "seqc-ercc-preparation-results.csv" =
    preparation_results,
  
  "seqc-ercc-preparation-summary.csv" =
    preparation_summary,
  
  "seqc-ercc-threshold-sensitivity.csv" =
    sensitivity_results,
  
  "seqc-ercc-overall-summary.csv" =
    overall_summary,
  
  "seqc-ercc-overall-performance.csv" =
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
    
    "08-external-calibration.png"
  ),
  
  figure,
  
  width = 16,
  
  height = 12,
  
  dpi = 180
)

ggsave(
  
  file.path(
    
    output_dir,
    
    "08-external-calibration.pdf"
  ),
  
  figure,
  
  width = 16,
  
  height = 12
)

cat(
  "\nExternal RNA calibration completed.\n"
)