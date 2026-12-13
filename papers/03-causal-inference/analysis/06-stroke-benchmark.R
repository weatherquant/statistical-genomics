library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/causal-inference/stroke"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Load original clinical data
# ----------------------------------------------------------

IST <- readRDS(
  "data/raw/stroke/IST-version-2.rds"
)

stopifnot(
  nrow(IST) == 19435,
  all(IST$RXASP %in% c("Y", "N")),
  all(IST$OCCODE %in% c(0, 1, 2, 3, 4, 9))
)

# ----------------------------------------------------------
# 2. Construct clinical analysis variables
# ----------------------------------------------------------

stroke <- IST |>
  mutate(
    PatientID = row_number(),
    .before = 1
  ) |>
  mutate(
    across(
      where(is.character),
      ~ na_if(trimws(.x), "")
    ),
    
    T = as.integer(RXASP == "Y"),
    
    Aspirin = factor(
      T,
      levels = c(0, 1),
      labels = c("No aspirin", "Aspirin")
    ),
    
    Heparin = factor(
      ifelse(RXHEP == "H", "M", RXHEP),
      levels = c("N", "L", "M")
    ),
    
    Consciousness = factor(
      RCONSC,
      levels = c("F", "D", "U"),
      labels = c(
        "Fully alert",
        "Drowsy",
        "Unconscious"
      )
    ),
    
    AtrialFibrillation = factor(
      ifelse(
        is.na(RATRIAL),
        "Not recorded",
        RATRIAL
      ),
      levels = c("N", "Y", "Not recorded")
    ),
    
    AgeGroup = cut(
      AGE,
      breaks = c(-Inf, 60, 70, 80, Inf),
      right = FALSE,
      labels = c(
        "Under 60",
        "60-69",
        "70-79",
        "80 and over"
      )
    ),
    
    Outcome6m = factor(
      OCCODE,
      levels = c(1, 2, 3, 4, 0, 9),
      labels = c(
        "Dead",
        "Dependent",
        "Independent, not recovered",
        "Recovered",
        "Unknown",
        "Unknown"
      )
    ),
    
    DeathDependency6m = case_when(
      OCCODE %in% c(1, 2) ~ 1,
      OCCODE %in% c(3, 4) ~ 0,
      TRUE ~ NA_real_
    ),
    
    Death6m = case_when(
      OCCODE == 1 ~ 1,
      OCCODE %in% c(2, 3, 4) ~ 0,
      TRUE ~ NA_real_
    ),
    
    Death14d = ifelse(
      SET14D == 1,
      ID14,
      NA_real_
    ),
    
    IschaemicStroke14d = ISC14,
    
    CerebralBleeding14d = H14,
    
    RecordedAspirin = case_when(
      toupper(DASP14) == "Y" ~ 1,
      toupper(DASP14) == "N" ~ 0,
      TRUE ~ NA_real_
    )
  )

# ----------------------------------------------------------
# 3. Preserve neurological deficit information
# ----------------------------------------------------------

deficit_variables <- paste0("RDEF", 1:8)

deficits <- as.matrix(
  stroke[, deficit_variables]
)

stroke$PositiveDeficits <- rowSums(
  deficits == "Y",
  na.rm = TRUE
)

stroke$UnassessableDeficits <- rowSums(
  deficits == "C",
  na.rm = TRUE
)

stopifnot(
  all(
    stroke$PositiveDeficits +
      stroke$UnassessableDeficits <= 8
  )
)

# These are descriptive counts, not a validated
# clinical stroke severity scale.

# ----------------------------------------------------------
# 4. Define endpoints
# ----------------------------------------------------------

endpoints <- tibble(
  Variable = c(
    "DeathDependency6m",
    "Death6m",
    "Death14d",
    "IschaemicStroke14d",
    "CerebralBleeding14d"
  ),
  
  Endpoint = c(
    "Death or dependency at six months",
    "Death at six months",
    "Death within 14 days",
    "Ischaemic stroke within 14 days",
    "Cerebral bleeding within 14 days"
  ),
  
  Primary = c(
    TRUE, FALSE, FALSE, FALSE, FALSE
  )
)

# ----------------------------------------------------------
# 5. Estimate absolute clinical risk differences
# ----------------------------------------------------------

estimate_risk_difference <- function(
    data,
    outcome,
    label
) {
  
  y <- data[[outcome]]
  t <- data$T
  
  stopifnot(
    all(y[!is.na(y)] %in% c(0, 1))
  )
  
  y1 <- y[t == 1]
  y0 <- y[t == 0]
  
  n1 <- sum(!is.na(y1))
  n0 <- sum(!is.na(y0))
  
  events1 <- sum(y1, na.rm = TRUE)
  events0 <- sum(y0, na.rm = TRUE)
  
  p1 <- events1 / n1
  p0 <- events0 / n0
  
  rd <- p1 - p0
  
  se <- sqrt(
    p1 * (1 - p1) / n1 +
      p0 * (1 - p0) / n0
  )
  
  lower <- rd - qnorm(0.975) * se
  upper <- rd + qnorm(0.975) * se
  
  # Worst-case bounds for the full randomised
  # population, allowing missing outcomes to
  # be either adverse or non-adverse.
  
  total1 <- length(y1)
  total0 <- length(y0)
  
  missing1 <- sum(is.na(y1))
  missing0 <- sum(is.na(y0))
  
  missing_lower <-
    events1 / total1 -
    (events0 + missing0) / total0
  
  missing_upper <-
    (events1 + missing1) / total1 -
    events0 / total0
  
  tibble(
    Endpoint = label,
    
    TotalAspirin = total1,
    TotalControl = total0,
    
    KnownAspirin = n1,
    KnownControl = n0,
    
    MissingAspirin = missing1,
    MissingControl = missing0,
    
    EventsAspirin = events1,
    EventsControl = events0,
    
    RiskAspirin = p1,
    RiskControl = p0,
    
    RiskDifference = rd,
    StandardError = se,
    
    Lower = lower,
    Upper = upper,
    
    RiskDifferencePP = 100 * rd,
    
    LowerPP = 100 * lower,
    UpperPP = 100 * upper,
    
    EventsPreventedPer1000 = -1000 * rd,
    
    PreventedLower = -1000 * upper,
    PreventedUpper = -1000 * lower,
    
    MissingLower = missing_lower,
    MissingUpper = missing_upper,
    
    PValue = 2 * pnorm(
      -abs(rd / se)
    )
  )
}

benchmark <- bind_rows(
  lapply(
    seq_len(nrow(endpoints)),
    function(i) {
      
      estimate_risk_difference(
        stroke,
        endpoints$Variable[i],
        endpoints$Endpoint[i]
      )
    }
  )
) |>
  left_join(
    endpoints,
    by = "Endpoint"
  )

cat("\nRandomised clinical benchmark:\n")

print(
  benchmark |>
    dplyr::select(
      Endpoint,
      KnownAspirin,
      KnownControl,
      EventsAspirin,
      EventsControl,
      RiskAspirin,
      RiskControl,
      RiskDifferencePP,
      LowerPP,
      UpperPP,
      EventsPreventedPer1000,
      PValue
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

cat("\nMissing outcome sensitivity:\n")

print(
  benchmark |>
    dplyr::select(
      Endpoint,
      MissingAspirin,
      MissingControl,
      RiskDifference,
      MissingLower,
      MissingUpper
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Six-month clinical outcome distribution
# ----------------------------------------------------------

outcome_distribution <- stroke |>
  count(
    Aspirin,
    Outcome6m
  ) |>
  group_by(Aspirin) |>
  mutate(
    Percentage = 100 * n / sum(n)
  ) |>
  ungroup()

cat("\nSix-month clinical outcomes:\n")

print(
  as.data.frame(outcome_distribution),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Baseline prognosis by age and consciousness
# ----------------------------------------------------------

prognosis <- stroke |>
  group_by(
    AgeGroup,
    Consciousness
  ) |>
  summarise(
    Patients = n(),
    
    KnownOutcomes = sum(
      !is.na(DeathDependency6m)
    ),
    
    AdverseOutcomes = sum(
      DeathDependency6m,
      na.rm = TRUE
    ),
    
    Risk = mean(
      DeathDependency6m,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

cat("\nClinical prognosis:\n")

print(
  as.data.frame(prognosis),
  row.names = FALSE
)

# ----------------------------------------------------------
# 8. Exploratory subgroup comparisons
# ----------------------------------------------------------

subgroup_results <- bind_rows(
  lapply(
    c("AgeGroup", "Consciousness", "Heparin"),
    
    function(v) {
      
      bind_rows(
        lapply(
          unique(as.character(stroke[[v]])),
          
          function(g) {
            
            subset_data <- stroke[
              !is.na(stroke[[v]]) &
                as.character(stroke[[v]]) == g,
            ]
            
            estimate_risk_difference(
              subset_data,
              "DeathDependency6m",
              "Death or dependency at six months"
            ) |>
              mutate(
                SubgroupVariable = v,
                Subgroup = g,
                Patients = nrow(subset_data)
              )
          }
        )
      )
    }
  )
)

cat("\nExploratory subgroup comparisons:\n")

print(
  subgroup_results |>
    dplyr::select(
      SubgroupVariable,
      Subgroup,
      Patients,
      RiskAspirin,
      RiskControl,
      RiskDifferencePP,
      LowerPP,
      UpperPP
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 9. Randomised versus as-treated comparison
# ----------------------------------------------------------

as_treated <- stroke |>
  filter(!is.na(RecordedAspirin)) |>
  mutate(
    T = RecordedAspirin
  )

comparison <- bind_rows(
  
  estimate_risk_difference(
    stroke,
    "DeathDependency6m",
    "Death or dependency at six months"
  ) |>
    mutate(
      Analysis = "Randomised allocation"
    ),
  
  estimate_risk_difference(
    as_treated,
    "DeathDependency6m",
    "Death or dependency at six months"
  ) |>
    mutate(
      Analysis = "Recorded aspirin use"
    )
)

cat("\nRandomised versus as-treated comparison:\n")

print(
  comparison |>
    dplyr::select(
      Analysis,
      KnownAspirin,
      KnownControl,
      RiskAspirin,
      RiskControl,
      RiskDifferencePP,
      LowerPP,
      UpperPP
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Research graphics
# ----------------------------------------------------------

outcome_colours <- c(
  "Dead" = "#933B52",
  "Dependent" = "#D97706",
  "Independent, not recovered" = "#64748B",
  "Recovered" = "#0D9488",
  "Unknown" = "#CBD5E1"
)

p1 <- ggplot(
  outcome_distribution,
  aes(
    Aspirin,
    Percentage,
    fill = Outcome6m
  )
) +
  geom_col() +
  scale_fill_manual(
    values = outcome_colours
  ) +
  coord_flip() +
  labs(
    title = "Clinical outcomes at six months",
    x = NULL,
    y = "Patients (%)",
    fill = NULL
  ) +
  theme_research() +
  theme(
    legend.position = "bottom"
  )

p2 <- benchmark |>
  mutate(
    Endpoint = factor(
      Endpoint,
      levels = rev(endpoints$Endpoint)
    )
  ) |>
  ggplot(
    aes(
      RiskDifferencePP,
      Endpoint
    )
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_segment(
    aes(
      x = LowerPP,
      xend = UpperPP,
      yend = Endpoint
    ),
    colour = "#164E63",
    linewidth = 0.8
  ) +
  geom_point(
    colour = "#0D9488",
    size = 3
  ) +
  labs(
    title = "Randomised treatment effects",
    subtitle = "Negative values favour aspirin",
    x = "Absolute risk difference (percentage points)",
    y = NULL
  ) +
  theme_research()

p3 <- ggplot(
  prognosis,
  aes(
    AgeGroup,
    Consciousness,
    fill = Risk
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.1f%%\nn = %s",
        100 * Risk,
        Patients
      )
    ),
    size = 3.5
  ) +
  scale_fill_gradient(
    low = "#DCE8EF",
    high = "#D97706",
    limits = c(0, 1),
    labels = scales::label_percent()
  ) +
  labs(
    title = "Baseline prognosis",
    subtitle = "Observed risk across both treatment arms",
    x = "Patient age",
    y = NULL,
    fill = "Adverse outcome"
  ) +
  theme_research()

p4 <- ggplot(
  comparison,
  aes(
    RiskDifferencePP,
    Analysis
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  geom_segment(
    aes(
      x = LowerPP,
      xend = UpperPP,
      yend = Analysis
    ),
    colour = "#164E63",
    linewidth = 0.8
  ) +
  geom_point(
    colour = "#D97706",
    size = 3
  ) +
  labs(
    title = "Does the definition of treatment matter?",
    subtitle = "Randomised versus recorded aspirin use",
    x = "Absolute risk difference (percentage points)",
    y = NULL
  ) +
  theme_research()

figure <- (
  p1 / p2 / (p3 | p4)
) +
  plot_layout(
    heights = c(1, 1.3, 1.3)
  ) +
  plot_annotation(
    title = "International Stroke Trial",
    subtitle = "Clinical evidence and causal inference"
  )

print(figure)

# ----------------------------------------------------------
# 11. Export research outputs
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "06-stroke-benchmark.png"
  ),
  figure,
  width = 15,
  height = 14,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "06-stroke-benchmark.pdf"
  ),
  figure,
  width = 15,
  height = 14
)

exports <- list(
  "stroke-endpoints.csv" = endpoints,
  "stroke-benchmark.csv" = benchmark,
  "stroke-outcome-distribution.csv" =
    outcome_distribution,
  "stroke-prognosis.csv" = prognosis,
  "stroke-subgroups.csv" = subgroup_results,
  "stroke-treatment-comparison.csv" = comparison
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    file.path(output_dir, filename),
    row.names = FALSE
  )
}

dir.create(
  "data/processed/stroke",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  stroke,
  "data/processed/stroke/clinical-analysis.rds"
)

cat("\nClinical benchmark analysis completed.\n")