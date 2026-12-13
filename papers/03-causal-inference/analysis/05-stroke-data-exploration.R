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
# 1. Load the clinical dataset
# ----------------------------------------------------------

IST <- readRDS(
  "data/raw/stroke/IST-version-2.rds"
)

stopifnot(
  nrow(IST) == 19435,
  ncol(IST) == 112
)

cat("\nOriginal dataset dimensions:\n")
print(dim(IST))

# ----------------------------------------------------------
# 2. Preserve original row identifiers
# ----------------------------------------------------------

stroke <- IST |>
  mutate(
    PatientID = row_number(),
    .before = 1
  )

# Convert empty character strings to missing values.
# Preserve all other codes for inspection.

stroke <- stroke |>
  mutate(
    across(
      where(is.character),
      ~ na_if(trimws(.x), "")
    )
  )

# ----------------------------------------------------------
# 3. Select relevant clinical variables
# ----------------------------------------------------------

deficit_variables <- paste0(
  "RDEF",
  1:8
)

baseline_variables <- c(
  "AGE",
  "SEX",
  "RCONSC",
  "RSBP",
  "RDELAY",
  "RATRIAL",
  "RCT",
  "RVISINF",
  "RHEP24",
  "RASP3",
  deficit_variables,
  "STYPE",
  "COUNTRY",
  "HOSPNUM"
)

treatment_variables <- c(
  "RXASP",
  "RXHEP",
  "DASP14",
  "CMPLASP"
)

outcome_variables <- c(
  "DDEAD",
  "FDEAD",
  "FRECOVER",
  "FDENNIS",
  "DIED",
  "TD",
  "ID14",
  "SET14D",
  "OCCODE",
  "ISC14",
  "H14",
  "STRK14",
  "DRSISC",
  "DRSH",
  "DMAJNCH"
)

selected_variables <- unique(
  c(
    baseline_variables,
    treatment_variables,
    outcome_variables
  )
)

stopifnot(
  all(selected_variables %in% names(stroke))
)

clinical <- stroke |>
  dplyr::select(
    PatientID,
    all_of(selected_variables)
  )

# ----------------------------------------------------------
# 4. Audit variable completeness
# ----------------------------------------------------------

variable_audit <- bind_rows(
  lapply(
    selected_variables,
    function(v) {
      
      x <- clinical[[v]]
      
      tibble(
        Variable = v,
        Type = paste(class(x), collapse = ", "),
        Observations = length(x),
        Missing = sum(is.na(x)),
        MissingPercentage = 100 * mean(is.na(x)),
        UniqueValues = length(unique(x[!is.na(x)])),
        Examples = paste(
          head(unique(x[!is.na(x)]), 10),
          collapse = ", "
        )
      )
    }
  )
)

cat("\nClinical variable audit:\n")

print(
  as.data.frame(variable_audit),
  row.names = FALSE
)

# ----------------------------------------------------------
# 5. Inspect categorical coding
# ----------------------------------------------------------

categorical_variables <- c(
  "SEX",
  "RCONSC",
  "RATRIAL",
  "RCT",
  "RVISINF",
  "RHEP24",
  "RASP3",
  deficit_variables,
  "STYPE",
  treatment_variables,
  outcome_variables[
    !outcome_variables %in% "TD"
  ]
)

coding_audit <- bind_rows(
  lapply(
    categorical_variables,
    function(v) {
      
      x <- as.character(clinical[[v]])
      
      x[is.na(x)] <- "(Missing)"
      
      counts <- as.data.frame(
        table(x),
        stringsAsFactors = FALSE
      )
      
      tibble(
        Variable = v,
        Code = as.character(counts$x),
        Count = counts$Freq,
        Percentage =
          100 * counts$Freq / nrow(clinical)
      )
    }
  )
)

cat("\nClinical coding audit:\n")

print(
  as.data.frame(coding_audit),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Continuous variable diagnostics
# ----------------------------------------------------------

continuous_audit <- bind_rows(
  lapply(
    c("AGE", "RSBP", "RDELAY", "TD"),
    function(v) {
      
      x <- clinical[[v]]
      
      tibble(
        Variable = v,
        Minimum = min(x, na.rm = TRUE),
        P01 = quantile(x, 0.01, na.rm = TRUE),
        P25 = quantile(x, 0.25, na.rm = TRUE),
        Median = median(x, na.rm = TRUE),
        Mean = mean(x, na.rm = TRUE),
        P75 = quantile(x, 0.75, na.rm = TRUE),
        P99 = quantile(x, 0.99, na.rm = TRUE),
        Maximum = max(x, na.rm = TRUE)
      )
    }
  )
)

cat("\nContinuous variable audit:\n")

print(
  as.data.frame(continuous_audit),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Randomised treatment allocation
# ----------------------------------------------------------

stopifnot(
  all(clinical$RXASP %in% c("Y", "N"))
)

clinical <- clinical |>
  mutate(
    Aspirin = factor(
      RXASP,
      levels = c("N", "Y"),
      labels = c(
        "No aspirin",
        "Aspirin"
      )
    )
  )

allocation <- clinical |>
  count(Aspirin) |>
  mutate(
    Percentage = 100 * n / sum(n)
  )

cat("\nRandomised aspirin allocation:\n")

print(
  as.data.frame(allocation),
  row.names = FALSE
)

cat("\nAspirin and heparin allocation:\n")

print(
  table(
    clinical$RXASP,
    clinical$RXHEP,
    useNA = "always"
  )
)

cat("\nAllocated versus recorded aspirin use:\n")

print(
  table(
    clinical$RXASP,
    clinical$DASP14,
    useNA = "always"
  )
)

# ----------------------------------------------------------
# 8. Baseline patient characteristics
# ----------------------------------------------------------

patient_summary <- clinical |>
  group_by(Aspirin) |>
  summarise(
    Patients = n(),
    
    MeanAge = mean(
      AGE,
      na.rm = TRUE
    ),
    
    MedianAge = median(
      AGE,
      na.rm = TRUE
    ),
    
    FemalePercentage =
      100 * mean(
        SEX == "F",
        na.rm = TRUE
      ),
    
    MeanBloodPressure = mean(
      RSBP,
      na.rm = TRUE
    ),
    
    MedianDelay = median(
      RDELAY,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

cat("\nBaseline patient characteristics:\n")

print(
  as.data.frame(patient_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 9. Neurological deficit count
# ----------------------------------------------------------

deficits <- as.matrix(
  clinical[, deficit_variables]
)

valid_deficits <- rowSums(
  matrix(
    deficits %in% c("Y", "N"),
    nrow = nrow(deficits)
  )
) == length(deficit_variables)

clinical$DeficitCount <- ifelse(
  valid_deficits,
  rowSums(deficits == "Y", na.rm = TRUE),
  NA_real_
)

deficit_summary <- clinical |>
  count(
    Aspirin,
    DeficitCount
  ) |>
  group_by(Aspirin) |>
  mutate(
    Percentage = 100 * n / sum(n)
  ) |>
  ungroup()

cat("\nRecorded neurological deficits:\n")

print(
  as.data.frame(deficit_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Research graphics
# ----------------------------------------------------------

treatment_colours <- c(
  "Aspirin" = "#0D9488",
  "No aspirin" = "#64748B"
)

p1 <- ggplot(
  clinical,
  aes(
    AGE,
    colour = Aspirin,
    fill = Aspirin
  )
) +
  geom_density(
    alpha = 0.15,
    na.rm = TRUE
  ) +
  scale_colour_manual(
    values = treatment_colours
  ) +
  scale_fill_manual(
    values = treatment_colours
  ) +
  labs(
    title = "Patient age",
    x = "Age in years",
    y = "Density",
    colour = NULL,
    fill = NULL
  ) +
  theme_research()

p2 <- ggplot(
  clinical,
  aes(
    RSBP,
    colour = Aspirin,
    fill = Aspirin
  )
) +
  geom_density(
    alpha = 0.15,
    na.rm = TRUE
  ) +
  scale_colour_manual(
    values = treatment_colours
  ) +
  scale_fill_manual(
    values = treatment_colours
  ) +
  labs(
    title = "Blood pressure at enrolment",
    x = "Systolic blood pressure (mmHg)",
    y = "Density",
    colour = NULL,
    fill = NULL
  ) +
  theme_research()

p3 <- deficit_summary |>
  filter(!is.na(DeficitCount)) |>
  ggplot(
    aes(
      factor(DeficitCount),
      Percentage,
      fill = Aspirin
    )
  ) +
  geom_col(
    position = "dodge"
  ) +
  scale_fill_manual(
    values = treatment_colours
  ) +
  labs(
    title = "Recorded neurological deficits",
    x = "Number of positive deficit indicators",
    y = "Patients (%)",
    fill = NULL
  ) +
  theme_research()

p4 <- clinical |>
  mutate(
    ConsciousnessCode = ifelse(
      is.na(RCONSC),
      "Missing",
      RCONSC
    )
  ) |>
  count(
    Aspirin,
    ConsciousnessCode
  ) |>
  group_by(Aspirin) |>
  mutate(
    Percentage = 100 * n / sum(n)
  ) |>
  ungroup() |>
  ggplot(
    aes(
      ConsciousnessCode,
      Percentage,
      fill = Aspirin
    )
  ) +
  geom_col(
    position = "dodge"
  ) +
  scale_fill_manual(
    values = treatment_colours
  ) +
  labs(
    title = "Consciousness at enrolment",
    x = "Recorded consciousness code",
    y = "Patients (%)",
    fill = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_layout(
    guides = "collect"
  ) +
  plot_annotation(
    title = "International Stroke Trial",
    subtitle = paste(
      format(
        nrow(clinical),
        big.mark = ","
      ),
      "randomised patients"
    )
  )

figure <- figure &
  theme(
    legend.position = "bottom"
  )

print(figure)

# ----------------------------------------------------------
# 11. Save research outputs
# ----------------------------------------------------------

ggsave(
  file.path(
    output_dir,
    "05-stroke-data-exploration.png"
  ),
  figure,
  width = 14,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "05-stroke-data-exploration.pdf"
  ),
  figure,
  width = 14,
  height = 10
)

exports <- list(
  "stroke-variable-audit.csv" =
    variable_audit,
  
  "stroke-coding-audit.csv" =
    coding_audit,
  
  "stroke-continuous-audit.csv" =
    continuous_audit,
  
  "stroke-allocation.csv" =
    allocation,
  
  "stroke-patient-summary.csv" =
    patient_summary,
  
  "stroke-deficit-summary.csv" =
    deficit_summary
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
  clinical,
  "data/processed/stroke/clinical-audit.rds"
)

cat("\nStroke data exploration completed.\n")