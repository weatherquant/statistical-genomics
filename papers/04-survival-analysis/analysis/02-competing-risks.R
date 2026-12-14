library(survival)
library(cmprsk)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

output_dir <- "outputs/survival"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Prepare clinical data
# ----------------------------------------------------------

pbc_data <- survival::pbc |>
  mutate(
    TimeDays = time,
    TimeYears = time / 365.25,
    
    Outcome = factor(
      status,
      levels = c(0, 1, 2),
      labels = c(
        "Censored",
        "Transplant",
        "Death"
      )
    ),
    
    Severity = case_when(
      stage %in% c(1, 2) ~ "Early stage",
      stage == 3 ~ "Stage 3",
      stage == 4 ~ "Stage 4",
      TRUE ~ NA_character_
    ),
    
    Severity = factor(
      Severity,
      levels = c(
        "Early stage",
        "Stage 3",
        "Stage 4"
      )
    )
  )

stopifnot(
  nrow(pbc_data) == 418,
  all(pbc_data$status %in% c(0, 1, 2)),
  all(pbc_data$TimeDays > 0)
)

# ----------------------------------------------------------
# 2. Clinical audit
# ----------------------------------------------------------

dataset_summary <- pbc_data |>
  summarise(
    Patients = n(),
    Deaths = sum(status == 2),
    Transplants = sum(status == 1),
    Censored = sum(status == 0),
    MeanAge = mean(age),
    MedianFollowUpDays = median(TimeDays),
    MaximumFollowUpDays = max(TimeDays),
    MissingStage = sum(is.na(stage))
  )

variable_audit <- tibble(
  Variable = names(pbc_data),
  Missing = sapply(
    pbc_data,
    function(x) sum(is.na(x))
  ),
  MissingPercentage =
    100 * Missing / nrow(pbc_data)
)

severity_summary <- pbc_data |>
  group_by(Severity) |>
  summarise(
    Patients = n(),
    Deaths = sum(status == 2),
    Transplants = sum(status == 1),
    Censored = sum(status == 0),
    MedianFollowUp = median(TimeDays),
    .groups = "drop"
  )

cat("\nClinical dataset summary:\n")
print(as.data.frame(dataset_summary))

cat("\nMissing data audit:\n")
print(as.data.frame(variable_audit))

cat("\nDisease severity summary:\n")
print(as.data.frame(severity_summary))

# ----------------------------------------------------------
# 3. Estimate competing risks
# ----------------------------------------------------------

calculate_curves <- function(d, label) {
  
  times <- sort(
    unique(c(0, d$TimeDays))
  )
  
  # Conventional Kaplan-Meier estimates:
  # competing events treated as censoring.
  
  km_death <- survfit(
    Surv(TimeDays, status == 2) ~ 1,
    data = d
  )
  
  km_transplant <- survfit(
    Surv(TimeDays, status == 1) ~ 1,
    data = d
  )
  
  km_event_free <- survfit(
    Surv(TimeDays, status != 0) ~ 1,
    data = d
  )
  
  # Nonparametric cumulative incidence.
  
  ci <- cmprsk::cuminc(
    ftime = d$TimeDays,
    fstatus = d$status,
    cencode = 0
  )
  
  step_value <- function(
    event_times,
    values,
    evaluation_times,
    initial
  ) {
    
    index <- findInterval(
      evaluation_times,
      event_times
    )
    
    c(initial, values)[index + 1]
  }
  
  death_curve <- ci[["1 2"]]
  transplant_curve <- ci[["1 1"]]
  
  stopifnot(
    !is.null(death_curve),
    !is.null(transplant_curve)
  )
  
  result <- tibble(
    Group = label,
    
    TimeDays = times,
    
    TimeYears = times / 365.25,
    
    DeathCIF = step_value(
      death_curve$time,
      death_curve$est,
      times,
      0
    ),
    
    TransplantCIF = step_value(
      transplant_curve$time,
      transplant_curve$est,
      times,
      0
    ),
    
    NaiveDeath = 1 - step_value(
      km_death$time,
      km_death$surv,
      times,
      1
    ),
    
    NaiveTransplant = 1 - step_value(
      km_transplant$time,
      km_transplant$surv,
      times,
      1
    ),
    
    EventFree = step_value(
      km_event_free$time,
      km_event_free$surv,
      times,
      1
    ),
    
    AtRisk = vapply(
      times,
      function(t) sum(d$TimeDays >= t),
      numeric(1)
    )
  ) |>
    mutate(
      DeathOverstatement =
        NaiveDeath - DeathCIF,
      
      TransplantOverstatement =
        NaiveTransplant - TransplantCIF,
      
      ProbabilitySum =
        DeathCIF + TransplantCIF + EventFree
    )
  
  result
}

populations <- list(
  "All patients" = pbc_data
)

for (g in levels(pbc_data$Severity)) {
  
  populations[[g]] <- pbc_data |>
    filter(Severity == g)
}

curves <- bind_rows(
  lapply(
    names(populations),
    function(g) {
      calculate_curves(populations[[g]], g)
    }
  )
)

# ----------------------------------------------------------
# 4. Verify mathematical consistency
# ----------------------------------------------------------

maximum_probability_error <- max(
  abs(curves$ProbabilitySum - 1)
)

stopifnot(
  maximum_probability_error < 1e-8,
  
  all(curves$DeathCIF >= -1e-10),
  
  all(curves$TransplantCIF >= -1e-10),
  
  all(curves$DeathOverstatement >= -1e-8),
  
  all(curves$TransplantOverstatement >= -1e-8)
)

cat("\nMaximum probability identity error:\n")
print(maximum_probability_error)

# ----------------------------------------------------------
# 5. Clinical landmark estimates
# ----------------------------------------------------------

landmark_years <- c(1, 3, 5, 7, 10)

landmark_results <- bind_rows(
  lapply(
    names(populations),
    
    function(g) {
      
      d <- populations[[g]]
      
      curve <- curves |>
        filter(Group == g) |>
        arrange(TimeDays)
      
      bind_rows(
        lapply(
          landmark_years,
          
          function(year) {
            
            t <- year * 365.25
            
            at_risk <- sum(d$TimeDays >= t)
            
            supported <-
              t <= max(d$TimeDays) &&
              at_risk >= 5
            
            if (!supported) {
              
              return(tibble(
                Group = g,
                Years = year,
                AtRisk = at_risk,
                DeathCIF = NA_real_,
                TransplantCIF = NA_real_,
                EventFree = NA_real_,
                NaiveDeath = NA_real_,
                NaiveTransplant = NA_real_,
                DeathOverstatementPP = NA_real_,
                TransplantOverstatementPP = NA_real_,
                RelativeDeathOverstatement = NA_real_,
                Supported = FALSE
              ))
            }
            
            index <- findInterval(
              t,
              curve$TimeDays
            )
            
            r <- curve[index, ]
            
            tibble(
              Group = g,
              
              Years = year,
              
              AtRisk = at_risk,
              
              DeathCIF = r$DeathCIF,
              
              TransplantCIF = r$TransplantCIF,
              
              EventFree = r$EventFree,
              
              NaiveDeath = r$NaiveDeath,
              
              NaiveTransplant = r$NaiveTransplant,
              
              DeathOverstatementPP =
                100 * r$DeathOverstatement,
              
              TransplantOverstatementPP =
                100 * r$TransplantOverstatement,
              
              RelativeDeathOverstatement =
                ifelse(
                  r$DeathCIF > 0,
                  r$DeathOverstatement /
                    r$DeathCIF,
                  NA_real_
                ),
              
              Supported = TRUE
            )
          }
        )
      )
    }
  )
)

cat("\nCompeting risk landmark estimates:\n")

print(
  as.data.frame(landmark_results),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Research graphics
# ----------------------------------------------------------

overall <- curves |>
  filter(Group == "All patients")

comparison <- overall |>
  dplyr::select(
    TimeYears,
    DeathCIF,
    NaiveDeath
  ) |>
  pivot_longer(
    -TimeYears,
    names_to = "Method",
    values_to = "Probability"
  ) |>
  mutate(
    Method = recode(
      Method,
      DeathCIF = "Competing risks",
      NaiveDeath = "1 minus Kaplan-Meier"
    )
  )

p1 <- ggplot(
  comparison,
  aes(
    TimeYears,
    Probability,
    colour = Method
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = c(
      "Competing risks" = "#0D9488",
      "1 minus Kaplan-Meier" = "#933B52"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Two different estimates of mortality",
    subtitle = "Death before liver transplantation",
    x = "Years since enrolment",
    y = "Estimated probability",
    colour = NULL
  ) +
  theme_research()

states <- overall |>
  dplyr::select(
    TimeYears,
    DeathCIF,
    TransplantCIF,
    EventFree
  ) |>
  pivot_longer(
    -TimeYears,
    names_to = "Outcome",
    values_to = "Probability"
  ) |>
  mutate(
    Outcome = recode(
      Outcome,
      DeathCIF = "Death before transplant",
      TransplantCIF = "Transplant",
      EventFree = "Alive without transplant"
    )
  )

p2 <- ggplot(
  states,
  aes(
    TimeYears,
    Probability,
    colour = Outcome
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = c(
      "Death before transplant" = "#933B52",
      "Transplant" = "#0D9488",
      "Alive without transplant" = "#164E63"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Three possible clinical states",
    x = "Years since enrolment",
    y = "Estimated probability",
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  curves |>
    filter(
      Group != "All patients",
      AtRisk >= 5
    ),
  
  aes(
    TimeYears,
    DeathCIF,
    colour = Group
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = c(
      "Early stage" = "#0D9488",
      "Stage 3" = "#164E63",
      "Stage 4" = "#933B52"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Disease severity and mortality",
    subtitle = "Accounting for transplantation",
    x = "Years since enrolment",
    y = "Probability of death before transplant",
    colour = NULL
  ) +
  theme_research()

p4 <- ggplot(
  landmark_results |>
    filter(Supported),
  
  aes(
    Years,
    DeathOverstatementPP,
    colour = Group
  )
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  labs(
    title = "Consequences of ignoring competing risks",
    x = "Evaluation horizon (years)",
    y = "Mortality overstatement (percentage points)",
    colour = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Competing clinical risks",
    subtitle = "Primary biliary cholangitis cohort"
  )

figure <- figure &
  theme(legend.position = "bottom")

print(figure)

# ----------------------------------------------------------
# 7. Export research results
# ----------------------------------------------------------

exports <- list(
  "pbc-dataset-summary.csv" =
    dataset_summary,
  
  "pbc-variable-audit.csv" =
    variable_audit,
  
  "pbc-severity-summary.csv" =
    severity_summary,
  
  "pbc-competing-risk-curves.csv" =
    curves,
  
  "pbc-competing-risk-landmarks.csv" =
    landmark_results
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
    "02-competing-risks.png"
  ),
  figure,
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "02-competing-risks.pdf"
  ),
  figure,
  width = 15,
  height = 11
)

cat("\nCompeting risks analysis completed.\n")