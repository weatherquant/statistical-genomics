library(survival)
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

lung_data <- survival::lung |>
  mutate(
    Patient = row_number(),
    
    TimeDays = time,
    
    TimeYears = time / 365.25,
    
    Event = as.integer(status == 2),
    
    Sex = factor(
      sex,
      levels = c(1, 2),
      labels = c("Male", "Female")
    ),
    
    FunctionalHealth = case_when(
      ph.ecog == 0 ~ "Fully active",
      ph.ecog == 1 ~ "Restricted activity",
      ph.ecog >= 2 ~ "Substantial impairment",
      TRUE ~ NA_character_
    ),
    
    FunctionalHealth = factor(
      FunctionalHealth,
      levels = c(
        "Fully active",
        "Restricted activity",
        "Substantial impairment"
      )
    )
  )

stopifnot(
  nrow(lung_data) == 228,
  all(lung_data$TimeDays > 0),
  all(lung_data$Event %in% c(0, 1))
)

# ----------------------------------------------------------
# 2. Clinical data audit
# ----------------------------------------------------------

dataset_summary <- tibble(
  Patients = nrow(lung_data),
  
  Deaths = sum(lung_data$Event),
  
  Censored = sum(lung_data$Event == 0),
  
  MeanAge = mean(lung_data$age),
  
  MedianAge = median(lung_data$age),
  
  MinimumFollowUp = min(lung_data$TimeDays),
  
  MaximumFollowUp = max(lung_data$TimeDays),
  
  MissingFunctionalHealth =
    sum(is.na(lung_data$FunctionalHealth))
)

variable_audit <- tibble(
  Variable = names(lung_data),
  
  Missing = sapply(
    lung_data,
    function(x) sum(is.na(x))
  ),
  
  MissingPercentage =
    100 * Missing / nrow(lung_data)
)

clinical_summary <- lung_data |>
  group_by(FunctionalHealth) |>
  summarise(
    Patients = n(),
    
    Deaths = sum(Event),
    
    Censored = sum(Event == 0),
    
    MeanAge = mean(age),
    
    MedianFollowUp = median(TimeDays),
    
    .groups = "drop"
  )

cat("\nClinical dataset summary:\n")
print(as.data.frame(dataset_summary))

cat("\nMissing data audit:\n")
print(as.data.frame(variable_audit))

cat("\nFunctional health groups:\n")
print(as.data.frame(clinical_summary))

# ----------------------------------------------------------
# 3. Kaplan-Meier survival estimates
# ----------------------------------------------------------

km_all <- survfit(
  Surv(TimeDays, Event) ~ 1,
  data = lung_data,
  conf.type = "log-log"
)

km_health <- survfit(
  Surv(TimeDays, Event) ~ FunctionalHealth,
  
  data = lung_data |>
    filter(!is.na(FunctionalHealth)),
  
  conf.type = "log-log"
)

km_sex <- survfit(
  Surv(TimeDays, Event) ~ Sex,
  data = lung_data,
  conf.type = "log-log"
)

cat("\nOverall Kaplan-Meier estimate:\n")
print(km_all)

cat("\nSurvival by functional health:\n")
print(km_health)

cat("\nSurvival by sex:\n")
print(km_sex)

# ----------------------------------------------------------
# 4. Construct survival curve datasets
# ----------------------------------------------------------

extract_curve <- function(fit, label = "All patients") {
  
  s <- summary(
    fit,
    censored = TRUE
  )
  
  groups <- if (is.null(s$strata)) {
    
    rep(label, length(s$time))
    
  } else {
    
    sub(
      "^[^=]+=",
      "",
      as.character(s$strata)
    )
  }
  
  result <- tibble(
    Group = groups,
    
    TimeDays = s$time,
    
    TimeYears = s$time / 365.25,
    
    Survival = s$surv,
    
    Lower = s$lower,
    
    Upper = s$upper,
    
    AtRisk = s$n.risk,
    
    Events = s$n.event,
    
    Censored = s$n.censor
  )
  
  initial <- result |>
    group_by(Group) |>
    summarise(
      TimeDays = 0,
      TimeYears = 0,
      Survival = 1,
      Lower = 1,
      Upper = 1,
      AtRisk = first(AtRisk),
      Events = 0,
      Censored = 0,
      .groups = "drop"
    )
  
  bind_rows(initial, result) |>
    arrange(Group, TimeDays)
}

curve_all <- extract_curve(km_all)

curve_health <- extract_curve(km_health)

curve_sex <- extract_curve(km_sex)

# ----------------------------------------------------------
# 5. Define clinical analysis populations
# ----------------------------------------------------------

populations <- list(
  "All patients" = lung_data
)

health_levels <- levels(
  lung_data$FunctionalHealth
)

for (g in health_levels) {
  
  populations[[g]] <- lung_data |>
    filter(FunctionalHealth == g)
}

# ----------------------------------------------------------
# 6. Survival probabilities at clinical landmarks
# ----------------------------------------------------------

landmarks <- c(
  90, 180, 365, 730
)

landmark_results <- lapply(
  names(populations),
  
  function(g) {
    
    d <- populations[[g]]
    
    fit <- survfit(
      Surv(TimeDays, Event) ~ 1,
      data = d,
      conf.type = "log-log"
    )
    
    bind_rows(
      lapply(
        landmarks,
        
        function(t) {
          
          if (t > max(d$TimeDays)) {
            
            return(tibble(
              Group = g,
              TimeDays = t,
              Survival = NA_real_,
              Lower = NA_real_,
              Upper = NA_real_,
              AtRisk = 0L
            ))
          }
          
          s <- summary(
            fit,
            times = t
          )
          
          tibble(
            Group = g,
            TimeDays = t,
            Survival = s$surv,
            Lower = s$lower,
            Upper = s$upper,
            AtRisk = s$n.risk
          )
        }
      )
    )
  }
) |>
  bind_rows()

cat("\nSurvival at clinical landmarks:\n")

print(
  as.data.frame(landmark_results),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Conditional survival
# ----------------------------------------------------------

# Estimate the probability of surviving a further
# 180 days, given survival to a clinical landmark.

conditional_landmarks <- seq(
  0, 730, by = 30
)

additional_days <- 180

conditional_results <- lapply(
  names(populations),
  
  function(g) {
    
    d <- populations[[g]]
    
    fit <- survfit(
      Surv(TimeDays, Event) ~ 1,
      data = d
    )
    
    bind_rows(
      lapply(
        conditional_landmarks,
        
        function(t) {
          
          future <- t + additional_days
          
          at_risk_now <- sum(
            d$TimeDays >= t
          )
          
          at_risk_future <- sum(
            d$TimeDays >= future
          )
          
          supported <-
            future <= max(d$TimeDays) &&
            at_risk_now >= 10 &&
            at_risk_future >= 5
          
          probability <- NA_real_
          
          if (supported) {
            
            s_now <- summary(
              fit,
              times = t
            )$surv
            
            s_future <- summary(
              fit,
              times = future
            )$surv
            
            if (s_now > 0) {
              
              probability <-
                s_future / s_now
            }
          }
          
          tibble(
            Group = g,
            
            DaysAlreadySurvived = t,
            
            AdditionalDays = additional_days,
            
            ConditionalSurvival = probability,
            
            AtRiskNow = at_risk_now,
            
            AtRiskFuture = at_risk_future,
            
            Supported = supported
          )
        }
      )
    )
  }
) |>
  bind_rows()

cat("\nSelected conditional survival estimates:\n")

print(
  conditional_results |>
    filter(
      DaysAlreadySurvived %in%
        c(0, 180, 360, 540)
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 8. Restricted mean survival time
# ----------------------------------------------------------

# Integrate the Kaplan-Meier step function
# up to a specified clinical horizon.

calculate_rmst <- function(fit, tau) {
  
  event_times <- fit$time[
    fit$time < tau
  ]
  
  survival_values <- fit$surv[
    fit$time < tau
  ]
  
  boundaries <- c(
    0, event_times, tau
  )
  
  heights <- c(
    1, survival_values
  )
  
  sum(
    diff(boundaries) * heights
  )
}

rmst_horizons <- c(
  180, 365, 730
)

rmst_results <- lapply(
  names(populations),
  
  function(g) {
    
    d <- populations[[g]]
    
    fit <- survfit(
      Surv(TimeDays, Event) ~ 1,
      data = d
    )
    
    bind_rows(
      lapply(
        rmst_horizons,
        
        function(tau) {
          
          supported <-
            tau <= max(d$TimeDays) &&
            sum(d$TimeDays >= tau) >= 5
          
          rmst <- if (supported) {
            
            calculate_rmst(fit, tau)
            
          } else {
            
            NA_real_
          }
          
          tibble(
            Group = g,
            
            HorizonDays = tau,
            
            RMSTDays = rmst,
            
            RMSTMonths =
              rmst / (365.25 / 12),
            
            ProportionOfHorizon =
              rmst / tau,
            
            AtRiskAtHorizon =
              sum(d$TimeDays >= tau),
            
            Supported = supported
          )
        }
      )
    )
  }
) |>
  bind_rows()

cat("\nRestricted mean survival time:\n")

print(
  as.data.frame(rmst_results),
  row.names = FALSE
)

# ----------------------------------------------------------
# 9. Mathematical consistency checks
# ----------------------------------------------------------

stopifnot(
  all(
    curve_all$Survival >= 0 &
      curve_all$Survival <= 1
  ),
  
  all(
    diff(curve_all$Survival) <= 1e-10
  ),
  
  all(
    conditional_results$ConditionalSurvival >= 0 &
      conditional_results$ConditionalSurvival <= 1,
    
    na.rm = TRUE
  ),
  
  all(
    rmst_results$RMSTDays <=
      rmst_results$HorizonDays,
    
    na.rm = TRUE
  )
)

# ----------------------------------------------------------
# 10. Research graphics
# ----------------------------------------------------------

health_colours <- c(
  "Fully active" = "#0D9488",
  "Restricted activity" = "#164E63",
  "Substantial impairment" = "#933B52"
)

p1 <- ggplot(
  curve_all,
  aes(TimeDays, Survival)
) +
  geom_ribbon(
    aes(ymin = Lower, ymax = Upper),
    fill = "#DCE8EF",
    alpha = 0.6
  ) +
  geom_step(
    colour = "#164E63",
    linewidth = 1
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Survival following study enrolment",
    subtitle = "Kaplan-Meier estimate with 95% confidence interval",
    x = "Days since enrolment",
    y = "Probability of survival"
  ) +
  theme_research()

p2 <- ggplot(
  curve_health,
  aes(
    TimeDays,
    Survival,
    colour = Group
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = health_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "Functional health and survival",
    x = "Days since enrolment",
    y = "Probability of survival",
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  conditional_results |>
    filter(
      Group == "All patients",
      Supported
    ),
  
  aes(
    DaysAlreadySurvived,
    ConditionalSurvival
  )
) +
  geom_line(
    colour = "#0D9488",
    linewidth = 1
  ) +
  geom_point(
    colour = "#0D9488",
    size = 2
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  labs(
    title = "How does prognosis change over time?",
    subtitle = "Probability of surviving another 180 days",
    x = "Days already survived",
    y = "Conditional survival"
  ) +
  theme_research()

p4 <- ggplot(
  rmst_results |>
    filter(
      Group != "All patients",
      Supported
    ),
  
  aes(
    factor(HorizonDays),
    RMSTDays,
    fill = Group
  )
) +
  geom_col(
    position = "dodge",
    width = 0.7
  ) +
  scale_fill_manual(
    values = health_colours
  ) +
  labs(
    title = "Expected time alive",
    subtitle = "Restricted mean survival within each horizon",
    x = "Evaluation horizon (days)",
    y = "Expected days alive",
    fill = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "The mathematics of clinical survival",
    subtitle = "Advanced lung cancer cohort"
  )

figure <- figure &
  theme(legend.position = "bottom")

print(figure)

# ----------------------------------------------------------
# 11. Export research outputs
# ----------------------------------------------------------

exports <- list(
  "lung-dataset-summary.csv" =
    dataset_summary,
  
  "lung-variable-audit.csv" =
    variable_audit,
  
  "lung-clinical-summary.csv" =
    clinical_summary,
  
  "lung-survival-overall.csv" =
    curve_all,
  
  "lung-survival-health.csv" =
    curve_health,
  
  "lung-survival-sex.csv" =
    curve_sex,
  
  "lung-survival-landmarks.csv" =
    landmark_results,
  
  "lung-conditional-survival.csv" =
    conditional_results,
  
  "lung-restricted-mean-survival.csv" =
    rmst_results
)

for (filename in names(exports)) {
  
  write.csv(
    exports[[filename]],
    
    file.path(
      output_dir,
      filename
    ),
    
    row.names = FALSE
  )
}

ggsave(
  file.path(
    output_dir,
    "01-lung-survival.png"
  ),
  
  figure,
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "01-lung-survival.pdf"
  ),
  
  figure,
  width = 15,
  height = 11
)

cat("\nLung cancer survival analysis completed.\n")