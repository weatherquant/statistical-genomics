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
# 1. Research settings
# ----------------------------------------------------------

days_per_year <- 365.25

days_per_month <- days_per_year / 12

assessment_years <- c(1, 2, 3, 4, 5, 6, 7)

minimum_at_risk <- 10

treatment_labels <- c(
  "Obs" = "Observation",
  "Lev" = "Levamisole",
  "Lev+5FU" = "Combined treatment"
)

treatment_colours <- c(
  "Observation" = "#64748B",
  "Levamisole" = "#D97706",
  "Combined treatment" = "#0D9488"
)

# ----------------------------------------------------------
# 2. Prepare clinical trial data
# ----------------------------------------------------------

colon_data <- survival::colon

stopifnot(
  nrow(colon_data) == 1858,
  n_distinct(colon_data$id) == 929,
  all(colon_data$etype %in% c(1, 2)),
  all(colon_data$status %in% c(0, 1)),
  all(colon_data$time > 0),
  !anyDuplicated(
    colon_data[c("id", "etype")]
  )
)

patient_audit <- colon_data |>
  group_by(id) |>
  summarise(
    Records = n(),
    Treatments = n_distinct(rx),
    .groups = "drop"
  )

stopifnot(
  all(patient_audit$Records == 2),
  all(patient_audit$Treatments == 1)
)

# Overall survival: death from any cause.

death_data <- colon_data |>
  filter(etype == 2) |>
  transmute(
    Patient = id,
    
    Treatment = factor(
      unname(
        treatment_labels[as.character(rx)]
      ),
      
      levels = unname(treatment_labels)
    ),
    
    TimeDays = time,
    
    Event = status,
    
    Endpoint = "Overall survival"
  )

# Recurrence records, retained for constructing
# the composite recurrence-or-death endpoint.

recurrence_data <- colon_data |>
  filter(etype == 1) |>
  transmute(
    Patient = id,
    
    RecurrenceTime = time,
    
    RecurrenceEvent = status
  )

# Disease-free survival:
# first recorded recurrence or death.
#
# Follow-up ends when either component can
# no longer be reliably observed.

disease_free_data <- death_data |>
  left_join(
    recurrence_data,
    by = "Patient"
  ) |>
  mutate(
    FirstTime = pmin(
      TimeDays,
      RecurrenceTime
    ),
    
    FirstEvent = as.integer(
      (
        Event == 1 &
          TimeDays == FirstTime
      ) |
        (
          RecurrenceEvent == 1 &
            RecurrenceTime == FirstTime
        )
    )
  ) |>
  transmute(
    Patient,
    Treatment,
    
    TimeDays = FirstTime,
    
    Event = FirstEvent,
    
    Endpoint = "Disease-free survival"
  )

analysis_data <- bind_rows(
  death_data,
  disease_free_data
)

stopifnot(
  nrow(death_data) == 929,
  nrow(disease_free_data) == 929,
  sum(death_data$Event) == 452
)

# ----------------------------------------------------------
# 3. Clinical endpoint audit
# ----------------------------------------------------------

clinical_summary <- analysis_data |>
  group_by(Endpoint, Treatment) |>
  summarise(
    Patients = n(),
    
    Events = sum(Event),
    
    Censored = sum(Event == 0),
    
    MedianFollowUpDays = median(TimeDays),
    
    MaximumFollowUpDays = max(TimeDays),
    
    .groups = "drop"
  )

cat("\nClinical endpoint summary:\n")

print(
  as.data.frame(clinical_summary),
  row.names = FALSE
)

# Check whether death occurs before recorded
# recurrence follow-up ends.

endpoint_audit <- death_data |>
  left_join(
    recurrence_data,
    by = "Patient"
  ) |>
  summarise(
    DeathBeforeRecurrenceFollowUp = sum(
      Event == 1 &
        TimeDays < RecurrenceTime
    ),
    
    DeathAtRecurrenceFollowUp = sum(
      Event == 1 &
        TimeDays == RecurrenceTime
    ),
    
    RecordedRecurrenceBeforeDeathFollowUp = sum(
      RecurrenceEvent == 1 &
        RecurrenceTime < TimeDays
    )
  )

cat("\nEndpoint timing audit:\n")

print(endpoint_audit)

# ----------------------------------------------------------
# 4. Kaplan-Meier survival curves
# ----------------------------------------------------------

populations <- analysis_data |>
  group_by(Endpoint, Treatment) |>
  group_split()

curve_results <- list()

for (i in seq_along(populations)) {
  
  d <- populations[[i]]
  
  fit <- survfit(
    Surv(TimeDays, Event) ~ 1,
    data = d,
    conf.type = "log-log"
  )
  
  curve_results[[i]] <- tibble(
    Endpoint = first(d$Endpoint),
    
    Treatment = as.character(
      first(d$Treatment)
    ),
    
    TimeDays = c(0, fit$time),
    
    TimeYears =
      c(0, fit$time) / days_per_year,
    
    Survival = c(1, fit$surv),
    
    Lower = c(1, fit$lower),
    
    Upper = c(1, fit$upper),
    
    AtRisk = c(nrow(d), fit$n.risk),
    
    Events = c(0, fit$n.event),
    
    Censored = c(0, fit$n.censor)
  )
}

survival_curves <- bind_rows(
  curve_results
)

# ----------------------------------------------------------
# 5. Survival probabilities at fixed horizons
# ----------------------------------------------------------

landmark_results <- list()

for (i in seq_along(populations)) {
  
  d <- populations[[i]]
  
  fit <- survfit(
    Surv(TimeDays, Event) ~ 1,
    data = d,
    conf.type = "log-log"
  )
  
  horizons <- assessment_years *
    days_per_year
  
  s <- summary(
    fit,
    times = horizons,
    extend = TRUE
  )
  
  at_risk <- vapply(
    horizons,
    
    function(t) {
      sum(d$TimeDays >= t)
    },
    
    numeric(1)
  )
  
  supported <-
    horizons <= max(d$TimeDays) &
    at_risk >= minimum_at_risk
  
  landmark_results[[i]] <- tibble(
    Endpoint = first(d$Endpoint),
    
    Treatment = as.character(
      first(d$Treatment)
    ),
    
    Years = assessment_years,
    
    AtRisk = at_risk,
    
    Survival = ifelse(
      supported,
      s$surv,
      NA_real_
    ),
    
    Lower = ifelse(
      supported,
      s$lower,
      NA_real_
    ),
    
    Upper = ifelse(
      supported,
      s$upper,
      NA_real_
    ),
    
    SE = ifelse(
      supported,
      s$std.err,
      NA_real_
    ),
    
    Supported = supported
  )
}

survival_landmarks <- bind_rows(
  landmark_results
)

cat("\nFive-year survival estimates:\n")

print(
  survival_landmarks |>
    filter(Years == 5) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Cox proportional hazards models
# ----------------------------------------------------------

cox_results <- list()

ph_results <- list()

ph_curves <- list()

endpoints <- unique(
  analysis_data$Endpoint
)

for (i in seq_along(endpoints)) {
  
  endpoint <- endpoints[i]
  
  d <- analysis_data |>
    filter(Endpoint == endpoint)
  
  model <- coxph(
    Surv(TimeDays, Event) ~ Treatment,
    
    data = d,
    
    ties = "efron",
    
    x = TRUE
  )
  
  coefficients <- summary(model)$coefficients
  
  intervals <- confint(model)
  
  cox_results[[i]] <- tibble(
    Endpoint = endpoint,
    
    Comparison = rownames(coefficients),
    
    LogHazardRatio = coefficients[, "coef"],
    
    HazardRatio = exp(
      coefficients[, "coef"]
    ),
    
    Lower = exp(intervals[, 1]),
    
    Upper = exp(intervals[, 2]),
    
    PValue = coefficients[, "Pr(>|z|)"]
  )
  
  ph_test <- cox.zph(
    model,
    
    transform = "km",
    
    terms = FALSE
  )
  
  ph_results[[i]] <- tibble(
    Endpoint = endpoint,
    
    Term = rownames(ph_test$table),
    
    ChiSquare = ph_test$table[, "chisq"],
    
    DF = ph_test$table[, "df"],
    
    PValue = ph_test$table[, "p"]
  )
  
  ph_curves[[i]] <- as.data.frame(
    ph_test$y
  ) |>
    mutate(
      Endpoint = endpoint,
      
      TimeDays = ph_test$time,
      
      TimeYears =
        ph_test$time / days_per_year,
      
      TransformedTime = ph_test$x
    )
}

cox_summary <- bind_rows(cox_results)

ph_summary <- bind_rows(ph_results)

schoenfeld_residuals <- bind_rows(
  ph_curves
)

cat("\nCox treatment comparisons:\n")

print(
  as.data.frame(cox_summary),
  row.names = FALSE
)

cat("\nProportional hazards diagnostics:\n")

print(
  as.data.frame(ph_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Restricted mean survival time
# ----------------------------------------------------------

# Exact integration of the Kaplan-Meier
# step function.
#
# Variance uses the integrated Greenwood
# covariance structure.

calculate_rmst <- function(d, tau) {
  
  fit <- survfit(
    Surv(TimeDays, Event) ~ 1,
    data = d
  )
  
  at_risk <- sum(
    d$TimeDays >= tau
  )
  
  if (
    tau > max(d$TimeDays) ||
    at_risk < minimum_at_risk
  ) {
    
    return(
      tibble(
        RMSTDays = NA_real_,
        Variance = NA_real_,
        SE = NA_real_,
        Lower = NA_real_,
        Upper = NA_real_,
        AtRisk = at_risk,
        Supported = FALSE
      )
    )
  }
  
  integrate_survival <- function(
    lower,
    upper
  ) {
    
    if (upper <= lower) {
      return(0)
    }
    
    knots <- sort(
      unique(
        c(
          lower,
          
          fit$time[
            fit$time > lower &
              fit$time < upper
          ],
          
          upper
        )
      )
    )
    
    left_endpoints <- head(
      knots,
      -1
    )
    
    index <- findInterval(
      left_endpoints,
      fit$time
    )
    
    survival <- c(
      1,
      fit$surv
    )[index + 1]
    
    sum(
      diff(knots) * survival
    )
  }
  
  rmst <- integrate_survival(
    0,
    tau
  )
  
  event_index <- which(
    fit$n.event > 0 &
      fit$time < tau
  )
  
  remaining_areas <- vapply(
    fit$time[event_index],
    
    function(t) {
      
      integrate_survival(
        t,
        tau
      )
    },
    
    numeric(1)
  )
  
  risk <- fit$n.risk[event_index]
  
  deaths <- fit$n.event[event_index]
  
  stopifnot(
    all(risk > deaths)
  )
  
  greenwood_terms <-
    deaths / (risk * (risk - deaths))
  
  variance <- sum(
    remaining_areas^2 *
      greenwood_terms
  )
  
  se <- sqrt(variance)
  
  tibble(
    RMSTDays = rmst,
    
    Variance = variance,
    
    SE = se,
    
    Lower = max(
      0,
      rmst - 1.96 * se
    ),
    
    Upper = min(
      tau,
      rmst + 1.96 * se
    ),
    
    AtRisk = at_risk,
    
    Supported = TRUE
  )
}

# ----------------------------------------------------------
# 8. RMST estimates across assessment horizons
# ----------------------------------------------------------

rmst_results <- list()

counter <- 1

for (d in populations) {
  
  for (year in assessment_years) {
    
    tau <- year * days_per_year
    
    estimate <- calculate_rmst(
      d,
      tau
    )
    
    rmst_results[[counter]] <- estimate |>
      mutate(
        Endpoint = first(d$Endpoint),
        
        Treatment = as.character(
          first(d$Treatment)
        ),
        
        Years = year,
        
        RMSTMonths =
          RMSTDays / days_per_month
      )
    
    counter <- counter + 1
  }
}

rmst_summary <- bind_rows(
  rmst_results
)

cat("\nRestricted mean survival at five years:\n")

print(
  rmst_summary |>
    filter(Years == 5) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 9. Absolute treatment benefit
# ----------------------------------------------------------

reference_rmst <- rmst_summary |>
  filter(Treatment == "Observation") |>
  dplyr::select(
    Endpoint,
    Years,
    
    ReferenceRMST = RMSTDays,
    
    ReferenceVariance = Variance,
    
    ReferenceAtRisk = AtRisk
  )

rmst_benefit <- rmst_summary |>
  filter(Treatment != "Observation") |>
  left_join(
    reference_rmst,
    
    by = c("Endpoint", "Years")
  ) |>
  mutate(
    GainDays =
      RMSTDays - ReferenceRMST,
    
    GainMonths =
      GainDays / days_per_month,
    
    GainSE = sqrt(
      Variance + ReferenceVariance
    ),
    
    LowerGainDays =
      GainDays - 1.96 * GainSE,
    
    UpperGainDays =
      GainDays + 1.96 * GainSE,
    
    LowerGainMonths =
      LowerGainDays / days_per_month,
    
    UpperGainMonths =
      UpperGainDays / days_per_month,
    
    Z = GainDays / GainSE,
    
    PValue = 2 * pnorm(-abs(Z))
  )

cat("\nAdditional survival time from treatment:\n")

print(
  rmst_benefit |>
    dplyr::select(
      Endpoint,
      Treatment,
      Years,
      GainDays,
      GainMonths,
      LowerGainMonths,
      UpperGainMonths,
      PValue
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Absolute survival probability differences
# ----------------------------------------------------------

reference_survival <- survival_landmarks |>
  filter(Treatment == "Observation") |>
  dplyr::select(
    Endpoint,
    Years,
    
    ReferenceSurvival = Survival,
    
    ReferenceSE = SE
  )

absolute_benefit <- survival_landmarks |>
  filter(Treatment != "Observation") |>
  left_join(
    reference_survival,
    
    by = c("Endpoint", "Years")
  ) |>
  mutate(
    SurvivalGain =
      Survival - ReferenceSurvival,
    
    GainSE = sqrt(
      SE^2 + ReferenceSE^2
    ),
    
    GainPP = 100 * SurvivalGain,
    
    LowerGainPP = 100 * (
      SurvivalGain - 1.96 * GainSE
    ),
    
    UpperGainPP = 100 * (
      SurvivalGain + 1.96 * GainSE
    ),
    
    AdditionalSurvivorsPer1000 =
      1000 * SurvivalGain
  )

cat("\nFive-year absolute clinical benefit:\n")

print(
  absolute_benefit |>
    filter(Years == 5) |>
    dplyr::select(
      Endpoint,
      Treatment,
      Survival,
      ReferenceSurvival,
      GainPP,
      LowerGainPP,
      UpperGainPP,
      AdditionalSurvivorsPer1000
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 11. Continuous accumulated treatment benefit
# ----------------------------------------------------------

# Evaluate the exact area between survival
# curves at every observed time point.
#
# This avoids numerical integration error.

step_survival <- function(fit, times) {
  
  index <- findInterval(
    times,
    fit$time
  )
  
  c(1, fit$surv)[index + 1]
}

benefit_curves <- list()

counter <- 1

for (endpoint in endpoints) {
  
  d <- analysis_data |>
    filter(Endpoint == endpoint)
  
  reference <- d |>
    filter(Treatment == "Observation")
  
  reference_fit <- survfit(
    Surv(TimeDays, Event) ~ 1,
    data = reference
  )
  
  for (
    treatment in c(
      "Levamisole",
      "Combined treatment"
    )
  ) {
    
    treated <- d |>
      filter(Treatment == treatment)
    
    treated_fit <- survfit(
      Surv(TimeDays, Event) ~ 1,
      data = treated
    )
    
    maximum_time <- min(
      7 * days_per_year,
      
      sort(
        reference$TimeDays,
        decreasing = TRUE
      )[minimum_at_risk],
      
      sort(
        treated$TimeDays,
        decreasing = TRUE
      )[minimum_at_risk]
    )
    
    times <- sort(
      unique(
        c(
          0,
          
          reference_fit$time[
            reference_fit$time <
              maximum_time
          ],
          
          treated_fit$time[
            treated_fit$time <
              maximum_time
          ],
          
          maximum_time
        )
      )
    )
    
    s0 <- step_survival(
      reference_fit,
      times
    )
    
    s1 <- step_survival(
      treated_fit,
      times
    )
    
    difference <- s1 - s0
    
    accumulated_gain <- c(
      0,
      
      cumsum(
        diff(times) *
          head(difference, -1)
      )
    )
    
    benefit_curves[[counter]] <- tibble(
      Endpoint = endpoint,
      
      Treatment = treatment,
      
      TimeDays = times,
      
      TimeYears = times / days_per_year,
      
      ReferenceSurvival = s0,
      
      TreatmentSurvival = s1,
      
      SurvivalDifference = difference,
      
      SurvivalDifferencePP =
        100 * difference,
      
      AccumulatedGainDays =
        accumulated_gain,
      
      AccumulatedGainMonths =
        accumulated_gain / days_per_month
    )
    
    counter <- counter + 1
  }
}

benefit_curves <- bind_rows(
  benefit_curves
)

# ----------------------------------------------------------
# 12. Validate the mathematical relationship
# ----------------------------------------------------------

identity_check <- benefit_curves |>
  group_by(Endpoint, Treatment) |>
  arrange(TimeDays, .by_group = TRUE) |>
  mutate(
    IntervalDays =
      lead(TimeDays) - TimeDays,
    
    GainIncrement =
      lead(AccumulatedGainDays) -
      AccumulatedGainDays,
    
    ExpectedIncrement =
      SurvivalDifference *
      IntervalDays,
    
    IdentityError =
      GainIncrement - ExpectedIncrement
  ) |>
  summarise(
    MaximumAbsoluteError = max(
      abs(IdentityError),
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

cat("\nMathematical integration identity:\n")

print(
  as.data.frame(identity_check),
  row.names = FALSE
)

stopifnot(
  all(
    identity_check$MaximumAbsoluteError <
      1e-8
  )
)

# Independent comparison with directly
# integrated restricted mean survival.

integration_check <- rmst_benefit |>
  filter(is.finite(GainDays)) |>
  rowwise() |>
  mutate(
    CurveGain = {
      
      e <- Endpoint
      tr <- Treatment
      tau <- Years * days_per_year
      
      b <- benefit_curves |>
        filter(
          Endpoint == e,
          Treatment == tr
        )
      
      j <- findInterval(
        tau,
        b$TimeDays
      )
      
      b$AccumulatedGainDays[j] +
        (tau - b$TimeDays[j]) *
        b$SurvivalDifference[j]
    },
    
    Difference = CurveGain - GainDays
  ) |>
  ungroup()

cat("\nMaximum RMST integration discrepancy:\n")

print(
  max(
    abs(integration_check$Difference)
  )
)

stopifnot(
  all(
    abs(integration_check$Difference) <
      1e-8
  )
)

# ----------------------------------------------------------
# 13. Research graphics
# ----------------------------------------------------------

p1 <- ggplot(
  survival_curves |>
    filter(Endpoint == "Overall survival"),
  
  aes(
    TimeYears,
    Survival,
    colour = Treatment
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = treatment_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_cartesian(
    xlim = c(0, 7),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Overall survival",
    subtitle = "Probability of remaining alive",
    x = "Years since randomisation",
    y = "Survival probability",
    colour = NULL
  ) +
  theme_research()

p2 <- ggplot(
  survival_curves |>
    filter(
      Endpoint == "Disease-free survival"
    ),
  
  aes(
    TimeYears,
    Survival,
    colour = Treatment
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = treatment_colours
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_cartesian(
    xlim = c(0, 7),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Disease-free survival",
    subtitle = "Alive without recorded recurrence",
    x = "Years since randomisation",
    y = "Disease-free probability",
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  benefit_curves |>
    filter(Endpoint == "Overall survival"),
  
  aes(
    TimeYears,
    SurvivalDifferencePP,
    colour = Treatment
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = treatment_colours
  ) +
  labs(
    title = "Absolute survival advantage",
    subtitle = "Compared with observation alone",
    x = "Years since randomisation",
    y = "Survival difference (percentage points)",
    colour = NULL
  ) +
  theme_research()

p4 <- ggplot(
  benefit_curves |>
    filter(Endpoint == "Overall survival"),
  
  aes(
    TimeYears,
    AccumulatedGainMonths,
    colour = Treatment
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_line(linewidth = 1) +
  geom_errorbar(
    data = rmst_benefit |>
      filter(
        Endpoint == "Overall survival",
        Years %in% c(3, 5, 7),
        is.finite(GainMonths)
      ),
    
    aes(
      x = Years,
      y = GainMonths,
      ymin = LowerGainMonths,
      ymax = UpperGainMonths,
      colour = Treatment
    ),
    
    inherit.aes = FALSE,
    
    width = 0.12
  ) +
  scale_colour_manual(
    values = treatment_colours
  ) +
  labs(
    title = "Accumulated survival benefit",
    subtitle = "Additional average time alive",
    x = "Assessment horizon (years)",
    y = "Additional survival (months)",
    colour = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Measuring the benefit of clinical treatment",
    
    subtitle = paste(
      "Colon cancer randomised trial:",
      "929 patients"
    )
  )

figure <- figure &
  theme(
    legend.position = "bottom"
  )

print(figure)

# ----------------------------------------------------------
# 14. Export research results
# ----------------------------------------------------------

exports <- list(
  "colon-clinical-summary.csv" =
    clinical_summary,
  
  "colon-endpoint-audit.csv" =
    endpoint_audit,
  
  "colon-survival-curves.csv" =
    survival_curves,
  
  "colon-survival-landmarks.csv" =
    survival_landmarks,
  
  "colon-cox-summary.csv" =
    cox_summary,
  
  "colon-proportional-hazards.csv" =
    ph_summary,
  
  "colon-schoenfeld-residuals.csv" =
    schoenfeld_residuals,
  
  "colon-rmst-summary.csv" =
    rmst_summary,
  
  "colon-rmst-benefit.csv" =
    rmst_benefit,
  
  "colon-absolute-benefit.csv" =
    absolute_benefit,
  
  "colon-benefit-curves.csv" =
    benefit_curves,
  
  "colon-integration-validation.csv" =
    identity_check,
  
  "colon-rmst-validation.csv" =
    integration_check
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
    "04-treatment-benefit.png"
  ),
  
  figure,
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "04-treatment-benefit.pdf"
  ),
  
  figure,
  width = 15,
  height = 11
)

cat("\nClinical treatment benefit analysis completed.\n")