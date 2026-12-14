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

landmarks <- c(14, 30, 60, 90)

prediction_horizons <- c(30, 90, 180, 365)

minimum_at_risk <- 5

# ----------------------------------------------------------
# 2. Prepare time-dependent clinical records
# ----------------------------------------------------------

heart_data <- survival::heart |>
  arrange(id, start, stop) |>
  mutate(
    Transplanted = as.integer(
      as.character(transplant) == "1"
    ),
    
    PersonDays = stop - start
  )

stopifnot(
  nrow(heart_data) == 172,
  
  n_distinct(heart_data$id) == 103,
  
  sum(heart_data$event) == 75,
  
  all(heart_data$PersonDays > 0),
  
  !anyNA(heart_data)
)

# Validate each patient's observation history.

interval_audit <- heart_data |>
  group_by(id) |>
  summarise(
    StartsAtZero = first(start) == 0,
    
    ContinuousIntervals = all(
      head(stop, -1) ==
        tail(start, -1)
    ),
    
    TreatmentNeverReversed = all(
      diff(Transplanted) >= 0
    ),
    
    NoPrematureDeath = all(
      head(event, -1) == 0
    ),
    
    Deaths = sum(event),
    
    .groups = "drop"
  )

stopifnot(
  all(interval_audit$StartsAtZero),
  
  all(interval_audit$ContinuousIntervals),
  
  all(interval_audit$TreatmentNeverReversed),
  
  all(interval_audit$NoPrematureDeath),
  
  all(interval_audit$Deaths <= 1)
)

# ----------------------------------------------------------
# 3. Construct patient-level clinical records
# ----------------------------------------------------------

patient_data <- heart_data |>
  group_by(id) |>
  summarise(
    FollowUp = max(stop),
    
    Death = sum(event),
    
    EverTransplanted = max(Transplanted),
    
    TransplantDay = if (
      any(Transplanted == 1)
    ) {
      
      min(start[Transplanted == 1])
      
    } else {
      
      Inf
    },
    
    Age = first(age),
    
    EntryYear = first(year),
    
    PriorSurgery = first(surgery),
    
    .groups = "drop"
  )

heart_data <- heart_data |>
  left_join(
    patient_data |>
      dplyr::select(
        id,
        EverTransplanted,
        TransplantDay
      ),
    
    by = "id"
  )

stopifnot(
  sum(patient_data$EverTransplanted) == 69,
  
  sum(patient_data$Death) == 75
)

# ----------------------------------------------------------
# 4. Quantify immortal person-time
# ----------------------------------------------------------

immortal_time <- heart_data |>
  filter(
    EverTransplanted == 1,
    Transplanted == 0
  )

misclassified_days <- sum(
  immortal_time$PersonDays
)

correct_waiting_days <- sum(
  heart_data$PersonDays[
    heart_data$Transplanted == 0
  ]
)

correct_transplant_days <- sum(
  heart_data$PersonDays[
    heart_data$Transplanted == 1
  ]
)

stopifnot(
  sum(immortal_time$event) == 0,
  
  isTRUE(
    all.equal(
      misclassified_days,
      
      sum(
        patient_data$TransplantDay[
          patient_data$EverTransplanted == 1
        ]
      )
    )
  )
)

time_audit <- tibble(
  Patients = nrow(patient_data),
  
  TransplantRecipients =
    sum(patient_data$EverTransplanted),
  
  TotalPersonDays =
    sum(heart_data$PersonDays),
  
  MisclassifiedDays =
    misclassified_days,
  
  CorrectWaitingDays =
    correct_waiting_days,
  
  CorrectTransplantDays =
    correct_transplant_days,
  
  MisclassifiedWaitingPercentage =
    100 * misclassified_days /
    correct_waiting_days,
  
  MisclassifiedTreatedPercentage =
    100 * misclassified_days /
    (
      correct_transplant_days +
        misclassified_days
    )
)

cat("\nImmortal person-time audit:\n")

print(
  as.data.frame(time_audit),
  row.names = FALSE
)

# ----------------------------------------------------------
# 5. Compare crude mortality rates
# ----------------------------------------------------------

naive_rates <- heart_data |>
  group_by(
    Exposure = EverTransplanted
  ) |>
  summarise(
    PersonDays = sum(PersonDays),
    
    Deaths = sum(event),
    
    .groups = "drop"
  ) |>
  mutate(
    Method = "Retrospective classification"
  )

correct_rates <- heart_data |>
  group_by(
    Exposure = Transplanted
  ) |>
  summarise(
    PersonDays = sum(PersonDays),
    
    Deaths = sum(event),
    
    .groups = "drop"
  ) |>
  mutate(
    Method = "Time-dependent classification"
  )

mortality_rates <- bind_rows(
  naive_rates,
  correct_rates
) |>
  mutate(
    PersonYears =
      PersonDays / days_per_year,
    
    MortalityRate =
      Deaths / PersonYears,
    
    DeathsPer100PersonYears =
      100 * MortalityRate,
    
    Treatment = ifelse(
      Exposure == 1,
      
      "Transplanted",
      
      "Not transplanted"
    )
  )

rate_ratios <- mortality_rates |>
  group_by(Method) |>
  summarise(
    UntreatedRate =
      MortalityRate[Exposure == 0],
    
    TreatedRate =
      MortalityRate[Exposure == 1],
    
    RateRatio =
      TreatedRate / UntreatedRate,
    
    RelativeRateReduction =
      100 * (1 - RateRatio),
    
    .groups = "drop"
  )

cat("\nMortality rates:\n")

print(
  as.data.frame(mortality_rates),
  row.names = FALSE
)

cat("\nCrude mortality rate ratios:\n")

print(
  as.data.frame(rate_ratios),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Naive Kaplan-Meier survival curves
# ----------------------------------------------------------

naive_curves <- bind_rows(
  lapply(
    c(0, 1),
    
    function(z) {
      
      d <- patient_data |>
        filter(EverTransplanted == z)
      
      fit <- survfit(
        Surv(FollowUp, Death) ~ 1,
        
        data = d,
        
        conf.type = "log-log"
      )
      
      tibble(
        Treatment = ifelse(
          z == 1,
          
          "Eventually transplanted",
          
          "Never transplanted"
        ),
        
        TimeDays = c(0, fit$time),
        
        Survival = c(1, fit$surv),
        
        Lower = c(1, fit$lower),
        
        Upper = c(1, fit$upper),
        
        AtRisk = c(nrow(d), fit$n.risk)
      )
    }
  )
)

# ----------------------------------------------------------
# 7. Fit four Cox regression models
# ----------------------------------------------------------

# Incorrect fixed treatment classification.

naive_unadjusted <- coxph(
  Surv(FollowUp, Death) ~
    EverTransplanted,
  
  data = patient_data,
  
  ties = "efron",
  
  x = TRUE
)

naive_adjusted <- coxph(
  Surv(FollowUp, Death) ~
    EverTransplanted +
    Age +
    EntryYear +
    PriorSurgery,
  
  data = patient_data,
  
  ties = "efron",
  
  x = TRUE
)

# Correct time-dependent exposure classification.
#
# Cluster-robust uncertainty accounts for
# multiple observation intervals per patient.

correct_unadjusted <- coxph(
  Surv(start, stop, event) ~
    Transplanted,
  
  data = heart_data,
  
  cluster = id,
  
  ties = "efron",
  
  x = TRUE
)

correct_adjusted <- coxph(
  Surv(start, stop, event) ~
    Transplanted +
    age +
    year +
    surgery,
  
  data = heart_data,
  
  cluster = id,
  
  ties = "efron",
  
  x = TRUE
)

models <- list(
  "Naive unadjusted" =
    naive_unadjusted,
  
  "Naive adjusted" =
    naive_adjusted,
  
  "Time-dependent unadjusted" =
    correct_unadjusted,
  
  "Time-dependent adjusted" =
    correct_adjusted
)

# ----------------------------------------------------------
# 8. Extract treatment hazard ratios
# ----------------------------------------------------------

extract_treatment <- function(
    model,
    label,
    term
) {
  
  s <- summary(model)
  
  coefficient <- s$coefficients[
    term,
    ,
    drop = FALSE
  ]
  
  interval <- s$conf.int[
    term,
    ,
    drop = FALSE
  ]
  
  tibble(
    Model = label,
    
    LogHazardRatio =
      unname(coefficient[1, "coef"]),
    
    HazardRatio =
      unname(interval[1, "exp(coef)"]),
    
    Lower =
      unname(interval[1, "lower .95"]),
    
    Upper =
      unname(interval[1, "upper .95"]),
    
    PValue =
      unname(
        coefficient[1, "Pr(>|z|)"]
      )
  )
}

cox_summary <- bind_rows(
  lapply(
    names(models),
    
    function(label) {
      
      term <- if (
        grepl("^Naive", label)
      ) {
        
        "EverTransplanted"
        
      } else {
        
        "Transplanted"
      }
      
      extract_treatment(
        models[[label]],
        label,
        term
      )
    }
  )
)

cat("\nCox treatment hazard ratios:\n")

print(
  as.data.frame(cox_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 9. Proportional hazards diagnostics
# ----------------------------------------------------------

ph_summary <- bind_rows(
  lapply(
    names(models),
    
    function(label) {
      
      test <- cox.zph(
        models[[label]],
        
        transform = "km"
      )
      
      tibble(
        Model = label,
        
        Term = rownames(test$table),
        
        ChiSquare = test$table[, "chisq"],
        
        DF = test$table[, "df"],
        
        PValue = test$table[, "p"]
      )
    }
  )
)

cat("\nProportional hazards diagnostics:\n")

print(
  as.data.frame(ph_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 10. Examine actual risk sets at death times
# ----------------------------------------------------------

death_times <- sort(
  unique(
    heart_data$stop[
      heart_data$event == 1
    ]
  )
)

risk_sets <- bind_rows(
  lapply(
    death_times,
    
    function(t) {
      
      # Counting-process convention: (start, stop]
      
      risk <- heart_data |>
        filter(
          start < t,
          stop >= t
        )
      
      deaths <- risk |>
        filter(
          stop == t,
          event == 1
        )
      
      stopifnot(
        !anyDuplicated(risk$id)
      )
      
      tibble(
        TimeDays = t,
        
        AtRisk = nrow(risk),
        
        Deaths = nrow(deaths),
        
        CorrectTreatedAtRisk =
          sum(risk$Transplanted == 1),
        
        NaiveTreatedAtRisk =
          sum(risk$EverTransplanted == 1),
        
        CorrectUntreatedAtRisk =
          sum(risk$Transplanted == 0),
        
        NaiveUntreatedAtRisk =
          sum(risk$EverTransplanted == 0),
        
        MisclassifiedAtRisk =
          sum(
            risk$EverTransplanted == 1 &
              risk$Transplanted == 0
          ),
        
        TreatedDeaths =
          sum(deaths$Transplanted == 1),
        
        NaiveTreatedDeaths =
          sum(deaths$EverTransplanted == 1)
      )
    }
  )
) |>
  mutate(
    MisclassifiedPercentage =
      100 * MisclassifiedAtRisk / AtRisk
  )

stopifnot(
  sum(risk_sets$Deaths) == 75,
  
  all(
    risk_sets$NaiveTreatedAtRisk -
      risk_sets$CorrectTreatedAtRisk ==
      risk_sets$MisclassifiedAtRisk
  ),
  
  all(
    risk_sets$TreatedDeaths ==
      risk_sets$NaiveTreatedDeaths
  )
)

risk_set_summary <- risk_sets |>
  summarise(
    DistinctDeathTimes = n(),
    
    DeathTimesWithMisclassification =
      sum(MisclassifiedAtRisk > 0),
    
    DeathsAtAffectedTimes =
      sum(
        Deaths[
          MisclassifiedAtRisk > 0
        ]
      ),
    
    MaximumMisclassifiedPatients =
      max(MisclassifiedAtRisk),
    
    MaximumMisclassifiedPercentage =
      max(MisclassifiedPercentage),
    
    LastAffectedDeathTime =
      if (any(MisclassifiedAtRisk > 0)) {
        
        max(
          TimeDays[
            MisclassifiedAtRisk > 0
          ]
        )
        
      } else {
        
        NA_real_
      }
  )

cat("\nRisk-set distortion summary:\n")

print(
  as.data.frame(risk_set_summary),
  row.names = FALSE
)

cat("\nFirst ten observed death times:\n")

print(
  head(risk_sets, 10) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 11. Landmark survival analyses
# ----------------------------------------------------------

# Compare patients alive and under observation
# at a common assessment date.
#
# Treatment status is determined using only
# transplantation information available by
# that date.
#
# Subsequent transplantation does not change
# the landmark classification.

landmark_results <- list()

landmark_curves <- list()

landmark_models <- list()

landmark_probabilities <- list()

counter <- 1

for (L in landmarks) {
  
  d <- patient_data |>
    filter(FollowUp > L) |>
    mutate(
      Landmark = L,
      
      TreatedAtLandmark =
        as.integer(TransplantDay <= L),
      
      RemainingFollowUp =
        FollowUp - L
    )
  
  audit <- d |>
    group_by(TreatedAtLandmark) |>
    summarise(
      Patients = n(),
      
      Deaths = sum(Death),
      
      MedianRemainingFollowUp =
        median(RemainingFollowUp),
      
      .groups = "drop"
    ) |>
    mutate(
      Landmark = L
    )
  
  landmark_results[[counter]] <- audit
  
  # Fit a landmark model only when both
  # groups contain sufficient observations.
  
  if (
    nrow(audit) == 2 &&
    all(audit$Patients >= 5) &&
    all(audit$Deaths >= 3)
  ) {
    
    fit <- coxph(
      Surv(
        RemainingFollowUp,
        Death
      ) ~ TreatedAtLandmark,
      
      data = d,
      
      ties = "efron"
    )
    
    landmark_models[[counter]] <-
      extract_treatment(
        fit,
        
        paste("Landmark day", L),
        
        "TreatedAtLandmark"
      ) |>
      mutate(
        Landmark = L,
        
        Patients = nrow(d),
        
        Deaths = sum(d$Death)
      )
  }
  
  for (z in c(0, 1)) {
    
    group <- d |>
      filter(TreatedAtLandmark == z)
    
    if (nrow(group) == 0) {
      next
    }
    
    fit <- survfit(
      Surv(
        RemainingFollowUp,
        Death
      ) ~ 1,
      
      data = group,
      
      conf.type = "log-log"
    )
    
    label <- ifelse(
      z == 1,
      
      "Transplanted by landmark",
      
      "Waiting at landmark"
    )
    
    landmark_curves[[
      length(landmark_curves) + 1
    ]] <- tibble(
      Landmark = L,
      
      Treatment = label,
      
      TimeDays = c(0, fit$time),
      
      Survival = c(1, fit$surv),
      
      Lower = c(1, fit$lower),
      
      Upper = c(1, fit$upper),
      
      AtRisk = c(nrow(group), fit$n.risk)
    )
    
    for (H in prediction_horizons) {
      
      at_risk <- sum(
        group$RemainingFollowUp >= H
      )
      
      supported <-
        H <= max(group$RemainingFollowUp) &&
        at_risk >= minimum_at_risk
      
      estimate <- if (supported) {
        
        summary(
          fit,
          times = H
        )
        
      } else {
        
        NULL
      }
      
      landmark_probabilities[[
        length(landmark_probabilities) + 1
      ]] <- tibble(
        Landmark = L,
        
        Treatment = label,
        
        AdditionalDays = H,
        
        Patients = nrow(group),
        
        AtRisk = at_risk,
        
        Survival = if (supported) {
          estimate$surv
        } else {
          NA_real_
        },
        
        Lower = if (supported) {
          estimate$lower
        } else {
          NA_real_
        },
        
        Upper = if (supported) {
          estimate$upper
        } else {
          NA_real_
        },
        
        Supported = supported
      )
    }
  }
  
  counter <- counter + 1
}

landmark_audit <- bind_rows(
  landmark_results
)

landmark_cox <- bind_rows(
  landmark_models
)

landmark_survival <- bind_rows(
  landmark_curves
)

landmark_estimates <- bind_rows(
  landmark_probabilities
)

cat("\nLandmark clinical populations:\n")

print(
  as.data.frame(landmark_audit),
  row.names = FALSE
)

cat("\nLandmark treatment hazard ratios:\n")

print(
  as.data.frame(landmark_cox),
  row.names = FALSE
)

cat("\nSurvival for a further 90 days:\n")

print(
  landmark_estimates |>
    filter(AdditionalDays == 90) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 12. Research graphics
# ----------------------------------------------------------

p1 <- ggplot(
  naive_curves,
  
  aes(
    TimeDays,
    Survival,
    colour = Treatment
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = c(
      "Never transplanted" = "#64748B",
      
      "Eventually transplanted" = "#0D9488"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_cartesian(
    xlim = c(0, 365),
    ylim = c(0, 1)
  ) +
  labs(
    title = "The misleading survival comparison",
    
    subtitle = paste(
      "Patients classified according",
      "to eventual treatment"
    ),
    
    x = "Days since enrolment",
    
    y = "Survival probability",
    
    colour = NULL
  ) +
  theme_research()

plot_cox <- cox_summary |>
  mutate(
    Model = factor(
      Model,
      
      levels = rev(names(models))
    ),
    
    Classification = ifelse(
      grepl("^Naive", Model),
      
      "Retrospective",
      
      "Time-dependent"
    )
  )

p2 <- ggplot(
  plot_cox,
  
  aes(
    HazardRatio,
    Model,
    colour = Classification
  )
) +
  geom_vline(
    xintercept = 1,
    
    linetype = "dashed",
    
    colour = "#64748B"
  ) +
  geom_segment(
    aes(
      x = Lower,
      xend = Upper,
      yend = Model
    ),
    
    linewidth = 1
  ) +
  geom_point(size = 3) +
  scale_x_log10() +
  scale_colour_manual(
    values = c(
      "Retrospective" = "#D97706",
      
      "Time-dependent" = "#164E63"
    )
  ) +
  labs(
    title = "Correcting the treatment comparison",
    
    subtitle = "Hazard ratios with 95% intervals",
    
    x = "Mortality hazard ratio",
    
    y = NULL,
    
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  risk_sets,
  
  aes(
    TimeDays,
    MisclassifiedAtRisk
  )
) +
  geom_col(
    fill = "#D97706",
    
    width = 1
  ) +
  coord_cartesian(
    xlim = c(
      0,
      
      max(
        90,
        
        risk_set_summary$LastAffectedDeathTime,
        
        na.rm = TRUE
      )
    )
  ) +
  labs(
    title = "Future information entering risk sets",
    
    subtitle = paste(
      "Waiting patients incorrectly",
      "classified as treated"
    ),
    
    x = "Observed death time (days)",
    
    y = "Misclassified patients"
  ) +
  theme_research()

p4 <- ggplot(
  landmark_survival |>
    filter(Landmark == 30),
  
  aes(
    TimeDays,
    Survival,
    colour = Treatment
  )
) +
  geom_step(linewidth = 1) +
  scale_colour_manual(
    values = c(
      "Waiting at landmark" = "#64748B",
      
      "Transplanted by landmark" = "#0D9488"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_cartesian(
    xlim = c(0, 365),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Comparing patients at a common date",
    
    subtitle = "Patients surviving to day 30",
    
    x = "Additional days after landmark",
    
    y = "Conditional survival probability",
    
    colour = NULL
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Immortal time bias in medical research",
    
    subtitle = paste(
      "Historical heart transplantation",
      "cohort: 103 patients"
    )
  )

figure <- figure &
  theme(
    legend.position = "bottom"
  )

print(figure)

# ----------------------------------------------------------
# 13. Export research results
# ----------------------------------------------------------

exports <- list(
  "heart-time-audit.csv" =
    time_audit,
  
  "heart-mortality-rates.csv" =
    mortality_rates,
  
  "heart-rate-ratios.csv" =
    rate_ratios,
  
  "heart-naive-survival.csv" =
    naive_curves,
  
  "heart-cox-summary.csv" =
    cox_summary,
  
  "heart-proportional-hazards.csv" =
    ph_summary,
  
  "heart-risk-sets.csv" =
    risk_sets,
  
  "heart-risk-set-summary.csv" =
    risk_set_summary,
  
  "heart-landmark-audit.csv" =
    landmark_audit,
  
  "heart-landmark-cox.csv" =
    landmark_cox,
  
  "heart-landmark-survival.csv" =
    landmark_survival,
  
  "heart-landmark-estimates.csv" =
    landmark_estimates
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
    "05-immortal-time-bias.png"
  ),
  
  figure,
  
  width = 15,
  
  height = 11,
  
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "05-immortal-time-bias.pdf"
  ),
  
  figure,
  
  width = 15,
  
  height = 11
)

cat("\nImmortal time bias analysis completed.\n")