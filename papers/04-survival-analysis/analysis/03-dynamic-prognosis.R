library(survival)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2035)

output_dir <- "outputs/survival"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 1. Research settings
# ----------------------------------------------------------

landmarks <- c(365, 730, 1095, 1826)

prediction_horizon <- 730

number_folds <- 5

minimum_measurement_span <- 90

# ----------------------------------------------------------
# 2. Prepare and validate clinical data
# ----------------------------------------------------------

long_data <- survival::pbcseq |>
  arrange(id, day)

stopifnot(
  nrow(long_data) == 1945,
  n_distinct(long_data$id) == 312,
  all(long_data$bili > 0),
  all(long_data$albumin > 0),
  all(long_data$day >= 0),
  all(long_data$day <= long_data$futime),
  all(long_data$status %in% c(0, 1, 2))
)

patient_audit <- long_data |>
  group_by(id) |>
  summarise(
    Measurements = n(),
    
    FollowUpValues = n_distinct(futime),
    
    StatusValues = n_distinct(status),
    
    BaselineMeasurements = sum(day == 0),
    
    LastMeasurement = max(day),
    
    FollowUp = first(futime),
    
    Status = first(status),
    
    .groups = "drop"
  )

stopifnot(
  all(patient_audit$FollowUpValues == 1),
  all(patient_audit$StatusValues == 1),
  all(patient_audit$BaselineMeasurements == 1)
)

cat("\nUnique patient outcomes:\n")

print(
  table(patient_audit$Status)
)

cat("\nDuplicate patient-day records:\n")

print(
  sum(duplicated(long_data[c("id", "day")]))
)

# ----------------------------------------------------------
# 3. Assign patient-level cross-validation folds
# ----------------------------------------------------------

patient_folds <- patient_audit |>
  group_by(Status) |>
  mutate(
    Fold = sample(
      rep(
        seq_len(number_folds),
        length.out = n()
      )
    )
  ) |>
  ungroup() |>
  dplyr::select(id, Fold)

# ----------------------------------------------------------
# 4. Construct clinical landmark datasets
# ----------------------------------------------------------

# Only information available at the landmark
# is permitted to enter a prediction.

build_landmark <- function(landmark) {
  
  history <- long_data |>
    filter(
      futime > landmark,
      day <= landmark
    )
  
  result <- history |>
    group_by(id) |>
    arrange(day, .by_group = TRUE) |>
    summarise(
      Landmark = landmark,
      
      Age = first(age),
      
      Sex = first(sex),
      
      BaselineBili = first(bili),
      
      BaselineAlbumin = first(albumin),
      
      CurrentBili = last(bili),
      
      CurrentAlbumin = last(albumin),
      
      LastMeasurementDay = last(day),
      
      Measurements = n(),
      
      MeasurementSpan = max(day) - min(day),
      
      FollowUp = first(futime),
      
      Status = first(status),
      
      BiliSlope = if (
        n_distinct(day) >= 2 &&
        MeasurementSpan >= minimum_measurement_span
      ) {
        
        unname(
          coef(
            lm(
              log(bili) ~ I(day / 365.25)
            )
          )[2]
        )
        
      } else {
        
        NA_real_
      },
      
      AlbuminSlope = if (
        n_distinct(day) >= 2 &&
        MeasurementSpan >= minimum_measurement_span
      ) {
        
        unname(
          coef(
            lm(
              albumin ~ I(day / 365.25)
            )
          )[2]
        )
        
      } else {
        
        NA_real_
      },
      
      .groups = "drop"
    ) |>
    mutate(
      MeasurementAge =
        Landmark - LastMeasurementDay,
      
      RemainingFollowUp =
        FollowUp - Landmark,
      
      Event =
        as.integer(Status != 0),
      
      LogBaselineBili =
        log(BaselineBili),
      
      LogCurrentBili =
        log(CurrentBili),
      
      AnnualBiliChange =
        100 * expm1(BiliSlope)
    ) |>
    left_join(
      patient_folds,
      by = "id"
    )
  
  result
}

landmark_data <- bind_rows(
  lapply(
    landmarks,
    build_landmark
  )
)

# ----------------------------------------------------------
# 5. Audit prediction populations
# ----------------------------------------------------------

landmark_audit <- landmark_data |>
  group_by(Landmark) |>
  summarise(
    EligiblePatients = n(),
    
    DeathsDuringHorizon = sum(
      Status == 2 &
        RemainingFollowUp <= prediction_horizon
    ),
    
    TransplantsDuringHorizon = sum(
      Status == 1 &
        RemainingFollowUp <= prediction_horizon
    ),
    
    CensoredBeforeHorizon = sum(
      Status == 0 &
        RemainingFollowUp < prediction_horizon
    ),
    
    MedianMeasurements = median(Measurements),
    
    MedianMeasurementAge = median(MeasurementAge),
    
    AvailableTrajectories = sum(
      is.finite(BiliSlope) &
        is.finite(AlbuminSlope)
    ),
    
    .groups = "drop"
  )

cat("\nClinical landmark audit:\n")

print(
  as.data.frame(landmark_audit),
  row.names = FALSE
)

# All three models must use the same patients.

analysis_data <- landmark_data |>
  filter(
    is.finite(BiliSlope),
    is.finite(AlbuminSlope)
  )

stopifnot(
  all(
    analysis_data$LastMeasurementDay <=
      analysis_data$Landmark
  ),
  
  all(
    analysis_data$RemainingFollowUp > 0
  ),
  
  !anyNA(analysis_data$Fold)
)

# ----------------------------------------------------------
# 6. Define statistical models
# ----------------------------------------------------------

model_formulas <- list(
  
  "Baseline" =
    Surv(RemainingFollowUp, Event) ~
    Age + Sex +
    LogBaselineBili +
    BaselineAlbumin,
  
  "Updated" =
    Surv(RemainingFollowUp, Event) ~
    Age + Sex +
    LogCurrentBili +
    CurrentAlbumin,
  
  "Trajectory" =
    Surv(RemainingFollowUp, Event) ~
    Age + Sex +
    LogCurrentBili +
    CurrentAlbumin +
    BiliSlope +
    AlbuminSlope
)

# ----------------------------------------------------------
# 7. Predict absolute event probabilities
# ----------------------------------------------------------

predict_event_risk <- function(
    model,
    newdata,
    horizon
) {
  
  baseline <- basehaz(
    model,
    centered = FALSE
  )
  
  index <- findInterval(
    horizon,
    baseline$time
  )
  
  cumulative_hazard <- c(
    0,
    baseline$hazard
  )[index + 1]
  
  linear_predictor <- predict(
    model,
    newdata = newdata,
    type = "lp",
    reference = "zero"
  )
  
  probability <- -expm1(
    -cumulative_hazard *
      exp(linear_predictor)
  )
  
  probability
}

# ----------------------------------------------------------
# 8. Censoring-adjusted evaluation weights
# ----------------------------------------------------------

# Estimate censoring distribution using training
# patients only.
#
# Patients censored before the prediction horizon
# cannot be classified directly as event-free.

calculate_ipcw <- function(
    training,
    testing,
    horizon
) {
  
  censoring_model <- survfit(
    Surv(
      RemainingFollowUp,
      Event == 0
    ) ~ 1,
    
    data = training
  )
  
  G <- function(t, left_limit = FALSE) {
    
    index <- findInterval(
      t,
      censoring_model$time,
      left.open = left_limit
    )
    
    c(
      1,
      censoring_model$surv
    )[index + 1]
  }
  
  event_before_horizon <-
    testing$Event == 1 &
    testing$RemainingFollowUp <= horizon
  
  known_event_free <-
    !event_before_horizon &
    testing$RemainingFollowUp >= horizon
  
  outcome <- as.integer(
    event_before_horizon
  )
  
  weight <- numeric(nrow(testing))
  
  g_event <- G(
    testing$RemainingFollowUp[
      event_before_horizon
    ],
    left_limit = TRUE
  )
  
  g_horizon <- G(
    horizon,
    left_limit = TRUE
  )
  
  if (
    any(g_event <= 0) ||
    g_horizon <= 0
  ) {
    stop("Insufficient censoring support.")
  }
  
  weight[event_before_horizon] <-
    1 / g_event
  
  weight[known_event_free] <-
    1 / g_horizon
  
  tibble(
    Outcome = outcome,
    Weight = weight
  )
}

# ----------------------------------------------------------
# 9. Patient-level cross-validation
# ----------------------------------------------------------

predictions <- list()

counter <- 1

for (landmark in landmarks) {
  
  d <- analysis_data |>
    filter(Landmark == landmark)
  
  cat(
    "\nEvaluating landmark:",
    landmark,
    "days; patients:",
    nrow(d),
    "\n"
  )
  
  for (fold in seq_len(number_folds)) {
    
    training <- d |>
      filter(Fold != fold)
    
    testing <- d |>
      filter(Fold == fold)
    
    stopifnot(
      length(
        intersect(training$id, testing$id)
      ) == 0
    )
    
    evaluation <- calculate_ipcw(
      training,
      testing,
      prediction_horizon
    )
    
    for (method in names(model_formulas)) {
      
      model <- coxph(
        model_formulas[[method]],
        
        data = training,
        
        ties = "efron",
        
        singular.ok = FALSE
      )
      
      stopifnot(
        all(is.finite(coef(model)))
      )
      
      probability <- predict_event_risk(
        model,
        testing,
        prediction_horizon
      )
      
      predictions[[counter]] <- tibble(
        Patient = testing$id,
        
        Landmark = landmark,
        
        Fold = fold,
        
        Method = method,
        
        RemainingFollowUp =
          testing$RemainingFollowUp,
        
        Event = testing$Event,
        
        Status = testing$Status,
        
        PredictedRisk = probability,
        
        Outcome = evaluation$Outcome,
        
        Weight = evaluation$Weight
      )
      
      counter <- counter + 1
    }
  }
}

predictions <- bind_rows(predictions)

stopifnot(
  all(is.finite(predictions$PredictedRisk)),
  
  all(
    predictions$PredictedRisk >= 0 &
      predictions$PredictedRisk <= 1
  ),
  
  !anyDuplicated(
    predictions[
      c("Patient", "Landmark", "Method")
    ]
  )
)

# ----------------------------------------------------------
# 10. Predictive discrimination
# ----------------------------------------------------------

# IPCW cumulative/dynamic AUC at the prediction
# horizon. Higher values indicate better ranking.

weighted_auc <- function(
    outcome,
    probability,
    weight
) {
  
  cases <- which(
    outcome == 1 & weight > 0
  )
  
  controls <- which(
    outcome == 0 & weight > 0
  )
  
  if (
    length(cases) == 0 ||
    length(controls) == 0
  ) {
    return(NA_real_)
  }
  
  differences <- outer(
    probability[cases],
    probability[controls],
    "-"
  )
  
  pair_weights <- outer(
    weight[cases],
    weight[controls],
    "*"
  )
  
  concordance <-
    (differences > 0) +
    0.5 * (differences == 0)
  
  sum(
    concordance * pair_weights
  ) / sum(pair_weights)
}

# ----------------------------------------------------------
# 11. Predictive accuracy and calibration
# ----------------------------------------------------------

performance <- predictions |>
  group_by(Landmark, Method) |>
  summarise(
    Patients = n(),
    
    EventsWithinHorizon = sum(Outcome),
    
    MeanPredictedRisk = mean(PredictedRisk),
    
    ObservedRiskIPCW =
      sum(Weight * Outcome) / sum(Weight),
    
    CalibrationErrorPP =
      100 * (
        MeanPredictedRisk - ObservedRiskIPCW
      ),
    
    BrierScore = mean(
      Weight *
        (Outcome - PredictedRisk)^2
    ),
    
    AUC = weighted_auc(
      Outcome,
      PredictedRisk,
      Weight
    ),
    
    MaximumWeight = max(Weight),
    
    .groups = "drop"
  )

cat("\nOut-of-sample predictive performance:\n")

print(
  as.data.frame(performance),
  row.names = FALSE
)

# ----------------------------------------------------------
# 12. Compare improvements over baseline
# ----------------------------------------------------------

baseline_performance <- performance |>
  filter(Method == "Baseline") |>
  dplyr::select(
    Landmark,
    
    BaselineBrier = BrierScore,
    
    BaselineAUC = AUC
  )

improvements <- performance |>
  left_join(
    baseline_performance,
    by = "Landmark"
  ) |>
  mutate(
    BrierImprovement =
      BaselineBrier - BrierScore,
    
    RelativeBrierImprovement =
      100 * BrierImprovement /
      BaselineBrier,
    
    AUCImprovement =
      AUC - BaselineAUC
  )

cat("\nPredictive improvement over baseline:\n")

print(
  improvements |>
    dplyr::select(
      Landmark,
      Method,
      BrierScore,
      RelativeBrierImprovement,
      AUC,
      AUCImprovement
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 13. Calibration by predicted risk group
# ----------------------------------------------------------

calibration <- predictions |>
  group_by(Landmark, Method) |>
  mutate(
    RiskGroup = ntile(PredictedRisk, 4)
  ) |>
  group_by(
    Landmark,
    Method,
    RiskGroup
  ) |>
  summarise(
    Patients = n(),
    
    PredictedRisk = mean(PredictedRisk),
    
    ObservedRisk = if (sum(Weight) > 0) {
      sum(Weight * Outcome) / sum(Weight)
    } else {
      NA_real_
    },
    
    .groups = "drop"
  )

# ----------------------------------------------------------
# 14. Individual prediction changes
# ----------------------------------------------------------

prediction_changes <- predictions |>
  dplyr::select(
    Patient,
    Landmark,
    Method,
    PredictedRisk
  ) |>
  pivot_wider(
    names_from = Method,
    values_from = PredictedRisk
  ) |>
  mutate(
    UpdatedChangePP =
      100 * (Updated - Baseline),
    
    TrajectoryChangePP =
      100 * (Trajectory - Updated),
    
    AbsoluteUpdatedChangePP =
      abs(UpdatedChangePP),
    
    AbsoluteTrajectoryChangePP =
      abs(TrajectoryChangePP)
  )

change_summary <- prediction_changes |>
  group_by(Landmark) |>
  summarise(
    Patients = n(),
    
    MedianUpdatedChangePP =
      median(AbsoluteUpdatedChangePP),
    
    MedianTrajectoryChangePP =
      median(AbsoluteTrajectoryChangePP),
    
    UpdatedChangeAbove10PP =
      mean(AbsoluteUpdatedChangePP >= 10),
    
    TrajectoryChangeAbove10PP =
      mean(AbsoluteTrajectoryChangePP >= 10),
    
    .groups = "drop"
  )

cat("\nIndividual prediction changes:\n")

print(
  as.data.frame(change_summary),
  row.names = FALSE
)

# ----------------------------------------------------------
# 15. Research graphics
# ----------------------------------------------------------

model_colours <- c(
  "Baseline" = "#64748B",
  "Updated" = "#164E63",
  "Trajectory" = "#0D9488"
)

p1 <- ggplot(
  performance,
  
  aes(
    Landmark / 365.25,
    BrierScore,
    colour = Method
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_colour_manual(
    values = model_colours
  ) +
  labs(
    title = "Accuracy of future clinical predictions",
    subtitle = "Lower prediction error is better",
    x = "Years since enrolment",
    y = "Censoring-adjusted Brier score",
    colour = NULL
  ) +
  theme_research()

p2 <- ggplot(
  performance,
  
  aes(
    Landmark / 365.25,
    AUC,
    colour = Method
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_colour_manual(
    values = model_colours
  ) +
  coord_cartesian(
    ylim = c(0.5, 1)
  ) +
  labs(
    title = "Distinguishing higher-risk patients",
    subtitle = "Higher discrimination is better",
    x = "Years since enrolment",
    y = "Time-dependent AUC",
    colour = NULL
  ) +
  theme_research()

p3 <- ggplot(
  calibration |>
    filter(Landmark == 730),
  
  aes(
    PredictedRisk,
    ObservedRisk,
    colour = Method
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(
    values = model_colours
  ) +
  scale_x_continuous(
    labels = scales::label_percent()
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  labs(
    title = "Do predicted risks match observed outcomes?",
    subtitle = "Predictions made at the two-year landmark",
    x = "Predicted event probability",
    y = "Estimated observed event probability",
    colour = NULL
  ) +
  theme_research()

p4 <- ggplot(
  prediction_changes |>
    filter(Landmark == 730),
  
  aes(
    UpdatedChangePP
  )
) +
  geom_histogram(
    binwidth = 5,
    fill = "#0D9488",
    colour = "white"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  labs(
    title = "How much does new information change risk?",
    subtitle = "Updated versus baseline predictions",
    x = "Change in predicted risk (percentage points)",
    y = "Patients"
  ) +
  theme_research()

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Dynamic clinical prognosis",
    subtitle = paste(
      "Primary biliary cholangitis:",
      "out-of-sample two-year predictions"
    )
  )

figure <- figure &
  theme(legend.position = "bottom")

print(figure)

# ----------------------------------------------------------
# 16. Export research results
# ----------------------------------------------------------

exports <- list(
  
  "dynamic-landmark-audit.csv" =
    landmark_audit,
  
  "dynamic-performance.csv" =
    performance,
  
  "dynamic-improvements.csv" =
    improvements,
  
  "dynamic-calibration.csv" =
    calibration,
  
  "dynamic-change-summary.csv" =
    change_summary,
  
  "dynamic-predictions.csv" =
    predictions,
  
  "dynamic-prediction-changes.csv" =
    prediction_changes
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
    "03-dynamic-prognosis.png"
  ),
  
  figure,
  width = 15,
  height = 11,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "03-dynamic-prognosis.pdf"
  ),
  
  figure,
  width = 15,
  height = 11
)

cat("\nDynamic clinical prognosis analysis completed.\n")