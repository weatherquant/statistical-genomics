library(dplyr)
library(tidyr)
library(ggplot2)

source("R/visualisation/theme_research.R")

set.seed(2036)

output_dir <- "outputs/survival"

B <- 5000

# ----------------------------------------------------------
# 1. Load existing out-of-sample predictions
# ----------------------------------------------------------

predictions <- read.csv(
  file.path(
    output_dir,
    "dynamic-predictions.csv"
  )
)

stopifnot(
  !anyDuplicated(
    predictions[
      c("Patient", "Landmark", "Method")
    ]
  )
)

# ----------------------------------------------------------
# 2. Construct paired prediction errors
# ----------------------------------------------------------

errors <- predictions |>
  mutate(
    SquaredError =
      Weight * (Outcome - PredictedRisk)^2
  ) |>
  dplyr::select(
    Patient,
    Landmark,
    Method,
    SquaredError
  ) |>
  pivot_wider(
    names_from = Method,
    values_from = SquaredError
  ) |>
  mutate(
    UpdatedGain = Baseline - Updated,
    
    TrajectoryGain = Baseline - Trajectory,
    
    AdditionalTrajectoryGain =
      Updated - Trajectory
  )

stopifnot(
  !anyNA(errors)
)

# ----------------------------------------------------------
# 3. Paired bootstrap within each landmark
# ----------------------------------------------------------

bootstrap_landmark <- function(d, B) {
  
  n <- nrow(d)
  
  results <- replicate(
    B,
    {
      index <- sample.int(
        n,
        size = n,
        replace = TRUE
      )
      
      baseline <- mean(d$Baseline[index])
      
      updated <- mean(d$Updated[index])
      
      trajectory <- mean(d$Trajectory[index])
      
      c(
        UpdatedGain =
          baseline - updated,
        
        TrajectoryGain =
          baseline - trajectory,
        
        AdditionalTrajectoryGain =
          updated - trajectory,
        
        RelativeUpdatedGain =
          100 * (baseline - updated) /
          baseline,
        
        RelativeTrajectoryGain =
          100 * (baseline - trajectory) /
          baseline
      )
    }
  )
  
  result <- as.data.frame(
    t(results)
  )
  
  result$Iteration <- seq_len(B)
  
  result
}

bootstrap_results <- bind_rows(
  lapply(
    sort(unique(errors$Landmark)),
    
    function(L) {
      
      d <- errors |>
        filter(Landmark == L)
      
      result <- bootstrap_landmark(d, B)
      
      result$Landmark <- L
      
      result
    }
  )
)

# ----------------------------------------------------------
# 4. Observed predictive improvements
# ----------------------------------------------------------

point_estimates <- errors |>
  group_by(Landmark) |>
  summarise(
    UpdatedGain = mean(UpdatedGain),
    
    TrajectoryGain = mean(TrajectoryGain),
    
    AdditionalTrajectoryGain =
      mean(AdditionalTrajectoryGain),
    
    RelativeUpdatedGain =
      100 * mean(UpdatedGain) /
      mean(Baseline),
    
    RelativeTrajectoryGain =
      100 * mean(TrajectoryGain) /
      mean(Baseline),
    
    .groups = "drop"
  ) |>
  pivot_longer(
    -Landmark,
    names_to = "Comparison",
    values_to = "Estimate"
  )

# ----------------------------------------------------------
# 5. Bootstrap uncertainty intervals
# ----------------------------------------------------------

uncertainty <- bootstrap_results |>
  pivot_longer(
    cols = -c(Landmark, Iteration),
    
    names_to = "Comparison",
    
    values_to = "Gain"
  ) |>
  group_by(
    Landmark,
    Comparison
  ) |>
  summarise(
    BootstrapMean = mean(Gain),
    
    Lower = unname(
      quantile(Gain, 0.025)
    ),
    
    Upper = unname(
      quantile(Gain, 0.975)
    ),
    
    BootstrapPositiveFraction =
      mean(Gain > 0),
    
    .groups = "drop"
  ) |>
  left_join(
    point_estimates,
    
    by = c(
      "Landmark",
      "Comparison"
    )
  )

cat("\nRelative predictive improvements:\n")

print(
  uncertainty |>
    filter(
      Comparison %in% c(
        "RelativeUpdatedGain",
        "RelativeTrajectoryGain"
      )
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

cat("\nAdditional benefit of trajectory modelling:\n")

print(
  uncertainty |>
    filter(
      Comparison ==
        "AdditionalTrajectoryGain"
    ) |>
    as.data.frame(),
  
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Individual prediction error improvements
# ----------------------------------------------------------

patient_improvements <- errors |>
  group_by(Landmark) |>
  summarise(
    Patients = n(),
    
    EvaluablePatients = sum(
      Patient %in% predictions$Patient[
        predictions$Weight > 0 &
          predictions$Landmark ==
          first(Landmark)
      ]
    ),
    
    UpdatedBetter = sum(
      UpdatedGain > 0
    ),
    
    UpdatedWorse = sum(
      UpdatedGain < 0
    ),
    
    TrajectoryBetterThanUpdated = sum(
      AdditionalTrajectoryGain > 0
    ),
    
    TrajectoryWorseThanUpdated = sum(
      AdditionalTrajectoryGain < 0
    ),
    
    .groups = "drop"
  ) |>
  mutate(
    ProportionUpdatedBetter =
      UpdatedBetter / EvaluablePatients,
    
    ProportionTrajectoryBetter =
      TrajectoryBetterThanUpdated /
      EvaluablePatients
  )

cat("\nIndividual prediction accuracy comparisons:\n")

print(
  as.data.frame(patient_improvements),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Research graphics
# ----------------------------------------------------------

plot_data <- uncertainty |>
  filter(
    Comparison %in% c(
      "RelativeUpdatedGain",
      "RelativeTrajectoryGain"
    )
  ) |>
  mutate(
    Model = recode(
      Comparison,
      
      RelativeUpdatedGain =
        "Updated measurements",
      
      RelativeTrajectoryGain =
        "Including trajectories"
    ),
    
    Assessment = factor(
      Landmark,
      
      levels = c(
        365, 730, 1095, 1826
      ),
      
      labels = c(
        "Year 1",
        "Year 2",
        "Year 3",
        "Year 5"
      )
    )
  )

figure <- ggplot(
  plot_data,
  
  aes(
    Assessment,
    Estimate,
    colour = Model
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_errorbar(
    aes(
      ymin = Lower,
      ymax = Upper
    ),
    
    position = position_dodge(
      width = 0.4
    ),
    
    width = 0.15
  ) +
  geom_point(
    position = position_dodge(
      width = 0.4
    ),
    
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      "Updated measurements" = "#164E63",
      
      "Including trajectories" = "#0D9488"
    )
  ) +
  labs(
    title = "Does new clinical information improve prognosis?",
    
    subtitle = paste(
      "Paired bootstrap intervals",
      "conditional on existing predictions"
    ),
    
    x = "Clinical assessment",
    
    y = "Reduction in prediction error (%)",
    
    colour = NULL
  ) +
  theme_research() +
  theme(
    legend.position = "bottom"
  )

print(figure)

# ----------------------------------------------------------
# 8. Export research results
# ----------------------------------------------------------

exports <- list(
  "dynamic-bootstrap-results.csv" =
    bootstrap_results,
  
  "dynamic-predictive-uncertainty.csv" =
    uncertainty,
  
  "dynamic-patient-improvements.csv" =
    patient_improvements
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
    "03b-predictive-uncertainty.png"
  ),
  
  figure,
  width = 10,
  height = 6,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "03b-predictive-uncertainty.pdf"
  ),
  
  figure,
  width = 10,
  height = 6
)

cat("\nPredictive uncertainty analysis completed.\n")