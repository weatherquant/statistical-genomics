library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

source("R/visualisation/theme_research.R")

set.seed(2026)

# ----------------------------------------------------------
# 1. Experimental assumptions
# ----------------------------------------------------------

G <- 20000
pi_signal <- 0.10
tau <- 0.50

se_discovery <- 0.25
se_replication <- 0.25

alpha <- 0.05
fdr_target <- 0.05

output_dir <- "outputs/replication"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ----------------------------------------------------------
# 2. Generate underlying biological effects
# ----------------------------------------------------------

is_signal <- rbinom(
  G,
  size = 1,
  prob = pi_signal
) == 1

beta <- ifelse(
  is_signal,
  rnorm(G, mean = 0, sd = tau),
  0
)

# ----------------------------------------------------------
# 3. Conduct two independent experiments
# ----------------------------------------------------------

discovery <- rnorm(
  G,
  mean = beta,
  sd = se_discovery
)

replication <- rnorm(
  G,
  mean = beta,
  sd = se_replication
)

z_discovery <- discovery / se_discovery
z_replication <- replication / se_replication

p_discovery <- 2 * pnorm(
  -abs(z_discovery)
)

p_replication <- 2 * pnorm(
  -abs(z_replication)
)

q_discovery <- p.adjust(
  p_discovery,
  method = "BH"
)

# ----------------------------------------------------------
# 4. Classify scientific discoveries
# ----------------------------------------------------------

results <- tibble(
  Hypothesis = seq_len(G),
  GenuineEffect = is_signal,
  TrueEffect = beta,
  DiscoveryEstimate = discovery,
  ReplicationEstimate = replication,
  DiscoveryP = p_discovery,
  DiscoveryQ = q_discovery,
  ReplicationP = p_replication
) |>
  mutate(
    NominalDiscovery = DiscoveryP < alpha,
    
    AdjustedDiscovery = DiscoveryQ < fdr_target,
    
    SameDirection =
      DiscoveryEstimate * ReplicationEstimate > 0,
    
    Replicated =
      ReplicationP < alpha & SameDirection,
    
    DiscoveryError =
      DiscoveryEstimate - TrueEffect,
    
    ReplicationError =
      ReplicationEstimate - TrueEffect,
    
    DirectionalExaggeration =
      sign(DiscoveryEstimate) *
      (DiscoveryEstimate - TrueEffect),
    
    DiscoveryToReplication =
      sign(DiscoveryEstimate) *
      (DiscoveryEstimate - ReplicationEstimate)
  )

stopifnot(
  nrow(results) == G,
  all(is.finite(results$DiscoveryP)),
  all(is.finite(results$ReplicationP))
)

# ----------------------------------------------------------
# 5. Evaluate discovery and replication performance
# ----------------------------------------------------------

safe_ratio <- function(x, y) {
  if (y == 0) NA_real_ else x / y
}

summarise_selection <- function(data, selected, method) {
  
  d <- data[selected, ]
  
  n <- nrow(d)
  
  genuine <- sum(d$GenuineEffect)
  false <- sum(!d$GenuineEffect)
  
  tibble(
    Method = method,
    
    Discoveries = n,
    
    GenuineDiscoveries = genuine,
    
    FalseDiscoveries = false,
    
    FalseDiscoveryProportion =
      safe_ratio(false, n),
    
    Power =
      safe_ratio(
        genuine,
        sum(data$GenuineEffect)
      ),
    
    ReplicatedDiscoveries =
      sum(d$Replicated),
    
    ReplicationRate =
      safe_ratio(
        sum(d$Replicated),
        n
      ),
    
    GenuineReplicationRate =
      safe_ratio(
        sum(d$Replicated & d$GenuineEffect),
        genuine
      ),
    
    FalseReplicationRate =
      safe_ratio(
        sum(d$Replicated & !d$GenuineEffect),
        false
      ),
    
    MeanDirectionalExaggeration =
      mean(d$DirectionalExaggeration),
    
    MeanDiscoveryToReplication =
      mean(d$DiscoveryToReplication),
    
    DiscoveryRMSE =
      sqrt(mean(d$DiscoveryError^2)),
    
    ReplicationRMSE =
      sqrt(mean(d$ReplicationError^2))
  )
}

performance <- bind_rows(
  
  summarise_selection(
    results,
    results$NominalDiscovery,
    "Nominal p < 0.05"
  ),
  
  summarise_selection(
    results,
    results$AdjustedDiscovery,
    "BH-adjusted p < 0.05"
  )
)

print(
  as.data.frame(performance),
  row.names = FALSE
)

# ----------------------------------------------------------
# 6. Verify unbiased estimation before selection
# ----------------------------------------------------------

verification <- results |>
  summarise(
    Hypotheses = n(),
    GenuineEffects = sum(GenuineEffect),
    NullEffects = sum(!GenuineEffect),
    
    MeanDiscoveryError =
      mean(DiscoveryError),
    
    MeanReplicationError =
      mean(ReplicationError),
    
    DiscoveryRMSE =
      sqrt(mean(DiscoveryError^2)),
    
    ReplicationRMSE =
      sqrt(mean(ReplicationError^2))
  )

print(
  as.data.frame(verification),
  row.names = FALSE
)

# ----------------------------------------------------------
# 7. Prepare visualisation data
# ----------------------------------------------------------

selected <- results |>
  filter(NominalDiscovery) |>
  mutate(
    Status = if_else(
      GenuineEffect,
      "Genuine effect",
      "Null effect"
    ),
    
    ReplicationStatus = if_else(
      Replicated,
      "Replicated",
      "Did not replicate"
    )
  )

# ----------------------------------------------------------
# 8. Estimated effects before selection
# ----------------------------------------------------------

p1 <- ggplot(
  results,
  aes(
    x = TrueEffect,
    y = DiscoveryEstimate
  )
) +
  geom_point(
    colour = "#164E63",
    alpha = 0.08,
    size = 0.8
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  labs(
    title = "Before statistical selection",
    subtitle = "All simulated hypotheses",
    x = "True underlying effect",
    y = "Estimated discovery effect"
  ) +
  theme_research()

# ----------------------------------------------------------
# 9. Estimated effects after selection
# ----------------------------------------------------------

p2 <- ggplot(
  selected,
  aes(
    x = TrueEffect,
    y = DiscoveryEstimate,
    colour = Status
  )
) +
  geom_point(
    alpha = 0.4,
    size = 1.1
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_hline(
    yintercept =
      c(-1, 1) *
      qnorm(1 - alpha / 2) *
      se_discovery,
    
    linetype = "dotted"
  ) +
  scale_colour_manual(
    values = c(
      "Genuine effect" = "#0D9488",
      "Null effect" = "#D97706"
    )
  ) +
  labs(
    title = "After statistical selection",
    subtitle = "Nominally significant discoveries",
    x = "True underlying effect",
    y = "Estimated discovery effect",
    colour = NULL
  ) +
  theme_research()

# ----------------------------------------------------------
# 10. Independent replication
# ----------------------------------------------------------

p3 <- ggplot(
  selected,
  aes(
    x = DiscoveryEstimate,
    y = ReplicationEstimate,
    colour = ReplicationStatus
  )
) +
  geom_point(
    alpha = 0.4,
    size = 1.1
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#64748B"
  ) +
  geom_hline(
    yintercept = 0,
    colour = "#64748B",
    alpha = 0.5
  ) +
  scale_colour_manual(
    values = c(
      "Replicated" = "#0D9488",
      "Did not replicate" = "#D97706"
    )
  ) +
  labs(
    title = "Independent replication",
    subtitle = "Original discoveries examined again",
    x = "Discovery estimate",
    y = "Replication estimate",
    colour = NULL
  ) +
  theme_research()

# ----------------------------------------------------------
# 11. Compare selection procedures
# ----------------------------------------------------------

comparison <- performance |>
  dplyr::select(
    Method,
    FalseDiscoveryProportion,
    ReplicationRate,
    Power
  ) |>
  pivot_longer(
    cols = -Method,
    names_to = "Measure",
    values_to = "Proportion"
  ) |>
  mutate(
    Measure = recode(
      Measure,
      FalseDiscoveryProportion =
        "False discovery proportion",
      ReplicationRate =
        "Replication rate",
      Power =
        "Power"
    )
  )

p4 <- ggplot(
  comparison,
  aes(
    x = Measure,
    y = Proportion,
    fill = Method
  )
) +
  geom_col(
    position = "dodge",
    width = 0.7
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  scale_fill_manual(
    values = c(
      "Nominal p < 0.05" = "#64748B",
      "BH-adjusted p < 0.05" = "#0D9488"
    )
  ) +
  labs(
    title = "Alternative discovery procedures",
    subtitle = "Performance against known simulated truth",
    x = NULL,
    y = "Proportion",
    fill = NULL
  ) +
  theme_research() +
  theme(
    axis.text.x = element_text(
      size = 9
    )
  )

# ----------------------------------------------------------
# 12. Assemble and export
# ----------------------------------------------------------

figure <- (
  (p1 | p2) /
    (p3 | p4)
) +
  plot_annotation(
    title = "Statistical discovery and scientific replication",
    subtitle = paste(
      format(G, big.mark = ","),
      "simulated hypotheses with known underlying effects"
    )
  )

print(figure)

ggsave(
  file.path(
    output_dir,
    "01-discovery-replication.png"
  ),
  figure,
  width = 13,
  height = 10,
  dpi = 180
)

ggsave(
  file.path(
    output_dir,
    "01-discovery-replication.pdf"
  ),
  figure,
  width = 13,
  height = 10
)

write.csv(
  results,
  file.path(
    output_dir,
    "simulation-results.csv"
  ),
  row.names = FALSE
)

write.csv(
  performance,
  file.path(
    output_dir,
    "discovery-performance.csv"
  ),
  row.names = FALSE
)

write.csv(
  verification,
  file.path(
    output_dir,
    "simulation-verification.csv"
  ),
  row.names = FALSE
)

cat(
  "\nDiscovery and replication experiment completed.\n"
)