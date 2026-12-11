library(ggplot2)

source("R/visualisation/theme_research.R")

set.seed(2026)

n <- 100000
beta <- 0.30
se <- 0.25
alpha <- 0.05

threshold <- qnorm(1 - alpha / 2) * se

estimates <- rnorm(
  n,
  mean = beta,
  sd = se
)

selected <- estimates > threshold

results <- data.frame(
  estimate = estimates,
  selected = selected
)

a <- (threshold - beta) / se

analytical_mean <- beta +
  se * exp(
    dnorm(a, log = TRUE) -
    pnorm(a, lower.tail = FALSE, log.p = TRUE)
  )

simulation_mean <- mean(estimates[selected])

p <- ggplot(results, aes(x = estimate)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 100,
    fill = research_colours["uncertainty"],
    colour = "white",
    linewidth = 0.15
  ) +
  stat_function(
    fun = dnorm,
    args = list(mean = beta, sd = se),
    colour = research_colours["primary"],
    linewidth = 1
  ) +
  geom_histogram(
    data = results[selected, ],
    aes(y = after_stat(count) /
          (n * width)),
    binwidth = 0.025,
    boundary = threshold,
    fill = research_colours["accent"],
    alpha = 0.65
  ) +
  geom_vline(
    xintercept = beta,
    colour = research_colours["secondary"],
    linewidth = 1.2
  ) +
  geom_vline(
    xintercept = threshold,
    colour = research_colours["accent"],
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = analytical_mean,
    colour = research_colours["contrast"],
    linewidth = 1.2
  ) +
  labs(
    title = "The anatomy of the winner's curse",
    subtitle = paste0(
      "True effect = ", beta,
      " | Standard error = ", se,
      " | Simulations = ", format(n, big.mark = ",")
    ),
    x = "Estimated effect size",
    y = "Probability density",
    caption = paste0(
      "Green: true effect. ",
      "Dashed orange: selection threshold. ",
      "Burgundy: expected selected effect.\n",
      "Simulated data; positive discoveries only."
    )
  ) +
  theme_research()

print(p)

ggsave(
  "outputs/winners-curse.png",
  plot = p,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  "outputs/winners-curse.pdf",
  plot = p,
  width = 10,
  height = 6
)

cat("\nStatistical verification\n")
cat("------------------------\n")
cat("True effect:", beta, "\n")
cat("Analytical selected mean:", analytical_mean, "\n")
cat("Simulated selected mean:", simulation_mean, "\n")
cat("Analytical selection probability:",
    pnorm(a, lower.tail = FALSE), "\n")
cat("Simulated selection probability:",
    mean(selected), "\n")
cat("Expected inflation:",
    100 * (analytical_mean / beta - 1), "%\n")
