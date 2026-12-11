research_colours <- c(
  primary     = "#164E63",
  secondary   = "#0D9488",
  accent      = "#D97706",
  contrast    = "#933B52",
  neutral     = "#64748B",
  uncertainty = "#DCE8EF"
)

theme_research <- function(base_size = 12,
                           base_family = "sans") {

  ggplot2::theme_minimal(
    base_size = base_size,
    base_family = base_family
  ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = ggplot2::rel(1.35),
        colour = "#172B3A"
      ),
      plot.subtitle = ggplot2::element_text(
        colour = "#475569",
        margin = ggplot2::margin(b = 12)
      ),
      plot.caption = ggplot2::element_text(
        colour = "#64748B",
        hjust = 0,
        size = ggplot2::rel(0.8)
      ),
      axis.title = ggplot2::element_text(
        face = "bold",
        colour = "#334155"
      ),
      axis.text = ggplot2::element_text(
        colour = "#475569"
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        colour = "#E8EDF2",
        linewidth = 0.3
      ),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      strip.text = ggplot2::element_text(
        face = "bold"
      ),
      plot.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      ),
      plot.margin = ggplot2::margin(15, 20, 15, 15)
    )
}
