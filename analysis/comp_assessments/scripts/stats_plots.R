library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

pkgload::load_all(".", quiet = TRUE)

root <- "analysis/comp_assessments"
source(file.path(root, "R", "read_database.R"))
source(file.path(root, "R", "translation_registry.R"))
if (!exists("translation_tier", inherits = FALSE)) translation_tier <- "curated"
plot_database <- if (exists("database", inherits = FALSE)) database else
  read_database(tables = c("stocks", "assessments"))
overview <- .assessment_overview(translation_tier, plot_database)
source(file.path(root, "R", "plot_stock_order.R"))

plot_agreement_heatmap <- function(comparison) {
  # Population metrics.
  metrics <- overview$metrics
  metric_labels <- c(
    ssb = "SSB",
    recruitment = "Recruitment",
    abundance = "Abundance",
    F_bar = "Average F"
  )

  # Stock names and ocean-basin classification.
  stock_info <- assessment_plot_stocks(plot_database$assessments, plot_database$stocks,
    comparison$assessment_id, manuscript = translation_tier == "curated")

  stock_order <- stock_info$assessment_id

  stock_labels <- setNames(
    stock_info$short_name,
    stock_info$assessment_id
  )

  # Older archived summaries predate the optional figure flag.
  if (is.null(comparison$figure_derived)) comparison$figure_derived <- NA
  # Complete stock-by-metric grid.
  plot_data <- expand_grid(
    assessment_id = stock_order,
    metric = metrics
  ) |>
    left_join(
      comparison |>
        select(
          assessment_id,
          metric,
          comparison_status,
          figure_derived,
          median_absolute_percent_difference,
          trend_correlation
        ),
      by = c("assessment_id", "metric")
    ) |>
    mutate(
      assessment_id = factor(
        assessment_id,
        levels = rev(stock_order)
      ),
      metric = factor(
        metric,
        levels = metrics,
        labels = unname(metric_labels[metrics])
      ),
      difference = if_else(
        comparison_status %in% c("matched", "approximate"),
        median_absolute_percent_difference,
        NA_real_
      ),
      correlation = if_else(
        comparison_status %in% c("matched", "approximate"),
        trend_correlation,
        NA_real_
      )
    )

  # Positions of basin brackets, matching heatmap rows.
  basin_ranges <- stock_info |>
    mutate(y = rev(seq_len(n()))) |>
    group_by(basin) |>
    summarise(
      ymin = min(y) - 0.45,
      ymax = max(y) + 0.45,
      ymid = (ymin + ymax) / 2,
      .groups = "drop"
    )

  # Common colour palette: green indicates better agreement.
  green <- tam_cols()[3]
  missing_colour <- "#D9D9D9"

  # Shared plot theme.
  heatmap_theme <- theme_minimal(
    base_family = "Arial",
    base_size = 10
  ) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      axis.text.x = element_text(
        size = 9,
        colour = "black",
        margin = margin(b = 6)
      ),
      axis.text.y = element_text(
        size = 8,
        colour = "black",
        hjust = 1
      ),
      plot.title = element_text(
        size = 13,
        face = "plain",
        hjust = 0.5,
        margin = margin(b = 6)
      ),
      legend.position = "bottom",
      legend.location = "panel",
      legend.justification.bottom = "left",
      legend.box.spacing = grid::unit(0, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.title = element_text(
        size = 9,
        hjust = 0.5
      )
    )

  # Shared heatmap function.
  make_heatmap <- function(
    value,
    title,
    limits,
    show_stocks = TRUE
  ) {

    is_difference <- value == "difference"

    p <- ggplot(
      plot_data,
      aes(x = metric, y = assessment_id)
    ) +
      geom_tile(
        aes(fill = .data[[value]]),
        width = 0.94,
        height = 0.88,
        colour = "white",
        linewidth = 0.4
      ) +
      geom_text(data = filter(plot_data, figure_derived, is.finite(.data[[value]])),
        label = "\u2020", size = 3) +
      # geom_text(
      #   aes(label = if (is_difference) {
      #     ifelse(difference > 0 & difference < 1, "<1", sprintf("%.0f", difference))
      #   } else {
      #     sprintf("%.1f", correlation)
      #   }),
      #   data = plot_data[is.finite(plot_data[[value]]), ],
      #   colour = "black", family = "Arial", size = 2.5
      # ) +
      scale_x_discrete(
        position = "top",
        expand = expansion(add = 0.5)
      ) +
      scale_y_discrete(
        limits = rev(stock_order),
        labels = if (show_stocks) {
          function(x) unname(stock_labels[x])
        } else {
          NULL
        },
        expand = expansion(add = 0.5)
      ) +
      scale_fill_gradientn(
        colours = if (is_difference) c(green, "white") else c("#C35626", "white", green),
        limits = limits,
        breaks = if (is_difference) {
          pretty(limits, n = 5)
        } else {
          seq(limits[1], limits[2], length.out = 5)
        },
        labels = if (is_difference) {
          function(x) ifelse(x == 100, "100+", x)
        } else {
          scales::label_number(accuracy = 0.01)
        },
        na.value = missing_colour,
        oob = scales::squish,
        name = if (is_difference) {
          "Median absolute difference (%)"
        } else {
          "Pearson correlation (r)"
        }
      ) +
      guides(
        fill = guide_colourbar(
          direction = "horizontal",
          theme = theme(
            legend.key.width = grid::unit(1, "null"),
            legend.key.height = grid::unit(0.3, "cm"),
            legend.title.position = "top",
            legend.margin = margin(5, 5, 5, 5)
          )
        )
      ) +
      labs(title = title) +
      heatmap_theme

    if (!show_stocks) {
      p <- p +
        theme(axis.text.y = element_blank())
    }

    p
  }

  # Magnitude difference: 0% is green.
  p_diff <- make_heatmap(
    value = "difference",
    title = "Magnitude difference",
    limits = c(0, 100)
  ) +
    theme(
      plot.margin = margin(20, 20, 10, 2)
    )

  # Trajectory correlation: r = 1 is green.
  p_corr <- make_heatmap(
    value = "correlation",
    title = "Trajectory correlation",
    limits = c(-1, 1),
    show_stocks = FALSE
  ) +
    theme(
      plot.margin = margin(20, 2, 10, 2)
    )

  # Narrow ocean-basin bracket panel, placed on the RIGHT.
  p_basin <- ggplot(basin_ranges) +
    geom_segment(
      aes(
        x = 0.35,
        xend = 0.35,
        y = ymin,
        yend = ymax
      ),
      linewidth = 0.5,
      colour = "grey40"
    ) +
    geom_segment(
      aes(
        x = 0.12,
        xend = 0.35,
        y = ymin,
        yend = ymin
      ),
      linewidth = 0.5,
      colour = "grey40"
    ) +
    geom_segment(
      aes(
        x = 0.12,
        xend = 0.35,
        y = ymax,
        yend = ymax
      ),
      linewidth = 0.5,
      colour = "grey40"
    ) +
    geom_text(
      aes(
        x = 0.75,
        y = ymid,
        label = basin
      ),
      angle = -90,
      size = 3,
      colour = "grey35"
    ) +
    scale_x_continuous(
      position = "top",
      breaks = 0.5,
      labels = " "
    ) +
    scale_y_continuous(
      limits = c(0.5, nrow(stock_info) + 0.5),
      expand = expansion(mult = 0),
      breaks = NULL
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      clip = "off"
    ) +
    labs(title = " ") +
    heatmap_theme +
    theme(
      axis.text.x = element_text(
        size = 9,
        colour = "transparent",
        margin = margin(b = 6)
      ),
      axis.text.y = element_blank(),
      legend.position = "none",
      plot.margin = margin(20, 0, 10, 2)
    )

  # Combine: magnitude | correlation | ocean brackets.
  plot <- p_diff + p_corr + p_basin +
    plot_layout(
      widths = c(1, 1, 0.10)
    )
  if (any(plot_data$figure_derived %in% TRUE)) {
    plot <- plot + plot_annotation(caption = "\u2020 Some official estimates were read from a published graph.")
  }
  plot
}

# Generate plot.
p_agreement <- plot_agreement_heatmap(overview$estimates)
p_agreement

# Export.
dir.create(overview$figure_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  file.path(overview$figure_dir, "agreement_heatmap.png"),
  plot = p_agreement,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

