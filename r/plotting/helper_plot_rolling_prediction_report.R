# ============================================================
# 08_rolling_report.R
#
# Plot rolling-window genomic prediction accuracy for the
# thesis/report using mean +/- 1 SD ribbons.
#
# Style goal:
# - same general look and text scale as the other report plots
# - clean mean lines
# - light uncertainty ribbons
# - no points and no error bars
# ============================================================

plot_rolling_report <- function(accuracy_data, max_horizon = 10) {
  required_columns <- c(
    "trait", "method", "horizon", "mean_accuracy", "sd_accuracy", "n_windows"
  )
  missing_columns <- setdiff(required_columns, names(accuracy_data))
  if (length(missing_columns) > 0L) {
    stop("Missing columns: ", paste(missing_columns, collapse = ", "))
  }

  plot_data <- accuracy_data[
    is.finite(accuracy_data$mean_accuracy) &
      is.finite(accuracy_data$horizon) &
      accuracy_data$horizon >= 1 &
      accuracy_data$horizon <= max_horizon,
    , drop = FALSE
  ]
  if (nrow(plot_data) == 0L) {
    stop("No rolling-window accuracy values available to plot.")
  }

  plot_data$trait <- factor(
    plot_data$trait,
    levels = c("Body mass", "Tarsus length", "Wing length")
  )
  plot_data$method <- factor(plot_data$method, levels = c("GBLUP", "BPCRR"))
  if (anyNA(plot_data$trait) || anyNA(plot_data$method)) {
    stop("Unexpected trait or method name in accuracy_data.")
  }
  if (anyDuplicated(plot_data[c("trait", "method", "horizon")])) {
    stop("Duplicate trait/method/horizon combinations in accuracy_data.")
  }

  plot_data$sd_lower <- plot_data$mean_accuracy - plot_data$sd_accuracy
  plot_data$sd_upper <- plot_data$mean_accuracy + plot_data$sd_accuracy

  # Same line colours as the report accuracy plots.
  method_colors <- c("GBLUP" = "#5AA6E8", "BPCRR" = "#F26D5B")
  method_lines  <- c("GBLUP" = "solid",  "BPCRR" = "dashed")
  method_labels <- c("GBLUP" = "GAM",    "BPCRR" = "BPCRR")

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = horizon,
      y = mean_accuracy,
      color = method,
      fill = method,
      linetype = method,
      group = method
    )
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = sd_lower, ymax = sd_upper),
      alpha = 0.12,
      colour = NA,
      show.legend = FALSE,
      na.rm = TRUE
    ) +
    ggplot2::geom_line(
      linewidth = 1.0,
      na.rm = TRUE
    ) +
    ggplot2::facet_wrap(
      ~ trait,
      ncol = 1,
      scales = "fixed",
      drop = FALSE
    ) +
    ggplot2::scale_color_manual(
      values = method_colors,
      breaks = names(method_colors),
      labels = method_labels,
      name = NULL
    ) +
    ggplot2::scale_fill_manual(
      values = method_colors,
      breaks = names(method_colors),
      labels = method_labels,
      guide = "none"
    ) +
    ggplot2::scale_linetype_manual(
      values = method_lines,
      breaks = names(method_lines),
      labels = method_labels,
      name = NULL
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq_len(max_horizon),
      minor_breaks = NULL,
      limits = c(1, max_horizon),
      expand = ggplot2::expansion(mult = c(0.02, 0.02))
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(-1, 1, by = 0.1),
      minor_breaks = seq(-1, 1, by = 0.05),
      expand = ggplot2::expansion(mult = c(0.04, 0.04))
    ) +
    ggplot2::labs(
      x = "Prediction horizon (years)",
      y = "Prediction accuracy"
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.text = ggplot2::element_text(size = 14),
      legend.key.width = grid::unit(18, "mm"),
      legend.margin = ggplot2::margin(b = 4),

      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        size = 16, face = "bold", color = "#1F2937", hjust = 0
      ),
      panel.spacing.y = grid::unit(9, "mm"),

      panel.grid.major.x = ggplot2::element_line(
        color = "#E6E6E6", linewidth = 0.35
      ),
      panel.grid.minor.x = ggplot2::element_line(
        color = "#F0F0F0", linewidth = 0.25
      ),
      panel.grid.major.y = ggplot2::element_line(
        color = "#D7D7D7", linewidth = 0.45
      ),
      panel.grid.minor.y = ggplot2::element_line(
        color = "#EAEAEA", linewidth = 0.30, linetype = "dotted"
      ),

      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      axis.text.x = ggplot2::element_text(size = 13, color = "#374151"),
      axis.text.y = ggplot2::element_text(size = 13, color = "#374151"),
      axis.line = ggplot2::element_line(color = "#9CA3AF", linewidth = 0.4),
      panel.border = ggplot2::element_rect(
        color = "#BFC5CC", fill = NA, linewidth = 0.45
      ),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
}
