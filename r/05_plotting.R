# Plotting functions for temporal genomic prediction

plot_unseen_accuracy <- function(
    evaluation_data,
    min_year = NULL,
    max_year = NULL,
    show_ci = FALSE
) {
  plot_data <- evaluation_data |>
    dplyr::filter(!is.na(accuracy_unseen))

  if (!is.null(min_year)) {
    plot_data <- dplyr::filter(plot_data, target_year >= min_year)
  }
  if (!is.null(max_year)) {
    plot_data <- dplyr::filter(plot_data, target_year <= max_year)
  }
  if (nrow(plot_data) == 0L) {
    stop("No unseen-bird accuracy values available to plot.")
  }

  if (show_ci) {

    ci_cols <- c("accuracy_unseen_ci_lower", "accuracy_unseen_ci_upper")
    if (!all(ci_cols %in% names(plot_data))) {
      stop("Bootstrap CI columns are missing from evaluation_data.")
    }
    if (!any(is.finite(plot_data$accuracy_unseen_ci_lower) &
             is.finite(plot_data$accuracy_unseen_ci_upper))) {
      stop("No bootstrap intervals available. Evaluate with n_boot > 0.")
    }
  }

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = target_year, y = accuracy_unseen, color = method)
  ) +
    ggplot2::geom_hline(
      yintercept = 0, linetype = "dashed", linewidth = 0.5,
      color = "grey60"
    ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::scale_x_continuous(breaks = sort(unique(plot_data$target_year))) +
    ggplot2::scale_color_brewer(palette = "Dark2") +
    ggplot2::labs(
      title = "Temporal genomic prediction accuracy",
      subtitle = "Birds not observed in the training period",
      x = "Prediction year",
      y = "Predictive correlation (Pearson r)",
      color = "Method"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    )

  if (show_ci) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = accuracy_unseen_ci_lower,
        ymax = accuracy_unseen_ci_upper
      ),
      width = 0.12, linewidth = 0.6, alpha = 0.75,
      na.rm = TRUE
    )
  }

  p
}


plot_overall_accuracy <- function(
    evaluation_data,
    min_year = NULL,
    max_year = NULL,
    show_ci = FALSE
) {
  plot_data <- evaluation_data |>
    dplyr::filter(!is.na(accuracy_overall))

  if (!is.null(min_year)) {
    plot_data <- dplyr::filter(plot_data, target_year >= min_year)
  }
  if (!is.null(max_year)) {
    plot_data <- dplyr::filter(plot_data, target_year <= max_year)
  }
  if (nrow(plot_data) == 0L) {
    stop("No overall accuracy values available to plot.")
  }

  if (show_ci) {

    ci_cols <- c("accuracy_overall_ci_lower", "accuracy_overall_ci_upper")
    if (!all(ci_cols %in% names(plot_data))) {
      stop("Bootstrap CI columns are missing from evaluation_data.")
    }
    if (!any(is.finite(plot_data$accuracy_overall_ci_lower) &
             is.finite(plot_data$accuracy_overall_ci_upper))) {
      stop("No bootstrap intervals available. Evaluate with n_boot > 0.")
    }
  }

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = target_year, y = accuracy_overall, color = method)
  ) +
    ggplot2::geom_hline(
      yintercept = 0, linetype = "dashed", linewidth = 0.5,
      color = "grey60"
    ) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::scale_x_continuous(breaks = sort(unique(plot_data$target_year))) +
    ggplot2::scale_color_brewer(palette = "Dark2") +
    ggplot2::labs(
      title = "Temporal genomic prediction accuracy",
      subtitle = "Overall accuracy including birds observed in the training period",
      x = "Prediction year",
      y = "Predictive correlation (Pearson r)",
      color = "Method"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    )

  if (show_ci) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = accuracy_unseen_ci_lower,
        ymax = accuracy_unseen_ci_upper
      ),
      width = 0.12, linewidth = 0.6, alpha = 0.75,
      na.rm = TRUE
    )
  }

  p
}


plot_relatedness_over_time <- function(
    relatedness_data,
    min_year = NULL,
    max_year = NULL
) {
  plot_data <- relatedness_data
  if (!is.null(min_year)) {
    plot_data <- dplyr::filter(plot_data, target_year >= min_year)
  }
  if (!is.null(max_year)) {
    plot_data <- dplyr::filter(plot_data, target_year <= max_year)
  }

  plot_data <- plot_data |>
    dplyr::select(target_year, mean_relatedness, precision_relatedness) |>
    tidyr::pivot_longer(
      cols = c(mean_relatedness, precision_relatedness),
      names_to = "metric", values_to = "value"
    ) |>
    dplyr::mutate(metric = factor(
      metric,
      levels = c("mean_relatedness", "precision_relatedness"),
      labels = c("Mean relatedness", "Precision")
    ))

  ggplot2::ggplot(plot_data, ggplot2::aes(x = target_year, y = value)) +
    ggplot2::geom_line(linewidth = 1, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.5, na.rm = TRUE) +
    ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 1) +
    ggplot2::scale_x_continuous(breaks = sort(unique(plot_data$target_year))) +
    ggplot2::labs(
      title = "Genomic relatedness to the training population over time",
      subtitle = "Unseen birds relative to birds in the training period",
      x = "Target year", y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    )
}

plot_relatedness_histogram_compare <- function(
    pheno_data,
    grm,
    train_years,
    compare_years = c(2011, 2020),
    unseen_only = TRUE,
    bins = 50,
    min_relatedness = NULL
) {
  if (length(compare_years) != 2L || anyNA(compare_years) ||
      anyDuplicated(compare_years)) {
    stop("compare_years must contain two different target years.")
  }
  if (length(bins) != 1L || is.na(bins) || bins < 1 || bins != as.integer(bins)) {
    stop("bins must be a positive integer.")
  }
  if (!is.null(min_relatedness) &&
      (length(min_relatedness) != 1L || !is.finite(min_relatedness))) {
    stop("min_relatedness must be NULL or a finite number.")
  }


  plot_data <- dplyr::bind_rows(lapply(compare_years, function(year) {
    extract_pairwise_relatedness(
      pheno_data = pheno_data,
      grm = grm,
      train_years = train_years,
      target_year = year,
      unseen_only = unseen_only,
      target_id = "first"
    )
  })) |>
    dplyr::filter(is.finite(relatedness)) |>
    dplyr::mutate(
      panel = paste0(target_year, " | Bird ringnr: ", ringnr),
      panel = factor(panel, levels = unique(panel))
    )

  if (nrow(plot_data) == 0L) {
    stop("No finite relatedness values available to plot.")
  }

  close_threshold <- if (is.null(min_relatedness)) 0.2 else min_relatedness
  summary_data <- plot_data |>
    dplyr::group_by(panel) |>
    dplyr::summarise(
      mean_relatedness = mean(relatedness),
      sd_relatedness = stats::sd(relatedness),
      var_relatedness = stats::var(relatedness),
      n_close = sum(relatedness >= close_threshold),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      precision_relatedness = dplyr::if_else(
        is.finite(var_relatedness) & var_relatedness > 0,
        1 / var_relatedness, NA_real_
      )
    )


  if (is.null(min_relatedness)) {
    hist_data <- plot_data
    x_range <- range(plot_data$relatedness)
    summary_data$label <- paste0(
      "Mean = ", sprintf("%.4f", summary_data$mean_relatedness), "\n",
      "SD = ", sprintf("%.4f", summary_data$sd_relatedness), "\n",
      "Precision = ", round(summary_data$precision_relatedness, 1)
    )
    plot_title <- "Genomic relatedness of individual target birds"
  } else {
    hist_data <- dplyr::filter(plot_data, relatedness >= min_relatedness)
    x_range <- c(min_relatedness, max(0.65, plot_data$relatedness))
    summary_data$label <- paste0(
      "Pairs >= ", format(min_relatedness), ": ", summary_data$n_close
    )
    plot_title <- "Close genomic relationships of individual target birds"
  }

  binwidth <- diff(x_range) / bins
  if (!is.finite(binwidth) || binwidth <= 0) {
    binwidth <- 0.01
  }

  p <- ggplot2::ggplot(hist_data, ggplot2::aes(x = relatedness)) +
    ggplot2::geom_histogram(
      binwidth = binwidth,
      boundary = if (is.null(min_relatedness)) 0 else min_relatedness,
      fill = "grey70", color = "white", linewidth = 0.15
    ) +
    ggplot2::geom_text(
      data = summary_data,
      ggplot2::aes(x = Inf, y = Inf, label = label),
      hjust = 1.08, vjust = 1.15, size = 3.3,
      inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(~ panel, nrow = 1, scales = "fixed", drop = FALSE) +
    ggplot2::labs(
      title = plot_title,
      subtitle = "Each panel shows one target bird against all training birds",
      x = "Genomic relatedness to training birds",
      y = "Number of training birds"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold")
    )

  if (is.null(min_relatedness)) {
    p <- p + ggplot2::geom_vline(
      data = summary_data,
      ggplot2::aes(xintercept = mean_relatedness),
      color = "red", linewidth = 0.7,
      inherit.aes = FALSE
    )
  } else {
    p <- p + ggplot2::coord_cartesian(xlim = x_range)
  }

  p
}

# Combined report figure for the three phenotypes

plot_temporal_unseen_accuracy <- function(
    evaluation_data,
    train_years,
    target_years
) {


  if (length(intersect(train_years, target_years)) > 0L) {
    stop("train_years and target_years must not overlap.")
  }

  plot_data <- evaluation_data |>
    dplyr::filter(
      target_year %in% target_years,
      !is.na(accuracy_unseen)
    ) |>
    dplyr::mutate(
      method = factor(method, levels = c("GBLUP", "BPCRR"))
    )

  if (nrow(plot_data) == 0) {
    stop("No unseen-bird accuracy values available to plot.")
  }

  method_colors <- c(
    "GBLUP" = "#5AA6E8",
    "BPCRR" = "#F26D5B"
  )

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = target_year,
      y = accuracy_unseen,
      color = method,
      group = method,
      linetype = method
    )
  ) +
    ggplot2::geom_line(
      linewidth = 0.9,
      na.rm = TRUE
    ) +
    ggplot2::facet_wrap(
      ~ trait,
      ncol = 1,
      scales = "fixed"
    ) +
    ggplot2::scale_color_manual(
      values = method_colors,
      labels = c("GAM", "BPCRR"),
      name = NULL
    ) +
    ggplot2::scale_linetype_manual(
      values = c(
        "GBLUP" = "solid",
        "BPCRR" = "dashed"
      ),
      labels = c("GAM", "BPCRR"),
      name = NULL
    ) +
    ggplot2::scale_x_continuous(
      breaks = seq(
        min(plot_data$target_year),
        max(plot_data$target_year),
        by = 2
      ),
      minor_breaks = seq(
        min(plot_data$target_year),
        max(plot_data$target_year),
        by = 1
      ),
      expand = ggplot2::expansion(add = 0.5)
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(-1, 1, by = 0.1),
      minor_breaks = seq(-1, 1, by = 0.05),
      expand = ggplot2::expansion(mult = c(0.03, 0.03))
    ) +
    ggplot2::labs(
      x = "Prediction year",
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
        size = 16,
        face = "bold",
        color = "#1F2937",
        hjust = 0
      ),

      panel.spacing.y = grid::unit(9, "mm"),

      panel.grid.major.x = ggplot2::element_line(
        color = "#E6E6E6",
        linewidth = 0.35
      ),
      panel.grid.minor.x = ggplot2::element_line(
        color = "#F0F0F0",
        linewidth = 0.25
      ),
      panel.grid.major.y = ggplot2::element_line(
        color = "#D7D7D7",
        linewidth = 0.45
      ),
      panel.grid.minor.y = ggplot2::element_line(
        color = "#EAEAEA",
        linewidth = 0.30,
        linetype = "dotted"
      ),

      axis.title.x = ggplot2::element_text(size = 14),
      axis.title.y = ggplot2::element_text(size = 14),
      axis.text.x = ggplot2::element_text(size = 13, color = "#374151"),
      axis.text.y = ggplot2::element_text(size = 13, color = "#374151"),

      axis.line = ggplot2::element_line(color = "#9CA3AF", linewidth = 0.4),
      panel.border = ggplot2::element_rect(
        color = "#BFC5CC",
        fill = NA,
        linewidth = 0.45
      ),

      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
}
