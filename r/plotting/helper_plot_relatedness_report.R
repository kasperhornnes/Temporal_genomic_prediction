# ============================================================
# 07_relatedness_report.R
#
# Calculate and plot genomic relatedness to the training
# population for the thesis report.
# ============================================================

calculate_relatedness_report <- function(
    pheno_data,
    grm,
    train_years,
    target_years,
    example_years = c(min(target_years), max(target_years)),
    threshold_low = 0.20,
    threshold_high = 0.40
) {
  if (length(intersect(train_years, target_years)) > 0L) {
    stop("Training and target years must not overlap.")
  }
  if (length(example_years) != 2L ||
      anyDuplicated(example_years) ||
      !all(example_years %in% target_years)) {
    stop("example_years must contain two different target years.")
  }

  needed <- c("ringnr", "id1", "year_num", "y")
  if (!all(needed %in% names(pheno_data))) {
    stop("Missing phenotype columns: ",
         paste(setdiff(needed, names(pheno_data)), collapse = ", "))
  }
  if (is.null(rownames(grm)) || is.null(colnames(grm))) {
    stop("The GRM must have row and column names.")
  }

  # Training birds have at least one phenotype in the training years.
  train_rows <- !is.na(pheno_data$y) &
    pheno_data$year_num %in% train_years
  training_ids <- unique(as.character(pheno_data$id1[train_rows]))
  training_birds <- unique(as.character(pheno_data$ringnr[train_rows]))

  train_idx <- match(training_ids, rownames(grm))
  if (!length(training_ids) || anyNA(train_idx)) {
    stop("Training birds are missing from phenotypes or GRM.")
  }

  annual_list <- vector("list", length(target_years))
  threshold_list <- vector("list", length(target_years))
  examples <- list()

  for (i in seq_along(target_years)) {
    year <- target_years[i]

    # Each genotyped bird is counted once per year; exclude birds observed
    # during training to match the unseen-bird prediction evaluation.
    target_rows <- !is.na(pheno_data$y) &
      pheno_data$year_num == year &
      !(as.character(pheno_data$ringnr) %in% training_birds)

    target_birds <- unique(
      pheno_data[target_rows, c("ringnr", "id1"), drop = FALSE]
    )
    if (nrow(target_birds) == 0L) {
      stop("No unseen target birds for year ", year)
    }

    target_idx <- match(
      as.character(target_birds$id1),
      colnames(grm)
    )
    if (anyNA(target_idx)) {
      stop("Target birds are missing from GRM in year ", year)
    }

    # Rows = training birds, columns = unseen target birds.
    relationships <- as.matrix(
      grm[train_idx, target_idx, drop = FALSE]
    )
    if (any(!is.finite(relationships))) {
      stop("Non-finite GRM values in year ", year)
    }

    max_rel <- apply(relationships, 2L, max)
    n_low <- colSums(relationships > threshold_low)
    n_high <- colSums(relationships > threshold_high)

    annual_list[[i]] <- data.frame(
      year = year,
      n_target = length(max_rel),
      median_max = stats::median(max_rel)
    )

    threshold_list[[i]] <- data.frame(
      year = rep(year, 2L),
      threshold = c(
        paste0("GRM > ", sprintf("%.2f", threshold_low)),
        paste0("GRM > ", sprintf("%.2f", threshold_high))
      ),
      percentage = 100 * c(mean(n_low > 0), mean(n_high > 0))
    )

    if (year %in% example_years) {
      # Most connected: most training birds with GRM > threshold_low.
      # Ties: largest maximum GRM; then ring number.
      chosen <- order(
        -n_low, -max_rel, as.character(target_birds$ringnr)
      )[1L]

      examples[[as.character(year)]] <- list(
        year = year,
        ringnr = as.character(target_birds$ringnr[chosen]),
        n_close = n_low[chosen],
        relatedness = as.numeric(relationships[, chosen])
      )
    }
  }

  annual <- do.call(rbind, annual_list)
  thresholds <- do.call(rbind, threshold_list)
  threshold_levels <- c(
    paste0("GRM > ", sprintf("%.2f", threshold_low)),
    paste0("GRM > ", sprintf("%.2f", threshold_high))
  )
  thresholds$threshold <- factor(
    thresholds$threshold,
    levels = threshold_levels
  )

  example_birds <- do.call(rbind, lapply(examples, function(x) {
    data.frame(
      year = x$year,
      ringnr = x$ringnr,
      n_close = x$n_close
    )
  }))

  list(
    annual = annual,
    thresholds = thresholds,
    examples = examples,
    example_birds = example_birds
  )
}


# Match the sizing, axis text, grid and panel borders used by
# plot_temporal_unseen_accuracy() in 05_plotting.R.
make_relatedness_report_theme <- function() {
  ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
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
      axis.text.x = ggplot2::element_text(
        size = 13, color = "#374151"
      ),
      axis.text.y = ggplot2::element_text(
        size = 13, color = "#374151"
      ),
      axis.line = ggplot2::element_line(
        color = "#9CA3AF", linewidth = 0.4
      ),
      panel.border = ggplot2::element_rect(
        color = "#BFC5CC", fill = NA, linewidth = 0.45
      ),
      # Standalone A/B/C/D letters, above the plotting region.
      plot.tag = ggplot2::element_text(
        size = 16, face = "bold", color = "#1F2937"
      ),
      plot.tag.position = "topright",
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
}


plot_relatedness_report <- function(
    relatedness_data,
    target_years,
    example_years = c(min(target_years), max(target_years)),
    threshold_low = 0.20,
    color_main = "#5AA6E8",
    color_second = "#F26D5B",
    color_bars = "#5AA6E8"
) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Install 'patchwork' once with install.packages('patchwork').")
  }

  annual <- relatedness_data$annual
  thresholds <- relatedness_data$thresholds
  examples <- relatedness_data$examples

  report_theme <- make_relatedness_report_theme()
  year_breaks <- sort(unique(c(
    min(target_years),
    seq(min(target_years), max(target_years), by = 3),
    max(target_years)
  )))

  # A: Median of each target bird's strongest training relationship.
  p_a <- ggplot2::ggplot(
    annual, ggplot2::aes(x = year, y = median_max)
  ) +
    ggplot2::geom_line(color = color_main, linewidth = 0.9) +
    ggplot2::scale_x_continuous(
      breaks = year_breaks,
      expand = ggplot2::expansion(add = 0.4)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA),
      breaks = seq(0, 0.6, by = 0.1),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::labs(
      tag = "A",
      x = "Target year",
      y = "Median max. relatedness"
    ) +
    report_theme

  # B: Percentage with at least one close training relative.
  threshold_levels <- levels(thresholds$threshold)
  threshold_colors <- stats::setNames(
    c(color_main, color_second), threshold_levels
  )
  threshold_linetypes <- stats::setNames(
    c("solid", "dashed"), threshold_levels
  )

  p_b <- ggplot2::ggplot(
    thresholds,
    ggplot2::aes(
      x = year, y = percentage,
      color = threshold, linetype = threshold
    )
  ) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_color_manual(
      values = threshold_colors, name = NULL
    ) +
    ggplot2::scale_linetype_manual(
      values = threshold_linetypes, name = NULL
    ) +
    ggplot2::scale_x_continuous(
      breaks = year_breaks,
      expand = ggplot2::expansion(add = 0.4)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, 20),
      labels = function(x) paste0(x, "%")
    ) +
    ggplot2::labs(
      tag = "B",
      x = "Target year",
      y = "Target birds (%)"
    ) +
    report_theme +
    ggplot2::theme(
      legend.position = c(0.97, 0.97),
      legend.justification = c(1, 1),
      legend.direction = "vertical",
      legend.background = ggplot2::element_rect(
        fill = "white", color = "#BFC5CC", linewidth = 0.35
      ),
      legend.key = ggplot2::element_rect(fill = "white", color = NA),
      legend.key.width = grid::unit(12, "mm"),
      legend.key.height = grid::unit(4.5, "mm"),
      legend.text = ggplot2::element_text(size = 9),
      legend.margin = ggplot2::margin(3, 5, 3, 5)
    )

  # C/D: Same histogram bins and same axes for both example birds.
  ex1 <- examples[[as.character(example_years[1L])]]
  ex2 <- examples[[as.character(example_years[2L])]]
  if (is.null(ex1) || is.null(ex2)) {
    stop("The two example birds are missing from relatedness_data.")
  }

  binwidth <- 0.025
  example_rel <- c(ex1$relatedness, ex2$relatedness)
  close_rel <- example_rel[example_rel > threshold_low]
  right_x <- max(
    0.70,
    ceiling(max(c(close_rel, threshold_low)) / 0.05) * 0.05
  )
  bin_edges <- seq(threshold_low, right_x + binwidth, by = binwidth)

  make_bins <- function(example) {
    vals <- example$relatedness[
      example$relatedness > threshold_low
    ]
    if (!length(vals)) {
      return(data.frame(
        x = head(bin_edges, -1L) + binwidth / 2,
        n = rep(0L, length(bin_edges) - 1L)
      ))
    }

    hist_data <- graphics::hist(
      vals, breaks = bin_edges, right = FALSE,
      include.lowest = TRUE, plot = FALSE
    )
    data.frame(x = hist_data$mids, n = hist_data$counts)
  }

  bars1 <- make_bins(ex1)
  bars2 <- make_bins(ex2)
  max_bar <- max(1L, bars1$n, bars2$n)
  y_max <- 1.1 * max_bar
  y_breaks <- pretty(c(0, max_bar), n = 4)

  make_bird_plot <- function(example, bars, tag) {
    p <- ggplot2::ggplot(
      bars, ggplot2::aes(x = x, y = n)
    ) +
      ggplot2::geom_col(
        width = 0.91 * binwidth, fill = color_bars
      ) +
      ggplot2::scale_x_continuous(
        breaks = seq(threshold_low, right_x, by = 0.1),
        expand = ggplot2::expansion(mult = c(0, 0))
      ) +
      ggplot2::scale_y_continuous(
        limits = c(0, NA),
        breaks = function(x) pretty(x, n = 6),
        expand = expansion(mult = c(0, 0.05))
      ) +
      ggplot2::coord_cartesian(
        xlim = c(threshold_low, right_x),
        ylim = c(0, y_max)
      ) +
      ggplot2::labs(
        tag = tag,
        x = "Genomic relatedness",
        y = "Training birds"
      ) +
      report_theme

    if (example$n_close == 0L) {
      p <- p + ggplot2::annotate(
        "text",
        x = (threshold_low + right_x) / 2,
        y = max_bar * 0.55,
        label = "No close relatives",
        size = 4.0, color = "#374151"
      )
    }
    p
  }

  p_c <- make_bird_plot(ex1, bars1, "C")
  p_d <- make_bird_plot(ex2, bars2, "D")

  patchwork::wrap_plots(
    p_a, p_b, p_c, p_d,
    ncol = 2, widths = c(1, 1), heights = c(1, 1)
  )
}
