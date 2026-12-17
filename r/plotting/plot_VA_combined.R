# ============================================================
# plot_VA_combined.R
#
# Plot annual VA for all three traits, GAM and BPCRR (3 x 2).
# Reads saved summaries only; does not fit or sample INLA models.
# Run from the project root: source("r/plot_VA_combined.R")
# ============================================================

library(dplyr)
library(ggplot2)

# Experiment settings (match the completed VA runs)
random_seed <- 2
sys_name <- "helgeland"
testing_n <- NULL
analysis_version <- "v1"
train_years <- 1998:2010
target_years <- 2011:2020
n_pcs_model <- 1500
pc_prior <- "inla_default"
varA_prior <- NULL
n_va_samples <- 1500

# Body mass was sampled in chunks of 50; tarsus and wing in chunks of 250.
va_chunk_sizes <- c(mass = 50, tarsus = 250, wing = 250)

# Figure settings
target_group <- "all"  # Or "all"
use_pc_adjustment <- TRUE  # FALSE: original VA; TRUE: approximately PC-adjusted BPCRR VA
figure_width_mm <- 160
figure_height_mm <- 160
va_dir <- "results/VA"
plot_dir <- "results/plots/report/VA"

# Locate each run using the same naming convention as plot_VA_report.R.
find_va_results_dir <- function(response, chunk_size) {
  testing_tag <- if (is.null(testing_n)) {
    "all"
  } else {
    paste0("n", testing_n, "_seed", random_seed)
  }
  run_tag <- paste(sys_name, response, testing_tag, analysis_version, sep = "_")

  prefix <- paste0(
    run_tag,
    "_train", min(train_years), "-", max(train_years),
    "_target", min(target_years), "-", max(target_years),
    "_full"
  )
  suffix <- paste0(
    "_nPCs", n_pcs_model,
    "_prior_", pc_prior,
    if (pc_prior == "fixed") {
      paste0("_varA", gsub("\\.", "p", as.character(varA_prior)))
    } else {
      ""
    },
    "_nsamp", n_va_samples,
    "_chunk", chunk_size,
    "_seed", random_seed,
    "_groups_v2"
  )

  candidates <- list.dirs(va_dir, recursive = FALSE, full.names = TRUE)
  matches <- candidates[
    startsWith(basename(candidates), prefix) &
      endsWith(basename(candidates), suffix)
  ]
  if (length(matches) != 1L) {
    stop(
      "Expected one VA results folder for ", response,
      ", found ", length(matches), ". Check n_pcs_model, ",
      "n_va_samples and va_chunk_sizes.\n",
      if (length(matches)) paste(matches, collapse = "\n") else ""
    )
  }
  matches[[1L]]
}

# Read the three completed annual summary tables.
trait_names <- c(mass = "Body mass", tarsus = "Tarsus length", wing = "Wing length")
summary_tables <- lapply(names(trait_names), function(response) {
  result_dir <- find_va_results_dir(response, va_chunk_sizes[[response]])
  summary_name <- if (use_pc_adjustment) {
    "va_summary_PC_adjusted.csv"
  } else {
    "va_summary.csv"
  }
  summary_file <- file.path(result_dir, summary_name)
  if (!file.exists(summary_file)) {
    stop(
      "VA summary not found: ", summary_file,
      if (use_pc_adjustment) {
        "\nRun source(\"r/postprocess_VA_PC_adjustment.R\") first."
      } else {
        ""
      }
    )
  }
  message("Loading ", trait_names[[response]], ": ", summary_file)
  data <- utils::read.csv(summary_file, stringsAsFactors = FALSE)
  data$trait <- trait_names[[response]]
  data
})
va_summary <- dplyr::bind_rows(summary_tables)

required_columns <- c(
  "trait", "method", "fit_type", "group", "year",
  "VA_mean", "VA_lower", "VA_upper"
)
if (!all(required_columns %in% names(va_summary))) {
  stop("VA summaries are missing columns: ",
       paste(setdiff(required_columns, names(va_summary)), collapse = ", "))
}

# The same years and y scale are used for both methods within each trait.
plot_data <- va_summary |>
  dplyr::filter(
    group == target_group,
    year %in% target_years,
    method %in% c("GBLUP", "BPCRR"),
    fit_type %in% c("train", "full")
  ) |>
  dplyr::mutate(
    trait = factor(trait, levels = unname(trait_names)),
    method = factor(method, levels = c("GBLUP", "BPCRR"),
                    labels = c("GAM", "BPCRR")),
    fit_type = factor(fit_type, levels = c("train", "full"))
  ) |>
  dplyr::arrange(trait, method, fit_type, year)

if (anyDuplicated(plot_data[c("trait", "method", "fit_type", "year")])) {
  stop("Duplicate trait/method/fit/year rows in the saved VA summaries.")
}
expected_rows <- length(trait_names) * 2L * 2L * length(target_years)
if (nrow(plot_data) != expected_rows ||
    any(!is.finite(plot_data$VA_mean) |
        !is.finite(plot_data$VA_lower) |
        !is.finite(plot_data$VA_upper))) {
  stop("Incomplete or non-finite VA estimates. Check each saved summary.")
}

method_colors <- c("GAM" = "#5AA6E8", "BPCRR" = "#F26D5B")
fit_lines <- c("train" = "solid", "full" = "dashed")
fit_labels <- c("train" = "Temporal model", "full" = "Full-data reference")

plot_va_combined <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = year, y = VA_mean, group = interaction(method, fit_type))
) +
  # Reference interval first, lighter than the temporal interval.
  ggplot2::geom_ribbon(
    data = dplyr::filter(plot_data, fit_type == "full"),
    ggplot2::aes(ymin = VA_lower, ymax = VA_upper, fill = method),
    alpha = 0.07, colour = NA, show.legend = FALSE
  ) +
  ggplot2::geom_ribbon(
    data = dplyr::filter(plot_data, fit_type == "train"),
    ggplot2::aes(ymin = VA_lower, ymax = VA_upper, fill = method),
    alpha = 0.16, colour = NA, show.legend = FALSE
  ) +
  ggplot2::geom_line(
    ggplot2::aes(colour = method, linetype = fit_type),
    linewidth = 0.95
  ) +
  ggplot2::facet_grid(trait ~ method, scales = "free_y") +
  ggplot2::scale_colour_manual(values = method_colors, guide = "none") +
  ggplot2::scale_fill_manual(values = method_colors, guide = "none") +
  ggplot2::scale_linetype_manual(
    values = fit_lines,
    breaks = names(fit_lines),
    labels = fit_labels,
    name = NULL,
    guide = ggplot2::guide_legend(
      override.aes = list(colour = "#4B5563", linewidth = 0.95)
    )
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(min(target_years), max(target_years), by = 2),
    minor_breaks = target_years,
    expand = ggplot2::expansion(add = 0.4)
  ) +
  ggplot2::scale_y_continuous(
    # Three major tick labels per trait (shared across GAM and BPCRR).
    # Tarsus has a smaller numerical scale than body mass and wing length.
    breaks = function(limits) {
      if (max(limits) < 0.6) {
        c(0.20, 0.30, 0.40)
      } else {
        c(1.0, 1.5, 2.0)
      }
    },
    labels = function(x) {
      if (all(x < 0.6)) sprintf("%.2f", x) else sprintf("%.1f", x)
    },
    expand = ggplot2::expansion(mult = c(0.04, 0.04))
  ) +
  ggplot2::labs(x = "Observation year", y = expression(V[A])) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = ggplot2::element_text(size = 14),
    legend.key.width = grid::unit(15, "mm"),
    legend.key.height = grid::unit(4, "mm"),
    legend.spacing.x = grid::unit(2, "mm"),
    legend.margin = ggplot2::margin(0, 0, 3, 0),
    strip.background = ggplot2::element_blank(),
    strip.text.x = ggplot2::element_text(
      size = 16, face = "bold", colour = "#1F2937"
    ),
    strip.text.y = ggplot2::element_text(
      size = 14, face = "plain", colour = "#1F2937"
    ),
    panel.spacing.x = grid::unit(5, "mm"),
    panel.spacing.y = grid::unit(8, "mm"),
    panel.grid.major.x = ggplot2::element_line(colour = "#E6E6E6", linewidth = 0.35),
    panel.grid.minor.x = ggplot2::element_line(colour = "#F0F0F0", linewidth = 0.25),
    panel.grid.major.y = ggplot2::element_line(colour = "#D7D7D7", linewidth = 0.45),
    panel.grid.minor.y = ggplot2::element_line(
      colour = "#EAEAEA", linewidth = 0.30, linetype = "dotted"
    ),
    axis.title.x = ggplot2::element_text(size = 14),
    axis.title.y = ggplot2::element_text(size = 14),
    axis.text.x = ggplot2::element_text(size = 13, colour = "#374151"),
    axis.text.y = ggplot2::element_text(size = 13, colour = "#374151"),
    axis.line = ggplot2::element_line(colour = "#9CA3AF", linewidth = 0.4),
    panel.border = ggplot2::element_rect(
      colour = "#BFC5CC", fill = NA, linewidth = 0.45
    ),
    plot.margin = ggplot2::margin(8, 9, 8, 8)
  )

print(plot_va_combined)

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
plot_name <- paste0(
  "annual_VA_", target_group, "_combined",
  if (use_pc_adjustment) "_PC_adjusted" else ""
)

for (extension in c("pdf", "png")) {
  ggplot2::ggsave(
    file.path(plot_dir, paste0(plot_name, ".", extension)),
    plot = plot_va_combined,
    width = figure_width_mm,
    height = figure_height_mm,
    units = "mm",
    dpi = 300,
    bg = "white"
  )
}
message("Combined VA figures saved to: ", plot_dir)
