# ============================================================
# plot_VA_decomposition.R
#
# Plot the saved annual VA decomposition for one trait (2 x 2).
# Rows: GAM / BPCRR. Columns: Temporal / Full-data reference.
# Uses existing CSV results only; NO model fitting or posterior sampling.
# Run from project root: source("r/plot_VA_decomposition.R")
# ============================================================

library(dplyr)
library(ggplot2)

# Experiment settings -- match the completed VA runs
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
va_chunk_sizes <- c(mass = 50, tarsus = 250, wing = 250)

# Figure settings
trait <- "wing"             # "mass", "tarsus", or "wing"
target_group <- "all"       # "all" or "unseen"
use_pc_adjustment <- TRUE  # TRUE: rescale BPCRR; FALSE: original VA
figure_width_mm <- 160
figure_height_mm <- 135
va_dir <- "results/VA"
plot_dir <- "results/plots/report/VA"

if (!trait %in% names(va_chunk_sizes)) {
  stop("trait must be 'mass', 'tarsus', or 'wing'.")
}
if (!target_group %in% c("all", "unseen")) {
  stop("target_group must be 'all' or 'unseen'.")
}

# Locate the same saved run as plot_VA_combined.R. The full-data
# year range can vary, so match the fixed prefix and suffix.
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
    } else "",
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
    stop("Expected exactly one VA results folder for ", response,
         "; found ", length(matches), ".\n",
         "Check the experiment settings and results/VA folders.")
  }
  matches[[1L]]
}

result_dir <- find_va_results_dir(trait, va_chunk_sizes[[trait]])
decomp_file <- file.path(result_dir, "va_decomposition.csv")
if (!file.exists(decomp_file)) {
  stop("Missing saved decomposition: ", decomp_file,
       "\nThe VA sampling run must have saved decomposition results.")
}
decomp <- utils::read.csv(decomp_file, stringsAsFactors = FALSE)

required <- c("method", "fit_type", "group", "year", "VA_total",
              "VA_posterior_means", "VA_uncertainty")
if (!all(required %in% names(decomp))) {
  stop("Missing decomposition columns: ",
       paste(setdiff(required, names(decomp)), collapse = ", "))
}

plot_data <- decomp |>
  dplyr::filter(
    group == target_group,
    year %in% target_years,
    method %in% c("GBLUP", "BPCRR"),
    fit_type %in% c("train", "full")
  )

# Check that we have exactly one observation per panel/year.
if (nrow(plot_data) != 4L * length(target_years) ||
    anyDuplicated(plot_data[c("method", "fit_type", "year")])) {
  stop("Incomplete or duplicated decomposition results for the selected years.")
}
if (any(!is.finite(as.matrix(plot_data[c(
  "VA_total", "VA_posterior_means", "VA_uncertainty"
)])))) {
  stop("The saved decomposition contains non-finite values.")
}
if (any(abs(plot_data$VA_total - plot_data$VA_posterior_means -
            plot_data$VA_uncertainty) > 1e-6)) {
  stop("The saved variance components do not sum to VA_total.")
}
if (any(plot_data$VA_uncertainty < -1e-8) ||
    any(plot_data$VA_posterior_means < -1e-8)) {
  stop("The decomposition has negative components. Check the saved results.")
}

# Optional exploratory BPCRR adjustment, matching the exact-trace
# postprocess_VA_PC_adjustment.R script.
if (use_pc_adjustment) {
  coverage_file <- "results/tables/PCA_variance_coverage_verified.csv"
  if (!file.exists(coverage_file)) {
    stop("Missing exact PCA coverage: ", coverage_file,
         "\nRun r/postprocess_VA_PC_adjustment.R first.")
  }
  coverage <- utils::read.csv(coverage_file, stringsAsFactors = FALSE)
  match_row <- coverage[coverage$trait == trait, , drop = FALSE]
  if (nrow(match_row) != 1L ||
      !"exact_percent" %in% names(match_row)) {
    stop("No unique verified PCA coverage for ", trait)
  }
  p_explained <- match_row$exact_percent[[1L]] / 100
  if (!is.finite(p_explained) || p_explained <= 0 || p_explained > 1) {
    stop("Invalid PC variance fraction: ", p_explained)
  }
  bpcrr_rows <- plot_data$method == "BPCRR"
  for (column in c("VA_total", "VA_posterior_means", "VA_uncertainty")) {
    plot_data[[column]][bpcrr_rows] <-
      plot_data[[column]][bpcrr_rows] / p_explained
  }
  message(sprintf("BPCRR PC adjustment: %.2f%% coverage (x%.4f)",
                  100 * p_explained, 1 / p_explained))
}

# Small rounding errors in the sampled decomposition can be near zero.
plot_data$VA_uncertainty <- pmax(plot_data$VA_uncertainty, 0)
plot_data <- plot_data |>
  dplyr::mutate(
    method = factor(method, levels = c("GBLUP", "BPCRR"),
                    labels = c("GAM", "BPCRR")),
    fit_type = factor(fit_type, levels = c("train", "full"),
                      labels = c("Temporal model", "Full-data reference"))
  ) |>
  dplyr::arrange(method, fit_type, year)

# One shared y-axis scale starting at zero in ALL four panels.
# Choose a round tick interval, with five major y-axis labels.
nice_step <- function(x) {
  magnitude <- 10^floor(log10(x))
  options <- magnitude * c(1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
  min(options[options >= x])
}
step <- nice_step(max(plot_data$VA_total) * 1.04 / 4)
y_max <- 4 * step

component_colours <- c(
  "Variance of posterior means" = "#F26D5B",
  "Posterior variation" = "#5AA6E8"
)


plot_va_decomposition <- ggplot2::ggplot(plot_data, ggplot2::aes(x = year)) +
  # The uncertainty area runs from zero to U; the variance-of-means
  # area is stacked ABOVE it, ending exactly at the total VA.
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = 0, ymax = VA_uncertainty,
                 fill = "Posterior variation"),
    alpha = 0.82, colour = NA
  ) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = VA_uncertainty, ymax = VA_total,
                 fill = "Variance of posterior means"),
    alpha = 0.82, colour = NA
  ) +
  ggplot2::geom_line(
    ggplot2::aes(y = VA_total),
    linewidth = 0.9, colour = "#252525"
  ) +
  ggplot2::facet_grid(method ~ fit_type, scales = "fixed") +
  ggplot2::scale_fill_manual(
    values = component_colours,
    breaks = c("Variance of posterior means", "Posterior variation"),
    name = NULL
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(min(target_years), max(target_years), by = 2),
    minor_breaks = target_years,
    expand = ggplot2::expansion(add = 0.4)
  ) +
  ggplot2::scale_y_continuous(
    limits = c(0, y_max),
    breaks = seq(0, y_max, by = step),
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::labs(x = "Observation year", y = expression(V[A])) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = ggplot2::element_text(size = 14),
    legend.key.width = grid::unit(10, "mm"),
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
    panel.grid.major.x = ggplot2::element_line(
      colour = "#E6E6E6", linewidth = 0.35
    ),
    panel.grid.minor.x = ggplot2::element_line(
      colour = "#F0F0F0", linewidth = 0.25
    ),
    panel.grid.major.y = ggplot2::element_line(
      colour = "#D7D7D7", linewidth = 0.45
    ),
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

print(plot_va_decomposition)

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
plot_name <- paste0(
  "VA_decomposition_", trait, "_", target_group,
  if (use_pc_adjustment) "_PC_adjusted" else ""
)
for (extension in c("pdf", "png")) {
  ggplot2::ggsave(
    filename = file.path(plot_dir, paste0(plot_name, ".", extension)),
    plot = plot_va_decomposition,
    width = figure_width_mm,
    height = figure_height_mm,
    units = "mm",
    dpi = 300,
    bg = "white"
  )
}
message("VA decomposition figures saved to: ", plot_dir)
