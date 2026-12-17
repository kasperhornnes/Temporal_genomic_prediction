# ============================================================
# plot_rolling_prediction_report.R
#
# Create the three-trait rolling prediction accuracy figure
# using SAVED results only. No model fitting or re-evaluation.
#
# Run from the project root:
# source("scripts/plot_rolling_prediction_report.R")
# ============================================================

library(ggplot2)
source("r/plotting/helper_rolling_report.R")

# Experiment settings: must match the completed rolling runs
sys_name <- "helgeland"
traits <- c("mass", "tarsus", "wing")
trait_labels <- c(
  mass = "Body mass",
  tarsus = "Tarsus length",
  wing = "Wing length"
)
testing_tag <- "all"
analysis_version <- "v1"

training_window <- 7
first_year <- 1998
last_target_year <- 2020
n_pcs_model <- 1000
pc_prior <- "inla_default"
plot_max_horizon <- 10

# Figure settings: same dimensions as the forward/backward plot
figure_width_mm <- 160
figure_height_mm <- 190

results_dir <- file.path("results", "rolling_prediction")
plot_dir <- file.path("results", "plots", "report", "rolling")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Load one saved horizon-summary table per trait.
# These are created by Rolling_prediction.R after the fits finish.
all_results <- vector("list", length(traits))

for (i in seq_along(traits)) {
  trait <- traits[i]
  run_tag <- paste(sys_name, trait, testing_tag, analysis_version, sep = "_")
  rolling_tag <- paste0(
    run_tag,
    "_train", training_window,
    "_from", first_year,
    "_to", last_target_year,
    "_nPCs", n_pcs_model,
    "_", pc_prior
  )
  summary_file <- file.path(
    results_dir, rolling_tag, "accuracy_by_horizon.csv"
  )

  if (!file.exists(summary_file)) {
    stop("Missing saved rolling result: ", summary_file,
         "\nCheck that the rolling experiment finished for ", trait, ".")
  }

  summary <- utils::read.csv(summary_file, stringsAsFactors = FALSE)
  required_columns <- c(
    "method", "horizon", "mean_accuracy", "sd_accuracy", "n_windows"
  )
  if (!all(required_columns %in% names(summary))) {
    stop("Missing required columns in ", summary_file)
  }
  summary$trait <- unname(trait_labels[[trait]])
  all_results[[i]] <- summary
}

accuracy_data <- do.call(rbind, all_results)

# Warn if any method/horizon is missing, or has too few windows for SD.
for (trait in unname(trait_labels)) {
  for (method in c("GBLUP", "BPCRR")) {
    subset_data <- accuracy_data[
      accuracy_data$trait == trait & accuracy_data$method == method &
        accuracy_data$horizon %in% seq_len(plot_max_horizon),
      , drop = FALSE
    ]
    missing_horizons <- setdiff(seq_len(plot_max_horizon), subset_data$horizon)
    if (length(missing_horizons)) {
      warning(trait, " / ", method, ": missing horizons ",
              paste(missing_horizons, collapse = ", "))
    }
    if (any(!is.finite(subset_data$sd_accuracy))) {
      warning(trait, " / ", method,
              ": some horizons have no finite SD; their error bars are omitted.")
    }
  }
}

# Plot mean ± 1 SD: three vertically stacked panels.
plot_rolling <- plot_rolling_report(
  accuracy_data = accuracy_data,
  max_horizon = plot_max_horizon
)

print(plot_rolling)

# Save a vector PDF for Overleaf and a PNG for inspection.
plot_name <- paste0(
  "rolling_accuracy_mean_sd_train", training_window,
  "_horizon", plot_max_horizon
)

ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".pdf")),
  plot = plot_rolling,
  width = figure_width_mm,
  height = figure_height_mm,
  units = "mm",
  bg = "white"
)

ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".png")),
  plot = plot_rolling,
  width = figure_width_mm,
  height = figure_height_mm,
  units = "mm",
  dpi = 300,
  bg = "white"
)

utils::write.csv(
  accuracy_data,
  file.path(plot_dir, paste0(plot_name, "_summary.csv")),
  row.names = FALSE
)

message("Rolling report figures saved to: ", plot_dir)
