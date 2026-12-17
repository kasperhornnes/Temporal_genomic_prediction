# Rolling-window genomic prediction
# Fit GBLUP and BPCRR on seven-year windows and evaluate all later years.

# Setup
library(INLA)
library(dplyr)
library(data.table)
library(MCMCglmm)
library(HDInterval)
library(ggplot2)
library(tidyr)

source("r/func.R")
source("r/01_prepare_data.R")
source("r/02_make_pcs.R")
source("r/02_make_grm.R")
source("r/03_bpcrr.R")
source("r/03_gblup.R")
source("r/04_evaluation.R")

# Experiment settings
random_seed <- 2
set.seed(random_seed)

response_colname <- "body_mass"
response <- "mass"

# response_colname <- "thr_tarsus"
# response <- "tarsus"

# response_colname <- "thr_wing"
# response <- "wing"

# Helgeland islands
isls <- c(20, 22, 23, 24, 26, 27, 28, 33, 331, 332, 34, 35, 38)
sys_name <- "helgeland"

# Southern islands
# isls <- c(60, 61, 63, 67, 68)
# sys_name <- "southern"

# Helgeland and southern islands together
# isls <- c(
#   20, 22, 23, 24, 26, 27, 28, 33, 331, 332, 34, 35, 38,
#   60, 61, 63, 67, 68
# )
# sys_name <- "all"

# NULL uses all available observations.
testing_n <- NULL

n_pcs_available <- 1000
n_pcs_model <- 1000
pc_prior <- "inla_default"  # "inla_default" or "fixed"
varA_prior <- NULL          # For a fixed prior, body mass: 5.2 * 0.3

training_window <- 7
first_year <- 1998
last_target_year <- 2020
plot_max_horizon <- 10

# The main result is variation across training windows, not bootstrap intervals.
n_boot <- 0
save_plots <- FALSE

# Cache and result paths
cache_dir <- "results/cache"
force_refit <- FALSE
fit_missing_models <- TRUE

# Increase when changing the data, QC settings, or LD-pruning rules.
analysis_version <- "v1"
testing_tag <- if (is.null(testing_n)) {
  "all"
} else {
  paste0("n", testing_n, "_seed", random_seed)
}
run_tag <- paste(sys_name, response, testing_tag, analysis_version, sep = "_")

qc_dir <- file.path("data", "qc_runs", run_tag)
pcs_dir <- file.path("data", "bpcrr_pca", run_tag)
grm_dir <- file.path("data", "grm_runs", run_tag)

# Keep rolling results separate for different years and BPCRR settings.
rolling_tag <- paste0(
  run_tag,
  "_train", training_window,
  "_from", first_year,
  "_to", last_target_year,
  "_nPCs", n_pcs_model,
  "_", pc_prior
)
if (pc_prior == "fixed") {
  rolling_tag <- paste0(rolling_tag, "_varA", gsub("\\.", "p", as.character(varA_prior)))
}

results_dir <- file.path("results", "rolling_prediction", rolling_tag)
checkpoint_dir <- file.path(results_dir, "checkpoints")
plot_dir <- file.path("results", "plots", "understanding", "rolling_prediction", rolling_tag)

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

pheno_file <- "data/AdultMorphology_20241117.csv"
orig_geno_files <- paste0(
  "data/combined_200k_70k_sparrow_genotype_data/",
  "combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05",
  c(".map", ".ped", ".fam", ".bim", ".bed")
)

# Prepare data
prepared_file <- file.path(cache_dir, paste0("prepared_", run_tag, ".rds"))

prepared <- load_or_run(
  file = prepared_file,
  force = force_refit,
  fun = function() {
    prepare_data(
      pheno_file = pheno_file,
      orig_geno_files = orig_geno_files,
      islands = isls,
      sys_name = sys_name,
      froh_file = "data/FROH2.5_helgeland.txt",
      response_colname = response_colname,
      response = response,
      testing = testing_n,
      qc_dir = qc_dir
    )
  }
)

pheno_data <- prepared$pheno_data

# Construct PCs and GRM
pcs_file <- file.path(
  cache_dir, paste0("pcs_", run_tag, "_nPCs_max=", n_pcs_available, ".rds")
)

pcs <- load_or_run(
  file = pcs_file,
  force = force_refit,
  fun = function() {
    make_bpcrr_pcs(
      prepared = prepared,
      n_pcs = n_pcs_available,
      out_dir = pcs_dir
    )
  }
)

grm_file <- file.path(cache_dir, paste0("grm_", run_tag, "_LDpruned.rds"))

grm <- load_or_run(
  file = grm_file,
  force = force_refit,
  fun = function() {
    make_analysis_grm(
      prepared = prepared,
      bfile = pcs$pruned_bfile,
      out_dir = grm_dir
    )
  }
)

# Define rolling training and evaluation years
if (training_window < 1 || first_year + training_window > last_target_year) {
  stop("The requested training window leaves no future target year.")
}

window_starts <- seq.int(first_year, last_target_year - training_window)
available_years <- sort(unique(pheno_data$year_num[is.finite(pheno_data$year_num)]))

# One small checkpoint per completed method and training window.
checkpoints <- expand.grid(
  method = c("GBLUP", "BPCRR"),
  train_start = window_starts,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
checkpoints$train_end <- checkpoints$train_start + training_window - 1L
checkpoints$file <- file.path(
  checkpoint_dir,
  paste0(
    tolower(checkpoints$method), "_",
    checkpoints$train_start, "_", checkpoints$train_end, ".rds"
  )
)

# Save the accumulated annual evaluation table after each completed fit.
save_window_table <- function() {
  completed <- checkpoints$file[file.exists(checkpoints$file)]
  summaries <- dplyr::bind_rows(lapply(completed, function(file) {
    readRDS(file)$summary
  }))
  utils::write.csv(
    summaries,
    file.path(results_dir, "accuracy_by_window.csv"),
    row.names = FALSE
  )
  invisible(summaries)
}

# Fit and evaluate rolling models
for (train_start in window_starts) {
  train_years <- seq.int(train_start, length.out = training_window)
  train_end <- max(train_years)
  target_years <- available_years[
    available_years > train_end & available_years <= last_target_year
  ]

  if (length(target_years) == 0L) next

  for (method in c("GBLUP", "BPCRR")) {
    checkpoint_file <- checkpoints$file[
      checkpoints$method == method & checkpoints$train_start == train_start
    ]

    if (file.exists(checkpoint_file) && !force_refit) {
      message("Already completed: ", method, " | ", train_start, "-", train_end)
      next
    }

    if (!fit_missing_models) next

    message(
      "Fitting ", method, " | training ", train_start, "-", train_end,
      " | testing ", min(target_years), "-", max(target_years)
    )

    if (method == "GBLUP") {
      fit <- fit_temporal_gblup(
        pheno_data = pheno_data,
        inverse_relatedness_matrix = grm$inv_grm,
        train_years = train_years
      )
    } else {
      fit <- fit_temporal_bpcrr(
        pheno_data = pheno_data,
        pcs = pcs,
        train_years = train_years,
        n_pcs = n_pcs_model,
        pc_prior = pc_prior,
        varA_prior = varA_prior
      )
    }

    evaluation <- evaluate_target_years(
      fit = fit,
      pheno_data = pheno_data,
      target_years = target_years,
      method = method,
      n_boot = n_boot,
      bootstrap_seed = random_seed
    )

    evaluation$summary <- evaluation$summary |>
      dplyr::mutate(
        train_start = train_start,
        train_end = train_end,
        horizon = target_year - train_end,
        .before = 1
      )

    evaluation$predictions <- evaluation$predictions |>
      dplyr::mutate(
        train_start = train_start,
        train_end = train_end,
        horizon = target_year - train_end,
        .before = 1
      )

    # Save evaluation results only; never save the fitted INLA object.
    saveRDS(evaluation, checkpoint_file)
    rm(fit, evaluation)
    gc(verbose = FALSE)
    save_window_table()
  }
}

# Combine available results
completed_files <- checkpoints$file[file.exists(checkpoints$file)]

if (length(completed_files) == 0L) {
  stop("No completed model evaluations found.")
}

message("Using ", length(completed_files), " of ", nrow(checkpoints),
        " completed model evaluations.")

results <- lapply(completed_files, readRDS)
accuracy_by_window <- dplyr::bind_rows(lapply(results, function(x) x$summary)) |>
  dplyr::arrange(method, train_start, target_year)

predictions_by_window <- dplyr::bind_rows(lapply(results, function(x) x$predictions)) |>
  dplyr::arrange(method, train_start, target_year, id1)

utils::write.csv(
  accuracy_by_window,
  file.path(results_dir, "accuracy_by_window.csv"),
  row.names = FALSE
)
saveRDS(predictions_by_window, file.path(results_dir, "predictions_by_window.rds"))
rm(results)

# Summarize predictive correlations by prediction horizon
accuracy_by_horizon <- accuracy_by_window |>
  dplyr::filter(is.finite(accuracy_unseen)) |>
  dplyr::group_by(method, horizon) |>
  dplyr::summarise(
    n_windows = dplyr::n(),
    mean_accuracy = mean(accuracy_unseen),
    sd_accuracy = if (dplyr::n() > 1L) stats::sd(accuracy_unseen) else NA_real_,
    median_accuracy = stats::median(accuracy_unseen),
    mean_training_birds = mean(n_training_birds),
    mean_target_birds = mean(n_valid_unseen),
    .groups = "drop"
  ) |>
  dplyr::arrange(method, horizon)

utils::write.csv(
  accuracy_by_horizon,
  file.path(results_dir, "accuracy_by_horizon.csv"),
  row.names = FALSE
)

print(accuracy_by_horizon |>
  dplyr::filter(horizon <= plot_max_horizon))

# Plot mean accuracy +/- SD across rolling training windows
plot_data <- accuracy_by_horizon |>
  dplyr::filter(horizon <= plot_max_horizon)

plot_horizons <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = horizon, y = mean_accuracy, color = method, group = method)
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(
      ymin = pmax(-1, mean_accuracy - sd_accuracy),
      ymax = pmin(1, mean_accuracy + sd_accuracy),
      fill = method
    ),
    color = NA,
    alpha = 0.15,
    na.rm = TRUE
  ) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  ggplot2::scale_x_continuous(breaks = seq_len(plot_max_horizon)) +
  ggplot2::scale_color_brewer(palette = "Dark2") +
  ggplot2::scale_fill_brewer(palette = "Dark2") +
  ggplot2::labs(
    title = "Rolling-window genomic prediction accuracy",
    subtitle = paste0(training_window, "-year training windows; shading shows mean +/- SD"),
    x = "Years after the training period",
    y = "Unseen-bird predictive correlation",
    color = "Method",
    fill = "Method"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "top"
  )

print(plot_horizons)

# Save understanding plot separately from report figures
if (save_plots) {
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    filename = file.path(plot_dir, "accuracy_by_horizon.png"),
    plot = plot_horizons,
    width = 9,
    height = 5.5,
    units = "in",
    dpi = 300,
    bg = "white"
  )
  message("Understanding plot saved to: ", plot_dir)
}

message("Rolling prediction results saved to: ", results_dir)




#plotting for report
#source("r/plotting/plot_rolling_prediction_report.R")
