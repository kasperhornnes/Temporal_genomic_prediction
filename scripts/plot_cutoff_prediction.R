# Plot genomic prediction accuracy from saved models (no refitting)
# Run from the project root:
# source("scripts/plot_cutoff_prediction.R")

library(dplyr)
library(ggplot2)

source("r/04_evaluation.R")
source("r/05_plotting.R")

# Experiment settings
sys_name <- "helgeland"
testing_tag <- "all"
analysis_version <- "v1"

# Backward example:
# experiment_tag <- "backward"  # "forward", "backward", or "biannual"
# train_years <- 2009:2023
# target_years <- 1998:2008
# model_tag <- paste0(
#   experiment_tag, "_cutoff_", min(train_years), "_end_", max(train_years)
# )

# Forward example:
experiment_tag <- "forward"
train_years <- 1998:2010
target_years <- 2011:2020
model_tag <- paste0("cutoff_", max(train_years))

# Biannual example: use the model_tag used when saving that experiment's models.
# experiment_tag <- "alternating_years"
# train_years <- seq(2001, 2019, by = 2)
# target_years <- seq(2002, 2020, by = 2)
# model_tag <- paste0(experiment_tag, "_train_", paste(train_years, collapse = "-"))

pc_prior <- "inla_default"  # "inla_default" or "fixed"
n_pcs_model <- 1000

model_dir <- "results/models"
cache_dir <- "results/cache"
plot_dir <- file.path("results", "plots", "report", experiment_tag)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

traits <- c("mass", "tarsus", "wing")
trait_labels <- c(
  mass = "Body mass",
  tarsus = "Tarsus length",
  wing = "Wing length"
)

if (length(intersect(train_years, target_years)) > 0L) {
  stop("Training years and target years overlap.")
}

# Load the saved models and evaluate the requested target years
all_results <- list()

for (trait in traits) {
  run_tag <- paste(sys_name, trait, testing_tag, analysis_version, sep = "_")

  prepared_file <- file.path(
    cache_dir, paste0("prepared_", run_tag, ".rds")
  )
  gblup_file <- file.path(
    model_dir, paste0("gblup_", run_tag, "_", model_tag, "_LDpruned.rds")
  )
  bpcrr_file <- file.path(
    model_dir,
    paste0(
      "bpcrr_", run_tag, "_", model_tag,
      "_prior_", pc_prior, "_nPCs=", n_pcs_model, ".rds"
    )
  )

  for (file in c(prepared_file, gblup_file, bpcrr_file)) {
    if (!file.exists(file)) {
      stop("Missing file: ", file, "\nRun the corresponding experiment first.")
    }
  }

  prepared <- readRDS(prepared_file)
  fit_gblup <- readRDS(gblup_file)
  fit_bpcrr <- readRDS(bpcrr_file)


  for (fit in list(fit_gblup, fit_bpcrr)) {
    if (is.null(fit$train_years) ||
        !identical(sort(unique(as.integer(fit$train_years))),
                   sort(unique(as.integer(train_years))))) {
      stop("Saved model training years do not match train_years for trait ", trait)
    }
  }

  eval_gblup <- evaluate_target_years(
    fit = fit_gblup,
    pheno_data = prepared$pheno_data,
    target_years = target_years,
    method = "GBLUP",
    n_boot = 0
  )

  eval_bpcrr <- evaluate_target_years(
    fit = fit_bpcrr,
    pheno_data = prepared$pheno_data,
    target_years = target_years,
    method = "BPCRR",
    n_boot = 0
  )

  trait_results <- dplyr::bind_rows(
    eval_gblup$summary,
    eval_bpcrr$summary
  )
  trait_results$trait <- trait_labels[[trait]]
  all_results[[trait]] <- trait_results
}

# Combine the three phenotypes and make the original report figure
evaluation_data <- dplyr::bind_rows(all_results)
evaluation_data$trait <- factor(
  evaluation_data$trait,
  levels = unname(trait_labels)
)

plot_accuracy <- plot_temporal_unseen_accuracy(
  evaluation_data = evaluation_data,
  train_years = train_years,
  target_years = target_years
)

print(plot_accuracy)

# Save figure (PDF for Overleaf and PNG for viewing)
plot_name <- paste0("unseen_accuracy_", model_tag)

ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".pdf")),
  plot = plot_accuracy,
  width = 160,
  height = 190,
  units = "mm",
  bg = "white"
)

ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".png")),
  plot = plot_accuracy,
  width = 160,
  height = 190,
  units = "mm",
  dpi = 300,
  bg = "white"
)

message("Figures saved to: ", plot_dir)
