# Temporal genomic prediction
# Fit GBLUP and BPCRR on years 1998 through the cutoff and evaluate later years.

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
source("r/05_plotting.R")

# Experiment settings
random_seed <- 2
set.seed(random_seed)

# response_colname <- "body_mass"
# response <- "mass"

# response_colname <- "thr_tarsus"
# response <- "tarsus"

response_colname <- "thr_wing"
response <- "wing"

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

cutoff_year <- 2010
base_train_years <- 1998:cutoff_year
target_years <- 2011:2020


# Set n_boot = 0 to skip calculating confidence intervals.
n_boot <- 0
show_bootstrap <- FALSE
save_plots <- TRUE
compare_years <- c(2011, 2020)

# Cache and file paths
cache_dir <- "results/cache"
model_dir <- "results/models"
force_refit <- FALSE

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

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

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

# Fit GBLUP and BPCRR
gblup_file <- file.path(
  model_dir,
  paste0("gblup_", run_tag, "_cutoff_", cutoff_year, "_LDpruned.rds")
)

fit_gblup <- load_or_run(
  file = gblup_file,
  force = force_refit,
  fun = function() {
    fit_temporal_gblup(
      pheno_data = pheno_data,
      inverse_relatedness_matrix = grm$inv_grm,
      train_years = base_train_years
    )
  }
)

bpcrr_file <- file.path(
  model_dir,
  paste0(
    "bpcrr_", run_tag, "_cutoff_", cutoff_year,
    "_prior_", pc_prior,
    "_nPCs=", n_pcs_model, ".rds"
  )
)

fit_bpcrr <- load_or_run(
  file = bpcrr_file,
  force = force_refit,
  fun = function() {
    fit_temporal_bpcrr(
      pheno_data = pheno_data,
      pcs = pcs,
      train_years = base_train_years,
      n_pcs = n_pcs_model,
      pc_prior = pc_prior,
      varA_prior = varA_prior
    )
  }
)

# Evaluate prediction accuracy
eval_gblup <- evaluate_target_years(
  fit = fit_gblup,
  pheno_data = pheno_data,
  target_years = target_years,
  method = "GBLUP",
  n_boot = n_boot,
  bootstrap_seed = random_seed
)

eval_bpcrr <- evaluate_target_years(
  fit = fit_bpcrr,
  pheno_data = pheno_data,
  target_years = target_years,
  method = "BPCRR",
  n_boot = n_boot,
  bootstrap_seed = random_seed
)

evaluation_all_years <- dplyr::bind_rows(
  eval_gblup$summary,
  eval_bpcrr$summary
)

# Calculate genomic relatedness
relatedness_by_year <- calculate_temporal_relatedness(
  pheno_data = pheno_data,
  grm = grm$grm,
  train_years = base_train_years,
  target_years = target_years
)

relatedness_by_year

# Plot results
plot_unseen <- plot_unseen_accuracy(
  evaluation_data = evaluation_all_years,
  min_year = min(target_years),
  max_year = max(target_years),
  show_ci = show_bootstrap
)

plot_relatedness <- plot_relatedness_over_time(
  relatedness_data = relatedness_by_year,
  min_year = min(target_years),
  max_year = max(target_years)
)

plot_rel_hist <- plot_relatedness_histogram_compare(
  pheno_data = pheno_data,
  grm = grm$grm,
  train_years = base_train_years,
  compare_years = compare_years,
  unseen_only = TRUE,
  bins = 50
)

plot_rel_hist_zoom <- plot_relatedness_histogram_compare(
  pheno_data = pheno_data,
  grm = grm$grm,
  train_years = base_train_years,
  compare_years = compare_years,
  unseen_only = TRUE,
  bins = 50,
  min_relatedness = 0.2
)

print(plot_unseen)
print(plot_relatedness)
print(plot_rel_hist)
print(plot_rel_hist_zoom)

# Save understanding plots
if (save_plots) {
  plot_dir <- file.path(
    "results", "plots", "understanding",
    paste0(run_tag, "_cutoff_", cutoff_year)
  )
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

  plots <- list(
    accuracy_unseen = plot_unseen,
    relatedness_over_time = plot_relatedness,
    relatedness_single_birds = plot_rel_hist,
    relatedness_single_birds_zoom = plot_rel_hist_zoom
  )
  plot_widths <- c(9, 9, 12, 12)
  plot_heights <- c(5.5, 8, 5.5, 5.5)

  for (i in seq_along(plots)) {
    ggplot2::ggsave(
      filename = file.path(plot_dir, paste0(names(plots)[i], ".png")),
      plot = plots[[i]],
      width = plot_widths[i],
      height = plot_heights[i],
      units = "in",
      dpi = 300,
      bg = "white"
    )
  }

  message("Understanding plots saved to: ", plot_dir)
}


# Report plot (run separately when needed)

#source("scripts/plot_cutoff_prediction.R")

# Additional experiment diagnostics

# Compare the model fitted with test phenotypes set to NA versus test rows removed.

# source('r/06_compare_test_handling_fixed.R')

# overall_results <- read.csv("results/test_handling_comparison/helgeland_mass_n2500_cutoff2005_pcs1500_inla_default/01_bv_overall.csv")
# overall_results
# hyperparams_result <- read.csv("results/test_handling_comparison/helgeland_mass_n2500_cutoff2005_pcs1500_inla_default/04_hyperparameters.csv")
# hyperparams_result
# prediction_results <- read.csv("results/test_handling_comparison/helgeland_mass_n2500_cutoff2005_pcs1500_inla_default/06_target_bird_predictions.csv")
# d <- subset(prediction_results, !in_training)
# d <- d[!duplicated(d[c("method", "id1")]), ]
# summary_table <- do.call(rbind, lapply(
#   split(d, d$method),
#   function(x) {
#     data.frame(
#       method = x$method[1],
#       n_birds = nrow(x),
#       min_BV = min(x$bv_NA),
#       max_BV = max(x$bv_NA),
#       SD_BV = sd(x$bv_NA),
#       median_posterior_SD = median(x$sd_NA),
#       max_BV_difference = max(x$abs_delta_bv),
#       percentage = 100 *
#         max(x$abs_delta_bv) / median(x$sd_NA)
#     )
#   }
# ))
# View(summary_table)

ids <- unique(as.character(pheno_data$id1[pheno_data$year_num == 2016]))
ids <- intersect(ids, rownames(grm$grm))

G16 <- grm$grm[ids, ids, drop = FALSE]

mean(diag(G16))             # Mean diagonal
mean(G16[upper.tri(G16)])   # Mean off-diagonal
mean(diag(G16)) - mean(G16[upper.tri(G16)])  # Difference
