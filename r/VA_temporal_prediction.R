# ============================================================
# VA_temporal_prediction.R
#
# Estimate annual additive genetic variance (VA) from joint
# posterior breeding-value samples, for GAM and BPCRR.
#
# Main experiment only: plotting and diagnostics are separate.
# Run from the project root:
# source("r/VA_temporal_prediction.R")
# ============================================================

# Setup
library(INLA)
library(dplyr)
library(data.table)
library(MCMCglmm)
library(HDInterval)

source("r/func.R")
source("r/01_prepare_data.R")
source("r/02_make_pcs.R")
source("r/02_make_grm.R")
source("r/03_bpcrr.R")
source("r/03_gblup.R")
source("r/04_VA_evaluation.R")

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

n_pcs_available <- 1500
n_pcs_model <- 1500
pc_prior <- "inla_default"  # "inla_default" or "fixed"
varA_prior <- NULL          # Required if pc_prior = "fixed"

cutoff_year <- 2010
base_train_years <- 1998:cutoff_year
target_years <- 2011:2020

# VA posterior sampling: 2,000 joint draws in batches of 50.
n_va_samples <- 1500
va_chunk_size <- 250

# Cache and output settings
cache_dir <- "results/cache"
va_dir <- "results/VA"
force_refit <- FALSE

# Increase when changing data preparation, QC, or LD-pruning rules.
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
dir.create(va_dir, recursive = TRUE, showWarnings = FALSE)

pheno_file <- "data/AdultMorphology_20241117.csv"
orig_geno_files <- paste0(
  "data/combined_200k_70k_sparrow_genotype_data/",
  "combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05",
  c(".map", ".ped", ".fam", ".bim", ".bed")
)

# Prepare data (same caches as Temporal_prediction.R)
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

# Define the same target populations for train and full-data models.
if (length(intersect(base_train_years, target_years)) > 0L) {
  stop("Training years and target years overlap.")
}

all_years <- sort(unique(pheno_data$year_num[
  is.finite(pheno_data$year_num) & !is.na(pheno_data$y)
]))
if (!length(all_years)) {
  stop("No phenotype years available for the full-data reference model.")
}

va_groups <- make_va_target_groups(
  pheno_data = pheno_data,
  target_years = target_years,
  train_years = base_train_years
)
if (any(va_groups$n_birds < 2L)) {
  warning("At least one annual VA target group has fewer than two birds.")
}

# Keep VA results distinct from the old pre-1998 / cutoff-2005 analysis.
# Version v2 indicates the exact-training-years definition of unseen birds.
va_tag <- paste0(
  run_tag,
  "_train", min(base_train_years), "-", max(base_train_years),
  "_target", min(target_years), "-", max(target_years),
  "_full", min(all_years), "-", max(all_years),
  "_nPCs", n_pcs_model,
  "_prior_", pc_prior,
  if (pc_prior == "fixed") paste0("_varA", gsub("\\.", "p", as.character(varA_prior))) else "",
  "_nsamp", n_va_samples,
  "_chunk", va_chunk_size,
  "_seed", random_seed,
  "_groups_v2"
)
va_results_dir <- file.path(va_dir, va_tag)
dir.create(va_results_dir, recursive = TRUE, showWarnings = FALSE)

# Fit each model with posterior configurations enabled, sample VA, and
# save the sampled results immediately. No fitted INLA objects are saved.
# Completed sampling files are reused on subsequent runs.
fit_settings <- expand.grid(
  fit_type = c("train", "full"),
  method = c("GBLUP", "BPCRR"),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(fit_settings))) {
  method <- fit_settings$method[i]
  fit_type <- fit_settings$fit_type[i]
  result_file <- file.path(
    va_results_dir, paste0(tolower(method), "_", fit_type, ".rds")
  )

  if (file.exists(result_file) && !force_refit) {
    message("Already completed: ", method, " | ", fit_type)
    next
  }

  train_years <- if (fit_type == "train") base_train_years else all_years
  message("Fitting ", method, " | ", fit_type,
          " | years ", min(train_years), "-", max(train_years))

  if (method == "GBLUP") {
    fit <- fit_temporal_gblup(
      pheno_data = pheno_data,
      inverse_relatedness_matrix = grm$inv_grm,
      train_years = train_years,
      control.compute.config = TRUE
    )
  } else {
    fit <- fit_temporal_bpcrr(
      pheno_data = pheno_data,
      pcs = pcs,
      train_years = train_years,
      n_pcs = n_pcs_model,
      pc_prior = pc_prior,
      varA_prior = varA_prior,
      control.compute.config = TRUE
    )
  }

  result <- sample_annual_va_chunked(
    fit = fit,
    pheno_data = pheno_data,
    va_groups = va_groups,
    method = method,
    fit_type = fit_type,
    n_samples = n_va_samples,
    chunk_size = va_chunk_size,
    seed = random_seed,
    return_decomposition = TRUE
  )
  saveRDS(result, result_file)
  message("Saved posterior VA results: ", result_file)

  rm(fit, result)
  gc(verbose = FALSE)
}

# Summarize completed posterior samples and compare with full-data VA.
result_files <- file.path(
  va_results_dir,
  paste0(tolower(fit_settings$method), "_", fit_settings$fit_type, ".rds")
)
if (any(!file.exists(result_files))) {
  stop("Not all four VA sampling results are available.")
}

results <- lapply(result_files, readRDS)
if (!all(vapply(results, function(x) {
  is.list(x) && all(c("draws", "decomposition") %in% names(x))
}, logical(1)))) {
  stop("A cached VA result is missing draws or decomposition.")
}

va_draws <- dplyr::bind_rows(lapply(results, function(x) x$draws))
va_decomposition <- dplyr::bind_rows(
  lapply(results, function(x) x$decomposition)
)
rm(results)

va_summary <- summarise_annual_va(va_draws)
va_comparison <- compare_va_to_reference(
  va_summary = va_summary,
  cutoff_year = cutoff_year
)
va_accuracy <- summarise_va_accuracy(va_comparison)

# Check the decomposition against the same posterior draws.
decomp_check <- dplyr::left_join(
  va_decomposition,
  dplyr::select(va_summary, method, fit_type, group, year, VA_mean),
  by = c("method", "fit_type", "group", "year")
)
if (any(abs(decomp_check$VA_total - decomp_check$VA_mean) > 1e-8,
        na.rm = TRUE)) {
  stop("VA decomposition does not match the annual VA summary.")
}

# Save tables for plotting and diagnostics (no plots produced here).
utils::write.csv(
  va_summary, file.path(va_results_dir, "va_summary.csv"), row.names = FALSE
)
utils::write.csv(
  va_comparison, file.path(va_results_dir, "va_comparison.csv"), row.names = FALSE
)
utils::write.csv(
  va_accuracy, file.path(va_results_dir, "va_accuracy.csv"), row.names = FALSE
)
utils::write.csv(
  va_decomposition,
  file.path(va_results_dir, "va_decomposition.csv"), row.names = FALSE
)
utils::write.csv(
  dplyr::select(va_groups, year, group, n_birds),
  file.path(va_results_dir, "va_target_groups.csv"), row.names = FALSE
)
saveRDS(va_groups, file.path(va_results_dir, "va_target_groups.rds"))

print(va_accuracy)
message("VA experiment results saved to: ", va_results_dir)


# Adding a new VA estimation adjusted by the proportion of variance explained by the PCs
#source("r/postprocess_VA_PC_adjustment.R")

# plotting
#source("r/plotting/plot_VA_combined.R")
