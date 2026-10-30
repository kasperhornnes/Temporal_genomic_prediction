# ==============================================================================

# VA temporal prediction, train on years <= cutoff, evaluate on years > cutoff

# ==============================================================================



# ==============================================================================
#                                      Setup
# ==============================================================================
# ---- Packages ----
library(INLA)
library(dplyr)
library(data.table)
library(MCMCglmm)
library(HDInterval)
library(ggplot2)
library(tidyr)


#load utility functions and separate r files
source("r/func.R")
source("r/01_prepare_data.R")
source("r/02_make_pcs.R")
source("r/02_make_grm.R")
source("r/03_bpcrr.R")
source("r/03_gblup.R")
source("r/04_evaluation.R")
source("r/04_VA_evaluation.R")
source("r/05_plotting.R")

#Remove this, just for getting a plot
source("r/plot_VA_main.R")

#For reproducability
set.seed(2)


# ==============================================================================
#                            Analysis settings
# ==============================================================================



# ---- Subsetting the phenotype data ----

response_colname <- "body_mass"
response <- "mass"

# response_colname <- "thr_tarsus"
# response <- "tarsus"

# response_colname <- "thr_wing"
# response <- "wing"

####### Helgeland islands:
isls <- c(20, 22, 23, 24, 26, 27, 28, 33, 331, 332, 34, 35, 38)
sys_name <- "helgeland"
####### Southern islands:
# isls <- c(60, 61, 63, 67, 68),
# sys_name <- "southern"
####### Helgeland and southern together:
# isls <- c(c(20, 22, 23, 24, 26, 27, 28, 33, 331, 332, 34, 35, 38),
#           c(60, 61, 63, 67, 68))
# sys_name <- "all"

# Development subset, NULL to have all observations
testing_n <- 2500

#number of pcs in the BPCRR model, and number of pcs available from the PCA
n_pcs_available <- 1500
n_pcs_model <- 1500

#prior for the PCs in the BPCRR model, either "inla_default" or "fixed"
pc_prior <- "inla_default"
varA_prior = NULL #(bodymass: 5.2 * 0.3)

#cutoff year for training, and the years to evaluate after the cutoff
cutoff_year <- 2005
target_years <- 2006:2020

n_va_samples <- 2000
va_chunk_size <- 50

# =============================================================================
#                            Cache / results
# =============================================================================

cache_dir <- "results/cache"
model_dir <- "results/models"
va_dir <- "results/VA"


dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(va_dir, recursive = TRUE, showWarnings = FALSE)


# Set TRUE when you deliberately want to rerun everything
force_refit <- FALSE



testing_tag <- if (is.null(testing_n)) {
  "all"
} else {
  paste0("n", testing_n)
}


# ---- File paths ----

pheno_file <- "data/AdultMorphology_20241117.csv"

orig_geno_files <- paste0(
  "data/combined_200k_70k_sparrow_genotype_data/",
  "combined_200k_70k_helgeland_south_corrected_snpfiltered_2024-02-05",
  c(".map", ".ped", ".fam", ".bim", ".bed")
)


# =============================================================================
#                            Prepare data
# =============================================================================
prepared_file <- file.path(
  cache_dir,
  paste0("prepared_", sys_name, "_", response, "_", testing_tag, ".rds")
)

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
      testing = testing_n
    )
  }
)

pheno_data <- prepared$pheno_data

# =============================================================================
#                      Create GRM for GBLUP and PCs for BPCRR
# =============================================================================



pcs_file <- file.path(
  cache_dir,
  paste0("pcs_", sys_name, "_", response, "_", testing_tag, "_nPCs_max=", n_pcs_available, ".rds")
)

pcs <- load_or_run(
  file = pcs_file,
  force = force_refit,
  fun = function() {

    make_bpcrr_pcs(
      prepared = prepared,
      n_pcs = n_pcs_available,
      out_dir = file.path(
        "data",
        "bpcrr_pca",
        paste0(sys_name, "_", response)
      )
    )
  }
)

grm_file <- file.path(
  cache_dir,
  paste0("grm_", sys_name, "_", response, "_", testing_tag, "LDpruned.rds")
)

grm <- load_or_run(
  file = grm_file,
  force = force_refit,
  fun = function() {

    make_analysis_grm(
      prepared = prepared,
      bfile = pcs$pruned_bfile,
    )
  }
)


# =============================================================================
#         Fitting the genomic animal model and the BPCRR, train before 2005
# =============================================================================

all_years <- pheno_data |>
  dplyr::filter(!is.na(year_num)) |>
  dplyr::pull(year_num) |>
  unique() |>
  sort()

base_train_years <- pheno_data |>
  dplyr::filter(
    !is.na(year_num),
    year_num <= cutoff_year
  ) |>
  dplyr::pull(year_num) |>
  unique() |>
  sort()

va_groups <- make_va_target_groups(
  pheno_data = pheno_data,
  target_years = target_years,
  cutoff_year = cutoff_year
)

print(
  va_groups |>
    dplyr::select(
      year,
      group,
      n_birds
    )
)

stopifnot(
  all(target_years > cutoff_year),
  all(base_train_years <= cutoff_year),
  length(intersect(target_years, base_train_years)) == 0
)

# =============================================================================
#                       VA result file names
# =============================================================================

va_base_tag <- paste0(
  sys_name, "_",
  response, "_",
  testing_tag, "_",
  "cutoff_", cutoff_year, "_",
  "nsamp_", n_va_samples, "_decomp_v1"
)

gblup_train_va_file <- file.path(
  va_dir,
  paste0(
    "gblup_train_",
    va_base_tag,
    ".rds"
  )
)

gblup_full_va_file <- file.path(
  va_dir,
  paste0(
    "gblup_full_",
    va_base_tag,
    ".rds"
  )
)

bpcrr_prior_tag <- if (pc_prior == "fixed") {
  paste0(
    "fixed_varA_",
    format(varA_prior, trim = TRUE)
  )
} else {
  pc_prior
}

bpcrr_train_va_file <- file.path(
  va_dir,
  paste0(
    "bpcrr_train_",
    va_base_tag,
    "_nPCs_", n_pcs_model,
    "_prior_", bpcrr_prior_tag,
    ".rds"
  )
)

bpcrr_full_va_file <- file.path(
  va_dir,
  paste0(
    "bpcrr_full_",
    va_base_tag,
    "_nPCs_", n_pcs_model,
    "_prior_", bpcrr_prior_tag,
    ".rds"
  )
)



cat("\n===== GBLUP TRAIN =====\n")

if (force_refit || !file.exists(gblup_train_va_file)) {

fit_gblup_train <- fit_temporal_gblup(
  pheno_data = pheno_data,
  inverse_relatedness_matrix = grm$inv_grm,
  train_years = base_train_years,
  control.compute.config = TRUE
)

cat("Fit complete. Sampling annual VA...\n")

result_gblup_train <- sample_annual_va_chunked(
  fit = fit_gblup_train,
  pheno_data = pheno_data,
  va_groups = va_groups,
  method = "GBLUP",
  fit_type = "train",
  n_samples = n_va_samples,
  chunk_size = va_chunk_size,
  return_decomposition = TRUE
)

saveRDS(
  result_gblup_train,
  gblup_train_va_file)

cat("VA saved. Removing GBLUP train fit...\n")

rm(fit_gblup_train)
gc()

} else {

  result_gblup_train <- readRDS(
    gblup_train_va_file
  )
}





cat("\n===== GBLUP FULL REFERENCE =====\n")


if (force_refit || !file.exists(gblup_full_va_file)) {


fit_gblup_full <- fit_temporal_gblup(
  pheno_data = pheno_data,
  inverse_relatedness_matrix = grm$inv_grm,
  train_years = all_years,
  control.compute.config = TRUE
)

result_gblup_full <- sample_annual_va_chunked(
  fit = fit_gblup_full,
  pheno_data = pheno_data,
  va_groups = va_groups,
  method = "GBLUP",
  fit_type = "full",
  n_samples = n_va_samples,
  chunk_size = va_chunk_size,
  return_decomposition = TRUE
)

saveRDS(
  result_gblup_full,
   gblup_full_va_file)

rm(fit_gblup_full)
gc()
} else {

  result_gblup_full <- readRDS(
    gblup_full_va_file
  )
}



cat("\n===== BPCRR TRAIN =====\n")

if (force_refit || !file.exists(bpcrr_train_va_file)) {

fit_bpcrr_train <- fit_temporal_bpcrr(
  pheno_data = pheno_data,
  pcs = pcs,
  train_years = base_train_years,
  n_pcs = n_pcs_model,
  pc_prior = pc_prior,
  varA_prior = varA_prior,
  control.compute.config = TRUE
)

result_bpcrr_train <- sample_annual_va_chunked(
  fit = fit_bpcrr_train,
  pheno_data = pheno_data,
  va_groups = va_groups,
  method = "BPCRR",
  fit_type = "train",
  n_samples = n_va_samples,
  chunk_size = va_chunk_size,
  return_decomposition = TRUE
)

saveRDS(
  result_bpcrr_train,
  bpcrr_train_va_file
)

rm(fit_bpcrr_train)
gc()

} else {
  result_bpcrr_train <- readRDS(
    bpcrr_train_va_file
  )
}


cat("\n===== BPCRR FULL REFERENCE =====\n")

if (force_refit || !file.exists(bpcrr_full_va_file)) {

fit_bpcrr_full <- fit_temporal_bpcrr(
  pheno_data = pheno_data,
  pcs = pcs,
  train_years = all_years,
  n_pcs = n_pcs_model,
  pc_prior = pc_prior,
  varA_prior = varA_prior,
  control.compute.config = TRUE
)

result_bpcrr_full <- sample_annual_va_chunked(
  fit = fit_bpcrr_full,
  pheno_data = pheno_data,
  va_groups = va_groups,
  method = "BPCRR",
  fit_type = "full",
  n_samples = n_va_samples,
  chunk_size = va_chunk_size,
  return_decomposition = TRUE
)

saveRDS(
  result_bpcrr_full,
  bpcrr_full_va_file
)

rm(fit_bpcrr_full)
gc()

} else {
  result_bpcrr_full <- readRDS(
    bpcrr_full_va_file
  )
}














# The new RDS files contain BOTH the old draw tibble and diagnostics.
# Existing summary/evaluation code below still consumes the original draw tibbles.
for (name in c("result_gblup_train", "result_gblup_full",
               "result_bpcrr_train", "result_bpcrr_full")) {
  saved <- get(name)
  if (!is.list(saved) ||
      !all(c("draws", "decomposition") %in% names(saved))) {
    stop("Cached VA result is missing decomposition data: ", name,
         ". Delete the new _decomp_v1 cache file and rerun.")
  }
}

va_gblup_train <- result_gblup_train$draws
va_gblup_full <- result_gblup_full$draws
va_bpcrr_train <- result_bpcrr_train$draws
va_bpcrr_full <- result_bpcrr_full$draws

va_decomposition <- dplyr::bind_rows(
  result_gblup_train$decomposition,
  result_gblup_full$decomposition,
  result_bpcrr_train$decomposition,
  result_bpcrr_full$decomposition
)

# =============================================================================
#              Evaluate all available years after cutoff
# =============================================================================


va_draws <- dplyr::bind_rows(
  va_gblup_train,
  va_gblup_full,
  va_bpcrr_train,
  va_bpcrr_full
)

va_summary <- summarise_annual_va(
  va_draws
)

va_comparison <- compare_va_to_reference(
  va_summary = va_summary,
  cutoff_year = cutoff_year
)

va_accuracy <- summarise_va_accuracy(
  va_comparison
)

va_summary


#other diagnostics

# Monte Carlo precision of the annual VA posterior means

mcse_check <- va_summary |>
  dplyr::filter(group == "unseen") |>
  dplyr::mutate(
    relative_MCSE = 100 * VA_mean_MCSE / VA_mean
  ) |>
  dplyr::select(
    method,
    fit_type,
    year,
    n_draws,
    VA_mean,
    VA_sd,
    VA_mean_MCSE,
    relative_MCSE
  )

print(mcse_check, n = Inf)

# Desired Monte Carlo precision
target_mcse <- 0.02

sample_requirements <- mcse_check |>
  dplyr::mutate(
    samples_needed = ceiling(
      n_draws *
        (VA_mean_MCSE / target_mcse)^2
    )
  )

sample_requirements |>
  dplyr::group_by(method, fit_type) |>
  dplyr::summarise(
    max_samples_needed = max(
      samples_needed,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

set.seed(2)

ci_precision <- va_draws |>
  dplyr::filter(group == "unseen") |>
  dplyr::group_by(method, fit_type, year) |>
  dplyr::group_modify(~ {

    x <- .x$VA
    x <- x[is.finite(x)]

    # Bootstrap posterior draws 200 times
    boot_quantiles <- replicate(
      200,
      quantile(
        sample(x, length(x), replace = TRUE),
        probs = c(0.025, 0.975),
        names = FALSE
      )
    )

    tibble::tibble(
      n_samples = length(x),
      lower_MCSE = sd(boot_quantiles[1, ]),
      upper_MCSE = sd(boot_quantiles[2, ])
    )
  }) |>
  dplyr::ungroup()

print(ci_precision, n = Inf)

sample_sizes <- seq(
  50,
  max(va_draws$sample),
  by = 50
)

convergence <- dplyr::bind_rows(
  lapply(sample_sizes, function(n) {

    va_draws |>
      dplyr::filter(
        group == "unseen",
        sample <= n
      ) |>
      dplyr::group_by(method, fit_type, year) |>
      dplyr::summarise(
        VA_estimate = mean(VA, na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::mutate(n_samples = n)
  })
)

plot_convergence <- convergence |>
  dplyr::filter(year %in% c(2006, 2013, 2020)) |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = n_samples,
      y = VA_estimate,
      colour = factor(year)
    )
  ) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::geom_point(size = 1.5) +
  ggplot2::facet_grid(method ~ fit_type) +
  ggplot2::labs(
    title = "Monte Carlo convergence of annual VA",
    x = "Number of posterior samples",
    y = expression(hat(V)[A]),
    colour = "Year"
  ) +
  ggplot2::theme_bw()

print(plot_convergence)


ci_precision |>
  dplyr::group_by(method, fit_type) |>
  dplyr::summarise(
    max_lower_MCSE = max(lower_MCSE),
    max_upper_MCSE = max(upper_MCSE),
    years_upper_above_005 = sum(upper_MCSE > 0.05),
    .groups = "drop"
  )

# =============================================================================
#             Calculating relatedness between training and test sets
# =============================================================================




# relatedness_by_year <- calculate_temporal_relatedness(
#   pheno_data = pheno_data,
#   grm = grm$grm,
#   cutoff_year = cutoff_year
# )
#
# relatedness_by_year


# =============================================================================
#                       Plotting
# =============================================================================
#

plot_va_main <- va_summary |>
  dplyr::filter(group == "unseen") |>
  ggplot2::ggplot(
    ggplot2::aes(
      x = year,
      y = VA_mean,
      group = fit_type,
      linetype = fit_type
    )
  ) +
  ggplot2::geom_ribbon(
    ggplot2::aes(
      ymin = VA_lower,
      ymax = VA_upper,
      fill = fit_type
    ),
    alpha = 0.15,
    colour = NA
  ) +
  ggplot2::geom_line(
    linewidth = 0.8
  ) +
  ggplot2::geom_point(
    size = 2
  ) +
  ggplot2::facet_wrap(
    ~ method,
    ncol = 1,
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(
      min(target_years),
      max(target_years),
      by = 2
    )
  ) +
  ggplot2::labs(
    title = "Temporal prediction of annual additive genetic variance",
    subtitle = paste0(
      "Models trained on phenotypes through ",
      cutoff_year,
      "; shaded areas show 95% posterior intervals"
    ),
    x = "Observation year",
    y = expression(V[A]),
    linetype = "Model fit",
    fill = "Model fit"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    legend.position = "top"
  )

print(plot_va_main)




# =============================================================================
#                         Variance decomposition diagnostics
# =============================================================================
# Each line is an estimate for the annual target birds. These are NOT
# independently estimated time-varying animal-model variance parameters.
#
# VA_total           = E_posterior[ sample variance of breeding values ]
# VA_posterior_means = sample variance of posterior mean breeding values
# VA_uncertainty     = VA_total - VA_posterior_means
#
# This last term includes posterior covariance among birds. It measures
# posterior uncertainty in the annual sample variance decomposition; it is
# NOT a separate biological variance component.
# =============================================================================

va_decomp_unseen <- va_decomposition |>
  dplyr::filter(group == "unseen")

# Check that the decomposition reproduces the means used in the original plot.
check_decomp <- va_decomp_unseen |>
  dplyr::left_join(
    va_summary |>
      dplyr::filter(group == "unseen") |>
      dplyr::select(method, fit_type, year, VA_mean),
    by = c("method", "fit_type", "year")
  )

stopifnot(
  all(abs(check_decomp$VA_total - check_decomp$VA_mean) < 1e-8,
      na.rm = TRUE),
  all(abs(check_decomp$VA_total -
          check_decomp$VA_posterior_means -
          check_decomp$VA_uncertainty) < 1e-8,
      na.rm = TRUE)
)

# Save a compact table to inspect or show to your supervisor.
utils::write.csv(
  va_decomposition,
  file = file.path(va_dir, paste0("va_decomposition_", va_base_tag, ".csv")),
  row.names = FALSE
)
saveRDS(
  va_decomposition,
  file = file.path(va_dir, paste0("va_decomposition_", va_base_tag, ".rds"))
)

# ------------------------- Figure 1: components -----------------------------
# Stacked components, with the original total-VA curve overlaid in black.
# If the lower component falls while the upper grows and the black line stays
# flat, the two contributions are cancelling.
component_areas <- va_decomp_unseen |>
  dplyr::select(method, fit_type, year,
                VA_posterior_means, VA_uncertainty) |>
  tidyr::pivot_longer(
    cols = c(VA_posterior_means, VA_uncertainty),
    names_to = "component", values_to = "VA"
  ) |>
  dplyr::mutate(
    component = factor(component,
      levels = c("VA_posterior_means", "VA_uncertainty"),
      labels = c("Variance of posterior means", "Posterior uncertainty")
    )
  )

plot_va_components <- ggplot2::ggplot(
  component_areas,
  ggplot2::aes(x = year, y = VA, fill = component)
) +
  ggplot2::geom_area(alpha = 0.75, position = "stack") +
  ggplot2::geom_line(
    data = va_decomp_unseen,
    mapping = ggplot2::aes(x = year, y = VA_total),
    inherit.aes = FALSE,
    linewidth = 0.9, colour = "black"
  ) +
  ggplot2::geom_point(
    data = va_decomp_unseen,
    mapping = ggplot2::aes(x = year, y = VA_total),
    inherit.aes = FALSE,
    size = 1.4, colour = "black"
  ) +
  ggplot2::facet_grid(method ~ fit_type) +
  ggplot2::labs(
    title = "What contributes to annual posterior genetic variance?",
    subtitle = "Black line: total posterior mean of annual sample variance",
    x = "Observation year", y = expression(V[A]), fill = NULL
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom")

print(plot_va_components)
ggplot2::ggsave(
  file.path(va_dir, paste0("01_VA_components_", va_base_tag, ".png")),
  plot_va_components, width = 12, height = 7, dpi = 250
)

# ------------------------- Figure 2: cancellation ---------------------------
# Put all components on the same zero-referenced scale.
# This reveals compensating movements much more clearly than Figure 1.
component_changes <- va_decomp_unseen |>
  dplyr::select(method, fit_type, year,
                VA_total, VA_posterior_means, VA_uncertainty) |>
  tidyr::pivot_longer(
    cols = c(VA_total, VA_posterior_means, VA_uncertainty),
    names_to = "component", values_to = "VA"
  ) |>
  dplyr::group_by(method, fit_type, component) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  dplyr::mutate(change_from_first_year = VA - dplyr::first(VA)) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    component = factor(component,
      levels = c("VA_total", "VA_posterior_means", "VA_uncertainty"),
      labels = c("Total", "Variance of posterior means", "Posterior uncertainty")
    )
  )

plot_va_cancellation <- ggplot2::ggplot(
  component_changes,
  ggplot2::aes(x = year, y = change_from_first_year,
               colour = component, linetype = component)
) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.5) +
  ggplot2::facet_grid(method ~ fit_type) +
  ggplot2::labs(
    title = "Does posterior uncertainty offset shrinking predicted differences?",
    subtitle = paste0("Change relative to ", min(target_years), " (each component separately)"),
    x = "Observation year", y = expression(Delta*V[A]),
    colour = NULL, linetype = NULL
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom")

print(plot_va_cancellation)
ggplot2::ggsave(
  file.path(va_dir, paste0("02_VA_cancellation_", va_base_tag, ".png")),
  plot_va_cancellation, width = 12, height = 7, dpi = 250
)

# ------------------------- Figure 3: uncertainty proportion -----------------
plot_va_uncertainty_share <- ggplot2::ggplot(
  va_decomp_unseen,
  ggplot2::aes(x = year, y = 100 * uncertainty_share)
) +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.5) +
  ggplot2::facet_grid(method ~ fit_type) +
  ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%")) +
  ggplot2::labs(
    title = "Contribution from uncertainty to annual posterior genetic variance",
    subtitle = "This is a decomposition share, NOT a confidence or reliability percentage",
    x = "Observation year", y = "Share of total posterior mean variance"
  ) +
  ggplot2::theme_bw()

print(plot_va_uncertainty_share)
ggplot2::ggsave(
  file.path(va_dir, paste0("03_VA_uncertainty_share_", va_base_tag, ".png")),
  plot_va_uncertainty_share, width = 12, height = 7, dpi = 250
)

# ------------------------- Figure 4: group composition ----------------------
# Repeated individuals can appear in multiple observation-year groups.
# Their overlap can help explain why adjacent years look similar.
unseen_groups <- va_groups |>
  dplyr::filter(group == "unseen") |>
  dplyr::arrange(year)

n_common_previous_year <- vapply(
  seq_len(nrow(unseen_groups)),
  function(i) {
    if (i == 1L) return(NA_integer_)
    length(intersect(unseen_groups$id1[[i]], unseen_groups$id1[[i - 1L]]))
  }, integer(1)
)

annual_group_diagnostics <- unseen_groups |>
  dplyr::select(year, n_birds) |>
  dplyr::mutate(
    n_common_previous_year = n_common_previous_year,
    fraction_shared_previous_year = dplyr::if_else(
      n_birds > 0L,
      n_common_previous_year / n_birds,
      NA_real_
    )
  )

utils::write.csv(
  annual_group_diagnostics,
  file.path(va_dir, paste0("annual_target_groups_", va_base_tag, ".csv")),
  row.names = FALSE
)

plot_va_group_sizes <- ggplot2::ggplot(
  annual_group_diagnostics,
  ggplot2::aes(x = year, y = n_birds)
) +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.5) +
  ggplot2::labs(
    title = "Number of unique unseen birds in each observation year",
    x = "Observation year", y = "Number of birds"
  ) +
  ggplot2::theme_bw()

print(plot_va_group_sizes)
ggplot2::ggsave(
  file.path(va_dir, paste0("04_VA_target_group_sizes_", va_base_tag, ".png")),
  plot_va_group_sizes, width = 10, height = 4.5, dpi = 250
)

plot_va_group_overlap <- ggplot2::ggplot(
  annual_group_diagnostics,
  ggplot2::aes(x = year, y = 100 * fraction_shared_previous_year)
) +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.5) +
  ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%")) +
  ggplot2::labs(
    title = "Overlap of target birds with the previous observation year",
    subtitle = "Percentage of this year's unseen birds also present in the previous year",
    x = "Observation year", y = "Shared birds"
  ) +
  ggplot2::theme_bw()

print(plot_va_group_overlap)
ggplot2::ggsave(
  file.path(va_dir, paste0("05_VA_target_group_overlap_", va_base_tag, ".png")),
  plot_va_group_overlap, width = 10, height = 4.5, dpi = 250
)

# Simple numeric diagnostic for the model's annual change and cancellation.
# The first and last years are compared; consult full plots for intermediate years.
va_endpoints <- va_decomp_unseen |>
  dplyr::group_by(method, fit_type) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  dplyr::summarise(
    delta_total = dplyr::last(VA_total) - dplyr::first(VA_total),
    delta_means = dplyr::last(VA_posterior_means) -
      dplyr::first(VA_posterior_means),
    delta_uncertainty = dplyr::last(VA_uncertainty) -
      dplyr::first(VA_uncertainty),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    opposite_direction = delta_means * delta_uncertainty < 0,
    cancellation_fraction = dplyr::if_else(
      (abs(delta_means) + abs(delta_uncertainty)) > 0,
      1 - abs(delta_total) /
        (abs(delta_means) + abs(delta_uncertainty)),
      NA_real_
    )
  )

print(va_endpoints)
utils::write.csv(
  va_endpoints,
  file.path(va_dir, paste0("va_component_endpoints_", va_base_tag, ".csv")),
  row.names = FALSE
)

cat("\nVariance decomposition diagnostics saved to: ", va_dir, "\n")



#training set diagnoistics

source("r/06_train_VA_diagnostics.R")
