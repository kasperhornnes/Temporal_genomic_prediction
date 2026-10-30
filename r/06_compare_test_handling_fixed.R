# =============================================================================
# 06_compare_test_handling.R
# Compare 'remove' vs 'NA' target responses for GBLUP and BPCRR.
#
# HOW TO RUN
#   1. In your project, run the SETUP + PREPARE DATA + GRM/PCA sections of
#      Temporal_prediction.R (you do NOT need to run its model fitting/plotting).
#      These must define pheno_data, pcs, grm, base_train_years, cutoff_year,
#      target_years, sys_name, response, testing_tag, n_pcs_model, pc_prior,
#      and varA_prior.
#   2. Source r/func.R, r/03_gblup.R, r/03_bpcrr.R, r/04_evaluation.R.
#      In particular, run_gp_training() must support test_handling = 'NA'.
#   3. Save this script as r/06_compare_test_handling.R and run:
#          source('r/06_compare_test_handling.R')
#
# Requires: INLA, dplyr, ggplot2, tidyr (already used in your project).
# Creates CSV tables, PNG figures, an RDS bundle, and supervisor_summary.md.
# No target-year PHENOTYPES are used for fitting, even with test_handling='NA'.
# Target phenotypes are used only in the optional descriptive accuracy check.
# =============================================================================

# -------------------------- CONFIGURATION ------------------------------------
comparison_refit <- FALSE  # TRUE: refit all four models and remeasure runtimes
comparison_verbose <- FALSE
comparison_bootstrap_reps <- 500L # naive bird bootstrap for mean abs differences
comparison_seed <- 2026L
comparison_num_threads_bpcrr <- 8L
# -----------------------------------------------------------------------------

required_objects <- c('pheno_data', 'pcs', 'grm', 'base_train_years',
                      'cutoff_year', 'target_years', 'sys_name', 'response',
                      'testing_tag', 'n_pcs_model', 'pc_prior', 'varA_prior')
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1),
                                             envir = .GlobalEnv, inherits = TRUE)]
if (length(missing_objects)) {
  stop('Run the preparation sections of Temporal_prediction.R first. Missing: ',
       paste(missing_objects, collapse = ', '))
}
required_functions <- c('fit_temporal_gblup', 'fit_temporal_bpcrr',
                        'extract_breeding_values', 'make_training_split',
                        'run_gp_training')
missing_functions <- required_functions[!vapply(required_functions, exists,
                                                logical(1), mode = 'function')]
if (length(missing_functions)) {
  stop('Source the project function scripts first. Missing: ',
       paste(missing_functions, collapse = ', '))
}
for (pkg in c('INLA', 'dplyr', 'ggplot2', 'tidyr')) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop('Missing package: ', pkg)
}

# Normalize input: data.table's [, character_vector] semantics differ from
# those of data.frame, but both are used in the wider project.
pheno_data <- as.data.frame(pheno_data)

if (identical(pc_prior, 'fixed') &&
    (is.null(varA_prior) || !is.finite(varA_prior) || varA_prior <= 0)) {
  stop("For pc_prior='fixed', supply a positive, finite varA_prior.")
}
if (anyNA(pheno_data[, c('id1', 'ringnr', 'year_num')])) {
  stop('Missing id1/ringnr/year_num prevents reliable bird-level comparisons.')
}
# Using the SAME full GRM, PCA, phenotype data and training split in both fits
# is essential. The script never rebuilds the GRM/PCA from training rows only.
train_years <- sort(unique(base_train_years))
if (!length(train_years) || any(train_years > cutoff_year)) {
  stop('base_train_years must be nonempty and no later than cutoff_year.')
}
target_years <- sort(unique(target_years))
if (!length(target_years) || any(target_years %in% train_years) ||
    any(target_years <= cutoff_year)) {
  stop('target_years must be after cutoff_year and outside training years.')
}
if (n_pcs_model > ncol(pcs$Z)) stop('Too few PCs in pcs$Z.')

split <- make_training_split(pheno_data = pheno_data, train_years = train_years)
train_rows <- split$train_rows
if (!is.logical(train_rows) || length(train_rows) != nrow(pheno_data) ||
    anyNA(train_rows) || !any(train_rows) || all(train_rows)) {
  stop('Training split is invalid (or has no test rows).')
}

bird_id <- unique(pheno_data[, c('id1', 'ringnr'), drop = FALSE])
if (anyDuplicated(bird_id$id1) || anyDuplicated(bird_id$ringnr)) {
  stop('id1 and ringnr must map one-to-one. Check phenotype preparation.')
}
if (any(!is.finite(as.numeric(as.character(bird_id$id1))))) {
  stop('Expected numeric id1 values for extraction from INLA.')
}
if (!all(as.integer(as.character(bird_id$id1)) %in% seq_len(nrow(pcs$Z)))) {
  stop('Some id1 values do not index the full BPCRR PC matrix.')
}
if (is.null(colnames(grm$inv_grm)) ||
    !all(as.character(bird_id$id1) %in% colnames(grm$inv_grm))) {
  stop('Some birds are missing from inverse GRM column names.')
}

clean_tag <- function(x) gsub('[^A-Za-z0-9_.-]', '_', as.character(x))
prior_tag <- if (pc_prior == 'fixed') paste0('fixed_', format(varA_prior,
                                      scientific = TRUE)) else pc_prior
run_tag <- paste(clean_tag(sys_name), clean_tag(response),
                 clean_tag(testing_tag), paste0('cutoff', cutoff_year),
                 paste0('pcs', n_pcs_model), clean_tag(prior_tag), sep = '_')
out_dir <- file.path('results', 'test_handling_comparison', run_tag)
cache_dir_comparison <- file.path(out_dir, 'model_cache')
dir.create(cache_dir_comparison, recursive = TRUE, showWarnings = FALSE)

# Avoid accidentally loading a cached model from a different phenotype split.
# If the actual PC scores/GRM change without dimensions/IDs changing,
# set comparison_refit = TRUE to invalidate the cache explicitly.
cache_signature <- list(
  train_years = train_years, n_pcs_model = n_pcs_model,
  pc_prior = pc_prior, varA_prior = varA_prior,
  pheno_ids = as.character(pheno_data$id1),
  pheno_ringnr = as.character(pheno_data$ringnr),
  pheno_year = as.integer(pheno_data$year_num),
  pheno_y = as.numeric(pheno_data$y),
  covariates = pheno_data[, c('sex', 'month', 'age', 'f_roh',
                              'hatch_year', 'island', 'id2',
                              'day_session'), drop = FALSE],
  split = train_rows,
  pc_dim = dim(pcs$Z),
  grm_dim = dim(grm$inv_grm),
  grm_colnames = colnames(grm$inv_grm)
)

fit_one <- function(method, handling) {
  cache_file <- file.path(cache_dir_comparison,
                          paste0(tolower(method), '_', handling, '.rds'))
  if (!comparison_refit && file.exists(cache_file)) {
    saved <- readRDS(cache_file)
    if (identical(saved$signature, cache_signature) &&
        identical(saved$fit$test_handling, handling) &&
        identical(saved$fit$method, method)) {
      message('Loading cached ', method, ' / ', handling)
      return(saved)
    }
    message('Cached model does not match current experiment: refitting ',
            method, ' / ', handling)
  }
  message('Fitting ', method, ' / ', handling, ' ...')
  measured <- system.time({
    fit <- switch(method,
      'GBLUP' = fit_temporal_gblup(
        pheno_data = pheno_data,
        inverse_relatedness_matrix = grm$inv_grm,
        train_years = train_years,
        verbose = comparison_verbose,
        control.compute.config = FALSE,
        test_handling = handling),
      'BPCRR' = fit_temporal_bpcrr(
        pheno_data = pheno_data,
        pcs = pcs, train_years = train_years,
        n_pcs = n_pcs_model, pc_prior = pc_prior,
        varA_prior = varA_prior,
        verbose = comparison_verbose,
        control.compute.config = FALSE,
        num.threads = comparison_num_threads_bpcrr,
        test_handling = handling),
      stop('Unknown method'))
  })
  result <- list(fit = fit, seconds = unname(measured[['elapsed']]),
                 signature = cache_signature,
                 fitted_at = as.character(Sys.time()))
  saveRDS(result, cache_file)
  result
}

# Check ACTUAL fitted likelihood rows, not just the handling flag in metadata.
# This is particularly important since run_gp_training() was not among the
# shared files: it must correctly implement test_handling for GBLUP.
audit_fit <- function(obj, handling, method) {
  fit <- obj$fit
  if (is.null(fit$data) || !('y_na' %in% names(fit$data))) {
    stop(method, '/', handling, ': fit$data$y_na unavailable. ',
         'Check run_gp_training() returns the correct fitted data.')
  }
  expected_y <- if (handling == 'NA') {
    yy <- pheno_data$y
    yy[!train_rows] <- NA_real_
    yy
  } else {
    pheno_data$y[train_rows]
  }
  if (nrow(fit$data) != length(expected_y) ||
      !isTRUE(all.equal(as.numeric(fit$data$y_na),
                        as.numeric(expected_y),
                        check.attributes = FALSE))) {
    stop(method, '/', handling, ': fitted response does not match expected ',
         'training data! Inspect run_gp_training() and model functions.')
  }
  expected_ids <- if (handling == 'NA') pheno_data$id1 else
    pheno_data$id1[train_rows]
  if (!identical(as.character(fit$data$id1), as.character(expected_ids))) {
    stop(method, '/', handling, ': fitted row order or bird IDs changed.')
  }
  if (!identical(sort(as.character(fit$train_years)),
                 sort(as.character(train_years)))) {
    stop('Incorrect training years in ', method, '/', handling)
  }
  invisible(TRUE)
}

# Run each handling within each method, with order alternated across methods.
# Individual runtimes can fluctuate (machine load, caching and thread count).
fits <- list(
  GBLUP = list('NA' = fit_one('GBLUP', 'NA'),
               remove = fit_one('GBLUP', 'remove')),
  BPCRR = list(remove = fit_one('BPCRR', 'remove'),
               'NA' = fit_one('BPCRR', 'NA'))
)
for (method in names(fits)) {
  for (handling in c('remove', 'NA'))
    audit_fit(fits[[method]][[handling]], handling, method)
}

extract_checked <- function(fit, method) {
  b <- extract_breeding_values(fit, method = method)
  if (!all(c('id1', 'bv', 'bv_sd') %in% names(b))) {
    stop('extract_breeding_values() returned unexpected columns.')
  }
  if (anyNA(b$id1) || anyDuplicated(b$id1)) {
    stop('Missing/duplicate bird IDs in INLA breeding-value summaries.')
  }
  if (method == 'BPCRR') {
    # Your extractor assumes the first nrow(Z_pc) entries in the z-field
    # are animal BVs ordered id1=1,...,N, followed by PC coefficients.
    raw <- fit$model$summary.random$id1
    n <- nrow(fit$Z_pc)
    if (nrow(raw) < n) stop('BPCRR z-field contains too few animal entries.')
    ids <- suppressWarnings(as.integer(as.character(raw$ID[seq_len(n)])))
    if (all(!is.na(ids)) && !identical(ids, seq_len(n))) {
      stop('BPCRR z-field animal IDs are not 1:N in row order; ',
           'revise extract_breeding_values() before using results.')
    }
    if (anyNA(ids)) {
      warning('Could not verify BPCRR z-field numeric ID ordering. ',
              'Please inspect summary.random$id1$ID before interpretation.')
    }
  }
  b$id1 <- as.integer(b$id1)
  b
}

# Bird-level table; merges by true id1, never by row position.
make_panel <- function(method) {
  b_remove <- extract_checked(fits[[method]]$remove$fit, method)
  b_na <- extract_checked(fits[[method]][['NA']]$fit, method)
  names(b_remove)[names(b_remove) %in% c('bv', 'bv_sd')] <-
    c('bv_remove', 'sd_remove')
  names(b_na)[names(b_na) %in% c('bv', 'bv_sd')] <-
    c('bv_NA', 'sd_NA')
  p <- dplyr::left_join(bird_id, b_remove, by = 'id1')
  p <- dplyr::left_join(p, b_na, by = 'id1')
  p$method <- method
  train_ids <- unique(pheno_data$id1[train_rows])
  p$in_training <- p$id1 %in% train_ids
  p$has_target_year <- p$id1 %in%
    unique(pheno_data$id1[pheno_data$year_num %in% target_years])
  p$seen_group <- ifelse(p$in_training, 'Seen in training', 'Unseen')
  p$delta_bv <- p$bv_remove - p$bv_NA
  p$abs_delta_bv <- abs(p$delta_bv)
  p$delta_sd <- p$sd_remove - p$sd_NA
  p
}
all_birds <- dplyr::bind_rows(lapply(names(fits), make_panel))

# Summarize means, ranks, uncertainty and prediction coverage; return NA for
# undefined correlations (constant predictions or too few complete birds).
safe_cor2 <- function(x, y, method = 'pearson') {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}
mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
max_or_na <- function(x) if (length(x)) max(x) else NA_real_
quant_or_na <- function(x, prob) if (length(x))
  as.numeric(quantile(x, prob, names = FALSE)) else NA_real_

summarize_bv <- function(df, n_boot = 0L) {
  ok_removed <- is.finite(df$bv_remove)
  ok_na <- is.finite(df$bv_NA)
  common <- ok_removed & ok_na
  delta <- df$bv_remove[common] - df$bv_NA[common]
  absdelta <- abs(delta)
  ok_sd <- is.finite(df$sd_remove) & is.finite(df$sd_NA)
  sd_delta <- abs(df$sd_remove[ok_sd] - df$sd_NA[ok_sd])
  ci <- c(NA_real_, NA_real_)
  # These are *descriptive bird bootstrap* intervals, NOT INLA credible
  # intervals and NOT family/kinship-adjusted inference.
  if (n_boot >= 100 && length(absdelta) >= 5L) {
    sims <- replicate(n_boot, mean(sample(absdelta, length(absdelta),
                                           replace = TRUE)))
    ci <- as.numeric(quantile(sims, c(0.025, 0.975), names = FALSE))
  }
  data.frame(
    n_expected = nrow(df),
    n_remove = sum(ok_removed), n_NA = sum(ok_na),
    n_paired = sum(common), n_sd_paired = sum(ok_sd),
    cor_pearson = safe_cor2(df$bv_remove[common], df$bv_NA[common]),
    cor_spearman = safe_cor2(df$bv_remove[common], df$bv_NA[common],
                             method = 'spearman'),
    mae_bv = mean_or_na(absdelta),
    mae_boot_low = ci[1L], mae_boot_high = ci[2L],
    median_abs_bv_diff = quant_or_na(absdelta, 0.5),
    p95_abs_bv_diff = quant_or_na(absdelta, 0.95),
    max_abs_bv_diff = max_or_na(absdelta),
    rmse_bv = if (length(delta)) sqrt(mean(delta^2)) else NA_real_,
    mean_signed_bv_diff = mean_or_na(delta),
    sd_bv_NA = if (sum(common) >= 2L) sd(df$bv_NA[common]) else NA_real_,
    sd_mae = mean_or_na(sd_delta),
    sd_max_abs_diff = max_or_na(sd_delta),
    sd_cor = safe_cor2(df$sd_remove[ok_sd], df$sd_NA[ok_sd])
  )
}

set.seed(comparison_seed)
groups <- list(
  'All birds in phenotype table' = function(p) rep(TRUE, nrow(p)),
  'Training birds' = function(p) p$in_training,
  'Target-year birds (unique)' = function(p) p$has_target_year,
  'Target-year unseen (unique)' = function(p) p$has_target_year & !p$in_training
)
overall <- dplyr::bind_rows(lapply(names(fits), function(method) {
  p <- all_birds[all_birds$method == method, , drop = FALSE]
  dplyr::bind_rows(lapply(names(groups), function(group) {
    s <- summarize_bv(p[groups[[group]](p), , drop = FALSE],
                      n_boot = comparison_bootstrap_reps)
    cbind(data.frame(method = method, group = group), s)
  }))
}))

# Per-year, per-bird panel. A bird may occur in multiple target years, but never
# more than once *within* one year. Both fits evaluated on exactly matched IDs.
target_birds <- pheno_data |>
  dplyr::filter(.data$year_num %in% target_years) |>
  dplyr::group_by(.data$year_num, .data$id1) |>
  dplyr::summarise(
    observed = if (all(is.na(.data$y))) NA_real_ else mean(.data$y, na.rm = TRUE),
    n_measurements = dplyr::n(), .groups = 'drop')
by_year_birds <- dplyr::left_join(target_birds, all_birds, by = 'id1')
# One id1 is present in both methods; each target row should occur twice.
if (!nrow(target_birds)) stop('No target-year birds found for evaluation.')
if (nrow(by_year_birds) != 2L * nrow(target_birds)) {
  stop('Unexpected target-bird join size. Check individual IDs.')
}
by_year_birds$horizon <- by_year_birds$year_num - cutoff_year

# Optional *phenotype* correlation on same paired birds. It is not a direct
# validation against true breeding values, which are unknown in real data.
add_phenotype_diagnostics <- function(df, result) {
  ok <- is.finite(df$observed) & is.finite(df$bv_remove) &
    is.finite(df$bv_NA)
  result$n_pheno_paired <- sum(ok)
  result$pheno_cor_remove <- safe_cor2(df$observed[ok], df$bv_remove[ok])
  result$pheno_cor_NA <- safe_cor2(df$observed[ok], df$bv_NA[ok])
  result
}

by_year <- dplyr::bind_rows(lapply(names(fits), function(method) {
  dplyr::bind_rows(lapply(target_years, function(year) {
    p <- by_year_birds[by_year_birds$method == method &
                         by_year_birds$year_num == year, , drop = FALSE]
    dplyr::bind_rows(lapply(c('All target birds', 'Seen in training', 'Unseen'),
       function(group) {
         chosen <- switch(group,
           'All target birds' = rep(TRUE, nrow(p)),
           'Seen in training' = p$in_training,
           'Unseen' = !p$in_training)
         part <- p[chosen, , drop = FALSE]
         s <- summarize_bv(part, n_boot = comparison_bootstrap_reps)
         s <- add_phenotype_diagnostics(part, s)
         cbind(data.frame(method = method, target_year = year,
                          horizon = year - cutoff_year, group = group), s)
       }))
  }))
}))

# Compare INLA hyperparameter posterior means (precisions are on their original
# scale); matching by *parameter name* ensures terms cannot silently swap.
compare_hyper <- function(method) {
  a <- fits[[method]]$remove$fit$model$summary.hyperpar
  b <- fits[[method]][['NA']]$fit$model$summary.hyperpar
  keys <- union(rownames(a), rownames(b))
  out <- data.frame(method = method, parameter = keys)
  out$mean_remove <- a[keys, 'mean']
  out$mean_NA <- b[keys, 'mean']
  out$abs_diff <- abs(out$mean_remove - out$mean_NA)
  out$rel_diff_pct <- ifelse(abs(out$mean_NA) > 1e-12,
                             100 * out$abs_diff / abs(out$mean_NA), NA_real_)
  out
}
hyperparameters <- dplyr::bind_rows(lapply(names(fits), compare_hyper))

runtime <- dplyr::bind_rows(lapply(names(fits), function(method) {
  removed <- fits[[method]]$remove$seconds
  na <- fits[[method]][['NA']]$seconds
  data.frame(method = method, remove_seconds = removed, NA_seconds = na,
             speedup_remove_vs_NA = if (removed > 0) na / removed else NA_real_)
}))

# Coverage is CRITICAL. If the removed-row fit cannot predict an unseen bird,
# the models are not operationally interchangeable, even if all observed BVs agree.
coverage <- overall[, c('method', 'group', 'n_expected', 'n_remove',
                         'n_NA', 'n_paired')]
coverage$missing_remove <- coverage$n_expected - coverage$n_remove
coverage$missing_NA <- coverage$n_expected - coverage$n_NA

# ------------------------------- SAVE TABLES ---------------------------------
write.csv(overall, file.path(out_dir, '01_bv_overall.csv'), row.names = FALSE,
          na = '')
write.csv(by_year, file.path(out_dir, '02_bv_by_year.csv'), row.names = FALSE,
          na = '')
write.csv(runtime, file.path(out_dir, '03_runtime.csv'), row.names = FALSE)
write.csv(hyperparameters, file.path(out_dir, '04_hyperparameters.csv'),
          row.names = FALSE, na = '')
write.csv(coverage, file.path(out_dir, '05_coverage.csv'), row.names = FALSE)
write.csv(by_year_birds, file.path(out_dir, '06_target_bird_predictions.csv'),
          row.names = FALSE, na = '')

# ------------------------------- FIGURES -------------------------------------
figure_dir <- file.path(out_dir, 'figures')
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
plot_theme <- ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = 'bold'),
                 panel.grid.minor = ggplot2::element_blank(),
                 legend.position = 'bottom')
save_plot <- function(plot, name, width = 11, height = 6) {
  ggplot2::ggsave(file.path(figure_dir, name), plot = plot, width = width,
                  height = height, units = 'in', dpi = 200, bg = 'white')
}

# Figure 1: agreement of breeding values for unique target birds.
scatter <- all_birds[all_birds$has_target_year &
                       is.finite(all_birds$bv_remove) &
                       is.finite(all_birds$bv_NA), , drop = FALSE]
p_scatter <- ggplot2::ggplot(scatter,
  ggplot2::aes(x = bv_NA, y = bv_remove, color = seen_group)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 'dashed') +
  ggplot2::geom_point(alpha = 0.35, size = 1) +
  ggplot2::coord_equal() +
  ggplot2::facet_wrap(~ method) +
  ggplot2::labs(title = 'Breeding-value agreement: NA responses vs removed rows',
      subtitle = 'Each bird once; dashed line is exact agreement',
      x = 'Breeding value — NA fit', y = 'Breeding value — remove fit',
      color = NULL) + plot_theme
save_plot(p_scatter, '01_bv_scatter.png')

# Figure 2: per-year mean absolute BV difference and descriptive bootstrap CI.
mae_plot_data <- by_year[by_year$group %in% c('Seen in training', 'Unseen') &
                           by_year$n_paired >= 1, , drop = FALSE]
p_mae <- ggplot2::ggplot(mae_plot_data,
  ggplot2::aes(x = target_year, y = mae_bv, color = group, group = group)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = mae_boot_low,
                                    ymax = mae_boot_high, fill = group),
                       alpha = 0.13, color = NA, show.legend = FALSE) +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::geom_point(size = 2.2) +
  ggplot2::facet_wrap(~ method, scales = 'free_y') +
  ggplot2::scale_x_continuous(breaks = target_years) +
  ggplot2::labs(title = 'Discrepancy in breeding values over target years',
    subtitle = 'Shading: naive bird-bootstrap 95% intervals (descriptive only)',
    x = 'Target year', y = 'Mean absolute BV difference (trait units)',
    color = NULL) + plot_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_plot(p_mae, '02_mae_by_year.png')

# Figure 3: correlations BY YEAR (always with the original matched bird IDs).
p_cor <- ggplot2::ggplot(mae_plot_data,
  ggplot2::aes(x = target_year, y = cor_pearson, color = group, group = group)) +
  ggplot2::geom_hline(yintercept = 1, linetype = 'dashed', alpha = 0.5) +
  ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
  ggplot2::geom_point(size = 2.2, na.rm = TRUE) +
  ggplot2::facet_wrap(~ method) +
  ggplot2::scale_x_continuous(breaks = target_years) +
  ggplot2::labs(title = 'Agreement in breeding-value estimates across time',
      subtitle = 'Pearson correlation between posterior BV means',
      x = 'Target year', y = 'Pearson correlation: remove vs NA',
      color = NULL) + plot_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_plot(p_cor, '03_correlation_by_year.png')

# Figure 4: posterior BV uncertainty (median and IQR), NOT bootstrap intervals.
sd_long <- dplyr::bind_rows(
  data.frame(method = by_year_birds$method,
             target_year = by_year_birds$year_num,
             group = by_year_birds$seen_group, handling = 'NA',
             posterior_sd = by_year_birds$sd_NA),
  data.frame(method = by_year_birds$method,
             target_year = by_year_birds$year_num,
             group = by_year_birds$seen_group, handling = 'remove',
             posterior_sd = by_year_birds$sd_remove)
)
sd_long <- sd_long[is.finite(sd_long$posterior_sd), , drop = FALSE]
sd_summary <- sd_long |>
  dplyr::group_by(.data$method, .data$target_year, .data$group,
                  .data$handling) |>
  dplyr::summarise(
    median_sd = median(.data$posterior_sd),
    q25 = quantile(.data$posterior_sd, 0.25),
    q75 = quantile(.data$posterior_sd, 0.75), .groups = 'drop')
p_sd <- ggplot2::ggplot(sd_summary,
  ggplot2::aes(x = target_year, y = median_sd,
              color = handling, linetype = handling,
              group = handling)) +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.6) +
  ggplot2::facet_grid(group ~ method, scales = 'free_y') +
  ggplot2::scale_x_continuous(breaks = target_years) +
  ggplot2::labs(title = 'Posterior uncertainty of breeding values',
    subtitle = 'Median posterior SD per year (same birds); IQR in CSV table',
    x = 'Target year', y = 'Median posterior BV standard deviation',
    color = 'Test handling', linetype = 'Test handling') + plot_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_plot(p_sd, '04_posterior_sd_by_year.png', height = 8)
write.csv(sd_summary, file.path(out_dir, '07_sd_by_year.csv'),
          row.names = FALSE)

# Figure 5: runtime. If significantly different between model families,
# free y-scale makes within-method speedup clear.
runtime_long <- tidyr::pivot_longer(
  runtime, cols = c('remove_seconds', 'NA_seconds'),
  names_to = 'handling', values_to = 'seconds')
runtime_long$handling <- ifelse(runtime_long$handling == 'NA_seconds',
                                'NA', 'remove')
p_runtime <- ggplot2::ggplot(runtime_long,
  ggplot2::aes(x = handling, y = seconds, fill = handling)) +
  ggplot2::geom_col(width = 0.55, show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf('%.1f s', seconds)),
                     vjust = -0.5, size = 4) +
  ggplot2::facet_wrap(~ method, scales = 'free_y') +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
  ggplot2::labs(title = 'Wall-clock fitting time',
      subtitle = 'Elapsed times saved from an uncached INLA fit per condition',
      x = 'Test-row handling', y = 'Elapsed seconds') + plot_theme
save_plot(p_runtime, '05_runtime.png', width = 9)

# Figure 6: descriptive phenotype/BV correlation to check that switching
# handling does not change the apparent target-year predictive performance.
# Caution: phenotypes contain environmental noise and are not true BVs.
accuracy_long <- tidyr::pivot_longer(
  by_year, cols = c('pheno_cor_remove', 'pheno_cor_NA'),
  names_to = 'handling', values_to = 'correlation')
accuracy_long$handling <- ifelse(accuracy_long$handling == 'pheno_cor_NA',
                                  'NA', 'remove')
accuracy_long <- accuracy_long[accuracy_long$group %in%
                      c('Seen in training', 'Unseen'), , drop = FALSE]
p_accuracy <- ggplot2::ggplot(accuracy_long,
  ggplot2::aes(x = target_year, y = correlation,
              color = handling, linetype = handling, group = handling)) +
  ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
  ggplot2::geom_point(size = 1.8, na.rm = TRUE) +
  ggplot2::facet_grid(group ~ method) +
  ggplot2::scale_x_continuous(breaks = target_years) +
  ggplot2::labs(title = 'Descriptive target-year phenotype–BV correlation',
    subtitle = 'Same birds in both fits; observed phenotype is a noisy proxy',
    x = 'Target year', y = 'Pearson correlation (phenotype, BV)',
    color = 'Test handling', linetype = 'Test handling') + plot_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
save_plot(p_accuracy, '06_phenotype_correlation_by_year.png', height = 8)

# ------------------------ SUPERVISOR REPORT ---------------------------------
fmt <- function(x, digits = 4L) ifelse(is.finite(x),
                                  formatC(x, digits = digits, format = 'f'), 'NA')
report_rows <- overall[overall$group %in%
                  c('Training birds', 'Target-year birds (unique)',
                    'Target-year unseen (unique)'), , drop = FALSE]
report_table <- c(
  '| Model | Bird group | Paired / total | Pearson r | Spearman r | MAE BV | MAE posterior SD |',
  '|:---|:---|---:|---:|---:|---:|---:|'
)
for (i in seq_len(nrow(report_rows))) {
  v <- report_rows[i, ]
  report_table <- c(report_table, paste0('| ', v$method, ' | ', v$group,
      ' | ', v$n_paired, ' / ', v$n_expected,
      ' | ', fmt(v$cor_pearson), ' | ', fmt(v$cor_spearman),
      ' | ', fmt(v$mae_bv), ' | ', fmt(v$sd_mae), ' |'))
}
report_runtime <- c('| Model | NA (s) | Remove (s) | Speedup (NA / remove) |',
                    '|:---|---:|---:|---:|')
for (i in seq_len(nrow(runtime))) {
  v <- runtime[i, ]
  report_runtime <- c(report_runtime, paste0('| ', v$method,
    ' | ', fmt(v$NA_seconds, 1), ' | ', fmt(v$remove_seconds, 1),
    ' | ', fmt(v$speedup_remove_vs_NA, 2), '× |'))
}
critical <- coverage[coverage$group == 'Target-year unseen (unique)', ]
if (any(critical$n_expected == 0L)) {
  warning('At least one method has no previously unseen target-year birds.')
}
loss <- any(critical$missing_remove > 0 | critical$missing_NA > 0)
coverage_message <- if (loss) {
  paste0('**IMPORTANT: Some unseen birds lack a BV in at least one fit.** ',
         'The two workflows cannot be considered operationally interchangeable ',
         'without an explicit prediction step and a complete coverage check.')
} else {
  'All unseen target birds have extracted breeding values in both fits.'
}
report <- c(
  '# NA responses vs removed test rows: GBLUP and BPCRR', '',
  paste0('Dataset: **', sys_name, ' / ', response, '**; training through **',
         cutoff_year, '**; target years **', min(target_years), '–',
         max(target_years), '**; BPCRR PCs **', n_pcs_model, '**.'), '',
  '## Breeding-value equivalence', '', report_table, '',
  'The MAE is in the original phenotype/breeding-value units. ',
  'Pearson correlation alone cannot identify offsets or systematic rescaling.', '',
  '## Runtime', '', report_runtime, '',
  '**Interpretation:** A speedup above 1 means removing rows was faster. ',
  'These are single-run elapsed times and can be affected by machine load. ',
  'Rerun with `comparison_refit <- TRUE` for fresh timings.', '',
  '## Prediction coverage', '', coverage_message, '',
  '## Figures', '',
  '![Breeding values](figures/01_bv_scatter.png)', '',
  '![Difference by year](figures/02_mae_by_year.png)', '',
  '![Correlation by year](figures/03_correlation_by_year.png)', '',
  '![Posterior uncertainty](figures/04_posterior_sd_by_year.png)', '',
  '![Fitting time](figures/05_runtime.png)', '',
  '![Descriptive phenotype correlation](figures/06_phenotype_correlation_by_year.png)', '',
  '## Interpretation and cautions', '',
  '- Both fits have been audited to use the same observed response rows.',
  '- Target-year phenotypes were not used in either model fit.',
  '- Both fits retain the full GRM and PC matrix. This is a transductive setup:',
  '  target genotypes can inform genomic structure, but target phenotypes cannot.',
  '- Posterior SD measures uncertainty in each individual BV; the shaded',
  '  MAE intervals are simple bird resampling summaries, not INLA credible',
  '  intervals and not adjusted for relatedness among birds.',
  '- Small MAE, complete target coverage, consistent posterior SD and',
  '  hyperparameters, and measurable speedup together support using remove.',
  '  Define a scientifically meaningful difference tolerance before declaring',
  '  practical equivalence; high correlation alone is insufficient.',
  '- Comparing observed phenotypes with BV is only a noisy prediction proxy,',
  '  not a comparison against true unobserved breeding values.', '',
  '## Additional files', '',
  '`01_bv_overall.csv`, `02_bv_by_year.csv`, `03_runtime.csv`,',
  '`04_hyperparameters.csv`, `05_coverage.csv`,',
  '`06_target_bird_predictions.csv`, `07_sd_by_year.csv`.', ''
)
writeLines(report, file.path(out_dir, 'supervisor_summary.md'))

saveRDS(list(overall = overall, by_year = by_year, coverage = coverage,
             runtime = runtime, hyperparameters = hyperparameters,
             target_bird_predictions = by_year_birds,
             posterior_sd_by_year = sd_summary,
             output_directory = out_dir),
        file.path(out_dir, 'comparison_results.rds'))

message('\n=== OVERALL BV AGREEMENT ===')
print(overall[, c('method', 'group', 'n_expected', 'n_paired',
                   'cor_pearson', 'mae_bv', 'sd_mae')], row.names = FALSE,
      digits = 5)
message('\n=== RUNTIME ===')
print(runtime, row.names = FALSE, digits = 5)
message('\n=== CRITICAL UNSEEN COVERAGE ===')
print(critical, row.names = FALSE)
message('\nAll files saved to: ', normalizePath(out_dir))
