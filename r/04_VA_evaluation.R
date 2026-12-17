# ============================================================
# 04_VA_evaluation.R
#
# Evaluate annual additive genetic variance (VA) from joint
# posterior samples of genomic breeding values.
#
# "all"    = all unique birds phenotyped in a target year
# "unseen" = target birds without phenotypes in train_years
#
# The training and full-data models are evaluated on the
# same annual target populations.
# ============================================================

get_inla_model <- function(fit) {
  if (!is.null(fit$model) && !is.null(fit$model$summary.random)) {
    return(fit$model)
  }
  if (!is.null(fit$summary.random)) {
    return(fit)
  }
  stop("Could not find an INLA model in the supplied fit.")
}


make_va_target_groups <- function(pheno_data, target_years, train_years) {
  # Use the exact training years (e.g. 1998:2010), not all years
  # preceding the cutoff. This matches temporal prediction evaluation.
  if (length(train_years) == 0L || length(target_years) == 0L) {
    stop("train_years and target_years must be nonempty.")
  }
  if (anyNA(train_years) || anyNA(target_years) ||
      length(intersect(train_years, target_years)) > 0L) {
    stop("train_years and target_years must be valid and disjoint.")
  }

  training_birds <- pheno_data |>
    dplyr::filter(year_num %in% train_years, !is.na(y)) |>
    dplyr::distinct(id1) |>
    dplyr::pull(id1)

  result <- vector("list", 2L * length(target_years))
  k <- 1L

  for (target_year in target_years) {
    all_ids <- pheno_data |>
      dplyr::filter(year_num == .env$target_year, !is.na(y)) |>
      dplyr::distinct(id1) |>
      dplyr::pull(id1)

    unseen_ids <- setdiff(all_ids, training_birds)

    result[[k]] <- tibble::tibble(
      year = target_year, group = "all",
      n_birds = length(all_ids), id1 = list(all_ids)
    )
    k <- k + 1L

    result[[k]] <- tibble::tibble(
      year = target_year, group = "unseen",
      n_birds = length(unseen_ids), id1 = list(unseen_ids)
    )
    k <- k + 1L
  }

  dplyr::bind_rows(result)
}


sample_annual_va_chunked <- function(
    fit,
    pheno_data,
    va_groups,
    method,
    fit_type,
    n_samples = 2000,
    chunk_size = 50,
    seed = 2,
    return_decomposition = FALSE
) {
  if (length(n_samples) != 1L || !is.finite(n_samples) ||
      n_samples < 1L || n_samples != as.integer(n_samples)) {
    stop("n_samples must be a positive integer.")
  }
  if (length(chunk_size) != 1L || !is.finite(chunk_size) ||
      chunk_size < 1L || chunk_size != as.integer(chunk_size)) {
    stop("chunk_size must be a positive integer.")
  }
  if (nrow(va_groups) < 1L) {
    stop("va_groups contains no target groups.")
  }

  model <- get_inla_model(fit)
  if (is.null(model$misc$configs)) {
    stop("Posterior configurations are missing. Fit with ",
         "control.compute.config = TRUE.")
  }
  if (is.null(model$summary.random$id1)) {
    stop("The fitted INLA model has no summary.random$id1.")
  }

  # Locate biological birds in the sampled latent id1 field.
  # BPCRR may also have latent PC coefficients, which are not birds.
  id_table <- model$summary.random$id1
  n_id1 <- nrow(id_table)
  if (n_id1 < 1L) {
    stop("The latent id1 field is empty.")
  }

  bird_ids <- pheno_data |>
    dplyr::distinct(id1) |>
    dplyr::pull(id1)
  id_values <- as.character(id_table$ID)
  bird_positions <- match(as.character(bird_ids), id_values)

  if (anyNA(bird_positions)) {
    stop("Some birds are missing from the INLA id1 field: ",
         paste(head(bird_ids[is.na(bird_positions)], 20), collapse = ", "))
  }
  n_matches <- vapply(
    as.character(bird_ids),
    function(id) sum(id_values == id),
    integer(1)
  )
  if (any(n_matches != 1L)) {
    stop("Some bird IDs do not map uniquely to INLA id1: ",
         paste(head(bird_ids[n_matches != 1L], 20), collapse = ", "))
  }

  position_map <- stats::setNames(bird_positions, as.character(bird_ids))
  group_rows <- lapply(va_groups$id1, function(ids) {
    rows <- unname(position_map[as.character(ids)])
    if (anyNA(rows)) {
      stop("At least one target bird is missing from the INLA id1 field.")
    }
    as.integer(rows)
  })
  n_groups <- length(group_rows)

  # Sample only id1, preserving dependence among birds in each
  # JOINT posterior draw. Compute the sample variance for each group.
  n_chunks <- ceiling(n_samples / chunk_size)
  chunk_results <- vector("list", n_chunks)
  sample_offset <- 0L

  if (return_decomposition) {
    # Use the same draws for both total VA and posterior mean BVs.
    latent_sum <- numeric(n_id1)
    va_sum <- numeric(n_groups)
    va_nonmissing <- integer(n_groups)
  }

  for (chunk in seq_len(n_chunks)) {
    n_this_chunk <- min(chunk_size, n_samples - sample_offset)
    message(method, " ", fit_type, " - posterior chunk ",
            chunk, " of ", n_chunks, " (", n_this_chunk, " samples)")

    samples <- INLA::inla.posterior.sample(
      n = n_this_chunk,
      result = model,
      selection = list(id1 = 0),
      add.names = FALSE,
      seed = as.integer(seed + chunk - 1L),
      num.threads = 1L
    )
    if (length(samples) != n_this_chunk) {
      stop("INLA returned ", length(samples), " posterior samples; expected ",
           n_this_chunk, ".")
    }

    latent_matrix <- vapply(samples, function(sample) {
      x <- as.numeric(sample$latent)
      if (length(x) != n_id1) {
        stop("Unexpected sampled id1 length: ", length(x),
             "; expected ", n_id1, ".")
      }
      x
    }, numeric(n_id1))
    latent_matrix <- matrix(latent_matrix, nrow = n_id1, ncol = n_this_chunk)

    if (return_decomposition) {
      latent_sum <- latent_sum + rowSums(latent_matrix)
    }

    va_matrix <- vapply(seq_len(n_this_chunk), function(s) {
      id1_sample <- latent_matrix[, s]
      vapply(group_rows, function(rows) {
        if (length(rows) < 2L) return(NA_real_)
        stats::var(id1_sample[rows])
      }, numeric(1))
    }, numeric(n_groups))
    va_matrix <- matrix(va_matrix, nrow = n_groups, ncol = n_this_chunk)

    if (return_decomposition) {
      va_sum <- va_sum + rowSums(va_matrix, na.rm = TRUE)
      va_nonmissing <- va_nonmissing + rowSums(!is.na(va_matrix))
    }

    sample_ids <- sample_offset + seq_len(n_this_chunk)
    chunk_results[[chunk]] <- tibble::tibble(
      method = method,
      fit_type = fit_type,
      sample = rep(sample_ids, each = n_groups),
      year = rep(va_groups$year, times = n_this_chunk),
      group = rep(va_groups$group, times = n_this_chunk),
      n_birds = rep(va_groups$n_birds, times = n_this_chunk),
      VA = as.vector(va_matrix)
    )

    sample_offset <- sample_offset + n_this_chunk
    rm(samples, latent_matrix, va_matrix)
    gc(verbose = FALSE)
  }

  result <- dplyr::bind_rows(chunk_results)
  if (nrow(result) != n_samples * n_groups ||
      min(result$sample) != 1L || max(result$sample) != n_samples) {
    stop("Unexpected size or numbering of VA posterior draws.")
  }
  if (!return_decomposition) {
    return(result)
  }

  # E[Var_birds(g)] = Var_birds(E[g]) + posterior uncertainty.
  # This is a decomposition of the annual sample variance, not a
  # decomposition into separate biological variance components.
  mean_id1 <- latent_sum / n_samples
  va_posterior_means <- vapply(group_rows, function(rows) {
    if (length(rows) < 2L) return(NA_real_)
    stats::var(mean_id1[rows])
  }, numeric(1))

  va_total <- rep(NA_real_, n_groups)
  have_draws <- va_nonmissing > 0L
  va_total[have_draws] <- va_sum[have_draws] / va_nonmissing[have_draws]
  va_uncertainty <- va_total - va_posterior_means

  if (any(va_uncertainty < -1e-8, na.rm = TRUE)) {
    warning("Some uncertainty contributions are negative; ",
            "check the sampled id1 field.")
  }

  decomposition <- tibble::tibble(
    method = method,
    fit_type = fit_type,
    year = va_groups$year,
    group = va_groups$group,
    n_birds = va_groups$n_birds,
    n_draws = va_nonmissing,
    VA_total = va_total,
    VA_posterior_means = va_posterior_means,
    VA_uncertainty = va_uncertainty,
    uncertainty_share = ifelse(
      is.finite(va_total) & va_total > 0,
      va_uncertainty / va_total,
      NA_real_
    )
  )

  list(draws = result, decomposition = decomposition)
}


summarise_annual_va <- function(va_draws) {
  # 95% equal-tailed posterior credible interval per group and year.
  safe_stat <- function(x, fun, ...) {
    if (all(is.na(x))) return(NA_real_)
    fun(x, ..., na.rm = TRUE)
  }

  va_draws |>
    dplyr::group_by(method, fit_type, group, year, n_birds) |>
    dplyr::summarise(
      n_draws = sum(!is.na(VA)),
      VA_mean = safe_stat(VA, mean),
      VA_median = safe_stat(VA, stats::median),
      VA_sd = safe_stat(VA, stats::sd),
      VA_lower = safe_stat(VA, stats::quantile, probs = 0.025, names = FALSE),
      VA_upper = safe_stat(VA, stats::quantile, probs = 0.975, names = FALSE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      CI_width = VA_upper - VA_lower,
      VA_mean_MCSE = dplyr::if_else(
        n_draws > 1L, VA_sd / sqrt(n_draws), NA_real_
      )
    )
}


compare_va_to_reference <- function(va_summary, cutoff_year) {
  # Compare both fitted models on the same annual target birds.
  train <- va_summary |>
    dplyr::filter(fit_type == "train") |>
    dplyr::select(
      method, group, year,
      n_birds_train = n_birds,
      VA_mean_train = VA_mean,
      VA_median_train = VA_median,
      VA_sd_train = VA_sd,
      VA_lower_train = VA_lower,
      VA_upper_train = VA_upper,
      CI_width_train = CI_width,
      MCSE_train = VA_mean_MCSE
    )

  full <- va_summary |>
    dplyr::filter(fit_type == "full") |>
    dplyr::select(
      method, group, year,
      n_birds_full = n_birds,
      VA_mean_full = VA_mean,
      VA_median_full = VA_median,
      VA_sd_full = VA_sd,
      VA_lower_full = VA_lower,
      VA_upper_full = VA_upper,
      CI_width_full = CI_width,
      MCSE_full = VA_mean_MCSE
    )

  comparison <- dplyr::inner_join(
    train, full, by = c("method", "group", "year")
  )
  if (any(comparison$n_birds_train != comparison$n_birds_full)) {
    stop("Train and full fits use different numbers of target birds.")
  }

  comparison |>
    dplyr::mutate(
      horizon = year - cutoff_year,
      error = VA_mean_train - VA_mean_full,
      absolute_error = abs(error),
      relative_error = dplyr::if_else(
        is.finite(VA_mean_full) & abs(VA_mean_full) > .Machine$double.eps,
        error / VA_mean_full,
        NA_real_
      ),
      absolute_relative_error = abs(relative_error),
      VA_ratio = dplyr::if_else(
        is.finite(VA_mean_full) & abs(VA_mean_full) > .Machine$double.eps,
        VA_mean_train / VA_mean_full,
        NA_real_
      ),
      reference_mean_in_train_CI =
        VA_mean_full >= VA_lower_train & VA_mean_full <= VA_upper_train,
      CI_overlap = pmax(VA_lower_train, VA_lower_full) <=
        pmin(VA_upper_train, VA_upper_full),
      uncertainty_ratio = dplyr::if_else(
        is.finite(CI_width_full) & CI_width_full > 0,
        CI_width_train / CI_width_full,
        NA_real_
      )
    )
}


summarise_va_accuracy <- function(va_comparison) {
  safe_cor <- function(x, y) {
    keep <- stats::complete.cases(x, y)
    x <- x[keep]
    y <- y[keep]
    if (length(x) < 2L || stats::sd(x) == 0 || stats::sd(y) == 0) {
      return(NA_real_)
    }
    stats::cor(x, y)
  }
  safe_mean <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    mean(x, na.rm = TRUE)
  }
  safe_median <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    stats::median(x, na.rm = TRUE)
  }
  safe_rmse <- function(x) {
    if (all(is.na(x))) return(NA_real_)
    sqrt(mean(x^2, na.rm = TRUE))
  }

  va_comparison |>
    dplyr::group_by(method, group) |>
    dplyr::summarise(
      n_years = sum(is.finite(error)),
      MAE = safe_mean(absolute_error),
      RMSE = safe_rmse(error),
      mean_error = safe_mean(error),
      median_absolute_relative_error = safe_median(absolute_relative_error),
      mean_VA_ratio = safe_mean(VA_ratio),
      trajectory_correlation = safe_cor(VA_mean_train, VA_mean_full),
      reference_mean_in_train_CI_rate = safe_mean(reference_mean_in_train_CI),
      CI_overlap_rate = safe_mean(CI_overlap),
      mean_uncertainty_ratio = safe_mean(uncertainty_ratio),
      .groups = "drop"
    )
}

#adjusting the VA estimates from BPCRR
adjust_bpcrr_va <- function(va_draws, pcs, n_pcs) {

  # Approximate proportion of genomic variation explained
  p_explained <- sum(
    pcs$eigenvalues[seq_len(n_pcs)]
  ) / nrow(pcs$Z)

  message(
    "Genomic variation explained: ",
    round(100 * p_explained, 2), "%"
  )

  # Correct BPCRR posterior VA samples only
  va_draws |>
    dplyr::mutate(
      VA = dplyr::if_else(
        method == "BPCRR",
        VA / p_explained,
        VA
      )
    )
}
