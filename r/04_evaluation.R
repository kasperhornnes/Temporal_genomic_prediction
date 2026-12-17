# ============================================================
# 04_evaluation.R
#
# Evaluate genomic prediction accuracy and train-target
# relatedness for GBLUP and BPCRR.
# ============================================================


# Prediction accuracy ---------------------------------------------------------

extract_breeding_values <- function(fit, method = NULL) {
  if (is.null(method)) {
    method <- if (!is.null(fit$method)) {
      fit$method
    } else if (!is.null(fit$Z_pc)) {
      "BPCRR"
    } else {
      "GBLUP"
    }
  }
  method <- toupper(method)

  bv <- fit$model$summary.random$id1
  if (is.null(bv)) {
    stop("The fitted INLA model does not contain breeding values for id1.")
  }

  if (method == "GBLUP") {
    ids <- suppressWarnings(as.numeric(as.character(bv$ID)))
    if (anyNA(ids) || anyDuplicated(ids)) {
      stop("GBLUP breeding-value IDs are missing or not unique.")
    }

    return(data.frame(id1 = ids, bv = bv$mean, bv_sd = bv$sd))
  }

  if (method == "BPCRR") {
    # The z model contains individual breeding values and PC coefficients.
    # Match individual IDs rather than assuming they occupy the first rows.
    n_animals <- nrow(fit$Z_pc)
    animal_ids <- as.character(seq_len(n_animals))
    latent_ids <- as.character(bv$ID)

    idx <- match(animal_ids, latent_ids)
    if (anyNA(idx)) {
      stop("Some BPCRR individuals are missing from the INLA id1 field.")
    }
    if (any(vapply(animal_ids, function(id) sum(latent_ids == id), integer(1)) != 1L)) {
      stop("Some BPCRR individuals do not map uniquely to the INLA id1 field.")
    }

    return(data.frame(
      id1 = seq_len(n_animals),
      bv = bv$mean[idx],
      bv_sd = bv$sd[idx]
    ))
  }

  stop("method must be GBLUP or BPCRR.")
}

safe_cor <- function(x, y) {
  valid <- is.finite(x) & is.finite(y)
  x <- x[valid]
  y <- y[valid]

  if (length(x) < 2L || stats::sd(x) == 0 || stats::sd(y) == 0) {
    return(NA_real_)
  }

  stats::cor(x, y)
}

bootstrap_cor <- function(x, y, n_boot = 1000, seed = 2) {
  if (length(n_boot) != 1L || !is.numeric(n_boot) || is.na(n_boot) ||
      n_boot < 0 || n_boot != as.integer(n_boot)) {
    stop("n_boot must be a non-negative integer.")
  }

  empty_ci <- c(lower = NA_real_, upper = NA_real_)
  n_valid <- sum(is.finite(x) & is.finite(y))

  # Very small groups do not support a useful bootstrap interval.
  if (n_boot == 0 || n_valid < 4L || !is.finite(safe_cor(x, y))) {
    return(empty_ci)
  }

  # The same seed and bird ordering give the same resamples for both methods.
  set.seed(seed)
  n <- length(x)
  boot_correlations <- replicate(n_boot, {
    sampled <- sample.int(n, size = n, replace = TRUE)
    safe_cor(x[sampled], y[sampled])
  })

  boot_correlations <- boot_correlations[is.finite(boot_correlations)]
  if (length(boot_correlations) < n_boot / 2) {
    return(empty_ci)
  }

  stats::setNames(
    as.numeric(stats::quantile(boot_correlations, c(0.025, 0.975))),
    c("lower", "upper")
  )
}

evaluate_temporal_model <- function(
    fit,
    pheno_data,
    target_year,
    method = NULL,
    n_boot = 1000,
    bootstrap_seed = 2
) {
  if (is.null(method)) {
    method <- if (!is.null(fit$method)) {
      fit$method
    } else if (!is.null(fit$Z_pc)) {
      "BPCRR"
    } else {
      "GBLUP"
    }
  }
  method <- toupper(method)

  # Target years must be excluded from training, regardless of chronology.
  if (is.null(fit$train_years) || length(fit$train_years) == 0L) {
    stop("The fitted model does not contain training years.")
  }
  if (target_year %in% fit$train_years) {
    message("Target year ", target_year, " is included in the training years.")
  }
  if (is.null(fit$training_birds)) {
    stop("The fitted model does not contain training bird IDs.")
  }

  # Average repeated phenotype measurements within each bird and target year.
  target_data <- pheno_data |>
    dplyr::filter(year_num == target_year) |>
    dplyr::group_by(ringnr, id1) |>
    dplyr::summarise(
      observed = mean(y, na.rm = TRUE),
      n_observations = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::arrange(id1)

  if (nrow(target_data) == 0L) {
    stop("No phenotype observations for target year ", target_year, ".")
  }

  nearest_training_year <- fit$train_years[
    which.min(abs(fit$train_years - target_year))
  ]

  predictions <- target_data |>
    dplyr::left_join(extract_breeding_values(fit, method), by = "id1") |>
    dplyr::mutate(
      seen_in_training = ringnr %in% fit$training_birds,
      method = method,
      target_year = target_year,
      nearest_training_year = nearest_training_year,
      temporal_distance = abs(target_year - nearest_training_year)
    )

  if (anyNA(predictions$bv)) {
    warning(sum(is.na(predictions$bv)),
            " target birds have no predicted breeding value in ", target_year, ".")
  }

  seen <- predictions$seen_in_training
  valid <- is.finite(predictions$observed) & is.finite(predictions$bv)

  accuracy_overall <- safe_cor(predictions$observed, predictions$bv)
  accuracy_seen <- safe_cor(predictions$observed[seen], predictions$bv[seen])
  accuracy_unseen <- safe_cor(predictions$observed[!seen], predictions$bv[!seen])

  # Annual, group-specific seeds ensure reproducible paired bird resampling
  # across GBLUP and BPCRR when evaluated on the same phenotype dataset.
  ci_overall <- bootstrap_cor(
    predictions$observed, predictions$bv,
    n_boot = n_boot, seed = bootstrap_seed + 10L * target_year + 1L
  )
  ci_seen <- bootstrap_cor(
    predictions$observed[seen], predictions$bv[seen],
    n_boot = n_boot, seed = bootstrap_seed + 10L * target_year + 2L
  )
  ci_unseen <- bootstrap_cor(
    predictions$observed[!seen], predictions$bv[!seen],
    n_boot = n_boot, seed = bootstrap_seed + 10L * target_year + 3L
  )

  mean_sd <- function(x) {
    if (!any(is.finite(x))) return(NA_real_)
    mean(x[is.finite(x)])
  }

  summary <- data.frame(
    method = method,
    target_year = target_year,
    nearest_training_year = nearest_training_year,
    temporal_distance = abs(target_year - nearest_training_year),
    n_training_obs = fit$n_training_obs,
    n_training_birds = fit$n_training_birds,
    n_target = nrow(predictions),
    n_seen = sum(seen),
    n_unseen = sum(!seen),
    n_valid_overall = sum(valid),
    n_valid_seen = sum(valid & seen),
    n_valid_unseen = sum(valid & !seen),
    accuracy_overall = accuracy_overall,
    accuracy_seen = accuracy_seen,
    accuracy_unseen = accuracy_unseen,
    accuracy_overall_ci_lower = unname(ci_overall["lower"]),
    accuracy_overall_ci_upper = unname(ci_overall["upper"]),
    accuracy_seen_ci_lower = unname(ci_seen["lower"]),
    accuracy_seen_ci_upper = unname(ci_seen["upper"]),
    accuracy_unseen_ci_lower = unname(ci_unseen["lower"]),
    accuracy_unseen_ci_upper = unname(ci_unseen["upper"]),
    mean_bv_sd = mean_sd(predictions$bv_sd),
    mean_bv_sd_seen = mean_sd(predictions$bv_sd[seen]),
    mean_bv_sd_unseen = mean_sd(predictions$bv_sd[!seen])
  )

  list(summary = summary, predictions = predictions)
}

evaluate_target_years <- function(
    fit,
    pheno_data,
    target_years,
    method = NULL,
    n_boot = 1000,
    bootstrap_seed = 2
) {
  evaluations <- lapply(target_years, function(year) {
    evaluate_temporal_model(
      fit = fit,
      pheno_data = pheno_data,
      target_year = year,
      method = method,
      n_boot = n_boot,
      bootstrap_seed = bootstrap_seed
    )
  })

  list(
    summary = dplyr::bind_rows(lapply(evaluations, function(x) x$summary)),
    predictions = dplyr::bind_rows(lapply(evaluations, function(x) x$predictions))
  )
}


# Genomic relatedness ---------------------------------------------------------

calculate_temporal_relatedness <- function(
    pheno_data,
    grm,
    train_years,
    target_years
) {
  split <- make_training_split(pheno_data, train_years)

  if (any(target_years %in% split$train_years)) {
    stop("Target years must not overlap the training years.")
  }

  training_ids <- unique(pheno_data$id1[split$train_rows])
  training_birds <- split$training_birds
  train_idx <- match(as.character(training_ids), rownames(grm))

  if (anyNA(train_idx)) {
    stop("Some training individuals are missing from the GRM.")
  }

  results <- lapply(target_years, function(target_year) {
    target_data <- pheno_data |>
      dplyr::filter(year_num == target_year, !(ringnr %in% training_birds)) |>
      dplyr::distinct(ringnr, id1)

    target_ids <- target_data$id1
    if (length(target_ids) == 0L) {
      return(data.frame(
        target_year = target_year,
        n_target = 0L,
        mean_relatedness = NA_real_,
        sd_relatedness = NA_real_,
        var_relatedness = NA_real_,
        precision_relatedness = NA_real_
      ))
    }

    target_idx <- match(as.character(target_ids), colnames(grm))
    if (anyNA(target_idx)) {
      stop("Some target individuals are missing from the GRM in year ",
           target_year, ".")
    }

    # Pairwise GRM entries between training and unseen target birds.
    relatedness <- as.vector(grm[train_idx, target_idx, drop = FALSE])
    relatedness <- relatedness[is.finite(relatedness)]

    relatedness_var <- if (length(relatedness) > 1L) {
      stats::var(relatedness)
    } else {
      NA_real_
    }

    # Sample precision follows Aase et al.: inverse variance of GRM entries.
    relatedness_precision <- if (is.finite(relatedness_var) &&
                                 relatedness_var > 0) {
      1 / relatedness_var
    } else {
      NA_real_
    }

    data.frame(
      target_year = target_year,
      n_target = length(target_ids),
      mean_relatedness = if (length(relatedness) > 0L) mean(relatedness) else NA_real_,
      sd_relatedness = if (length(relatedness) > 1L) stats::sd(relatedness) else NA_real_,
      var_relatedness = relatedness_var,
      precision_relatedness = relatedness_precision
    )
  })

  dplyr::bind_rows(results)
}

extract_pairwise_relatedness <- function(
    pheno_data,
    grm,
    train_years,
    target_year,
    unseen_only = TRUE,
    target_id = NULL
) {
  split <- make_training_split(pheno_data, train_years)
  training_ids <- unique(pheno_data$id1[split$train_rows])

  target_data <- pheno_data |>
    dplyr::filter(year_num == target_year) |>
    dplyr::distinct(ringnr, id1)

  if (unseen_only) {
    target_data <- dplyr::filter(
      target_data, !(ringnr %in% split$training_birds)
    )
  }

  if (nrow(target_data) == 0L) {
    stop("No target birds found for year ", target_year, ".")
  }


  # With target_id = NULL, the original all-pairs output remains unchanged.
  if (!is.null(target_id)) {
    if (identical(target_id, "first")) {
      target_data <- dplyr::arrange(target_data, id1)[1L, , drop = FALSE]
    } else {
      if (length(target_id) != 1L || is.na(target_id)) {
        stop("target_id must be a single id1 value or 'first'.")
      }
      target_data <- target_data[
        as.character(target_data$id1) == as.character(target_id), ,
        drop = FALSE
      ]
      if (nrow(target_data) != 1L) {
        stop("Target bird ", target_id, " not found in year ", target_year, ".")
      }
    }
  }

  train_idx <- match(as.character(training_ids), rownames(grm))
  target_idx <- match(as.character(target_data$id1), colnames(grm))

  if (anyNA(train_idx)) {
    stop("Some training individuals are missing from the GRM.")
  }
  if (anyNA(target_idx)) {
    stop("Some target individuals are missing from the GRM.")
  }

  relatedness <- as.vector(grm[train_idx, target_idx, drop = FALSE])

  if (is.null(target_id)) {
    return(data.frame(target_year = target_year, relatedness = relatedness))
  }

  data.frame(
    target_year = target_year,
    relatedness = relatedness,
    id1 = target_data$id1[[1L]],
    ringnr = as.character(target_data$ringnr[[1L]])
  )
}
