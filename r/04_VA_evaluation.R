# =============================================================================
# 04_VA_evaluation.R
#
# Functions for temporal prediction of annual additive genetic variance (VA).
#
# VA is calculated from joint posterior samples of individual breeding values.
#
# Two annual target populations are evaluated:
#
#   all:
#       all unique birds observed in that year
#
#   unseen:
#       birds observed in that year that had no phenotype observation
#       in the training period
#
# The full-data models are evaluated on exactly the same target birds as
# the temporal training models.
# =============================================================================


# =============================================================================
# Extract INLA model from fitting wrapper
# =============================================================================

get_inla_model <- function(fit) {

  # Our temporal fitting functions store the actual INLA object in $model.
  if (
    !is.null(fit$model) &&
    !is.null(fit$model$summary.random)
  ) {
    return(fit$model)
  }

  # Fallback if a direct INLA object is supplied.
  if (!is.null(fit$summary.random)) {
    return(fit)
  }

  stop(
    "Could not find an INLA model in the supplied fit."
  )
}



# =============================================================================
# Define annual target populations
# =============================================================================

make_va_target_groups <- function(
    pheno_data,
    target_years,
    cutoff_year
) {

  # Birds whose phenotype was available during training
  training_birds <- pheno_data |>
    dplyr::filter(
      year_num <= cutoff_year,
      !is.na(y)
    ) |>
    dplyr::distinct(id1) |>
    dplyr::pull(id1)


  result <- vector(
    "list",
    length(target_years) * 2L
  )

  k <- 1L


  for (target_year in target_years) {

    # All unique birds actually observed in this target year
    all_ids <- pheno_data |>
      dplyr::filter(
        year_num == .env$target_year,
        !is.na(y)
      ) |>
      dplyr::distinct(id1) |>
      dplyr::pull(id1)


    # Birds in this target year with no phenotype during training
    unseen_ids <- setdiff(
      all_ids,
      training_birds
    )


    result[[k]] <- tibble::tibble(
      year = target_year,
      group = "all",
      n_birds = length(all_ids),
      id1 = list(all_ids)
    )

    k <- k + 1L


    result[[k]] <- tibble::tibble(
      year = target_year,
      group = "unseen",
      n_birds = length(unseen_ids),
      id1 = list(unseen_ids)
    )

    k <- k + 1L
  }


  dplyr::bind_rows(result)
}


# =============================================================================
# Posterior sampling of annual VA
# =============================================================================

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

  # ---------------------------------------------------------------------------
  # Basic input checks
  # ---------------------------------------------------------------------------

  if (n_samples < 1L) {
    stop("n_samples must be at least 1.")
  }

  if (chunk_size < 1L) {
    stop("chunk_size must be at least 1.")
  }

  if (nrow(va_groups) < 1L) {
    stop("va_groups contains no target groups.")
  }


  model <- get_inla_model(fit)


  # ---------------------------------------------------------------------------
  # 1. Check that posterior configurations exist
  # ---------------------------------------------------------------------------

  if (is.null(model$misc$configs)) {

    stop(
      "Posterior configurations are missing. ",
      "The model must be fitted with ",
      "control.compute.config = TRUE."
    )
  }


  # ---------------------------------------------------------------------------
  # 2. Locate id1 in the INLA model
  # ---------------------------------------------------------------------------

  if (is.null(model$summary.random$id1)) {

    stop(
      "The fitted INLA model does not contain ",
      "summary.random$id1."
    )
  }


  id_table <- model$summary.random$id1

  n_id1 <- nrow(id_table)


  if (n_id1 < 1L) {
    stop("The latent id1 field is empty.")
  }


  # ---------------------------------------------------------------------------
  # 3. Match biological bird IDs to positions in the latent id1 field
  #
  # This is particularly important for BPCRR because the z model has additional
  # latent elements corresponding to the PC coefficients.
  # ---------------------------------------------------------------------------

  bird_ids <- pheno_data |>
    dplyr::distinct(id1) |>
    dplyr::pull(id1)


  id_values <- as.character(
    id_table$ID
  )


  bird_positions <- match(
    as.character(bird_ids),
    id_values
  )


  # Missing biological IDs
  if (anyNA(bird_positions)) {

    missing_ids <- bird_ids[
      is.na(bird_positions)
    ]

    stop(
      "Some birds could not be matched to the INLA id1 field: ",
      paste(
        head(missing_ids, 20),
        collapse = ", "
      )
    )
  }


  # Each biological bird ID should occur exactly once in id1
  n_matches <- vapply(
    as.character(bird_ids),
    function(x) {
      sum(id_values == x)
    },
    integer(1)
  )


  if (any(n_matches != 1L)) {

    bad_ids <- bird_ids[
      n_matches != 1L
    ]

    stop(
      "Some bird IDs do not map uniquely to the INLA id1 field: ",
      paste(
        head(bad_ids, 20),
        collapse = ", "
      )
    )
  }


  position_map <- stats::setNames(
    bird_positions,
    as.character(bird_ids)
  )


  # ---------------------------------------------------------------------------
  # 4. Convert annual bird groups to positions in the latent id1 field
  # ---------------------------------------------------------------------------

  group_rows <- lapply(
    va_groups$id1,
    function(ids) {

      rows <- unname(
        position_map[
          as.character(ids)
        ]
      )


      if (anyNA(rows)) {

        stop(
          "At least one target bird could not be matched ",
          "to the latent id1 field."
        )
      }


      as.integer(rows)
    }
  )


  n_groups <- length(
    group_rows
  )


  # ---------------------------------------------------------------------------
  # 5. Posterior sampling in chunks
  #
  # We request only id1 from INLA rather than the entire latent field.
  #
  # Then we calculate VA directly from each joint posterior draw.
  #
  # This avoids using inla.posterior.sample.eval(), which does not behave
  # reliably here after reducing the latent field with selection = list(id1 = 0).
  # ---------------------------------------------------------------------------

  n_chunks <- ceiling(
    n_samples / chunk_size
  )


  chunk_results <- vector(
    "list",
    n_chunks
  )


  sample_offset <- 0L

  # Optional running summaries for the variance decomposition.
  # Memory cost: one number per latent id1 entry, regardless of n_samples.
  # We MUST use posterior means from the SAME draws that generate VA_total
  # so that VA_total = VA_posterior_means + VA_uncertainty.
  if (return_decomposition) {
    latent_sum <- numeric(n_id1)
    va_sum <- numeric(n_groups)
    va_nonmissing <- integer(n_groups)
  }

  for (chunk in seq_len(n_chunks)) {

    n_this_chunk <- min(
      chunk_size,
      n_samples - sample_offset
    )


    cat(
      method,
      fit_type,
      "- posterior chunk",
      chunk,
      "of",
      n_chunks,
      "(",
      n_this_chunk,
      "samples )\n"
    )


    # -------------------------------------------------------------------------
    # Reproducible seed for this chunk
    # -------------------------------------------------------------------------

    chunk_seed <- as.integer(
      seed + chunk - 1L
    )


    # -------------------------------------------------------------------------
    # Generate JOINT posterior draws of id1
    #
    # selection = list(id1 = 0) requests all elements belonging to id1,
    # while avoiding the other latent components.
    # -------------------------------------------------------------------------

    samples <- INLA::inla.posterior.sample(
      n = n_this_chunk,
      result = model,
      selection = list(
        id1 = 0
      ),
      add.names = FALSE,
      seed = chunk_seed,
      num.threads = 1L
    )


    if (length(samples) != n_this_chunk) {

      stop(
        "INLA returned ",
        length(samples),
        " posterior samples, but ",
        n_this_chunk,
        " were requested."
      )
    }


    # -------------------------------------------------------------------------
    # Extract sampled id1 values
    #
    # Rows:
    #   latent id1 elements
    #
    # Columns:
    #   posterior draws
    # -------------------------------------------------------------------------

    latent_matrix <- vapply(
      samples,
      function(s) {

        x <- as.numeric(
          s$latent
        )


        if (length(x) != n_id1) {

          stop(
            "Unexpected length of sampled id1 field. ",
            "Expected ",
            n_id1,
            ", got ",
            length(x),
            "."
          )
        }


        x
      },
      numeric(n_id1)
    )


    # vapply can simplify strangely if only one posterior draw is requested,
    # so force the intended shape explicitly.
    latent_matrix <- matrix(
      latent_matrix,
      nrow = n_id1,
      ncol = n_this_chunk
    )


    # Accumulate posterior means BEFORE discarding this chunk.
    if (return_decomposition) {
      latent_sum <- latent_sum + rowSums(latent_matrix)
    }

    # -------------------------------------------------------------------------
    # Calculate annual VA for every posterior draw
    #
    # One column of latent_matrix is one JOINT posterior realization of id1.
    #
    # For each realization:
    #   - subset the birds in each annual target population
    #   - calculate the sample variance of their breeding values
    #
    # Output:
    #   rows    = annual target groups
    #   columns = posterior samples
    # -------------------------------------------------------------------------

    va_matrix <- vapply(
      seq_len(n_this_chunk),
      function(s) {

        id1_sample <- latent_matrix[
          ,
          s
        ]


        vapply(
          group_rows,
          function(rows) {

            # Variance is undefined for fewer than two birds.
            if (length(rows) < 2L) {
              return(NA_real_)
            }


            stats::var(
              id1_sample[
                rows
              ]
            )
          },
          numeric(1)
        )
      },
      numeric(n_groups)
    )


    # Again force the intended dimensions.
    va_matrix <- matrix(
      va_matrix,
      nrow = n_groups,
      ncol = n_this_chunk
    )


    if (return_decomposition) {
      va_sum <- va_sum + rowSums(va_matrix, na.rm = TRUE)
      va_nonmissing <- va_nonmissing + rowSums(!is.na(va_matrix))
    }

    # -------------------------------------------------------------------------
    # Sanity checks for this chunk
    # -------------------------------------------------------------------------

    if (
      nrow(va_matrix) != n_groups ||
      ncol(va_matrix) != n_this_chunk
    ) {

      stop(
        "Unexpected VA matrix dimensions. Expected ",
        n_groups,
        " x ",
        n_this_chunk,
        ", got ",
        nrow(va_matrix),
        " x ",
        ncol(va_matrix),
        "."
      )
    }


    # -------------------------------------------------------------------------
    # Convert this chunk to long format
    # -------------------------------------------------------------------------

    sample_ids <- sample_offset +
      seq_len(n_this_chunk)


    chunk_results[[chunk]] <- tibble::tibble(

      method = method,

      fit_type = fit_type,

      sample = rep(
        sample_ids,
        each = n_groups
      ),

      year = rep(
        va_groups$year,
        times = n_this_chunk
      ),

      group = rep(
        va_groups$group,
        times = n_this_chunk
      ),

      n_birds = rep(
        va_groups$n_birds,
        times = n_this_chunk
      ),

      VA = as.vector(
        va_matrix
      )
    )


    sample_offset <- sample_offset +
      n_this_chunk


    # -------------------------------------------------------------------------
    # Release temporary posterior samples before next chunk
    # -------------------------------------------------------------------------

    rm(
      samples,
      latent_matrix,
      va_matrix
    )

    gc(
      verbose = FALSE
    )
  }


  # ---------------------------------------------------------------------------
  # 6. Combine chunks
  # ---------------------------------------------------------------------------

  result <- dplyr::bind_rows(
    chunk_results
  )


  # ---------------------------------------------------------------------------
  # 7. Final sanity checks
  # ---------------------------------------------------------------------------

  expected_rows <- n_samples *
    nrow(va_groups)


  if (nrow(result) != expected_rows) {

    stop(
      "Unexpected number of VA results. Expected ",
      expected_rows,
      ", got ",
      nrow(result),
      "."
    )
  }


  if (max(result$sample) != n_samples) {

    stop(
      "Posterior sample numbering does not match n_samples."
    )
  }


  if (min(result$sample) != 1L) {

    stop(
      "Posterior sample numbering does not start at 1."
    )
  }


  if (!return_decomposition) {
    # Backward compatible: original callers still receive the VA draws tibble.
    return(result)
  }

  # ---------------------------------------------------------------------------
  # 8. EXACT decomposition (up to Monte Carlo error):
  #
  # E_draws[ Var_birds(g) ] =
  #     Var_birds( E_draws[g] )
  #   + E_draws[ Var_birds(g - E_draws[g]) ]
  #
  # The second term includes covariance between birds. Subtracting the
  # first term from the total is therefore preferable to summing marginal
  # individual posterior variances.
  # ---------------------------------------------------------------------------
  mean_id1 <- latent_sum / n_samples

  va_posterior_means <- vapply(
    group_rows,
    function(rows) {
      if (length(rows) < 2L) return(NA_real_)
      stats::var(mean_id1[rows])
    },
    numeric(1)
  )

  va_total <- rep(NA_real_, n_groups)
  have_draws <- va_nonmissing > 0L
  va_total[have_draws] <- va_sum[have_draws] / va_nonmissing[have_draws]

  va_uncertainty <- va_total - va_posterior_means
  if (any(va_uncertainty < -1e-8, na.rm = TRUE)) {
    warning("Some uncertainty contributions were negative; check the sampled id1 field.")
  }

  decomp <- tibble::tibble(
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

  # result$VA and VA_total are computed from exactly the same sampled draws.
  list(draws = result, decomposition = decomp)
}



# =============================================================================
# Summarise posterior VA distributions
# =============================================================================

summarise_annual_va <- function(
    va_draws
) {

  va_draws |>

    dplyr::group_by(
      method,
      fit_type,
      group,
      year,
      n_birds
    ) |>

    dplyr::summarise(

      n_draws = sum(
        !is.na(VA)
      ),


      VA_mean = if (
        all(is.na(VA))
      ) {

        NA_real_

      } else {

        mean(
          VA,
          na.rm = TRUE
        )
      },


      VA_median = if (
        all(is.na(VA))
      ) {

        NA_real_

      } else {

        stats::median(
          VA,
          na.rm = TRUE
        )
      },


      VA_sd = if (
        all(is.na(VA))
      ) {

        NA_real_

      } else {

        stats::sd(
          VA,
          na.rm = TRUE
        )
      },


      VA_lower = if (
        all(is.na(VA))
      ) {

        NA_real_

      } else {

        as.numeric(
          stats::quantile(
            VA,
            probs = 0.025,
            na.rm = TRUE
          )
        )
      },


      VA_upper = if (
        all(is.na(VA))
      ) {

        NA_real_

      } else {

        as.numeric(
          stats::quantile(
            VA,
            probs = 0.975,
            na.rm = TRUE
          )
        )
      },


      .groups = "drop"
    ) |>

    dplyr::mutate(

      CI_width =
        VA_upper - VA_lower,


      # Monte Carlo standard error of posterior mean
      VA_mean_MCSE = dplyr::if_else(
        n_draws > 1L,
        VA_sd / sqrt(n_draws),
        NA_real_
      )
    )
}



# =============================================================================
# Compare temporal prediction with full-data reference
# =============================================================================

compare_va_to_reference <- function(
    va_summary,
    cutoff_year
) {

  # ---------------------------------------------------------------------------
  # Temporal training fit
  # ---------------------------------------------------------------------------

  train <- va_summary |>

    dplyr::filter(
      fit_type == "train"
    ) |>

    dplyr::select(
      method,
      group,
      year,

      n_birds_train = n_birds,

      VA_mean_train = VA_mean,
      VA_median_train = VA_median,
      VA_sd_train = VA_sd,
      VA_lower_train = VA_lower,
      VA_upper_train = VA_upper,
      CI_width_train = CI_width,
      MCSE_train = VA_mean_MCSE
    )


  # ---------------------------------------------------------------------------
  # Retrospective full-data reference fit
  # ---------------------------------------------------------------------------

  full <- va_summary |>

    dplyr::filter(
      fit_type == "full"
    ) |>

    dplyr::select(
      method,
      group,
      year,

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
    train,
    full,
    by = c(
      "method",
      "group",
      "year"
    )
  )


  # ---------------------------------------------------------------------------
  # Train and full models must be evaluated on the same target population
  # ---------------------------------------------------------------------------

  bad_n <- comparison |>
    dplyr::filter(
      n_birds_train != n_birds_full
    )


  if (nrow(bad_n) > 0L) {

    stop(
      "Train and full fits are not being evaluated ",
      "on the same number of target birds."
    )
  }


  # ---------------------------------------------------------------------------
  # Accuracy and uncertainty measures
  # ---------------------------------------------------------------------------

  comparison |>

    dplyr::mutate(

      horizon =
        year - cutoff_year,


      # ---------------------------------------------------------------
      # Difference in posterior means
      # ---------------------------------------------------------------

      error =
        VA_mean_train -
        VA_mean_full,


      absolute_error =
        abs(error),


      # ---------------------------------------------------------------
      # Relative difference
      # ---------------------------------------------------------------

      relative_error =
        dplyr::if_else(

          is.finite(VA_mean_full) &
            abs(VA_mean_full) >
            .Machine$double.eps,

          error /
            VA_mean_full,

          NA_real_
        ),


      absolute_relative_error =
        abs(relative_error),


      # Ratio = 1 means identical posterior means
      VA_ratio =
        dplyr::if_else(

          is.finite(VA_mean_full) &
            abs(VA_mean_full) >
            .Machine$double.eps,

          VA_mean_train /
            VA_mean_full,

          NA_real_
        ),


      # ---------------------------------------------------------------
      # Uncertainty comparison
      # ---------------------------------------------------------------

      reference_mean_in_train_CI =
        VA_mean_full >=
        VA_lower_train &

        VA_mean_full <=
        VA_upper_train,


      CI_overlap =
        pmax(
          VA_lower_train,
          VA_lower_full
        ) <=
        pmin(
          VA_upper_train,
          VA_upper_full
        ),


      uncertainty_ratio =
        dplyr::if_else(

          is.finite(CI_width_full) &
            CI_width_full > 0,

          CI_width_train /
            CI_width_full,

          NA_real_
        )
    )
}



# =============================================================================
# Overall accuracy across target years
# =============================================================================

summarise_va_accuracy <- function(
    va_comparison
) {

  # ---------------------------------------------------------------------------
  # Safe correlation helper
  # ---------------------------------------------------------------------------

  safe_cor <- function(
    x,
    y
  ) {

    keep <- stats::complete.cases(
      x,
      y
    )


    x <- x[keep]
    y <- y[keep]


    if (length(x) < 2L) {
      return(NA_real_)
    }


    if (
      stats::sd(x) == 0 ||
      stats::sd(y) == 0
    ) {
      return(NA_real_)
    }


    stats::cor(
      x,
      y
    )
  }


  # ---------------------------------------------------------------------------
  # Safe summary helpers
  # ---------------------------------------------------------------------------

  safe_mean <- function(x) {

    if (all(is.na(x))) {
      return(NA_real_)
    }

    mean(
      x,
      na.rm = TRUE
    )
  }


  safe_median <- function(x) {

    if (all(is.na(x))) {
      return(NA_real_)
    }

    stats::median(
      x,
      na.rm = TRUE
    )
  }


  safe_rmse <- function(x) {

    if (all(is.na(x))) {
      return(NA_real_)
    }

    sqrt(
      mean(
        x^2,
        na.rm = TRUE
      )
    )
  }


  # ---------------------------------------------------------------------------
  # Summaries by method and target population
  # ---------------------------------------------------------------------------

  va_comparison |>

    dplyr::group_by(
      method,
      group
    ) |>

    dplyr::summarise(

      n_years =
        sum(
          is.finite(error)
        ),


      # ---------------------------------------------------------------
      # Agreement with retrospective reference
      # ---------------------------------------------------------------

      MAE =
        safe_mean(
          absolute_error
        ),


      RMSE =
        safe_rmse(
          error
        ),


      mean_error =
        safe_mean(
          error
        ),


      median_absolute_relative_error =
        safe_median(
          absolute_relative_error
        ),


      mean_VA_ratio =
        safe_mean(
          VA_ratio
        ),


      # ---------------------------------------------------------------
      # Temporal trajectory agreement
      # ---------------------------------------------------------------

      trajectory_correlation =
        safe_cor(
          VA_mean_train,
          VA_mean_full
        ),


      # ---------------------------------------------------------------
      # Uncertainty
      # ---------------------------------------------------------------

      reference_mean_in_train_CI_rate =
        safe_mean(
          reference_mean_in_train_CI
        ),


      CI_overlap_rate =
        safe_mean(
          CI_overlap
        ),


      mean_uncertainty_ratio =
        safe_mean(
          uncertainty_ratio
        ),


      .groups = "drop"
    )
}
