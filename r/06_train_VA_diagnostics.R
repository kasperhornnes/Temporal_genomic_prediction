# =============================================================================
# 06_train_VA_diagnostics.R
# WHY DOES TRAINED-THROUGH-2005 VA STAY NEARLY CONSTANT?
#
# Run after VA_temporal_prediction.R in the SAME R session:
#   source("r/06_train_VA_diagnostics.R")
#
# Uses objects already created by the main script; NO INLA refit or posterior
# resampling. Original RDS files are not modified.
#
# Required: pheno_data, va_groups, va_decomposition, cutoff_year, va_dir
# Optional: grm$grm, pcs$Z (must have biological bird ID row names).
#
# Outputs: 3 basic plots; up to 4 additional genomic plots; CSV tables.
# =============================================================================

if (!requireNamespace("dplyr", quietly = TRUE) ||
    !requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("tidyr", quietly = TRUE)) {
  stop("Install/load dplyr, ggplot2, and tidyr first.")
}

required_objects <- c("pheno_data", "va_groups", "va_decomposition",
                      "cutoff_year", "va_dir")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1),
                                            envir = .GlobalEnv, inherits = FALSE)]
if (length(missing_objects) > 0L) {
  stop("First run VA_temporal_prediction.R, then source this script. Missing: ",
       paste(missing_objects, collapse = ", "))
}

out_dir <- file.path(va_dir, "train_diagnostics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------- 1: Posterior decomposition ----------------------
# Look ONLY at birds with no phenotypes before the training cutoff.
train_decomp <- va_decomposition |>
  dplyr::filter(fit_type == "train", group == "unseen") |>
  dplyr::arrange(method, year) |>
  dplyr::mutate(
    resolved_share = VA_posterior_means / VA_total,
    uncertainty_share_check = VA_uncertainty / VA_total,
    horizon = year - cutoff_year
  )

stopifnot(nrow(train_decomp) > 0L,
          all(is.finite(train_decomp$VA_total)),
          all(train_decomp$VA_total > 0),
          all(abs(train_decomp$VA_total - train_decomp$VA_posterior_means -
                    train_decomp$VA_uncertainty) < 1e-7))

print(train_decomp |>
        dplyr::group_by(method) |>
        dplyr::summarise(
          total_min = min(VA_total), total_max = max(VA_total),
          predicted_mean_var_first = dplyr::first(VA_posterior_means),
          predicted_mean_var_last = dplyr::last(VA_posterior_means),
          first_resolved_percent = 100 * dplyr::first(resolved_share),
          last_resolved_percent = 100 * dplyr::last(resolved_share),
          .groups = "drop"
        ))

plot_resolved <- ggplot2::ggplot(
  train_decomp,
  ggplot2::aes(x = year, y = 100 * resolved_share)
) +
  ggplot2::geom_line(linewidth = 0.95, colour = "#117A91") +
  ggplot2::geom_point(size = 1.8, colour = "#117A91") +
  ggplot2::facet_wrap(~ method, ncol = 1) +
  ggplot2::labs(
    title = "How much annual VA is resolved by posterior mean breeding values?",
    subtitle = "Pre-2006 training fits; one minus the uncertainty contribution share",
    x = "Observation year", y = "Variance of posterior means / total VA (%)"
  ) + ggplot2::theme_bw()

ggplot2::ggsave(file.path(out_dir, "01_train_resolved_share.png"),
                plot_resolved, width = 10, height = 6, dpi = 230)
print(plot_resolved)

# Show the three contributions as INDEX VALUES relative to 2006 (100).
# Note: changes for components are not additive on this indexed scale.
train_index <- train_decomp |>
  dplyr::select(method, year, VA_total, VA_posterior_means,
                VA_uncertainty) |>
  tidyr::pivot_longer(cols = c(VA_total, VA_posterior_means, VA_uncertainty),
                      names_to = "component", values_to = "value") |>
  dplyr::group_by(method, component) |>
  dplyr::arrange(year, .by_group = TRUE) |>
  dplyr::mutate(index_2006 = 100 * value / dplyr::first(value)) |>
  dplyr::ungroup()

plot_index <- ggplot2::ggplot(
  train_index,
  ggplot2::aes(x = year, y = index_2006, colour = component)
) +
  ggplot2::geom_hline(yintercept = 100, linetype = "dashed",
                      colour = "grey65") +
  ggplot2::geom_line(linewidth = 0.85) +
  ggplot2::geom_point(size = 1.3) +
  ggplot2::facet_wrap(~ method, ncol = 1) +
  ggplot2::labs(title = "Training VA and both components relative to 2006",
                subtitle = "Each component separately indexed to 100 in 2006",
                x = "Observation year", y = "Index (2006 = 100)",
                colour = "Component") + ggplot2::theme_bw()

ggplot2::ggsave(file.path(out_dir, "02_train_component_indices.png"),
                plot_index, width = 10, height = 6, dpi = 230)
print(plot_index)

# Existing posterior draws can test whether the TRAIN posterior means alone
# show a persistent trend. No new samples are generated here.
# Avoid p-values: consecutive target groups share population structure.
if (exists("va_draws", envir = .GlobalEnv, inherits = FALSE)) {
  train_draws_summary <- va_draws |>
    dplyr::filter(fit_type == "train", group == "unseen") |>
    dplyr::group_by(method, year) |>
    dplyr::summarise(
      mean_VA = mean(VA, na.rm = TRUE),
      MCSE_mean = stats::sd(VA, na.rm = TRUE) /
        sqrt(sum(is.finite(VA))),
      .groups = "drop"
    )
  plot_mean <- ggplot2::ggplot(
    train_draws_summary,
    ggplot2::aes(year, mean_VA)
  ) +
    ggplot2::geom_line(linewidth = 0.85) +
    ggplot2::geom_point(size = 1.7) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean_VA - 1.96 * MCSE_mean,
                   ymax = mean_VA + 1.96 * MCSE_mean),
      width = 0.2
    ) +
    ggplot2::facet_wrap(~ method, ncol = 1, scales = "free_y") +
    ggplot2::labs(
      title = "Annual train VA: numerical MCSE (NOT posterior intervals)",
      subtitle = "Error bars describe posterior-sampling precision only",
      x = "Observation year", y = expression(V[A])
    ) + ggplot2::theme_bw()
  ggplot2::ggsave(file.path(out_dir, "03_train_mean_MCSE.png"),
                  plot_mean, width = 10, height = 6, dpi = 230)
  print(plot_mean)
}

utils::write.csv(train_decomp,
                 file.path(out_dir, "train_decomposition.csv"),
                 row.names = FALSE)

# -------------------------- 2: Genomic relatedness --------------------------
# Independent genomic diagnostics. Do NOT interpret them as model posterior
# estimates: these describe G and the target/training sample composition.
# For GBLUP, E[ sample_var(g_target) | V_A, G ] =
#   V_A * (mean(diag(G_target,target)) - mean(offdiag(G_target,target))).
# This is a PRIOR expectation conditional on V_A, not the fitted posterior VA.

unseen_groups <- va_groups |>
  dplyr::filter(group == "unseen") |>
  dplyr::arrange(year)

training_ids <- pheno_data |>
  dplyr::filter(year_num <= cutoff_year, !is.na(y)) |>
  dplyr::distinct(id1) |>
  dplyr::pull(id1) |>
  as.character() |>
  unique()

relatedness_by_year <- NULL
have_G <- exists("grm", envir = .GlobalEnv, inherits = FALSE) &&
  is.list(grm) && !is.null(grm$grm)

if (!have_G) {
  message("No grm$grm found: skipping GRM diversity and training-relatedness diagnostics.")
} else {
  G <- grm$grm
  G_rows <- rownames(G)
  G_cols <- colnames(G)

  if (is.null(G_rows) || is.null(G_cols) ||
      anyDuplicated(G_rows) || anyDuplicated(G_cols) ||
      !setequal(G_rows, G_cols)) {
    message("GRM lacks matching unique biological ID row/column names; ",
            "skipping GRM diagnostics to prevent incorrect bird matching.")
  } else {
    eligible_training <- intersect(training_ids, G_cols)
    if (length(eligible_training) < 2L ||
        length(eligible_training) / max(1L, length(training_ids)) < 0.90) {
      message("Too many training birds missing from G; skipping relatedness ",
              "rather than assuming an ID order.")
    } else {
      g_results <- lapply(seq_len(nrow(unseen_groups)), function(k) {
        yr <- unseen_groups$year[[k]]
        ids <- unique(as.character(unseen_groups$id1[[k]]))
        ids <- ids[ids %in% G_rows & ids %in% G_cols]
        n <- length(ids)
        if (n < 2L) {
          return(data.frame(year = yr, n_G = n, g_diversity = NA_real_,
                            mean_diag_G = NA_real_, mean_offdiag_G = NA_real_,
                            median_best_G_to_train = NA_real_,
                            mean_best_G_to_train = NA_real_,
                            prop_best_G_over_0_25 = NA_real_))
        }
        idx_r <- match(ids, G_rows)
        idx_c <- match(ids, G_cols)
        gt <- as.matrix(G[idx_r, idx_c, drop = FALSE])
        diag_sum <- sum(diag(gt))
        avg_diag <- diag_sum / n
        avg_off <- (sum(gt) - diag_sum) / (n * (n - 1))
        diversity <- avg_diag - avg_off

        # Genomic relationship to phenotyped training birds. This is NOT a
        # posterior prediction accuracy; it is a descriptive relationship metric.
        g_cross <- as.matrix(
          G[idx_r, match(eligible_training, G_cols), drop = FALSE]
        )
        nearest <- apply(g_cross, 1L, max)
        data.frame(
          year = yr, n_G = n,
          g_diversity = diversity,
          mean_diag_G = avg_diag,
          mean_offdiag_G = avg_off,
          median_best_G_to_train = stats::median(nearest),
          mean_best_G_to_train = mean(nearest),
          prop_best_G_over_0_25 = mean(nearest > 0.25)
        )
      })

      relatedness_by_year <- dplyr::bind_rows(g_results) |>
        dplyr::arrange(year)
      if (all(is.finite(relatedness_by_year$g_diversity)) &&
          relatedness_by_year$g_diversity[[1]] > 0) {
        relatedness_by_year <- relatedness_by_year |>
          dplyr::mutate(g_diversity_index = 100 * g_diversity /
                          dplyr::first(g_diversity))
      } else {
        relatedness_by_year$g_diversity_index <- NA_real_
      }
      utils::write.csv(relatedness_by_year,
                       file.path(out_dir, "annual_genomic_relationships.csv"),
                       row.names = FALSE)
      print(relatedness_by_year)

      plot_G <- ggplot2::ggplot(relatedness_by_year,
                                ggplot2::aes(year, g_diversity_index)) +
        ggplot2::geom_hline(yintercept = 100, linetype = "dashed",
                            colour = "grey60") +
        ggplot2::geom_line(linewidth = 0.95, colour = "#4063A3") +
        ggplot2::geom_point(size = 1.8, colour = "#4063A3") +
        ggplot2::labs(
          title = "Genomic diversity among target birds (from G alone)",
          subtitle = "Mean G diagonal minus mean G off-diagonal; 2006 = 100",
          x = "Observation year", y = "Relative within-year G diversity index"
        ) + ggplot2::theme_bw()
      ggplot2::ggsave(file.path(out_dir, "04_GRM_diversity_index.png"),
                      plot_G, width = 10, height = 5, dpi = 230)
      print(plot_G)

      plot_rel <- ggplot2::ggplot(
        relatedness_by_year,
        ggplot2::aes(year, median_best_G_to_train)
      ) +
        ggplot2::geom_line(linewidth = 0.95, colour = "#AD6128") +
        ggplot2::geom_point(size = 1.8, colour = "#AD6128") +
        ggplot2::labs(
          title = "Are future birds becoming more distant from the training birds?",
          subtitle = "Median of each target bird's maximum genomic relatedness to a phenotyped training bird",
          x = "Observation year", y = "Median strongest genomic relationship to training"
        ) + ggplot2::theme_bw()
      ggplot2::ggsave(file.path(out_dir, "05_relatedness_to_training.png"),
                      plot_rel, width = 10, height = 5, dpi = 230)
      print(plot_rel)

      # Check the association between genomic closeness and the amount of
      # variance resolved by posterior mean breeding values. Exploratory only:
      # shared years / population structure mean this is NOT a causal analysis.
      association <- train_decomp |>
        dplyr::left_join(relatedness_by_year |>
                           dplyr::select(year, median_best_G_to_train),
                         by = "year")
      plot_association <- ggplot2::ggplot(
        association,
        ggplot2::aes(x = median_best_G_to_train,
                     y = 100 * resolved_share, colour = method)
      ) +
        ggplot2::geom_point(size = 2) +
        ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.75) +
        ggplot2::labs(
          title = "Does stronger relatedness mean more resolved genetic variation?",
          subtitle = "Descriptive association only: not a causal test of accuracy",
          x = "Median maximum GRM relationship to training birds",
          y = "Variance of posterior means / total VA (%)"
        ) + ggplot2::theme_bw()
      ggplot2::ggsave(file.path(out_dir, "06_relatedness_vs_resolved_share.png"),
                      plot_association, width = 10, height = 5, dpi = 230)
      print(plot_association)

      # CALIBRATED COMPOSITION-ONLY BENCHMARK. Anchored to 2006 posterior
      # mean: NOT a separate fitted model, not an out-of-sample prediction.
      benchmark <- train_decomp |>
        dplyr::left_join(relatedness_by_year |>
                           dplyr::select(year, g_diversity_index), by = "year") |>
        dplyr::group_by(method) |>
        dplyr::arrange(year, .by_group = TRUE) |>
        dplyr::mutate(
          composition_only = dplyr::first(VA_total) * g_diversity_index / 100
        ) |>
        dplyr::ungroup() |>
        dplyr::select(method, year, VA_total, composition_only) |>
        tidyr::pivot_longer(cols = c(VA_total, composition_only),
                            names_to = "quantity", values_to = "VA")

      plot_benchmark <- ggplot2::ggplot(
        benchmark,
        ggplot2::aes(x = year, y = VA, colour = quantity, linetype = quantity)
      ) +
        ggplot2::geom_line(linewidth = 0.95) +
        ggplot2::geom_point(size = 1.5) +
        ggplot2::facet_wrap(~ method, ncol = 1, scales = "free_y") +
        ggplot2::labs(
          title = "Observed posterior train VA vs G-composition-only benchmark",
          subtitle = "Benchmark calibrated to 2006 and NOT a fitted-model prediction",
          x = "Observation year", y = expression(V[A]),
          colour = NULL, linetype = NULL
        ) + ggplot2::theme_bw()
      ggplot2::ggsave(file.path(out_dir, "07_GRM_benchmark.png"),
                      plot_benchmark, width = 10, height = 6, dpi = 230)
      print(plot_benchmark)
    }
  }
}

# -------------------------- 3: Optional BPCRR PC diversity ------------------
# PCs reflect genotype composition without using their fitted phenotype effects.
# Only calculate if biological bird IDs are explicitly provided as row names.
if (exists("pcs", envir = .GlobalEnv, inherits = FALSE) &&
    is.list(pcs) && !is.null(pcs$Z)) {
  Z <- pcs$Z
  z_ids <- rownames(Z)
  if (is.null(z_ids) || anyDuplicated(z_ids)) {
    message("pcs$Z has no unique biological bird ID row names; skipping PC diagnostic.")
  } else {
    pc_results <- lapply(seq_len(nrow(unseen_groups)), function(k) {
      yr <- unseen_groups$year[[k]]
      ids <- unique(as.character(unseen_groups$id1[[k]]))
      rows <- match(ids, z_ids)
      if (anyNA(rows) || length(rows) < 2L) {
        return(data.frame(year = yr, pc_score_diversity = NA_real_))
      }
      # Sum of between-bird PC score variances: trace of centered PC kernel.
      z_year <- as.matrix(Z[rows, , drop = FALSE])
      data.frame(year = yr, pc_score_diversity =
                   sum(apply(z_year, 2L, stats::var)))
    })
    pc_diversity <- dplyr::bind_rows(pc_results)
    if (all(is.finite(pc_diversity$pc_score_diversity)) &&
        pc_diversity$pc_score_diversity[[1]] > 0) {
      pc_diversity$pc_diversity_index <-
        100 * pc_diversity$pc_score_diversity /
        pc_diversity$pc_score_diversity[[1]]
      utils::write.csv(pc_diversity,
                       file.path(out_dir, "annual_PC_diversity.csv"),
                       row.names = FALSE)
      plot_PC <- ggplot2::ggplot(pc_diversity,
                                 ggplot2::aes(year, pc_diversity_index)) +
        ggplot2::geom_hline(yintercept = 100, linetype = "dashed",
                            colour = "grey60") +
        ggplot2::geom_line(linewidth = 0.9, colour = "#755A9E") +
        ggplot2::geom_point(colour = "#755A9E") +
        ggplot2::labs(
          title = "Between-bird PC-score diversity across observation years",
          subtitle = "Genotype-only proxy: sum of PC-score variances, 2006 = 100",
          x = "Observation year", y = "Relative PC-score diversity"
        ) + ggplot2::theme_bw()
      ggplot2::ggsave(file.path(out_dir, "08_PC_diversity_index.png"),
                      plot_PC, width = 10, height = 5, dpi = 230)
      print(plot_PC)
    } else {
      message("Some annual bird IDs could not be mapped to pcs$Z; skipped PC plot.")
    }
  }
}

cat("\nTrain VA diagnostics finished. Results in:", normalizePath(out_dir), "\n")
