# Recreate plot_va_main from saved VA posterior results, without fitting models.

library(dplyr)
library(ggplot2)
source("r/04_VA_evaluation.R")

# Saved experiment settings (match the filenames in results/VA).
sys_name <- "helgeland"
response <- "mass"
testing_n <- 2500
cutoff_year <- 2005
target_years <- 2006:2020
n_va_samples <- 2000
n_pcs_model <- 1500
pc_prior <- "inla_default"
varA_prior <- NULL

va_dir <- "results/VA"
plot_dir <- "results/plots/understanding/VA"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

testing_tag <- if (is.null(testing_n)) "all" else paste0("n", testing_n)
va_base_tag <- paste0(
  sys_name, "_", response, "_", testing_tag,
  "_cutoff_", cutoff_year,
  "_nsamp_", n_va_samples, "_decomp_v1"
)
bpcrr_prior_tag <- if (pc_prior == "fixed") {
  paste0("fixed_varA_", format(varA_prior, trim = TRUE))
} else {
  pc_prior
}

# These are saved posterior VA draws, NOT fitted INLA model objects.
va_files <- c(
  gblup_train = file.path(va_dir, paste0("gblup_train_", va_base_tag, ".rds")),
  gblup_full = file.path(va_dir, paste0("gblup_full_", va_base_tag, ".rds")),
  bpcrr_train = file.path(va_dir, paste0(
    "bpcrr_train_", va_base_tag, "_nPCs_", n_pcs_model,
    "_prior_", bpcrr_prior_tag, ".rds"
  )),
  bpcrr_full = file.path(va_dir, paste0(
    "bpcrr_full_", va_base_tag, "_nPCs_", n_pcs_model,
    "_prior_", bpcrr_prior_tag, ".rds"
  ))
)

missing_files <- va_files[!file.exists(va_files)]
if (length(missing_files) > 0L) {
  stop(
    "Saved VA results not found. No model fitting will be attempted:\n",
    paste(missing_files, collapse = "\n"),
    "\nCheck the settings above and your working directory."
  )
}

# Load existing draws only. No INLA fitting or posterior resampling occurs.
va_results <- lapply(va_files, readRDS)
for (name in names(va_results)) {
  result <- va_results[[name]]
  if (!is.list(result) || !all(c("draws", "decomposition") %in% names(result))) {
    stop("Unexpected saved VA result format in: ", va_files[[name]])
  }
}

va_draws <- dplyr::bind_rows(lapply(va_results, function(result) result$draws))
va_summary <- summarise_annual_va(va_draws)

# Same plot as plot_va_main in VA_temporal_prediction.R.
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
    ncol = 1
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

plot_name <- paste0("plot_va_main_", va_base_tag)
ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".png")),
  plot = plot_va_main, width = 10, height = 7, dpi = 300, bg = "white"
)
ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".pdf")),
  plot = plot_va_main, width = 10, height = 7, bg = "white"
)
utils::write.csv(
  va_summary,
  file = file.path(plot_dir, paste0(plot_name, "_summary.csv")),
  row.names = FALSE
)
message("Saved VA plot (PNG/PDF) and summary table to: ", plot_dir)
