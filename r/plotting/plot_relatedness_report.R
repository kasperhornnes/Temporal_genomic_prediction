# ============================================================
# plot_relatedness_report.R
#
# Plot genomic relatedness to the training population using
# saved phenotypes and GRM (no model fitting).
#
# Run from the project root:
# source("scripts/plot_relatedness_report.R")
# ============================================================

library(ggplot2)

source("r/plotting/helper_relatedness_report.R")

# Experiment settings
sys_name <- "helgeland"
trait <- "mass"  # "mass", "tarsus", or "wing"
testing_tag <- "all"
analysis_version <- "v1"

# Forward prediction experiment
train_years <- 1998:2010
target_years <- 2011:2020
example_years <- c(2011, 2020)

threshold_low <- 0.20
threshold_high <- 0.40

# Report colours (same blue and coral as unseen-accuracy figure)
color_main <- "#5AA6E8"
color_second <- "#F26D5B"
color_bars <- "#5AA6E8"

# File paths
cache_dir <- "results/cache"
plot_dir <- "results/plots/report/relatedness"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

run_tag <- paste(sys_name, trait, testing_tag, analysis_version, sep = "_")
prepared_file <- file.path(
  cache_dir, paste0("prepared_", run_tag, ".rds")
)
grm_file <- file.path(
  cache_dir, paste0("grm_", run_tag, "_LDpruned.rds")
)

for (file in c(prepared_file, grm_file)) {
  if (!file.exists(file)) {
    stop("Missing file: ", file)
  }
}

# Load saved phenotype data and GRM
prepared <- readRDS(prepared_file)
grm <- readRDS(grm_file)

# Calculate relatedness summaries
relatedness <- calculate_relatedness_report(
  pheno_data = prepared$pheno_data,
  grm = grm$grm,
  train_years = train_years,
  target_years = target_years,
  example_years = example_years,
  threshold_low = threshold_low,
  threshold_high = threshold_high
)

# Plot the four panels
plot_relatedness <- plot_relatedness_report(
  relatedness_data = relatedness,
  target_years = target_years,
  example_years = example_years,
  threshold_low = threshold_low,
  color_main = color_main,
  color_second = color_second,
  color_bars = color_bars
)

print(plot_relatedness)

# Save figure (PDF for Overleaf and PNG for viewing)
plot_name <- paste0(
  "relatedness_report_", run_tag, "_cutoff_", max(train_years)
)

ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".pdf")),
  plot = plot_relatedness,
  width = 190,
  height = 165,
  units = "mm",
  bg = "white"
)

ggplot2::ggsave(
  filename = file.path(plot_dir, paste0(plot_name, ".png")),
  plot = plot_relatedness,
  width = 190,
  height = 165,
  units = "mm",
  dpi = 300,
  bg = "white"
)

# Save summaries and IDs of selected example birds
utils::write.csv(
  relatedness$annual,
  file.path(plot_dir, paste0(plot_name, "_annual.csv")),
  row.names = FALSE
)
utils::write.csv(
  relatedness$thresholds,
  file.path(plot_dir, paste0(plot_name, "_thresholds.csv")),
  row.names = FALSE
)
utils::write.csv(
  relatedness$example_birds,
  file.path(plot_dir, paste0(plot_name, "_example_birds.csv")),
  row.names = FALSE
)

message("Figures saved to: ", plot_dir)
