# =============================================================================
# postprocess_VA_PC_adjustment.R
#
# Rescale saved BPCRR annual VA using the genomic variation represented by
# the first 1500 PCs. The denominator is the trace of PLINK's PCA relationship
# matrix (NOT the number of birds).
#
# If the trace has already been verified, reuse it. Otherwise, calculate it
# once from the original LD-pruned PLINK data and save it for later runs.
# No INLA refitting, PCA recomputation, or posterior sampling is needed.
#
# Run from the project root:
#   source("r/postprocess_VA_PC_adjustment.R")
# =============================================================================

# Settings for the completed VA experiments
traits <- c("mass", "tarsus", "wing")
chunk_sizes <- c(mass = 50, tarsus = 250, wing = 250)
n_pcs <- 1500L
cache_dir <- "results/cache"
va_dir <- "results/VA"
coverage_file <- "results/tables/PCA_variance_coverage_verified.csv"
force_recompute_trace <- FALSE  # Set TRUE after changing genotype/QC inputs

# Read the diagonal sum of PLINK's square, double-precision .rel.bin matrix.
read_relationship_trace <- function(bin_path, n) {
  expected_bytes <- as.double(n) * n * 8
  if (!file.exists(bin_path) || file.info(bin_path)$size != expected_bytes) {
    stop("Missing or incorrectly sized PLINK relationship matrix: ", bin_path)
  }
  con <- base::file(bin_path, open = "rb")
  on.exit(close(con))
  x <- readBin(con, what = "numeric", n = n * n,
               size = 8L, endian = "little")
  if (length(x) != n * n) stop("Incomplete PLINK relationship matrix: ", bin_path)
  sum(x[seq.int(1L, length(x), by = n + 1L)])
}

# Compute the trace only if no matching cached value is available.
get_pca_trace <- function(trait, pcs, eigen_sum, cached_coverage) {
  n <- nrow(pcs$Z)
  old <- cached_coverage[cached_coverage$trait == trait, , drop = FALSE]
  required <- c("n_birds", "n_PCs", "sum_first_1500_eigenvalues",
                "trace_PCA_relationship")

  if (!force_recompute_trace && nrow(old) == 1L &&
      all(required %in% names(old)) &&
      isTRUE(old$n_birds == n) &&
      isTRUE(old$n_PCs == n_pcs) &&
      isTRUE(all.equal(old$sum_first_1500_eigenvalues, eigen_sum,
                       tolerance = 1e-7)) &&
      is.finite(old$trace_PCA_relationship) &&
      old$trace_PCA_relationship > 0) {
    message("Using cached PCA trace for ", trait)
    return(old$trace_PCA_relationship)
  }

  message("PCA trace missing or outdated for ", trait, "; calculating with PLINK...")
  plink <- if (file.exists("PLINK/plink")) "PLINK/plink" else Sys.which("plink")
  if (!nzchar(plink)) {
    stop("PLINK not found. Place it at PLINK/plink or add it to PATH.")
  }

  # These files were created by 02_make_pcs.R when the PCs were calculated.
  bfile <- pcs$pruned_bfile
  if (is.null(bfile) || length(bfile) != 1L || !nzchar(bfile)) {
    stop("PCA cache has no pruned_bfile path for ", trait)
  }
  keep <- file.path(dirname(bfile), "keep.txt")
  inputs <- c(keep, paste0(bfile, c(".bed", ".bim", ".fam")))
  if (any(!file.exists(inputs))) {
    stop("Missing original PCA genotype input for ", trait, ":\n",
         paste(inputs[!file.exists(inputs)], collapse = "\n"),
         "\nRun the PCA data-preparation step before this script.")
  }

  # Match the birds used for PCA. The relationship matrix must come from
  # exactly the same individuals and LD-pruned SNP dataset.
  keep_ids <- read.table(keep, header = FALSE, stringsAsFactors = FALSE)
  ids <- as.character(pcs$analysis_inds)
  if (nrow(keep_ids) != n || length(ids) != n ||
      !setequal(as.character(keep_ids[[1L]]), ids)) {
    stop("The saved PCA and PLINK keep-file contain different birds for ", trait)
  }

  out <- file.path(dirname(bfile), "pca_trace_for_VA_adjustment")
  status <- system2(plink, args = c(
    "--bfile", shQuote(bfile),
    "--keep", shQuote(keep),
    "--chr-set", "32",
    "--make-rel", "square", "bin",  # Same variance-standardized matrix as PCA
    "--memory", "4000", "--threads", "8",
    "--out", shQuote(out)
  ))
  if (!identical(as.integer(status), 0L)) {
    stop("PLINK --make-rel failed for ", trait,
         ". See ", out, ".log")
  }

  rel_id_file <- paste0(out, ".rel.id")
  if (!file.exists(rel_id_file)) stop("PLINK did not write ", rel_id_file)
  rel_ids <- read.table(rel_id_file, header = FALSE, stringsAsFactors = FALSE)
  if (nrow(rel_ids) != n ||
      !setequal(as.character(rel_ids[[1L]]), ids)) {
    stop("PLINK relationship-matrix birds differ from cached PCA for ", trait)
  }

  trace <- read_relationship_trace(paste0(out, ".rel.bin"), n)
  unlink(paste0(out, c(".rel.bin", ".rel.id")))  # Keep only the small trace.
  if (!is.finite(trace) || trace <= 0) stop("Invalid PCA trace for ", trait)
  trace
}

# Read any existing verified trace table. New traits will be added below.
dir.create(dirname(coverage_file), recursive = TRUE, showWarnings = FALSE)
if (file.exists(coverage_file)) {
  coverage <- read.csv(coverage_file, stringsAsFactors = FALSE)
  if (!"trait" %in% names(coverage)) stop("Invalid coverage file: ", coverage_file)
} else {
  coverage <- data.frame(trait = character())
}

result_dirs <- list.dirs(va_dir, recursive = FALSE, full.names = TRUE)

for (trait in traits) {
  # Use the eigenvalues SAVED with the fitted BPCRR PCA, not PLINK's
  # intermediate .eigenval file (which could have been overwritten).
  pcs_file <- file.path(cache_dir,
    paste0("pcs_helgeland_", trait, "_all_v1_nPCs_max=1500.rds"))
  if (!file.exists(pcs_file)) stop("Missing PCA cache: ", pcs_file)
  pcs <- readRDS(pcs_file)
  if (ncol(pcs$Z) < n_pcs || length(pcs$eigenvalues) < n_pcs) {
    stop("Not enough saved PCs/eigenvalues for ", trait)
  }
  eig <- as.numeric(pcs$eigenvalues[seq_len(n_pcs)])
  if (any(!is.finite(eig)) || any(eig < 0)) {
    stop("Invalid saved PCA eigenvalues for ", trait)
  }
  eigen_sum <- sum(eig)
  n <- nrow(pcs$Z)

  trace <- get_pca_trace(trait, pcs, eigen_sum, coverage)
  p_explained <- eigen_sum / trace
  if (!is.finite(p_explained) || p_explained <= 0 || p_explained > 1) {
    stop("Invalid PC explained fraction for ", trait, ": ", p_explained)
  }

  # Cache the exact denominator; next run will not need PLINK.
  new_row <- data.frame(
    trait = trait,
    n_birds = n,
    n_PCs = n_pcs,
    sum_first_1500_eigenvalues = eigen_sum,
    trace_PCA_relationship = trace,
    approximate_percent = 100 * eigen_sum / n,
    exact_percent = 100 * p_explained,
    percentage_point_difference = 100 * (p_explained - eigen_sum / n)
  )
  # Retain other trait rows, even if only one trace had to be recomputed.
  if (!all(names(new_row) %in% names(coverage))) {
    coverage <- coverage[0, "trait", drop = FALSE]
  }
  coverage <- rbind(coverage[coverage$trait != trait, names(new_row), drop = FALSE],
                    new_row)
  write.csv(coverage[order(coverage$trait), ], coverage_file, row.names = FALSE)

  # Find the completed VA run for this trait.
  prefix <- paste0("helgeland_", trait,
                   "_all_v1_train1998-2010_target2011-2020_full")
  suffix <- paste0("_nPCs1500_prior_inla_default_nsamp1500_chunk",
                   chunk_sizes[[trait]], "_seed2_groups_v2")
  matches <- result_dirs[
    startsWith(basename(result_dirs), prefix) &
      endsWith(basename(result_dirs), suffix)
  ]
  if (length(matches) != 1L) {
    stop("Expected one completed VA results directory for ", trait,
         ", found ", length(matches))
  }

  source_file <- file.path(matches, "va_summary.csv")
  if (!file.exists(source_file)) stop("Missing original VA summary: ", source_file)
  original <- read.csv(source_file, stringsAsFactors = FALSE)
  required <- c("method", "VA_mean", "VA_lower", "VA_upper")
  if (!all(required %in% names(original))) {
    stop("Missing VA columns in ", source_file)
  }
  if (!all(c("GBLUP", "BPCRR") %in% original$method)) {
    stop("Expected both GBLUP and BPCRR in ", source_file)
  }

  # Apply the fixed multiplicative factor to BPCRR only. Always start from
  # va_summary.csv so rerunning the script NEVER applies the factor twice.
  adjusted <- original
  bpcrr <- adjusted$method == "BPCRR"
  va_cols <- intersect(
    c("VA_mean", "VA_median", "VA_sd", "VA_lower", "VA_upper",
      "CI_width", "VA_mean_MCSE"),
    names(adjusted)
  )
  for (col in va_cols) {
    adjusted[[col]][bpcrr] <- adjusted[[col]][bpcrr] / p_explained
  }
  adjusted$PC_variance_explained_exact <- p_explained
  adjusted$PC_adjustment_factor <- ifelse(bpcrr, 1 / p_explained, 1)

  output <- file.path(matches, "va_summary_PC_adjusted.csv")
  write.csv(adjusted, output, row.names = FALSE)
  message(sprintf("%s: %.3f%% of genomic variation; BPCRR x %.4f",
                  trait, 100 * p_explained, 1 / p_explained))
  message("Saved: ", output)
}

cat("\nSaved PCA coverage: ", coverage_file, "\n", sep = "")
cat("Original VA summaries and GAM estimates were not changed.\n")
# NOTE: Scaling by inverse PC coverage is an exploratory sensitivity
# adjustment. Genomic variation explained is not necessarily the same
# as trait-specific additive genetic variance explained.
