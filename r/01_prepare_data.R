# =============================================================================
# 01_prepare_data.R
#
# Prepare phenotype data and QC-filtered genotypes for genomic prediction.
# Requires the utility functions in func.R.
# =============================================================================

prepare_data <- function(
    pheno_file,
    orig_geno_files,
    islands,
    sys_name,
    froh_file,
    response_colname = "body_mass",
    response = "mass",
    testing = NULL,
    qc_filters = list(
      genorate_ind = 0.05,
      genorate_snp = 0.10,
      maf = 0.01
    ),
    ncores = 8,
    mem = 8 * 6000,
    qc_dir = NULL
) {

  # Check required input files and PLINK
  if (!file.exists(pheno_file)) {
    stop("Phenotype file not found: ", pheno_file)
  }

  missing_geno_files <- orig_geno_files[!file.exists(orig_geno_files)]
  if (length(missing_geno_files) > 0) {
    stop("Missing genotype file(s):\n", paste(missing_geno_files, collapse = "\n"))
  }

  if (!file.exists(froh_file)) {
    stop("FROH file not found: ", froh_file)
  }

  if (!file.exists(get_plink_path())) {
    stop("PLINK executable not found at: ", get_plink_path())
  }

  # Overall genomic quality control
  genotyped_inds <- get_genotyped_inds(orig_geno_files[3], sel = 1)

  qc_overall <- do_qc(
    fam_file = orig_geno_files[3],
    ncores = ncores,
    mem = mem,
    qc_filt = qc_filters,
    keep_inds = genotyped_inds,
    sys = "",
    resp = "overall",
    out_dir = if (is.null(qc_dir)) NULL else file.path(qc_dir, "overall")
  )

  genotyped_inds_qc <- get_genotyped_inds(qc_overall[2], sel = 1)

  # Select phenotype observations for the analysis
  pheno_data <- pheno_wrangle(
    filepath = pheno_file,
    genotyped_inds = genotyped_inds_qc,
    islands = islands,
    y_col_name = response_colname,
    testing = testing
  )

  pheno_data$year_num <- as.numeric(as.character(pheno_data$year))

  # Match genomic inbreeding coefficients by bird ID
  froh <- data.table::fread(froh_file, data.table = FALSE)
  idx <- match(as.character(pheno_data$ringnr), as.character(froh$FID))

  if (all(is.na(idx))) {
    stop("No phenotype IDs matched the FROH file.")
  }

  pheno_data$f_roh <- froh[["FROH2.5"]][idx]

  unique_birds <- !duplicated(pheno_data$ringnr)
  n_birds <- sum(unique_birds)
  n_unmatched <- sum(is.na(idx[unique_birds]))
  n_missing_froh <- sum(
    !is.na(idx[unique_birds]) & is.na(pheno_data$f_roh[unique_birds])
  )

  if (n_unmatched > 0) {
    warning(
      "FROH: ", n_unmatched, " of ", n_birds,
      " birds have no match in the FROH file (",
      round(100 * n_unmatched / n_birds, 2), "%)."
    )
  }

  if (n_missing_froh > 0) {
    warning(
      "FROH: ", n_missing_froh, " of ", n_birds,
      " birds are matched but have a missing FROH2.5 value (",
      round(100 * n_missing_froh / n_birds, 2), "%)."
    )
  }

  if (n_unmatched == 0 && n_missing_froh == 0) {
    message("FROH: All ", n_birds, " birds matched successfully.")
  }

  # Final genomic QC for phenotyped individuals
  analysis_inds <- unique(pheno_data$ringnr)

  geno_files <- do_qc(
    fam_file = qc_overall[2],
    ncores = ncores,
    mem = mem,
    qc_filt = qc_filters,
    keep_inds = analysis_inds,
    sys = sys_name,
    resp = response,
    out_dir = if (is.null(qc_dir)) NULL else file.path(qc_dir, "analysis")
  )

  qc_inds <- as.character(get_genotyped_inds(geno_files[2], sel = 1))
  if (length(qc_inds) != length(analysis_inds) ||
      !setequal(qc_inds, as.character(analysis_inds))) {
    stop("Final QC individuals do not match phenotype individuals.")
  }

  # Summary
  bim_file <- sub("\\.fam$", ".bim", geno_files[2],
                  ignore.case = TRUE)

  stopifnot(file.exists(bim_file))

  n_snps <- nrow(data.table::fread(bim_file,
                                   header = FALSE))

  message("Data preparation complete.")
  message("Number of phenotype observations: ", nrow(pheno_data))
  message("Number of unique individuals: ", length(analysis_inds))
  message("Number of SNPs after QC: ", n_snps)
  message("Years: ", min(pheno_data$year_num),
          " - ", max(pheno_data$year_num))

  list(
    pheno_data = pheno_data,
    analysis_inds = analysis_inds,
    geno_files = geno_files,
    qc_overall = qc_overall,
    qc_filters = qc_filters,
    response = response,
    response_colname = response_colname,
    sys_name = sys_name
  )
}
