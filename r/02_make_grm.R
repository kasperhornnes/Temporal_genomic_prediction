# ============================================================
# 02_make_grm.R
#
# Construct the genomic relatedness matrix (GRM) for GBLUP.
# ============================================================

make_analysis_grm <- function(
    prepared,
    bfile = NULL,
    ncores = 8,
    mem = 8 * 6000,
    out_dir = NULL
) {

  # Extract prepared phenotype and genotype data
  pheno_data <- prepared$pheno_data
  geno_files <- prepared$geno_files
  qc_filters <- prepared$qc_filters
  response <- prepared$response
  sys_name <- prepared$sys_name
  analysis_inds <- unique(pheno_data$ringnr)

  # Select QC genotypes or a supplied dataset (e.g. LD-pruned SNPs from BPCRR)
  if (is.null(bfile)) {
    bfile <- sub("\\.fam$", "", geno_files[2])
    geno_set <- paste0(sys_name, "_70K")
  } else {
    geno_set <- paste0(sys_name, "_70K_LDpruned")
  }

  # Confirm genotype and phenotype individuals match
  fam_file <- paste0(bfile, ".fam")
  if (!file.exists(fam_file)) {
    stop("PLINK .fam file is missing: ", fam_file)
  }

  geno_inds <- as.character(get_genotyped_inds(fam_file, sel = 1))
  if (length(geno_inds) != length(analysis_inds) ||
      !setequal(geno_inds, as.character(analysis_inds))) {
    stop("GRM genotype individuals do not match phenotype individuals.")
  }

  # Construct raw GRM files using PLINK
  grm_files <- make_raw_grm(
    analysis_inds = analysis_inds,
    bfile = bfile,
    frq_file = geno_files[5],
    genorate_ind = qc_filters$genorate_ind,
    genorate_snp = qc_filters$genorate_snp,
    ncores = ncores,
    mem = mem,
    maf = qc_filters$maf,
    response = response,
    geno_set = geno_set,
    out_dir = out_dir
  )

  # Compute the scaled GRM and its inverse
  grm_obj <- compute_grm_obj(
    frq_file = geno_files[5],
    rel_file = grm_files[2],
    id_file = grm_files[1],
    bim_file = grm_files[3],
    pheno_data = pheno_data,
    id_col = 1
  )

  # Validate GRM dimensions and individual IDs
  if (nrow(grm_obj$grm) != length(analysis_inds) ||
      anyNA(rownames(grm_obj$grm)) ||
      !setequal(rownames(grm_obj$grm), as.character(seq_along(analysis_inds)))) {
    stop("GRM dimensions or individual IDs do not match phenotype data.")
  }

  message("GRM construction complete: ", nrow(grm_obj$grm), " individuals.")

  list(
    grm = grm_obj$grm,
    inv_grm = grm_obj$inv_grm,
    add_val = grm_obj$add_val,
    grm_files = grm_files,
    bfile = bfile
  )
}
