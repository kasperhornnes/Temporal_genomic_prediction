# ============================================================
# 02_make_pcs.R
#
# Construct LD-pruned principal components for BPCRR.
# ============================================================

make_bpcrr_pcs <- function(
    prepared,
    n_pcs = 1000,
    ncores = 8,
    mem = 4000,
    out_dir = "data/bpcrr_pca"
) {

  pheno_data <- prepared$pheno_data
  geno_files <- prepared$geno_files

  # Preserve the individual ordering used for id1 in pheno_wrangle()
  analysis_inds <- unique(pheno_data$ringnr)

  if (!file.exists(geno_files[2])) {
    stop("Prepared PLINK .fam file is missing: ", geno_files[2])
  }

  qc_inds <- as.character(get_genotyped_inds(geno_files[2], sel = 1))
  if (length(qc_inds) != length(analysis_inds) ||
      !setequal(qc_inds, as.character(analysis_inds))) {
    stop("PLINK individuals do not match the current phenotype dataset.")
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  bfile <- sub("\\.fam$", "", geno_files[2])

  # Identify SNPs to retain after LD pruning
  prune_root <- file.path(out_dir, "ldprune")

  exit_code <- system2(
    get_plink_path(),
    paste0(
      "--bfile ", bfile, " ",
      "--indep-pairwise 1000kb 5 0.8 ",
      "--chr-set 32 ",
      "--threads ", ncores, " ",
      "--memory ", mem, " ",
      "--out ", prune_root
    )
  )

  if (exit_code != 0) {
    stop("PLINK LD pruning failed.")
  }

  # Create the LD-pruned genotype dataset
  pruned_root <- file.path(out_dir, "ldpruned_data")

  exit_code <- system2(
    get_plink_path(),
    paste0(
      "--bfile ", bfile, " ",
      "--extract ", prune_root, ".prune.in ",
      "--make-bed ",
      "--chr-set 32 ",
      "--threads ", ncores, " ",
      "--memory ", mem, " ",
      "--out ", pruned_root
    )
  )

  if (exit_code != 0) {
    stop("Creating LD-pruned genotype data failed.")
  }

  # Select analysis individuals for PCA
  fam <- read.table(paste0(pruned_root, ".fam"), stringsAsFactors = FALSE)
  colnames(fam)[1:2] <- c("FID", "IID")

  keep <- fam[
    as.character(fam$FID) %in% as.character(analysis_inds),
    c("FID", "IID")
  ]

  if (nrow(keep) != length(analysis_inds)) {
    stop("Not all phenotype individuals were found in the LD-pruned genotype data.")
  }

  keep_file <- file.path(out_dir, "keep.txt")
  write.table(
    keep,
    file = keep_file,
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  # Compute principal components with PLINK
  n_pcs <- min(n_pcs, length(analysis_inds) - 1)
  pca_root <- file.path(out_dir, "pca")

  exit_code <- system2(
    get_plink_path(),
    paste0(
      "--bfile ", pruned_root, " ",
      "--pca ", n_pcs, " header ",
      "--keep ", keep_file, " ",
      "--chr-set 32 ",
      "--memory ", mem, " ",
      "--threads ", ncores, " ",
      "--out ", pca_root
    )
  )

  if (exit_code != 0) {
    stop("PLINK PCA failed.")
  }

  # Read PCA results and align individuals with phenotype data
  pca <- data.table::fread(paste0(pca_root, ".eigenvec"), data.table = FALSE)
  eigenvalues <- data.table::fread(paste0(pca_root, ".eigenval"), data.table = FALSE)
  names(pca)[1:2] <- c("FID", "IID")

  idx <- match(as.character(analysis_inds), as.character(pca$FID))
  if (anyNA(idx)) {
    stop("Some analysis individuals are missing from the PCA output.")
  }

  pc_raw <- as.matrix(pca[idx, -(1:2), drop = FALSE])

  # Rescale PCs by their eigenvalues and normalize relative to PC1
  z_scaled <- sweep(
    pc_raw,
    2,
    sqrt(eigenvalues[[1]][seq_len(n_pcs)]),
    "*"
  )
  z_scaled_final <- z_scaled / sqrt(stats::var(z_scaled)[1, 1])
  rownames(z_scaled_final) <- as.character(analysis_inds)

  message(
    "BPCRR PCA preparation complete: ",
    nrow(z_scaled_final), " individuals, ",
    ncol(z_scaled_final), " PCs."
  )

  list(
    Z = z_scaled_final,
    eigenvalues = eigenvalues[[1]][seq_len(n_pcs)],
    analysis_inds = analysis_inds,
    n_pcs = n_pcs,
    pruned_bfile = pruned_root,
    pca_root = pca_root
  )
}
