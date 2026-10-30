# =============================================================================
# func.R
#
# Utility functions for genomic data preparation, GRM construction,
# and genomic prediction with INLA.
# =============================================================================


# Genotype and phenotype preparation ------------------------------------------

get_plink_path <- function() {
  "PLINK/plink"
}

get_genotyped_inds <- function(fam_file, sel = 2) {
  # PLINK .fam columns: 1 = family ID (FID), 2 = individual ID (IID).
  fread(fam_file, select = sel, data.table = FALSE, header = FALSE)[, 1]
}

do_qc <- function(fam_file,
                  ncores,
                  mem,
                  qc_filt,
                  keep_inds,
                  sys,
                  resp,
                  out_dir = NULL) {


  file_root <- sub("\\.fam$", "", fam_file)

  dir <- if (is.null(out_dir)) {
    paste0("data/qc_", resp, "_", sys)
  } else {
    out_dir
  }

  fam <- fread(fam_file, select = c(1, 2), data.table = FALSE, header = FALSE)
  fam_keep <- fam[fam$V1 %in% keep_inds, ]

  # Exclude flagged samples and keep the last genotype record per bird.
  fam_keep <- fam_keep[!grepl(".*HIGHHET.*", fam_keep$V2), ]
  fam_keep <- fam_keep[!grepl(".*MISSEX.*", fam_keep$V2), ]
  fam_keep <- fam_keep[!duplicated(fam_keep$V1, fromLast = TRUE), ]

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write.table(
    fam_keep,
    file = paste0(dir, "/keep.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  # Apply SNP and individual QC filters in PLINK.
  exit_code <- system2(
    get_plink_path(),
    paste0(
      "--bfile ", file_root, " ",
      "--make-bed ",
      "--freq ",
      "--maf ", qc_filt$maf, " ",
      "--geno ", qc_filt$genorate_snp, " ",
      "--mind ", qc_filt$genorate_ind, " ",
      "--chr-set 32 ",
      "--memory ", mem, " ",
      "--keep ", dir, "/keep.txt ",
      "--threads ", ncores, " ",
      "--out ", dir, "/qc"
    )
  )

  if (exit_code != 0) {
    stop("Error in plink")
  }

  paste0(dir, "/", c("keep.txt", paste0("qc.", c("fam", "bim", "bed", "frq"))))
}

pheno_wrangle <- function(filepath,
                          genotyped_inds,
                          islands,
                          y_col_name,
                          testing = NULL) {

  dat <- fread(file = filepath, header = TRUE, data.table = FALSE) %>%
    dplyr::filter(ringnr %in% genotyped_inds) %>%
    dplyr::filter(!is.na(get(y_col_name))) %>%
    dplyr::filter(locality %in% islands)

  # Treat Lurøy and Onøy as the same first-island group.
  dat$first_locality <- ifelse(
    dat$first_locality %in% c(331, 332), 33, dat$first_locality
  )

  stopifnot(all(dat$adult_sex %in% c(1, 2)))

  # Keep repeated measurements and assign a shared ID to each bird.
  dat <- data.frame(
    ringnr = dat$ringnr,
    sex = factor(ifelse(dat$adult_sex == 1, "m", "f")),
    y = dat[, y_col_name],
    year = factor(dat$year),
    month = factor(dat$month),
    island = factor(dat$locality),
    hatch_year = factor(dat$hatch_year),
    first_island = factor(dat$first_locality),
    age = dat$year - dat$hatch_year,
    day_session = interaction(
      dat$ringnr, dat$year, dat$month, dat$day, drop = TRUE
    ),
    id1 = match(dat$ringnr, unique(dat$ringnr)),
    id2 = match(dat$ringnr, unique(dat$ringnr))
  )

  # Optionally sample observations for development, retaining every island.
  if (!is.null(testing)) {
    s <- sort(sample(dim(dat)[1], testing))
    while (any(summary(dat$island[s]) == 0)) {
      s <- sample(dim(dat)[1], testing)
    }
    dat <- dat[s, ]
    dat$id1 <- dat$id2 <- match(dat$ringnr, unique(dat$ringnr))
  }

  dat
}


# Genomic relationship matrix -------------------------------------------------

make_raw_grm <- function(analysis_inds,
                         bfile,
                         frq_file,
                         test_islands = NULL,
                         train_islands = NULL,
                         ncores,
                         mem,
                         genorate_ind,
                         genorate_snp,
                         maf,
                         response,
                         geno_set,
                         rel_cutoff = 1 - 1e-8,
                         out_dir = NULL) {

  dir <- if (is.null(out_dir)) {
    paste0("data/grm_", response, "_", geno_set)
  } else {
    out_dir
  }

  if (!is.null(train_islands)) {
    dir <- paste0(dir, "_train", train_islands$code)
  }
  if (!is.null(test_islands)) {
    dir <- paste0(dir, "_test", test_islands$code)
  }

  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  fam <- fread(file = paste0(bfile, ".fam"), header = FALSE)
  write.table(
    fam[fam$V1 %in% analysis_inds, ],
    file = paste0(dir, "/keep.txt"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  # Construct the sample covariance matrix using PLINK.
  exit_code <- system2(
    get_plink_path(),
    paste0(
      "--bfile ", bfile, " ",
      "--maf ", maf, " ",
      "--keep ", dir, "/keep.txt ",
      "--geno ", genorate_snp, " ",
      "--mind ", genorate_ind, " ",
      "--chr-set 32 ",
      "--memory ", mem, " ",
      "--read-freq ", frq_file, " ",
      "--rel-cutoff ", rel_cutoff, " ",
      "--make-rel square bin cov ",
      "--make-just-bim ",
      "--threads ", ncores, " ",
      "--out ", dir, "/grm"
    )
  )

  if (exit_code != 0) {
    stop("Error in plink")
  }

  paste0(dir, "/grm.", c("rel.id", "rel.bin", "bim"))
}

compute_grm_obj <- function(frq_file,
                            rel_file,
                            id_file,
                            bim_file,
                            pheno_data,
                            id_col) {

  snps <- fread(file = bim_file, select = 2, data.table = FALSE, header = FALSE)
  frq <- fread(file = frq_file, select = c("SNP", "MAF"), header = TRUE)
  frq_inc <- frq[frq$SNP %in% snps$V2]
  ids <- fread(
    file = id_file, select = id_col, data.table = FALSE, header = FALSE
  )[, 1]
  n <- length(ids)

  # Rescale the PLINK covariance matrix to the VanRaden GRM.
  vr_grm <- matrix(readBin(rel_file, "numeric", n ^ 2), nrow = n) *
    (dim(frq_inc)[1] - 1) /
    (2 * sum(frq_inc$MAF * (1 - frq_inc$MAF)))

  # Label rows and columns using the phenotype IDs used by INLA.
  dimnames(vr_grm)[[1]] <- dimnames(vr_grm)[[2]] <-
    pheno_data[match(ids, pheno_data$ringnr), "id1"]

  if (!isSymmetric(vr_grm)) {
    stop("GRM not symmetric")
  }

  # Ensure positive definiteness before inverting the GRM.
  e_vals <- eigen(vr_grm, only.values = TRUE)$values
  add_val <- ifelse(tail(e_vals, 1) < 0, -tail(e_vals, 1), 0) + 1e-9
  vr_grm <- vr_grm + diag(add_val, nrow(vr_grm))

  e_vals_new <- eigen(vr_grm, only.values = TRUE)$values
  if (!all(Im(e_vals_new) == 0 & Re(e_vals_new) > 0)) {
    stop("GRM not positive definite")
  }

  lst(grm = vr_grm, inv_grm = solve(vr_grm), add_val)
}


# Model priors, cross-validation and posterior summaries ----------------------

make_prior <- function(pc_prec_upper_var,
                       var_init,
                       tau = 0.05,
                       ...) {

  hyperpar_var <- list(
    prec = list(
      initial = log(1 / var_init),
      prior = "pc.prec",
      param = c(sqrt(pc_prec_upper_var), tau),
      fixed = FALSE
    )
  )

  lst(hyperpar_var)
}

make_cv_test_sets <- function(analysis_inds, num_folds = 10) {
  n <- length(analysis_inds)

  # Divide individuals, rather than observations, into CV folds.
  scrambled <- sample(n)
  folds <- cut(seq_len(n), num_folds)
  levels(folds) <- seq_len(num_folds)

  lapply(1:num_folds, function(fo) {
    x <- analysis_inds[sort(scrambled[folds == fo])]
    attributes(x) <- list(fo = fo)
    x
  })
}



inla_posterior_variances <- function(prec_marginal) {
  sigma_marg <- INLA::inla.tmarginal(function(x) 1 / x, prec_marginal)
  INLA::inla.zmarginal(sigma_marg, silent = TRUE)
}

extract_stats <- function(post_sample) {
  mean <- mean(post_sample)
  sd <- sd(post_sample)
  var <- var(post_sample)
  mode <- suppressWarnings(MCMCglmm::posterior.mode(post_sample))
  median <- median(post_sample)
  hpd_lower <- hdi(post_sample)["lower"]
  hpd_upper <- hdi(post_sample)["upper"]

  lst(mean, mode, median, sd, var, hpd_lower, hpd_upper)
}


# Caching and temporal model fitting ------------------------------------------

load_or_run <- function(file, fun, force = FALSE) {
  if (file.exists(file) && !force) {
    message("Loading existing object: ", file)
    return(readRDS(file))
  }

  message("Object not found. Running analysis...")
  object <- fun()
  saveRDS(object, file = file)
  message("Saved object: ", file)

  object
}

make_training_split <- function(pheno_data, train_years) {
  if (missing(train_years) || length(train_years) == 0) {
    stop("train_years must contain at least one year.")
  }

  requested_train_years <- sort(unique(as.integer(train_years)))
  available_years <- sort(unique(pheno_data$year_num[
    !is.na(pheno_data$year_num)
  ]))

  missing_years <- setdiff(requested_train_years, available_years)
  if (length(missing_years) > 0) {
    warning(
      "These requested training years are not present in pheno_data: ",
      paste(missing_years, collapse = ", ")
    )
  }

  train_years <- intersect(requested_train_years, available_years)
  train_rows <- pheno_data$year_num %in% train_years

  if (sum(train_rows) == 0) {
    stop("No training observations selected.")
  }

  training_birds <- unique(pheno_data$ringnr[train_rows])

  list(
    train_rows = train_rows,
    train_years = train_years,
    training_birds = training_birds,
    n_training_obs = sum(train_rows),
    n_training_birds = length(training_birds)
  )
}

run_gp_training <- function(pheno_data,
                            train_rows,
                            inverse_relatedness_matrix,
                            effects_vec,
                            prior,
                            verbose = TRUE,
                            control.compute.config = FALSE,
                            test_handling = c("remove", "NA")) {

  test_handling <- match.arg(test_handling)

  if (!is.logical(train_rows)) {
    stop("train_rows must be a logical vector.")
  }
  if (length(train_rows) != nrow(pheno_data)) {
    stop("train_rows must have length equal to nrow(pheno_data).")
  }

  # Either exclude test rows or retain them with missing phenotypes.
  if (test_handling == "remove") {
    data_model <- pheno_data[train_rows, , drop = FALSE]
  } else {
    data_model <- pheno_data
  }

  data_model$y_na <- data_model$y
  if (test_handling == "NA") {
    data_model$y_na[!train_rows] <- NA
  }

  inla_formula <- stats::reformulate(effects_vec, response = "y_na")

  model <- INLA::inla(
    inla_formula,
    family = "gaussian",
    data = data_model,
    verbose = verbose,
    control.compute = list(config = control.compute.config),
    control.family = list(hyper = prior$hyperpar_var)
  )

  list(
    model = model,
    data = data_model,
    test_handling = test_handling
  )
}
