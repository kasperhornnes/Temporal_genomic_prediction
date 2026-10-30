# ============================================================
# 03_bpcrr.R
#
# Fit temporal genomic prediction models using BPCRR.
# ============================================================

make_bpcrr_effects <- function(pc_prior = c("inla_default", "fixed")) {
  pc_prior <- match.arg(pc_prior)

  # Define the genomic PC effect and its precision prior
  if (pc_prior == "fixed") {
    genomic_effect <- paste0(
      "f(id1, ",
      "model = \"z\", ",
      "Z = Z_pc, ",
      "hyper = list(",
      "prec = list(",
      "initial = log(1 / u_prior_var), ",
      "fixed = TRUE",
      ")",
      "))"
    )
  } else {
    # Let INLA use its default prior for PC-effect precision
    genomic_effect <- paste0(
      "f(id1, ",
      "model = \"z\", ",
      "Z = Z_pc)"
    )
  }

  c(
    "1",

    # Fixed effects
    "sex",
    "month",
    "age",
    "f_roh",

    # Random environmental effects
    "f(hatch_year, model = \"iid\", hyper = prior$hyperpar_var)",
    "f(island, model = \"iid\", hyper = prior$hyperpar_var)",
    "f(id2, model = \"iid\", hyper = prior$hyperpar_var)",
    "f(day_session, model = \"iid\", hyper = prior$hyperpar_var)",

    # Genomic effect
    genomic_effect
  )
}

make_temporal_prior_bpcrr <- function(pheno_data, train_rows) {
  # Estimate prior parameters using training phenotypes only
  training_variance <- var(pheno_data$y[train_rows], na.rm = TRUE)

  make_prior(
    pc_prec_upper_var = training_variance / 3,
    var_init = training_variance / 5,
    tau = 0.05
  )
}

fit_temporal_bpcrr <- function(
    pheno_data,
    pcs,
    train_years,
    n_pcs = 1000,
    varA_prior = NULL,
    pc_prior = c("inla_default", "fixed"),
    verbose = TRUE,
    control.compute.config = FALSE,
    num.threads = 8,
    test_handling = c("remove", "NA")
) {
  pc_prior <- match.arg(pc_prior)
  test_handling <- match.arg(test_handling)

  # Select training observations
  split <- make_training_split(
    pheno_data = pheno_data,
    train_years = train_years
  )

  # Define the prior from training phenotypes
  prior <- make_temporal_prior_bpcrr(
    pheno_data = pheno_data,
    train_rows = split$train_rows
  )

  # Select the requested principal components
  if (n_pcs > ncol(pcs$Z)) {
    stop(
      "Requested ", n_pcs,
      " PCs, but only ", ncol(pcs$Z),
      " are available."
    )
  }

  Z_pc <- pcs$Z[, seq_len(n_pcs), drop = FALSE]

  # Define the precision of the genomic PC effects
  if (pc_prior == "fixed") {
    if (is.null(varA_prior)) {
      stop("When pc_prior = 'fixed', you must supply varA_prior.")
    }

    total_pc_variance <- sum(apply(Z_pc, 2, var))
    u_prior_var <- varA_prior / total_pc_variance
  } else {
    u_prior_var <- NA_real_
  }

  effects_vec <- make_bpcrr_effects(pc_prior = pc_prior)

  # Remove test observations or hide their phenotypes
  if (test_handling == "remove") {
    data_model <- pheno_data[split$train_rows, , drop = FALSE]
  } else {
    data_model <- pheno_data
  }

  data_model$y_na <- data_model$y
  if (test_handling == "NA") {
    data_model$y_na[!split$train_rows] <- NA_real_
  }

  # Fit BPCRR with INLA
  inla_formula <- stats::reformulate(effects_vec, response = "y_na")

  model <- INLA::inla(
    inla_formula,
    family = "gaussian",
    data = data_model,
    verbose = verbose,
    control.compute = list(config = control.compute.config),
    control.family = list(hyper = prior$hyperpar_var),
    num.threads = num.threads
  )

  # Return model and information needed for evaluation
  list(
    model = model,
    data = data_model,
    train_rows = split$train_rows,
    train_years = split$train_years,
    training_birds = split$training_birds,
    n_training_obs = split$n_training_obs,
    n_training_birds = split$n_training_birds,
    last_training_year = max(split$train_years),
    n_pcs = n_pcs,
    pc_prior = pc_prior,
    varA_prior = varA_prior,
    u_prior_var = u_prior_var,
    Z_pc = Z_pc,
    method = "BPCRR",
    test_handling = test_handling
  )
}
