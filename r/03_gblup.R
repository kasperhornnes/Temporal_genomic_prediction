# ============================================================
# 03_gblup.R
#
# Fit temporal genomic prediction models using GBLUP.
# ============================================================

make_gblup_effects <- function() {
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

    # Genomic breeding value
    paste0(
      "f(id1, ",
      "values = as.numeric(colnames(inverse_relatedness_matrix)), ",
      "model = \"generic0\", ",
      "hyper = prior$hyperpar_var, ",
      "constr = FALSE, ",
      "Cmatrix = inverse_relatedness_matrix)"
    )
  )
}

make_temporal_prior <- function(pheno_data, train_rows) {
  # Estimate prior parameters using training phenotypes only
  training_variance <- var(pheno_data$y[train_rows], na.rm = TRUE)

  make_prior(
    pc_prec_upper_var = training_variance / 3,
    var_init = training_variance / 5,
    tau = 0.05
  )
}

fit_temporal_gblup <- function(
    pheno_data,
    inverse_relatedness_matrix,
    train_years,
    verbose = TRUE,
    control.compute.config = FALSE,
    test_handling = c("remove", "NA")
) {
  test_handling <- match.arg(test_handling)

  # Select training observations
  split <- make_training_split(
    pheno_data = pheno_data,
    train_years = train_years
  )

  # Define prior and model effects
  prior <- make_temporal_prior(
    pheno_data = pheno_data,
    train_rows = split$train_rows
  )
  effects_vec <- make_gblup_effects()

  # Fit GBLUP
  fit <- run_gp_training(
    pheno_data = pheno_data,
    train_rows = split$train_rows,
    inverse_relatedness_matrix = inverse_relatedness_matrix,
    effects_vec = effects_vec,
    prior = prior,
    verbose = verbose,
    control.compute.config = control.compute.config,
    test_handling = test_handling
  )

  # Store training information for evaluation
  fit$train_rows <- split$train_rows
  fit$train_years <- split$train_years
  fit$training_birds <- split$training_birds
  fit$n_training_obs <- split$n_training_obs
  fit$n_training_birds <- split$n_training_birds
  fit$last_training_year <- max(split$train_years)
  fit$method <- "GBLUP"

  fit
}
