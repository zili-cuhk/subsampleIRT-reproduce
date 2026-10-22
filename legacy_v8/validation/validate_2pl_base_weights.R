# Validate optional base survey weights in full and two-stage 2PL MML.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

set.seed(20261901L)
difficulty <- seq(-1.2, 1.2, length.out = 8L)
discrimination <- seq(0.7, 1.4, length.out = 8L)
Y <- simulate_2pl(1000L, difficulty, discrimination)
quadrature <- normal_gauss_quadrature(7L)

# Integer case weights must equal literal row replication for the full MML.
integer_weights <- rep(c(1, 2), length.out = nrow(Y))
weighted_full <- fit_2pl_mml(
  Y, case_weights = integer_weights, quadrature = quadrature
)
replicated_full <- fit_2pl_mml(
  Y[rep(seq_len(nrow(Y)), integer_weights), , drop = FALSE],
  quadrature = quadrature
)

# Explicit all-one base weights must preserve the previous two-stage result.
set.seed(20261902L)
implicit <- fit_2pl_mml_two_stage(
  Y, r0 = 250L, r = 500L, method = "target_optimal",
  floor_mixture = 0.10, quadrature = quadrature,
  compute_variance = TRUE
)
set.seed(20261902L)
explicit <- fit_2pl_mml_two_stage(
  Y, r0 = 250L, r = 500L, method = "target_optimal",
  floor_mixture = 0.10, quadrature = quadrature,
  compute_variance = TRUE, base_weights = rep(1, nrow(Y))
)

# Nonuniform base weights must yield valid probabilities, fit, and covariance.
survey_weights <- exp(seq(-0.8, 0.8, length.out = nrow(Y)))
set.seed(20261903L)
weighted <- fit_2pl_mml_two_stage(
  Y, r0 = 250L, r = 500L, method = "target_optimal",
  floor_mixture = 0.10, quadrature = quadrature,
  compute_variance = TRUE, base_weights = survey_weights
)

cat(
  "weighted_replication_parameter_difference=",
  max(abs(weighted_full$parameter - replicated_full$parameter)), "\n",
  sep = ""
)

stopifnot(
  weighted_full$converged, replicated_full$converged,
  max(abs(weighted_full$parameter - replicated_full$parameter)) < 1e-8,
  implicit$converged, explicit$converged, weighted$converged,
  identical(implicit$parameter, explicit$parameter),
  identical(implicit$standard_error_target, explicit$standard_error_target),
  isTRUE(all.equal(weighted$full_weight_sum, sum(survey_weights))),
  all(is.finite(weighted$parameter)),
  all(is.finite(weighted$standard_error_target)),
  all(weighted$standard_error_target >= 0),
  weighted$min_probability > 0,
  weighted$max_probability < 1
)
cat("BASE_WEIGHTS_OK\n")
