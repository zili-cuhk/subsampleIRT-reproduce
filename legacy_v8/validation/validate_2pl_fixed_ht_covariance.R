#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

assert_close <- function(name, observed, expected, tolerance) {
  error <- max(abs(observed - expected))
  if (!is.finite(error) || error > tolerance) {
    stop(sprintf("%s failed: error %.6g exceeds %.6g", name, error, tolerance))
  }
  cat(sprintf("%s_error=%.12g\n", name, error))
}

set.seed(20260825L)
n <- 600L
items <- 6L
r <- 280L
quadrature <- normal_gauss_quadrature(9L)
Y <- simulate_2pl(
  n,
  difficulty = seq(-1.4, 1.4, length.out = items),
  discrimination = seq(0.7, 1.4, length.out = items)
)
pilot_index <- sample.int(n, 200L, replace = TRUE)
pilot <- fit_2pl_mml(
  Y[pilot_index, , drop = FALSE], quadrature = quadrature,
  discrimination_bounds = c(0.05, 10), intercept_bounds = c(-10, 10)
)
if (!pilot$converged) stop("Pilot fit did not converge.")
probability <- sampling_probabilities_2pl(
  Y, pilot, method = "target_optimal", target = "difficulty",
  floor_mixture = 0.10, regularization = "lower_bound"
)
index <- sample.int(n, r, replace = TRUE, prob = probability)
sampled_probability <- probability[index]
ht_weights <- 1 / sampled_probability

fixed_fit <- fit_2pl_mml(
  Y[index, , drop = FALSE], case_weights = ht_weights,
  likelihood_normalizer = r * n, start = pilot$parameter,
  quadrature = quadrature, maxit = 1000L, reltol = 1e-10,
  discrimination_bounds = c(0.05, 10), intercept_bounds = c(-10, 10)
)
self_normalized_fit <- fit_2pl_mml(
  Y[index, , drop = FALSE], case_weights = ht_weights,
  start = pilot$parameter, quadrature = quadrature,
  maxit = 1000L, reltol = 1e-10,
  discrimination_bounds = c(0.05, 10), intercept_bounds = c(-10, 10)
)
if (!fixed_fit$converged || !self_normalized_fit$converged) {
  stop("A diagnostic final fit did not converge.")
}
assert_close(
  "unpenalized_root_scale_invariance",
  fixed_fit$parameter, self_normalized_fit$parameter, 2e-4
)
if (fixed_fit$likelihood_normalizer != r * n) {
  stop("The fixed HT normalizer was not retained by the fit object.")
}
check_parameter <- (fixed_fit$parameter + self_normalized_fit$parameter) / 2
fixed_evaluation <- evaluate_2pl_mml(
  check_parameter, Y[index, , drop = FALSE], quadrature,
  case_weights = ht_weights, likelihood_normalizer = r * n
)
self_evaluation <- evaluate_2pl_mml(
  check_parameter, Y[index, , drop = FALSE], quadrature,
  case_weights = ht_weights
)
normalizer_ratio <- sum(ht_weights) / (r * n)
assert_close(
  "objective_normalizer_scaling",
  fixed_evaluation$objective,
  normalizer_ratio * self_evaluation$objective, 2e-13
)
assert_close(
  "gradient_normalizer_scaling",
  fixed_evaluation$gradient,
  normalizer_ratio * self_evaluation$gradient, 2e-13
)

covariance <- estimate_2pl_two_stage_covariance(
  Y[index, , drop = FALSE], fixed_fit, sampled_probability,
  full_n = n, target = "difficulty", full_weight_sum = n
)
case_weights <- 1 / sampled_probability
evaluator <- make_2pl_mml_evaluator(
  Y[index, , drop = FALSE], quadrature, case_weights,
  likelihood_normalizer = r * n
)
manual_bread <- optimHess(fixed_fit$parameter, evaluator$fn, evaluator$gr)
manual_bread <- (manual_bread + t(manual_bread)) / 2
score <- evaluate_2pl_mml(
  fixed_fit$parameter, Y[index, , drop = FALSE], quadrature,
  keep_individual_scores = TRUE
)$individual_scores
z <- sweep(score, 1L, sampled_probability, "/")
z <- sweep(z, 2L, colMeans(z), "-")
manual_meat <- crossprod(z) / (r * (r - 1L) * n^2)
assert_close("fixed_HT_bread", covariance$bread, manual_bread, 1e-10)
assert_close("centered_HT_meat", covariance$meat, manual_meat, 1e-13)

inverse_bread <- solve(manual_bread)
manual_parameter_covariance <- inverse_bread %*% manual_meat %*% inverse_bread
G <- target_jacobian_2pl(fixed_fit$parameter, "difficulty")
manual_target_covariance <- G %*% manual_parameter_covariance %*% t(G)
manual_target_covariance <-
  (manual_target_covariance + t(manual_target_covariance)) / 2
assert_close(
  "fixed_HT_target_covariance",
  covariance$covariance_target, manual_target_covariance, 1e-12
)

gradient <- evaluator$gr(fixed_fit$parameter)
cat(sprintf("fixed_score_max_abs=%.12g\n", max(abs(gradient))))
cat(sprintf("sampled_HT_normalizer_ratio=%.12g\n", covariance$ht_normalizer_ratio))
cat("FIXED_HT_2PL_COVARIANCE_OK\n")
