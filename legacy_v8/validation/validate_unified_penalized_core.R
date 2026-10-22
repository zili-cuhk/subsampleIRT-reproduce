# Deterministic checks for the unified penalized 2PL/3PL core.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_unified_penalized_mml_core.R"))

quadrature <- normal_gauss_quadrature(11L)
no_penalty <- default_3pl_penalty(
  guessing_strength = 0, log_discrimination_strength = 0
)

# The all-fixed-zero unified model must reproduce the existing 2PL criterion.
set.seed(20272101L)
difficulty_2pl <- seq(-1, 1, length.out = 5L)
discrimination_2pl <- seq(0.8, 1.2, length.out = 5L)
Y2 <- simulate_2pl(500L, difficulty_2pl, discrimination_2pl,
                   missing_probability = 0.08)
parameter_2pl <- c(
  -difficulty_2pl * discrimination_2pl,
  log(discrimination_2pl)
)
spec_2pl <- unified_model_spec(5L, free_guessing = rep(FALSE, 5L))
old_eval <- evaluate_2pl_mml(
  parameter_2pl, Y2, quadrature, keep_individual_scores = TRUE
)
new_eval <- evaluate_unified_mml(
  parameter_2pl, Y2, quadrature, spec_2pl,
  penalty = no_penalty, keep_individual_scores = TRUE
)
nesting_objective_error <- abs(old_eval$objective - new_eval$objective)
nesting_gradient_error <- max(abs(old_eval$gradient - new_eval$gradient))
nesting_score_error <- max(abs(
  old_eval$individual_scores - new_eval$individual_scores
))

old_fit <- fit_2pl_mml(
  Y2, start = parameter_2pl, quadrature = quadrature
)
new_fit <- fit_unified_mml(
  Y2, start = parameter_2pl,
  free_guessing = rep(FALSE, 5L), penalty = no_penalty,
  quadrature = quadrature
)
nesting_fit_error <- max(abs(old_fit$parameter - new_fit$parameter))

# Analytic penalized 3PL gradient.
set.seed(20272102L)
difficulty_3pl <- seq(-1.2, 1.2, length.out = 5L)
discrimination_3pl <- seq(0.75, 1.35, length.out = 5L)
guessing_3pl <- seq(0.10, 0.22, length.out = 5L)
Y3 <- simulate_unified_irt(
  700L, difficulty_3pl, discrimination_3pl, guessing_3pl,
  missing_probability = 0.05
)
parameter_3pl <- c(
  -difficulty_3pl * discrimination_3pl,
  log(discrimination_3pl), qlogis(guessing_3pl)
)
spec_3pl <- unified_model_spec(5L)
penalty <- default_3pl_penalty()
analytic <- evaluate_unified_mml(
  parameter_3pl, Y3, quadrature, spec_3pl, penalty = penalty
)$gradient
epsilon <- 1e-6
numeric <- vapply(seq_along(parameter_3pl), function(k) {
  plus <- parameter_3pl
  minus <- parameter_3pl
  plus[k] <- plus[k] + epsilon
  minus[k] <- minus[k] - epsilon
  (evaluate_unified_mml(
    plus, Y3, quadrature, spec_3pl, penalty = penalty
  )$objective - evaluate_unified_mml(
    minus, Y3, quadrature, spec_3pl, penalty = penalty
  )$objective) / (2 * epsilon)
}, numeric(1L))
gradient_error <- max(abs(analytic - numeric))

# Mixed 2PL/3PL coordinates: fixed-zero guessing items must remain exactly
# fixed while the reduced analytic gradient matches finite differences.
free_hybrid <- c(TRUE, FALSE, TRUE, FALSE, TRUE)
guessing_hybrid <- guessing_3pl
guessing_hybrid[!free_hybrid] <- 0
set.seed(20272104L)
Y_hybrid <- simulate_unified_irt(
  700L, difficulty_3pl, discrimination_3pl, guessing_hybrid
)
spec_hybrid <- unified_model_spec(5L, free_guessing = free_hybrid)
parameter_hybrid <- c(
  -difficulty_3pl * discrimination_3pl,
  log(discrimination_3pl), qlogis(guessing_hybrid[free_hybrid])
)
analytic_hybrid <- evaluate_unified_mml(
  parameter_hybrid, Y_hybrid, quadrature, spec_hybrid, penalty = penalty
)$gradient
numeric_hybrid <- vapply(seq_along(parameter_hybrid), function(k) {
  plus <- parameter_hybrid
  minus <- parameter_hybrid
  plus[k] <- plus[k] + epsilon
  minus[k] <- minus[k] - epsilon
  (evaluate_unified_mml(
    plus, Y_hybrid, quadrature, spec_hybrid, penalty = penalty
  )$objective - evaluate_unified_mml(
    minus, Y_hybrid, quadrature, spec_hybrid, penalty = penalty
  )$objective) / (2 * epsilon)
}, numeric(1L))
hybrid_gradient_error <- max(abs(analytic_hybrid - numeric_hybrid))
hybrid_fit <- fit_unified_mml(
  Y_hybrid, start = parameter_hybrid, free_guessing = free_hybrid,
  penalty = penalty, quadrature = quadrature
)

fit3 <- fit_unified_mml(
  Y3, start = parameter_3pl, penalty = penalty, quadrature = quadrature
)
probability <- sampling_probabilities_unified(
  Y3, fit3, target = "reported_joint", floor_mixture = 0.10
)
direct_design <- prepare_unified_sampling_design(Y3, fit3)
direct_probability <- sampling_probabilities_unified_from_design(
  direct_design, fit3, target = "difficulty", floor_mixture = 0.10
)
cached_probability <- sampling_probabilities_unified(
  Y3, fit3, target = "difficulty", floor_mixture = 0.10
)
cache_probability_error <- max(abs(direct_probability - cached_probability))
set.seed(20272103L)
index <- sample.int(nrow(Y3), 500L, replace = TRUE, prob = probability)
final_fit <- fit_unified_mml(
  Y3[index, , drop = FALSE], case_weights = 1 / probability[index],
  likelihood_normalizer = length(index) * nrow(Y3),
  start = fit3$parameter, penalty = penalty, quadrature = quadrature
)
covariance <- estimate_unified_subsampling_covariance(
  Y3[index, , drop = FALSE], final_fit,
  sampled_probability = probability[index], full_n = nrow(Y3),
  target = "reported_joint"
)

stopifnot(
  nesting_objective_error < 1e-10,
  nesting_gradient_error < 1e-9,
  nesting_score_error < 1e-9,
  old_fit$converged, new_fit$converged,
  nesting_fit_error < 1e-5,
  gradient_error < 1e-5,
  hybrid_gradient_error < 1e-5,
  hybrid_fit$converged,
  all(hybrid_fit$guessing[!free_hybrid] == 0),
  fit3$converged, final_fit$converged,
  abs(sum(probability) - 1) < 1e-10,
  min(probability) >= 0.10 / nrow(Y3) - 1e-10,
  cache_probability_error < 1e-14,
  all(is.finite(covariance$covariance_target)),
  max(abs(covariance$covariance_target -
            t(covariance$covariance_target))) < 1e-10,
  covariance$minimum_eigenvalue > -1e-8
)

cat("UNIFIED_PENALIZED_CORE_OK\n")
cat("nesting_objective_error=", format(nesting_objective_error, digits = 8), "\n", sep = "")
cat("nesting_gradient_error=", format(nesting_gradient_error, digits = 8), "\n", sep = "")
cat("nesting_score_error=", format(nesting_score_error, digits = 8), "\n", sep = "")
cat("nesting_fit_error=", format(nesting_fit_error, digits = 8), "\n", sep = "")
cat("max_penalized_gradient_error=", format(gradient_error, digits = 8), "\n", sep = "")
cat("max_hybrid_gradient_error=", format(hybrid_gradient_error, digits = 8), "\n", sep = "")
cat("cache_probability_error=", format(cache_probability_error, digits = 8), "\n", sep = "")
cat("minimum_covariance_eigenvalue=",
    format(covariance$minimum_eigenvalue, digits = 8), "\n", sep = "")
