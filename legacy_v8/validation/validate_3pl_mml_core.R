# Analytic-gradient and deterministic smoke validation for the 3PL feasibility core.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_3pl_mml_core.R"))

set.seed(20271931L)
difficulty <- seq(-1.2, 1.2, length.out = 4L)
discrimination <- seq(0.8, 1.3, length.out = 4L)
guessing <- seq(0.10, 0.22, length.out = 4L)
Y <- simulate_3pl(300L, difficulty, discrimination, guessing)
quadrature <- normal_gauss_quadrature(11L)
parameter <- c(-discrimination * difficulty, log(discrimination), qlogis(guessing))
analytic <- evaluate_3pl_mml(parameter, Y, quadrature)$gradient
epsilon <- 1e-6
numeric <- vapply(seq_along(parameter), function(k) {
  plus <- parameter
  minus <- parameter
  plus[k] <- plus[k] + epsilon
  minus[k] <- minus[k] - epsilon
  (evaluate_3pl_mml(plus, Y, quadrature)$objective -
     evaluate_3pl_mml(minus, Y, quadrature)$objective) / (2 * epsilon)
}, numeric(1L))
gradient_error <- max(abs(analytic - numeric))

fit <- fit_3pl_mml(Y, quadrature = quadrature)
probability <- sampling_probabilities_3pl(
  Y, fit, target = "difficulty", lower_bound = 0.10 / nrow(Y)
)
stopifnot(
  gradient_error < 1e-5, fit$converged,
  all(is.finite(fit$parameter)),
  abs(sum(probability) - 1) < 1e-10,
  min(probability) >= 0.10 / nrow(Y) - 1e-10
)
cat("THREE_PL_CORE_OK\n")
cat("max_gradient_error=", format(gradient_error, digits = 8), "\n", sep = "")
