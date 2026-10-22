# Deterministic validation for native-scale and lower-bounded, stratum-constrained
# 2PL sampling designs. This is a reduced implementation test, not a formal
# Monte Carlo result.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

raw <- c(0.01, 0.4, 1.2, 0.02, 0.7, 2.0)
strata <- factor(rep(c("A", "B"), each = 3L))
base_weights <- c(1, 2, 1, 3, 2, 1)
epsilon <- 0.12
probability <- constrained_sampling_probabilities_2pl(
  raw, strata = strata, base_weights = base_weights,
  lower_bound = epsilon / length(raw)
)
expected_mass <- tapply(base_weights, strata, sum) / sum(base_weights)
observed_mass <- tapply(probability, strata, sum)
stopifnot(
  abs(sum(probability) - 1) < 1e-10,
  min(probability) >= epsilon / length(raw) - 1e-10,
  max(abs(observed_mass - expected_mass)) < 1e-10
)

# On non-bound coordinates, the KKT solution has probability proportional to
# the influence norm within each stratum.
for (level in levels(strata)) {
  index <- which(strata == level & probability > epsilon / length(raw) + 1e-9)
  if (length(index) > 1L) {
    ratio <- probability[index] / raw[index]
    stopifnot(max(ratio) - min(ratio) < 1e-8)
  }
}

set.seed(2026071901)
Y <- simulate_2pl(
  n = 700, difficulty = seq(-1, 1, length.out = 6),
  discrimination = seq(0.8, 1.3, length.out = 6)
)
quadrature <- normal_gauss_quadrature(7L)
pilot_index <- sample.int(nrow(Y), 250, replace = TRUE)
pilot <- fit_2pl_mml(Y[pilot_index, , drop = FALSE], quadrature = quadrature)
stopifnot(pilot$converged)

default_probability <- sampling_probabilities_2pl(
  Y, pilot, method = "target_optimal", target = "difficulty",
  floor_mixture = 0.10
)
explicit_probability <- sampling_probabilities_2pl(
  Y, pilot, method = "target_optimal", target = "difficulty",
  floor_mixture = 0.10, regularization = "mixture", curvature = "opg"
)
stopifnot(max(abs(default_probability - explicit_probability)) < 1e-15)

native_G <- target_jacobian_2pl(pilot$parameter, target = "native")
stopifnot(max(abs(native_G - diag(nrow(native_G)))) == 0)

set.seed(2026071902)
native_fit <- fit_2pl_mml_two_stage(
  Y, r0 = 250, r = 400, method = "target_optimal", target = "native",
  floor_mixture = 0.10, quadrature = quadrature,
  regularization = "lower_bound", compute_variance = FALSE
)
stopifnot(
  native_fit$converged,
  native_fit$probability_regularization == "lower_bound",
  native_fit$probability_curvature == "opg",
  is.finite(native_fit$objective),
  native_fit$min_probability >= 0.10 / nrow(Y) - 1e-10
)

cat("TARGET_DESIGNS_OK\n")
