# Regression check that explicit default bounds preserve the previous two-stage
# behavior and that wider bounds are passed to both pilot and final fits.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

set.seed(20261771L)
difficulty <- seq(-1.2, 1.2, length.out = 8L)
discrimination <- seq(0.7, 1.4, length.out = 8L)
Y <- simulate_2pl(1200L, difficulty, discrimination)
quadrature <- normal_gauss_quadrature(7L)

set.seed(20261772L)
implicit <- fit_2pl_mml_two_stage(
  Y, r0 = 300L, r = 600L, method = "target_optimal",
  floor_mixture = 0.10, quadrature = quadrature,
  compute_variance = FALSE
)
set.seed(20261772L)
explicit <- fit_2pl_mml_two_stage(
  Y, r0 = 300L, r = 600L, method = "target_optimal",
  floor_mixture = 0.10, quadrature = quadrature,
  compute_variance = FALSE,
  discrimination_bounds = c(0.2, 3.0),
  intercept_bounds = c(-6, 6)
)
set.seed(20261773L)
wide <- fit_2pl_mml_two_stage(
  Y, r0 = 300L, r = 600L, method = "target_optimal",
  floor_mixture = 0.10, quadrature = quadrature,
  compute_variance = FALSE,
  discrimination_bounds = c(0.1, 4.0),
  intercept_bounds = c(-6, 6)
)

stopifnot(
  implicit$converged, explicit$converged, wide$converged,
  identical(implicit$parameter, explicit$parameter),
  all(is.finite(wide$parameter)),
  all(wide$discrimination >= 0.1),
  all(wide$discrimination <= 4.0)
)
cat("BOUNDS_PASSTHROUGH_OK\n")
