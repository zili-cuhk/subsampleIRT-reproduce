# Reduced numerical validation of transparent standard EM against direct MML.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_2pl_em_baseline.R"))
output_dir <- file.path(root, "validation", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20261001)
n <- 2000L
items <- 6L
quadrature <- normal_gauss_quadrature(11L)
difficulty <- seq(-1.2, 1.2, length.out = items)
discrimination <- seq(0.75, 1.35, length.out = items)
Y <- simulate_2pl(n, difficulty, discrimination)

direct_seconds <- system.time(direct <- fit_2pl_mml(
  Y, quadrature = quadrature
))["elapsed"]
em_seconds <- system.time(em <- fit_2pl_em(
  Y, quadrature = quadrature, maxit = 200L, tolerance = 1e-5
))["elapsed"]
pattern_em_seconds <- system.time(pattern_em <- fit_2pl_em_patterns(
  Y, quadrature = quadrature, maxit = 200L, tolerance = 1e-5
))["elapsed"]

out <- data.frame(
  n = n,
  items = items,
  direct_converged = direct$converged,
  em_converged = em$converged,
  pattern_em_converged = pattern_em$converged,
  em_iterations = em$iterations,
  pattern_em_iterations = pattern_em$iterations,
  direct_seconds = as.numeric(direct_seconds),
  em_seconds = as.numeric(em_seconds),
  pattern_em_seconds = as.numeric(pattern_em_seconds),
  direct_objective = direct$objective,
  em_objective = em$objective,
  pattern_em_objective = pattern_em$objective,
  direct_vs_em_parameter_max_error = max(abs(
    direct$parameter - em$parameter
  )),
  em_vs_pattern_em_parameter_max_error = max(abs(
    em$parameter - pattern_em$parameter
  )),
  pattern_n = pattern_em$pattern_n,
  original_n = pattern_em$original_n
)
write.csv(out, file.path(output_dir, "em_baseline_validation.csv"), row.names = FALSE)
print(out)
if (!direct$converged || !em$converged || !pattern_em$converged) {
  stop("At least one reduced EM validation fit failed.")
}
if (abs(em$objective - pattern_em$objective) > 1e-9) {
  stop("Raw and pattern EM objectives disagree.")
}
if (max(abs(em$parameter - pattern_em$parameter)) > 1e-4) {
  stop("Raw and pattern EM parameters disagree.")
}
message("Reduced EM baseline validation written to: ", output_dir)
