# Fixed-budget standard-EM trajectory on a frozen J=20 dataset.
# This records the cost and objective gap without pretending that a truncated EM
# run has converged.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_2pl_em_baseline.R"))
grid_dir <- file.path(root, "validation", "output", "2pl_checkpoint_grid")
bundle <- readRDS(file.path(grid_dir, "J20_complete_data.rds"))
full_fit <- readRDS(file.path(grid_dir, "J20_complete_full_fit.rds"))$fit
quadrature <- normal_gauss_quadrature(11L)

elapsed <- system.time(em <- fit_2pl_em(
  bundle$Y, quadrature = quadrature,
  maxit = 20L, tolerance = 0, keep_history = TRUE
))["elapsed"]
out <- data.frame(
  cell = "J20_complete",
  em_iterations = em$iterations,
  em_converged = em$converged,
  elapsed_seconds = as.numeric(elapsed),
  em_objective = em$objective,
  direct_full_objective = full_fit$objective,
  objective_gap = em$objective - full_fit$objective,
  parameter_max_abs_error = max(abs(em$parameter - full_fit$parameter)),
  difficulty_mse_vs_direct_full = sum(
    (em$difficulty - full_fit$difficulty)^2
  )
)
write.csv(out, file.path(grid_dir, "em_fixed_budget_summary.csv"), row.names = FALSE)
write.csv(em$history, file.path(grid_dir, "em_fixed_budget_history.csv"), row.names = FALSE)
print(out)
message("Fixed-budget EM benchmark written to: ", grid_dir)
