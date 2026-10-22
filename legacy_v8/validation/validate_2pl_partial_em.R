# Transparent partial-step EM comparator based on the published default
# transition threshold, step size, subset processing and iterate averaging.
# This is an independent implementation, not the authors' original software.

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

settings <- data.frame(
  subset_fraction = c(0.10, 0.20, 0.30, 0.50),
  seed = 20261101:20261104
)
rows <- list()
for (i in seq_len(nrow(settings))) {
  elapsed <- system.time(fit <- fit_2pl_partial_em(
    bundle$Y,
    quadrature = quadrature,
    transition_threshold = 0.90,
    subset_fraction = settings$subset_fraction[i],
    step_size = 0.50,
    averaging_warmup = 30L,
    max_stage2_updates = 300L,
    tolerance = 1e-6,
    seed = settings$seed[i]
  ))["elapsed"]
  rows[[i]] <- data.frame(
    cell = "J20_complete",
    subset_fraction = settings$subset_fraction[i],
    converged = fit$converged,
    stage1_iterations = fit$stage1_iterations,
    transition_statistic = fit$transition_statistic,
    stage2_updates = fit$stage2_updates,
    elapsed_seconds = as.numeric(elapsed),
    objective_gap = fit$objective - full_fit$objective,
    parameter_max_abs_error = max(abs(
      fit$parameter - full_fit$parameter
    )),
    difficulty_mse_vs_full = sum(
      (fit$difficulty - full_fit$difficulty)^2
    )
  )
}
out <- do.call(rbind, rows)
write.csv(out, file.path(grid_dir, "partial_em_validation.csv"), row.names = FALSE)
print(out)
message("Partial-EM comparator validation written to: ", grid_dir)
