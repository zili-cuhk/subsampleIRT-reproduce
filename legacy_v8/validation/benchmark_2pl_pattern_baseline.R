# Exact response-pattern MML baseline audit on the frozen checkpoint datasets.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
grid_dir <- file.path(root, "validation", "output", "2pl_checkpoint_grid")
quadrature <- normal_gauss_quadrature(11L)
cells <- c("J20_complete", "J20_four_forms", "J40_four_forms")
repeats <- 3L
rows <- list()
counter <- 1L

for (cell in cells) {
  bundle <- readRDS(file.path(grid_dir, paste0(cell, "_data.rds")))
  for (b in seq_len(repeats)) {
    raw_seconds <- system.time(raw_fit <- fit_2pl_mml(
      bundle$Y, quadrature = quadrature
    ))["elapsed"]
    pattern_seconds <- system.time(pattern_fit <- fit_2pl_mml_patterns(
      bundle$Y, quadrature = quadrature
    ))["elapsed"]
    compressed <- compress_2pl_response_patterns(bundle$Y)
    raw_evaluation <- evaluate_2pl_mml(
      raw_fit$parameter, bundle$Y, quadrature
    )
    pattern_evaluation <- evaluate_2pl_mml(
      raw_fit$parameter, compressed$Y, quadrature,
      case_weights = compressed$case_weights
    )
    rows[[counter]] <- data.frame(
      cell = cell,
      replication = b,
      original_n = nrow(bundle$Y),
      pattern_n = pattern_fit$pattern_n,
      compression_ratio = pattern_fit$compression_ratio,
      raw_seconds = as.numeric(raw_seconds),
      pattern_seconds = as.numeric(pattern_seconds),
      pattern_to_raw_time_ratio = as.numeric(pattern_seconds / raw_seconds),
      parameter_max_abs_error = max(abs(
        raw_fit$parameter - pattern_fit$parameter
      )),
      difficulty_max_abs_error = max(abs(
        raw_fit$difficulty - pattern_fit$difficulty
      )),
      same_parameter_objective_abs_error = abs(
        raw_evaluation$objective - pattern_evaluation$objective
      ),
      same_parameter_gradient_max_abs_error = max(abs(
        raw_evaluation$gradient - pattern_evaluation$gradient
      )),
      raw_converged = raw_fit$converged,
      pattern_converged = pattern_fit$converged
    )
    counter <- counter + 1L
  }
}
raw <- do.call(rbind, rows)
summary <- do.call(rbind, lapply(split(raw, raw$cell), function(x) data.frame(
  cell = x$cell[1],
  original_n = x$original_n[1],
  pattern_n = x$pattern_n[1],
  compression_ratio = x$compression_ratio[1],
  median_raw_seconds = median(x$raw_seconds),
  median_pattern_seconds = median(x$pattern_seconds),
  pattern_to_raw_time_ratio = median(x$pattern_to_raw_time_ratio),
  parameter_max_abs_error = max(x$parameter_max_abs_error),
  difficulty_max_abs_error = max(x$difficulty_max_abs_error)
  ,same_parameter_objective_abs_error = max(
    x$same_parameter_objective_abs_error
  )
  ,same_parameter_gradient_max_abs_error = max(
    x$same_parameter_gradient_max_abs_error
  )
)))
rownames(summary) <- NULL
write.csv(raw, file.path(grid_dir, "pattern_baseline_raw.csv"), row.names = FALSE)
write.csv(summary, file.path(grid_dir, "pattern_baseline_summary.csv"), row.names = FALSE)
print(summary)
if (any(!raw$raw_converged | !raw$pattern_converged)) stop("A baseline fit failed.")
if (max(raw$same_parameter_objective_abs_error) > 1e-10 ||
    max(raw$same_parameter_gradient_max_abs_error) > 1e-10) {
  stop("Pattern and raw MML objectives disagree at the same parameter.")
}
message("Pattern baseline audit written to: ", grid_dir)
