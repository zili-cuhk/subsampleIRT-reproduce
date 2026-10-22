# Merge checkpoint estimator results with raw and response-pattern full-MML timing.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
grid_dir <- file.path(root, "validation", "output", "2pl_checkpoint_grid")
checkpoint <- read.csv(file.path(grid_dir, "completed_grid_audit.csv"))
pattern <- read.csv(file.path(grid_dir, "pattern_baseline_summary.csv"))

out <- merge(checkpoint, pattern, by = "cell", all = FALSE)
out$optimal_to_retimed_raw_ratio <- out$optimal_median_seconds /
  out$median_raw_seconds
out$optimal_to_pattern_ratio <- out$optimal_median_seconds /
  out$median_pattern_seconds
out$pattern_preferred_by_time <- out$median_pattern_seconds <
  out$optimal_median_seconds
write.csv(out, file.path(grid_dir, "full_baseline_comparison.csv"), row.names = FALSE)
print(out[, c(
  "cell", "optimal_median_seconds", "median_raw_seconds",
  "median_pattern_seconds", "optimal_to_retimed_raw_ratio",
  "optimal_to_pattern_ratio", "pattern_n", "original_n",
  "mean_mse_reduction_percent"
)])
