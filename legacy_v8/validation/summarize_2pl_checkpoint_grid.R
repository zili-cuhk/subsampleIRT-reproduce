# Audit summary for the completed checkpoint validation grid.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
checkpoint_dir <- file.path(root, "validation", "output", "2pl_checkpoint_grid")
result_path <- file.path(checkpoint_dir, "task_results.csv")
if (!file.exists(result_path)) stop("Checkpoint results do not exist.", call. = FALSE)
results <- read.csv(result_path)

cells <- unique(results$cell)
rows <- lapply(cells, function(cell) {
  x <- results[results$cell == cell, ]
  uniform <- x[x$method == "uniform", ]
  optimal <- x[x$method == "target_optimal", ]
  paired <- merge(
    uniform[, c("replication", "difficulty_squared_error_full")],
    optimal[, c("replication", "difficulty_squared_error_full")],
    by = "replication", suffixes = c("_uniform", "_optimal")
  )
  difference <- paired$difficulty_squared_error_full_uniform -
    paired$difficulty_squared_error_full_optimal
  difference_se <- sd(difference) / sqrt(length(difference))
  data.frame(
    cell = cell,
    completed_per_method = min(nrow(uniform), nrow(optimal)),
    convergence_rate = mean(x$converged),
    uniform_mean_mse = mean(uniform$difficulty_squared_error_full),
    optimal_mean_mse = mean(optimal$difficulty_squared_error_full),
    mean_mse_reduction_percent = 100 *
      (mean(uniform$difficulty_squared_error_full) -
         mean(optimal$difficulty_squared_error_full)) /
      mean(uniform$difficulty_squared_error_full),
    uniform_median_mse = median(uniform$difficulty_squared_error_full),
    optimal_median_mse = median(optimal$difficulty_squared_error_full),
    median_mse_reduction_percent = 100 *
      (median(uniform$difficulty_squared_error_full) -
         median(optimal$difficulty_squared_error_full)) /
      median(uniform$difficulty_squared_error_full),
    optimal_win_rate = mean(difference > 0),
    paired_mean_mse_difference = mean(difference),
    paired_difference_mcse = difference_se,
    paired_difference_ci_low = mean(difference) - qt(0.975, length(difference) - 1L) * difference_se,
    paired_difference_ci_high = mean(difference) + qt(0.975, length(difference) - 1L) * difference_se,
    full_fit_seconds = uniform$full_fit_seconds[1],
    uniform_median_seconds = median(uniform$elapsed_seconds),
    optimal_median_seconds = median(optimal$elapsed_seconds),
    optimal_to_full_time_ratio = median(optimal$elapsed_seconds) /
      uniform$full_fit_seconds[1],
    optimal_to_uniform_time_ratio = median(optimal$elapsed_seconds) /
      median(uniform$elapsed_seconds)
  )
})
summary <- do.call(rbind, rows)
write.csv(summary, file.path(checkpoint_dir, "completed_grid_audit.csv"), row.names = FALSE)
print(summary)

if (any(summary$completed_per_method != 20L)) stop("Grid is not complete.")
if (any(summary$convergence_rate < 1)) stop("At least one fit failed.")
message("Completed grid audit written to: ", checkpoint_dir)
