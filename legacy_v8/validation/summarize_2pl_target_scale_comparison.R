# Dataset-level summary for the formal target-scale comparison.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "2pl_target_scale_comparison" else "2pl_target_scale_smoke"
output_dir <- file.path(root, "validation", "output", output_name)
results <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)

dataset_method <- aggregate(
  cbind(difficulty_mse_full, difficulty_mse_true,
        discrimination_mse_full, discrimination_mse_true, total_seconds) ~
    cell + dataset_rep + method,
  data = results, FUN = mean, na.rm = TRUE
)
method_summary <- do.call(rbind, lapply(
  split(dataset_method, interaction(dataset_method$cell, dataset_method$method,
                                    drop = TRUE)),
  function(x) {
    raw <- results[results$cell == x$cell[1] & results$method == x$method[1], ]
    data.frame(
      cell = x$cell[1], method = x$method[1], datasets = nrow(x),
      fits = nrow(raw), convergence_rate = mean(raw$converged),
      boundary_rate = mean(raw$boundary_count > 0, na.rm = TRUE),
      difficulty_mse_full = mean(x$difficulty_mse_full),
      difficulty_mse_full_mcse = sd(x$difficulty_mse_full) / sqrt(nrow(x)),
      difficulty_mse_true = mean(x$difficulty_mse_true),
      discrimination_mse_full = mean(x$discrimination_mse_full),
      median_total_seconds = median(raw$total_seconds),
      median_probability_seconds = median(raw$probability_seconds),
      median_effective_probability_n = median(raw$effective_probability_n),
      stringsAsFactors = FALSE
    )
  }
))
rownames(method_summary) <- NULL

wide <- merge(
  dataset_method[dataset_method$method == "native_constrained",
                 c("cell", "dataset_rep", "difficulty_mse_full")],
  dataset_method[dataset_method$method == "difficulty_constrained",
                 c("cell", "dataset_rep", "difficulty_mse_full")],
  by = c("cell", "dataset_rep"), suffixes = c("_native", "_difficulty")
)
paired_summary <- do.call(rbind, lapply(split(wide, wide$cell), function(x) {
  difference <- x$difficulty_mse_full_native - x$difficulty_mse_full_difficulty
  se <- sd(difference) / sqrt(length(difference))
  critical <- if (length(difference) > 1L) qt(0.975, length(difference) - 1L) else NA_real_
  data.frame(
    cell = x$cell[1], paired_datasets = nrow(x),
    mean_native_minus_difficulty = mean(difference),
    mcse = se, ci_low = mean(difference) - critical * se,
    ci_high = mean(difference) + critical * se,
    difficulty_win_rate = mean(difference > 0),
    reduction_percent = 100 * mean(difference) /
      mean(x$difficulty_mse_full_native),
    stringsAsFactors = FALSE
  )
}))
rownames(paired_summary) <- NULL

write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)
print(method_summary)
print(paired_summary)

expected_datasets <- if (mode == "formal") 200L else 2L
expected_fits <- if (mode == "formal") 400L else 2L
complete <- all(method_summary$datasets == expected_datasets) &&
  all(method_summary$fits == expected_fits)
gate <- data.frame(
  mode = mode, complete = complete,
  convergence_pass = if (complete) all(method_summary$convergence_rate >= 0.98) else NA,
  loss_pass = if (complete) all(paired_summary$mean_native_minus_difficulty > 0) else NA,
  interval_pass = if (complete) sum(paired_summary$ci_low > 0) >= 2L else NA
)
gate$overall_pass <- with(gate, complete && convergence_pass && loss_pass && interval_pass)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(gate)
