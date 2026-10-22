# Summarize the pre-formal penalty pilot without selecting on formal results.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "smoke"), c("smoke", "pilot"))
output_dir <- file.path(
  root, "validation", "output",
  if (mode == "smoke") "penalized_3pl_penalty_smoke" else
    "penalized_3pl_penalty_pilot"
)
x <- read.csv(file.path(output_dir, "full_fit_results.csv"),
              stringsAsFactors = FALSE)
expected_reps <- if (mode == "smoke") 2L else 10L
expected <- 3L * 3L * expected_reps
if (nrow(x) != expected || anyDuplicated(x$task_id)) {
  stop("Penalty pilot is incomplete.")
}
group <- interaction(x$cell, x$guessing_penalty_strength, drop = TRUE)
summary <- do.call(rbind, lapply(split(x, group), function(z) data.frame(
  cell = z$cell[1],
  guessing_penalty_strength = z$guessing_penalty_strength[1],
  datasets = nrow(z),
  convergence_rate = mean(z$converged),
  boundary_rate = mean(z$boundary_count > 0, na.rm = TRUE),
  mean_difficulty_mse_true = mean(z$difficulty_mse_true, na.rm = TRUE),
  mean_discrimination_mse_true = mean(z$discrimination_mse_true, na.rm = TRUE),
  mean_guessing_mse_true = mean(z$guessing_mse_true, na.rm = TRUE),
  mean_guessing_bias = mean(z$mean_guessing_bias, na.rm = TRUE),
  maximum_guessing = max(z$maximum_guessing, na.rm = TRUE),
  median_elapsed_seconds = median(z$elapsed_seconds, na.rm = TRUE),
  stringsAsFactors = FALSE
)))
rownames(summary) <- NULL
write.csv(summary, file.path(output_dir, "penalty_summary.csv"),
          row.names = FALSE)
print(summary)
cat(if (mode == "smoke") "PENALIZED_3PL_PENALTY_SMOKE_SUMMARY_OK\n" else
      "PENALIZED_3PL_PENALTY_PILOT_SUMMARY_OK\n")
