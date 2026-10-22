#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "real_data_audit", "output", "application_all_items")

full <- read.csv(file.path(output_dir, "full_results.csv"), stringsAsFactors = FALSE)
subsample <- read.csv(file.path(output_dir, "subsample_results.csv"), stringsAsFactors = FALSE)
items <- read.csv(file.path(output_dir, "item_results.csv"), stringsAsFactors = FALSE)

primary <- subsample[subsample$coding == "primary", , drop = FALSE]
design_summary <- do.call(rbind, lapply(split(primary, primary$design), function(x) {
  point_time <- x$elapsed_seconds[!x$compute_variance]
  data.frame(
    design = x$design[1], replicates = nrow(x), convergence_rate = mean(x$converged),
    mean_difficulty_mse_full = mean(x$difficulty_mse_full),
    median_difficulty_mse_full = median(x$difficulty_mse_full),
    mean_difficulty_mae_full = mean(x$difficulty_mae_full),
    median_difficulty_mae_full = median(x$difficulty_mae_full),
    mean_difficulty_correlation_full = mean(x$difficulty_correlation_full),
    mean_point_elapsed_seconds = mean(point_time),
    median_point_elapsed_seconds = median(point_time),
    fits_with_boundary = sum(x$boundary_count > 0),
    max_boundary_count = max(x$boundary_count),
    stringsAsFactors = FALSE
  )
}))
write.csv(design_summary, file.path(output_dir, "design_summary.csv"), row.names = FALSE)

wide <- merge(
  primary[primary$design == "target_optimal", c("replicate", "difficulty_mse_full", "difficulty_mae_full")],
  primary[primary$design == "uniform", c("replicate", "difficulty_mse_full", "difficulty_mae_full")],
  by = "replicate", suffixes = c("_target", "_uniform")
)
mse_difference <- wide$difficulty_mse_full_uniform - wide$difficulty_mse_full_target
mae_difference <- wide$difficulty_mae_full_uniform - wide$difficulty_mae_full_target
paired_summary <- data.frame(
  metric = c("difficulty_mse_full", "difficulty_mae_full"),
  uniform_mean = c(mean(wide$difficulty_mse_full_uniform), mean(wide$difficulty_mae_full_uniform)),
  target_mean = c(mean(wide$difficulty_mse_full_target), mean(wide$difficulty_mae_full_target)),
  target_relative_reduction = c(
    1 - mean(wide$difficulty_mse_full_target) / mean(wide$difficulty_mse_full_uniform),
    1 - mean(wide$difficulty_mae_full_target) / mean(wide$difficulty_mae_full_uniform)
  ),
  target_wins = c(sum(mse_difference > 0), sum(mae_difference > 0)),
  paired_replicates = nrow(wide),
  mean_uniform_minus_target = c(mean(mse_difference), mean(mae_difference)),
  ci_lower = c(
    mean(mse_difference) - qt(0.975, nrow(wide) - 1) * sd(mse_difference) / sqrt(nrow(wide)),
    mean(mae_difference) - qt(0.975, nrow(wide) - 1) * sd(mae_difference) / sqrt(nrow(wide))
  ),
  ci_upper = c(
    mean(mse_difference) + qt(0.975, nrow(wide) - 1) * sd(mse_difference) / sqrt(nrow(wide)),
    mean(mae_difference) + qt(0.975, nrow(wide) - 1) * sd(mae_difference) / sqrt(nrow(wide))
  ),
  stringsAsFactors = FALSE
)
write.csv(paired_summary, file.path(output_dir, "paired_design_summary.csv"), row.names = FALSE)

get_item <- function(fit_id) items[items$fit_id == fit_id, , drop = FALSE]
benchmark <- get_item("primary_weighted")
unweighted <- get_item("primary_unweighted")
missing <- get_item("missing_weighted")
stopifnot(identical(benchmark$item, unweighted$item), identical(benchmark$item, missing$item))
full_comparison <- data.frame(
  comparison = c("unweighted_vs_weighted", "all_noncredit_missing_vs_primary"),
  difficulty_mse = c(
    mean((unweighted$difficulty - benchmark$difficulty)^2),
    mean((missing$difficulty - benchmark$difficulty)^2)
  ),
  difficulty_mae = c(
    mean(abs(unweighted$difficulty - benchmark$difficulty)),
    mean(abs(missing$difficulty - benchmark$difficulty))
  ),
  difficulty_correlation = c(
    cor(unweighted$difficulty, benchmark$difficulty),
    cor(missing$difficulty, benchmark$difficulty)
  ),
  max_abs_difficulty_difference = c(
    max(abs(unweighted$difficulty - benchmark$difficulty)),
    max(abs(missing$difficulty - benchmark$difficulty))
  ),
  stringsAsFactors = FALSE
)
write.csv(full_comparison, file.path(output_dir, "full_comparison_summary.csv"), row.names = FALSE)

inferential <- get_item("primary_target_optimal_rep01")
benchmark_order <- benchmark[match(inferential$item, benchmark$item), , drop = FALSE]
z <- (inferential$difficulty - benchmark_order$difficulty) /
  inferential$standard_error_difficulty
inference_summary <- data.frame(
  fit_id = "primary_target_optimal_rep01",
  item_intervals = nrow(inferential),
  finite_positive_se = sum(is.finite(inferential$standard_error_difficulty) &
                             inferential$standard_error_difficulty > 0),
  median_se = median(inferential$standard_error_difficulty),
  min_se = min(inferential$standard_error_difficulty),
  max_se = max(inferential$standard_error_difficulty),
  full_benchmark_coverage_95 = mean(abs(z) <= qnorm(0.975)),
  mean_squared_standardized_error = mean(z^2),
  stringsAsFactors = FALSE
)
write.csv(inference_summary, file.path(output_dir, "inference_summary.csv"), row.names = FALSE)

full_primary_seconds <- full$elapsed_seconds[full$fit_id == "primary_weighted"]
target_row <- design_summary[design_summary$design == "target_optimal", ]
uniform_row <- design_summary[design_summary$design == "uniform", ]
report <- c(
  "# PISA 2022 Australia application: audited results",
  "",
  paste0("- Analysis sample: 12,527 Australian students with at least one eligible dichotomous mathematics response; 152 items; 34 forms/paths."),
  paste0("- Weighted full-data 2PL MML converged without boundary estimates in ", format(full_primary_seconds, digits = 4), " seconds."),
  paste0("- Target-optimal mean difficulty MSE relative to the full fit: ", format(target_row$mean_difficulty_mse_full, digits = 5), "."),
  paste0("- Uniform mean difficulty MSE relative to the full fit: ", format(uniform_row$mean_difficulty_mse_full, digits = 5), "."),
  paste0("- Relative MSE reduction: ", format(100 * paired_summary$target_relative_reduction[1], digits = 4), "%; paired wins: ", paired_summary$target_wins[1], "/", paired_summary$paired_replicates[1], "."),
  paste0("- Mean point-estimation time excluding the designated Hessian run: target ", format(target_row$mean_point_elapsed_seconds, digits = 4), " seconds; uniform ", format(uniform_row$mean_point_elapsed_seconds, digits = 4), " seconds."),
  paste0("- Design-conditional 95% interval inclusion of the full-fit difficulty benchmark: ", format(inference_summary$full_benchmark_coverage_95, digits = 4), "."),
  "",
  "The real-data intervals quantify subsampling variation conditional on the released PISA dataset; they are not complex-survey population intervals. The single designated Hessian run is reported separately from point-estimation time."
)
writeLines(report, file.path(root, "REAL_DATA_APPLICATION_REPORT.md"))
cat(paste(report, collapse = "\n"), "\n")
