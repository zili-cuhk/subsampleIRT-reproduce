# Summarize the frozen sensitivity checkpoint at the independent-dataset level.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_sensitivity")
full_path <- file.path(output_dir, "full_results.csv")
subsample_path <- file.path(output_dir, "subsample_results.csv")
if (!all(file.exists(c(full_path, subsample_path)))) {
  stop("Sensitivity checkpoints are absent.", call. = FALSE)
}
full <- read.csv(full_path, stringsAsFactors = FALSE)
subsamples <- read.csv(subsample_path, stringsAsFactors = FALSE)

dataset_method <- aggregate(
  cbind(difficulty_mse_full, difficulty_mse_true,
        discrimination_mse_full, discrimination_mse_true,
        elapsed_seconds, boundary_count, effective_probability_n) ~
    setting + factor + level + dataset_rep + method + r0 + r +
    floor_mixture + quadrature_nodes + discrimination_lower +
    discrimination_upper,
  data = subsamples, FUN = mean, na.rm = TRUE
)

method_summary <- do.call(rbind, lapply(
  split(dataset_method, interaction(dataset_method$setting,
                                    dataset_method$method, drop = TRUE)),
  function(x) {
    raw <- subsamples[subsamples$setting == x$setting[1] &
                        subsamples$method == x$method[1], ]
    data.frame(
      setting = x$setting[1], factor = x$factor[1], level = x$level[1],
      method = x$method[1], datasets = nrow(x), fits = nrow(raw),
      r0 = x$r0[1], r = x$r[1], floor_mixture = x$floor_mixture[1],
      quadrature_nodes = x$quadrature_nodes[1],
      discrimination_lower = x$discrimination_lower[1],
      discrimination_upper = x$discrimination_upper[1],
      convergence_rate = mean(raw$converged),
      boundary_rate = mean(raw$boundary_count > 0, na.rm = TRUE),
      difficulty_mse_full = mean(x$difficulty_mse_full),
      difficulty_mse_full_mcse = sd(x$difficulty_mse_full) / sqrt(nrow(x)),
      difficulty_mse_true = mean(x$difficulty_mse_true),
      difficulty_mse_true_mcse = sd(x$difficulty_mse_true) / sqrt(nrow(x)),
      discrimination_mse_full = mean(x$discrimination_mse_full),
      discrimination_mse_true = mean(x$discrimination_mse_true),
      median_elapsed_seconds = median(raw$elapsed_seconds),
      median_effective_probability_n = median(
        raw$effective_probability_n, na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  }
))
rownames(method_summary) <- NULL

paired <- merge(
  dataset_method[dataset_method$method == "uniform",
                 c("setting", "dataset_rep", "difficulty_mse_full",
                   "difficulty_mse_true")],
  dataset_method[dataset_method$method == "target_optimal",
                 c("setting", "dataset_rep", "difficulty_mse_full",
                   "difficulty_mse_true")],
  by = c("setting", "dataset_rep"), suffixes = c("_uniform", "_optimal")
)
setting_meta <- unique(full[c(
  "setting", "factor", "level", "r0", "r", "floor_mixture",
  "quadrature_nodes", "discrimination_lower", "discrimination_upper"
)])

paired_summary <- do.call(rbind, lapply(split(paired, paired$setting), function(x) {
  difference <- x$difficulty_mse_full_uniform -
    x$difficulty_mse_full_optimal
  true_difference <- x$difficulty_mse_true_uniform -
    x$difficulty_mse_true_optimal
  se <- sd(difference) / sqrt(nrow(x))
  critical <- if (nrow(x) > 1L) qt(0.975, nrow(x) - 1L) else NA_real_
  meta <- setting_meta[setting_meta$setting == x$setting[1], ]
  data.frame(
    meta, paired_datasets = nrow(x),
    uniform_difficulty_mse_full = mean(x$difficulty_mse_full_uniform),
    optimal_difficulty_mse_full = mean(x$difficulty_mse_full_optimal),
    mean_difference_full = mean(difference),
    difference_full_mcse = se,
    ci_low_full = mean(difference) - critical * se,
    ci_high_full = mean(difference) + critical * se,
    reduction_percent_full = 100 * mean(difference) /
      mean(x$difficulty_mse_full_uniform),
    optimal_win_rate_full = mean(difference > 0),
    mean_difference_true = mean(true_difference),
    stringsAsFactors = FALSE
  )
}))
rownames(paired_summary) <- NULL

write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)
print(method_summary)
print(paired_summary)

complete <- nrow(full) == 100L && nrow(subsamples) == 400L &&
  all(table(full$setting) == 10L) &&
  all(table(subsamples$setting, subsamples$method) == 20L)
if (complete) {
  convergence_pass <- all(method_summary$convergence_rate >= 0.98) &&
    all(full$converged)
  boundary_pass <- all(method_summary$boundary_rate <= 0.05) &&
    mean(full$boundary_count > 0, na.rm = TRUE) <= 0.05
  primary_pass <- paired_summary$mean_difference_full[
    paired_summary$setting == "primary"
  ] > 0
  positive_count <- sum(paired_summary$mean_difference_full > 0)
  worst_relative_change <- min(
    paired_summary$mean_difference_full /
      paired_summary$uniform_difficulty_mse_full
  )
  robustness_pass <- positive_count >= 8L && worst_relative_change >= -0.20
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    boundary_pass = boundary_pass, primary_pass = primary_pass,
    positive_settings = positive_count,
    worst_relative_improvement = worst_relative_change,
    robustness_pass = robustness_pass,
    overall_pass = convergence_pass && boundary_pass && primary_pass &&
      robustness_pass
  )
} else {
  gate <- data.frame(
    complete = FALSE, convergence_pass = NA, boundary_pass = NA,
    primary_pass = NA, positive_settings = NA_integer_,
    worst_relative_improvement = NA_real_, robustness_pass = NA,
    overall_pass = NA
  )
}
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(gate)
