# Summarize the joint-target and fixed-full-target inference checkpoint.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_joint_inference")
full <- read.csv(file.path(output_dir, "full_results.csv"))
fits <- read.csv(file.path(output_dir, "fit_results.csv"))
intervals <- read.csv(file.path(output_dir, "interval_results.csv"))

fit_summary <- do.call(rbind, lapply(split(fits, fits$design), function(x) {
  data.frame(
    design = x$design[1], target = x$target[1], datasets = nrow(x),
    convergence_rate = mean(x$converged),
    boundary_rate = mean(x$boundary_count > 0, na.rm = TRUE),
    difficulty_mse_full = mean(x$difficulty_mse_full),
    difficulty_mse_full_mcse = sd(x$difficulty_mse_full) / sqrt(nrow(x)),
    log_discrimination_mse_full = mean(x$log_discrimination_mse_full),
    log_discrimination_mse_full_mcse = sd(x$log_discrimination_mse_full) /
      sqrt(nrow(x)),
    joint_loss_full = mean(x$joint_loss_full),
    joint_loss_full_mcse = sd(x$joint_loss_full) / sqrt(nrow(x)),
    median_elapsed_seconds = median(x$elapsed_seconds),
    median_effective_probability_n = median(x$effective_probability_n),
    stringsAsFactors = FALSE
  )
}))
rownames(fit_summary) <- NULL

item_calibration <- do.call(rbind, lapply(
  split(intervals, interaction(intervals$design, intervals$component,
                               intervals$item, drop = TRUE)),
  function(x) data.frame(
    design = x$design[1], component = x$component[1], item = x$item[1],
    datasets = nrow(x), coverage = mean(x$covered),
    empirical_se = sd(x$error), estimated_se = mean(x$standard_error),
    stringsAsFactors = FALSE
  )
))
rownames(item_calibration) <- NULL

coverage_summary <- do.call(rbind, lapply(
  split(item_calibration,
        interaction(item_calibration$design, item_calibration$component,
                    drop = TRUE)),
  function(x) {
    raw <- intervals[intervals$design == x$design[1] &
                       intervals$component == x$component[1], ]
    data.frame(
      design = x$design[1], component = x$component[1],
      intervals = nrow(raw), coverage = mean(raw$covered),
      mean_empirical_se = mean(x$empirical_se),
      mean_estimated_se = mean(x$estimated_se),
      empirical_to_estimated_se = mean(x$empirical_se) /
        mean(x$estimated_se),
      stringsAsFactors = FALSE
    )
  }
))
rownames(coverage_summary) <- NULL

write.csv(fit_summary, file.path(output_dir, "fit_summary.csv"), row.names = FALSE)
write.csv(item_calibration, file.path(output_dir, "item_calibration.csv"), row.names = FALSE)
write.csv(coverage_summary, file.path(output_dir, "coverage_summary.csv"), row.names = FALSE)
print(fit_summary)
print(coverage_summary)

complete <- nrow(full) == 10L && nrow(fits) == 30L &&
  nrow(intervals) == 1000L && all(table(fits$design) == 10L)
if (complete) {
  convergence_pass <- all(fit_summary$convergence_rate >= 0.98) &&
    all(full$converged)
  difficulty_uniform <- fit_summary$difficulty_mse_full[
    fit_summary$design == "uniform_joint"
  ]
  difficulty_optimal <- fit_summary$difficulty_mse_full[
    fit_summary$design == "difficulty_optimal"
  ]
  joint_uniform <- fit_summary$joint_loss_full[
    fit_summary$design == "uniform_joint"
  ]
  joint_optimal <- fit_summary$joint_loss_full[
    fit_summary$design == "joint_optimal"
  ]
  joint_difficulty <- fit_summary$difficulty_mse_full[
    fit_summary$design == "joint_optimal"
  ]
  loss_pass <- difficulty_optimal < difficulty_uniform &&
    joint_optimal < joint_uniform &&
    joint_difficulty <= 1.25 * difficulty_optimal
  coverage_pass <- all(coverage_summary$coverage >= 0.92 &
                         coverage_summary$coverage <= 0.98)
  calibration_pass <- all(
    coverage_summary$empirical_to_estimated_se >= 0.85 &
      coverage_summary$empirical_to_estimated_se <= 1.15
  )
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    loss_pass = loss_pass, coverage_pass = coverage_pass,
    calibration_pass = calibration_pass,
    overall_pass = convergence_pass && loss_pass && coverage_pass &&
      calibration_pass
  )
} else {
  gate <- data.frame(
    complete = FALSE, convergence_pass = NA, loss_pass = NA,
    coverage_pass = NA, calibration_pass = NA, overall_pass = NA
  )
}
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(gate)
