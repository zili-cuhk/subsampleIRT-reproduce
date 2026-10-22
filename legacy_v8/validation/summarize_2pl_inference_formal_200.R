# Summarize the formal or smoke design-conditional inference experiment.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") {
  "2pl_inference_formal_200_v5_fixed_ht"
} else "2pl_inference_smoke_v5_fixed_ht"
output_dir <- file.path(root, "validation", "output", output_name)
fits <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
intervals <- read.csv(file.path(output_dir, "interval_results.csv"), stringsAsFactors = FALSE)
expected_datasets <- if (mode == "formal") 200L else 2L

fit_summary <- do.call(rbind, lapply(split(fits, fits$design), function(x) {
  data.frame(
    design = x$design[1], datasets = nrow(x),
    convergence_rate = mean(x$converged),
    boundary_rate = mean(x$boundary_count > 0, na.rm = TRUE),
    variance_rate = mean(x$variance_available),
    difficulty_mse_full = mean(x$difficulty_mse_full, na.rm = TRUE),
    difficulty_mse_full_mcse = sd(x$difficulty_mse_full, na.rm = TRUE) /
      sqrt(sum(is.finite(x$difficulty_mse_full))),
    mean_ht_normalizer_ratio = mean(x$ht_normalizer_ratio, na.rm = TRUE),
    min_ht_normalizer_ratio = min(x$ht_normalizer_ratio, na.rm = TRUE),
    max_ht_normalizer_ratio = max(x$ht_normalizer_ratio, na.rm = TRUE),
    median_elapsed_seconds = median(x$elapsed_seconds, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
rownames(fit_summary) <- NULL

item_summary <- do.call(rbind, lapply(
  split(intervals, interaction(intervals$design, intervals$item, drop = TRUE)),
  function(x) data.frame(
    design = x$design[1], item = x$item[1], datasets = nrow(x),
    coverage = mean(x$covered), empirical_se = sd(x$error),
    estimated_se = mean(x$standard_error), stringsAsFactors = FALSE
  )
))
rownames(item_summary) <- NULL

coverage_summary <- do.call(rbind, lapply(split(item_summary, item_summary$design),
  function(x) {
    raw <- intervals[intervals$design == x$design[1], ]
    data.frame(
      design = x$design[1], intervals = nrow(raw),
      pooled_coverage = mean(raw$covered),
      mean_item_coverage = mean(x$coverage),
      mean_empirical_se = mean(x$empirical_se),
      mean_estimated_se = mean(x$estimated_se),
      empirical_to_estimated_se = mean(x$empirical_se) / mean(x$estimated_se),
      stringsAsFactors = FALSE
    )
  }
))
rownames(coverage_summary) <- NULL

complete <- nrow(fits) == 2L * expected_datasets &&
  nrow(intervals) == 2L * expected_datasets * 20L &&
  all(table(fits$design) == expected_datasets) &&
  all(table(intervals$design) == expected_datasets * 20L)
if (mode == "formal" && complete) {
  convergence_pass <- all(fit_summary$convergence_rate >= 0.98)
  boundary_pass <- all(fit_summary$boundary_rate == 0)
  variance_pass <- all(fit_summary$variance_rate >= 0.98)
  coverage_pass <- all(coverage_summary$pooled_coverage >= 0.93 &
                         coverage_summary$pooled_coverage <= 0.97)
  calibration_pass <- all(
    coverage_summary$empirical_to_estimated_se >= 0.85 &
      coverage_summary$empirical_to_estimated_se <= 1.15
  )
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    boundary_pass = boundary_pass, variance_pass = variance_pass,
    coverage_pass = coverage_pass, calibration_pass = calibration_pass,
    overall_pass = convergence_pass && boundary_pass && variance_pass &&
      coverage_pass && calibration_pass
  )
} else {
  gate <- data.frame(
    complete = complete, convergence_pass = NA, boundary_pass = NA,
    variance_pass = NA, coverage_pass = NA, calibration_pass = NA,
    overall_pass = NA
  )
}

write.csv(fit_summary, file.path(output_dir, "fit_summary.csv"), row.names = FALSE)
write.csv(item_summary, file.path(output_dir, "item_summary.csv"), row.names = FALSE)
write.csv(coverage_summary, file.path(output_dir, "coverage_summary.csv"), row.names = FALSE)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(fit_summary)
print(coverage_summary)
print(gate)
