# Summarize formal or smoke computational scaling results.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "2pl_scaling_formal_v5_fixed_ht" else "2pl_scaling_smoke_v5_fixed_ht"
output_dir <- file.path(root, "validation", "output", output_name)
x <- read.csv(file.path(output_dir, "scaling_results.csv"), stringsAsFactors = FALSE)
x$point_total_seconds <- with(
  x, pilot_seconds + score_opg_seconds + probability_seconds + final_seconds
)
expected_n <- if (mode == "formal") c(5000L, 10000L, 20000L, 40000L) else c(2500L, 5000L)
expected_reps <- if (mode == "formal") 10L else 1L
time_columns <- c(
  "full_seconds", "pilot_seconds", "score_opg_seconds", "probability_seconds",
  "final_seconds", "point_total_seconds", "variance_seconds",
  "target_total_seconds"
)

summary_rows <- do.call(rbind, lapply(split(x, x$n), function(z) {
  out <- data.frame(
    n = z$n[1], datasets = nrow(z),
    full_convergence_rate = mean(z$full_converged),
    final_convergence_rate = mean(z$final_converged),
    median_difficulty_mse_full = median(z$difficulty_mse_full, na.rm = TRUE),
    median_peak_r_heap_mb = median(z$approximate_peak_r_heap_mb),
    median_principal_object_mb = median(z$principal_object_mb),
    median_full_over_point_speedup = median(z$full_seconds) /
      median(z$point_total_seconds),
    mean_ht_normalizer_ratio = mean(z$ht_normalizer_ratio),
    min_ht_normalizer_ratio = min(z$ht_normalizer_ratio),
    max_ht_normalizer_ratio = max(z$ht_normalizer_ratio),
    stringsAsFactors = FALSE
  )
  for (name in time_columns) out[[paste0("median_", name)]] <- median(z[[name]])
  out
}))
rownames(summary_rows) <- NULL

slope_rows <- do.call(rbind, lapply(time_columns, function(name) {
  med <- tapply(x[[name]], x$n, median)
  data.frame(
    component = name,
    log_log_slope = if (length(med) >= 2L && all(med > 0)) {
      unname(coef(lm(log(as.numeric(med)) ~ log(as.numeric(names(med)))))[2])
    } else NA_real_,
    stringsAsFactors = FALSE
  )
}))

complete <- nrow(x) == length(expected_n) * expected_reps &&
  identical(sort(unique(x$n)), sort(expected_n)) &&
  all(table(x$n) == expected_reps) &&
  !anyDuplicated(x[c("n", "dataset_rep")])
if (mode == "formal" && complete) {
  convergence_pass <- mean(x$full_converged) >= 0.98 &&
    mean(x$final_converged) >= 0.98
  boundary_pass <- all(x$full_boundary_count == 0) &&
    all(x$final_boundary_count == 0)
  variance_pass <- mean(x$variance_available) >= 0.98
  probability_pass <- all(x$probability_valid) &&
    max(x$stratum_mass_max_error) <= 1e-10
  covariance_implementation_pass <-
    all(x$covariance_implementation == "fixed_rW_centered_r_rminus1") &&
    all(is.finite(x$ht_normalizer_ratio)) && all(x$ht_normalizer_ratio > 0)
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    boundary_pass = boundary_pass, variance_pass = variance_pass,
    probability_pass = probability_pass,
    covariance_implementation_pass = covariance_implementation_pass,
    overall_pass = convergence_pass && boundary_pass && variance_pass &&
      probability_pass && covariance_implementation_pass
  )
} else {
  gate <- data.frame(
    complete = complete, convergence_pass = NA, boundary_pass = NA,
    variance_pass = NA, probability_pass = NA,
    covariance_implementation_pass = NA, overall_pass = NA
  )
}

write.csv(summary_rows, file.path(output_dir, "scaling_summary.csv"), row.names = FALSE)
write.csv(slope_rows, file.path(output_dir, "scaling_slopes.csv"), row.names = FALSE)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(summary_rows)
print(slope_rows)
print(gate)
