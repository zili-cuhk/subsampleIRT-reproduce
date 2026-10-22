#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "application_target_scale_30" else
  "application_target_scale_smoke"
output_dir <- file.path(root, "real_data_audit", "output", output_name)
x <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
expected_reps <- if (mode == "formal") 30L else 1L
methods <- c("difficulty_constrained", "native_constrained", "uniform")

method_summary <- do.call(rbind, lapply(split(x, x$method), function(z) data.frame(
  method = z$method[1], repetitions = nrow(z),
  convergence_rate = mean(z$converged),
  mean_boundary_count = mean(z$boundary_count, na.rm = TRUE),
  mean_difficulty_mse_full = mean(z$difficulty_mse_full, na.rm = TRUE),
  mcse_difficulty_mse_full = sd(z$difficulty_mse_full, na.rm = TRUE) /
    sqrt(sum(is.finite(z$difficulty_mse_full))),
  mean_difficulty_mae_full = mean(z$difficulty_mae_full, na.rm = TRUE),
  median_pilot_seconds = median(z$pilot_seconds, na.rm = TRUE),
  median_probability_seconds = median(z$probability_seconds, na.rm = TRUE),
  median_final_seconds = median(z$final_seconds, na.rm = TRUE),
  median_shared_pilot_total_seconds = median(z$total_seconds, na.rm = TRUE),
  stringsAsFactors = FALSE
)))
rownames(method_summary) <- NULL

wide <- reshape(
  x[, c("replication", "method", "difficulty_mse_full")],
  idvar = "replication", timevar = "method", direction = "wide"
)
comparators <- c("native_constrained", "uniform")
paired_summary <- do.call(rbind, lapply(comparators, function(comparator) {
  difference <- wide[[paste0("difficulty_mse_full.", comparator)]] -
    wide$difficulty_mse_full.difficulty_constrained
  se <- sd(difference) / sqrt(length(difference))
  data.frame(
    comparator = comparator, paired_repetitions = length(difference),
    mean_comparator_minus_difficulty = mean(difference),
    mcse = se,
    ci_lower = if (length(difference) > 1L) mean(difference) -
      qt(0.975, length(difference) - 1L) * se else NA_real_,
    ci_upper = if (length(difference) > 1L) mean(difference) +
      qt(0.975, length(difference) - 1L) * se else NA_real_,
    difficulty_wins = sum(difference > 0),
    relative_reduction = mean(difference) /
      mean(wide[[paste0("difficulty_mse_full.", comparator)]]),
    stringsAsFactors = FALSE
  )
}))

complete <- nrow(x) == expected_reps * length(methods) &&
  all(table(x$method) == expected_reps) && !anyDuplicated(x[c("replication", "method")])
if (mode == "formal" && complete) {
  convergence_pass <- all(method_summary$convergence_rate >= 0.98)
  boundary_pass <- all(x$boundary_count <= ceiling(0.02 * 2L * 152L))
  paired_pass <- all(paired_summary$mean_comparator_minus_difficulty > 0)
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    boundary_pass = boundary_pass, paired_pass = paired_pass,
    overall_pass = convergence_pass && boundary_pass && paired_pass
  )
} else {
  gate <- data.frame(
    complete = complete, convergence_pass = NA, boundary_pass = NA,
    paired_pass = NA, overall_pass = NA
  )
}

write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(method_summary)
print(paired_summary)
print(gate)
