#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "application_path_matched_uniform_30" else
  "application_path_matched_uniform_smoke"
output_dir <- file.path(root, "real_data_audit", "output", output_name)
task_dir <- file.path(output_dir, "tasks")
expected_reps <- if (mode == "formal") 30L else 1L

task_files <- list.files(task_dir, pattern = "^rep[0-9]{2}[.]rds$", full.names = TRUE)
if (!length(task_files)) stop("No path-matched uniform task files found.")
tasks <- lapply(task_files, readRDS)

fit_results <- do.call(rbind, lapply(tasks, function(z) data.frame(
  mode = z$mode, replication = z$replication, method = z$method,
  pilot_seed = z$pilot_seed, final_seed = z$final_seed,
  n = z$n, items = z$items, r0 = z$r0, r = z$r, epsilon = z$epsilon,
  regularization = z$regularization, converged = z$converged,
  convergence_code = z$convergence_code, boundary_count = z$boundary_count,
  difficulty_mse_full = z$difficulty_mse_full,
  difficulty_mae_full = z$difficulty_mae_full,
  difficulty_correlation_full = z$difficulty_correlation_full,
  pilot_seconds = z$pilot_seconds, final_seconds = z$final_seconds,
  total_seconds = z$total_seconds, min_probability = z$min_probability,
  max_probability = z$max_probability,
  effective_probability_n = z$effective_probability_n,
  stratum_mass_max_error = z$stratum_mass_max_error,
  message = z$message, stringsAsFactors = FALSE
)))
fit_results <- fit_results[order(fit_results$replication), ]

item_results <- do.call(rbind, lapply(tasks, function(z) data.frame(
  mode = z$mode, replication = z$replication, method = z$method,
  item = z$item, difficulty_full = z$difficulty_full,
  difficulty_estimate = z$difficulty_estimate,
  discrimination_full = z$discrimination_full,
  discrimination_estimate = z$discrimination_estimate,
  stringsAsFactors = FALSE
)))
item_results <- item_results[order(item_results$replication, item_results$item), ]

method_summary <- data.frame(
  method = "path_matched_uniform",
  repetitions = nrow(fit_results),
  convergence_rate = mean(fit_results$converged),
  mean_boundary_count = mean(fit_results$boundary_count, na.rm = TRUE),
  mean_difficulty_mse_full = mean(fit_results$difficulty_mse_full, na.rm = TRUE),
  mcse_difficulty_mse_full = sd(fit_results$difficulty_mse_full, na.rm = TRUE) /
    sqrt(sum(is.finite(fit_results$difficulty_mse_full))),
  mean_difficulty_mae_full = mean(fit_results$difficulty_mae_full, na.rm = TRUE),
  median_pilot_seconds = median(fit_results$pilot_seconds, na.rm = TRUE),
  median_final_seconds = median(fit_results$final_seconds, na.rm = TRUE),
  median_shared_pilot_total_seconds = median(fit_results$total_seconds, na.rm = TRUE),
  stringsAsFactors = FALSE
)

existing_dir <- file.path(
  root, "real_data_audit", "output", "application_target_scale_30"
)
existing <- read.csv(file.path(existing_dir, "fit_results.csv"), stringsAsFactors = FALSE)
existing <- existing[existing$method %in% c(
  "difficulty_constrained", "native_constrained", "uniform"
), ]
combined <- rbind(
  existing[, intersect(names(existing), names(fit_results))],
  fit_results[, intersect(names(existing), names(fit_results))]
)

difficulty <- existing[existing$method == "difficulty_constrained",
  c("replication", "difficulty_mse_full", "difficulty_mae_full")]
names(difficulty)[-1] <- paste0(names(difficulty)[-1], "_difficulty")
matched <- fit_results[, c(
  "replication", "difficulty_mse_full", "difficulty_mae_full"
)]
names(matched)[-1] <- paste0(names(matched)[-1], "_matched_uniform")
paired <- merge(difficulty, matched, by = "replication", all = FALSE)

summarize_difference <- function(metric) {
  difference <- paired[[paste0(metric, "_matched_uniform")]] -
    paired[[paste0(metric, "_difficulty")]]
  k <- length(difference)
  se <- if (k > 1L) sd(difference) / sqrt(k) else NA_real_
  critical <- if (k > 1L) qt(0.975, k - 1L) else NA_real_
  data.frame(
    metric = metric,
    paired_repetitions = k,
    difficulty_mean = mean(paired[[paste0(metric, "_difficulty")]]),
    path_matched_uniform_mean = mean(paired[[paste0(metric, "_matched_uniform")]]),
    mean_matched_minus_difficulty = mean(difference),
    mcse = se,
    ci_lower = mean(difference) - critical * se,
    ci_upper = mean(difference) + critical * se,
    difficulty_wins = sum(difference > 0),
    relative_reduction = mean(difference) /
      mean(paired[[paste0(metric, "_matched_uniform")]]),
    stringsAsFactors = FALSE
  )
}
paired_summary <- rbind(
  summarize_difference("difficulty_mse_full"),
  summarize_difference("difficulty_mae_full")
)

complete <- nrow(fit_results) == expected_reps &&
  !anyDuplicated(fit_results$replication) &&
  identical(sort(fit_results$replication), seq_len(expected_reps))
numerical_pass <- complete && all(fit_results$converged) &&
  all(fit_results$boundary_count <= ceiling(0.02 * 2L * 152L)) &&
  all(is.finite(fit_results$difficulty_mse_full)) &&
  all(fit_results$stratum_mass_max_error <= 1e-12)
contrast_resolved <- complete && paired_summary$ci_lower[1] > 0
gate <- data.frame(
  complete = complete,
  numerical_pass = numerical_pass,
  mse_direction_favors_difficulty = if (complete) {
    paired_summary$mean_matched_minus_difficulty[1] > 0
  } else NA,
  mse_contrast_resolved = if (complete) contrast_resolved else NA,
  stringsAsFactors = FALSE
)

write.csv(fit_results, file.path(output_dir, "fit_results.csv"), row.names = FALSE)
write.csv(item_results, file.path(output_dir, "item_results.csv"), row.names = FALSE)
write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(combined, file.path(output_dir, "four_design_results.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(output_dir, "paired_path_matched_summary.csv"), row.names = FALSE)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)

print(method_summary)
print(paired_summary)
print(gate)
