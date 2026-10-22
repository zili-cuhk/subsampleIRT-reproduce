# Summaries and predeclared gates for the formal penalized-3PL experiment.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_dir <- file.path(
  root, "validation", "output",
  if (mode == "formal") "penalized_3pl_formal_200_v2" else
    "penalized_3pl_formal_smoke_v2"
)
full <- read.csv(file.path(output_dir, "full_results.csv"), stringsAsFactors = FALSE)
fits <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
inference <- read.csv(file.path(output_dir, "inference_results.csv"),
                      stringsAsFactors = FALSE)
expected_reps <- if (mode == "formal") 200L else 1L
cells <- c("identified_complete", "identified_incomplete", "weak_stress")
methods <- c(
  "difficulty_targeted", "guessing_targeted", "reported_joint_targeted",
  "native_targeted", "uniform"
)

fit_group <- interaction(fits$cell, fits$method, drop = TRUE)
method_summary <- do.call(rbind, lapply(split(fits, fit_group), function(z) data.frame(
  cell = z$cell[1], method = z$method[1], datasets = nrow(z),
  convergence_rate = mean(z$converged),
  boundary_coordinate_rate = sum(z$boundary_count, na.rm = TRUE) /
    (nrow(z) * 3L * z$items[1]),
  mean_difficulty_mse_full = mean(z$difficulty_mse_full, na.rm = TRUE),
  mean_discrimination_mse_full = mean(z$discrimination_mse_full, na.rm = TRUE),
  mean_guessing_mse_full = mean(z$guessing_mse_full, na.rm = TRUE),
  mean_reported_joint_mse_full = mean(z$reported_joint_mse_full, na.rm = TRUE),
  mean_native_mse_full = mean(z$native_mse_full, na.rm = TRUE),
  median_final_seconds = median(z$final_seconds, na.rm = TRUE),
  stringsAsFactors = FALSE
)))
rownames(method_summary) <- NULL

loss_map <- data.frame(
  method = c("difficulty_targeted", "guessing_targeted",
             "reported_joint_targeted", "native_targeted"),
  loss = c("difficulty_mse_full", "guessing_mse_full",
           "reported_joint_mse_full", "native_mse_full"),
  stringsAsFactors = FALSE
)
paired_rows <- list()
for (cell in cells) {
  uniform <- fits[fits$cell == cell & fits$method == "uniform", ]
  for (k in seq_len(nrow(loss_map))) {
    target <- fits[
      fits$cell == cell & fits$method == loss_map$method[k],
    ]
    target <- target[match(uniform$dataset_rep, target$dataset_rep), ]
    difference <- uniform[[loss_map$loss[k]]] - target[[loss_map$loss[k]]]
    se <- sd(difference) / sqrt(length(difference))
    paired_rows[[length(paired_rows) + 1L]] <- data.frame(
      cell = cell, method = loss_map$method[k], loss = loss_map$loss[k],
      paired_datasets = length(difference),
      mean_uniform_minus_target = mean(difference), mcse = se,
      ci_lower = if (length(difference) > 1L) mean(difference) -
        qt(0.975, length(difference) - 1L) * se else NA_real_,
      ci_upper = if (length(difference) > 1L) mean(difference) +
        qt(0.975, length(difference) - 1L) * se else NA_real_,
      target_wins = sum(difference > 0),
      relative_reduction = mean(difference) /
        mean(uniform[[loss_map$loss[k]]]),
      stringsAsFactors = FALSE
    )
  }
}
paired_summary <- do.call(rbind, paired_rows)

inference_group <- interaction(
  inference$cell, inference$method, inference$family, drop = TRUE
)
inference_summary <- do.call(rbind, lapply(
  split(inference, inference_group), function(z) data.frame(
    cell = z$cell[1], method = z$method[1], family = z$family[1],
    intervals = nrow(z), coverage = mean(z$covered_95),
    mean_standard_error = mean(z$standard_error),
    empirical_rmse = sqrt(mean(z$error^2)),
    se_to_rmse_ratio = mean(z$standard_error) / sqrt(mean(z$error^2)),
    stringsAsFactors = FALSE
  )
))
rownames(inference_summary) <- NULL

complete <- nrow(full) == 3L * expected_reps &&
  nrow(fits) == 3L * 5L * expected_reps &&
  !anyDuplicated(full[c("cell", "dataset_rep")]) &&
  !anyDuplicated(fits[c("cell", "dataset_rep", "method")]) &&
  all(table(full$cell) == expected_reps) &&
  all(table(fits$cell, fits$method) == expected_reps)
if (mode == "formal" && complete) {
  identified_method <- method_summary[
    method_summary$cell != "weak_stress", , drop = FALSE
  ]
  convergence_pass <- all(method_summary$convergence_rate >= 0.98) &&
    all(tapply(full$converged, full$cell, mean) >= 0.98)
  boundary_pass <- all(identified_method$boundary_coordinate_rate <= 0.02)
  primary_pair <- paired_summary[
    paired_summary$cell != "weak_stress" &
      paired_summary$method %in% c(
        "difficulty_targeted", "guessing_targeted",
        "reported_joint_targeted"
      ), , drop = FALSE
  ]
  loss_pass <- all(primary_pair$mean_uniform_minus_target > 0)
  inference_pass <- all(inference_summary$coverage >= 0.92 &
    inference_summary$coverage <= 0.98 &
    inference_summary$se_to_rmse_ratio >= 0.85 &
    inference_summary$se_to_rmse_ratio <= 1.15)
  covariance_pass <- all(
    fits$covariance_valid[
      fits$cell != "weak_stress" &
        fits$method %in% c("reported_joint_targeted", "uniform")
    ], na.rm = TRUE
  )
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    boundary_pass = boundary_pass, loss_pass = loss_pass,
    inference_pass = inference_pass, covariance_pass = covariance_pass,
    overall_pass = convergence_pass && boundary_pass && loss_pass &&
      inference_pass && covariance_pass
  )
} else {
  gate <- data.frame(
    complete = complete, convergence_pass = NA, boundary_pass = NA,
    loss_pass = NA, inference_pass = NA, covariance_pass = NA,
    overall_pass = NA
  )
}
write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)
write.csv(inference_summary, file.path(output_dir, "inference_summary.csv"), row.names = FALSE)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(method_summary)
print(paired_summary)
print(inference_summary)
print(gate)
