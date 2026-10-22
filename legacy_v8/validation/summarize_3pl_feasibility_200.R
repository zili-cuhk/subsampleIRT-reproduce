# Summarize the 3PL feasibility gate.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "3pl_feasibility_200" else "3pl_feasibility_smoke"
output_dir <- file.path(root, "validation", "output", output_name)
full <- read.csv(file.path(output_dir, "full_results.csv"), stringsAsFactors = FALSE)
fits <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
expected <- if (mode == "formal") 200L else 2L

method_summary <- do.call(rbind, lapply(split(fits, fits$method), function(x) data.frame(
  method = x$method[1], datasets = nrow(x),
  convergence_rate = mean(x$converged),
  boundary_rate = mean(x$boundary_count > 0, na.rm = TRUE),
  mean_difficulty_mse_full = mean(x$difficulty_mse_full, na.rm = TRUE),
  mcse_difficulty_mse_full = sd(x$difficulty_mse_full, na.rm = TRUE) /
    sqrt(sum(is.finite(x$difficulty_mse_full))),
  mean_discrimination_mse_full = mean(x$discrimination_mse_full, na.rm = TRUE),
  mean_guessing_mse_full = mean(x$guessing_mse_full, na.rm = TRUE),
  median_final_seconds = median(x$final_seconds, na.rm = TRUE),
  stringsAsFactors = FALSE
)))
rownames(method_summary) <- NULL
wide <- merge(
  fits[fits$method == "difficulty_constrained",
       c("dataset_rep", "difficulty_mse_full")],
  fits[fits$method == "uniform", c("dataset_rep", "difficulty_mse_full")],
  by = "dataset_rep", suffixes = c("_target", "_uniform")
)
wide <- wide[
  is.finite(wide$difficulty_mse_full_target) &
    is.finite(wide$difficulty_mse_full_uniform),
]
difference <- wide$difficulty_mse_full_uniform - wide$difficulty_mse_full_target
se <- sd(difference) / sqrt(length(difference))
paired <- data.frame(
  datasets = length(difference), mean_uniform_minus_target = mean(difference),
  mcse = se,
  ci_lower = if (length(difference) > 1L) mean(difference) -
    qt(0.975, length(difference) - 1L) * se else NA_real_,
  ci_upper = if (length(difference) > 1L) mean(difference) +
    qt(0.975, length(difference) - 1L) * se else NA_real_,
  target_wins = sum(difference > 0),
  relative_reduction = mean(difference) / mean(wide$difficulty_mse_full_uniform)
)

complete <- nrow(full) == expected && nrow(fits) == 2L * expected &&
  all(table(fits$method) == expected) && !anyDuplicated(full$dataset_rep) &&
  !anyDuplicated(fits[c("dataset_rep", "method")])
if (mode == "formal" && complete) {
  convergence_pass <- mean(full$converged) >= 0.98 &&
    all(method_summary$convergence_rate >= 0.98)
  boundary_pass <- all(full$boundary_count <= 2L) &&
    all(fits$boundary_count <= 2L)
  loss_pass <- paired$mean_uniform_minus_target > 0 && paired$ci_lower > 0
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    boundary_pass = boundary_pass, loss_pass = loss_pass,
    overall_pass = convergence_pass && boundary_pass && loss_pass
  )
} else {
  gate <- data.frame(
    complete = complete, convergence_pass = NA, boundary_pass = NA,
    loss_pass = NA, overall_pass = NA
  )
}

write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(paired, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(method_summary)
print(paired)
print(gate)
