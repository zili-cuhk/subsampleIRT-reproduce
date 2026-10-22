# Reduced timing check: exact aggregated Rasch CML versus person subsampling.
# Results are diagnostic and must not be used as formal manuscript benchmarks.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "rasch_cml_core.R"))
output_dir <- file.path(root, "validation", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20260713)
n_grid <- c(10000L, 50000L, 100000L)
items <- 12L
repeats <- 3L
delta_true <- seq(-1.5, 1.5, length.out = items)
delta_true <- delta_true - mean(delta_true)
rows <- list()
counter <- 1L

for (n in n_grid) {
  Y <- simulate_rasch(n, delta_true)
  reference <- fit_rasch_cml_aggregated(Y = Y)
  if (!reference$converged) stop("Reference aggregated CML did not converge.")

  for (b in seq_len(repeats)) {
    full_time <- system.time(full_fit <- fit_rasch_cml_aggregated(Y = Y))["elapsed"]
    row_time <- system.time(row_fit <- fit_rasch_cml(Y))["elapsed"]
    subsample_time <- system.time(sub_fit <- fit_rasch_cml_two_stage(
      Y, r0 = 100L, r = 500L, method = "mmse"
    ))["elapsed"]
    rows[[counter]] <- data.frame(
      n = n,
      items = items,
      replication = b,
      full_aggregated_seconds = as.numeric(full_time),
      full_row_seconds = as.numeric(row_time),
      subsample_mmse_seconds = as.numeric(subsample_time),
      row_vs_aggregated_delta_max_error = max(abs(row_fit$delta - full_fit$delta)),
      subsample_squared_error_full = if (isTRUE(sub_fit$converged)) {
        sum((sub_fit$delta - full_fit$delta)^2)
      } else NA_real_,
      full_converged = full_fit$converged,
      row_converged = row_fit$converged,
      subsample_converged = isTRUE(sub_fit$converged)
    )
    counter <- counter + 1L
  }
}

raw <- do.call(rbind, rows)
summary <- do.call(rbind, lapply(split(raw, raw$n), function(x) data.frame(
  n = x$n[1],
  items = x$items[1],
  full_aggregated_seconds = median(x$full_aggregated_seconds),
  full_row_seconds = median(x$full_row_seconds),
  subsample_mmse_seconds = median(x$subsample_mmse_seconds),
  subsample_to_exact_time_ratio = median(
    x$subsample_mmse_seconds / x$full_aggregated_seconds
  ),
  row_vs_aggregated_delta_max_error = max(x$row_vs_aggregated_delta_max_error),
  mean_subsample_squared_error_full = mean(x$subsample_squared_error_full)
)))
rownames(summary) <- NULL

write.csv(raw, file.path(output_dir, "cml_compression_benchmark_raw.csv"), row.names = FALSE)
write.csv(summary, file.path(output_dir, "cml_compression_benchmark_summary.csv"), row.names = FALSE)
print(summary)

if (max(raw$row_vs_aggregated_delta_max_error) > 1e-8) {
  stop("Aggregated and row-level CML estimates disagree.")
}
if (!all(raw$full_converged & raw$row_converged & raw$subsample_converged)) {
  stop("At least one timing fit did not converge.")
}
message("Diagnostic compression benchmark written to: ", output_dir)
