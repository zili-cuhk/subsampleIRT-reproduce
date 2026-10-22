#!/usr/bin/env Rscript

# Audit only the point-estimation components of the frozen scaling experiment.
# The legacy variance_seconds field predates the corrected v5 covariance and is
# deliberately excluded from the summary and gate.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source_dir <- file.path(
  root, "validation", "output", "reference_v4_2pl_scaling_formal"
)
output_dir <- file.path(
  root, "validation", "output", "2pl_scaling_point_evidence_v5"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

x <- read.csv(file.path(source_dir, "scaling_results.csv"), stringsAsFactors = FALSE)
expected_n <- c(5000L, 10000L, 20000L, 40000L)
subsample_point_columns <- c(
  "pilot_seconds", "score_opg_seconds",
  "probability_seconds", "final_seconds"
)
x$point_total_seconds <- rowSums(x[subsample_point_columns])

complete <- nrow(x) == 40L &&
  identical(sort(unique(x$n)), expected_n) &&
  all(table(x$n) == 10L) &&
  !anyDuplicated(x[c("n", "dataset_rep")])
fit_pass <- all(x$full_converged) && all(x$final_converged) &&
  all(x$full_boundary_count == 0) && all(x$final_boundary_count == 0)
design_pass <- all(x$probability_valid) &&
  all(x$stratum_mass_max_error <= 1e-10)
timing_pass <- all(vapply(
  c("full_seconds", subsample_point_columns, "point_total_seconds"),
  function(name) all(is.finite(x[[name]])) && all(x[[name]] >= 0),
  logical(1)
)) && all(x$full_seconds > 0) && all(x$point_total_seconds > 0)

summary_rows <- do.call(rbind, lapply(split(x, x$n), function(z) {
  data.frame(
    n = z$n[1], datasets = nrow(z),
    median_full_seconds = median(z$full_seconds),
    median_pilot_seconds = median(z$pilot_seconds),
    median_score_opg_seconds = median(z$score_opg_seconds),
    median_probability_seconds = median(z$probability_seconds),
    median_final_seconds = median(z$final_seconds),
    median_point_total_seconds = median(z$point_total_seconds),
    median_full_over_point_speedup = median(z$full_seconds) /
      median(z$point_total_seconds),
    stringsAsFactors = FALSE
  )
}))
rownames(summary_rows) <- NULL

gate <- data.frame(
  complete = complete,
  fit_pass = fit_pass,
  design_pass = design_pass,
  timing_pass = timing_pass,
  covariance_timing_included = FALSE,
  overall_pass = complete && fit_pass && design_pass && timing_pass,
  stringsAsFactors = FALSE
)

write.csv(
  summary_rows, file.path(output_dir, "point_scaling_summary.csv"),
  row.names = FALSE
)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(summary_rows)
print(gate)
if (!isTRUE(gate$overall_pass)) stop("Point-scaling evidence gate failed.")
cat("SCALING_POINT_EVIDENCE_V5_AUDIT_OK\n")
