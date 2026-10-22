#!/usr/bin/env Rscript

# Exact checkpointed refits under all 80 supplied PISA replicate weights.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

output_dir <- file.path(root, "real_data_audit", "output", "pisa_brr_80")
fit_dir <- file.path(output_dir, "fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
analysis <- readRDS(file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
))
replicate_object <- readRDS(file.path(
  output_dir, "pisa2022_aus_replicate_weights_internal.rds"
))
benchmark <- readRDS(file.path(
  root, "real_data_audit", "output", "application_all_items", "fits",
  "primary_weighted.rds"
))
if (!isTRUE(benchmark$converged)) stop("Frozen full PISA fit did not converge.")
if (!identical(analysis$CNTSTUID, replicate_object$CNTSTUID)) {
  stop("Replicate weights are not aligned with the analysis object.")
}

result_path <- file.path(output_dir, "replicate_fit_results.csv")
item_path <- file.path(output_dir, "replicate_item_estimates.csv")
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.")
}
quadrature <- normal_gauss_quadrature(11L)

read_csv_or_empty <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE) else data.frame()
}
append_csv <- function(rows, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, rows), path, row.names = FALSE)
}
boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance |
        abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}

results <- read_csv_or_empty(result_path)
new_tasks <- 0L
for (replicate_index in seq_len(80L)) {
  if (nrow(results) && replicate_index %in% results$replicate) next
  if (new_tasks >= max_new_tasks) break
  weights <- replicate_object$replicate_weights[, replicate_index]
  elapsed <- system.time(fit <- tryCatch(
    fit_2pl_mml(
      analysis$Y_primary, case_weights = weights,
      start = benchmark$parameter, quadrature = quadrature
    ),
    error = function(e) list(
      converged = FALSE, convergence_code = NA_integer_,
      message = conditionMessage(e)
    )
  ))["elapsed"]
  saveRDS(fit, file.path(fit_dir, sprintf("replicate_%02d.rds", replicate_index)))
  row <- data.frame(
    replicate = replicate_index,
    weight_name = replicate_object$replicate_weight_names[replicate_index],
    n = nrow(analysis$Y_primary), items = ncol(analysis$Y_primary),
    quadrature_nodes = 11L,
    converged = isTRUE(fit$converged),
    convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else
      fit$convergence_code,
    boundary_count = boundary_count(fit),
    objective = if (isTRUE(fit$converged)) fit$objective else NA_real_,
    maximum_absolute_difficulty_shift = if (isTRUE(fit$converged)) {
      max(abs(fit$difficulty - benchmark$difficulty))
    } else NA_real_,
    elapsed_seconds = as.numeric(elapsed),
    message = if (is.null(fit$message)) "" else fit$message,
    stringsAsFactors = FALSE
  )
  append_csv(row, result_path)
  if (isTRUE(fit$converged)) {
    append_csv(data.frame(
      replicate = replicate_index,
      item = colnames(analysis$Y_primary),
      difficulty = fit$difficulty,
      discrimination = fit$discrimination,
      stringsAsFactors = FALSE
    ), item_path)
  }
  results <- read_csv_or_empty(result_path)
  new_tasks <- new_tasks + 1L
  message("Completed exact PISA BRR refit ", replicate_index,
          "/80; new tasks=", new_tasks)
}
message("New exact PISA BRR refits completed: ", new_tasks)
message("Checkpoint: ", result_path)

