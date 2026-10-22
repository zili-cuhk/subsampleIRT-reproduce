#!/usr/bin/env Rscript

# Conservative PISA hybrid: free guessing only for selected-response items
# whose adjacent raw-response codebook categories are option letters.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_unified_penalized_mml_core.R"))

analysis <- readRDS(file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
))
format_audit <- read.csv(file.path(
  root, "real_data_audit", "output", "pisa2022_selected_item_format_audit.csv"
), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
format_audit <- format_audit[
  match(colnames(analysis$Y_primary), format_audit$item), , drop = FALSE
]
if (anyNA(format_audit$item) || anyDuplicated(format_audit$item)) {
  stop("Item-format audit is not aligned with the PISA analysis object.")
}
free_guessing <- format_audit$format_class == "selected_response"
if (sum(free_guessing) != 112L || sum(!free_guessing) != 40L) {
  stop("Frozen hybrid item-format counts have changed.")
}
penalty <- default_3pl_penalty(guessing_strength = 0.005)
quadrature <- normal_gauss_quadrature(11L)
output_dir <- file.path(
  root, "real_data_audit", "output", "pisa_hybrid_3pl"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fit_path <- file.path(output_dir, "full_hybrid_fit.rds")
if (file.exists(fit_path)) {
  message("Frozen PISA hybrid fit already exists: ", fit_path)
  quit(save = "no", status = 0)
}

elapsed <- system.time(fit <- tryCatch(
  fit_unified_mml(
    analysis$Y_primary, case_weights = analysis$SENWT,
    free_guessing = free_guessing,
    fixed_guessing = rep(0, ncol(analysis$Y_primary)),
    penalty = penalty, quadrature = quadrature,
    maxit = 750L
  ),
  error = function(e) list(
    converged = FALSE, convergence_code = NA_integer_,
    message = conditionMessage(e)
  )
))["elapsed"]
saveRDS(fit, fit_path)
summary <- data.frame(
  n = nrow(analysis$Y_primary), items = ncol(analysis$Y_primary),
  free_guessing_items = sum(free_guessing),
  fixed_zero_guessing_items = sum(!free_guessing),
  parameter_count = if (isTRUE(fit$converged)) fit$spec$parameter_count else
    2L * ncol(analysis$Y_primary) + sum(free_guessing),
  quadrature_nodes = 11L,
  guessing_penalty_strength = penalty$guessing_strength,
  converged = isTRUE(fit$converged),
  convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else
    fit$convergence_code,
  boundary_count = if (isTRUE(fit$converged)) {
    unified_boundary_count(fit)
  } else NA_integer_,
  objective = if (isTRUE(fit$converged)) fit$objective else NA_real_,
  elapsed_seconds = as.numeric(elapsed),
  message = if (is.null(fit$message)) "" else fit$message,
  stringsAsFactors = FALSE
)
write.csv(summary, file.path(output_dir, "full_hybrid_summary.csv"),
          row.names = FALSE)
if (isTRUE(fit$converged)) {
  item_summary <- data.frame(
    item = colnames(analysis$Y_primary),
    format_class = format_audit$format_class,
    free_guessing = free_guessing,
    difficulty = fit$difficulty,
    discrimination = fit$discrimination,
    guessing = fit$guessing,
    stringsAsFactors = FALSE
  )
  write.csv(item_summary, file.path(output_dir, "full_hybrid_items.csv"),
            row.names = FALSE)
}
print(summary)

