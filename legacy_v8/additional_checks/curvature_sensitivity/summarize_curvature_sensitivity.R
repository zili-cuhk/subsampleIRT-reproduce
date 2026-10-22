#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
experiment_dir <- normalizePath(dirname(script_path), mustWork = TRUE)
mode <- match.arg(Sys.getenv("CSDA_CURVATURE_MODE", "smoke"), c("smoke", "formal"))
dataset_reps <- if (mode == "formal") 30L else 2L
subsample_reps <- if (mode == "formal") 2L else 1L
output_dir <- file.path(experiment_dir, "output", mode)
checkpoint_dir <- file.path(output_dir, "checkpoints")
fit_path <- file.path(output_dir, "fit_results.csv")
pair_path <- file.path(output_dir, "pair_results.csv")

if (!file.exists(fit_path) || !file.exists(pair_path)) {
  stop("Curvature result files are missing.", call. = FALSE)
}
fits <- read.csv(fit_path, stringsAsFactors = FALSE)
pairs <- read.csv(pair_path, stringsAsFactors = FALSE)
fits$converged <- tolower(as.character(fits$converged)) == "true"
pairs$complete <- tolower(as.character(pairs$complete)) == "true"
cells <- c("J20_complete", "J40_four_forms")
curvatures <- c("opg", "hessian")

dataset_fits <- aggregate(
  cbind(
    difficulty_mse_full, difficulty_mse_true, discrimination_mse_full,
    pilot_seconds, design_seconds, final_seconds, total_seconds,
    effective_probability_n, boundary_count
  ) ~ cell + dataset_rep + curvature,
  data = fits, FUN = mean, na.rm = TRUE
)
dataset_status <- aggregate(
  converged ~ cell + dataset_rep + curvature,
  data = fits, FUN = function(x) all(x %in% TRUE)
)
dataset_fits <- merge(
  dataset_fits, dataset_status,
  by = c("cell", "dataset_rep", "curvature"), all = TRUE
)

summary_group <- function(x) {
  valid <- x[x$converged %in% TRUE,]
  mse <- valid$difficulty_mse_full
  data.frame(
    cell = x$cell[1], curvature = x$curvature[1],
    datasets_attempted = nrow(x), datasets_valid = nrow(valid),
    convergence_rate = nrow(valid) / nrow(x),
    mean_difficulty_mse_full = if (nrow(valid)) mean(mse) else NA_real_,
    mcse_difficulty_mse_full = if (nrow(valid) > 1L) {
      sd(mse) / sqrt(nrow(valid))
    } else NA_real_,
    mean_difficulty_mse_true = if (nrow(valid)) {
      mean(valid$difficulty_mse_true)
    } else NA_real_,
    mean_discrimination_mse_full = if (nrow(valid)) {
      mean(valid$discrimination_mse_full)
    } else NA_real_,
    median_effective_probability_n = if (nrow(valid)) {
      median(valid$effective_probability_n)
    } else NA_real_,
    median_design_seconds = if (nrow(valid)) median(valid$design_seconds) else NA_real_,
    median_total_seconds = if (nrow(valid)) median(valid$total_seconds) else NA_real_,
    mean_boundary_count = if (nrow(valid)) mean(valid$boundary_count) else NA_real_,
    stringsAsFactors = FALSE
  )
}
summary <- do.call(rbind, lapply(
  split(dataset_fits, interaction(dataset_fits$cell, dataset_fits$curvature)),
  summary_group
))
rownames(summary) <- NULL
write.csv(summary, file.path(output_dir, "curvature_summary.csv"), row.names = FALSE)

paired_rows <- vector("list", length(cells))
for (cell_index in seq_along(cells)) {
  cell <- cells[cell_index]
  opg <- dataset_fits[
    dataset_fits$cell == cell & dataset_fits$curvature == "opg",
  ]
  hessian <- dataset_fits[
    dataset_fits$cell == cell & dataset_fits$curvature == "hessian",
  ]
  merged <- merge(
    opg, hessian, by = c("cell", "dataset_rep"),
    suffixes = c("_opg", "_hessian")
  )
  difference <- merged$difficulty_mse_full_opg -
    merged$difficulty_mse_full_hessian
  critical <- qt(0.975, df = nrow(merged) - 1L)
  se <- sd(difference) / sqrt(nrow(merged))
  cell_pairs <- pairs[pairs$cell == cell & pairs$complete %in% TRUE,]
  paired_rows[[cell_index]] <- data.frame(
    cell = cell, datasets = nrow(merged),
    mean_opg_minus_hessian_mse = mean(difference),
    mcse = se, ci_lower = mean(difference) - critical * se,
    ci_upper = mean(difference) + critical * se,
    mean_probability_pearson = mean(cell_pairs$probability_pearson),
    mean_probability_spearman = mean(cell_pairs$probability_spearman),
    mean_probability_l1 = mean(cell_pairs$probability_l1),
    mean_top10_overlap = mean(cell_pairs$top10_overlap),
    stringsAsFactors = FALSE
  )
}
paired <- do.call(rbind, paired_rows)
write.csv(paired, file.path(output_dir, "curvature_paired.csv"), row.names = FALSE)

expected_tasks <- length(cells) * dataset_reps * subsample_reps
expected_fits <- expected_tasks * length(curvatures)
checkpoints <- list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE)
checkpoint_complete <- if (length(checkpoints)) {
  vapply(checkpoints, function(path) isTRUE(readRDS(path)$complete), logical(1))
} else logical()
complete <- nrow(fits) == expected_fits && nrow(pairs) == expected_tasks &&
  length(checkpoints) == expected_tasks && all(checkpoint_complete) &&
  !anyDuplicated(fits[c("cell", "dataset_rep", "subsample_rep", "curvature")]) &&
  !anyDuplicated(pairs[c("cell", "dataset_rep", "subsample_rep")])
pair_method_pass <- complete && all(vapply(cells, function(cell) {
  all(vapply(seq_len(dataset_reps), function(dataset_rep) {
    all(vapply(seq_len(subsample_reps), function(subsample_rep) {
      present <- fits$curvature[
        fits$cell == cell & fits$dataset_rep == dataset_rep &
          fits$subsample_rep == subsample_rep
      ]
      setequal(present, curvatures)
    }, logical(1)))
  }, logical(1)))
}, logical(1)))
convergence_pass <- complete && mean(fits$converged) >= 0.98
boundary_pass <- complete && sum(fits$boundary_count, na.rm = TRUE) /
  (sum(fits$items) * 2) <= 0.02
probability_pass <- complete &&
  all(is.finite(pairs$probability_pearson)) &&
  all(is.finite(pairs$probability_spearman)) &&
  all(is.finite(pairs$probability_l1)) &&
  all(is.finite(pairs$probability_max_abs)) &&
  all(is.finite(pairs$top10_overlap)) &&
  all(fits$min_probability >= fits$epsilon / fits$n - 1e-10) &&
  all(fits$max_probability <= 1) &&
  all(fits$effective_probability_n > 0)
metric_pass <- complete && all(is.finite(fits$difficulty_mse_full)) &&
  all(is.finite(fits$difficulty_mse_true)) &&
  all(is.finite(fits$discrimination_mse_full)) &&
  all(is.finite(fits$pilot_seconds)) && all(fits$pilot_seconds > 0) &&
  all(is.finite(fits$design_seconds)) && all(fits$design_seconds > 0) &&
  all(is.finite(fits$final_seconds)) && all(fits$final_seconds > 0) &&
  all(is.finite(fits$total_seconds)) && all(fits$total_seconds > 0)
gate <- data.frame(
  mode = mode, expected_datasets_per_cell = dataset_reps,
  expected_draws_per_dataset = subsample_reps,
  expected_fits = expected_fits, complete = complete,
  pair_method_pass = pair_method_pass,
  convergence_pass = convergence_pass, boundary_pass = boundary_pass,
  probability_pass = probability_pass, metric_pass = metric_pass,
  overall_pass = complete && pair_method_pass && convergence_pass &&
    boundary_pass && probability_pass && metric_pass,
  stringsAsFactors = FALSE
)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)

cell_label <- c(
  J20_complete = "20 items, complete",
  J40_four_forms = "40 items, four forms"
)
curvature_label <- c(opg = "OPG", hessian = "Observed Hessian")
summary$cell_order <- match(summary$cell, cells)
summary$curvature_order <- match(summary$curvature, curvatures)
summary <- summary[order(summary$cell_order, summary$curvature_order),]
latex <- c(
  "\\begin{tabular}{llcccc}",
  "\\toprule",
  "Cell & Curvature & Valid & Difficulty MSE (MCSE) & Effective $N$ & Total seconds \\\\",
  "\\midrule"
)
for (row_index in seq_len(nrow(summary))) {
  x <- summary[row_index,]
  latex <- c(latex, sprintf(
    "%s & %s & %d/%d & %.6f (%.6f) & %.0f & %.2f \\\\",
    cell_label[[x$cell]], curvature_label[[x$curvature]],
    x$datasets_valid, x$datasets_attempted,
    x$mean_difficulty_mse_full, x$mcse_difficulty_mse_full,
    x$median_effective_probability_n, x$median_total_seconds
  ))
}
latex <- c(latex, "\\bottomrule", "\\end{tabular}")
writeLines(
  latex,
  file.path(
    experiment_dir, "..", "manuscript", "generated",
    paste0("table_curvature_sensitivity_", mode, ".tex")
  )
)

print(summary)
print(paired)
print(gate)
