#!/usr/bin/env Rscript

# Combine the repeated official Feng--Cai benchmark with the already completed
# formal R campaign. Accuracy is always measured relative to each
# implementation's own full-data solution; raw cross-language seconds are not
# treated as an implementation-neutral ranking.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
benchmark_dir <- normalizePath(dirname(script_path), mustWork = TRUE)
project_root <- normalizePath(file.path(benchmark_dir, "..", ".."), mustWork = TRUE)
output_dir <- file.path(benchmark_dir, "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

official_path <- file.path(output_dir, "feng_cai_repeated_results.csv")
r_dataset_path <- file.path(
  project_root, "validation", "output", "2pl_repeated_data_mc", "dataset_results.csv"
)
r_subsample_path <- file.path(
  project_root, "validation", "output", "2pl_repeated_data_mc", "subsample_results.csv"
)
if (!all(file.exists(c(official_path, r_dataset_path, r_subsample_path)))) {
  stop("Required benchmark or completed formal R results are missing.", call. = FALSE)
}

official <- read.csv(official_path, stringsAsFactors = FALSE)
official$valid <- tolower(as.character(official$valid)) == "true"
official$converged <- tolower(as.character(official$converged)) == "true"
official$finite <- tolower(as.character(official$finite)) == "true"
r_full <- read.csv(r_dataset_path, stringsAsFactors = FALSE)
r_sub <- read.csv(r_subsample_path, stringsAsFactors = FALSE)
cells <- c("J20_complete", "J40_four_forms")
repetitions <- 30L

official <- official[
  official$cell %in% cells & official$dataset_rep <= repetitions,
]
r_full <- r_full[r_full$cell %in% cells & r_full$dataset_rep <= repetitions,]
r_sub <- r_sub[r_sub$cell %in% cells & r_sub$dataset_rep <= repetitions,]
r_draw_counts <- aggregate(
  subsample_rep ~ cell + dataset_rep + method,
  data = r_sub,
  FUN = function(x) length(unique(x))
)

# One R record per independent generated dataset and method. The two final
# subsample draws are averaged before Monte Carlo summaries.
r_sub_dataset <- aggregate(
  cbind(difficulty_mse_full, difficulty_mse_true, elapsed_seconds) ~
    cell + dataset_rep + method,
  data = r_sub, FUN = mean, na.rm = TRUE
)
r_sub_status <- aggregate(
  cbind(converged, boundary_count) ~ cell + dataset_rep + method,
  data = r_sub,
  FUN = function(x) mean(x, na.rm = TRUE)
)
r_sub_dataset <- merge(
  r_sub_dataset, r_sub_status,
  by = c("cell", "dataset_rep", "method"), all = TRUE
)
r_sub_dataset$method <- ifelse(
  r_sub_dataset$method == "target_optimal",
  "target_aware_R", "uniform_R"
)
r_sub_dataset$timing_scope <- ifelse(
  r_sub_dataset$method == "target_aware_R",
  "pilot_plus_full_score_probability_plus_final_fit",
  "uniform_final_fit_only"
)
r_sub_dataset$subset_fraction <- ifelse(
  r_sub_dataset$cell == "J20_complete", 2500 / 8000, 5000 / 15000
)
r_sub_dataset$valid <- r_sub_dataset$converged == 1 &
  is.finite(r_sub_dataset$difficulty_mse_full)
r_sub_dataset$difficulty_mse_own_full <- r_sub_dataset$difficulty_mse_full
r_sub_dataset$full_seconds <- r_full$elapsed_seconds[
  match(
    paste(r_sub_dataset$cell, r_sub_dataset$dataset_rep),
    paste(r_full$cell, r_full$dataset_rep)
  )
]
r_sub_dataset$speedup_vs_own_full <-
  r_sub_dataset$full_seconds / r_sub_dataset$elapsed_seconds

r_full_rows <- data.frame(
  cell = r_full$cell,
  dataset_rep = r_full$dataset_rep,
  method = "full_R",
  subset_fraction = 1,
  valid = r_full$converged,
  difficulty_mse_own_full = 0,
  difficulty_mse_true = r_full$difficulty_mse_true,
  elapsed_seconds = r_full$elapsed_seconds,
  full_seconds = r_full$elapsed_seconds,
  speedup_vs_own_full = 1,
  timing_scope = "full_fit",
  stringsAsFactors = FALSE
)

official$method_label <- ifelse(
  official$method == "feng_cai_standard_em",
  "full_EM_Python",
  ifelse(official$subset_fraction == 0.2, "modified_EM_20_Python", "modified_EM_50_Python")
)
official_full_time <- official$wall_seconds[
  match(
    paste(official$cell, official$dataset_rep, "feng_cai_standard_em"),
    paste(official$cell, official$dataset_rep, official$method)
  )
]
official_rows <- data.frame(
  cell = official$cell,
  dataset_rep = official$dataset_rep,
  method = official$method_label,
  subset_fraction = official$subset_fraction,
  valid = official$valid,
  difficulty_mse_own_full = official$difficulty_mse_own_full,
  difficulty_mse_true = official$difficulty_mse_true,
  elapsed_seconds = official$wall_seconds,
  full_seconds = official_full_time,
  speedup_vs_own_full = official_full_time / official$wall_seconds,
  timing_scope = "official_complete_run",
  stringsAsFactors = FALSE
)

r_rows <- rbind(
  r_full_rows,
  r_sub_dataset[, names(r_full_rows)]
)
combined <- rbind(r_rows, official_rows)
write.csv(combined, file.path(output_dir, "paired_implementation_results.csv"), row.names = FALSE)

summarize_group <- function(x) {
  valid <- x[x$valid %in% TRUE,]
  mse <- valid$difficulty_mse_own_full
  data.frame(
    cell = x$cell[1],
    method = x$method[1],
    subset_fraction = x$subset_fraction[1],
    datasets_attempted = nrow(x),
    datasets_valid = nrow(valid),
    convergence_rate = nrow(valid) / nrow(x),
    mean_mse_own_full = if (nrow(valid)) mean(mse) else NA_real_,
    mcse_mse_own_full = if (nrow(valid) > 1L) sd(mse) / sqrt(nrow(valid)) else NA_real_,
    mean_mse_true = if (nrow(valid)) mean(valid$difficulty_mse_true) else NA_real_,
    median_seconds = if (nrow(valid)) median(valid$elapsed_seconds) else NA_real_,
    median_speedup_vs_own_full = if (nrow(valid)) median(valid$speedup_vs_own_full) else NA_real_,
    stringsAsFactors = FALSE
  )
}
summary <- do.call(rbind, lapply(
  split(combined, interaction(combined$cell, combined$method, drop = TRUE)),
  summarize_group
))
rownames(summary) <- NULL
write.csv(summary, file.path(output_dir, "benchmark_summary.csv"), row.names = FALSE)

table_methods <- c(
  "target_aware_R", "uniform_R",
  "modified_EM_20_Python", "modified_EM_50_Python"
)
table_rows <- summary[summary$method %in% table_methods,]
table_rows$cell_order <- match(table_rows$cell, cells)
table_rows$method_order <- match(table_rows$method, table_methods)
table_rows <- table_rows[order(table_rows$cell_order, table_rows$method_order),]
cell_label <- c(
  J20_complete = "20 items, complete",
  J40_four_forms = "40 items, four forms"
)
method_label <- c(
  target_aware_R = "Influence-based IPW (R)",
  uniform_R = "Uniform IPW (R)",
  modified_EM_20_Python = "Modified EM 20\\% (Python)",
  modified_EM_50_Python = "Modified EM 50\\% (Python)"
)
latex_lines <- c(
  "\\begin{tabular}{llcccc}",
  "\\toprule",
  "Cell & Method & Final fraction & Valid & Full-estimate MSE (MCSE) & Speedup \\\\",
  "\\midrule"
)
for (index in seq_len(nrow(table_rows))) {
  x <- table_rows[index,]
  latex_lines <- c(
    latex_lines,
    sprintf(
      "%s & %s & %.1f\\%% & %d/%d & %.7f (%.7f) & %.2f \\\\",
      cell_label[[x$cell]], method_label[[x$method]],
      100 * x$subset_fraction, x$datasets_valid, x$datasets_attempted,
      x$mean_mse_own_full, x$mcse_mse_own_full,
      x$median_speedup_vs_own_full
    )
  )
}
latex_lines <- c(latex_lines, "\\bottomrule", "\\end{tabular}")
writeLines(
  latex_lines,
  file.path(
    benchmark_dir, "..", "manuscript", "generated",
    "table_external_repeated.tex"
  )
)

expected_methods <- c(
  "full_R", "target_aware_R", "uniform_R", "full_EM_Python",
  "modified_EM_20_Python", "modified_EM_50_Python"
)
complete <- all(vapply(cells, function(cell) {
  all(vapply(expected_methods, function(method) {
    nrow(combined[combined$cell == cell & combined$method == method,]) == repetitions
  }, logical(1)))
}, logical(1)))
convergence_pass <- complete && all(summary$convergence_rate >= 0.98)
r_draw_count_pass <-
  nrow(r_draw_counts) == length(cells) * repetitions * 2L &&
  all(r_draw_counts$subsample_rep == 2L)
official_inputs <- official[official$method == "feng_cai_standard_em",]
hash_pass <- nrow(official_inputs) == length(cells) * repetitions &&
  all(nzchar(official_inputs$response_sha256)) &&
  all(nzchar(official_inputs$truth_sha256)) &&
  length(unique(official_inputs$response_sha256)) == nrow(official_inputs) &&
  length(unique(paste(official_inputs$cell, official_inputs$dataset_rep))) ==
    nrow(official_inputs)
valid_rows <- combined[combined$valid %in% TRUE,]
metric_pass <- nrow(valid_rows) == nrow(combined) &&
  all(is.finite(valid_rows$difficulty_mse_own_full)) &&
  all(is.finite(valid_rows$difficulty_mse_true)) &&
  all(is.finite(valid_rows$elapsed_seconds)) &&
  all(is.finite(valid_rows$full_seconds)) &&
  all(is.finite(valid_rows$speedup_vs_own_full)) &&
  all(valid_rows$elapsed_seconds > 0) &&
  all(valid_rows$full_seconds > 0) &&
  all(valid_rows$speedup_vs_own_full > 0)
timing_scope_pass <- all(nzchar(combined$timing_scope)) &&
  all(combined$timing_scope[combined$method == "target_aware_R"] ==
        "pilot_plus_full_score_probability_plus_final_fit") &&
  all(combined$timing_scope[combined$method == "uniform_R"] ==
        "uniform_final_fit_only") &&
  all(combined$timing_scope[grepl("Python$", combined$method)] ==
        "official_complete_run")
gate <- data.frame(
  expected_datasets_per_cell = repetitions,
  expected_r_draws_per_method_dataset = 2L,
  complete = complete,
  convergence_pass = convergence_pass,
  input_hash_pass = hash_pass,
  r_draw_count_pass = r_draw_count_pass,
  metric_pass = metric_pass,
  timing_scope_pass = timing_scope_pass,
  overall_pass = complete && convergence_pass && hash_pass &&
    r_draw_count_pass && metric_pass && timing_scope_pass
)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)

print(summary)
print(gate)
