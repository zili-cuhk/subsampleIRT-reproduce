# Summarize the repeated-data Monte Carlo checkpoint using the generated
# dataset as the independent Monte Carlo unit.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_repeated_data_mc")
dataset_path <- file.path(output_dir, "dataset_results.csv")
subsample_path <- file.path(output_dir, "subsample_results.csv")
item_path <- file.path(output_dir, "item_results.csv")
if (!all(file.exists(c(dataset_path, subsample_path, item_path)))) {
  stop("Repeated-data checkpoints are incomplete or absent.", call. = FALSE)
}

datasets <- read.csv(dataset_path, stringsAsFactors = FALSE)
subsamples <- read.csv(subsample_path, stringsAsFactors = FALSE)
items <- read.csv(item_path, stringsAsFactors = FALSE)

mc_summary <- function(value) {
  value <- value[is.finite(value)]
  c(mean = mean(value), mcse = sd(value) / sqrt(length(value)), n = length(value))
}

dataset_summary <- do.call(rbind, lapply(split(datasets, datasets$cell), function(x) {
  dm <- mc_summary(x$difficulty_mse_true)
  am <- mc_summary(x$discrimination_mse_true)
  data.frame(
    cell = x$cell[1], datasets_completed = nrow(x),
    convergence_rate = mean(x$converged),
    boundary_rate = mean(x$boundary_count > 0, na.rm = TRUE),
    difficulty_mse_true = dm["mean"], difficulty_mse_true_mcse = dm["mcse"],
    discrimination_mse_true = am["mean"],
    discrimination_mse_true_mcse = am["mcse"],
    median_elapsed_seconds = median(x$elapsed_seconds),
    stringsAsFactors = FALSE
  )
}))
rownames(dataset_summary) <- NULL

# Average within-dataset subsampling replications before calculating MCSE.
dataset_method <- aggregate(
  cbind(difficulty_mse_full, difficulty_mse_true,
        discrimination_mse_full, discrimination_mse_true,
        elapsed_seconds, boundary_count) ~ cell + dataset_rep + method,
  data = subsamples, FUN = mean, na.rm = TRUE
)
method_summary <- do.call(rbind, lapply(
  split(dataset_method, interaction(dataset_method$cell, dataset_method$method,
                                    drop = TRUE)),
  function(x) {
    df <- mc_summary(x$difficulty_mse_full)
    dt <- mc_summary(x$difficulty_mse_true)
    af <- mc_summary(x$discrimination_mse_full)
    at <- mc_summary(x$discrimination_mse_true)
    raw <- subsamples[subsamples$cell == x$cell[1] &
                        subsamples$method == x$method[1], ]
    data.frame(
      cell = x$cell[1], method = x$method[1],
      datasets_completed = nrow(x), fits_completed = nrow(raw),
      convergence_rate = mean(raw$converged),
      boundary_rate = mean(raw$boundary_count > 0, na.rm = TRUE),
      difficulty_mse_full = df["mean"], difficulty_mse_full_mcse = df["mcse"],
      difficulty_mse_true = dt["mean"], difficulty_mse_true_mcse = dt["mcse"],
      discrimination_mse_full = af["mean"],
      discrimination_mse_full_mcse = af["mcse"],
      discrimination_mse_true = at["mean"],
      discrimination_mse_true_mcse = at["mcse"],
      median_elapsed_seconds = median(raw$elapsed_seconds),
      median_effective_probability_n = median(raw$effective_probability_n, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
))
rownames(method_summary) <- NULL

paired <- merge(
  dataset_method[dataset_method$method == "uniform",
                 c("cell", "dataset_rep", "difficulty_mse_full",
                   "difficulty_mse_true")],
  dataset_method[dataset_method$method == "target_optimal",
                 c("cell", "dataset_rep", "difficulty_mse_full",
                   "difficulty_mse_true")],
  by = c("cell", "dataset_rep"), suffixes = c("_uniform", "_optimal")
)
paired_summary <- do.call(rbind, lapply(split(paired, paired$cell), function(x) {
  difference_full <- x$difficulty_mse_full_uniform - x$difficulty_mse_full_optimal
  difference_true <- x$difficulty_mse_true_uniform - x$difficulty_mse_true_optimal
  se_full <- sd(difference_full) / sqrt(length(difference_full))
  se_true <- sd(difference_true) / sqrt(length(difference_true))
  critical <- if (length(difference_full) > 1L) {
    qt(0.975, length(difference_full) - 1L)
  } else NA_real_
  data.frame(
    cell = x$cell[1], paired_datasets = nrow(x),
    mean_difference_full = mean(difference_full),
    mcse_difference_full = se_full,
    ci_low_full = mean(difference_full) - critical * se_full,
    ci_high_full = mean(difference_full) + critical * se_full,
    optimal_win_rate_full = mean(difference_full > 0),
    reduction_percent_full = 100 * mean(difference_full) /
      mean(x$difficulty_mse_full_uniform),
    mean_difference_true = mean(difference_true),
    mcse_difference_true = se_true,
    ci_low_true = mean(difference_true) - critical * se_true,
    ci_high_true = mean(difference_true) + critical * se_true,
    optimal_win_rate_true = mean(difference_true > 0),
    stringsAsFactors = FALSE
  )
}))
rownames(paired_summary) <- NULL

# Itemwise bias uses one mean estimate per independently generated dataset.
dataset_item <- aggregate(
  cbind(difficulty_estimate, discrimination_estimate) ~
    cell + dataset_rep + method + item + difficulty_true + discrimination_true,
  data = items, FUN = mean
)
item_summary <- do.call(rbind, lapply(
  split(dataset_item, interaction(dataset_item$cell, dataset_item$method,
                                  dataset_item$item, drop = TRUE)),
  function(x) data.frame(
    cell = x$cell[1], method = x$method[1], item = x$item[1],
    datasets = nrow(x), difficulty_true = x$difficulty_true[1],
    difficulty_bias = mean(x$difficulty_estimate - x$difficulty_true),
    difficulty_bias_mcse = sd(x$difficulty_estimate - x$difficulty_true) /
      sqrt(nrow(x)),
    discrimination_true = x$discrimination_true[1],
    discrimination_bias = mean(x$discrimination_estimate - x$discrimination_true),
    discrimination_bias_mcse = sd(x$discrimination_estimate -
                                      x$discrimination_true) / sqrt(nrow(x)),
    stringsAsFactors = FALSE
  )
))
rownames(item_summary) <- NULL

write.csv(dataset_summary, file.path(output_dir, "dataset_summary.csv"), row.names = FALSE)
write.csv(method_summary, file.path(output_dir, "method_summary.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)
write.csv(item_summary, file.path(output_dir, "item_bias_summary.csv"), row.names = FALSE)

print(dataset_summary)
print(method_summary)
print(paired_summary)

complete <- all(dataset_summary$datasets_completed == 200L) &&
  all(method_summary$datasets_completed == 200L) &&
  all(method_summary$fits_completed == 400L)
if (complete) {
  convergence_pass <- all(dataset_summary$convergence_rate >= 0.98) &&
    all(method_summary$convergence_rate >= 0.98)
  loss_pass <- all(paired_summary$mean_difference_full > 0)
  interval_pass <- sum(paired_summary$ci_low_full > 0) >= 2L
  gate <- data.frame(
    complete = TRUE, convergence_pass = convergence_pass,
    loss_pass = loss_pass, interval_pass = interval_pass,
    overall_pass = convergence_pass && loss_pass && interval_pass
  )
} else {
  gate <- data.frame(
    complete = FALSE, convergence_pass = NA, loss_pass = NA,
    interval_pass = NA, overall_pass = NA
  )
}
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(gate)
