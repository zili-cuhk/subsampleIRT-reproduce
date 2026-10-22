# Summarize unequal-base-weight fixed-target inference validation.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_unequal_weights")
fits <- read.csv(file.path(output_dir, "fit_results.csv"))
intervals <- read.csv(file.path(output_dir, "interval_results.csv"))

summary <- do.call(rbind, lapply(split(fits, fits$design), function(x) {
  z <- intervals[intervals$design == x$design[1], , drop = FALSE]
  empirical_se <- vapply(split(z$error, z$item), sd, numeric(1L))
  average_se <- vapply(
    split(z$standard_error, z$item),
    function(v) sqrt(mean(v^2)), numeric(1L)
  )
  data.frame(
    design = x$design[1], fits = nrow(x), convergence_rate = mean(x$converged),
    mean_difficulty_mse_full = mean(x$difficulty_mse_full),
    mean_difficulty_mae_full = mean(x$difficulty_mae_full),
    coverage_95 = mean(z$covered),
    mean_item_ese_ase_ratio = mean(empirical_se / average_se),
    median_effective_probability_n = median(x$effective_probability_n),
    mean_elapsed_seconds = mean(x$elapsed_seconds),
    mean_weight_cv = mean(x$weight_cv),
    stringsAsFactors = FALSE
  )
}))
write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
print(summary)
