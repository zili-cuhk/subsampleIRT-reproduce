#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
old_dir <- file.path(
  root, "validation", "output", "reference_v4_2pl_inference_formal_200"
)
new_dir <- file.path(
  root, "validation", "output", "2pl_inference_formal_200_v5_fixed_ht"
)
old <- read.csv(file.path(old_dir, "interval_results.csv"), stringsAsFactors = FALSE)
new <- read.csv(file.path(new_dir, "interval_results.csv"), stringsAsFactors = FALSE)
key <- c("dataset_rep", "design", "item")
paired <- merge(
  old, new, by = key, suffixes = c("_v4", "_v5"), all = TRUE
)
if (nrow(paired) != 8000L || anyNA(paired[key]) ||
    anyNA(paired$estimate_v4) || anyNA(paired$estimate_v5)) {
  stop("The v4/v5 interval pairing is incomplete.")
}

estimate_difference <- paired$estimate_v5 - paired$estimate_v4
se_ratio <- paired$standard_error_v5 / paired$standard_error_v4
summary <- data.frame(
  paired_intervals = nrow(paired),
  max_abs_full_target_difference = max(abs(
    paired$full_target_v5 - paired$full_target_v4
  )),
  mean_abs_estimate_difference = mean(abs(estimate_difference)),
  max_abs_estimate_difference = max(abs(estimate_difference)),
  mean_v5_to_v4_se_ratio = mean(se_ratio),
  min_v5_to_v4_se_ratio = min(se_ratio),
  max_v5_to_v4_se_ratio = max(se_ratio),
  point_equivalence_pass = max(abs(estimate_difference)) <= 1e-3,
  stringsAsFactors = FALSE
)
write.csv(
  summary, file.path(new_dir, "v5_v4_comparison_summary.csv"),
  row.names = FALSE
)
print(summary)
if (summary$max_abs_full_target_difference > 1e-12 ||
    !summary$point_equivalence_pass) {
  stop("The v5 point estimates are not numerically equivalent to v4.")
}
cat("V5_V4_2PL_INFERENCE_COMPARISON_OK\n")
