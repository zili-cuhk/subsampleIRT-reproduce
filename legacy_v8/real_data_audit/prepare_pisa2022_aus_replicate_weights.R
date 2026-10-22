#!/usr/bin/env Rscript

# Extract the 80 supplied PISA student replicate weights for the already
# audited Australian analysis cohort. The existing analysis RDS is read-only.

suppressPackageStartupMessages(library(haven))

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "real_data_audit", "output", "pisa_brr_80")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

questionnaire_path <- file.path(
  root, "real_data_audit", "pisa2022_questionnaire", "CY08MSP_STU_QQQ.SAV"
)
analysis_path <- file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
)
if (!file.exists(questionnaire_path) || !file.exists(analysis_path)) {
  stop("Missing PISA questionnaire or audited analysis object.", call. = FALSE)
}
analysis <- readRDS(analysis_path)
replicate_names <- paste0("W_FSTURWT", seq_len(80L))
requested <- c("CNT", "CNTSTUID", "W_FSTUWT", "SENWT", replicate_names)
questionnaire <- read_sav(
  questionnaire_path, col_select = all_of(requested), user_na = TRUE
)
questionnaire <- questionnaire[
  as.character(questionnaire$CNT) == "AUS", , drop = FALSE
]
if (nrow(questionnaire) != analysis$full_australia_n ||
    anyDuplicated(questionnaire$CNTSTUID)) {
  stop("Unexpected Australian replicate-weight source records.", call. = FALSE)
}
match_index <- match(analysis$CNTSTUID, questionnaire$CNTSTUID)
if (anyNA(match_index)) {
  stop("Analysis records do not all match the replicate-weight file.",
       call. = FALSE)
}
final_weight <- as.numeric(questionnaire$W_FSTUWT[match_index])
senate_weight <- as.numeric(questionnaire$SENWT[match_index])
replicate_weights <- as.matrix(
  questionnaire[match_index, replicate_names, drop = FALSE]
)
storage.mode(replicate_weights) <- "double"
if (!identical(dim(replicate_weights), c(analysis$analysis_n, 80L)) ||
    any(!is.finite(replicate_weights)) || any(replicate_weights <= 0)) {
  stop("Replicate weights must form a positive finite N by 80 matrix.",
       call. = FALSE)
}
if (max(abs(final_weight - analysis$W_FSTUWT)) > 1e-10 ||
    max(abs(senate_weight - analysis$SENWT)) > 1e-10) {
  stop("Final weights no longer match the frozen analysis object.",
       call. = FALSE)
}

# Use the same within-country scale as SENWT. A common multiplier leaves the
# weighted MML point estimate unchanged and preserves each supplied replicate's
# relative weights.
scale_factor <- sum(analysis$SENWT) / sum(analysis$W_FSTUWT)
replicate_senate_weights <- replicate_weights * scale_factor
column_sum_ratio <- colSums(replicate_senate_weights) / sum(analysis$SENWT)
if (any(!is.finite(column_sum_ratio)) ||
    any(column_sum_ratio < 0.90) || any(column_sum_ratio > 1.10)) {
  stop("Replicate-weight totals differ unexpectedly from the final-weight total.",
       call. = FALSE)
}

derived <- list(
  source_questionnaire = normalizePath(questionnaire_path, winslash = "/"),
  country = analysis$country,
  CNTSTUID = analysis$CNTSTUID,
  replicate_weight_names = replicate_names,
  final_weight_name = "W_FSTUWT",
  analysis_weight_name = "SENWT",
  scale_factor_to_senate = scale_factor,
  fay_brr_coefficient = 0.05,
  replicate_weights = replicate_senate_weights,
  column_sum_ratio = column_sum_ratio
)
saveRDS(
  derived,
  file.path(output_dir, "pisa2022_aus_replicate_weights_internal.rds")
)

summary <- data.frame(
  country = analysis$country,
  analysis_n = analysis$analysis_n,
  replicate_count = ncol(replicate_senate_weights),
  fay_brr_coefficient = 0.05,
  scale_factor_to_senate = scale_factor,
  minimum_replicate_weight = min(replicate_senate_weights),
  maximum_replicate_weight = max(replicate_senate_weights),
  minimum_total_ratio = min(column_sum_ratio),
  maximum_total_ratio = max(column_sum_ratio),
  complete_positive = all(is.finite(replicate_senate_weights)) &&
    all(replicate_senate_weights > 0),
  stringsAsFactors = FALSE
)
write.csv(
  summary, file.path(output_dir, "replicate_weight_audit_summary.csv"),
  row.names = FALSE
)
print(summary)
cat("PISA_REPLICATE_WEIGHT_PREPARATION_OK\n")
