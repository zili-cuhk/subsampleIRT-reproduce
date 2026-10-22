#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(haven))

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

cognitive_path <- file.path(
  root, "real_data_audit", "pisa2022_cognitive", "CY08MSP_STU_COG.SAV"
)
questionnaire_path <- file.path(
  root, "real_data_audit", "pisa2022_questionnaire", "CY08MSP_STU_QQQ.SAV"
)
audit_path <- file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_item_audit.csv"
)
output_dir <- file.path(root, "real_data_audit", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(cognitive_path, questionnaire_path, audit_path)
if (any(!file.exists(required_files))) {
  stop("Missing required audited PISA source: ",
       paste(required_files[!file.exists(required_files)], collapse = ", "))
}

item_audit <- read.csv(audit_path, stringsAsFactors = FALSE)
candidates <- item_audit$item[
  item_audit$is_binary & item_audit$n_valid >= 1000L
]
if (length(candidates) < 2L) {
  stop("Fewer than two pre-audited binary mathematics items are available.")
}

cognitive <- read_sav(
  cognitive_path,
  col_select = all_of(c("CNT", "CNTSTUID", "BOOKID", candidates)),
  user_na = TRUE
)
cognitive <- cognitive[as.character(cognitive$CNT) == "AUS", , drop = FALSE]
if (nrow(cognitive) != 13437L || anyDuplicated(cognitive$CNTSTUID)) {
  stop("Unexpected Australian cognitive sample size or duplicate CNTSTUID.")
}

raw_response <- as.matrix(cognitive[, candidates, drop = FALSE])
storage.mode(raw_response) <- "double"

recode_primary <- function(x) {
  out <- x
  out[x %in% c(8, 9)] <- 0
  out[x %in% c(6, 7)] <- NA_real_
  out[!is.na(out) & !out %in% c(0, 1)] <- NA_real_
  out
}
recode_all_noncredit_missing <- function(x) {
  out <- x
  out[!is.na(out) & !out %in% c(0, 1)] <- NA_real_
  out
}

primary_all <- recode_primary(raw_response)
administration <- !is.na(primary_all)
model_n <- colSums(administration)
proportion <- colSums(primary_all, na.rm = TRUE) / model_n
eligible <- model_n >= 1000L & proportion >= 0.05 & proportion <= 0.95
if (sum(eligible) < 2L) {
  stop("Fewer than two items remain after fixed sample-size and proportion screens.")
}

# Retain every item passing the fixed binary, sample-size, and proportion
# screens. This avoids outcome-driven truncation of the calibration target.
eligible_names <- candidates[eligible]
eligible_admin <- administration[, eligible, drop = FALSE]
binary_eligible_person <- rowSums(eligible_admin) > 0L
if (!any(binary_eligible_person)) stop("No students have an eligible binary response.")
selected <- eligible_names

Y_primary <- primary_all[, selected, drop = FALSE]
Y_missing_sensitivity <- recode_all_noncredit_missing(raw_response)[, selected, drop = FALSE]
response_count <- rowSums(!is.na(Y_primary))
keep_person <- response_count > 0L
coverage_of_binary_eligible <- mean(keep_person[binary_eligible_person])
if (coverage_of_binary_eligible < 1) {
  stop(
    "The fixed eligible item set covers only ",
    format(coverage_of_binary_eligible, digits = 6),
    " of students with at least one eligible binary item."
  )
}

questionnaire <- read_sav(
  questionnaire_path,
  col_select = all_of(c("CNT", "CNTSTUID", "W_FSTUWT", "SENWT")),
  user_na = TRUE
)
questionnaire <- questionnaire[as.character(questionnaire$CNT) == "AUS", , drop = FALSE]
if (nrow(questionnaire) != 13437L || anyDuplicated(questionnaire$CNTSTUID)) {
  stop("Unexpected Australian questionnaire sample size or duplicate CNTSTUID.")
}
match_index <- match(cognitive$CNTSTUID, questionnaire$CNTSTUID)
if (anyNA(match_index)) stop("Cognitive records did not all match questionnaire weights.")
senate_weight <- as.numeric(questionnaire$SENWT[match_index])
final_student_weight <- as.numeric(questionnaire$W_FSTUWT[match_index])
if (any(!is.finite(senate_weight)) || any(senate_weight <= 0) ||
    any(!is.finite(final_student_weight)) || any(final_student_weight <= 0)) {
  stop("Australian student weights must be positive and complete.")
}

# Within one country SENWT must be a constant rescaling of W_FSTUWT.
weight_ratio_cv <- sd(senate_weight / final_student_weight) /
  mean(senate_weight / final_student_weight)
if (!is.finite(weight_ratio_cv) || weight_ratio_cv > 1e-4) {
  stop("SENWT is not proportional to W_FSTUWT within Australia.")
}

coadmin <- crossprod(!is.na(Y_primary[keep_person, , drop = FALSE]))
adjacency <- coadmin > 0
diag(adjacency) <- FALSE
reached <- 1L
repeat {
  next_reached <- sort(unique(c(reached, which(colSums(adjacency[reached, , drop = FALSE]) > 0))))
  if (identical(next_reached, reached)) break
  reached <- next_reached
}
if (length(reached) != ncol(Y_primary)) {
  stop("Selected item co-administration graph is disconnected.")
}

selected_audit <- data.frame(
  item = candidates,
  preaudited_binary = TRUE,
  n_primary = model_n,
  proportion_primary = proportion,
  eligible_fixed_screen = eligible,
  selected = candidates %in% selected,
  selection_order = match(candidates, selected),
  stringsAsFactors = FALSE
)
selected_audit <- merge(
  item_audit, selected_audit,
  by = "item", all.y = TRUE, sort = FALSE
)
selected_audit <- selected_audit[match(candidates, selected_audit$item), , drop = FALSE]
write.csv(
  selected_audit,
  file.path(output_dir, "pisa2022_aus_item_selection_audit.csv"),
  row.names = FALSE
)

person_count <- as.data.frame(table(response_count), stringsAsFactors = FALSE)
names(person_count) <- c("selected_item_responses", "students")
write.csv(
  person_count,
  file.path(output_dir, "pisa2022_aus_selected_response_counts.csv"),
  row.names = FALSE
)

analysis <- list(
  source = list(
    cognitive = normalizePath(cognitive_path, winslash = "/"),
    questionnaire = normalizePath(questionnaire_path, winslash = "/")
  ),
  country = "Australia",
  coding_primary = "0/1 retained; codes 8 and 9 recoded to 0; codes 6 and 7 plus system missing treated as NA",
  coding_sensitivity = "only 0/1 retained; codes 6-9 plus system missing treated as NA",
  selection_rule = "all pre-audited binary items with >=1000 valid responses, primary modeled n >=1000, and primary proportion in [0.05,0.95]",
  Y_primary = Y_primary[keep_person, , drop = FALSE],
  Y_missing_sensitivity = Y_missing_sensitivity[keep_person, , drop = FALSE],
  CNTSTUID = as.numeric(cognitive$CNTSTUID[keep_person]),
  BOOKID = as.character(cognitive$BOOKID[keep_person]),
  SENWT = senate_weight[keep_person],
  W_FSTUWT = final_student_weight[keep_person],
  selected_items = selected,
  full_australia_n = nrow(cognitive),
  binary_eligible_n = sum(binary_eligible_person),
  analysis_n = sum(keep_person),
  weight_ratio_cv = weight_ratio_cv,
  item_graph_connected = length(reached) == ncol(Y_primary)
)
saveRDS(analysis, file.path(output_dir, "pisa2022_aus_math_analysis.rds"))

summary_lines <- c(
  paste0("full_australia_n=", analysis$full_australia_n),
  paste0("binary_eligible_n=", analysis$binary_eligible_n),
  paste0("analysis_n=", analysis$analysis_n),
  paste0("candidate_binary_items=", length(candidates)),
  paste0("selected_items=", length(selected)),
  paste0("selected_item_names=", paste(selected, collapse = ",")),
  paste0("analysis_fraction_of_full_australia=", mean(keep_person)),
  paste0("coverage_fraction_of_binary_eligible=", coverage_of_binary_eligible),
  paste0("response_count_min=", min(response_count[keep_person])),
  paste0("response_count_median=", median(response_count[keep_person])),
  paste0("response_count_max=", max(response_count[keep_person])),
  paste0("book_count=", length(unique(analysis$BOOKID))),
  paste0("senate_weight_sum=", sum(analysis$SENWT)),
  paste0("weight_ratio_cv=", weight_ratio_cv),
  paste0("item_graph_connected=", analysis$item_graph_connected)
)
writeLines(summary_lines, file.path(output_dir, "pisa2022_preparation_summary.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
