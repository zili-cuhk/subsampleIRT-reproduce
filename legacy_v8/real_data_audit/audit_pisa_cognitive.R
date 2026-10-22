#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(haven)
})

input_path <- file.path("real_data_audit", "pisa2022_cognitive", "CY08MSP_STU_COG.SAV")
output_dir <- file.path("real_data_audit", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_path)) {
  stop("Missing official PISA cognitive SAV: ", input_path)
}

metadata <- read_sav(input_path, n_max = 0, user_na = TRUE)
all_names <- names(metadata)
math_score_names <- grep("^CM[[:alnum:]]+Q[[:digit:]]+S$", all_names, value = TRUE)

if (!all(c("CNT", "CNTSTUID", "NatCen", "BOOKID") %in% all_names)) {
  stop("Required identifiers are absent from the cognitive response file.")
}
if (length(math_score_names) == 0L) {
  stop("No scored mathematics variables matching ^CM[[:alnum:]]+Q[[:digit:]]+S$ were found.")
}

selected_names <- c("CNT", "CNTSTUID", "NatCen", "BOOKID", math_score_names)
raw <- read_sav(input_path, col_select = all_of(selected_names), user_na = TRUE)
aus <- raw[as.character(raw$CNT) == "AUS", , drop = FALSE]
if (nrow(aus) == 0L) {
  stop("No Australian records were found.")
}

tag_name <- function(x) {
  if (!is_tagged_na(x)) return(NA_character_)
  as.character(na_tag(x))
}

summarize_item <- function(item_name) {
  x <- aus[[item_name]]
  x_num <- as.numeric(x)
  tagged <- is_tagged_na(x)
  ordinary_na <- is.na(x_num) & !tagged
  valid <- !is.na(x_num) & x_num %in% 0:5
  values <- sort(unique(x_num[valid]))
  tags <- if (any(tagged)) sort(unique(vapply(x[tagged], tag_name, character(1)))) else character(0)
  data.frame(
    item = item_name,
    n_aus = length(x),
    n_valid = sum(valid),
    valid_rate = mean(valid),
    n_system_missing = sum(ordinary_na),
    n_tagged_missing = sum(tagged),
    n_not_reached_6 = sum(x_num == 6, na.rm = TRUE),
    n_not_administered_7 = sum(x_num == 7, na.rm = TRUE),
    n_invalid_8 = sum(x_num == 8, na.rm = TRUE),
    n_omitted_9 = sum(x_num == 9, na.rm = TRUE),
    valid_values = paste(values, collapse = "|"),
    missing_tags = paste(tags, collapse = "|"),
    is_binary = length(values) == 2L && identical(values, c(0, 1)),
    stringsAsFactors = FALSE
  )
}

item_summary <- do.call(rbind, lapply(math_score_names, summarize_item))
write.csv(item_summary, file.path(output_dir, "pisa2022_aus_math_item_audit.csv"), row.names = FALSE)

book_counts <- as.data.frame(table(as.character(aus$BOOKID), useNA = "ifany"), stringsAsFactors = FALSE)
names(book_counts) <- c("BOOKID", "n")
book_counts <- book_counts[order(-book_counts$n, book_counts$BOOKID), , drop = FALSE]
write.csv(book_counts, file.path(output_dir, "pisa2022_aus_book_counts.csv"), row.names = FALSE)

country_counts <- as.data.frame(table(as.character(raw$CNT), useNA = "ifany"), stringsAsFactors = FALSE)
names(country_counts) <- c("CNT", "n")
country_counts <- country_counts[order(-country_counts$n, country_counts$CNT), , drop = FALSE]
write.csv(country_counts, file.path(output_dir, "pisa2022_cognitive_country_counts.csv"), row.names = FALSE)

summary_lines <- c(
  paste0("source=", normalizePath(input_path, winslash = "/")),
  paste0("n_global=", nrow(raw)),
  paste0("n_australia=", nrow(aus)),
  paste0("n_columns_source=", length(all_names)),
  paste0("n_math_scored=", length(math_score_names)),
  paste0("n_binary_math_australia=", sum(item_summary$is_binary)),
  paste0("n_books_australia=", nrow(book_counts)),
  paste0("min_binary_valid=", min(item_summary$n_valid[item_summary$is_binary])),
  paste0("median_binary_valid=", median(item_summary$n_valid[item_summary$is_binary])),
  paste0("max_binary_valid=", max(item_summary$n_valid[item_summary$is_binary]))
)
writeLines(summary_lines, file.path(output_dir, "pisa2022_cognitive_audit_summary.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
