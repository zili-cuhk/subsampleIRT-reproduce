# Prepare the pooled TIMSS 2023 two-domain (mathematics, science) calibration
# file for one grade.
#   Rscript timss/prepare_timss2023.R <grade: 4|8> <dir with the unzipped R data files>
# Inputs: the student achievement files of the International Database
# (asa<CTY>m8.rdata for grade 4, bsa<CTY>m8.rdata for grade 8) and
# timss/timss2023_item_meta.csv, which was built from the official item
# information and codebook files (timss/make_item_meta.py).
#
# Rules:
#  * digital assessment (ITASSESS = 1), countries only (IDCNTRY < 1000; the
#    benchmarking entities have four-digit codes);
#  * items with scaling status "Yes" and maximum score 1 (two-point items are
#    excluded because the model is for dichotomous items);
#  * scoring: multiple-choice key and correct constructed-response codes -> 1,
#    other substantive codes and omitted/invalid -> 0, not reached and not
#    administered -> NA (not reached is treated as not administered, as in the
#    TIMSS item calibration);
#  * items with >= 1,000 modeled responses and pooled proportion correct in
#    [0.05, 0.95]; students with at least one retained response;
#  * base weights SENWGT (senate weights: equal total weight per country);
#  * multiple-choice items have free guessing parameters.

args <- commandArgs(trailingOnly = TRUE)
grade <- as.integer(args[1])
src <- if (length(args) > 1) args[2] else "data/timss"
stopifnot(grade %in% c(4L, 8L))
gtag <- paste0("G", grade)
prefix <- if (grade == 4L) "asa" else "bsa"
out_dir <- "output/timss"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_lines <- character(0)
note <- function(...) { m <- sprintf(...); cat(m, "\n"); log_lines <<- c(log_lines, m) }

meta <- read.csv("timss/timss2023_item_meta.csv", stringsAsFactors = FALSE)
meta <- meta[meta$grade == gtag & meta$max_points == 1L, ]
note("grade %d: %d scaled one-point items in the metadata (%d MC)", grade, nrow(meta),
     sum(meta$type == "MC"))
codes <- function(s) as.numeric(strsplit(as.character(s), " ")[[1]])

files <- list.files(src, pattern = paste0("^", prefix, "[a-z0-9]{3}m8\\.rdata$"),
                    ignore.case = TRUE, full.names = TRUE, recursive = TRUE)
note("achievement files found: %d", length(files))
if (!length(files)) stop("No ", prefix, "*m8.rdata files under ", src)

keep_vars <- c("CTY", "IDCNTRY", "ITASSESS", "IDBOOK", "IDSTUD", "SENWGT", "TOTWGT")
pieces <- list(); unknown <- setNames(numeric(nrow(meta)), meta$item)
for (f in files) {
  env <- new.env()
  nm <- load(f, envir = env)
  d <- get(nm[1], envir = env)
  rm(env)
  num <- function(x) as.numeric(unclass(x))
  idc <- num(d$IDCNTRY); asm <- num(d$ITASSESS)
  sel <- !is.na(idc) & idc < 1000 & !is.na(asm) & asm == 1
  if (!any(sel)) { note("  %s: skipped (benchmarking or paper)", basename(f)); next }
  d <- d[sel, , drop = FALSE]
  Y <- matrix(NA_integer_, nrow(d), nrow(meta), dimnames = list(NULL, meta$item))
  for (j in seq_len(nrow(meta))) {
    v <- meta$item[j]
    if (!v %in% names(d)) next
    x <- num(d[[v]])
    one <- codes(meta$score1[j]); zero <- c(codes(meta$score0[j]), meta$omit[j])
    y <- rep(NA_integer_, length(x))
    y[x %in% one] <- 1L
    y[x %in% zero] <- 0L
    unknown[j] <- unknown[j] + sum(!is.na(x) & !(x %in% c(one, zero, meta$not_reached[j])))
    Y[, j] <- y
  }
  pieces[[length(pieces) + 1L]] <- list(
    Y = Y, cty = as.character(d$CTY), idcntry = idc[sel], book = num(d$IDBOOK),
    senwgt = num(d$SENWGT), totwgt = num(d$TOTWGT))
  note("  %s: %s, %d digital students", basename(f), as.character(d$CTY[1]), nrow(d))
}
if (any(unknown > 0)) note("WARNING: unexpected codes for %d items (total %d values)",
                           sum(unknown > 0), sum(unknown))

Y <- do.call(rbind, lapply(pieces, `[[`, "Y"))
cty <- unlist(lapply(pieces, `[[`, "cty"))
book <- unlist(lapply(pieces, `[[`, "book"))
w <- unlist(lapply(pieces, `[[`, "senwgt"))
note("pooled digital students: %d in %d countries", nrow(Y), length(unique(cty)))

n_model <- colSums(!is.na(Y))
prop <- colSums(Y, na.rm = TRUE) / pmax(n_model, 1)
keep <- n_model >= 1000 & prop >= 0.05 & prop <= 0.95
audit <- data.frame(meta[, c("item", "subject", "type", "options", "block", "cycle")],
                    n_model = n_model, proportion = prop, selected = keep)
write.csv(audit, file.path(out_dir, sprintf("item_audit_%s.csv", gtag)), row.names = FALSE)
note("selected items: %d (math %d [MC %d], science %d [MC %d]); dropped %d",
     sum(keep), sum(keep & meta$subject == "M"), sum(keep & meta$subject == "M" & meta$type == "MC"),
     sum(keep & meta$subject == "S"), sum(keep & meta$subject == "S" & meta$type == "MC"), sum(!keep))

Y <- Y[, keep, drop = FALSE]; meta <- meta[keep, ]
has <- rowSums(!is.na(Y)) > 0 & is.finite(w) & w > 0 & !is.na(book) & book >= 1
note("students removed (no retained response, invalid weight or booklet): %d", sum(!has))
Y <- Y[has, , drop = FALSE]; cty <- cty[has]; book <- book[has]; w <- w[has]

ord <- order(cty, book)
country <- sort(unique(cty))
dat <- list(
  Y = Y[ord, , drop = FALSE], weight = w[ord],
  group = match(cty[ord], country), country = country,
  block = paste(cty[ord], book[ord]),
  dimension = match(meta$subject, c("M", "S")), dimension_labels = c("mathematics", "science"),
  free_guessing = meta$type == "MC", item = meta$item, item_type = meta$type,
  options = meta$options, grade = grade
)
storage.mode(dat$Y) <- "integer"
nresp <- rowSums(!is.na(dat$Y))
note("analysis persons: %d; countries: %d; items: %d (MC %d); booklets per country: %s",
     nrow(dat$Y), length(country), ncol(dat$Y), sum(dat$free_guessing),
     paste(range(tapply(book, cty, function(b) length(unique(b)))), collapse = "-"))
note("responses per person: median %d, range %d-%d; total responses %d",
     as.integer(median(nresp)), min(nresp), max(nresp), sum(nresp))
note("persons per country: min %d, median %d, max %d",
     min(table(cty)), as.integer(median(table(cty))), max(table(cty)))
note("SENWGT total per country: range %.2f-%.2f",
     min(tapply(dat$weight, dat$group, sum)), max(tapply(dat$weight, dat$group, sum)))
note("domain coverage: math %.3f, science %.3f of persons",
     mean(rowSums(!is.na(dat$Y[, dat$dimension == 1, drop = FALSE])) > 0),
     mean(rowSums(!is.na(dat$Y[, dat$dimension == 2, drop = FALSE])) > 0))
note("countries: %s", paste(country, collapse = " "))
saveRDS(dat, file.path(out_dir, sprintf("timss2023_%s_2domain.rds", gtag)), compress = "xz")
writeLines(log_lines, file.path(out_dir, sprintf("prepare_log_%s.txt", gtag)))
