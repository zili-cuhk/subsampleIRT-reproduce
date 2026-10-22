# One line per mirt fit of Study C (run_studyC_mirt.R), in the format read by
# analysis/make_mirt_assets.py:
#   Rscript studies/summarize_studyC_mirt.R > results/mirt/studyC_mirt_rows.txt
files <- Sys.glob("output/studyC_mirt/cell_*/rep_*.rds")
for (f in files) {
  x <- readRDS(f)
  cell <- as.integer(sub(".*cell_(\\d+).*", "\\1", f))
  md <- x$maxdiff
  r <- if (is.na(md[["correlation"]])) "NA" else sprintf("%.4f", md[["correlation"]])
  qp <- if (is.null(x$quadpts) || is.na(x$quadpts)) "NaN" else as.character(x$quadpts)
  cat(sprintf("cell_%d %s N=%d D=%d  mirt %.1fs it=%d conv=%s qp=%s | obj mirt %.8f ours %.8f | maxdiff b %.4f a %.4f c %.4f r %s | refit %d\n",
              cell, x$method, as.integer(x$cell$N), as.integer(x$cell$D), x$mirt_seconds,
              as.integer(x$mirt_iterations), x$mirt_converged, qp, x$objective_at_mirt,
              x$objective_ours, md[["difficulty"]], md[["discrimination"]], md[["guessing"]], r,
              as.integer(x$refit_evaluations)))
}
