# Summaries of the Study A extension and the path-reuse study.
#   Rscript studies/summarize_new_sims.R            (writes output/summaries/*.csv)
# Missing replicates are skipped; the counts are reported in every table.

source("studies/config.R")
root <- if (identical(Sys.getenv("TEST"), "1")) "output_test" else "output"
sdir <- file.path(root, "summaries")
dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
read_all <- function(pattern) {
  files <- Sys.glob(pattern)
  lapply(files, readRDS)
}
ci_ratio <- function(a, b) {          # ratio of means b/a with a delta-method interval
  n <- length(a); ma <- mean(a); mb <- mean(b); R <- mb / ma
  g <- (b - R * a) / ma               # influence of the ratio
  se <- sd(g) / sqrt(n)
  c(ratio = R, lo = R - qt(0.975, n - 1) * se, hi = R + qt(0.975, n - 1) * se)
}

# ---------------------------------------------------------------- Study A extension
A <- read_all(file.path(root, "studyA_ext", "cell_*", "rep_*.rds"))
if (length(A)) {
  lab <- function(x, df) data.frame(D = x$cell$D, design = as.character(x$cell$design), df,
                                    stringsAsFactors = FALSE)
  loss <- do.call(rbind, lapply(A, function(x) lab(x, x$loss)))
  inf <- do.call(rbind, lapply(A, function(x) lab(x, x$inference)))
  sw <- do.call(rbind, lapply(A, function(x) lab(x, x$sample_weights)))
  dw <- do.call(rbind, lapply(A, function(x) lab(x, x$design_weights)))
  chk <- do.call(rbind, lapply(A, function(x) if (is.null(x$reproduction_check)) NULL else
    lab(x, x$reproduction_check)))

  # Paired reductions relative to uniform sampling, every design and family.
  key <- unique(loss[, c("D", "design", "r", "family")])
  red <- do.call(rbind, lapply(seq_len(nrow(key)), function(k) {
    s <- merge(loss, key[k, ])
    u <- s[s$method == "uniform", c("rep", "mse")]
    do.call(rbind, lapply(setdiff(unique(s$method), "uniform"), function(m) {
      b <- merge(u, s[s$method == m, c("rep", "mse")], by = "rep", suffixes = c("_u", "_m"))
      ps <- paired_summary(b$mse_u, b$mse_m)
      cbind(key[k, ], method = m, datasets = nrow(b), mse_uniform = ps[["mean_a"]],
            mse_method = ps[["mean_b"]], reduction_pct = ps[["reduction_pct"]],
            diff_lo_pct = 100 * ps[["lo"]] / ps[["mean_a"]],
            diff_hi_pct = 100 * ps[["hi"]] / ps[["mean_a"]])
    }))
  }))
  write.csv(red, file.path(sdir, "studyA_ext_reduction.csv"), row.names = FALSE)

  # Own-target design against the target-agnostic designs (ratio of mean losses).
  own <- do.call(rbind, lapply(seq_len(nrow(key)), function(k) {
    s <- merge(loss, key[k, ]); fam <- key$family[k]
    if (!fam %in% unique(s$method)) return(NULL)
    t <- s[s$method == fam, c("rep", "mse")]
    do.call(rbind, lapply(c("aopt", "lopt"), function(m) {
      b <- merge(s[s$method == m, c("rep", "mse")], t, by = "rep", suffixes = c("_ref", "_own"))
      cr <- ci_ratio(b$mse_ref, b$mse_own)
      cbind(key[k, ], comparator = m, datasets = nrow(b),
            own_over_comparator = cr[["ratio"]], lo = cr[["lo"]], hi = cr[["hi"]])
    }))
  }))
  write.csv(own, file.path(sdir, "studyA_ext_own_vs_agnostic.csv"), row.names = FALSE)

  # Coverage, SE calibration and Hessian diagnostics for every design.
  ok <- inf[!inf$failed, ]
  cov <- do.call(rbind, lapply(split(ok, list(ok$D, ok$design, ok$r, ok$method, ok$family),
                                     drop = TRUE), function(s) {
    per_rep <- tapply(s$covered, s$rep, mean)
    data.frame(D = s$D[1], design = s$design[1], r = s$r[1], method = s$method[1],
               family = s$family[1], datasets = length(per_rep),
               coverage = mean(s$covered), mcse = dataset_mcse(per_rep),
               se_over_rmse = sqrt(mean(s$se^2)) / sqrt(mean(s$error^2)),
               min_eig_bread = min(s$min_eig_bread))
  }))
  cov$failed_fits <- 0
  if (any(inf$failed)) {
    fl <- aggregate(failed ~ D + design + r + method, inf[inf$failed, ], length)
    for (i in seq_len(nrow(fl))) cov$failed_fits[cov$D == fl$D[i] & cov$design == fl$design[i] &
                                                   cov$r == fl$r[i] & cov$method == fl$method[i]] <- fl$failed[i]
  }
  write.csv(cov, file.path(sdir, "studyA_ext_coverage.csv"), row.names = FALSE)

  wsum <- merge(aggregate(cbind(deff, max_rel_weight) ~ D + design + method, dw, mean),
                aggregate(cbind(kish_fraction, max_weight_share) ~ D + design + method + r, sw, mean))
  write.csv(wsum, file.path(sdir, "studyA_ext_weights.csv"), row.names = FALSE)
  loss$nonconv <- as.numeric(!loss$converged); loss$contact <- as.numeric(loss$contacts > 0)
  fit_ok <- merge(aggregate(cbind(nonconv, contact) ~ D + design, loss, sum),
                  aggregate(projected_gradient ~ D + design, loss, max))
  write.csv(fit_ok, file.path(sdir, "studyA_ext_fits.csv"), row.names = FALSE)
  if (!is.null(chk)) write.csv(chk, file.path(sdir, "studyA_ext_reproduction_check.csv"), row.names = FALSE)
  cat(sprintf("Study A extension: %d replicate files\n", length(A)))
}

# ---------------------------------------------------------------- path reuse
P <- read_all(file.path(root, "path_reuse", "cell_*_rep_*.rds"))
if (length(P)) {
  loss <- do.call(rbind, lapply(P, function(x) data.frame(D = x$cell$D, x$loss)))
  eff <- do.call(rbind, lapply(P, function(x) data.frame(D = x$cell$D, x$efficiency)))
  # dataset-level means over draws, then paired comparisons over datasets
  dm <- aggregate(mse ~ D + rep + label + method + family, loss, mean)
  key <- unique(dm[, c("D", "label", "family")])
  pr <- do.call(rbind, lapply(seq_len(nrow(key)), function(k) {
    s <- merge(dm, key[k, ])
    w <- reshape(s[, c("rep", "method", "mse")], idvar = "rep", timevar = "method",
                 direction = "wide")
    a <- ci_ratio(w$mse.redesign, w$mse.reuse); b <- ci_ratio(w$mse.uniform, w$mse.reuse)
    cbind(key[k, ], datasets = nrow(w), mse_reuse = mean(w$mse.reuse),
          mse_redesign = mean(w$mse.redesign), mse_uniform = mean(w$mse.uniform),
          reuse_over_redesign = a[["ratio"]], rr_lo = a[["lo"]], rr_hi = a[["hi"]],
          reuse_over_uniform = b[["ratio"]], ru_lo = b[["lo"]], ru_hi = b[["hi"]])
  }))
  write.csv(pr, file.path(sdir, "path_reuse_loss.csv"), row.names = FALSE)
  es <- aggregate(cbind(eff_reuse, eff_redesign, eff_uniform) ~ D + label, eff,
                  function(x) c(mean = mean(x), max = max(x)))
  es <- do.call(data.frame, es)
  write.csv(es, file.path(sdir, "path_reuse_efficiency.csv"), row.names = FALSE)
  loss$nonconv <- as.numeric(!loss$converged); loss$contact <- as.numeric(loss$contacts > 0)
  fits <- merge(aggregate(cbind(nonconv, contact) ~ D, loss, sum),
                aggregate(projected_gradient ~ D, loss, max))
  write.csv(fits, file.path(sdir, "path_reuse_fits.csv"), row.names = FALSE)
  cat(sprintf("Path reuse: %d dataset files\n", length(P)))
}
