# Summaries of the December 2026 computations:
#   variance-estimation timing (studies/run_variance_timing.R),
#   TIMSS variance timing (timss/run_timss_variance_timing.R),
#   joint-scale sensitivity (studies/run_joint_scales.R),
#   averaged Study B reference (studies/run_studyB_reference_extra.R).
#   Rscript studies/summarize_round3.R          (writes output/summaries/*.csv)
# Missing pieces are skipped; counts are printed.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
root <- if (identical(Sys.getenv("TEST"), "1")) "output_test" else "output"
sdir <- file.path(root, "summaries")
dir.create(sdir, recursive = TRUE, showWarnings = FALSE)
z <- qnorm(0.975)
q3 <- function(x) c(median = median(x), q1 = unname(quantile(x, 0.25)), q3 = unname(quantile(x, 0.75)))

# ------------------------------------------------------------ variance timing
ratio_summary <- function(x) c(coordinates = length(x), min = min(x),
                               q05 = unname(quantile(x, 0.05)), median = median(x),
                               q95 = unname(quantile(x, 0.95)), max = max(x),
                               within_20pct = mean(x >= 1 / 1.2 & x <= 1.2))
vf <- Sys.glob(file.path(root, "variance_timing2", "cell_*_rep_*.rds"))
if (length(vf)) {
  X <- lapply(vf, readRDS)
  base <- do.call(rbind, lapply(X, function(x) data.frame(
    D = x$D, N = x$N, rep = x$rep, p = x$p, fixed_fit = x$fixed_fit_seconds,
    var_full = x$variance_full_seconds, converged = x$converged)))
  subs <- do.call(rbind, lapply(X, function(x) do.call(rbind, lapply(x$sub, function(u)
    data.frame(D = x$D, N = x$N, rep = x$rep, r_h = u$r_h, hessian = u$hessian_seconds,
               scores = u$scores_seconds, min_eig = u$min_eig)))))
  subs$var_sub <- subs$hessian + subs$scores
  ratios <- do.call(rbind, lapply(X, function(x) do.call(rbind, lapply(x$sub, function(u)
    do.call(rbind, lapply(names(u$se_ratio), function(f)
      data.frame(D = x$D, rep = x$rep, r_h = u$r_h, family = f, ratio = u$se_ratio[[f]])))))))
  write.csv(base, file.path(sdir, "variance_timing_base.csv"), row.names = FALSE)
  write.csv(subs, file.path(sdir, "variance_timing_sub.csv"), row.names = FALSE)
  times <- merge(aggregate(cbind(fixed_fit, var_full) ~ D, base, median),
                 aggregate(cbind(hessian, scores, var_sub) ~ D + r_h, subs, median), by = "D")
  write.csv(times, file.path(sdir, "variance_timing_times.csv"), row.names = FALSE)
  print(times)
  rs <- do.call(rbind, lapply(split(ratios, list(ratios$D, ratios$r_h, ratios$family), drop = TRUE),
    function(d) data.frame(D = d$D[1], r_h = d$r_h[1], family = d$family[1], t(ratio_summary(d$ratio)))))
  rs <- rs[order(rs$D, rs$r_h, rs$family), ]
  write.csv(rs, file.path(sdir, "variance_timing_se_ratio.csv"), row.names = FALSE)
  print(rs, digits = 3, row.names = FALSE)
  # Speedups with variance estimation for every Study C dataset (per-D median times)
  cf <- Sys.glob(file.path(root, "studyC", "cell_*", "rep_*.rds"))
  if (length(cf)) {
    S <- do.call(rbind, lapply(cf, function(f) readRDS(f)$summary))
    S$fixed <- S$pilot_seconds + S$score_seconds + S$probability_seconds + S$ipw_fixed_seconds
    vfull <- aggregate(var_full ~ D, base, median)
    vsub <- aggregate(var_sub ~ D + r_h, subs, median)
    sp <- do.call(rbind, lapply(split(S, list(S$D, S$N), drop = TRUE), function(d) {
      out <- data.frame(D = d$D[1], N = d$N[1], datasets = nrow(d),
                        sp_fixed = median(d$full_warm_seconds / d$fixed),
                        sp_var_full = median(d$full_warm_seconds /
                                               (d$fixed + vfull$var_full[vfull$D == d$D[1]])))
      for (rh in sort(unique(vsub$r_h))) {
        v <- vsub$var_sub[vsub$D == d$D[1] & vsub$r_h == rh]
        out[[paste0("sp_var_", rh)]] <- if (length(v)) median(d$full_warm_seconds / (d$fixed + v)) else NA
      }
      out
    }))
    write.csv(sp, file.path(sdir, "variance_timing_speedups.csv"), row.names = FALSE)
    print(sp, digits = 3, row.names = FALSE)
  }
  cat(sprintf("variance timing: %d files\n", length(vf)))
}

# ------------------------------------------------------------ TIMSS variance timing
tf <- Sys.glob(file.path(root, "timss", "*", "variance_timing2_*.rds"))
if (length(tf)) {
  for (f in tf) {
    x <- readRDS(f)
    cat(sprintf("%s: N = %d, p = %d, r = %d\n", f, x$N, x$p, x$r))
    tt <- data.frame(step = c("pilot", "score pass", "probabilities", "final fit",
                              "Hessian on all draws + scores", "full-data Hessian"),
                     seconds = c(x$pilot_seconds, x$score_seconds, x$probability_seconds,
                                 x$final_fit_seconds, x$variance_all_seconds,
                                 x$full_data_hessian_seconds))
    print(tt, row.names = FALSE)
    su <- do.call(rbind, lapply(x$sub, function(u) data.frame(r_h = u$r_h,
      hessian = u$hessian_seconds, scores = u$scores_seconds, min_eig = u$min_eig)))
    print(su, row.names = FALSE)
    tr <- do.call(rbind, lapply(x$sub, function(u) do.call(rbind, lapply(names(u$se_ratio),
      function(fm) data.frame(r_h = u$r_h, family = fm, t(ratio_summary(u$se_ratio[[fm]])))))))
    print(tr, digits = 3, row.names = FALSE)
    write.csv(tt, file.path(sdir, sprintf("timss_variance_times_G%d.csv", x$grade)), row.names = FALSE)
    write.csv(su, file.path(sdir, sprintf("timss_variance_sub_G%d.csv", x$grade)), row.names = FALSE)
    write.csv(tr, file.path(sdir, sprintf("timss_variance_se_ratio_G%d.csv", x$grade)), row.names = FALSE)
  }
}

# ------------------------------------------------------------ joint scales
jf <- Sys.glob(file.path(root, "joint_scales", "cell_*", "rep_*.rds"))
if (length(jf)) {
  J <- do.call(rbind, lapply(jf, function(f) {
    x <- readRDS(f)
    data.frame(D = x$cell$D, layout = as.character(x$cell$design), x$rows,
               stringsAsFactors = FALSE)
  }))
  agg <- do.call(rbind, lapply(split(J, list(J$D, J$layout, J$design, J$family), drop = TRUE),
    function(d) data.frame(D = d$D[1], layout = d$layout[1], design = d$design[1],
                           family = d$family[1], datasets = nrow(d),
                           mean_pct = 100 * mean(d$predicted_reduction),
                           mcse_pct = 100 * sd(d$predicted_reduction) / sqrt(nrow(d)))))
  agg <- agg[order(agg$D, agg$layout, agg$design, agg$family), ]
  write.csv(agg, file.path(sdir, "joint_scales.csv"), row.names = FALSE)
  w <- reshape(agg[, c("D", "layout", "design", "family", "mean_pct")],
               idvar = c("D", "layout", "design"), timevar = "family", direction = "wide")
  print(w, digits = 3)
  cat(sprintf("joint scales: %d files\n", length(jf)))
}

# ------------------------------------------------------------ Study B averaged reference
for (D in 1:2) {
  extra <- Sys.glob(file.path(root, "studyB", sprintf("reference_D%d_k*.rds", D)))
  base_file <- file.path(root, "studyB", sprintf("reference_D%d.rds", D))
  if (!length(extra) || !file.exists(base_file)) next
  refs <- c(list(readRDS(base_file)), lapply(extra, readRDS))
  items <- study_items(D)
  spec <- mirt_spec(items$dim, items$free, D = D)
  tau <- list(); tau_avg <- list(); tau_old <- list(); sd_between <- list()
  for (tg in c("difficulty", "guessing")) {
    M <- sapply(refs, function(rf) target_value(rf$eta, spec, tg))
    tau_old[[tg]] <- M[, 1]; tau_avg[[tg]] <- rowMeans(M)
    sd_between[[tg]] <- apply(M, 1, sd)
  }
  diag_ref <- data.frame(D = D, k = c(1, sapply(refs[-1], `[[`, "k")),
                         converged = sapply(refs, function(rf) isTRUE(rf$converged)),
                         projected_gradient = sapply(refs, function(rf) rf$projected_gradient),
                         seconds = sapply(refs, function(rf) rf$seconds))
  print(diag_ref)
  sdb <- data.frame(D = D, target = c("difficulty", "guessing"), references = length(refs),
                    sd_between_median = sapply(sd_between, median),
                    sd_between_max = sapply(sd_between, max),
                    old_minus_avg_max = sapply(c("difficulty", "guessing"), function(tg)
                      max(abs(tau_old[[tg]] - tau_avg[[tg]]))))
  write.csv(sdb, file.path(sdir, sprintf("studyB_reference_sd_D%d.csv", D)), row.names = FALSE)
  print(sdb)
  cells <- expand.grid(eps = c(0.04, 0.02), N = c(1e5, 1e6), D = 1:2)
  out <- list()
  for (cell in which(cells$D == D)) {
    bf <- Sys.glob(file.path(root, "studyB", sprintf("cell_%d", cell), "rep_*.rds"))
    if (!length(bf)) next
    B <- do.call(rbind, lapply(bf, function(f) readRDS(f)$rows))
    B$target <- as.character(B$target); B$method <- as.character(B$method)
    B$est <- B$error_pop + mapply(function(tg, j) tau_old[[tg]][j], B$target, B$item)
    B$err_new <- B$est - mapply(function(tg, j) tau_avg[[tg]][j], B$target, B$item)
    B$within_new <- abs(B$err_new) <= z * B$epsilon
    B$covered_new <- abs(B$err_new) <= z * B$se_total
    for (key in split(B, list(B$target, B$method), drop = TRUE)) {
      sim_old <- tapply(key$within_tolerance, key$rep, all)
      sim_new <- tapply(key$within_new, key$rep, all)
      out[[length(out) + 1L]] <- data.frame(
        D = D, N = cells$N[cell], eps_b = cells$eps[cell], target = key$target[1],
        method = key$method[1], datasets = length(unique(key$rep)),
        attainment_old = mean(key$within_tolerance), attainment_new = mean(key$within_new),
        simultaneous_old = mean(sim_old), simultaneous_new = mean(sim_new),
        coverage_old = mean(key$covered_total), coverage_new = mean(key$covered_new))
    }
  }
  if (length(out)) {
    res <- do.call(rbind, out)
    write.csv(res, file.path(sdir, sprintf("studyB_reference_avg_D%d.csv", D)), row.names = FALSE)
    print(res, digits = 3)
  }
}
cat("summaries written to", sdir, "\n")
