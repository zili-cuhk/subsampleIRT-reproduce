# Summaries for Studies A-C. The independently generated dataset is the Monte
# Carlo unit throughout; items within a dataset are not treated as independent.
#   Rscript studies/summarize_studies.R A|B|C|timing
source("studies/config.R")
which <- commandArgs(trailingOnly = TRUE)[1]
read_all <- function(dir) {
  files <- list.files(dir, "^rep_.*\\.rds$", recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}
dir.create("output/summaries", recursive = TRUE, showWarnings = FALSE)

if (which == "A") {
  res <- read_all("output/studyA")
  loss <- do.call(rbind, lapply(res, function(x) cbind(x$cell, x$loss)))
  key <- c("D", "design", "r", "family")
  ref_method <- function(design) if (design == "booklet") "stratified_uniform" else "uniform"
  out <- do.call(rbind, lapply(split(loss, loss[key], drop = TRUE), function(d) {
    base <- d[d$method == ref_method(d$design[1]), c("rep", "mse")]
    do.call(rbind, lapply(split(d, d$method), function(m) {
      mm <- merge(m[, c("rep", "mse")], base, by = "rep", suffixes = c("", "_ref"))
      ps <- paired_summary(mm$mse_ref, mm$mse)
      data.frame(d[1, key], method = m$method[1], datasets = nrow(mm),
                 mean_mse = mean(m$mse), mcse = dataset_mcse(m$mse),
                 reduction_vs_reference_pct = ps[["reduction_pct"]],
                 diff_lo = ps[["lo"]], diff_hi = ps[["hi"]],
                 contact_fits = sum(m$contacts > 0), nonconverged = sum(!m$converged),
                 max_projected_gradient = max(m$projected_gradient))
    }))
  }))
  write.csv(out, "output/summaries/studyA_loss.csv", row.names = FALSE)
  inf <- do.call(rbind, lapply(res, function(x) cbind(x$cell, x$inference)))
  cov <- aggregate(covered ~ D + design + r + method + family + rep, inf, mean)
  covs <- do.call(rbind, lapply(split(cov, cov[c("D", "design", "r", "method", "family")], drop = TRUE),
    function(d) data.frame(d[1, c("D", "design", "r", "method", "family")],
                           coverage = mean(d$covered), mcse = dataset_mcse(d$covered))))
  rat <- aggregate(cbind(se2 = se^2, err2 = error^2) ~ D + design + r + method + family, inf, mean)
  rat$se_over_rmse <- sqrt(rat$se2 / rat$err2)
  write.csv(merge(covs, rat), "output/summaries/studyA_inference.csv", row.names = FALSE)
  plan <- do.call(rbind, lapply(res, function(x) cbind(x$cell, x$planning)))
  plan$predicted_saving_vs_uniform <- 1 - plan$trace_optimal / plan$trace_uniform
  write.csv(aggregate(predicted_saving_vs_uniform ~ D + design + target, plan, mean),
            "output/summaries/studyA_predicted_savings.csv", row.names = FALSE)
}

if (which == "B") {
  res <- read_all("output/studyB")
  rows <- do.call(rbind, lapply(res, function(x) cbind(x$cell, x$rows)))
  per_rep <- aggregate(cbind(within_tolerance, covered_total) ~ D + N + eps + target + method + rep + r_hat,
                       rows, mean)
  worst <- aggregate(within_tolerance ~ D + N + eps + target + method + rep, rows, min)
  out <- do.call(rbind, lapply(split(per_rep, per_rep[c("D", "N", "eps", "target", "method")], drop = TRUE),
    function(d) data.frame(d[1, c("D", "N", "eps", "target", "method")], datasets = nrow(d),
                           median_r_hat = median(d$r_hat), mean_r_hat = mean(d$r_hat),
                           tolerance_attained = mean(d$within_tolerance),
                           tolerance_mcse = dataset_mcse(d$within_tolerance),
                           total_coverage = mean(d$covered_total),
                           total_coverage_mcse = dataset_mcse(d$covered_total))))
  write.csv(out, "output/summaries/studyB.csv", row.names = FALSE)
}

if (which == "C") {
  res <- read_all("output/studyC")
  s <- do.call(rbind, lapply(res, `[[`, "summary"))
  s$point_sub_seconds <- s$pilot_seconds + s$score_seconds + s$probability_seconds + s$ipw_fixed_seconds
  s$speedup_cold <- s$full_cold_seconds / s$point_sub_seconds
  s$speedup_warm <- s$full_warm_seconds / s$point_sub_seconds
  s$full_passes <- s$full_warm_evals
  write.csv(aggregate(cbind(full_cold_seconds, full_warm_seconds, point_sub_seconds, speedup_cold,
                            speedup_warm, full_passes, r_hat, mse_b_ipw_fixed, mse_b_unif_fixed,
                            mse_b_two_stage) ~ D + N, s, median),
            "output/summaries/studyC_timing.csv", row.names = FALSE)
  p <- do.call(rbind, lapply(res, function(x) cbind(x$cell, x$path)))
  agg <- aggregate(cbind(full_seconds, sub_seconds, difficulty_mse) ~ D + N + label, p, median)
  write.csv(agg, "output/summaries/studyC_path.csv", row.names = FALSE)
  sel <- do.call(rbind, lapply(split(p, list(p$D, p$N, p$rep), drop = TRUE), function(d)
    data.frame(D = d$D[1], N = d$N[1], rep = d$rep[1],
               agree = d$label[which.min(d$heldout_full)] == d$label[which.min(d$heldout_sub)],
               full_path_seconds = sum(d$full_seconds), sub_path_seconds = sum(d$sub_seconds))))
  write.csv(aggregate(cbind(agree, full_path_seconds, sub_path_seconds) ~ D + N, sel, mean),
            "output/summaries/studyC_selection.csv", row.names = FALSE)
}

if (which == "timing") {
  files <- list.files("output/timing_pilot", "\\.csv$", full.names = TRUE)
  tp <- do.call(rbind, lapply(files, read.csv))
  write.csv(tp, "output/summaries/timing_pilot.csv", row.names = FALSE)
  print(tp[, c("D", "nodes", "N", "seconds_per_evaluation", "seconds_per_unit",
               "full_fit_seconds", "full_fit_evaluations")])
}
