#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
generated_dir <- file.path(root, "manuscript", "generated")
figure_dir <- file.path(root, "manuscript", "figures")
dir.create(generated_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

fmt <- function(x, digits = 4L) formatC(x, format = "f", digits = digits)
escape_tex <- function(x) gsub("_", "\\_", x, fixed = TRUE)
cell_label <- c(
  J20_complete = "20 items, complete",
  J20_four_forms = "20 items, four forms",
  J40_four_forms = "40 items, four forms"
)
method_label <- c(target_optimal = "Difficulty-optimal", uniform = "Uniform")

method_summary <- read.csv(file.path(
  root, "validation", "output", "2pl_repeated_data_mc", "method_summary.csv"
))
method_summary <- method_summary[order(
  match(method_summary$cell, names(cell_label)),
  match(method_summary$method, c("target_optimal", "uniform"))
), ]
main_rows <- vapply(seq_len(nrow(method_summary)), function(i) {
  x <- method_summary[i, ]
  paste0(
    cell_label[x$cell], " & ", method_label[x$method], " & ",
    fmt(x$difficulty_mse_full, 4), " & ", fmt(x$difficulty_mse_true, 4), " & ",
    fmt(x$discrimination_mse_full, 4), " & ",
    fmt(100 * x$convergence_rate, 1), " & ", fmt(x$median_elapsed_seconds, 2), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{llrrrrr}",
  "\\toprule",
  "Scenario & Design & $\\mathrm{MSE}_b^{\\mathrm{full}}$ & $\\mathrm{MSE}_b^{\\mathrm{true}}$ & $\\mathrm{MSE}_{a}^{\\mathrm{full}}$ & Conv. (\\%) & Time (s) \\\\",
  "\\midrule", main_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_main_simulation.tex"))

paired <- read.csv(file.path(
  root, "validation", "output", "2pl_repeated_data_mc", "paired_summary.csv"
))
paired <- paired[match(names(cell_label), paired$cell), ]
paired_rows <- vapply(seq_len(nrow(paired)), function(i) {
  x <- paired[i, ]
  paste0(
    cell_label[x$cell], " & ", fmt(100 * x$mean_difference_full, 3), " & [",
    fmt(100 * x$ci_low_full, 3), ", ", fmt(100 * x$ci_high_full, 3), "] & ",
    fmt(100 * x$reduction_percent_full / 100, 1), " & ",
    fmt(x$optimal_win_rate_full, 2), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{lrrrr}", "\\toprule",
  "Scenario & $100(\\mathrm{MSE}_U-\\mathrm{MSE}_D)$ & 95\\% CI & Reduction (\\%) & Lower-MSE proportion \\\\",
  "\\midrule", paired_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_paired_simulation.tex"))

target_scale_method <- read.csv(file.path(
  root, "validation", "output", "2pl_target_scale_comparison", "method_summary.csv"
))
target_scale_paired <- read.csv(file.path(
  root, "validation", "output", "2pl_target_scale_comparison", "paired_summary.csv"
))
target_scale_paired <- target_scale_paired[
  match(names(cell_label), target_scale_paired$cell),
]
target_scale_rows <- vapply(seq_len(nrow(target_scale_paired)), function(i) {
  x <- target_scale_paired[i, ]
  mse_difficulty <- target_scale_method$difficulty_mse_full[
    target_scale_method$cell == x$cell &
      target_scale_method$method == "difficulty_constrained"
  ]
  mse_native <- target_scale_method$difficulty_mse_full[
    target_scale_method$cell == x$cell &
      target_scale_method$method == "native_constrained"
  ]
  paste0(
    cell_label[x$cell], " & ", fmt(mse_difficulty, 4), " & ",
    fmt(mse_native, 4), " & ", fmt(x$mean_native_minus_difficulty, 4),
    " & [", fmt(x$ci_low, 4), ", ", fmt(x$ci_high, 4), "] & ",
    fmt(x$reduction_percent, 1), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{lrrrrr}", "\\toprule",
  "Scenario & Difficulty-based MSE & Original-parameter MSE & Difference & 95\\% CI & Reduction (\\%) \\\\",
  "\\midrule", target_scale_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_target_scale.tex"))

sensitivity <- read.csv(file.path(
  root, "validation", "output", "2pl_sensitivity", "paired_summary.csv"
))
sensitivity <- sensitivity[order(sensitivity$factor, sensitivity$setting), ]
sensitivity_rows <- vapply(seq_len(nrow(sensitivity)), function(i) {
  x <- sensitivity[i, ]
  paste0(
    escape_tex(x$setting), " & ", escape_tex(x$factor), " & ", escape_tex(x$level), " & ",
    fmt(x$uniform_difficulty_mse_full, 4), " & ",
    fmt(x$optimal_difficulty_mse_full, 4), " & ",
    fmt(x$reduction_percent_full, 1), " & ", fmt(x$optimal_win_rate_full, 2), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{lllrrrr}", "\\toprule",
  "Setting & Factor & Level & Uniform MSE & Difficulty-optimal MSE & Reduction (\\%) & Lower-MSE proportion \\\\",
  "\\midrule", sensitivity_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_sensitivity.tex"))

scaling <- read.csv(file.path(
  root, "validation", "output", "2pl_scaling_point_evidence_v5",
  "point_scaling_summary.csv"
))
scaling_rows <- vapply(seq_len(nrow(scaling)), function(i) {
  x <- scaling[i, ]
  paste0(
    format(x$n, big.mark = ",", scientific = FALSE), " & ",
    fmt(x$median_full_seconds, 3), " & ",
    fmt(x$median_pilot_seconds, 3), " & ",
    fmt(x$median_score_opg_seconds, 3), " & ",
    fmt(x$median_probability_seconds, 3), " & ",
    fmt(x$median_final_seconds, 3), " & ",
    fmt(x$median_point_total_seconds, 3), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{rrrrrrr}", "\\toprule",
  "$N$ & Full fit & Pilot & Score/OPG & Probability & Final fit & Point total \\\\ ",
  "\\midrule", scaling_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_scaling.tex"))

inference_fit <- read.csv(file.path(
  root, "validation", "output", "2pl_inference_formal_200_v5_fixed_ht",
  "fit_summary.csv"
))
inference_cov <- read.csv(file.path(
  root, "validation", "output", "2pl_inference_formal_200_v5_fixed_ht",
  "coverage_summary.csv"
))
inference_fit <- inference_fit[match(
  c("difficulty_constrained", "uniform"), inference_fit$design
), ]
inference_cov <- inference_cov[match(inference_fit$design, inference_cov$design), ]
inference_label <- c(
  difficulty_constrained = "Difficulty-optimal", uniform = "Uniform"
)
inference_rows <- vapply(seq_len(nrow(inference_fit)), function(i) {
  x <- inference_fit[i, ]
  z <- inference_cov[i, ]
  paste0(
    inference_label[x$design], " & ", x$datasets, " & ",
    fmt(x$difficulty_mse_full, 4), " & ",
    fmt(x$difficulty_mse_full_mcse, 4), " & ",
    fmt(z$pooled_coverage, 3), " & ",
    fmt(z$mean_empirical_se, 4), " & ",
    fmt(z$mean_estimated_se, 4), " & ",
    fmt(z$empirical_to_estimated_se, 3), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{lrrrrrrr}", "\\toprule",
  "Design & Datasets & MSE & MCSE & Coverage & Empirical SE & Estimated SE & SE ratio \\\\ ",
  "\\midrule", inference_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_inference_200.tex"))

joint_fit <- read.csv(file.path(
  root, "validation", "output", "2pl_joint_inference", "fit_summary.csv"
))
joint_cov <- read.csv(file.path(
  root, "validation", "output", "2pl_joint_inference", "coverage_summary.csv"
))
joint_difficulty_cov <- joint_cov[joint_cov$component == "difficulty", ]
joint_fit$coverage_b <- joint_difficulty_cov$coverage[
  match(joint_fit$design, joint_difficulty_cov$design)
]
joint_rows <- vapply(seq_len(nrow(joint_fit)), function(i) {
  x <- joint_fit[i, ]
  paste0(
    escape_tex(x$design), " & ", escape_tex(x$target), " & ",
    fmt(x$difficulty_mse_full, 4), " & ",
    fmt(x$log_discrimination_mse_full, 4), " & ",
    fmt(x$joint_loss_full, 4), " & ", fmt(x$coverage_b, 3), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{llrrrr}", "\\toprule",
  "Design & Target & Difficulty MSE & Log-slope MSE & Joint loss & Difficulty coverage \\\\",
  "\\midrule", joint_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_joint_inference.tex"))

application <- read.csv(file.path(
  root, "real_data_audit", "output", "application_target_scale_30", "method_summary.csv"
))
application <- application[match(
  c("difficulty_constrained", "native_constrained", "uniform"), application$method
), ]
application_label <- c(
  difficulty_constrained = "Difficulty-based",
  native_constrained = "Original-parameter", uniform = "Uniform"
)
application_rows <- vapply(seq_len(nrow(application)), function(i) {
  x <- application[i, ]
  paste0(
    application_label[x$method], " & ", x$repetitions, " & ",
    fmt(x$mean_difficulty_mse_full, 4), " & ",
    fmt(x$mcse_difficulty_mse_full, 4), " & ",
    fmt(x$mean_difficulty_mae_full, 4), " & ",
    fmt(x$median_final_seconds, 1), " & ",
    fmt(x$median_probability_seconds, 1), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{lrrrrrr}", "\\toprule",
  "Design & Reps. & Mean MSE & MCSE & Mean MAE & Final time & Probability time \\\\",
  "\\midrule", application_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_application.tex"))

external <- read.csv(file.path(
  root, "baseline_external", "output", "feng_cai_frozen_comparison.csv"
))
external_rows <- vapply(seq_len(nrow(external)), function(i) {
  x <- external[i, ]
  method <- if (x$method == "feng_cai_standard_em") "Standard EM" else "Modified EM"
  paste0(
    cell_label[x$cell], " & ", method, " & ", fmt(100 * x$subset_fraction, 0), " & ",
    fmt(x$reported_seconds, 2), " & ", fmt(x$difficulty_mse_true, 5), " & ",
    fmt(x$difficulty_mse_standard, 5), " \\\\"
  )
}, character(1L))
writeLines(c(
  "\\begin{tabular}{llrrrr}", "\\toprule",
  "Scenario & Official implementation & Subset (\\%) & Time (s) & MSE vs truth & MSE vs full EM \\\\",
  "\\midrule", external_rows, "\\bottomrule", "\\end{tabular}"
), file.path(generated_dir, "table_external_baseline.tex"))

# Figure 1: Monte Carlo target loss by design.
pdf(file.path(figure_dir, "main_simulation_mse.pdf"), width = 7.0, height = 4.2, family = "serif")
par(mar = c(5.2, 5.0, 1.0, 0.8), las = 1)
cells <- names(cell_label)
target_mse <- method_summary$difficulty_mse_full[
  match(paste(cells, "target_optimal"), paste(method_summary$cell, method_summary$method))
]
uniform_mse <- method_summary$difficulty_mse_full[
  match(paste(cells, "uniform"), paste(method_summary$cell, method_summary$method))
]
bar <- barplot(
  rbind(target_mse, uniform_mse), beside = TRUE,
  col = c("#2B6CB0", "#A0AEC0"), border = NA,
  names.arg = c("20 complete", "20 four forms", "40 four forms"),
  ylab = "Difficulty MSE relative to full MML", ylim = c(0, max(uniform_mse) * 1.22),
  cex.names = 0.92
)
legend("topright", c("Difficulty-optimal", "Uniform"), fill = c("#2B6CB0", "#A0AEC0"), bty = "n")
box(bty = "l")
dev.off()

# Figure 2: sensitivity reductions.
pdf(file.path(figure_dir, "sensitivity_reduction.pdf"), width = 7.2, height = 5.2, family = "serif")
par(mar = c(5.0, 10.5, 1.0, 0.8), las = 1)
ord <- order(sensitivity$reduction_percent_full)
labels <- paste0(sensitivity$factor[ord], ": ", sensitivity$level[ord])
bp <- barplot(
  sensitivity$reduction_percent_full[ord], horiz = TRUE,
  names.arg = labels, col = "#2B6CB0", border = NA,
  xlab = "Reduction in difficulty MSE relative to uniform (%)",
  xlim = c(0, max(sensitivity$reduction_percent_full) * 1.12), cex.names = 0.82
)
abline(v = 0, col = "#4A5568")
box(bty = "l")
dev.off()

# Figure 3: PISA full versus mean subsample estimates over 30 paired repetitions.
item_results <- read.csv(file.path(
  root, "real_data_audit", "output", "application_target_scale_30", "item_results.csv"
))
mean_sub <- aggregate(
  cbind(difficulty_estimate, difficulty_full) ~ item + method,
  item_results, mean
)
plot_methods <- c("difficulty_constrained", "native_constrained", "uniform")
plot_titles <- c("Difficulty-based", "Original-parameter", "Uniform")
plot_colours <- c("#2B6CB0", "#805AD5", "#718096")
limits <- range(c(mean_sub$difficulty_full, mean_sub$difficulty_estimate))
pdf(file.path(figure_dir, "pisa_full_vs_subsample.pdf"), width = 9.6, height = 3.3, family = "serif")
par(mfrow = c(1, 3), mar = c(4.4, 4.5, 1.8, 0.7), pty = "s")
for (i in seq_along(plot_methods)) {
  x <- mean_sub[mean_sub$method == plot_methods[i], ]
  plot(
    x$difficulty_full, x$difficulty_estimate,
    pch = 19, cex = 0.55,
    col = grDevices::adjustcolor(plot_colours[i], 0.65),
    xlab = "Full weighted MML difficulty", ylab = "Mean subsample difficulty",
    xlim = limits, ylim = limits, main = plot_titles[i]
  )
  abline(0, 1, lwd = 1.2, lty = 2)
}
dev.off()

cat("MANUSCRIPT_ASSETS_OK\n")
