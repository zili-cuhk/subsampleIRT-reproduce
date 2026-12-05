# Summary of validation/run_centering.R (Online Resource 1, Section 6).
#   Rscript validation/summarize_centering.R
# Prints, and writes to output/validation/centering/summary_*.csv,
#   share = C / Phi, the fraction of the uncentered criterion removed by the
#     centering term, under the baseline and the target's optimal design;
#   the largest coordinatewise ratio of uncentered to centered standard errors;
#   the change, in percentage points, of the predicted reduction of the optimal
#     design relative to the baseline when the centering term is omitted.

dir <- "output/validation/centering"
res <- lapply(list.files(dir, pattern = "^res_.*\\.rds$", full.names = TRUE), readRDS)
rows <- do.call(rbind, lapply(res, function(x) cbind(x$rows, grad_norm = x$grad_penalty_norm,
                                                       score_identity = x$score_identity,
                                                       min_eig = x$min_eig)))
key <- interaction(rows$setting, rows$cell, rows$dataset, rows$multiplier, rows$data_design,
                   rows$target, drop = TRUE)
pred <- do.call(rbind, lapply(split(rows, key), function(d) {
  base <- if (d$setting[1] == "timss") "stratified_uniform" else "uniform"
  b <- d[d$design == base, ]; o <- d[d$design == "optimal", ]
  data.frame(d[1, c("setting", "D", "data_design", "dataset", "multiplier", "target")],
             predicted_centered = 100 * (1 - (o$Phi - o$C) / (b$Phi - b$C)),
             predicted_uncentered = 100 * (1 - o$Phi / b$Phi))
}))
pred$change_pp <- pred$predicted_uncentered - pred$predicted_centered

by_group <- function(d, keys) {
  g <- interaction(d[keys], drop = TRUE)
  do.call(rbind, lapply(split(d, g), function(x) data.frame(
    x[1, keys, drop = FALSE], n = nrow(x),
    share_median = median(x$share), share_max = max(x$share),
    coord_share_max = max(x$coord_share_max), se_ratio_max = max(x$se_ratio_max),
    grad_norm_median = median(x$grad_norm))))
}
sim1 <- by_group(rows[rows$setting == "sim" & rows$multiplier == 1, ], c("target", "design"))
simD <- by_group(rows[rows$setting == "sim" & rows$multiplier == 1, ], c("D", "data_design", "design"))
mult <- by_group(rows[rows$setting == "sim" & rows$cell == 4, ], c("multiplier", "target", "design"))
timss <- rows[rows$setting == "timss", c("data_design", "target", "design", "K", "share",
                                         "coord_share_max", "se_ratio_max")]
predsum <- do.call(rbind, lapply(split(pred, interaction(pred$setting, pred$multiplier, pred$target,
                                                         drop = TRUE)), function(x)
  data.frame(x[1, c("setting", "multiplier", "target")], n = nrow(x),
             predicted_centered_median = median(x$predicted_centered),
             change_pp_max = max(abs(x$change_pp)))))

op <- options(width = 200, digits = 3)
cat("\n== Simulations, penalties as in the article: by target and design ==\n"); print(sim1, row.names = FALSE)
cat("\n== Simulations, penalties as in the article: by cell and design ==\n"); print(simD, row.names = FALSE)
cat("\n== Study A cell 4 (D = 2, booklet): penalty multipliers ==\n"); print(mult, row.names = FALSE)
cat("\n== TIMSS ==\n"); print(timss, row.names = FALSE)
cat("\n== Predicted reduction of the optimal design: centered value and change if centering is omitted ==\n")
print(predsum, row.names = FALSE)
fitinfo <- do.call(rbind, lapply(res, function(x) if (!is.null(x$fit))
  data.frame(x$rows[1, c("cell", "dataset", "multiplier"), drop = FALSE], as.list(x$fit))))
cat("\n== Full-data fits used (simulations): by penalty multiplier ==\n")
print(do.call(rbind, lapply(split(fitinfo, fitinfo$multiplier), function(x) data.frame(
  multiplier = x$multiplier[1], n = nrow(x), all_converged = all(x$converged == 1),
  contacts_max = max(x$contacts), projected_gradient_max = max(x$projected_gradient)))),
  row.names = FALSE)
cat(sprintf("\nFiles: %d; largest |sum_i w_i u_i / W - grad P|: %.2e; smallest Hessian eigenvalue: %.2e\n",
            length(res), max(rows$score_identity), min(rows$min_eig)))
options(op)
write.csv(rows, file.path(dir, "summary_rows.csv"), row.names = FALSE)
write.csv(pred, file.path(dir, "summary_predicted.csv"), row.names = FALSE)
