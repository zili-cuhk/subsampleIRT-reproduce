# Study C comparator: full-data fits with the mirt package (Chalmers, 2012),
# using mirt's own defaults (EM with its default quadrature and convergence
# settings; MHRM additionally for D = 3), on exactly the data of run_studyC.R
# (same seeds and hold-out split). The penalty enters as priors (below).
#   Rscript studies/run_studyC_mirt.R <cell 1..9> <rep> <EM|MHRM>
#
# The fixed mean-scale penalty corresponds to priors whose strength grows with
# n: lambda_a/(2 sigma_a^2) zeta^2 per person becomes a log-normal prior on the
# slope with sdlog = sigma_a / sqrt(n lambda_a) (up to an O(1) Jacobian term),
# and the Beta(alpha, beta) guessing penalty becomes a Beta prior with shape
# parameters 1 + n lambda_c (alpha - 1) and 1 + n lambda_c (beta - 1).
# After the mirt fit, the estimate is mapped to our parameterization and our
# full-data penalized fit is restarted from it, which measures how far mirt's
# solution is from the Gauss-Hermite estimand used in the paper.

suppressPackageStartupMessages(library(mirt))
source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
cell <- as.integer(args[1]); rep <- as.integer(args[2]); method <- args[3]
cells <- expand.grid(N = c(1e5, 5e5, 1e6), D = 1:3)
D <- cells$D[cell]; N <- as.integer(cells$N[cell])
items <- study_items(D)
R <- study_correlation(D)
pen <- study_penalty(0.005)
quad <- gh_normal_product(study_nodes(D), D)
spec <- mirt_spec(items$dim, items$free, D = D)
out_dir <- sprintf("output/studyC_mirt/cell_%d", cell)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file <- file.path(out_dir, sprintf("rep_%03d_%s.rds", rep, method))
if (file.exists(file)) quit(save = "no")
ncores <- as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "4"))
if (ncores > 1L) mirtCluster(ncores)

model_syntax <- function(n) {
  J <- nrow(items)
  lines <- vapply(seq_len(D), function(k) {
    sprintf("F%d = %s", k, paste(which(items$dim == k), collapse = ","))
  }, character(1L))
  if (D > 1L) {
    lines <- c(lines, sprintf("COV = %s", paste(sprintf("F%d", seq_len(D)), collapse = "*")))
  }
  sdlog <- pen$log_discrimination_sd / sqrt(n * pen$log_discrimination_strength)
  a1 <- 1 + n * pen$guessing_strength * (pen$guessing_alpha - 1)
  b1 <- 1 + n * pen$guessing_strength * (pen$guessing_beta - 1)
  pri <- vapply(seq_len(J), function(j) {
    sprintf("(%d, a%d, lnorm, 0, %.8g)", j, items$dim[j], sdlog)
  }, character(1L))
  free <- which(items$free)
  pri <- c(pri, sprintf("(%d, g, expbeta, %.8g, %.8g)", free, a1, b1))
  paste(c(lines, paste("PRIOR =", paste(pri, collapse = ", "))), collapse = "\n")
}

# mirt estimate -> eta of the paper's parameterization
mirt_to_eta <- function(fit) {
  cf <- coef(fit, simplify = TRUE)
  it <- cf$items
  a <- rowSums(it[, paste0("a", seq_len(D)), drop = FALSE])
  d <- it[, "d"]
  g <- if ("g" %in% colnames(it)) it[, "g"] else rep(0, nrow(it))
  Rm <- if (D > 1L) cov2cor(cf$cov) else matrix(1, 1, 1)
  eta <- true_eta(data.frame(difficulty = -d / a, discrimination = a, guessing = g), Rm, spec)
  list(eta = eta, R = Rm)
}

set.seed(study_seed("C", cell, rep, "data"))
sim <- simulate_mirt(N, items, R, study_booklets(D))
hold <- sample.int(N, round(0.05 * N))
Y <- sim$Y[-hold, , drop = FALSE]
rm(sim); gc()
resp <- prepare_responses(Y)
model <- mirt.model(model_syntax(nrow(Y)))
itemtype <- ifelse(items$free, "3PL", "2PL")

t0 <- proc.time()[["elapsed"]]
fit <- mirt(as.data.frame(Y), model, itemtype = itemtype, method = method,
            verbose = FALSE, SE = FALSE)
mirt_seconds <- proc.time()[["elapsed"]] - t0
conv <- mirt_to_eta(fit)
eta_m <- pmin(pmax(conv$eta, mirt_bounds(spec)$lower), mirt_bounds(spec)$upper)

# our full-data penalized fit restarted from mirt's estimate
obj_at_mirt <- evaluate_mirt(eta_m, resp, rep(1, resp$n), resp$n, spec, quad, pen)$objective
ours <- do.call(fit_mirt, c(list(resp, spec, quad, pen, start = eta_m), fit_controls))
diff_of <- function(fam) {
  v <- abs(target_value(eta_m, spec, fam) - target_value(ours$eta, spec, fam))
  if (length(v)) max(v) else NA_real_
}
saveRDS(list(cell = cells[cell, ], rep = rep, method = method,
             mirt_seconds = mirt_seconds,
             mirt_iterations = extract.mirt(fit, "iterations"),
             mirt_converged = extract.mirt(fit, "converged"),
             mirt_logLik = extract.mirt(fit, "logLik"),
             quadpts = tryCatch(fit@Options$quadpts, error = function(e) NA),
             objective_at_mirt = obj_at_mirt, objective_ours = ours$objective,
             refit_seconds = ours$elapsed, refit_evaluations = ours$evaluations,
             maxdiff = sapply(c("difficulty", "discrimination", "guessing", "correlation"), diff_of),
             eta_mirt = eta_m, eta_ours = ours$eta,
             mirt_version = as.character(packageVersion("mirt"))), file)
cat(sprintf("cell %d rep %d %s: mirt %.1f s, %d iterations\n", cell, rep, method,
            mirt_seconds, extract.mirt(fit, "iterations")))
