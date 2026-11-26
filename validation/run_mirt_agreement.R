# Agreement between our penalized criterion and mirt's penalized log
# likelihood, on the first Study C dataset with N = 10^5 (cell 1: D = 1,
# cell 4: D = 2).
#   Rscript validation/run_mirt_agreement.R <cell 1|4>
# The priors are mapped exactly: Beta(1 + n lc (alpha - 1), 1 + n lc (beta - 1))
# for guessing (mirt "expbeta", density evaluated at c) and log-normal slopes
# with sdlog = sigma_a / sqrt(n la) and meanlog = +sdlog^2, which cancels the
# Jacobian term log a of the log-normal density, so that
#   n * (our criterion) = -(mirt log likelihood + log prior) + constant
# up to the integration rule.
# (1) Fixed parameters: both criteria at our estimate and at three
#     perturbations of it, with fine integration on both sides; differences
#     from the estimate are compared, and directional derivatives at the
#     estimate along three random directions (central differences).
# (2) Common accuracy: mirt EM with fine rectangular quadrature and TOL = 1e-8
#     against our fit with a fine Gauss-Hermite rule; differences on the
#     target scale.

suppressPackageStartupMessages(library(mirt))
source("R/mirt_subsampling_core.R")
source("studies/config.R")
cell <- as.integer(commandArgs(trailingOnly = TRUE)[1])
D <- c(`1` = 1L, `4` = 2L)[[as.character(cell)]]
N <- 100000L; ds <- 1L
out_dir <- "output/validation/mirt_agreement"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file <- file.path(out_dir, sprintf("cell_%d.rds", cell))
if (file.exists(file)) quit(save = "no")
ncores <- as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "4"))
if (ncores > 1L) mirtCluster(ncores)
items <- study_items(D); R <- study_correlation(D)
spec <- mirt_spec(items$dim, items$free, D = D)
pen <- study_penalty(0.005)

set.seed(study_seed("C", cell, ds, "data"))
sim <- simulate_mirt(N, items, R, study_booklets(D))
hold <- sample.int(N, round(0.05 * N))
Y <- sim$Y[-hold, , drop = FALSE]; rm(sim); gc()
resp <- prepare_responses(Y); n <- resp$n; J <- ncol(Y)
colnames(Y) <- paste0("i", seq_len(J)); df <- as.data.frame(Y)

sdlog <- pen$log_discrimination_sd / sqrt(n * pen$log_discrimination_strength)
a1 <- 1 + n * pen$guessing_strength * (pen$guessing_alpha - 1)
b1 <- 1 + n * pen$guessing_strength * (pen$guessing_beta - 1)
lines <- vapply(seq_len(D), function(k) sprintf("F%d = %s", k, paste(which(items$dim == k), collapse = ",")), "")
if (D > 1L) lines <- c(lines, "COV = F1*F2")
pri <- c(sprintf("(%d, a%d, lnorm, %.10g, %.10g)", seq_len(J), items$dim, sdlog^2, sdlog),
         sprintf("(%d, g, expbeta, %.10g, %.10g)", which(items$free), a1, b1))
model <- mirt.model(paste(c(lines, paste("PRIOR =", paste(pri, collapse = ", "))), collapse = "\n"))
itemtype <- ifelse(items$free, "3PL", "2PL")
vals0 <- mirt(df, model, itemtype = itemtype, pars = "values")
if (D > 1L) vals0$est[vals0$name == "COV_21"] <- TRUE

fill <- function(vals, eta) {
  par <- parse_eta(eta, spec)
  for (j in seq_len(J)) {
    r <- vals$item == colnames(df)[j]
    vals$value[r & vals$name == paste0("a", items$dim[j])] <- par$alpha[j]
    vals$value[r & vals$name == "d"] <- par$d[j]
    if (items$free[j]) vals$value[r & vals$name == "g"] <- par$guessing[j]
  }
  if (D > 1L) vals$value[vals$name == "COV_21"] <- par$correlation[2, 1]
  vals
}
mirt_crit <- function(eta, quadpts) {
  f <- tryCatch(mirt(df, model, itemtype = itemtype, pars = fill(vals0, eta), quadpts = quadpts,
                     TOL = NaN, SE = FALSE, verbose = FALSE), error = function(e) e)
  if (inherits(f, "error")) return(c(logLik = NA, logPrior = NA))
  lp <- tryCatch(extract.mirt(f, "logPrior"), error = function(e) NA_real_)
  c(logLik = extract.mirt(f, "logLik"), logPrior = lp)
}
fine_q <- c(61L, 31L)[D]; fine_m <- c(101L, 41L)[D]
qfine <- gh_normal_product(fine_q, D)
q11 <- gh_normal_product(11L, D)

ours11 <- do.call(fit_mirt, c(list(resp, spec, q11, pen), fit_controls))
eta1 <- ours11$eta
F <- function(eta, q) evaluate_mirt(eta, resp, rep(1, n), n, spec, q, pen)$objective
Fll <- function(eta, q) F(eta, q) - penalty_value(eta, spec, pen)$objective
idx <- c(spec$idx_d, spec$idx_zeta)
set.seed(1L)
pert <- lapply(1:3, function(k) { e <- eta1; e[idx] <- e[idx] + rnorm(length(idx), 0, 0.05); e })
m1 <- mirt_crit(eta1, fine_m); f1 <- F(eta1, qfine); l1 <- Fll(eta1, qfine)
fixed <- do.call(rbind, lapply(seq_along(pert), function(k) {
  e <- pert[[k]]; m <- mirt_crit(e, fine_m)
  data.frame(vector = k,
             ours_diff = n * (F(e, qfine) - f1),
             mirt_diff = -((m[["logLik"]] + m[["logPrior"]]) - (m1[["logLik"]] + m1[["logPrior"]])),
             ours_loglik_diff = -n * (Fll(e, qfine) - l1),
             mirt_loglik_diff = m[["logLik"]] - m1[["logLik"]])
}))
h <- 1e-4
set.seed(2L)
dirs <- lapply(1:3, function(k) { u <- rnorm(spec$p); u / sqrt(sum(u^2)) })
deriv <- do.call(rbind, lapply(seq_along(dirs), function(k) {
  u <- dirs[[k]]; mp <- mirt_crit(eta1 + h * u, fine_m); mm <- mirt_crit(eta1 - h * u, fine_m)
  data.frame(direction = k,
             ours = n * (F(eta1 + h * u, qfine) - F(eta1 - h * u, qfine)) / (2 * h),
             mirt = -((mp[["logLik"]] + mp[["logPrior"]]) - (mm[["logLik"]] + mm[["logPrior"]])) / (2 * h))
}))

# common numerical accuracy
t0 <- proc.time()[["elapsed"]]
mf <- mirt(df, model, itemtype = itemtype, pars = vals0, quadpts = fine_m, TOL = 1e-8,
           technical = list(NCYCLES = 20000), SE = FALSE, verbose = FALSE)
mirt_secs <- proc.time()[["elapsed"]] - t0
cf <- coef(mf, simplify = TRUE); it <- cf$items
a <- rowSums(it[, paste0("a", seq_len(D)), drop = FALSE]); d <- it[, "d"]
g <- if ("g" %in% colnames(it)) it[, "g"] else rep(0, J)
Rm <- if (D > 1L) cov2cor(cf$cov) else matrix(1)
eta_m <- true_eta(data.frame(difficulty = -d / a, discrimination = a, guessing = g), Rm, spec)
oursf <- do.call(fit_mirt, c(list(resp, spec, qfine, pen, start = eta1), fit_controls))
fams <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation")
acc <- do.call(rbind, lapply(fams, function(f) {
  dd <- target_value(eta_m, spec, f) - target_value(oursf$eta, spec, f)
  data.frame(family = f, max_abs = max(abs(dd)), rms = sqrt(mean(dd^2)))
}))
saveRDS(list(cell = cell, D = D, n = n, mirt_version = as.character(packageVersion("mirt")),
             fixed = fixed, derivative = deriv, step = h, quadpts = c(ours = fine_q, mirt = fine_m),
             accuracy = acc, mirt_converged = extract.mirt(mf, "converged"),
             mirt_iterations = extract.mirt(mf, "iterations"), mirt_seconds = mirt_secs,
             objective_ours_at_mirt = F(eta_m, qfine), objective_ours = oursf$objective,
             ours_seconds = oursf$elapsed), file)
print(fixed); print(deriv); print(acc)
