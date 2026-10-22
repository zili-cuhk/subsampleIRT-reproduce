# TIMSS 2023 comparator: the same multi-group model fitted with mirt
# (Chalmers, 2012), the package used for the TIMSS 2023 item calibration,
# with mirt's own defaults (EM, default quadrature and tolerances).
#   Rscript timss/run_timss_mirt.R <grade> test    # 3 small countries, both prior conventions
#   Rscript timss/run_timss_mirt.R <grade> full [once|per_group]
#
# Model in mirt: two factors (M, S) with simple structure, COV = M*S with one
# correlation shared by all countries, item parameters equal across countries
# (invariance on all items), country means free with the first country as
# reference, unit variances, 3PL for multiple-choice and 2PL for other items,
# survey weights SENWGT rescaled to sum to N (as mirt requires). The penalty
# enters as priors (log-normal slopes, Beta guessing; see run_studyC_mirt.R).
# Because item parameters are shared across the G group models, mirt may add
# the prior once per group; "per_group" divides the prior strength by G to
# compensate, "once" does not. The test mode identifies the right convention by
# comparing with our penalized criterion, which has the same optimum when the
# priors match.

suppressPackageStartupMessages(library(mirt))
source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
grade <- as.integer(args[1]); mode <- args[2]
conv_arg <- if (length(args) > 2) args[3] else "once"
gtag <- paste0("G", grade)
dat <- readRDS(sprintf("output/timss/timss2023_%s_2domain.rds", gtag))
out_dir <- file.path("output/timss_mirt", gtag)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ncores <- as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "4"))
if (ncores > 1L) mirtCluster(ncores)
pen <- study_penalty()
quad <- gh_normal_product(11L, 2L)
ctrl <- fit_controls

run_one <- function(Y, w, group, block, convention, label, tol = NULL, weighted = TRUE) {
  if (!weighted) w <- rep(1, length(w))
  G <- max(group); N <- nrow(Y); J <- ncol(Y)
  spec <- mirt_spec(dat$dimension, dat$free_guessing, D = 2L, G = G)   # reference constraint
  resp <- prepare_responses(Y, group = group, block = block)
  scale <- if (convention == "per_group") G else 1
  sdlog <- pen$log_discrimination_sd / sqrt(N * pen$log_discrimination_strength / scale)
  a1 <- 1 + N * pen$guessing_strength * (pen$guessing_alpha - 1) / scale
  b1 <- 1 + N * pen$guessing_strength * (pen$guessing_beta - 1) / scale
  dm <- dat$dimension
  pri <- c(sprintf("(%d, a%d, lnorm, 0, %.8g)", seq_len(J), dm, sdlog),
           sprintf("(%d, g, expbeta, %.8g, %.8g)", which(dat$free_guessing), a1, b1))
  syntax <- paste(c(sprintf("M = %s", paste(which(dm == 1), collapse = ",")),
                    sprintf("S = %s", paste(which(dm == 2), collapse = ",")),
                    "COV = M*S", paste("PRIOR =", paste(pri, collapse = ", "))), collapse = "\n")
  model <- mirt.model(syntax)
  df <- as.data.frame(Y)
  grp <- factor(group, levels = seq_len(G))
  itemtype <- ifelse(dat$free_guessing, "3PL", "2PL")
  wN <- w * N / sum(w)
  vals <- multipleGroup(df, model, group = grp, itemtype = itemtype,
                        invariance = colnames(df), survey.weights = wN, pars = "values")
  ref <- levels(grp)[1]
  free_mean <- grepl("^MEAN_", vals$name) & vals$group != ref
  vals$est[free_mean] <- TRUE
  cov_rows <- vals$name == "COV_21"
  vals$est[cov_rows] <- TRUE
  t0 <- proc.time()[["elapsed"]]
  extra <- if (is.null(tol)) list() else list(TOL = tol)
  fit <- do.call(multipleGroup, c(list(df, model, group = grp, itemtype = itemtype,
                       invariance = colnames(df), survey.weights = wN, pars = vals,
                       constrain = list(vals$parnum[cov_rows]), SE = FALSE, verbose = FALSE), extra))
  secs <- proc.time()[["elapsed"]] - t0
  cf <- coef(fit, simplify = TRUE)
  it <- cf[[1]]$items
  a <- it[, "a1"] + it[, "a2"]; d <- it[, "d"]
  g <- if ("g" %in% colnames(it)) it[, "g"] else rep(0, J)
  Rm <- cov2cor(cf[[1]]$cov)
  eta_m <- true_eta(data.frame(difficulty = -d / a, discrimination = a, guessing = g), Rm, spec)
  mus <- t(sapply(cf, function(x) as.numeric(x$means)))           # G x 2, group 1 = 0
  eta_m[spec$idx_mu] <- as.vector(t(mus[-1, , drop = FALSE]))
  b <- mirt_bounds(spec); eta_m <- pmin(pmax(eta_m, b$lower), b$upper)
  obj_m <- evaluate_mirt(eta_m, resp, w, sum(w), spec, quad, pen)$objective
  ours <- do.call(fit_mirt, c(list(resp, spec, quad, pen, omega = w, start = eta_m), ctrl))
  md <- sapply(c("difficulty", "discrimination", "guessing", "correlation", "mean"), function(f)
    max(abs(target_value(eta_m, spec, f) - target_value(ours$eta, spec, f))))
  cor_shared <- if (length(cf) > 1) diff(range(sapply(cf, function(x) cov2cor(x$cov)[2, 1]))) else 0
  list(label = label, convention = convention, tol = if (is.null(tol)) NA else tol, weighted = weighted,
       N = N, G = G, mirt_seconds = secs,
       mirt_iterations = extract.mirt(fit, "iterations"), mirt_converged = extract.mirt(fit, "converged"),
       quadpts = tryCatch(fit@Options$quadpts, error = function(e) NA),
       correlation_range_across_groups = cor_shared,
       objective_at_mirt = obj_m, objective_ours = ours$objective,
       refit_seconds = ours$elapsed, refit_evaluations = ours$evaluations, maxdiff = md,
       eta_mirt = eta_m, eta_ours = ours$eta, mirt_version = as.character(packageVersion("mirt")))
}

report <- function(x) cat(sprintf(
  "%s [%s, tol=%s, weighted=%s]: N=%d G=%d mirt %.1f s, %d iter, conv=%s, quadpts=%s, corr range %.2e | obj mirt %.10f ours %.10f | refit %d evals | maxdiff b %.4f a %.4f c %.4f rho %.4f mu %.4f\n",
  x$label, x$convention, format(x$tol), x$weighted, x$N, x$G, x$mirt_seconds, as.integer(x$mirt_iterations), x$mirt_converged,
  x$quadpts, x$correlation_range_across_groups, x$objective_at_mirt, x$objective_ours,
  as.integer(x$refit_evaluations), x$maxdiff[1], x$maxdiff[2], x$maxdiff[3], x$maxdiff[4], x$maxdiff[5]))

if (mode == "test") {
  sizes <- tabulate(dat$group)
  pick <- order(sizes)[1:3]
  rows <- which(dat$group %in% pick)
  grp <- match(dat$group[rows], sort(pick))
  res <- lapply(c("once", "per_group"), function(cv)
    run_one(dat$Y[rows, , drop = FALSE], dat$weight[rows], grp, dat$block[rows], cv, "test"))
  lapply(res, report)
  saveRDS(res, file.path(out_dir, "test.rds"))
}

if (mode == "diag") {
  # Why does mirt's solution differ from ours? (i) stopping rule: rerun with a
  # strict tolerance; (ii) survey weights: rerun both sides unweighted.
  sizes <- tabulate(dat$group)
  pick <- order(sizes)[1:3]
  rows <- which(dat$group %in% pick)
  grp <- match(dat$group[rows], sort(pick))
  res <- list(
    run_one(dat$Y[rows, , drop = FALSE], dat$weight[rows], grp, dat$block[rows], "once", "diag", tol = 1e-6),
    run_one(dat$Y[rows, , drop = FALSE], dat$weight[rows], grp, dat$block[rows], "once", "diag", weighted = FALSE),
    run_one(dat$Y[rows, , drop = FALSE], dat$weight[rows], grp, dat$block[rows], "once", "diag", tol = 1e-6, weighted = FALSE))
  lapply(res, report)
  saveRDS(res, file.path(out_dir, "diag.rds"))
}

if (mode == "diag2") {
  # Compare the two solutions under mirt's own criterion (log-likelihood +
  # log-prior) and restart mirt from our solution.
  prev <- readRDS(file.path(out_dir, "test.rds"))[[1]]          # "once", weighted
  sizes <- tabulate(dat$group)
  pick <- order(sizes)[1:3]
  rows <- which(dat$group %in% pick)
  group <- match(dat$group[rows], sort(pick))
  Y <- dat$Y[rows, , drop = FALSE]; w <- dat$weight[rows]
  G <- 3L; N <- nrow(Y); J <- ncol(Y)
  spec <- mirt_spec(dat$dimension, dat$free_guessing, D = 2L, G = G)
  sdlog <- pen$log_discrimination_sd / sqrt(N * pen$log_discrimination_strength)
  a1 <- 1 + N * pen$guessing_strength * (pen$guessing_alpha - 1)
  b1 <- 1 + N * pen$guessing_strength * (pen$guessing_beta - 1)
  dm <- dat$dimension
  pri <- c(sprintf("(%d, a%d, lnorm, 0, %.8g)", seq_len(J), dm, sdlog),
           sprintf("(%d, g, expbeta, %.8g, %.8g)", which(dat$free_guessing), a1, b1))
  model <- mirt.model(paste(c(sprintf("M = %s", paste(which(dm == 1), collapse = ",")),
                              sprintf("S = %s", paste(which(dm == 2), collapse = ",")),
                              "COV = M*S", paste("PRIOR =", paste(pri, collapse = ", "))), collapse = "\n"))
  df <- as.data.frame(Y); grp <- factor(group, levels = seq_len(G))
  itemtype <- ifelse(dat$free_guessing, "3PL", "2PL"); wN <- w * N / sum(w)
  vals0 <- multipleGroup(df, model, group = grp, itemtype = itemtype,
                         invariance = colnames(df), survey.weights = wN, pars = "values")
  vals0$est[grepl("^MEAN_", vals0$name) & vals0$group != "1"] <- TRUE
  cov_rows <- vals0$name == "COV_21"; vals0$est[cov_rows] <- TRUE
  fill <- function(vals, eta) {
    par <- parse_eta(eta, spec)
    for (j in seq_len(J)) {
      it <- colnames(df)[j]
      r <- vals$item == it
      vals$value[r & vals$name == paste0("a", dm[j])] <- par$alpha[j]
      vals$value[r & vals$name == "d"] <- par$d[j]
      if (dat$free_guessing[j]) vals$value[r & vals$name == "g"] <- par$guessing[j]
    }
    for (g in seq_len(G)) for (k in 1:2)
      vals$value[vals$group == as.character(g) & vals$name == paste0("MEAN_", k)] <- par$mu[g, k]
    vals$value[cov_rows] <- par$correlation[2, 1]
    vals
  }
  # Restart mirt (its own defaults) from each solution. A start that is already
  # a stationary point of mirt's criterion stays put in a few iterations; the
  # reported logLik + logPrior compares the two end points under mirt's own
  # criterion.
  restart <- function(eta, tag) {
    t0 <- proc.time()[["elapsed"]]
    f <- multipleGroup(df, model, group = grp, itemtype = itemtype, invariance = colnames(df),
                       survey.weights = wN, pars = fill(vals0, eta),
                       constrain = list(vals0$parnum[cov_rows]), SE = FALSE, verbose = FALSE)
    cf <- coef(f, simplify = TRUE); it <- cf[[1]]$items
    a <- it[, "a1"] + it[, "a2"]; d <- it[, "d"]; g <- if ("g" %in% colnames(it)) it[, "g"] else rep(0, J)
    e <- true_eta(data.frame(difficulty = -d / a, discrimination = a, guessing = g), cov2cor(cf[[1]]$cov), spec)
    e[spec$idx_mu] <- as.vector(t(t(sapply(cf, function(x) as.numeric(x$means)))[-1, , drop = FALSE]))
    lp <- tryCatch(extract.mirt(f, "logPrior"), error = function(e) NA_real_)
    crit <- extract.mirt(f, "logLik") + ifelse(is.na(lp), 0, lp)
    md <- function(e1, e2) sapply(c("difficulty", "discrimination", "guessing"), function(fm)
      max(abs(target_value(e1, spec, fm) - target_value(e2, spec, fm))))
    cat(sprintf("restarted from %s: %.1f s, %d iterations, mirt logLik %.4f logPrior %.4f",
                tag, proc.time()[["elapsed"]] - t0, as.integer(extract.mirt(f, "iterations")),
                extract.mirt(f, "logLik"), lp),
        "| maxdiff to ours", round(md(e, prev$eta_ours), 4), "| to mirt first", round(md(e, prev$eta_mirt), 4), "\n")
    list(eta = e, crit = crit, iterations = extract.mirt(f, "iterations"))
  }
  rm_ <- restart(prev$eta_mirt, "mirt solution")
  ro_ <- restart(prev$eta_ours, "our solution")
  saveRDS(list(from_mirt = rm_, from_ours = ro_), file.path(out_dir, "diag2.rds"))
}

if (mode == "full") {
  res <- run_one(dat$Y, dat$weight, dat$group, dat$block, conv_arg, "full")
  report(res)
  saveRDS(res, file.path(out_dir, sprintf("full_%s.rds", conv_arg)))
}
