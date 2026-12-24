# From the project root: Rscript --vanilla code/aes_headline.R run 4
# Optional modes: pilot (one paired replication and numerical checks),
# resume (same inputs and software), verify (stored outputs only).
# All log estimates and bounds are in natural log units.
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1, MKL_NUM_THREADS = 1)
out <- "output/aes_revision/headline"
Sys.setenv(SCPI_VALIDATION_OUTPUT = out)
source("code/scpi_oecd_validate.R")  # original generate_errors() and SCPI helpers
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "run"
workers <- if (length(args) >= 2L) as.integer(args[2]) else 1L
stopifnot(mode %in% c("pilot", "run", "resume", "verify"), workers >= 1L)
if (.Platform$OS.type == "windows") workers <- 1L

reps <- 200L
inner <- 1000L
scenarios <- c("ar_gaussian", "strong_ar_gaussian", "post_bias_minus005")
dates <- 1976:1985
path <- function(name) file.path(out, name)
save_table <- function(tab, name) {
  tmp <- paste0(path(name), ".tmp")
  write.csv(tab, tmp, row.names = FALSE)
  stopifnot(file.rename(tmp, path(name)))
}
# The simulation stream and seeds are paired with the earlier annual exercise.
# Draw through 1986 to keep the innovation matrices identical. Only 1976-85
# enters this target. Recompute everything from PWT, with no saved model inputs.
calibrate <- function() {
  dat <- validation_data(raw_oecd(), 1955:1975, 1976:1986)
  base <- make_scpi_fit(dat, "common", "lnLP", TRUE, dat$pre, dat$post)
  years <- c(dat$pre, dat$post)
  Y <- treated_matrix(dat)
  mu <- sapply(dat$outcomes, function(k)
    as.numeric(prediction_design(base, dat, k, years) %*% base$est.results$b))
  rownames(mu) <- years
  R <- (Y - mu)[as.character(dat$pre), c("lnGDP_pw", "lnLP")]
  df <- sum(base$est.results$w > 1e-6) - 1L + 2L
  Gamma <- crossprod(R) / (nrow(R) - df)
  phi <- colSums(R[-1, ] * R[-nrow(R), ]) / colSums(R[-nrow(R), ]^2)
  stopifnot(df == 4L, nrow(R) == 21L, length(dat$donors) == 23L,
            max(abs(mu[, 1] - mu[, 2] - mu[, 3])) < 1e-10, all(abs(phi) < 1))
  target <- dat
  target$post <- dates
  list(dat = dat, target = target, base = base, Y = Y, mu = mu,
       Gamma = Gamma, phi = phi, years = years)
}

# Restrict the prediction vectors to one decade average, after fitting the
# full common-weight criterion. Use the same solver, bounds and draw sequence
# as validation_intervals(). The pilot checks against the multi-target call.
employment_interval <- local({
  make_targets <- function(fit, dat, mode) {
    P <- prediction_design(fit, dat, "lnLP", dat$post)
    list(P = matrix(colMeans(P), 1L, ncol(P), dimnames = list("ESP.1", colnames(P))),
         meta = data.frame(outcome = "lnLP", target = "average", index = NA_integer_,
                           average = TRUE))
  }
  f <- validation_intervals
  environment(f) <- environment()
  f
})

one_interval <- function(fit, target, Y, draws, seed, lag) {
  z <- employment_interval(fit, target, Y, sims = draws, seed = seed, lag = lag)$rows
  stopifnot(nrow(z) == 1L, z$failed_draw_share == 0, is.finite(z$lower + z$upper),
            z$lower <= z$upper, abs(z$mean_pre) < 1e-6)
  z
}

run_rep <- function(i, ctx) {
  # Reset the solver per replication so thread scheduling cannot affect fits.
  update <- qp_updater(ctx$base)
  seed <- 920000L + 10L * i + 1L
  rows <- list()
  for (s in scenarios[1:2]) {
    U <- generate_errors(ctx, s, i)
    Y <- ctx$mu + U
    stopifnot(max(abs(Y[, 1] - Y[, 2] - Y[, 3])) < 1e-10)
    fit <- update(Y, ctx$years)
    z <- one_interval(fit, ctx$target, Y, inner, seed, 2L)
    truth <- mean(ctx$mu[as.character(dates), "lnLP"])
    z$mean_prediction_error <- truth - z$predicted
    z$future_error <- z$actual - truth
    z$scenario <- s
    z$rep <- i
    z$inner_sims <- inner
    rows[[s]] <- z
    if (s == "ar_gaussian") {
      # A persistent -0.05 shift in untreated log employment and log GDP
      # per capita preserves the identity. There is still no treatment effect.
      # No training data or donor paths change, so the bounds shift exactly.
      z$scenario <- scenarios[3]
      for (k in c("actual", "estimate", "future_error", "lower_in_sample",
                  "upper_in_sample", "lower", "upper")) z[[k]] <- z[[k]] - .05
      z$covered_zero <- z$lower <= 0 & z$upper >= 0
      rows[[scenarios[3]]] <- z
    }
  }
  x <- do.call(rbind, rows[scenarios])
  x$target <- "1976-1985"
  rownames(x) <- NULL
  x[, c("scenario", "rep", "outcome", "target", "inner_sims", "estimate",
        "lower", "upper", "covered_zero", "actual", "predicted", "weight_lower",
        "weight_upper", "mean_prediction_error", "future_error", "sigma",
        "future_halfwidth", "pre_rmspe", "active_donors", "failed_draw_share")]
}

summarize_results <- function(x, ids) {
  stopifnot(nrow(x) == 3L * length(ids), all(x$inner_sims == inner),
            all(x$target == "1976-1985"), all(x$outcome == "lnLP"),
            all(x$failed_draw_share == 0), all(is.finite(x$lower + x$upper)),
            all(x$covered_zero == (x$lower <= 0 & x$upper >= 0)),
            max(abs(x$estimate - (x$actual - x$predicted))) < 1e-10,
            max(abs(x$estimate - (x$mean_prediction_error + x$future_error))) < 1e-10,
            max(abs(x$lower - (x$estimate - x$weight_upper - x$future_halfwidth))) < 1e-10,
            max(abs(x$upper - (x$estimate - x$weight_lower + x$future_halfwidth))) < 1e-10,
            max(abs(x$future_halfwidth - x$sigma * sqrt(2 * log(2 / .025)))) < 1e-10,
            max(abs(x$sigma - x$pre_rmspe * sqrt(21 / (21 - x$active_donors)))) < 1e-10)
  a <- subset(x, scenario == scenarios[1])
  b <- subset(x, scenario == scenarios[3])
  stopifnot(max(abs(a$lower - b$lower - .05), abs(a$upper - b$upper - .05)) < 1e-10)
  do.call(rbind, lapply(scenarios, function(s) {
    z <- x[x$scenario == s, ]
    stopifnot(identical(as.integer(z$rep), as.integer(ids)))
    k <- sum(z$covered_zero)
    ci <- wilson_interval(k, nrow(z))
    data.frame(scenario = s, completed = nrow(z), covered = k, coverage = k/nrow(z),
               mc_lower = ci[1], mc_upper = ci[2], mean_width = mean(z$upper - z$lower),
               max_failed_draw_share = max(z$failed_draw_share))
  }))
}

lag_check <- function(ctx) {
  do.call(rbind, lapply(c(0L, 2L, 4L), function(L) {
    z <- one_interval(ctx$base, ctx$target, ctx$Y, 4000L, 20261116L, L)
    data.frame(lag = L, draws = 4000L, seed = 20261116L, target = "1976-1985",
               estimate = z$estimate, lower = z$lower, upper = z$upper,
               estimate_pct = 100 * expm1(z$estimate), lower_pct = 100 * expm1(z$lower),
               upper_pct = 100 * expm1(z$upper), sigma = z$sigma,
               failed_draw_share = z$failed_draw_share)
  }))
}

pilot <- function(ctx) {
  x <- run_rep(1L, ctx)
  print(summarize_results(x, 1L))
  if (workers > 1L) {
    pair <- parallel::mclapply(1:2, run_rep, ctx = ctx, mc.cores = 2L, mc.set.seed = FALSE)
    stopifnot(identical(pair[[1]], x), is.data.frame(pair[[2]]))
  }
  Y <- ctx$mu + generate_errors(ctx, scenarios[1], 1L)
  fit <- qp_updater(ctx$base)(Y, ctx$years)
  # Compare a cached refit with a direct fit for the same generated data.
  dat <- ctx$dat
  dat$df[dat$df$countrycode == "ESP" & dat$df$year %in% ctx$years, dat$outcomes] <- Y
  fresh <- make_scpi_fit(dat, "common", "lnLP", TRUE, dat$pre, dat$post)
  stopifnot(max(abs(fit$est.results$b - fresh$est.results$b)) < 1e-6)
  reference <- validation_intervals(fit, ctx$target, Y, sims = 100L, seed = 920011L,
                                    mode = "last_average")$rows
  ref <- subset(reference, average & outcome == "lnLP")
  z <- one_interval(fit, ctx$target, Y, 100L, 920011L, 2L)
  stopifnot(max(abs(ref$lower - z$lower), abs(ref$upper - z$upper)) < 1e-9)
  message("Pilot passed: simulated data, solver, target, endpoints and replication order.")
}

if (mode == "pilot") {
  ctx <- calibrate()
  print(ctx$phi)
  print(system.time(pilot(ctx)))
  quit(save = "no")
}

if (mode %in% c("run", "resume")) {
  files <- c("code/aes_headline.R", "code/scpi_oecd_validate.R",
             "code/scpi_validation_helpers.R", "code/scpi_oecd_helpers.R", "data/pwt110.xlsx")
  pkgs <- c("scpi", "osqp", "Matrix", "ECOSolveR", "CVXR", "clarabel", "readxl")
  key <- c("1976-1985, 200 pairs, 1000 inner draws, HAC(2), 1955-1975 fitting period",
           "DGP seed = 760000 + rep. SCPI seed = 920001 + 10 * rep.",
           "Empirical lag sensitivity uses 4000 draws and seed 20261116.",
           R.version.string, R.version$platform, paste("RNG", paste(RNGkind(), collapse = ", ")),
           paste(pkgs, vapply(pkgs, function(p) as.character(packageVersion(p)), "")),
           paste("MD5", files, tools::md5sum(files)))
  ctx <- calibrate()
  if (mode == "resume") {
    stopifnot(identical(key, readLines(path("run_info.txt"))))
    results <- read.csv(path("replications.csv"))
    n <- nrow(results) %/% 3L
    stopifnot(n <= reps)
    summarize_results(results, seq_len(n))
  } else {
    n <- 0L
    results <- NULL
    cal <- data.frame(component = names(ctx$phi), ar_phi = ctx$phi,
                      strong_phi = .85, covariance_pw = ctx$Gamma[,1],
                      covariance_lp = ctx$Gamma[,2])
    save_table(cal, "calibration.csv")
    message("Checking lags 0, 2 and 4 with 4,000 draws.")
    lags <- lag_check(ctx)
    print(lags)
    save_table(lags, "lag_sensitivity.csv")
  }
  run_safely <- function(i) {
    warnings <- character()
    ans <- tryCatch(withCallingHandlers(run_rep(i, ctx), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) conditionMessage(e))
    if (!is.data.frame(ans) || length(warnings)) {
      msg <- c(warnings, if (!is.data.frame(ans)) ans)
      writeLines(msg, path(sprintf("issue_%03d.txt", i)))
      return(NULL)
    }
    ans
  }
  while (n < reps) {
    ids <- seq.int(n + 1L, min(n + 20L, reps))
    batch <- parallel::mclapply(ids, run_safely, mc.cores = workers, mc.set.seed = FALSE)
    if (!all(vapply(batch, is.data.frame, logical(1))))
      stop("Incomplete simulation batch. Inspect issue files and worker diagnostics.")
    results <- rbind(results, do.call(rbind, batch))
    n <- max(ids)
    summarize_results(results, seq_len(n))
    save_table(results, "replications.csv")
    writeLines(key, path("run_info.txt"))
    message(n, "/", reps, " paired replications complete at ", format(Sys.time()))
  }
  save_table(summarize_results(results, seq_len(reps)), "coverage.csv")
}

# Reconstruct all counts and intervals from the compact stored results.
x <- read.csv(path("replications.csv"))
sm <- summarize_results(x, seq_len(reps))
published <- read.csv(path("coverage.csv"))
rownames(sm) <- NULL
stopifnot(isTRUE(all.equal(sm, published, tolerance = 1e-10)))
lag_table <- read.csv(path("lag_sensitivity.csv"))
stopifnot(identical(lag_table$lag, c(0L,2L,4L)), all(lag_table$draws == 4000L),
          all(lag_table$failed_draw_share == 0), all(lag_table$lower < lag_table$upper),
          length(unique(lag_table$estimate)) == 1, length(unique(lag_table$sigma)) == 1)
for (k in c("estimate", "lower", "upper")) {
  stopifnot(max(abs(100 * expm1(lag_table[[k]]) - lag_table[[paste0(k, "_pct")]])) < 1e-10)
}
print(sm, row.names = FALSE)
message("Verified all 600 intervals, coverage counts, Wilson intervals and lag results.")
