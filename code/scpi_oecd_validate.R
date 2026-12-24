# Run modes: prepare, holdout, sensitivity, simulate SHARD NSHARDS, summarize.
# Fixed design, all 23 OECD donors. Separate output from manuscript and prior runs.
source("code/scpi_validation_helpers.R")
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
ROOT <- Sys.getenv("SCPI_VALIDATION_OUTPUT", "output/robustness/scpi_oecd_validation")
dir.create(ROOT, recursive = TRUE, showWarnings = FALSE)
OUT <- function(x) file.path(ROOT, x)
NREP <- as.integer(Sys.getenv("SCPI_VALIDATION_REPS", "200"))
NSIM <- as.integer(Sys.getenv("SCPI_VALIDATION_SIMS", "1000"))

prepare <- function() {
  raw <- raw_oecd()
  dat <- validation_data(raw, 1955:1975, 1976:1986)
  fits <- validation_templates(dat)
  Y <- treated_matrix(dat)
  mu <- sapply(dat$outcomes, function(o)
    as.numeric(prediction_design(fits$common, dat, o, c(dat$pre, dat$post)) %*% fits$common$est.results$b))
  rownames(mu) <- c(dat$pre, dat$post)
  R <- (Y - mu)[as.character(dat$pre), c("lnGDP_pw", "lnLP")]
  # Two weights freely vary on the observed three-donor face, plus two intercepts.
  df <- sum(fits$common$est.results$w > 1e-6) - 1 + 2
  Gamma <- crossprod(R) / (nrow(R) - df)
  phi <- colSums(R[-1, , drop = FALSE] * R[-nrow(R), , drop = FALSE]) /
    colSums(R[-nrow(R), , drop = FALSE]^2)
  stopifnot(all(abs(phi) < .95), min(eigen(Gamma, symmetric = TRUE)$values) > 0)
  ctx <- list(raw = raw, dat = dat, fits = fits, mu = mu, Gamma = Gamma, phi = phi,
              reps = NREP, sims = NSIM, created = Sys.time())
  saveRDS(ctx, OUT("context.rds"))
  write.csv(data.frame(component = names(phi), ar_phi = phi,
    marginal_sd = sqrt(diag(Gamma))), OUT("simulation_calibration.csv"), row.names = FALSE)
  write.csv(Gamma, OUT("simulation_covariance.csv"))
  write.csv(data.frame(scenario = c("iid_gaussian", "ar_gaussian", "ar_t3", "strong_ar_gaussian",
                                      "post_scale_2", "post_bias_minus005"),
    description = c("Independent years; correlated Gaussian outcome errors",
      "Calibrated diagonal AR(1); correlated Gaussian innovations",
      "Calibrated AR(1); multivariate t(3) innovations with the same covariance",
      "AR coefficient 0.85 for both components; same stationary covariance",
      "Calibrated AR(1), with all post-period errors multiplied by two",
      "Calibrated AR(1), with untreated post-period LP and GDPpc shifted by -0.05 log points")),
    OUT("simulation_scenarios.csv"), row.names = FALSE)
  cat("Prepared", NREP, "replications per scenario;", NSIM, "inner draws.\n")
}

generate_errors <- function(ctx, scenario, rep) {
  set.seed(760000L + rep)
  n <- nrow(ctx$mu); burn <- 300L
  phi <- switch(scenario, iid_gaussian = c(0, 0), strong_ar_gaussian = c(.85, .85), ctx$phi)
  Phi <- diag(as.numeric(phi))
  Innovation <- ctx$Gamma - Phi %*% ctx$Gamma %*% Phi
  stopifnot(min(eigen(Innovation, symmetric = TRUE)$values) > 0)
  Z <- matrix(rnorm((n + burn) * 2), n + burn, 2)
  eta <- Z %*% chol(Innovation)
  if (scenario == "ar_t3") eta <- eta * sqrt((3 - 2) / rchisq(n + burn, df = 3))
  U <- matrix(0, n + burn, 2)
  for (t in seq_len(n + burn)) U[t, ] <- eta[t, ] + if (t > 1L) phi * U[t - 1L, ] else 0
  U <- U[(burn + 1L):(burn + n), , drop = FALSE]
  ans <- cbind(lnGDP_pc = U[, 1] + U[, 2], lnGDP_pw = U[, 1], lnLP = U[, 2])
  rownames(ans) <- rownames(ctx$mu)
  ans
}

target_value <- function(M, meta, post) vapply(seq_len(nrow(meta)), function(i) {
  x <- M[as.character(post), meta$outcome[i]]
  if (meta$average[i]) mean(x) else x[meta$index[i]]
}, numeric(1))

evaluate_coverage <- function(v, ctx, errors, scenario, rep, model, inner) {
  z <- v$rows
  actual <- target_value(ctx$mu + errors, z, ctx$dat$post)
  mean.true <- target_value(ctx$mu, z, ctx$dat$post)
  future.true <- target_value(errors, z, ctx$dat$post)
  z$actual <- actual
  z$estimate <- actual - z$predicted
  z$lower_in_sample <- z$estimate - z$weight_upper
  z$upper_in_sample <- z$estimate - z$weight_lower
  z$lower <- z$estimate - z$weight_upper - z$future_halfwidth
  z$upper <- z$estimate - z$weight_lower + z$future_halfwidth
  z$covered <- z$lower <= 0 & z$upper >= 0
  z$covered_zero <- z$covered
  z$coefficient_covered <- mean.true - z$predicted >= z$weight_lower &
    mean.true - z$predicted <= z$weight_upper
  z$future_covered <- abs(future.true) <= z$future_halfwidth
  z$future_error <- future.true
  z$mean_prediction_error <- mean.true - z$predicted
  z$method <- if (model == "common") "common" else "separate"
  z$scenario <- scenario; z$rep <- rep; z$inner_sims <- inner
  z$width <- z$upper - z$lower
  z
}

simulate <- function(shard, nshards) {
  ctx <- readRDS(OUT("context.rds"))
  stopifnot(ctx$reps == NREP, ctx$sims == NSIM)
  dir.create(OUT("simulation_checkpoints"), showWarnings = FALSE)
  updaters <- lapply(ctx$fits, qp_updater)
  years <- as.integer(rownames(ctx$mu))
  core.scenarios <- c("iid_gaussian", "ar_gaussian", "ar_t3", "strong_ar_gaussian")
  for (i in seq.int(shard, NREP, nshards)) {
    file <- OUT(sprintf("simulation_checkpoints/rep_%04d.rds", i))
    if (file.exists(file)) {cat("SKIP", i, "\n"); next}
    rows <- list(); audits <- list(); errors <- list(); warns <- list()
    for (s in core.scenarios) {
      U <- generate_errors(ctx, s, i)
      Y <- ctx$mu + U
      for (j in seq_along(ctx$fits)) {
        model <- names(ctx$fits)[j]
        ans <- tryCatch(withCallingHandlers({
          fit <- updaters[[j]](Y, years)
          # First 20 independent replications also use 2,000 draws to assess
          # whether the inner Monte Carlo approximation changes coverage findings.
          ns <- if (i <= 20L) 2L * NSIM else NSIM
          v <- validation_intervals(fit, ctx$dat, Y, sims = ns,
            seed = 920000L + i * 10L + j, mode = "last_average", keep_draws = i <= 20L)
          if (i <= 20L) {
            big <- v
            n <- nrow(v$rows); dr <- v$draws[seq_len(NSIM), , drop = FALSE]
            v$rows$weight_lower <- apply(dr[, seq_len(n), drop = FALSE], 2, quantile, .0125, na.rm = TRUE)
            v$rows$weight_upper <- apply(dr[, n + seq_len(n), drop = FALSE], 2, quantile, .9875, na.rm = TRUE)
            v$rows$failed_draw_share <- pmax(colMeans(!is.finite(dr[, seq_len(n), drop = FALSE])),
              colMeans(!is.finite(dr[, n + seq_len(n), drop = FALSE])))
          }
          variants <- if (s == "ar_gaussian") c(s, "post_scale_2", "post_bias_minus005") else s
          for (variant in variants) {
            UU <- U
            if (variant == "post_scale_2") UU[as.character(ctx$dat$post), ] <- 2 * UU[as.character(ctx$dat$post), ]
            if (variant == "post_bias_minus005")
              UU[as.character(ctx$dat$post), c("lnGDP_pc", "lnLP")] <-
                UU[as.character(ctx$dat$post), c("lnGDP_pc", "lnLP")] - .05
            rows[[length(rows) + 1L]] <- evaluate_coverage(v, ctx, UU, variant, i, model, NSIM)
            if (i <= 20L) audits[[length(audits) + 1L]] <-
              evaluate_coverage(big, ctx, UU, variant, i, model, 2L * NSIM)
          }
          TRUE
        }, warning = function(w) {
          warns[[length(warns) + 1L]] <<- data.frame(rep = i, scenario = s, model, message = conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error = function(e) {
          errors[[length(errors) + 1L]] <<- data.frame(rep = i, scenario = s, model, message = conditionMessage(e))
          FALSE
        })
        if (!ans) cat("ERROR", i, s, model, "\n")
      }
    }
    saveRDS(list(rows = bind_rows(rows), audits = bind_rows(audits), errors = bind_rows(errors),
                 warnings = bind_rows(warns), sims = NSIM, rep = i), file)
    cat("DONE", i, "at", format(Sys.time()), "errors", length(errors), "\n"); flush.console()
  }
}

heldout <- function() {
  ctx <- readRDS(OUT("context.rds")); raw <- ctx$raw
  # Fixed, declared folds. The shorter training windows cannot replicate the
  # baseline's combination of 21 training years and 11 untreated holdout years.
  folds <- list(
    long_horizon = list(pre = 1955:1964, post = 1965:1975),
    late_six_years = list(pre = 1955:1969, post = 1970:1975),
    late_five_years = list(pre = 1955:1970, post = 1971:1975),
    late_five_start1960 = list(pre = 1960:1970, post = 1971:1975))
  for (end in 1964:1974) folds[[paste0("rolling_", end + 1L)]] <- list(pre = 1955:end, post = end + 1L)
  dir.create(OUT("holdout_checkpoints"), showWarnings = FALSE)
  all <- list(); checks <- list(); weights <- list(); warnings <- list(); errors <- list()
  for (fi in seq_along(folds)) {
    name <- names(folds)[fi]; f <- folds[[fi]]
    ck <- OUT(paste0("holdout_checkpoints/", name, ".rds"))
    cat("HOLDOUT", name, "\n"); flush.console()
    if (file.exists(ck)) {ans <- readRDS(ck)} else {
      dat <- validation_data(raw, f$pre, f$post)
      fits <- validation_templates(dat)
      Y <- treated_matrix(dat); vals <- list(); ww <- list(); ee <- list(); wr <- list()
      for (j in seq_along(fits)) {
        model <- names(fits)[j]
        v <- tryCatch(withCallingHandlers(validation_intervals(fits[[j]], dat, Y,
          sims = 2000L, seed = 500000L + fi * 10L + j), warning = function(w) {
            wr[[length(wr) + 1L]] <<- data.frame(fold = name, model, message = conditionMessage(w))
            invokeRestart("muffleWarning")
          }), error = function(e) {
            ee[[length(ee) + 1L]] <<- data.frame(fold = name, model, message = conditionMessage(e)); NULL
          })
        if (is.null(v)) v <- list(rows = validation_point_rows(fits[[j]], dat, Y))
        if (!is.null(v)) {
          z <- v$rows
          z$method <- if (model == "common") "common" else "separate"
          z$fold <- name; z$train_start <- min(f$pre); z$train_end <- max(f$pre)
          z$test_start <- min(f$post); z$test_end <- max(f$post)
          z$gap_percent <- 100 * expm1(z$estimate)
          z$lp_gap_pp <- ifelse(z$outcome == "lnLP" & !z$average,
            100 * (exp(z$actual + dat$reference["lnLP"]) - exp(z$predicted + dat$reference["lnLP"])), NA)
          vals[[model]] <- z
        }
        ww[[model]] <- data.frame(fold = name, model, donor = names(fits[[j]]$est.results$w),
                                  weight = fits[[j]]$est.results$w)
      }
      ans <- list(rows = bind_rows(vals), weights = bind_rows(ww), errors = bind_rows(ee), warnings = bind_rows(wr))
      saveRDS(ans, ck)
    }
    all[[name]] <- ans$rows; weights[[name]] <- ans$weights
    errors[[name]] <- ans$errors; warnings[[name]] <- ans$warnings
    write.csv(bind_rows(all), OUT("heldout_intervals.csv"), row.names = FALSE)
  }
  z <- bind_rows(all)
  sm <- z |> filter(!average) |> group_by(fold, method, outcome, train_start, train_end, test_start, test_end) |>
    summarize(n_test = n(), train_rmspe = first(pre_rmspe), test_rmspe = sqrt(mean(estimate^2)),
      test_mean_gap = mean(estimate), max_abs_gap = max(abs(estimate)),
      n_intervals = sum(!is.na(covered_zero)), covered = sum(covered_zero, na.rm = TRUE),
      empirical_fraction = if (any(!is.na(covered_zero))) mean(covered_zero, na.rm=TRUE) else NA_real_,
      miss_years = paste(target[!is.na(covered_zero) & !covered_zero], collapse = ";"),
      max_failed_draw_share = if (any(is.finite(failed_draw_share))) max(failed_draw_share,na.rm=TRUE) else NA_real_, .groups = "drop")
  write.csv(sm, OUT("heldout_summary.csv"), row.names = FALSE)
  write.csv(bind_rows(weights), OUT("heldout_weights.csv"), row.names = FALSE)
  write.csv(bind_rows(errors), OUT("heldout_errors.csv"), row.names = FALSE)
  write.csv(bind_rows(warnings), OUT("heldout_warnings.csv"), row.names = FALSE)
  roll <- sm |> filter(grepl("^rolling", fold)) |> group_by(method, outcome) |>
    summarize(years = n(), rmspe = sqrt(mean(test_rmspe^2)), mean_gap = mean(test_mean_gap),
      n_intervals = sum(n_intervals), covered = sum(covered), fraction = sum(covered)/sum(n_intervals), .groups = "drop")
  write.csv(roll, OUT("rolling_summary.csv"), row.names = FALSE)
  print(sm |> filter(fold == "late_five_years")); print(roll)
}

sensitivity <- function() {
  base <- read.csv("output/robustness/scpi_oecd/intervals.csv") |>
    filter(scenario == "year_HAC2", error_model == "sampleSD_subgaussian")
  sd <- base$out_upper / sqrt(2 * log(2/.025))
  all <- list(); k <- 0L
  for (tail in c("subGaussian", "Chebyshev")) for (scale in c(1,1.5,2,3,4)) for (bias in seq(-.10,.10,.005)) {
    z <- base
    crit <- if (tail == "subGaussian") sqrt(2*log(2/.025)) else 1/sqrt(.025)
    z$lower <- z$lower_in_sample - bias - crit * sd * scale
    z$upper <- z$upper_in_sample - bias + crit * sd * scale
    z$scale <- scale; z$bias_log <- bias; z$tail_bound <- tail
    z$excludes_zero <- z$lower > 0 | z$upper < 0
    z$lower_percent <- 100*expm1(z$lower); z$upper_percent <- 100*expm1(z$upper)
    k <- k+1L; all[[k]] <- z
  }
  z <- bind_rows(all)
  write.csv(z, OUT("error_assumption_sensitivity.csv"), row.names = FALSE)
  threshold <- base |> mutate(
    future_sd = sd,
    scale_to_include_zero = pmax(lower_in_sample, -upper_in_sample, 0) / out_upper,
    nearest_bias_to_include_zero = ifelse(lower > 0, lower, ifelse(upper < 0, upper, 0)),
    nearest_bias_percent = 100 * expm1(nearest_bias_to_include_zero)) |>
    select(method, outcome, target, estimate_percent, lower_percent, upper_percent,
           future_sd, scale_to_include_zero, nearest_bias_to_include_zero, nearest_bias_percent)
  write.csv(threshold, OUT("error_assumption_thresholds.csv"), row.names = FALSE)
  print(filter(threshold, outcome == "lnLP", target == "1976-1986_average"))
  print(filter(z, outcome == "lnLP", target == "1976-1986_average", tail_bound == "Chebyshev",
               scale == 1, abs(bias_log)<1e-8) |> select(method, lower_percent, upper_percent))
}

summarize_simulations <- function() {
  ctx <- readRDS(OUT("context.rds"))
  files <- list.files(OUT("simulation_checkpoints"), full.names = TRUE, pattern = "[.]rds$")
  results <- lapply(files, readRDS)
  z <- bind_rows(lapply(results, `[[`, "rows"))
  a <- bind_rows(lapply(results, `[[`, "audits"))
  err <- bind_rows(lapply(results, `[[`, "errors"))
  wr <- bind_rows(lapply(results, `[[`, "warnings"))
  write.csv(z, OUT("coverage_replications.csv"), row.names = FALSE)
  write.csv(a, OUT("coverage_inner_simulation_audit.csv"), row.names = FALSE)
  write.csv(err, OUT("coverage_errors.csv"), row.names = FALSE)
  write.csv(wr, OUT("coverage_warnings.csv"), row.names = FALSE)
  sm <- z |> group_by(scenario, method, outcome, target) |>
    summarize(completed = n(), covered = sum(covered), coverage = covered / completed,
      coefficient_coverage = mean(coefficient_covered), future_coverage = mean(future_covered),
      mean_width = mean(width), mean_sigma = mean(sigma), mean_active_donors = mean(active_donors),
      max_failed_draw_share = max(failed_draw_share), .groups = "drop") |>
    rowwise() |> mutate(mc_lower = wilson_interval(covered, completed)[1],
      mc_upper = wilson_interval(covered, completed)[2],
      coverage_all_attempts_failures_as_misses = covered / ctx$reps) |> ungroup()
  write.csv(sm, OUT("coverage_summary.csv"), row.names = FALSE)
  am <- a |> select(scenario, method, outcome, target, rep, covered, lower, upper) |>
    inner_join(z |> select(scenario, method, outcome, target, rep, covered, lower, upper),
      by = c("scenario", "method", "outcome", "target", "rep"), suffix = c("_large", "_primary")) |>
    group_by(scenario, method, outcome, target) |>
    summarize(n = n(), coverage_primary = mean(covered_primary), coverage_large = mean(covered_large),
      changed_status = sum(covered_primary != covered_large),
      max_endpoint_change = max(abs(lower_large-lower_primary), abs(upper_large-upper_primary)), .groups="drop")
  write.csv(am, OUT("coverage_inner_audit_summary.csv"), row.names = FALSE)
  cat("Completed replications:", length(files), "of", ctx$reps, "; errors:", nrow(err), "\n")
  print(sm |> filter(outcome == "lnLP", target == "average"))
  capture.output(sessionInfo(), file = OUT("session_info.txt"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1] else "prepare"
  switch(mode, prepare = prepare(), holdout = heldout(), sensitivity = sensitivity(),
         simulate = simulate(as.integer(args[2]), as.integer(args[3])),
         summarize = summarize_simulations(), stop("Unknown mode"))
}
