# From the repository root: Rscript code/aes_decade_intervals.R
# Compute marginal intervals for the two AES reporting windows. Each target
# uses a mean prediction vector and the residual scale for that outcome.
source("code/scpi_validation_helpers.R")
source("code/scpi_pair_helpers.R")
source("code/unit_conformal_helpers.R")

out_dir <- "output/aes_revision"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
windows <- list(`1976-1985` = 1976:1985, `1986-1995` = 1986:1995)
raw <- raw_oecd()
panels <- unit_scm_data()
all_intervals <- list()
weight_rows <- list()
sims <- 4000L
seed <- 20261116L

for (start in c(1955L, 1960L)) {
  dat <- validation_data(raw, start:1975, 1976:1995)
  Y <- treated_matrix(dat)
  if (start == 1955L) {
    fits <- validation_templates(dat)
    for (model in c("pw_lp", "pc_pw", "pc_lp")) {
      fits[[model]] <- pair_fit(dat, pair_sets[[model]])
    }
  } else {
    fits <- list(common = make_scpi_fit(dat, "common", "lnLP", TRUE, dat$pre, dat$post))
  }
  for (model in names(fits)) {
    fit <- fits[[model]]
    w <- setNames(as.numeric(fit$est.results$w), sub("^ESP\\.", "", names(fit$est.results$w)))
    stopifnot(abs(sum(w) - 1) < 1e-8, min(w) > -1e-8)
    weight_rows[[paste(start, model)]] <- data.frame(start, model, donor = names(w), weight = w)
    if (model %in% names(pair_sets)) {
      # Independently fit the literal pair, using that pair's own intercepts.
      literal <- pair_fit(dat, pair_sets[[model]], canonical = FALSE)$est.results$w
      stopifnot(max(abs(w[sub("^ESP[.]", "", names(literal))] - as.numeric(literal))) < 1e-6)
    }
    for (period in names(windows)) {
      message("SCPI ", start, " ", model, " ", period)
      target <- dat
      target$post <- windows[[period]]
      # The fitted design and coefficients stay fixed. Only the post-period
      # dates that enter the mean prediction vector and the observed mean move.
      v <- validation_intervals(fit, target, Y, sims = sims, seed = seed,
                                mode = "last_average", lag = 2L, keep_draws = TRUE)
      ix <- which(v$rows$average)
      z <- v$rows[ix, ]
      stopifnot(all(z$failed_draw_share == 0), all(is.finite(z$lower + z$upper)), all(z$lower < z$upper))
      # Rebuild each mean gap independently using raw PWT paths and weights.
      for (k in seq_len(nrow(z))) {
        mat <- panels[[z$outcome[k]]]
        actual_minus_donors <- as.numeric(mat["ESP", ] - crossprod(w, mat[names(w), ]))
        expected <- mean(actual_minus_donors[colnames(mat) %in% target$post]) -
                    mean(actual_minus_donors[colnames(mat) %in% dat$pre])
        stopifnot(abs(z$estimate[k] - expected) < 1e-7)
      }
      # Verify the numerical sensitivity of both endpoints to the inner draws.
      q <- nrow(v$rows)
      half <- function(keep, side, prob) {
        apply(v$draws[keep, ix + side * q, drop = FALSE], 2, quantile, probs = prob)
      }
      first <- seq_len(sims / 2L)
      second <- first + sims / 2L
      half_intervals <- function(keep) {
        cbind(z$estimate - half(keep, 1L, .9875) - z$future_halfwidth,
              z$estimate - half(keep, 0L, .0125) + z$future_halfwidth)
      }
      a <- half_intervals(first)
      b <- half_intervals(second)
      tab <- data.frame(start, model, period, outcome = z$outcome,
        estimate = z$estimate, lower = z$lower, upper = z$upper,
        pre_rmspe = z$pre_rmspe, future_error_scale = z$sigma,
        active_donors = z$active_donors, failed_draw_share = z$failed_draw_share,
        max_half_difference_pct = apply(100 * abs(expm1(a) - expm1(b)), 1, max),
        both_halves_agree_on_zero = ((a[,1] <= 0 & a[,2] >= 0) ==
                                     (b[,1] <= 0 & b[,2] >= 0)))
      all_intervals[[paste(start, model, period)]] <- tab
    }
  }
}

results <- do.call(rbind, all_intervals)
folds <- fit_unit_folds(panels, as.character(1955:1975))
country <- unit_fold_intervals(panels, folds, lapply(windows, as.character))$intervals
country <- subset(country, method == "full_conformal")
pooled <- subset(results, start == 1955 & model == "common")
agreement <- merge(country, pooled, by.x = c("target", "outcome"),
                   by.y = c("period", "outcome"), suffixes = c(".country", ".scpi"))
stopifnot(nrow(agreement) == 6L, max(abs(agreement$estimate.country - agreement$estimate.scpi)) < 1e-7)
for (column in c("estimate", "lower", "upper")) {
  results[[paste0(column, "_pct")]] <- 100 * expm1(results[[column]])
  country[[paste0(column, "_pct")]] <- 100 * expm1(country[[column]])
}
write.csv(results, file.path(out_dir, "scpi_decades.csv"), row.names = FALSE)
write.csv(do.call(rbind, weight_rows), file.path(out_dir, "scpi_weights.csv"), row.names = FALSE)
write.csv(country, file.path(out_dir, "conformal_decades.csv"), row.names = FALSE)
# Change only the out-of-sample half-width. For the bias calculation,
# b = actual untreated log path minus its projection. Shift both bounds by -b.
sens <- pooled[pooled$outcome == "lnLP", c("period", "lower", "upper", "future_error_scale")]
increment <- (1 / sqrt(.025) - sqrt(2 * log(2 / .025))) * sens$future_error_scale
sens$chebyshev_lower_pct <- 100 * expm1(sens$lower - increment)
sens$chebyshev_upper_pct <- 100 * expm1(sens$upper + increment)
sens$bias_to_include_zero_log_points <- 100 * pmin(sens$upper, 0)
sens$scale_factor_to_include_zero <- 1 - pmin(sens$upper, 0) /
  (sqrt(2 * log(2 / .025)) * sens$future_error_scale)
write.csv(sens, file.path(out_dir, "employment_sensitivity.csv"), row.names = FALSE)
message("Saved ", nrow(results), " SCPI and ", nrow(country), " full conformal intervals.")
