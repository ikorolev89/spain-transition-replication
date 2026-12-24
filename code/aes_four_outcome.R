# Table A.3 and Figure A.1. Run from the root with make -f code/aes.mk age.
# Each specification fits one set of weights. The four-outcome loss matches
# log(Y/P), log(Y/L), log(L/W) and log(s), with W = P*s. Recover log(L/P)
# from the last two terms. Only the data files enter these calculations.
source("code/unit_conformal_helpers.R")
source("code/scpi_validation_helpers.R")
source("code/scpi_pair_helpers.R")

fit_age_models <- function(out) {
  panels <- unit_scm_data()
  units <- rownames(panels$lnLP)
  donors <- setdiff(units, "ESP")
  years <- colnames(panels$lnLP)
  age <- read.csv("data/wpp2024_working_age_share.csv")
  age_key <- paste(age$countrycode, age$year)
  expected <- as.vector(outer(units, years, paste))
  stopifnot(length(age_key) == length(expected), setequal(age_key, expected),
            all(age$share_15_64 > 0 & age$share_15_64 < 1))
  panels$lnShare <- matrix(log(age$share_15_64[match(expected, age_key)]),
                           length(units), dimnames = dimnames(panels$lnLP))
  panels$lnLW <- panels$lnLP - panels$lnShare
  specs <- list(baseline = c("lnGDP_pc","lnGDP_pw","lnLP"),
                four_outcome = c("lnGDP_pc","lnGDP_pw","lnLW","lnShare"))

  pre <- as.character(1955:1975)
  train <- as.character(1955:1970)
  holdout <- as.character(1971:1975)
  windows <- list("1976-1985" = as.character(1976:1985), "1986-1995" = as.character(1986:1995))
  fit_all <- function(matched, held, pre) {
    other <- setdiff(units, held)
    # The helper optimizes over all supplied series. Its three-column identity
    # diagnostic is specific to the baseline, so check both identities below.
    f <- fit_unit_scm(panels[matched], held, other, pre)
    # Predict omitted variables using the identical weights and centering.
    proj <- vapply(panels, function(x) {
      z <- x - rowMeans(x[, pre])
      mean(x[held, pre]) + as.numeric(crossprod(f$weights, z[other, ]))
    }, numeric(length(years)))
    rownames(proj) <- years
    gap <- vapply(panels, function(x) x[held, ], numeric(length(years))) - proj
    stopifnot(max(abs(proj[, matched] - f$prediction)) < 1e-10,
              max(abs(colMeans(gap[pre, ]))) < 1e-10,
              max(abs(gap[, "lnGDP_pc"] - gap[, "lnGDP_pw"] - gap[, "lnLP"])) < 1e-10,
              max(abs(gap[, "lnLP"] - gap[, "lnLW"] - gap[, "lnShare"])) < 1e-10)
    list(weights = f$weights, prediction = proj, residual = gap, scales = f$scales,
         kkt = f$diagnostics[["kkt"]])
  }

  # Represent the four-term loss in three independent coordinates. This
  # estimates one intercept per component while retaining the penalty on GDP
  # per capita. Supply the year-level covariance and decade vectors as in AES.
  scpi_decades <- function(spec, point, sims = 4000L, seed = 20261116L) {
    H <- rbind(lnGDP_pc = c(1, 1, 1), lnGDP_pw = c(0, 1, 0), lnLP = c(1, 0, 1),
               lnShare = c(0, 0, 1), lnLW = c(1, 0, 0))
    colnames(H) <- c("lnLW", "lnGDP_pw", "lnShare")
    if (spec == "baseline") H <- pair_H
    coords <- colnames(H)
    # Donor centering is fixed. Estimate Spain's intercepts around constants.
    ref <- c(lnLP = -1, lnGDP_pw = 11, lnShare = -0.5, lnLW = -0.5)[coords]
    df <- data.frame(countrycode = rep(units, each = length(years)),
                     year = rep(as.integer(years), length(units)))
    for (k in coords) {
      x <- panels[[k]]
      mu <- rowMeans(x[, pre])
      mu["ESP"] <- ref[k]
      df[[k]] <- as.vector(t(x - mu))
    }
    dd <- scpi::scdata(df, id.var = "countrycode", time.var = "year", outcome.var = coords[1],
      period.pre = as.integer(pre), period.post = 1976:1995, unit.tr = "ESP", unit.co = donors,
      features = coords, cov.adj = setNames(rep(list("constant"), length(coords)), coords),
      verbose = FALSE)
    feature <- function(x) vapply(strsplit(x, ".", fixed = TRUE), "[", "", 2L)
    fs <- feature(rownames(dd$A))
    stopifnot(identical(fs, rep(unique(fs), each = length(pre))),
              all(row_year(rownames(dd$A)) == as.integer(pre)))
    matched <- specs[[spec]]
    M <- H[matched, unique(fs), drop = FALSE] / point$scales[matched]
    V <- kronecker(crossprod(M), diag(length(pre)))
    f <- pair_precise_est(dd, V / mean(diag(V)))
    w <- f$est.results$w
    ids <- sub("^ESP[.]", "", names(w))
    active <- sum(w > 1e-6)
    weight_error <- max(abs(w - point$weights[ids]))
    stopifnot(weight_error < 1e-6, active == sum(point$weights > 1e-6))
    # One target vector per decade and outcome, including the derived outcome.
    meta <- expand.grid(outcome = rownames(H), period = names(windows), stringsAsFactors = FALSE)
    n <- nrow(meta)
    P <- matrix(0, n, ncol(f$data$Z), dimnames = list(paste0("ESP.", seq_len(n)), colnames(f$data$Z)))
    stopifnot(all(names(w) == colnames(P)[seq_along(w)]))
    cvars <- colnames(f$data$C)
    stopifnot(setequal(feature(cvars), coords))
    actual <- gap <- numeric(n)
    for (i in seq_len(n)) {
      k <- meta$outcome[i]
      t <- windows[[meta$period[i]]]
      x <- panels[[k]]
      P[i, names(w)] <- rowMeans(x[ids, t]) - rowMeans(x[ids, pre])
      P[i, cvars] <- H[k, feature(cvars)]
      actual[i] <- mean(x["ESP", t]) - sum(H[k, ] * ref)
      gap[i] <- mean(point$residual[t, k])
    }
    estimate_error <- max(abs(as.numeric(actual - P %*% f$est.results$b) - gap))
    stopifnot(estimate_error < 1e-7)
    g <- scpi_geometry(f, lag = 2L, sims = sims)
    stopifnot(g$covariance$df == active - 1 + length(coords))
    g$args$P.na <- P
    set.seed(seed)
    draws <- do.call(get("insampleUncertaintyGetDiag", asNamespace("scpi")), g$args)
    stopifnot(all(dim(draws) == c(sims, 2 * n)), all(is.finite(draws)))
    sigma <- sqrt(colSums(point$residual[pre, ]^2) / (length(pre) - active))
    hw <- sqrt(2 * log(2 / .025)) * sigma[meta$outcome]
    ends <- function(rows) {
      ql <- apply(draws[rows, seq_len(n)], 2, quantile, .0125)
      qu <- apply(draws[rows, n + seq_len(n)], 2, quantile, .9875)
      100 * expm1(cbind(lower = gap - qu - hw, upper = gap - ql + hw))
    }
    half <- seq_len(sims / 2)
    a <- ends(half)
    b <- ends(half + sims / 2)
    final <- ends(seq_len(sims))
    stopifnot(all(final[, 1] < final[, 2]))
    data.frame(spec, meta, gap_pct = 100 * expm1(gap),
      scpi_lower_pct = final[, 1], scpi_upper_pct = final[, 2],
      sigma = unname(sigma[meta$outcome]), active, sims, seed,
      max_endpoint_difference_halves = apply(abs(a - b), 1, max),
      halves_agree_on_zero = (a[, 1] <= 0 & a[, 2] >= 0) == (b[, 1] <= 0 & b[, 2] >= 0),
      weight_error, estimate_error, row.names = NULL)
  }

  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_csv <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  combine <- function(keys, fun) do.call(rbind, lapply(keys, fun))
  rms <- function(x) 100 * sqrt(colMeans(x^2))
  paths <- function(spec, fit, dates) {
    combine(names(panels), function(k) {
      raw <- panels[[k]]["ESP", dates]
      syn <- fit$prediction[dates, k]
      data.frame(spec, outcome = k, matched = k %in% specs[[spec]], year = as.integer(dates),
        actual = exp(raw), synthetic = exp(syn), gap_log_points = 100 * (raw - syn),
        gap_pct = 100 * expm1(raw - syn), row.names = NULL)
    })
  }

  # Spain and each donor take turns as the prediction target. Means, SDs and
  # weights are recomputed in every fold, including the shorter holdout fit.
  fits <- lapply(specs, function(terms) {
    setNames(lapply(units, function(u) fit_all(terms, u, pre)), units)
  })
  early <- lapply(specs, fit_all, held = "ESP", pre = train)
  models <- names(specs)
  annual <- combine(models, function(s) paths(s, fits[[s]]$ESP, years))
  test <- combine(models, function(s) paths(s, early[[s]], holdout))
  weights <- combine(models, function(s) {
    data.frame(spec = s, donor = donors, fit_1955_1975 = unname(fits[[s]]$ESP$weights),
               fit_1955_1970 = unname(early[[s]]$weights))
  })
  accuracy <- combine(models, function(s) {
    f <- fits[[s]]$ESP
    data.frame(spec = s, outcome = names(panels), matched = names(panels) %in% specs[[s]],
      donor_sd_log_points = 100 * f$scales[names(panels)],
      training_rmspe = rms(f$residual[pre, ]),
      holdout_rmspe = rms(early[[s]]$residual[holdout, ]), row.names = NULL)
  })

  # Full conformal inversion for each outcome and period. Spain is eligible
  # for the 23 other country fits. Take the absolute error of the decade mean.
  period_results <- function(s, period) {
    dates <- windows[[period]]
    fs <- fits[[s]]
    w <- vapply(fs[donors], function(f) f$weights[["ESP"]], 0.0)
    combine(names(panels), function(k) {
      residuals <- vapply(fs, function(f) mean(f$residual[dates, k]), 0.0)
      h <- residuals[["ESP"]]
      others <- residuals[donors]
      ci <- full_conformal_interval(h, others, w, alpha = .05)$interval
      actual <- exp(panels[[k]]["ESP", dates])
      predicted <- exp(fs$ESP$prediction[dates, k])
      data.frame(spec = s, period, outcome = k, gap_log_points = 100 * h, gap_pct = 100 * expm1(h),
        gap_per_100 = if (k %in% c("lnLP", "lnLW", "lnShare")) 100 * mean(actual - predicted) else NA_real_,
        conformal_lower_pct = 100 * expm1(ci[1]), conformal_upper_pct = 100 * expm1(ci[2]),
        p_zero = full_conformal_p(0, h, others, w), row.names = NULL)
    })
  }
  decades <- combine(models, function(s) combine(names(windows), function(p) period_results(s, p)))

  # Use the full fit on both sides of the comparison with 1975.
  composition <- combine(models, function(s) {
    e <- 100 * fits[[s]]$ESP$residual
    g <- rbind(e["1975", ], colMeans(e[windows[[1]], ]), colMeans(e[windows[[2]], ]))
    g <- rbind(g, g[2, ] - g[1, ])
    data.frame(spec = s, period = c("1975", names(windows), "1976-1985 minus 1975"),
      pc = g[, "lnGDP_pc"], pw = g[, "lnGDP_pw"], lp = g[, "lnLP"],
      lw = g[, "lnLW"], age = g[, "lnShare"], age_fraction_of_lp = g[, "lnShare"] / g[, "lnLP"],
      row.names = NULL)
  })
  stopifnot(max(abs(with(composition, pc - pw - lw - age))) < 1e-8,
            max(abs(with(composition, lp - lw - age))) < 1e-8)
  save_csv(weights, "weights")
  save_csv(accuracy, "prediction_errors")
  save_csv(annual, "annual")
  save_csv(test, "holdout")
  save_csv(composition, "decomposition_log_points")

  # Recompute marginal SCPI endpoints independently for each specification.
  sc <- combine(models, function(s) {
    message("Computing 4,000 SCPI draws for ", s)
    scpi_decades(s, fits[[s]]$ESP)
  })
  results <- merge(decades, sc[, c("spec", "period", "outcome", "scpi_lower_pct", "scpi_upper_pct")],
                   by = c("spec", "period", "outcome"), all.x = TRUE)
  stopifnot(nrow(results) == 20L,
            all(is.na(results$scpi_lower_pct) == (results$spec == "baseline" &
              results$outcome %in% c("lnShare", "lnLW"))))
  save_csv(sc, "scpi_diagnostics")
  save_csv(results, "decades")
  invisible(list(annual = annual, fits = fits, early = early, windows = windows,
                 decades = decades, sc = sc, results = results,
                 accuracy = accuracy, composition = composition))
}

if (sys.nframe() == 0L) fit_age_models("output/aes_revision/four_outcome")
