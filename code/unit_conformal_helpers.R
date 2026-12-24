# Unit-level conformal inference for the three-outcome, intercept-adjusted SCM.
# Liu and Xu (2026), arXiv:2611.19209v1, Algorithms 1-2 / equations A22-A41.
# Each prediction rule learns weights, means, and donor SDs from pre-periods only.

unit_scm_data <- function() {
  codes <- sort(c("AUS", "AUT", "BEL", "CAN", "DNK", "FIN", "FRA", "DEU",
    "ISL", "IRL", "ITA", "JPN", "LUX", "MEX", "NLD", "NZL", "NOR", "KOR",
    "SWE", "CHE", "TUR", "GBR", "USA", "ESP"))
  d <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
  d <- d[d$countrycode %in% codes & d$year >= 1955 & d$year <= 2000, ]
  d$lnGDP_pc <- log(d$rgdpna / d$pop)
  d$lnGDP_pw <- log(d$rgdpna / d$emp)
  d$lnLP <- log(d$emp / d$pop)
  outcomes <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
  panels <- setNames(lapply(outcomes, function(o) {
    x <- t(vapply(codes, function(u) {
      z <- d[d$countrycode == u, ]; z <- z[order(z$year), ]
      stopifnot(identical(as.integer(z$year), 1955:2000))
      z[[o]]
    }, numeric(46)))
    dimnames(x) <- list(codes, as.character(1955:2000)); x
  }), outcomes)
  stopifnot(!anyNA(unlist(panels)),
    max(abs(panels[[1]] - panels[[2]] - panels[[3]])) < 1e-12)
  panels
}

fit_unit_scm <- function(panels, held, donors, pre) {
  stopifnot(length(held) == 1L, !held %in% donors, length(donors) >= 2L,
    length(pre) >= 2L, !anyDuplicated(donors))
  n <- length(donors); nt <- length(pre)
  means <- lapply(panels, function(x) rowMeans(x[, pre, drop = FALSE]))
  dm <- Map(function(x, mu) x[, pre, drop = FALSE] - mu, panels, means)
  scales <- vapply(dm, function(x) sd(as.vector(x[donors, , drop = FALSE])), numeric(1))
  stopifnot(all(is.finite(scales)), all(scales > 0))
  designs <- lapply(seq_along(dm), function(k) {
    x <- t(dm[[k]][donors, , drop = FALSE])
    sweep(x, 1L, rowMeans(x), "-") / (scales[k] * sqrt(nt))
  })
  ys <- lapply(seq_along(dm), function(k) {
    (dm[[k]][held, ] - colMeans(dm[[k]][donors, , drop = FALSE])) /
      (scales[k] * sqrt(nt))
  })
  X <- do.call(rbind, designs); y <- unlist(ys, use.names = FALSE)
  P <- crossprod(X); q <- -as.numeric(crossprod(X, y))
  # Uniqueness on the simplex's affine hull. No ridge changes the baseline loss.
  tangent <- qr.Q(qr(contr.helmert(n)))
  mineig <- min(eigen(crossprod(tangent, P %*% tangent), symmetric = TRUE,
                     only.values = TRUE)$values)
  if (mineig < 1e-12) stop("SCM objective not strictly convex on the simplex: ", held)
  model <- osqp::osqp(P = Matrix::forceSymmetric(Matrix::Matrix(P, sparse = TRUE)),
    q = q, A = Matrix::Matrix(rbind(rep(1, n), diag(n)), sparse = TRUE),
    l = c(1, rep(0, n)), u = c(1, rep(1, n)),
    pars = osqp::osqpSettings(verbose = FALSE, eps_abs = 1e-10, eps_rel = 1e-10,
      max_iter = 200000L, polishing = TRUE))
  sol <- model@Solve()
  if (sol$info$status_val != 1L) stop("OSQP did not solve: ", sol$info$status)
  raw_w <- sol$x
  if (max(abs(sum(raw_w) - 1), -min(raw_w)) > 1e-7) stop("Infeasible weights")
  w <- pmax(raw_w, 0); w <- w / sum(w); names(w) <- donors
  grad <- as.numeric(P %*% w) + q
  active <- w > 1e-7; lambda <- mean(grad[active])
  kkt <- max(abs(grad[active] - lambda), pmax(lambda - grad[!active], 0), 0)
  if (kkt > 2e-7) stop("SCM KKT check failed")
  intercept <- vapply(means, function(mu) mu[held] - sum(w * mu[donors]), numeric(1))
  predictions <- vapply(seq_along(panels), function(k) {
    as.numeric(intercept[k] + crossprod(w, panels[[k]][donors, , drop = FALSE]))
  }, numeric(ncol(panels[[1]])))
  dimnames(predictions) <- list(colnames(panels[[1]]), names(panels))
  residuals <- vapply(seq_along(panels), function(k) panels[[k]][held, ] - predictions[, k],
                     numeric(nrow(predictions)))
  dimnames(residuals) <- dimnames(predictions)
  list(held = held, donors = donors, pre = pre, weights = w, intercept = intercept,
       scales = scales, prediction = predictions, residual = residuals,
       diagnostics = c(kkt = kkt, min_tangent_eigenvalue = mineig,
         simplex_cleanup = max(abs(w - raw_w)),
         identity_error = max(abs(predictions[, 1] - predictions[, 2] - predictions[, 3]))))
}

# Each control inequality |r_j + w_j c| >= |h - c| defines an interval containing h.
# Invert by order statistics of its exact endpoints, without a candidate grid.
full_conformal_interval <- function(h, r, w, alpha = .05) {
  stopifnot(length(r) == length(w), all(w >= 0), all(w <= 1),
            all(is.finite(c(h, r, w))), alpha >= 0, alpha < 1)
  n <- length(r) + 1L; m <- floor(alpha * n + 1e-12)
  z <- r + w * h
  a <- -z / (1 + w)
  b <- ifelse(w < 1, z / (1 - w), ifelse(z > 0, Inf, ifelse(z < 0, -Inf, 0)))
  lower <- h + pmin(a, b); upper <- h + pmax(a, b)
  flat <- w == 1 & z == 0
  lower[flat] <- -Inf; upper[flat] <- Inf
  interval <- if (m == 0L) c(-Inf, Inf) else
    c(sort(lower)[m], sort(upper, decreasing = TRUE)[m])
  names(interval) <- c("lower", "upper")
  list(interval = interval, donor_lower = lower, donor_upper = upper,
       threshold = m, guaranteed_coverage = 1 - m / n, n = n)
}

full_conformal_p <- function(c, h, r, w, tol = 1e-10) {
  # Conservative tolerance for ties; interval endpoint algebra itself is exact.
  mean(c(TRUE, abs(r + w * c) >= abs(h - c) - tol))
}

jackknife_plus_interval <- function(actual, predictions, donor_residuals, alpha = .05) {
  stopifnot(length(predictions) == length(donor_residuals),
            all(is.finite(c(actual, predictions, donor_residuals))), alpha >= 0, alpha < 1)
  n <- length(predictions) + 1L
  candidates <- 0:floor(n / 2)
  q <- max(candidates[pmax(2 * candidates - 1, 0) <= alpha * n + 1e-12])
  a <- predictions - abs(donor_residuals); b <- predictions + abs(donor_residuals)
  interval <- if (q == 0L) c(-Inf, Inf) else
    c(actual - sort(b)[n - q], actual - sort(a)[q])
  names(interval) <- c("lower", "upper")
  list(interval = interval, a = a, b = b, q = q, n = n,
       guaranteed_coverage = 1 - max(2 * q - 1, 0) / n)
}

jackknife_plus_p <- function(candidate, actual, a, b, tol = 1e-10) {
  y <- actual - candidate; n <- length(a) + 1L
  m <- max(sum(y < a - tol), sum(y > b + tol))
  min(1, (2 * (n - m) - 1) / n)
}

fit_unit_folds <- function(panels, pre, treated = "ESP") {
  units <- rownames(panels[[1]]); donors <- setdiff(units, treated)
  singleton <- setNames(lapply(units, function(u)
    fit_unit_scm(panels, u, setdiff(units, u), pre)), units)
  pairs <- setNames(lapply(donors, function(u) {
    training <- setdiff(donors, u)
    list(treated = fit_unit_scm(panels, treated, training, pre),
         control = fit_unit_scm(panels, u, training, pre))
  }), donors)
  list(singleton = singleton, pairs = pairs, pre = pre, treated = treated)
}

unit_fold_intervals <- function(panels, folds, targets, alpha = .05) {
  treated <- folds$treated; controls <- names(folds$pairs)
  outcomes <- names(panels); output <- scores <- list()
  for (k in outcomes) for (target in names(targets)) {
    dates <- targets[[target]]
    actual <- mean(panels[[k]][treated, dates])
    h <- mean(folds$singleton[[treated]]$residual[dates, k])
    r <- vapply(controls, function(u) mean(folds$singleton[[u]]$residual[dates, k]), numeric(1))
    w <- vapply(controls, function(u) folds$singleton[[u]]$weights[treated], numeric(1))
    fc <- full_conformal_interval(h, r, w, alpha)
    pj <- vapply(folds$pairs, function(f) mean(f$treated$prediction[dates, k]), numeric(1))
    ej <- vapply(folds$pairs, function(f) mean(f$control$residual[dates, k]), numeric(1))
    jp <- jackknife_plus_interval(actual, pj, ej, alpha)
    for (method in c("full_conformal", "jackknife_plus")) {
      ans <- if (method == "full_conformal") fc else jp
      output[[length(output) + 1L]] <- data.frame(method, outcome = k, target,
        estimate = h, lower = ans$interval[1], upper = ans$interval[2],
        nominal = 1 - alpha, conditional_coverage_bound = ans$guaranteed_coverage,
        rank_calibration = if (method == "full_conformal") fc$threshold else jp$q,
        p_zero = if (method == "full_conformal") full_conformal_p(0, h, r, w) else
          jackknife_plus_p(0, actual, jp$a, jp$b), row.names = NULL)
    }
    scores[[length(scores) + 1L]] <- data.frame(outcome = k, target, donor = controls,
      treated_effect = h, singleton_residual = r, weight_on_spain = w,
      fc_donor_lower = fc$donor_lower, fc_donor_upper = fc$donor_upper,
      pair_spain_prediction = pj, pair_control_residual = ej,
      jp_effect_lower = actual - jp$b, jp_effect_upper = actual - jp$a,
      row.names = NULL)
  }
  list(intervals = do.call(rbind, output), scores = do.call(rbind, scores))
}
