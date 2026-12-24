# Validation of the local scpi OECD implementation; no manuscript changes.
source("code/scpi_oecd_helpers.R")
load_scpi_library()

raw_oecd <- function() {
  dat <- oecd_scpi_data()
  for (o in dat$outcomes) for (u in unique(dat$df$countrycode)) {
    dat$df[dat$df$countrycode == u, o] <- dat$df[dat$df$countrycode == u, o] +
      dat$centers$center[dat$centers$countrycode == u & dat$centers$outcome == o]
  }
  dat$df <- dat$df[order(dat$df$countrycode, dat$df$year), ]
  dat
}

validation_data <- function(raw, pre, post) {
  dat <- raw
  dat$pre <- pre; dat$post <- post
  dat$reference <- c(lnGDP_pc = 10, lnGDP_pw = 11, lnLP = -1)
  dat$centers <- list()
  for (o in dat$outcomes) {
    D <- sapply(dat$donors, function(u) raw$df[raw$df$countrycode == u & raw$df$year %in% pre, o])
    stopifnot(nrow(D) == length(pre))
    dat$scales[o] <- sd(as.vector(sweep(D, 2, colMeans(D))))
    for (u in c(dat$donors, "ESP")) {
      center <- if (u == "ESP") dat$reference[o] else
        mean(raw$df[raw$df$countrycode == u & raw$df$year %in% pre, o])
      dat$df[dat$df$countrycode == u, o] <- raw$df[raw$df$countrycode == u, o] - center
      dat$centers[[paste(u, o)]] <- center
    }
  }
  dat
}

validation_templates <- function(dat) {
  fits <- list(common = make_scpi_fit(dat, "common", "lnLP", TRUE, dat$pre, dat$post))
  for (o in dat$outcomes) fits[[paste0("separate_", o)]] <-
    make_scpi_fit(dat, "separate", o, FALSE, dat$pre, dat$post)
  fits
}

# Fixed-design QP cache: every simulation refits weights and intercepts. The
# cached Hessian depends only on the fixed donor paths and training window.
qp_updater <- function(template) {
  Z <- as.matrix(template$data$Z)
  V <- as.matrix(template$est.results$V)
  J <- template$data$specs$J; p <- ncol(Z)
  cons <- rbind(c(rep(1, J), rep(0, p - J)), cbind(diag(J), matrix(0, J, p - J)))
  solver <- osqp::osqp(P = Matrix::forceSymmetric(Matrix::Matrix(2 * crossprod(Z, V %*% Z), sparse = TRUE)),
    q = rep(0, p), A = Matrix::Matrix(cons, sparse = TRUE), l = c(1, rep(0, J)),
    u = c(1, rep(1, J)), pars = osqp::osqpSettings(verbose = FALSE,
      eps_abs = 1e-9, eps_rel = 1e-9, max_iter = 100000L, polishing = TRUE))
  feats <- vapply(strsplit(rownames(template$data$A), "\\."), `[`, "", 2L)
  yrs <- row_year(rownames(template$data$A))
  outcome <- template$data$specs$outcome.var
  function(Y, years) {
    fit <- template
    y <- Y[cbind(match(yrs, years), match(feats, colnames(Y)))]
    solver@Update(q = as.numeric(-2 * crossprod(Z, V %*% y)))
    sol <- solver@Solve()
    if (sol$info$status_val != 1L) stop("Point QP failed: ", sol$info$status)
    beta <- setNames(as.numeric(sol$x), colnames(Z))
    stopifnot(abs(sum(beta[1:J]) - 1) < 2e-6, min(beta[1:J]) > -2e-6)
    fit$data$A[, 1] <- y
    fit$data$Y.pre[, 1] <- Y[match(fit$data$specs$period.pre, years), outcome]
    fit$data$Y.post[, 1] <- Y[match(fit$data$specs$period.post, years), outcome]
    fit$est.results$b <- beta
    fit$est.results$w <- beta[seq_len(J)]
    fit$est.results$r <- beta[-seq_len(J)]
    fit$est.results$A.hat <- Z %*% beta
    fit$est.results$res <- fit$data$A - fit$est.results$A.hat
    fit$est.results$Y.pre.fit <- fit$est.results$A.hat[seq_along(fit$data$specs$period.pre), , drop = FALSE]
    rownames(fit$est.results$Y.pre.fit) <- rownames(fit$data$Y.pre)
    fit$est.results$Y.post.fit <- fit$data$P %*% beta
    fit
  }
}

treated_matrix <- function(dat, years = c(dat$pre, dat$post)) {
  x <- dat$df[dat$df$countrycode == "ESP", ]
  ans <- as.matrix(x[match(years, x$year), dat$outcomes])
  rownames(ans) <- years
  ans
}

prediction_design <- function(fit, dat, outcome, years) {
  P <- matrix(0, length(years), ncol(fit$data$Z),
              dimnames = list(paste0("ESP.", years), colnames(fit$data$Z)))
  donors <- substring(names(fit$est.results$w), 5L)
  for (j in seq_along(donors)) {
    z <- dat$df[dat$df$countrycode == donors[j], ]
    P[, j] <- z[match(years, z$year), outcome]
  }
  covnames <- colnames(fit$data$C)
  if (fit$data$specs$M == 1L) {
    P[, covnames] <- 1
  } else {
    # Common model uses LP and GDP/worker with two feature intercepts.
    inc <- if (outcome == "lnGDP_pc") c("lnLP", "lnGDP_pw") else outcome
    for (o in inc) P[, grep(paste0(".", o, "."), colnames(P), fixed = TRUE)] <- 1
  }
  P
}

make_targets <- function(fit, dat, mode = "annual") {
  outs <- if (fit$data$specs$M > 1L) dat$outcomes else fit$data$specs$outcome.var
  Ps <- list(); rows <- list(); k <- 0L
  for (o in outs) {
    P <- prediction_design(fit, dat, o, dat$post)
    sel <- if (mode == "annual") seq_along(dat$post) else length(dat$post)
    for (i in sel) {
      k <- k + 1L; Ps[[k]] <- P[i, , drop = FALSE]
      rows[[k]] <- data.frame(outcome = o, target = as.character(dat$post[i]), index = i, average = FALSE)
    }
    if (length(dat$post) > 1L) {
      k <- k + 1L; Ps[[k]] <- matrix(colMeans(P), 1, ncol(P), dimnames = list(NULL, colnames(P)))
      rows[[k]] <- data.frame(outcome = o, target = "average", index = NA_integer_, average = TRUE)
    }
  }
  PP <- do.call(rbind, Ps); rownames(PP) <- paste0("ESP.", seq_len(nrow(PP)))
  list(P = PP, meta = do.call(rbind, rows))
}

# Capture the package's prepared geometry immediately before simulation. This
# retains its constraint selection and score construction without computing unused
# annual targets or its separate prediction-error models.
scpi_geometry <- function(fit, lag = 2L, sims = 500L) {
  ns <- asNamespace("scpi")
  env <- new.env(parent = ns)
  fun <- get("scpi", ns); environment(fun) <- env
  if (is.na(parallel::detectCores(logical = TRUE))) {
    body(fun) <- parse(text = gsub("parallel::detectCores(logical = TRUE)", "1L",
      paste(deparse(body(fun)), collapse = "\n"), fixed = TRUE))[[1]]
  }
  covariance <- NULL
  env$u.sigma.est <- function(u.mean, u.sigma, res, Z, V, index, TT, df) {
    ans <- year_hac_covariance(res - u.mean, row_year(rownames(Z)), Z, V, df,
                              redundant = 0L, lag = lag)
    covariance <<- ans
    ans
  }
  capture <- function(...) {
    args <- list(...)
    if (!is.null(args$KMI)) {args$KM <- args$KMI; args$KMI <- NULL}
    args$sc.effect <- "unit-time"
    stop(structure(list(message = "geometry captured", call = NULL, args = args),
                   class = c("scpi_geometry_ready", "error", "condition")))
  }
  env$insampleUncertaintyGetDiag <- function(Z.na, V.na, P.na, beta, Sigma.root, J, KM, I,
    w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose, w.lb.est, w.ub.est, sc.effect)
    capture(Z.na = Z.na, V.na = V.na, P.na = P.na, beta = beta, Sigma.root = Sigma.root,
      J = J, KM = KM, I = I, w.constr.inf = w.constr.inf, Q.star = Q.star,
      Q2.star = Q2.star, lb = lb, TT = TT, sims = sims, cores = cores, verbose = verbose,
      w.lb.est = w.lb.est, w.ub.est = w.ub.est, sc.effect = sc.effect)
  env$insampleUncertaintyGet <- function(Z.na, V.na, P.na, beta, Sigma.root, J, KMI, I,
    w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose, w.lb.est, w.ub.est)
    capture(Z.na = Z.na, V.na = V.na, P.na = P.na, beta = beta, Sigma.root = Sigma.root,
      J = J, KMI = KMI, I = I, w.constr.inf = w.constr.inf, Q.star = Q.star,
      Q2.star = Q2.star, lb = lb, TT = TT, sims = sims, cores = cores, verbose = verbose,
      w.lb.est = w.lb.est, w.ub.est = w.ub.est)
  args <- tryCatch(fun(fit, u.order = 0L, e.order = 0L, u.alpha = .025, e.alpha = .025,
    e.method = "gaussian", sims = sims, cores = 1L, verbose = FALSE),
    scpi_geometry_ready = function(e) e$args)
  stopifnot(is.list(args), !is.null(args$Sigma.root))
  list(args = args, covariance = covariance)
}

validation_intervals <- function(fit, dat, Y, sims = 500L, seed = 123L,
                                  mode = "annual", lag = 2L, keep_draws = FALSE) {
  tg <- make_targets(fit, dat, mode)
  geo <- scpi_geometry(fit, lag, sims)
  geo$args$P.na <- tg$P
  set.seed(seed)
  draws <- do.call(get("insampleUncertaintyGetDiag", asNamespace("scpi")), geo$args)
  n <- nrow(tg$P)
  wl <- apply(draws[, seq_len(n), drop = FALSE], 2, quantile, .0125, na.rm = TRUE)
  wu <- apply(draws[, n + seq_len(n), drop = FALSE], 2, quantile, .9875, na.rm = TRUE)
  fail <- colMeans(!is.finite(draws))
  pred <- as.numeric(tg$P %*% fit$est.results$b)
  active <- sum(fit$est.results$w > 1e-6)
  stopifnot(length(dat$pre) > active)
  rows <- tg$meta
  rows$predicted <- pred; rows$weight_lower <- wl; rows$weight_upper <- wu
  rows$failed_draw_share <- pmax(fail[seq_len(n)], fail[n + seq_len(n)])
  rows$active_donors <- active
  rows$mean_pre <- rows$pre_rmspe <- rows$sigma <- NA_real_
  for (o in unique(rows$outcome)) {
    P0 <- prediction_design(fit, dat, o, dat$pre)
    r <- Y[as.character(dat$pre), o] - as.numeric(P0 %*% fit$est.results$b)
    ix <- rows$outcome == o
    rows$mean_pre[ix] <- mean(r)
    rows$pre_rmspe[ix] <- sqrt(mean(r^2))
    rows$sigma[ix] <- sqrt(sum(r^2) / (length(r) - active))
  }
  rows$actual <- vapply(seq_len(n), function(i) {
    y <- Y[as.character(dat$post), rows$outcome[i]]
    if (rows$average[i]) mean(y) else y[rows$index[i]]
  }, numeric(1))
  rows$estimate <- rows$actual - pred
  rows$lower_in_sample <- rows$estimate - wu
  rows$upper_in_sample <- rows$estimate - wl
  rows$future_halfwidth <- sqrt(2 * log(2 / .025)) * rows$sigma
  rows$lower <- rows$lower_in_sample - rows$future_halfwidth
  rows$upper <- rows$upper_in_sample + rows$future_halfwidth
  rows$covered_zero <- rows$lower <= 0 & rows$upper >= 0
  list(rows = rows, draws = if (keep_draws) draws else NULL,
       covariance = geo$covariance)
}

wilson_interval <- function(k, n, level = .95) {
  z <- qnorm((1 + level) / 2); p <- k / n
  center <- (p + z^2 / (2*n)) / (1 + z^2/n)
  half <- z / (1 + z^2/n) * sqrt(p*(1-p)/n + z^2/(4*n^2))
  c(lower = center - half, upper = center + half)
}

validation_point_rows <- function(fit, dat, Y) {
  tg <- make_targets(fit, dat, "annual")
  z <- tg$meta
  z$predicted <- as.numeric(tg$P %*% fit$est.results$b)
  z$actual <- vapply(seq_len(nrow(z)), function(i) {
    a <- Y[as.character(dat$post), z$outcome[i]]
    if (z$average[i]) mean(a) else a[z$index[i]]
  }, numeric(1))
  z$estimate <- z$actual - z$predicted
  z$active_donors <- sum(fit$est.results$w > 1e-6)
  z$mean_pre <- z$pre_rmspe <- NA_real_
  for (o in unique(z$outcome)) {
    r <- Y[as.character(dat$pre), o] -
      as.numeric(prediction_design(fit, dat, o, dat$pre) %*% fit$est.results$b)
    z$mean_pre[z$outcome == o] <- mean(r)
    z$pre_rmspe[z$outcome == o] <- sqrt(mean(r^2))
  }
  for (nm in c("sigma", "weight_lower", "weight_upper", "lower_in_sample", "upper_in_sample",
               "future_halfwidth", "lower", "upper", "failed_draw_share")) z[[nm]] <- NA_real_
  z$covered_zero <- NA
  z
}
