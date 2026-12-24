# Exploratory scpi inference for the existing OECD specification.
# No installed package is modified. Local function environments supply covariance
# estimates and retain simulated extrema for a genuine average-effect target.

load_scpi_library <- function() {
  lib <- Sys.getenv("SCPI_LIBRARY", "")
  if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
  stopifnot(requireNamespace("scpi", quietly = TRUE),
            as.character(utils::packageVersion("scpi")) == "4.0.1")
}

oecd_scpi_data <- function(treated_reference = NULL) {
  codes <- c("AUS", "AUT", "BEL", "CAN", "DNK", "FIN", "FRA", "DEU", "ISL",
             "IRL", "ITA", "JPN", "LUX", "MEX", "NLD", "NZL", "NOR", "KOR",
             "SWE", "CHE", "TUR", "GBR", "USA", "ESP")
  d <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
  d <- d[d$year >= 1955 & d$year <= 2000 & d$countrycode %in% codes,
         c("countrycode", "country", "year", "rgdpna", "emp", "pop")]
  d$lnGDP_pc <- log(d$rgdpna / d$pop)
  d$lnGDP_pw <- log(d$rgdpna / d$emp)
  d$lnLP <- log(d$emp / d$pop)
  outs <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
  stopifnot(nrow(d) == 24 * 46, !anyNA(d[, outs]),
            max(abs(d$lnGDP_pc - d$lnGDP_pw - d$lnLP)) < 1e-12)
  donors <- sort(setdiff(codes, "ESP"))
  sds <- vapply(outs, function(o) {
    x <- do.call(rbind, lapply(donors, function(u) {
      z <- d[d$countrycode == u & d$year <= 1975, ]
      z <- z[order(z$year), ]
      z[[o]] - mean(z[[o]])
    }))
    sd(as.vector(x))
  }, numeric(1))
  # Center donors by their own pre-treatment means, a fixed-design change of
  # coordinates. Center treated outcomes by one FIXED constant (first observed
  # value), and estimate feature intercepts. Treated mean uncertainty is retained.
  centers <- do.call(rbind, lapply(sort(codes), function(u) {
    x <- d[d$countrycode == u & d$year <= 1975, ]
    data.frame(countrycode = u, outcome = outs,
               center = vapply(outs, function(o) {
                 if (u == "ESP") {
                   if (is.null(treated_reference)) x[[o]][which.min(x$year)] else treated_reference[[o]]
                 } else mean(x[[o]])
               }, numeric(1)))
  }))
  for (o in outs) for (u in codes) {
    d[d$countrycode == u, o] <- d[d$countrycode == u, o] -
      centers$center[centers$countrycode == u & centers$outcome == o]
  }
  list(df = d, donors = donors, outcomes = outs, scales = sds, centers = centers)
}

make_scpi_fit <- function(dat, method, outcome, two_features = FALSE,
                          period.pre = 1955:1975, period.post = 1976:1986) {
  features <- if (method == "separate") outcome else dat$outcomes
  if (two_features && method == "common") {
    features <- if (outcome == "lnGDP_pc") c("lnGDP_pc", "lnLP") else c("lnGDP_pw", "lnLP")
  }
  dd <- scpi::scdata(dat$df, id.var = "countrycode", time.var = "year",
                     outcome.var = outcome, period.pre = period.pre,
                     period.post = period.post, unit.tr = "ESP", unit.co = dat$donors,
                     features = features, cov.adj = setNames(rep(list("constant"), length(features)), features),
                     verbose = FALSE)
  # scdata puts the target outcome first. Derive V from the actual row labels.
  row.features <- vapply(strsplit(rownames(dd$B), "\\."), `[`, "", 2L)
  if (method == "separate") {
    V <- diag(nrow(dd$B))
  } else if (!two_features) {
    V <- diag(1 / dat$scales[row.features]^2)
    V <- V / mean(diag(V)) # irrelevant scalar, improves numerical conditioning
  } else {
    # Exact two-coordinate version of the original THREE-outcome loss.
    fs <- unique(row.features)
    H <- if ("lnGDP_pc" %in% fs) {
      rbind(lnGDP_pc = c(1, 0), lnGDP_pw = c(1, -1), lnLP = c(0, 1))
    } else {
      rbind(lnGDP_pc = c(1, 1), lnGDP_pw = c(1, 0), lnLP = c(0, 1))
    }
    colnames(H) <- if ("lnGDP_pc" %in% fs) c("lnGDP_pc", "lnLP") else c("lnGDP_pw", "lnLP")
    H <- H[, fs, drop = FALSE]
    W <- crossprod(H, diag(1 / dat$scales^2) %*% H)
    V <- kronecker(W, diag(length(period.pre)))
    V <- V / mean(diag(V))
  }
  # Tighten only the point-estimation solver's numerical tolerances: default
  # tolerances leave small positive weights that distort active-set counts.
  ns <- asNamespace("scpi")
  est <- get("scest", ns)
  env <- new.env(parent = ns)
  env$b.est <- get("b.est", ns)
  txt <- paste(deparse(body(env$b.est), width.cutoff = 500L), collapse = "\n")
  needle <- "num_iter = 100000L, verbose = FALSE"
  stopifnot(grepl(needle, txt, fixed = TRUE))
  body(env$b.est) <- parse(text = gsub(needle,
    "num_iter = 100000L, verbose = FALSE, tol_gap_abs = 1e-12, tol_gap_rel = 1e-12, tol_feas = 1e-12",
    txt, fixed = TRUE))[[1]]
  environment(est) <- env
  est(dd, w.constr = list(name = "simplex"), V.mat = V)
}

row_year <- function(x) as.integer(sub(".*\\.", "", x))

# Bartlett kernel on YEAR differences. All within-year cross-outcome residual
# products are retained, including the exact accounting dependence.
year_hac_covariance <- function(residual, years, Z, V, df, redundant = 0L, lag = 2L) {
  n <- length(residual)
  nt <- length(unique(years))
  df.effective <- df - redundant
  stopifnot(nt > df.effective, lag >= 0L)
  correction <- nt / (nt - df.effective)
  K <- pmax(1 - abs(outer(years, years, "-")) / (lag + 1), 0)
  Omega <- tcrossprod(as.numeric(residual)) * K * correction
  S <- crossprod(as.matrix(Z), as.matrix(V) %*% Omega %*% as.matrix(V) %*% as.matrix(Z)) / n^2
  S <- (S + t(S)) / 2
  list(Omega = Omega, Sigma = S, correction = correction, df = df.effective)
}

scpi_with_covariance <- function(fit, covariance = "HC1", lag = 2L,
                                 sims = 2000L, seed = 20261030L,
                                 e.order = 0L, u.order = 0L) {
  ns <- asNamespace("scpi")
  env <- new.env(parent = ns)
  captured <- new.env(parent = emptyenv())
  fun <- get("scpi", ns)
  # detectCores() is NA in the desktop sandbox. This routine intentionally runs
  # serially; replace only the hardware-detection expression in the local copy.
  if (is.na(parallel::detectCores(logical = TRUE))) {
    txt <- paste(deparse(body(fun)), collapse = "\n")
    needle <- "parallel::detectCores(logical = TRUE)"
    stopifnot(length(gregexpr(needle, txt, fixed = TRUE)[[1]]) == 2L)
    body(fun) <- parse(text = gsub(needle, "1L", txt, fixed = TRUE))[[1]]
  }
  environment(fun) <- env
  if (covariance == "year_hac") {
    env$u.sigma.est <- function(u.mean, u.sigma, res, Z, V, index, TT, df) {
      # Three features have only two nonredundant intercepts by the identity.
      redundant <- as.integer(fit$data$specs$M == 3L)
      ans <- year_hac_covariance(res - u.mean, row_year(rownames(Z)), Z, V,
                                df, redundant, lag)
      captured$covariance <- ans
      ans
    }
  }
  # Save additional extrema for the average P vector, NOT averaged annual limits.
  # This leaves all eleven annual optimization problems unchanged.
  orig_diag <- get("insampleUncertaintyGetDiag", ns)
  env$insampleUncertaintyGetDiag <- function(Z.na, V.na, P.na, beta, Sigma.root,
        J, KM, I, w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose,
        w.lb.est, w.ub.est, sc.effect) {
    stopifnot(I == 1L, sc.effect == "unit-time")
    n <- nrow(P.na)
    P.aug <- rbind(P.na, colMeans(as.matrix(P.na)))
    rownames(P.aug)[n + 1L] <- "ESP.9999"
    vals <- orig_diag(Z.na, V.na, P.aug, beta, Sigma.root, J, KM, I,
                     w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores,
                     verbose, w.lb.est, w.ub.est, sc.effect)
    captured$draws <- vals
    vals[, c(seq_len(n), n + 1L + seq_len(n)), drop = FALSE]
  }
  # The single-unit solver is mathematically valid for a non-diagonal V as well.
  # It computes Q = Z'VZ/TT, so the equivalent two-feature objective is supported.
  env$insampleUncertaintyGet <- function(Z.na, V.na, P.na, beta, Sigma.root, J,
       KMI, I, w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose,
       w.lb.est, w.ub.est) {
    env$insampleUncertaintyGetDiag(Z.na, V.na, P.na, beta, Sigma.root, J, KMI, I,
       w.constr.inf, Q.star, Q2.star, lb, TT, sims, cores, verbose,
       w.lb.est, w.ub.est, "unit-time")
  }
  set.seed(seed)
  ans <- fun(fit, u.sigma = "HC1", u.missp = TRUE,
             u.order = u.order, e.order = e.order, e.method = "all",
             u.alpha = .025, e.alpha = .025, sims = sims,
             cores = 1L, verbose = FALSE)
  ans$adaptation <- list(covariance = covariance, lag = lag,
                        draws = captured$draws, covariance_details = captured$covariance,
                        seed = seed, stationary_marginal_error = e.order == 0L)
  ans
}
