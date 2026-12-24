# Table A.1: add Greece or Portugal separately to the 23 OECD donors.
# After aes_design.R, run Rscript --vanilla code/aes_added_donor_intervals.R [workers].
source("code/scpi_validation_helpers.R")
dest <- "output/aes_revision"
roster <- read.csv(file.path(dest, "donor_roster.csv"))
paths <- read.csv(file.path(dest, "alternative_paths.csv"))
extra <- c(oecd_plus_greece = "GRC", oecd_plus_portugal = "PRT")
baseline <- roster$code[roster$pool == "oecd"]
years <- 1955:1995
pre <- 1955:1975
windows <- list("1976-1985" = 1976:1985, "1986-1995" = 1986:1995)
outcomes <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
sims <- 4000L
workers <- as.integer(c(commandArgs(trailingOnly = TRUE), "1")[1])
stopifnot(length(baseline) == 23L, is.finite(workers), workers >= 1L)
pwt <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))

# Use precisely the same fitting window, loss and interval procedure as for
# the expanded regional pool. Check weights and annual gaps against aes_design.R.
models <- lapply(names(extra), function(id) {
  ref <- subset(roster, pool == id)
  donors <- sort(ref$code)
  units <- sort(c("ESP", donors))
  d <- subset(pwt, countrycode %in% units & year %in% years,
              select = c(countrycode, year, rgdpna, pop, emp))
  d <- d[order(d$countrycode, d$year), ]
  d$lnGDP_pc <- log(d$rgdpna / d$pop)
  d$lnGDP_pw <- log(d$rgdpna / d$emp)
  d$lnLP <- log(d$emp / d$pop)
  stopifnot(length(donors) == 24L, setequal(donors, c(baseline, extra[[id]])),
            !anyDuplicated(units), identical(d$countrycode, rep(units, each = length(years))),
            identical(as.integer(d$year), rep(years, length(units))),
            max(abs(d$lnGDP_pc - d$lnGDP_pw - d$lnLP)) < 1e-12)
  raw <- list(df = d, donors = donors, outcomes = outcomes, scales = setNames(numeric(3), outcomes))
  dat <- validation_data(raw, pre, 1976:1995)
  fit <- make_scpi_fit(dat, "common", "lnLP", TRUE, pre, dat$post)
  w <- fit$est.results$w
  weight_error <- max(abs(as.numeric(w) - ref$weight[match(substring(names(w), 5L), ref$code)]))
  Y <- treated_matrix(dat)
  gap_error <- max(vapply(outcomes, function(k) {
    z <- subset(paths, pool == id & outcome == k & year %in% years)
    stopifnot(nrow(z) == length(years))
    predicted <- drop(prediction_design(fit, dat, k, years) %*% fit$est.results$b)
    max(abs(Y[, k] - predicted - z$gap_log[match(years, z$year)]))
  }, numeric(1)))
  message(id, " maximum discrepancies in weights and annual log gaps: ",
          signif(weight_error, 4), ", ", signif(gap_error, 4))
  stopifnot(weight_error < 1e-5, gap_error < 1e-7)
  list(dat = dat, fit = fit, Y = Y)
})
names(models) <- names(extra)

jobs <- expand.grid(period = names(windows), id = names(extra), stringsAsFactors = FALSE)
intervals <- function(i) {
  id <- jobs$id[i]
  period <- jobs$period[i]
  model <- models[[id]]
  target <- model$dat
  target$post <- windows[[period]]
  message("SCPI for ", id, ", ", period)
  v <- validation_intervals(model$fit, target, model$Y, sims = sims, seed = 20261116L,
                            mode = "last_average", lag = 2L, keep_draws = TRUE)
  ix <- which(v$rows$average)
  z <- v$rows[ix, ]
  stopifnot(nrow(z) == 3L, all(z$failed_draw_share == 0),
            all(is.finite(z$lower + z$upper)), all(z$lower <= z$estimate & z$estimate <= z$upper))
  first <- seq_len(sims / 2L)
  halves <- lapply(list(first, first + sims / 2L), function(indices) {
    lo <- apply(v$draws[indices, ix, drop = FALSE], 2, quantile, probs = .0125)
    hi <- apply(v$draws[indices, nrow(v$rows) + ix, drop = FALSE], 2, quantile, probs = .9875)
    cbind(z$estimate - hi - z$future_halfwidth, z$estimate - lo + z$future_halfwidth)
  })
  data.frame(pool = id, period, outcome = z$outcome, gap_pct = 100 * expm1(z$estimate),
             scpi_lower_pct = 100 * expm1(z$lower), scpi_upper_pct = 100 * expm1(z$upper),
             failed_draw_share = z$failed_draw_share,
             halves_match_zero = Reduce(`&`, lapply(halves, function(h)
               (h[, 1] <= 0 & h[, 2] >= 0) == z$covered_zero)))
}
results <- parallel::mclapply(seq_len(nrow(jobs)), intervals,
                             mc.cores = min(nrow(jobs), workers), mc.set.seed = FALSE)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
tab <- do.call(rbind, results)
stopifnot(nrow(tab) == 12L, all(xtabs(~pool + period + outcome, tab) == 1L))
for (i in seq_len(nrow(tab))) {
  z <- subset(paths, pool == tab$pool[i] & outcome == tab$outcome[i] & year %in% windows[[tab$period[i]]])
  stopifnot(nrow(z) == 10L, abs(100 * expm1(mean(z$gap_log)) - tab$gap_pct[i]) < 1e-4)
}
write.csv(tab, file.path(dest, "added_donor_intervals.csv"), row.names = FALSE)
print(tab, row.names = FALSE, digits = 4)
