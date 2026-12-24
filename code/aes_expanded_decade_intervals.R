# Compare the two pooled, 1955-start models using the Table 2 and Appendix B procedures.
# Run from the project root: Rscript --vanilla code/aes_expanded_decade_intervals.R
source("code/scpi_validation_helpers.R")
source("code/unit_conformal_helpers.R")

dest <- "output/aes_revision"
roster <- read.csv(file.path(dest,"donor_roster.csv"))
expanded <- "regional_complete_plus_east_asia"
roster <- subset(roster, pool == expanded)
donors <- sort(roster$code)
units <- sort(c("ESP", donors))
years <- 1955:1995
pre <- 1955:1975
windows <- list("1976-1985" = 1976:1985, "1986-1995" = 1986:1995)
outcomes <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
pwt <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
d <- subset(pwt, countrycode %in% units & year %in% years, select = c(countrycode, year, rgdpna, pop, emp))
d <- d[order(d$countrycode, d$year), ]
d$lnGDP_pc <- log(d$rgdpna / d$pop)
d$lnGDP_pw <- log(d$rgdpna / d$emp)
d$lnLP <- log(d$emp / d$pop)
stopifnot(length(donors) == 35L, !anyDuplicated(units),
          identical(d$countrycode, rep(units, each = length(years))),
          identical(as.integer(d$year), rep(years, length(units))),
          max(abs(d$lnGDP_pc - d$lnGDP_pw - d$lnLP)) < 1e-12)
raw <- list(df = d, donors = donors, outcomes = outcomes, scales = setNames(numeric(3), outcomes))
dat <- validation_data(raw, pre, 1976:1995)
fit <- make_scpi_fit(dat, "common", "lnLP", TRUE, pre, dat$post)
w <- fit$est.results$w
stopifnot(max(abs(as.numeric(w) - roster$weight[match(substring(names(w), 5L), roster$code)])) < 1e-5)
Y <- treated_matrix(dat)
sims <- 4000L
scpi <- lapply(names(windows), function(period) {
  message("SCPI for ", period)
  target <- dat
  target$post <- windows[[period]]
  v <- validation_intervals(fit, target, Y, sims = sims, seed = 20261116L,
                            mode = "last_average", lag = 2L, keep_draws = TRUE)
  ix <- which(v$rows$average)
  z <- v$rows[ix, ]
  stopifnot(nrow(z) == 3L, all(z$failed_draw_share == 0), all(is.finite(z$lower + z$upper)))
  first <- seq_len(sims / 2L)
  halves <- lapply(list(first, first + sims / 2L), function(indices) {
    lo <- apply(v$draws[indices, ix, drop = FALSE], 2, quantile, probs = .0125)
    hi <- apply(v$draws[indices, nrow(v$rows) + ix, drop = FALSE], 2, quantile, probs = .9875)
    cbind(lower = z$estimate - hi - z$future_halfwidth, upper = z$estimate - lo + z$future_halfwidth)
  })
  data.frame(period, outcome = z$outcome, estimate = z$estimate, lower = z$lower, upper = z$upper,
             failed_draw_share = z$failed_draw_share,
             max_half_difference_pp = apply(100 * abs(expm1(halves[[1]]) - expm1(halves[[2]])), 1, max),
             halves_match_zero = Reduce(`&`, lapply(halves, function(h)
               (h[, 1] <= 0 & h[, 2] >= 0) == z$covered_zero)))
})
scpi <- do.call(rbind, scpi)

message("Country-level conformal intervals for the expanded pool")
panels <- lapply(d[outcomes], function(x)
  matrix(x, nrow = length(units), byrow = TRUE, dimnames = list(units, as.character(years))))
folds <- fit_unit_folds(panels, as.character(pre))
cf <- unit_fold_intervals(panels, folds, lapply(windows, as.character))$intervals
cf <- subset(cf, method == "full_conformal")

combine <- function(pool, scpi_result, conformal_result) {
  out <- merge(scpi_result, conformal_result, by.x = c("period", "outcome"), by.y = c("target", "outcome"),
               suffixes = c("", "_conformal"))
  stopifnot(nrow(out) == 6L, max(abs(out$estimate - out$estimate_conformal)) < 1e-6,
            all(out$lower <= out$upper), all(out$lower_conformal <= out$upper_conformal))
  data.frame(pool, period = out$period, outcome = out$outcome, gap_pct = 100 * expm1(out$estimate),
             scpi_lower_pct = 100 * expm1(out$lower), scpi_upper_pct = 100 * expm1(out$upper),
             conformal_lower_pct = 100 * expm1(out$lower_conformal),
             conformal_upper_pct = 100 * expm1(out$upper_conformal))
}
tab <- combine(expanded, scpi, cf)
archive <- read.csv(file.path(dest, "alternative_paths.csv"))
for (i in seq_len(nrow(tab))) {
  z <- subset(archive, pool == tab$pool[i] & outcome == tab$outcome[i] & year %in% windows[[tab$period[i]]])
  stopifnot(nrow(z) == 10L, abs(100 * expm1(mean(z$gap_log)) - tab$gap_pct[i]) < 1e-4)
}
write.csv(tab, file.path(dest, "expanded_intervals.csv"), row.names = FALSE)
print(tab, row.names = FALSE, digits = 4)
write.csv(scpi, file.path(dest, "expanded_draw_checks.csv"), row.names=FALSE)
print(scpi[c("period", "outcome", "failed_draw_share", "max_half_difference_pp", "halves_match_zero")], row.names = FALSE)
