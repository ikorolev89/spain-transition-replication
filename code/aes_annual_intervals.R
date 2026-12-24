# From the repository root: Rscript code/aes_annual_intervals.R
# Pointwise prediction intervals for the post-1975 gaps in Figure 3.
source("code/scpi_validation_helpers.R")

out_dir <- "output/aes_revision"
dat <- validation_data(raw_oecd(), 1955:1975, 1976:2000)
Y <- treated_matrix(dat)
fits <- validation_templates(dat)
source("code/unit_conformal_helpers.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
panels <- unit_scm_data()
annual <- lapply(names(fits), function(model) {
  message("Annual SCPI, ", model, ", 1976-2000")
  fit <- fits[[model]]
  w <- fit$est.results$w
  donors <- sub("^ESP[.]", "", names(w))
  stopifnot(length(donors) == 23L, abs(sum(w)-1) < 1e-8)
  result <- validation_intervals(fit, dat, Y, sims = 4000L, seed = 20261116L,
                                 mode = "annual", lag = 2L)
  z <- subset(result$rows, !average)
  for (k in unique(z$outcome)) {
    x <- panels[[k]]
    diff <- x["ESP", ] - as.numeric(crossprod(w, x[donors, ]))
    expected <- diff[as.character(dat$post)] - mean(diff[as.character(dat$pre)])
    stopifnot(max(abs(z$estimate[z$outcome == k] - expected)) < 1e-7)
  }
  data.frame(estimator = if (model == "common") "common" else "separate",
             outcome = z$outcome, year = as.integer(z$target), estimate_log = z$estimate,
             lower_log = z$lower, upper_log = z$upper, pre_rmspe = z$pre_rmspe,
             future_error_scale = z$sigma, failed_draw_share = z$failed_draw_share)
})
annual <- do.call(rbind, annual)
stopifnot(nrow(annual) == 6L * length(dat$post), all(annual$failed_draw_share == 0),
          all(xtabs(~ estimator + outcome + year, annual) == 1L),
          all(is.finite(annual$lower_log)), all(is.finite(annual$upper_log)),
          all(annual$lower_log <= annual$estimate_log & annual$estimate_log <= annual$upper_log))
write.csv(annual, file.path(out_dir, "scpi_annual.csv"), row.names = FALSE)
message("Saved ", nrow(annual), " annual intervals. Largest failed-draw share: ",
        max(annual$failed_draw_share))
