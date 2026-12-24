# Fixed 1971–1975 holdout for the donor pools and estimators in the AES revision.
# Run from the project root with Rscript --vanilla code/aes_pool_start_holdout.R.
source("code/scpi_validation_helpers.R")

outcomes <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
starts <- c(1955L, 1960L)
holdout <- 1971:1975
train_end <- min(holdout) - 1L
pool_labels <- c(oecd = "OECD", regional_complete_plus_east_asia = "Expanded")
# The roster contains all eligible donors, including those with zero weight.
roster <- read.csv("output/aes_revision/donor_roster.csv")
pools <- lapply(names(pool_labels), function(pool) sort(roster$code[roster$pool == pool]))
names(pools) <- names(pool_labels)
shared <- intersect(pools$oecd, pools$regional_complete_plus_east_asia)
stopifnot(all(lengths(pools) == c(23L, 35L)), length(shared) == 18L,
          !any(vapply(pools, anyDuplicated, integer(1))), !("ESP" %in% unlist(pools)))

pwt <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
codes <- union("ESP", unlist(pools, use.names = FALSE))
years <- min(starts):max(holdout)
panel <- subset(pwt, countrycode %in% codes & year %in% years,
                select = c(countrycode, year, rgdpna, pop, emp))
panel <- panel[order(panel$countrycode, panel$year), ]
panel$lnGDP_pc <- log(panel$rgdpna / panel$pop)
panel$lnGDP_pw <- log(panel$rgdpna / panel$emp)
panel$lnLP <- log(panel$emp / panel$pop)
stopifnot(nrow(panel) == length(codes) * length(years),
          !anyDuplicated(panel[c("countrycode", "year")]),
          all(is.finite(as.matrix(panel[outcomes]))),
          max(abs(panel$lnGDP_pc - panel$lnGDP_pw - panel$lnLP)) < 1e-12)

# Score all eight models in the same units, using only donors and training
# years shared by every design. Each pooled fit still uses its own donor SDs.
reference <- subset(panel, countrycode %in% shared & year %in% max(starts):train_end)
score_sd <- vapply(reference[outcomes], function(x) {
  sd(x - ave(x, reference$countrycode, FUN = mean))
}, numeric(1))
stopifnot(all(score_sd > 0))

predict_design <- function(pool, start) {
  donors <- pools[[pool]]
  raw <- list(df = subset(panel, countrycode %in% c(donors, "ESP") & year >= start),
              donors = donors, outcomes = outcomes, scales = setNames(numeric(length(outcomes)), outcomes))
  dat <- validation_data(raw, start:train_end, holdout)
  fits <- validation_templates(dat)
  if (pool == "oecd" && start == 1955L) {
    fold_weights <- do.call(rbind, lapply(names(fits), function(model) {
      f <- fits[[model]]
      w <- f$est.results$w
      data.frame(model, donor=sub("^ESP[.]", "", names(w)), weight=as.numeric(w))
    }))
    write.csv(fold_weights, "output/aes_revision/holdout_weights.csv", row.names=FALSE)
  }
  actual <- treated_matrix(dat, holdout)
  rows <- list()
  for (method in c("common", "separate")) {
    for (outcome in outcomes) {
      key <- if (method == "common") "common" else paste0("separate_", outcome)
      fit <- fits[[key]]
      w <- fit$est.results$w
      stopifnot(length(w) == length(donors), min(w) >= -1e-7, abs(sum(w) - 1) < 1e-7)
      design <- prediction_design(fit, dat, outcome, holdout)
      predicted <- as.numeric(design %*% fit$est.results$b)
      fitted <- as.numeric(prediction_design(fit, dat, outcome, dat$pre) %*% fit$est.results$b)
      pre_rmspe <- sqrt(mean((treated_matrix(dat, dat$pre)[, outcome] - fitted)^2))
      rows[[length(rows) + 1L]] <- data.frame(
        pool = pool, n_donors = length(donors), train_start = start, train_end = train_end,
        estimator = method, year = holdout, outcome = outcome,
        actual_log = as.numeric(actual[, outcome]) + dat$reference[[outcome]],
        synthetic_log = predicted + dat$reference[[outcome]],
        gap_log = as.numeric(actual[, outcome]) - predicted, pre_rmspe=pre_rmspe, score_sd = score_sd[[outcome]]
      )
    }
  }
  do.call(rbind, rows)
}

designs <- expand.grid(train_start = starts, pool = names(pools), stringsAsFactors = FALSE)
paths <- do.call(rbind, Map(predict_design, designs$pool, designs$train_start))
paths$actual <- exp(paths$actual_log)
paths$synthetic <- exp(paths$synthetic_log)
paths$employment_gap_pp <- ifelse(paths$outcome == "lnLP", 100 * (paths$actual - paths$synthetic), NA_real_)
id <- c("pool", "train_start", "estimator", "outcome", "year")
stopifnot(nrow(paths) == 8L * 3L * 5L, !anyDuplicated(paths[id]), all(is.finite(paths$gap_log)))
common <- tidyr::pivot_wider(subset(paths, estimator == "common"), id_cols = c(pool, train_start, year),
                             names_from = outcome, values_from = synthetic_log)
stopifnot(max(abs(common$lnGDP_pc - common$lnGDP_pw - common$lnLP)) < 1e-10)

rms <- function(x) sqrt(mean(x^2))
scores <- paths |>
  dplyr::group_by(pool, n_donors, train_start, train_end, estimator) |>
  dplyr::summarise(holdout_start = min(year), holdout_end = max(year),
                   gdp_pc_rms_100log = 100 * rms(gap_log[outcome == "lnGDP_pc"]),
                   gdp_pw_rms_100log = 100 * rms(gap_log[outcome == "lnGDP_pw"]),
                   employment_rms_100log = 100 * rms(gap_log[outcome == "lnLP"]),
                   employment_rms_pp = rms(employment_gap_pp[outcome == "lnLP"]),
                   joint_rms = rms(gap_log / score_sd), .groups = "drop")
stopifnot(nrow(scores) == 8L, all(is.finite(scores$joint_rms)))

dest <- "output/aes_revision"
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
write.csv(paths, file.path(dest, "pool_start_holdout_paths.csv"), row.names = FALSE, na = "")
write.csv(scores, file.path(dest, "pool_start_holdout.csv"), row.names = FALSE)

tex_row <- function(...) paste0(paste(c(...), collapse = " & "), " \\\\")
tab <- c("\\begin{tabular}{@{}rlrrrr@{}}", "\\toprule",
         tex_row("Start", "Weights", "$Y/P$", "$Y/L$", "$L/P$", "Joint"),
         "\\midrule")
for (pool in names(pools)) {
  tab <- c(tab, sprintf("\\multicolumn{6}{l}{\\textit{%s pool (%d donors)}} \\\\",
                        pool_labels[[pool]], length(pools[[pool]])))
  block <- as.data.frame(scores[scores$pool == pool, ])
  for (i in seq_len(nrow(block))) {
    row <- block[i, ]
    method_label <- if (row$estimator == "common") "Common" else "Separate"
    start_label <- if (row$estimator == "common") row$train_start else ""
    tab <- c(tab, tex_row(start_label, method_label, sprintf("%.2f", c(
      row$gdp_pc_rms_100log, row$gdp_pw_rms_100log, row$employment_rms_100log)),
      sprintf("%.3f", row$joint_rms)))
  }
  if (pool == names(pools)[1L]) tab <- c(tab, "\\addlinespace[4pt]")
}
writeLines(c(tab, "\\bottomrule", "\\end{tabular}"), file.path(dest, "pool_start_holdout.tex"))
