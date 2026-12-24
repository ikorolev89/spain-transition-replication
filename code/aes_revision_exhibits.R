# Run from the repository root via make -f code/aes.mk analysis.
library(ggplot2)
library(dplyr, warn.conflicts = FALSE)
library(tidyr)
source("code/unit_conformal_helpers.R")
source("code/scpi_validation_helpers.R")

dest <- "output/aes_revision"
read_result <- function(file) read.csv(file.path(dest, file))
save_result <- function(x, file) write.csv(x, file.path(dest, file), row.names = FALSE)
intervals <- read_result("scpi_decades.csv")
weights <- read_result("scpi_weights.csv")
conformal <- read_result("conformal_decades.csv")
outcomes <- c("lnGDP_pc", "lnGDP_pw", "lnLP")
labels <- c(lnGDP_pc = "GDP per capita", lnGDP_pw = "GDP per worker",
            lnLP = "Employment ($L/P$)")
periods <- c("1976-1985", "1986-1995")
period_of <- function(year) ifelse(year <= 1985, periods[1], periods[2])
percent <- function(x) 100 * expm1(x)
# Compare the same estimand and the same two procedures across donor pools.
base <- intervals |> filter(start == 1955, model == "common") |>
  transmute(pool="oecd", period, outcome, gap_pct=estimate_pct,
            scpi_lower_pct=lower_pct, scpi_upper_pct=upper_pct) |>
  inner_join(conformal |> transmute(period=target, outcome,
    conformal_lower_pct=lower_pct, conformal_upper_pct=upper_pct),
    by=c("period","outcome")) |> arrange(period,outcome)
expanded <- read_result("expanded_intervals.csv")
stopifnot(nrow(base)==6L,nrow(expanded)==6L)
save_result(bind_rows(base, expanded), "donor_pool_decade_intervals.csv")
paths <- read_result("country_paths.csv")
spain <- subset(paths, pool == "oecd" & scenario == "spain_included" & unit == "ESP")
held <- read_result("pool_start_holdout_paths.csv") |>
  filter(pool == "oecd", train_start == 1955) |>
  transmute(method=estimator, outcome, target=year, estimate=gap_log,
            pre_rmspe, lp_gap_pp=employment_gap_pp)
panels <- unit_scm_data()
roster <- read_result("donor_roster.csv")
model_names <- c("common", paste0("separate_", outcomes))

# All numerical entries are written from their unrounded source values.
tex_row <- function(...) paste0(paste(c(...), collapse = " & "), " \\\\")
mathnum <- function(x, digits = 1) sprintf("$%.*f$", digits, x)
bounds <- function(l, u) {
  stopifnot(all(is.finite(l + u)), all(l < u))
  sprintf("$[%.1f,%.1f]$", l, u)
}
table_file <- function(file, cols, header, rows, full = FALSE) {
  begin <- if (full) "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}" else "\\begin{tabular}{@{}"
  end <- if (full) "\\end{tabular*}" else "\\end{tabular}"
  writeLines(c(paste0(begin, cols, "@{}}"), "\\toprule",
               header, "\\midrule", rows, "\\bottomrule", end),
             file.path(dest, file))
}

training <- spain |> filter(year <= 1975) |> group_by(estimator, outcome) |>
  summarise(training = 100 * sqrt(mean(gap_log^2)), .groups = "drop")
holdout <- held |> group_by(estimator = method, outcome) |>
  summarise(holdout = 100 * sqrt(mean(estimate^2)), .groups = "drop")
main <- intervals |> filter(start == 1955, model %in% model_names) |>
  mutate(estimator = ifelse(model == "common", "common", "separate")) |>
  left_join(training, by = c("estimator", "outcome")) |>
  left_join(holdout, by = c("estimator", "outcome"))
stopifnot(nrow(main) == 12L, max(abs(main$training - 100 * main$pre_rmspe)) < 1e-4)
rows <- character()
for (method in c("common", "separate")) {
  heading <- if (method == "common") "Common donor weights" else "Separate weights for each outcome"
  if (method == "separate") rows <- c(rows, "\\midrule")
  rows <- c(rows, tex_row(sprintf("\\multicolumn{5}{@{}l}{\\textit{%s}}", heading)))
  for (k in outcomes) {
    s <- subset(main, estimator == method & outcome == k)
    s <- s[match(periods, s$period), ]
    if (k != outcomes[1]) rows <- c(rows, "\\addlinespace[2pt]")
    rows <- c(rows, tex_row(labels[k], mathnum(s$training[1], 2),
      mathnum(s$holdout[1], 2), mathnum(s$estimate_pct)),
      tex_row("", "", "", bounds(s$lower_pct, s$upper_pct)))
  }
}
table_file("main_table.tex", "lcccc", c(
  tex_row("", "\\multicolumn{2}{c}{RMSE (log points)}", "\\multicolumn{2}{c}{Gap (\\%)}"),
  "\\cmidrule(lr){2-3}\\cmidrule(l){4-5}",
  tex_row("Outcome", "In-sample", "Out-of-sample", "1976--1985", "1986--1995")), rows, full = TRUE)

w <- weights |> filter(start == 1955, model %in% model_names) |>
  select(donor, model, weight) |> pivot_wider(names_from = model, values_from = weight) |>
  filter(if_any(all_of(model_names), ~.x > 1e-6)) |>
  inner_join(roster |> filter(pool == "oecd") |> select(code, country), by = c("donor" = "code")) |>
  arrange(country)
rows <- vapply(seq_len(nrow(w)), function(i) {
  x <- as.numeric(w[i, model_names])
  tex_row(w$country[i], ifelse(x > 1e-6, mathnum(100 * x), "---"))
}, character(1))
table_file("donor_weights.tex", "lrrrr",
  c(tex_row("", "", "\\multicolumn{3}{c}{Separate weights}"), "\\cmidrule(l){3-5}",
    tex_row("Donor", "Common", "$Y/P$", "$Y/L$", "$L/P$")), rows)

# Compare starts using the same five evaluation years. The rolling
# exercise refits the means, donor scales, intercepts and weights for each year.
raw <- raw_oecd()
holdout_rows <- list()
for (start_year in c(1955L, 1960L)) {
  for (end_year in 1970:1974) {
    dat <- validation_data(raw, start_year:end_year, (end_year + 1L):1975L)
    fit <- make_scpi_fit(dat, "common", "lnLP", TRUE, dat$pre, dat$post)
    observed <- treated_matrix(dat, dat$post)
    z <- bind_rows(lapply(outcomes, function(k) {
      design <- prediction_design(fit, dat, k, dat$post)
      predicted <- as.numeric(design %*% fit$est.results$b)
      # Undo Spain's centering before converting the employment ratio to levels.
      data.frame(start = start_year, train_end = end_year, year = dat$post, outcome = k,
                 actual_log = observed[, k] + dat$reference[[k]],
                 synthetic_log = predicted + dat$reference[[k]],
                 gap_log = observed[, k] - predicted)
    }))
    if (end_year == 1970L) {
      holdout_rows[[length(holdout_rows) + 1L]] <- mutate(z, exercise = "fixed")
    }
    holdout_rows[[length(holdout_rows) + 1L]] <- z |> filter(year == end_year + 1L) |>
      mutate(exercise = "rolling")
  }
}
start_paths <- bind_rows(holdout_rows) |>
  relocate(exercise, .after = start) |> arrange(start, exercise, year, outcome) |>
  mutate(gap_log_points = 100 * gap_log,
         employment_gap_pp = if_else(outcome == "lnLP", 100 * (exp(actual_log) - exp(synthetic_log)), NA_real_))
start_errors <- start_paths |> group_by(start, exercise, outcome) |>
  summarise(n = n(), rms_100log = 100 * sqrt(mean(gap_log^2)), .groups = "drop")
stopifnot(all(start_errors$n == 5L))
crosscheck <- inner_join(filter(start_errors, start == 1955, exercise == "fixed"),
                        filter(holdout, estimator == "common"), by = "outcome")
stopifnot(nrow(crosscheck) == 3L, max(abs(crosscheck$rms_100log - crosscheck$holdout)) < 1e-5)
save_result(start_errors, "start_year_holdout.csv")
save_result(start_paths, "start_year_holdout_paths.csv")

series_names <- c(actual = "Observed Spain", common = "Common weights", separate = "Separate weights")
series_colours <- setNames(c("#252525", "#145573", "#AF522B"), series_names)
series_linetypes <- setNames(c("solid", "longdash", "dotdash"), series_names)
series_factor <- function(x) factor(x, levels = names(series_names), labels = unname(series_names))
level_labels <- c("GDP per capita (thousands of 2021 US dollars)",
                  "GDP per worker (thousands of 2021 US dollars)",
                  "Employment-to-population ratio (%)")
gap_labels <- c("GDP per capita gap (%)", "GDP per worker gap (%)",
                "Employment-to-population gap (percentage points)")

panel_plot <- function(data, years, facets = facet_wrap(vars(panel), ncol = 1, scales = "free_y"),
                       x_limits = range(years), y_breaks = scales::breaks_pretty(n = 5)) {
  ggplot(data, aes(year, value, colour = series)) +
    facets +
    scale_colour_manual(values = series_colours) +
    scale_x_continuous(breaks = years, limits = x_limits, expand = expansion(mult = .012)) +
    scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(.09, .08))) +
    labs(x = NULL, y = NULL, colour = NULL, linetype = NULL) +
    theme_minimal(base_size = 12, base_family = "sans") +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(colour = "grey89", linewidth = .28),
          strip.text = element_text(hjust = 0, face = "bold", colour = "grey15", size = 12),
          panel.spacing.y = grid::unit(.52, "lines"),
          axis.text = element_text(colour = "grey20", size = 12),
          legend.text = element_text(size = 12),
          legend.position = "bottom", legend.key.width = grid::unit(1.9, "lines"),
          plot.margin = margin(4, 17, 1, 4))
}

gap_panels <- function(paths) {
  paths |> transmute(year, series = series_factor(estimator),
    panel = factor(outcome, levels = outcomes, labels = gap_labels),
    value = if_else(outcome == "lnLP", 100 * (exp(actual_log) - exp(synthetic_log)),
                    percent(actual_log - synthetic_log)))
}

# Full-period paths use the same 1955–1975 fits as Table 2. Plot observed Spain once.
stopifnot(setequal(spain$year, 1955:2000), all(xtabs(~ year + outcome + estimator, spain) == 1L),
          nrow(distinct(spain, outcome, year, actual_log)) == 3L * 46L,
          max(abs(spain$gap_percent - percent(spain$actual_log - spain$synthetic_log))) < 1e-8)
observed <- spain |> filter(estimator == "common") |>
  transmute(outcome, year, estimator = "actual", log_level = actual_log)
synthetic <- spain |> transmute(outcome, year, estimator, log_level = synthetic_log)
levels_data <- bind_rows(observed, synthetic) |>
  transmute(year, series = series_factor(estimator),
            panel = factor(outcome, levels = outcomes, labels = level_labels),
            value = if_else(outcome == "lnLP", exp(log_level) * 100, exp(log_level) / 1000))
save_result(levels_data, "annual_levels.csv")
annual_years <- c(1955, 1965, 1976, 1986, 1995, 2000)
treatment_line <- geom_vline(xintercept = 1976, colour = "grey25", linewidth = .48, linetype = "dashed")
accession_line <- geom_vline(xintercept = 1986, colour = "grey45", linewidth = .4, linetype = "dotted")
zero_line <- geom_hline(yintercept = 0, colour = "grey52", linewidth = .35)
series_line <- list(geom_line(aes(linetype = series), linewidth = .7),
                    scale_linetype_manual(values = series_linetypes))
level_plot <- panel_plot(levels_data, annual_years) + treatment_line + accession_line + series_line

# At an observed employment share a, a log gap g corresponds to 100 a (1 - exp(-g))
# percentage points. This increasing map applies to both interval endpoints.
gap_units <- function(outcome, g, actual_log) {
  if_else(outcome == "lnLP", -100 * exp(actual_log) * expm1(-g), percent(g))
}
annual <- read_result("scpi_annual.csv") |>
  inner_join(select(spain, estimator, outcome, year, actual_log, synthetic_log),
             by = c("estimator", "outcome", "year"))
bands <- annual |> transmute(year, series = series_factor(estimator),
  panel = factor(outcome, levels = outcomes, labels = gap_labels),
  lower = gap_units(outcome, lower_log, actual_log), upper = gap_units(outcome, upper_log, actual_log))
stopifnot(nrow(bands) == 150L, setequal(bands$year, 1976:2000),
          all(xtabs(~ estimator + outcome + year, annual) == 1L),
          all(is.finite(bands$lower) & is.finite(bands$upper) & bands$lower < bands$upper),
          all((bands$lower <= 0 & bands$upper >= 0) == (annual$lower_log <= 0 & annual$upper_log >= 0)),
          max(abs(gap_units(annual$outcome, annual$estimate_log, annual$actual_log) -
                    gap_panels(annual)$value)) < 1e-4)
save_result(spain |> select(year,estimator,outcome,actual_log,gap_log) |>
  left_join(select(annual,year,estimator,outcome,lower_log,upper_log),
            by=c("year","estimator","outcome")) |>
  transmute(year,estimator,outcome,gap=gap_units(outcome,gap_log,actual_log),
            lower=gap_units(outcome,lower_log,actual_log),upper=gap_units(outcome,upper_log,actual_log)),
  "annual_gaps.csv")
row_labels <- setNames(c("GDP per\ncapita (%)", "GDP per\nworker (%)",
                         "Employment\ngap (pp)"), gap_labels)
gap_grid <- facet_grid(rows = vars(panel), cols = vars(series), scales = "free_y", switch = "y",
                       labeller = labeller(panel = row_labels))
gap_plot <- panel_plot(gap_panels(spain), c(1955, 1976, 1986, 2000), gap_grid,
                       y_breaks = scales::breaks_extended(n = 6)) +
  geom_ribbon(data = bands, aes(x = year, ymin = lower, ymax = upper, fill = series,
                                alpha = "Nominal 95% pointwise prediction interval"),
              inherit.aes = FALSE, colour = NA) +
  scale_fill_manual(values = series_colours, guide = "none") +
  scale_alpha_manual(name = NULL, values = .22, guide = guide_legend(override.aes = list(fill = "grey35"))) +
  zero_line + treatment_line + accession_line + geom_line(linewidth = .67) + guides(colour = "none") +
  theme(strip.placement = "outside",
        strip.text.x = element_text(hjust = .5),
        strip.text.y.left = element_text(angle = 0, hjust = 0, size = 12, lineheight = 1.05),
        panel.spacing.x = grid::unit(2.25, "lines"), panel.spacing.y = grid::unit(.75, "lines"),
        legend.key.width = grid::unit(1.4, "lines"), legend.key.height = grid::unit(.65, "lines"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(.55, "lines"),
        plot.margin = margin(4, 17, 5, 4))

# Recover both fitted and held-out paths using training-period weights.
fold_weights <- read_result("holdout_weights.csv")
training_years <- as.character(1955:1970)
fold_years <- 1955:1975
fold_rows <- list()
for (k in outcomes) {
  log_levels <- panels[[k]][, as.character(fold_years), drop = FALSE]
  means <- rowMeans(log_levels[, training_years, drop = FALSE])
  centered <- sweep(log_levels, 1L, means)
  for (method in c("common", "separate")) {
    model_key <- if (method == "common") "common" else paste0("separate_", k)
    w <- filter(fold_weights, model == model_key)
    stopifnot(nrow(w) == 23L, setequal(w$donor, setdiff(rownames(log_levels), "ESP")),
              abs(sum(w$weight) - 1) < 1e-7)
    synthetic_log <- means["ESP"] + as.numeric(crossprod(w$weight, centered[w$donor, , drop = FALSE]))
    fold_rows[[paste(k, method)]] <- data.frame(outcome = k, estimator = method, year = fold_years,
      actual_log = unname(log_levels["ESP", ]), synthetic_log, row.names = NULL)
  }
}
fold_paths <- bind_rows(fold_rows) |> mutate(log_error = actual_log - synthetic_log)
# Check all thirty held-out errors plus six in-sample RMSEs against the direct predictions.
fold_check <- fold_paths |> group_by(estimator, outcome) |>
  mutate(train_rms = sqrt(mean(log_error[year <= 1970]^2))) |> ungroup() |>
  inner_join(held |> transmute(estimator = method, outcome, year = as.integer(target),
                               estimate, pre_rmspe, lp_gap_pp), by = c("estimator", "outcome", "year"))
employment_check <- filter(fold_check, outcome == "lnLP")
stopifnot(nrow(fold_paths) == 6L * length(fold_years), nrow(fold_check) == 30L,
          max(abs(fold_check$log_error - fold_check$estimate)) < 1e-7,
          max(abs(fold_check$train_rms - fold_check$pre_rmspe)) < 1e-7,
          max(abs(100 * (exp(employment_check$actual_log) - exp(employment_check$synthetic_log)) -
                    employment_check$lp_gap_pp)) < 1e-6)
hold_data <- gap_panels(fold_paths)
save_result(hold_data,"pretreatment_errors.csv")
period_labels <- data.frame(panel = factor(gap_labels[1], levels = gap_labels),
                            year = c(1955.1, 1970.8), label = c("Fitted", "Held out"))
hold_plot <- panel_plot(hold_data, c(1955, 1960, 1965, 1970, 1976), x_limits = c(1955, 1976.6)) +
  annotate("rect", xmin = 1970.5, xmax = 1975.5, ymin = -Inf, ymax = Inf, fill = "#8CA8B8", alpha = .21) +
  geom_vline(xintercept = 1970.5, colour = "grey55", linewidth = .4) +
  zero_line + treatment_line + series_line +
  geom_point(data = filter(hold_data, year >= 1971), size = 1.35) +
  geom_text(data = period_labels, aes(x = year, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 1.2, size = 4.2, colour = "grey30")

ggsave(file.path(dest, "annual_levels.pdf"), level_plot, width = 6, height = 5.1,
       device = grDevices::pdf, useDingbats = FALSE)
ggsave(file.path(dest, "annual_gaps.pdf"), gap_plot, width = 6, height = 5.1,
       device = grDevices::pdf, useDingbats = FALSE)
ggsave(file.path(dest, "pretreatment_errors.pdf"), hold_plot, width = 6, height = 4.75,
       device = grDevices::pdf, useDingbats = FALSE, encoding = "WinAnsi.enc")

# Decompose employment using the original, fixed weights and pre-period means.
age <- read.csv("data/wpp2024_working_age_share.csv")
stopifnot(nrow(age) == 24*46, setequal(unique(age$countrycode),rownames(panels$lnLP)),
          setequal(age$year,1955:2000), !anyDuplicated(age[c("countrycode","year")]),
          all(age$share_15_64>0 & age$share_15_64<1))
age$log_share <- log(age$share_15_64)
age$log_lp <- panels$lnLP[cbind(match(age$countrycode, rownames(panels$lnLP)),
                                match(age$year, as.integer(colnames(panels$lnLP))))]
age$log_employment_per_working_age <- age$log_lp - age$log_share
ag <- age |> pivot_longer(c(log_lp, log_share, log_employment_per_working_age),
                          names_to = "outcome", values_to = "x") |>
  group_by(countrycode, outcome) |> mutate(x = x - mean(x[year <= 1975])) |> ungroup() |>
  left_join(weights |> filter(start == 1955, model == "common") |> select(donor, weight),
            by = c("countrycode" = "donor")) |>
  group_by(year, outcome) |>
  summarise(gap = x[countrycode == "ESP"] - sum(x[countrycode != "ESP"] * weight[countrycode != "ESP"]),
            .groups = "drop") |> pivot_wider(names_from = outcome, values_from = gap) |> arrange(year)
baseline_employment <- spain |> filter(estimator == "common", outcome == "lnLP") |> arrange(year)
stopifnot(identical(ag$year, baseline_employment$year),
          max(abs(ag$log_lp - ag$log_share - ag$log_employment_per_working_age)) < 1e-10,
          max(abs(ag$log_lp - baseline_employment$gap_log)) < 1e-6)
age_annual <- ag |> left_join(age |> filter(countrycode=="ESP") |>
  select(year,share_15_64),by="year") |>
  mutate(synthetic_share_15_64=share_15_64*exp(-log_share),
         across(starts_with("log_"), ~100*.x))
save_result(age_annual, "age_annual.csv")
age_decades <- ag |> filter(between(year, 1976, 1995)) |> group_by(period = period_of(year)) |>
  summarise(across(starts_with("log_"), ~100 * mean(.x)), .groups = "drop")
save_result(age_decades, "age_decomposition.csv")
# Report both the level and the change from the final fitted year. The first
# expression in each decade is a mean of log gaps, not a gap in mean shares.
components <- c("log_share","log_employment_per_working_age","log_lp")
base75 <- unlist(age_annual[age_annual$year==1975,components])
age_compare <- data.frame(component=components, year_1975=base75,
  pre_accession=unlist(age_decades[1,components]), membership=unlist(age_decades[2,components]))
age_compare$change_from_1975 <- age_compare$pre_accession-age_compare$year_1975
save_result(age_compare,"age_comparison.csv")
windows <- list("1976-1985"=1976:1985,"1986-1995"=1986:1995,"1976-1986"=1976:1986)
decomposition <- bind_rows(lapply(names(windows), function(period_name) {
  spain |> filter(year %in% windows[[period_name]]) |> group_by(estimator,outcome) |>
    summarise(period=period_name, log_points=100*mean(gap_log),
              geometric_pct=percent(mean(gap_log)), arithmetic_pct=mean(percent(gap_log)),
              employment_pp=if (first(outcome)=="lnLP") 100*mean(exp(actual_log)-exp(synthetic_log)) else NA_real_,
              .groups="drop")
}))
save_result(decomposition,"decomposition.csv")

# Signed ranks and MSPE-ratio ranks for each window, including all 24 assignments.
p0 <- paths |> filter(pool == "oecd", estimator == "common", year <= 1995)
scales <- sapply(panels, function(x) sd(c(x[, as.character(1955:1975)])))
unit_stats <- p0 |> mutate(window = ifelse(year <= 1975, "pre", period_of(year)),
                          squared = (gap_log / scales[outcome])^2) |>
  group_by(scenario, unit, outcome, window) |>
  summarise(mspe = mean(squared), mean_gap = mean(gap_log), .groups = "drop")
joint <- unit_stats |> group_by(scenario, unit, window) |>
  summarise(mspe = mean(mspe), mean_gap = NA_real_, .groups = "drop") |> mutate(outcome = "joint")
stats <- bind_rows(unit_stats, joint)
pre <- stats |> filter(window == "pre") |> select(scenario, unit, outcome, pre_mspe = mspe)
ranks <- stats |> filter(window != "pre") |> left_join(pre, by = c("scenario", "unit", "outcome")) |>
  mutate(ratio = mspe / pre_mspe, directed = ifelse(outcome == "lnGDP_pw", -mean_gap, mean_gap)) |>
  group_by(scenario, outcome, window) |>
  mutate(n = n(), signed_rank = min_rank(directed), ratio_rank = min_rank(desc(ratio))) |>
  ungroup() |> filter(unit == "ESP")
stopifnot(all(ranks$n == 24), nrow(ranks) == 16)
save_result(ranks, "placebo_decades.csv")
save_result(unit_stats,"country_scores.csv")
# Keep the joint diagnostic in the CSV. Table C.1 pairs each outcome's
# signed rank with its post/pre-MSPE ratio and ratio rank.
rows <- character()
for (k in outcomes) {
  row <- labels[k]
  for (period in periods) {
    z <- subset(ranks, outcome == k & window == period & scenario == "spain_included")
    row <- c(row, z$signed_rank, mathnum(z$ratio), z$ratio_rank)
  }
  rows <- c(rows, tex_row(row))
}
table_file("placebo_ranks.tex", "lrrrrrr", c(
  tex_row("", "\\multicolumn{3}{c}{1976--1985}", "\\multicolumn{3}{c}{1986--1995}"),
  "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
  tex_row("", "Gap rank", "Ratio", "Ratio rank", "Gap rank", "Ratio", "Ratio rank")), rows)

# The four donor pools use the same three-outcome objective. Group them
# together, then vary the start date or the set of outcomes matched.
pool_gaps <- bind_rows(base, expanded, read_result("added_donor_intervals.csv")) |>
  transmute(model = pool, period, outcome, estimate_pct = gap_pct,
            lower_pct = scpi_lower_pct, upper_pct = scpi_upper_pct)
start <- intervals |> filter(start == 1960, model == "common") |> mutate(model = "start_1960")
pairs <- intervals |> filter(start == 1955, model %in% c("pw_lp", "pc_pw", "pc_lp"))
comparisons <- bind_rows(pool_gaps, select(start, all_of(names(pool_gaps))),
                         select(pairs, all_of(names(pool_gaps))))
headings <- c(oecd = "OECD (23 donors)", regional_complete_plus_east_asia = "Expanded (35 donors)",
  oecd_plus_greece = "OECD plus Greece", oecd_plus_portugal = "OECD plus Portugal",
  start_1960 = "OECD, Start in 1960", pw_lp = "Match $Y/L$ and $L/P$",
  pc_pw = "Match $Y/P$ and $Y/L$", pc_lp = "Match $Y/P$ and $L/P$")
stopifnot(nrow(comparisons) == 48L, !anyDuplicated(comparisons[c("model","period","outcome")]))
rows <- character()
estimates <- list()
for (m in names(headings)) {
  x <- subset(comparisons, model == m)
  x <- x[match(paste(rep(periods, each = 3), rep(outcomes, 2)), paste(x$period, x$outcome)), ]
  stopifnot(all(x$lower_pct < x$estimate_pct & x$estimate_pct < x$upper_pct))
  estimates[[m]] <- x$estimate_pct
  if (m %in% c("oecd_plus_greece", "start_1960", "pw_lp")) {
    rows <- c(rows, "\\midrule")
  }
  rows <- c(rows, tex_row(headings[m], mathnum(x$estimate_pct)),
            tex_row("", bounds(x$lower_pct, x$upper_pct)))
}
# Compute each column's spread before rounding the individual percentage gaps.
spreads <- apply(do.call(rbind, estimates), 2, function(x) diff(range(x)))
rows <- c(rows, "\\midrule", tex_row("Range (pp)", mathnum(spreads)))
table_file("design_checks.tex", "lcccccc", c(
  tex_row("", "\\multicolumn{3}{c}{1976--1985}", "\\multicolumn{3}{c}{1986--1995}"),
  "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
  tex_row("Specification", "$Y/P$", "$Y/L$", "$L/P$", "$Y/P$", "$Y/L$", "$L/P$")),
  rows, full = TRUE)

loo <- read_result("omission_paths.csv") |>
  filter(between(year, 1976, 1995)) |>
  group_by(omitted_code, outcome, period = period_of(year)) |>
  summarise(estimate_pct = percent(mean(gap_log)), .groups = "drop")
stopifnot(nrow(loo) == 18L)
save_result(loo, "positive_donor_omissions.csv")

rows <- character()
for (k in outcomes) {
  x <- subset(base, outcome == k)
  x <- x[match(periods, x$period), ]
  if (k != outcomes[1]) rows <- c(rows, "\\addlinespace[4pt]")
  rows <- c(rows, tex_row(labels[k], mathnum(x$gap_pct)),
            tex_row("\\quad SCPI", bounds(x$scpi_lower_pct, x$scpi_upper_pct)),
            tex_row("\\quad Conformal", bounds(x$conformal_lower_pct, x$conformal_upper_pct)))
}
table_file("inference_check.tex", "lcc",
  tex_row("Outcome", "1976--1985", "1986--1995"), rows, full = TRUE)

stopifnot(all(file.size(file.path(dest, c("annual_levels.pdf", "annual_gaps.pdf", "pretreatment_errors.pdf"))) > 3000))
