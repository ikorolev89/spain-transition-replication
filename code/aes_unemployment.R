# Descriptive accounting for the change in Spain's gap since 1975.
# Rscript --vanilla code/aes_unemployment.R
# Run from the project root with the results of aes_design.R and
# aes_revision_exhibits.R. The accompanying aes_unemployment_extract.py
# documents OECD sources and rebuilds the derived input from the two PDFs.
# The CSV supplied here contains 100 times within-country log changes.

root <- "output/aes_revision"
years <- 1975:1985
base <- years == 1975
post <- years > 1975
weights <- read.csv(file.path(root, "scpi_weights.csv"))
weights <- subset(weights, start == 1955 & model == "common")
active <- subset(weights, weight > 1e-6)
stopifnot(nrow(weights) == 23, !anyDuplicated(weights$donor),
          setequal(active$donor, c("FRA", "ITA", "JPN")),
          sum(abs(weights$weight[weights$weight <= 1e-6])) < 1e-8,
          abs(sum(active$weight) - 1) < 1e-8)
# Keep the fitted weights at full precision, dropping only solver noise.
# The fixed country intercepts cancel when subtracting the 1975 gap.
w <- c(ESP = 1, setNames(-active$weight, active$donor))
x <- read.csv("data/aes_unemployment_changes.csv")
stopifnot(nrow(x) == length(years) * length(w), setequal(x$countrycode, names(w)),
          all(table(x$year, x$countrycode) == 1), setequal(x$year, years),
          all(is.finite(as.matrix(x[-(1:2)]))), all(x[x$year == 1975, -(1:2)] == 0))
x <- x[order(match(x$countrycode, names(w)), x$year), ]

check_identity <- function(z) {
  stopifnot(max(abs(z$lfs_e_p - z$lfs_e_w - z$lfs_w_p)) < 1e-9,
            max(abs(z$lfs_e_w - z$lfs_e_lf - z$lfs_lf_w)) < 1e-9,
            max(abs(z$lfs_civil_e_w - z$lfs_civil_e_lf - z$lfs_civil_lf_w)) < 1e-9)
}
check_identity(x)

# LFS uses the Part I counts throughout. E and LF include armed forces.
# W is the population aged 15–64, so LF/W is not age-specific participation.
# E/LF and 1-U/LF differ in the published data. In France in 1984, for
# example, LF minus E exceeds U by 256,000. Keep the latter ratio separately.
# The civilian comparison divides civilian E by civilian LF.
gap <- function(z) as.vector(matrix(z, nrow = length(years)) %*% w)
annual <- data.frame(year = years, lapply(x[-(1:2)], gap))
check_identity(annual)

# Economic Outlook Annex Table 21 uses standardized rates and marks a French
# break between 1982 and 1983. Set that one annual log change to zero and
# retain all subsequent changes as a sensitivity, not a correction.
fr <- x$countrycode == "FRA"
z <- x$outlook_one_minus_rate
step <- z[fr & x$year == 1983] - z[fr & x$year == 1982]
z[fr & x$year >= 1983] <- z[fr & x$year >= 1983] - step
annual$outlook_flat_france_1983 <- gap(z)

# The original PWT/UN gaps use different series. Subtracting the standardized
# log(1-u) change leaves a mixed-source residual, not measured participation.
age <- subset(read.csv(file.path(root, "age_annual.csv")), year %in% years)
stopifnot(identical(age$year, years))
change <- function(v) v - v[base]
annual$baseline_e_p <- change(age$log_lp)
annual$baseline_e_w <- change(age$log_employment_per_working_age)
annual$baseline_w_p <- change(age$log_share)
annual$mixed_residual <- annual$baseline_e_w - annual$outlook_one_minus_rate
annual$mixed_residual_flat_france_1983 <- annual$baseline_e_w - annual$outlook_flat_france_1983
stopifnot(all(is.finite(as.matrix(annual))), all(annual[base, -1] == 0),
          max(abs(annual$baseline_e_p - annual$baseline_e_w - annual$baseline_w_p)) < 1e-9,
          max(abs(annual$outlook_flat_france_1983 - annual$outlook_one_minus_rate +
                  w["FRA"] * step * (years >= 1983))) < 1e-9)

results <- data.frame(measure = names(annual)[-1],
                      mean_1976_1985_minus_1975 = colMeans(annual[post, -1]),
                      year_1985_minus_1975 = unlist(annual[years == 1985, -1]))
dest <- file.path(root, "unemployment")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
write.csv(annual, file.path(dest, "annual.csv"), row.names = FALSE)
write.csv(results, file.path(dest, "summary.csv"), row.names = FALSE)
