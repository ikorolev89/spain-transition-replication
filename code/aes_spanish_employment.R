# Spanish employment, 1974–1985. Run from the project root after aes_revision_exhibits.R.
# Rscript --vanilla code/aes_spanish_employment.R
# Recreate the derived inputs first by appending /path/to/eee2015-07_DATOS.zip.
#
# Ángel de la Fuente (2015), FEDEA, Estudios sobre la Economía Española 2015/07,
# RegDat_EPA_nac_v20. Sections 4–6 explain the annual series and the historical
# adjustments. See p. 56, Table 8 for the workbook and p. 22 n. 27 for the
# reconstructed ages 14–15 component, assumed to reach zero by 1984.
# https://documentos.fedea.net/pubs/eee/eee2015-07.pdf
# https://www.fedea.net/docs/eee2015-07_DATOS.zip (accessed 2026-12-16)
# ZIP SHA-256 c5322c897d5735ea6f6d6e8b4ea6ea937ebdbf5e1dba8e27d19eaf88c40c9b53
# PWT 11.0, Data sheet, Spanish emp and pop, https://doi.org/10.34894/FABVLR

years <- 1974:1985
base <- years == 1975
post <- years >= 1976
index <- function(x) 100 * x / x[base]
derived <- "data/spain_employment_indices.csv"

extract_indices <- function(archive) {
  member <- "datos para colgar/NacDat_EPA_v20_64_14.xls"
  path <- unzip(archive, files = member, exdir = tempdir(), junkpaths = TRUE)
  stopifnot(length(path) == 1L, file.exists(path))
  # Pin the workbook, allowing for repackaging of the ZIP.
  if ("sha256sum" %in% getNamespaceExports("tools")) {
    stopifnot(tools::sha256sum(path) ==
                "f3267c03cd1149d1e7759c4184284c0a57d0d150fa705b147535c35403658f86")
  } else {
    stopifnot(tools::md5sum(path) == "9ca6e2eaf0dae7309ece2a4dd7667dc1")
  }
  # Sheet 2, final linked annual series. M:X = 1974:1985. The counts are
  # thousands of people. Keep calculated indices only.
  x <- as.matrix(readxl::read_xls(path, sheet = "2. serie final enlazada",
    range = "M6:X16", col_names = FALSE, .name_repair = "minimal"))
  lf16  <- x[3, ]  # row 8, labor force
  emp16 <- x[4, ]  # row 9, employed
  un16  <- x[5, ]  # row 10, unemployed
  emp14 <- x[11, ] # row 16, employed aged 14 and over
  stopifnot(all(x[1, ] == years), max(abs(lf16 - emp16 - un16)) < 1e-8,
            max(abs(un16 / lf16 - x[8, ])) < 1e-12,
            max(abs(emp14 - emp16 - x[10, ])) < 1e-8)
  data.frame(year = years, epa16_index = index(emp16), epa14_index = index(emp14),
             row.names = NULL)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply either no argument or the path to the FEDEA ZIP.")
if (length(args)) write.csv(extract_indices(args[1]), derived, row.names = FALSE)
epa <- read.csv(derived)
stopifnot(identical(epa$year, years), all(is.finite(as.matrix(epa))),
          all(epa$epa16_index > 0), all(epa$epa14_index > 0),
          epa$epa16_index[base] == 100, epa$epa14_index[base] == 100)

# Keep the baseline 1955–1975 intercept and weights and all donor paths fixed.
pwt <- as.data.frame(readxl::read_xlsx("data/pwt110.xlsx", sheet = "Data"))
es <- subset(pwt, countrycode == "ESP" & year %in% years, c(year, emp, pop))
es <- es[order(es$year), ]
paths <- read.csv("output/aes_revision/alternative_paths.csv")
fit <- subset(paths, pool == "oecd" & scenario == "spain_included" & unit == "ESP" &
                    estimator == "common" & outcome == "lnLP" & year %in% years)
fit <- fit[order(fit$year), ]
stopifnot(nrow(es) == length(years), nrow(fit) == length(years),
          all(es$year == years), all(fit$year == years),
          max(abs(log(es$emp / es$pop) - fit$actual_log)) < 1e-12)
g <- log(es$emp / es$pop) - fit$synthetic_log
stopifnot(max(abs(g - fit$gap_log)) < 1e-12)

# Replace only Spain's employment growth after 1975. Anchor each EPA series
# to PWT employment in 1975. Age coverage differs across sources. These are
# conditional measurement checks with the original counterfactual bounds.
pwt_index <- index(es$emp)
replace_growth <- function(epa_index) {
  new_emp <- ifelse(post, es$emp[base] * epa_index / 100, es$emp)
  log(new_emp / es$pop) - fit$synthetic_log
}
# Separately remove a hypothetical permanent reporting shift equal to the
# entire 1975–1976 change in Spain's log L/P gap. This assumes a full-year
# step beginning in 1976. Neither exercise estimates the size of a break.
step <- g[years == 1976] - g[base]
gaps <- cbind(pwt = g, epa16_growth = replace_growth(epa$epa16_index),
              epa14_growth = replace_growth(epa$epa14_index),
              remove_step = g - step * post)
stopifnot(max(abs(gaps[years == 1976, "remove_step"] - g[base])) < 1e-12,
          max(abs(diff(gaps[post, "remove_step"]) - diff(g[post]))) < 1e-12,
          max(abs(gaps[post, "epa16_growth"] - g[post] -
                  log(epa$epa16_index[post] / pwt_index[post]))) < 1e-12,
          max(abs(gaps[post, "epa14_growth"] - g[post] -
                  log(epa$epa14_index[post] / pwt_index[post]))) < 1e-12)
annual <- data.frame(year = years, pwt_index, epa16_index = epa$epa16_index,
                     epa14_index = epa$epa14_index, 100 * gaps)
names(annual)[5:8] <- paste0(colnames(gaps), "_log_points")
mean_gap <- colMeans(gaps[post, ])
checks <- data.frame(scenario = colnames(gaps),
  change_1975_1976_log_points = 100 * (gaps[years == 1976, ] - gaps[base, ]),
  change_1976_1985_log_points = 100 * (gaps[years == 1985, ] - gaps[years == 1976, ]),
  mean_1976_1985_log_points = 100 * mean_gap,
  gap_1976_1985_pct = 100 * expm1(mean_gap), row.names = NULL)

# Only Spain's observed outcome changes. The SCPI counterfactual is fixed.
# For conformal inference, if h and candidate c both rise by delta, the
# observed residual r_i falls by w_i1*delta, so r_i + w_i1*c is unchanged.
# The interval for the gap therefore translates in logs under either method.
read_output <- function(name) read.csv(file.path("output/aes_revision", paste0(name, ".csv")))
sc <- subset(read_output("scpi_decades"), start == 1955 & model == "common" &
             period == "1976-1985" & outcome == "lnLP")
cf <- subset(read_output("conformal_decades"), method == "full_conformal" &
             target == "1976-1985" & outcome == "lnLP")
hold <- subset(read_output("pool_start_holdout"), pool == "oecd" &
               train_start == 1955 & train_end == 1970 & estimator == "common")
stopifnot(nrow(sc) == 1, nrow(cf) == 1, nrow(hold) == 1,
          max(abs(c(sc$estimate, cf$estimate) - mean_gap["pwt"])) < 1e-8,
          hold$employment_rms_100log > 0)
delta <- mean_gap - mean_gap["pwt"]
checks$shift_log_points <- 100 * delta
for (name in c("scpi", "conformal")) {
  bounds <- if (name == "scpi") sc else cf
  for (side in c("lower", "upper")) {
    checks[[paste0(name, "_", side, "_pct")]] <- 100 * expm1(bounds[[side]] + delta)
  }
}
# Distance the projected mean log L/P would have to fall for the SCPI
# upper endpoint to reach zero. This is a magnitude check, not a test.
checks$scpi_distance_to_zero_log_points <- -100 * (sc$upper + delta)
checks$scpi_distance_in_holdout_rmspe <- checks$scpi_distance_to_zero_log_points /
  hold$employment_rms_100log

out <- "output/aes_revision/spanish_employment"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(annual, file.path(out, "annual.csv"), row.names = FALSE)
write.csv(checks, file.path(out, "sensitivity.csv"), row.names = FALSE)
print(checks, digits = 6, row.names = FALSE)
