# Decomposing the GDP per Capita Gap During Spain’s Democratic Transition

Cristino Abril De Maya and Ivan Korolev

[Download the replication package (ZIP)](https://github.com/ikorolev89/spain-transition-replication/releases/download/v1.0/Spain_AES_replication.zip) · [Read the paper (PDF)](paper/spain_multi_outcome_scm_aes_revision.pdf) · [Find a table or figure](#finding-a-result)

We compare Spain with a weighted combination of 23 OECD economies. The baseline uses common donor weights for GDP per capita, GDP per worker, and the employment-to-population ratio. We estimate the weights over 1955–1975 and report gaps for 1976–1985 and 1986–1995. The annual paths extend through 2000.

## Check the supplied results

Unzip the package and open a terminal in the folder containing this file. After installing the [required software](#software), run the following commands to check the estimates, tables, prediction intervals, and coverage counts without re-estimating the models.

```sh
Rscript --vanilla code/aes_verify.R
make -f code/aes.mk verify-headline
```

The first command runs 20 checks and records the results in [verification.txt](output/aes_revision/verification.txt). The second checks 600 saved simulation intervals and the lag comparisons in Appendix B.1. To check the downloaded files themselves, run `shasum -a 256 -c SHA256SUMS.txt` before running any scripts.

## Reproduce the paper

The seven files in [data](data/) supply all inputs for the manuscript estimates, simulations, and exhibits. The [LaTeX source](paper/spain_multi_outcome_scm_aes_revision.tex) reads the tables and figures in [output/aes_revision](output/aes_revision/). The analysis runs offline once the software is installed and replaces the saved results in that folder. To regenerate the additional [1964–2014 employment plot](output/diagnostics/spanish_employment/employment_1964_2014.pdf), download the FEDEA workbook as described [below](#employment-and-labor-force-data).

To rebuild the paper, run the following command from the package root.

```sh
make -f code/aes.mk -j2
```

This estimates the empirical models, creates the exhibits, checks the results and builds the PDF. The [coverage simulations and lag comparison in Appendix B.1](#coverage-simulation-in-appendix-b1) run separately. Use `make -f code/aes.mk -j2 analysis` for everything through verification without LaTeX. Omitting `-j2` runs one job at a time. Each invocation re-estimates the models. The annual interval calculation is the longest step. On the reference machine, the two OECD interval scripts ran together in about 15 minutes. The holdout and expanded-pool run took about 3 minutes. The scripts report progress by model.

For Appendix A.4 alone, run `make -f code/aes.mk age`. This takes about two minutes on the reference machine. It reads the PWT workbook and UN extract, refits both models and regenerates [Table A.3](output/aes_revision/four_outcome/comparison.tex), [Figure A.1](output/aes_revision/four_outcome/annual_gaps.pdf) and the extra intervals in Appendix B.2. It runs independently of the other estimations.

### Software

The reference run used R 4.6.1 on Apple silicon, GNU Make and TeX Live 2026 with `latexmk`, pdfLaTeX, BibTeX and `econ.bst` from `econ-bst`. The [version record](output/aes_revision/session_info.txt) lists the R packages. Use **scpi 4.0.1**. The local code calls internal routines in that version and supplies its own score covariance and future-error bounds. It leaves the installed package unchanged. A separate R library can be selected with the `SCPI_LIBRARY` environment variable.

For a new R library, install the packages and their dependencies in R.

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("remotes", "Matrix", "osqp", "readxl", "dplyr", "tidyr",
                   "ggplot2", "scales", "CVXR", "clarabel", "ECOSolveR"))
remotes::install_version("scpi", version = "4.0.1", upgrade = "never")
```

If installing from source, use the compiler toolchain for your R distribution. Package and solver versions can affect numerical tolerances. The seed is 20261116, with 4,000 Gaussian draws per fit and target set. The script checks each decade result using two halves of those draws.

### Running the steps individually

The equivalent serial sequence is below. The first script creates the donor roster and annual paths used by the holdout and alternative donor pool scripts. The four-outcome comparison runs separately before the final checks.

```sh
Rscript --vanilla code/aes_design.R
Rscript --vanilla code/aes_pool_start_holdout.R
Rscript --vanilla code/aes_annual_intervals.R
Rscript --vanilla code/aes_decade_intervals.R
Rscript --vanilla code/aes_expanded_decade_intervals.R
Rscript --vanilla code/aes_added_donor_intervals.R
Rscript --vanilla code/aes_revision_exhibits.R
Rscript --vanilla code/aes_four_outcome.R
Rscript --vanilla code/aes_four_outcome_exhibits.R
Rscript --vanilla code/aes_spanish_employment.R
Rscript --vanilla code/aes_unemployment.R
Rscript --vanilla code/aes_verify.R
cd paper
latexmk -pdf -interaction=nonstopmode -halt-on-error spain_multi_outcome_scm_aes_revision.tex
```

## Data and attribution

- [Penn World Table 11.0](https://doi.org/10.34894/FABVLR), Groningen Growth and Development Centre. The [workbook](data/pwt110.xlsx) is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Please cite Robert C. Feenstra, Robert Inklaar, and Marcel P. Timmer (2015), [The Next Generation of the Penn World Table](https://doi.org/10.1257/aer.20130954), *American Economic Review*, 105(10), 3150–3182. See the [PWT download page](https://www.rug.nl/ggdc/productivity/pwt/). We removed the local folder path and last editor’s name from the workbook metadata. All worksheets are unchanged. The analysis uses `rgdpna`, `emp` and `pop` from the Data sheet, with country code and year as keys. The OECD roster is fixed in the code and listed in Appendix A.1. The three `country_codes_*.csv` files give candidate codes for the expanded pool. The script applies the sample-completeness and exclusion rules in Appendix A.1.
- United Nations, Department of Economic and Social Affairs, Population Division, [World Population Prospects 2024](https://population.un.org/wpp/downloads), Online Edition, table POP/F06-1, both sexes. © 2024 United Nations, [CC BY 3.0 IGO](https://creativecommons.org/licenses/by/3.0/igo/). [The extract](data/wpp2024_working_age_share.csv) covers Spain and 23 donors in 1955–2000. We select the 15–64 percentage in column AV of Estimates, divide by 100 and retain 1,104 country-year observations. To recreate it, download the [original workbook](https://population.un.org/wpp/assets/Excel%20Files/1_Indicator%20%28Standard%29/EXCEL_FILES/2_Population/WPP2024_POP_F06_1_POPULATION_PERCENTAGE_SELECT_AGE_GROUPS_BOTH_SEXES.xlsx) and run the following command from the project root with Python 3.9 or later. It uses only the standard library and overwrites the extract.

```sh
python3 code/aes_extract_age_shares.py /path/to/WPP2024_POP_F06_1_POPULATION_PERCENTAGE_SELECT_AGE_GROUPS_BOTH_SEXES.xlsx
```

### Employment and labor force data

The two checks run offline with the supplied derived inputs. After the main exhibits are available, run `Rscript --vanilla code/aes_spanish_employment.R` and `Rscript --vanilla code/aes_unemployment.R` to rerun just these checks. To recreate the inputs from the original publications, use the commands below. The original FEDEA workbook and OECD publications are available from their publishers.

- Ángel de la Fuente (2015), [Series enlazadas de los principales agregados nacionales de la EPA, 1964–2014](https://documentos.fedea.net/pubs/eee/eee2015-07.pdf), FEDEA, Estudios sobre la Economía Española 2015/07. The [source ZIP](https://www.fedea.net/docs/eee2015-07_DATOS.zip) contains `NacDat_EPA_v20_64_14.xls`. We index the two linked annual Spanish employment series to 1975 = 100 (sheet “2. serie final enlazada”, cells M9:X9 and M16:X16). [Calculated indices](data/spain_employment_indices.csv) include ages 16+ and 14+. The latter incorporates estimates for ages 14–15 (p. 22, note 27). We vary only the growth of Spanish employment after 1975, leaving the PWT population and synthetic path fixed. A separate scenario subtracts the full 1975–1976 change in the log gap from each gap in 1976–1985. These comparisons do not estimate the size of a statistical break.

The [measurement checks](output/aes_revision/spanish_employment/sensitivity.csv) also report conditional SCPI and conformal intervals. Take the change in Spain’s mean log gap relative to PWT and add it to each unrounded endpoint in logs before converting to percent. The SCPI counterfactual bounds are fixed. For the conformal calculation, a change of δ in Spain’s observed log outcome averaged over the decade raises both its estimated gap and the candidate gap by δ. For a donor that puts weight w on Spain, the observed residual falls by wδ, exactly offsetting the change in the imputation. Neither interval accounts for uncertainty about which series to use. The last two columns give the distance of the SCPI upper endpoint from zero in log points and in multiples of the out-of-sample RMSE for 1971–1975 using the fixed fit through 1970.

- OECD (2000), [Labour Force Statistics 1999](https://doi.org/10.1787/lfs-1999-en-fr), Part I, pp. 2, 4, 10, 12, 14, 18 and 24. See p. 241 on the age adjustment for Spain before 1976. For Spain, France, Italy and Japan, [the derived file](data/aes_unemployment_changes.csv) gives changes from 1975 in each log ratio, multiplied by 100. `E` and `F` are total employment and total labor force and `W` counts residents aged 15–64. With the active baseline weights we compare changes in log(E/W), log(E/F) and log(F/W) through 1985. These changes use OECD series throughout and describe a different employment series from the baseline PWT and UN calculation. Because the counts do not always reconcile, we also calculate log(1 − U/F) from reported unemployment. National definitions vary and F includes people outside ages 15–64.
- The accompanying calculations also use civilian counts from *Labour Force Statistics* and standardized rates from OECD (1994), [OECD Economic Outlook, Volume 1994 Issue 2](https://doi.org/10.1787/eco_outlook-v1994-2-en), Annex Table 21, p. A24. The Outlook flags a French break between 1982 and 1983. The sensitivity sets that single annual change in log(1 − u) to zero. Subtracting the standardized-rate component from the PWT/UN gap gives a residual that includes discrepancies in coverage. It cannot be used as a measured participation rate.

When sharing work based on the OECD data, retain these citations and require subsequent users to do the same under the [OECD terms of use, Section 3](https://www.oecd.org/en/about/terms-conditions.html).

The optional extraction script for the [OECD labor force PDF](https://www.oecd.org/content/dam/oecd/en/publications/reports/2000/02/labour-force-statistics-1999_g1ghge44/lfs-1999-en-fr.pdf) and the [Outlook PDF](https://www.oecd.org/content/dam/oecd/en/publications/reports/1994/12/oecd-economic-outlook-volume-1994-issue-2_g1g2e310/eco_outlook-v1994-2-en.pdf) checks both SHA-256 hashes. We used Python 3.12 with `pypdf==6.21.4`. The FEDEA step also runs the employment comparison and requires the output of `aes_design.R`.

```sh
Rscript --vanilla code/aes_spanish_employment.R /path/to/eee2015-07_DATOS.zip
python3 code/aes_unemployment_extract.py /path/to/lfs-1999-en-fr.pdf /path/to/eco_outlook-v1994-2-en.pdf
Rscript --vanilla code/aes_unemployment.R
```

**Section 4.2 employment comparison.** The replication figure ([PDF](output/diagnostics/spanish_employment/employment_1964_2014.pdf), [PNG](output/diagnostics/spanish_employment/employment_1964_2014.png)) compares PWT employment in Spain with both survey series over their full overlap, 1964–2014. The annual growth rate is 100 times the proportional change from the previous year. Using the supplied indices, `code/aes_verify.R` checks the 1.4–1.6% declines in 1975 and the 0.8–1.5 percentage point differences between each survey growth rate and PWT growth in 1976–1979.

To regenerate the full figure, supply the [FEDEA source ZIP](https://www.fedea.net/docs/eee2015-07_DATOS.zip) or its original workbook. The script reads years and employment counts from rows 6, 9 and 16 of the same sheet (columns C–BA), converts thousands to millions, and matches them to Spain's PWT `emp`. It writes a CSV and a PDF, plus a PNG if `pdftoppm` is installed.

```sh
Rscript --vanilla code/plot_spanish_employment.R /path/to/eee2015-07_DATOS.zip
```

| File | SHA-256 |
| --- | --- |
| FEDEA source ZIP | `c5322c897d5735ea6f6d6e8b4ea6ea937ebdbf5e1dba8e27d19eaf88c40c9b53` |
| Spanish employment indices | `18d982026b0367ad8099cacdd30b86c8d1700fc314e11a00d32448e07d4f8478` |
| OECD log changes | `d99a8d36e947c71883c23731b77074672b93f618be8c9618cc1210a415d357fb` |
| PWT 11.0 workbook | `efa26fbf93ba7273b0441ae13cd84f2047ae888b2cc506dc09fc8241b084aa92` |
| Original UN workbook | `82a72215a68a0c6a2060dd33adf38b9e6f3997c2653dc3eda0150f8d68d861b7` |
| UN extract | `08d950b3ef61b534da753b83dc537a0544fe4862434d9884bccfb6a617f69a35` |

## Finding a result

Files below are in `output/aes_revision/`. The three outcome codes `lnGDP_pc`, `lnGDP_pw` and `lnLP` denote log output per capita, log output per worker and the log employment-to-population ratio. Table 2 compares geometric means using 100 times the exponential of the mean log gap minus 100. Figures 1 and 3 give employment differences in percentage points.

| Exhibit | Numerical sources |
| --- | --- |
| Table 1 | `scpi_weights.csv`, `donor_weights.tex` |
| Table 2 | `scpi_decades.csv`, `country_paths.csv`, `pool_start_holdout_paths.csv` |
| Table A.1 | `scpi_decades.csv`, `expanded_intervals.csv`, `added_donor_intervals.csv`, `alternative_paths.csv` |
| Appendix A.1 and A.2 | `donor_roster.csv`, `positive_donor_omissions.csv`, `objective_fit.csv` |
| Figure 1, Table A.2 | `pretreatment_errors.csv`, `pool_start_holdout.csv`, `pool_start_holdout_paths.csv`, `holdout_weights.csv` |
| Appendix A.2, annual refitting | [Annual predictions and signed errors](output/aes_revision/start_year_holdout_paths.csv) and [out-of-sample RMSEs](output/aes_revision/start_year_holdout.csv) |
| Sections 2 and 4.1 | Compare `common` in `holdout_weights.csv` and the 1955 start in `scpi_weights.csv`. Figure 1's 1974 and 1975 errors use weights fitted through 1970. |
| Figures 2 and 3 | `annual_levels.csv`, `annual_gaps.csv`, `scpi_annual.csv` |
| Section 3.2 | `oecd_scpi_data()$scales` in `code/scpi_oecd_helpers.R`. The verifier recomputes the quadratic coefficients. |
| Section 4.2, 1975 comparison and employment measurement | `four_outcome/decomposition_log_points.csv`, `spanish_employment/annual.csv` and `spanish_employment/sensitivity.csv` |
| Section 4.3, labor force | `unemployment/annual.csv` and `unemployment/summary.csv`. Use the 1976–1985 mean minus 1975 column, in log points. |
| Appendix B.1 | `headline/lag_sensitivity.csv`, `headline/replications.csv`, `headline/coverage.csv` and the earlier annual results described below |
| Section 4.2 | `decomposition.csv` includes the earlier 1976–1986 window for comparison only |
| Section 4.3 | `age_annual.csv`, `age_comparison.csv`, `age_decomposition.csv` use 100 times log gaps and the 1955–1975 weights |
| Table A.3 and Figure A.1 | In `four_outcome/`, see `prediction_errors.csv`, `decomposition_log_points.csv`, `decades.csv`, `annual.csv`, `holdout.csv` and `weights.csv` |
| Appendix B.2, four-outcome fit | `four_outcome/decades.csv` and `four_outcome/scpi_diagnostics.csv` |
| Table B.1 | `scpi_decades.csv`, `conformal_decades.csv` |
| Appendix B and expanded pool | `conformal_decades.csv`, `employment_sensitivity.csv`, `donor_pool_decade_intervals.csv`, `expanded_draw_checks.csv` |
| Appendix C | `country_paths.csv`, `country_scores.csv`, `placebo_decades.csv`, `objective_fit.csv` |

For Appendix A.2, `code/aes_revision_exhibits.R` compares the common-weight OECD fits starting in 1955 or 1960. In `start_year_holdout_paths.csv`, the last training year (`train_end`) is 1970 for the fixed fit and the year before each prediction for the rolling fit. The column `gap_log_points` gives 100 times the observed log outcome minus 100 times the synthetic log outcome. For the employment-to-population ratio, `employment_gap_pp` gives the difference in percentage points. With a 1955 start, the 1975 errors were −0.26 percentage points for the fixed fit and −0.57 for the rolling fit.

Table 2 compares in-sample RMSEs for 1955–1975 with out-of-sample RMSEs for 1971–1975 using fits through 1970. Tables A.2 and A.3 report out-of-sample RMSEs for the same five years.

Tables 2 and A.1 report approximate marginal 95% SCPI prediction intervals below the decade estimates. Table A.1 starts with the 23- and 35-donor fits. The next two rows add Greece or Portugal to the baseline, one at a time. To rebuild these two comparisons, run `make -f code/aes.mk additions`. Table B.1 compares SCPI and country-level conformal intervals for the same baseline gaps.

Table C.1 reports the three outcome-specific rows for Spain under `spain_included` in `placebo_decades.csv`. The file also retains the joint post/pre-MSPE ratios and ranks and the results excluding Spain from the placebo donor pools. Appendix C uses `objective_fit.csv` to compare the two normalizations of pre-treatment fit.

The four-outcome fit matches both GDP measures, log persons engaged per working-age resident (`lnLW`) and the log share aged 15–64 (`lnShare`). The log employment-to-population ratio is their sum. Both fits use the same 23 donors. The holdout re-estimates all quantities using 1955–1970. The 1975 and decade gaps use weights estimated through 1975. The baseline uses two component coordinates for SCPI, so its SCPI columns for the two demographic components are empty. The four-outcome fit uses three component coordinates and includes the penalty on their sum. Table A.3 uses country-level conformal prediction intervals for both fits. The exhibit script converts each percentage endpoint `x` to log points with `100 * log1p(x / 100)`. The holdout errors and fitted 1975 gaps are descriptive.

The files `scpi_oecd_helpers.R`, `scpi_pair_helpers.R` and `scpi_validation_helpers.R` contain the fitting and prediction routines. `unit_conformal_helpers.R` implements the country comparison. The `aes_*.R` entry points set the actual windows, draws and seed used in the paper.

## Coverage simulation in Appendix B.1

### Pooled employment gap in 1976–1985

Use `make -f code/aes.mk verify-headline` to verify the supplied [results](output/aes_revision/headline/coverage.csv) from all 600 sets of endpoints. To run the experiment starting with PWT, use the following commands. The run took about 2½ minutes with eight workers on the reference machine. Omit `WORKERS=8` for serial execution. On Windows the script uses one worker. The run replaces results only in `output/aes_revision/headline/`. The optional `resume` mode checks matching code, data and environment before continuing a checkpoint.

```sh
Rscript --vanilla code/aes_headline.R pilot 2
make -f code/aes.mk headline WORKERS=8
make -f code/aes.mk verify-headline
```

The simulated outcomes use the fitted common-weight paths and correlated Gaussian errors. Both stationary designs hold the 23 donors fixed. We estimate component AR(1) coefficients and a residual covariance (21 years, four fitted degrees of freedom), then also use persistence 0.85 in both series with the same stationary covariance. Within each of 200 paired replications the program refits the weights and intercepts and uses 1,000 draws per interval. It generates paths through 1986 to pair the random numbers with the annual comparison below. Only 1976–1985 enters the decade mean. The seeds and file hashes are in [run_info.txt](output/aes_revision/headline/run_info.txt). This record retains the hash of the workbook used for the original run, before the metadata changes described above. Use the `run` command through Make to start a new simulation. Use `resume` only for a checkpoint created with the same local files and software.

Both stationary designs cover zero in 200/200 replications. A paired stress test shifts untreated log employment-to-population and log GDP per capita by −0.05 after 1975 in the first design. This leaves the fit unchanged and shifts both endpoints by −0.05. Coverage falls to 171/200. The summary includes 95% Wilson intervals for Monte Carlo uncertainty. [The empirical lag check](output/aes_revision/headline/lag_sensitivity.csv) uses 4,000 draws and maximum Bartlett lags of 0, 2 and 4. The lag-2 interval matches Table 2.

### Separate GDP per capita interval in 1986

For this experiment use the `prepare`, `simulate`, and `summarize` modes of `scpi_oecd_validate.R`. Its other modes concern earlier analyses outside this paper. The annual simulation uses 200 replications per design and 1,000 Gaussian draws per interval. Its 1976–1986 averages are excluded from the decade comparison above. The empirical intervals in Figure 3 use 4,000 draws.

To check the counts from the supplied endpoints, run the following in R from the project root. The calibrated and more persistent designs should give 178 and 166 intervals containing zero, respectively.

```r
folder <- "output/robustness/scpi_oecd_validation"
x <- read.csv(file.path(folder, "coverage_replications.csv"))
z <- subset(x, method == "separate" & outcome == "lnGDP_pc" & target == "1986" &
              scenario %in% c("ar_gaussian", "strong_ar_gaussian"))
with(z, table(scenario, covers_zero = lower <= 0 & upper >= 0))
```

The same results appear in `coverage_summary.csv`. The file `simulation_calibration.csv` gives the two estimated autoregressive coefficients. To regenerate the full simulation from the original data, run these commands from the project root in a new shell. Use a fresh output directory because the simulation resumes from saved checkpoints.

```sh
export SCPI_VALIDATION_OUTPUT=output/coverage_rerun
Rscript --vanilla code/scpi_oecd_validate.R prepare
Rscript --vanilla code/scpi_oecd_validate.R simulate 1 1
Rscript --vanilla code/scpi_oecd_validate.R summarize
```
