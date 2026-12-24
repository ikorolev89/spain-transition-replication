# Rebuild Table A.3 and Figure A.1 using the two fits from aes_four_outcome.R.
options(device = function(...) stop("An explicit graphics device is required"))
library(ggplot2)
dest <- "output/aes_revision/four_outcome"
scores <- read.csv(file.path(dest, "prediction_errors.csv"))
decomp <- read.csv(file.path(dest, "decomposition_log_points.csv"))
paths <- read.csv(file.path(dest, "annual.csv"))
models <- c("baseline", "four_outcome")
periods <- c("1975", "1976-1985", "1986-1995")
vars <- c("lnGDP_pc", "lnGDP_pw", "lnLW", "lnShare", "lnLP")
cols <- c("pc", "pw", "lw", "age", "lp")
labels <- c("GDP per capita", "GDP per worker", "Employment ($L/W$)",
            "Working-age share ($s$)", "Employment ($L/P$)")
pair <- function(x, y) {
  z <- x[y, , drop = FALSE]
  stopifnot(nrow(z) == 2L, setequal(z$spec, models))
  z[match(models, z$spec), , drop = FALSE]
}
row_tex <- function(x) paste0(paste(x, collapse = " & "), " \\\\")
decades <- read.csv(file.path(dest, "decades.csv"))
# The baseline does not fit L/W or s directly. The country-level procedure
# covers both components under either fit. Transform endpoints to log points.
rows <- lapply(seq_along(vars), function(i) {
  rmse <- pair(scores, scores$outcome == vars[i])$holdout_rmspe
  avg <- vapply(periods, function(p) pair(decomp, decomp$period == p)[[cols[i]]], numeric(2))
  z <- do.call(rbind, lapply(periods[-1], function(p) {
    pair(decades, decades$period == p & decades$outcome == vars[i])
  }))
  lo <- 100 * log1p(z$conformal_lower_pct / 100)
  hi <- 100 * log1p(z$conformal_upper_pct / 100)
  stopifnot(max(abs(z$gap_log_points - c(avg[, -1]))) < 1e-6,
            all(lo < z$gap_log_points & z$gap_log_points < hi))
  c(if (i > 1) "\\addlinespace[2pt]",
    row_tex(c(labels[i], sprintf("$%.2f$", c(rmse, avg)))),
    row_tex(c(rep("", 5), sprintf("$[%.1f,%.1f]$", lo, hi))))
})
writeLines(c(
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lcccccccc@{}}", "\\toprule",
  row_tex(c("", sprintf("\\multicolumn{2}{c}{%s}",
                       c("RMSE", "1975", "1976--1985", "1986--1995")))),
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}",
  row_tex(c("Outcome", rep(c("Three", "Four"), 4))),
  "\\midrule", unlist(rows), "\\bottomrule", "\\end{tabular*}"
), file.path(dest, "comparison.tex"))

# Both paths use the full 1955-75 fits. A common vertical scale would
# obscure the small discrepancies in age composition before 1976.
plot_data <- subset(paths, outcome %in% vars[1:4] & year <= 1995)
stopifnot(nrow(plot_data) == 2L * 4L * 41L)
plot_data$outcome <- factor(plot_data$outcome, levels = vars[1:4],
  labels = c("GDP per capita", "GDP per worker", "Employment per working-age resident",
             "Share of residents aged 15-64"))
plot_data$spec <- factor(plot_data$spec, levels = models,
  labels = c("Three outcomes (baseline)", "Four outcomes"))
p <- ggplot(plot_data, aes(year, gap_log_points)) +
  annotate("rect", xmin = 1955, xmax = 1975.5, ymin = -Inf, ymax = Inf, fill = "#ECF1F4") +
  geom_hline(yintercept = 0, colour = "grey52", linewidth = .34) +
  geom_vline(xintercept = 1975.5, colour = "grey65", linewidth = .28) +
  geom_line(aes(colour = spec, linetype = spec), linewidth = .67) +
  geom_point(data = subset(plot_data, year == 1975), aes(colour = spec),
             size = 1.65, show.legend = FALSE) +
  facet_wrap(~outcome, scales = "free_y", ncol = 2, axes = "all_x") +
  scale_colour_manual(values = c("#145573", "#AF522B")) +
  scale_linetype_manual(values = c("solid", "42")) +
  scale_x_continuous(breaks = seq(1955, 1995, 10), expand = expansion(mult = c(.005, .03))) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 4), expand = expansion(mult = .1)) +
  labs(x = NULL, y = NULL, colour = NULL, linetype = NULL) +
  theme_minimal(base_size = 10, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "grey89", linewidth = .27),
        strip.text = element_text(size = 9.2, face = "bold", hjust = 0, colour = "grey15",
                                  margin = margin(0, 0, 3, 0)),
        panel.spacing.x = grid::unit(1.3, "lines"), panel.spacing.y = grid::unit(.85, "lines"),
        axis.text = element_text(size = 9.2, colour = "grey20"),
        legend.position = "bottom", legend.key.width = grid::unit(2.2, "lines"),
        legend.margin = margin(3, 0, 0, 0), plot.margin = margin(4, 8, 0, 3))
ggsave(file.path(dest, "annual_gaps.pdf"), p, width = 6.45, height = 3.8,
       device = grDevices::pdf, useDingbats = FALSE, encoding = "WinAnsi.enc")
