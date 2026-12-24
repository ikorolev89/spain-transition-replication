# Run from the project root. Each expensive fit starts with the data.
R = Rscript --vanilla
WORKERS ?= 1
.PHONY: all analysis pdf intervals annual decades expanded additions design holdout age exhibits labor verify headline verify-headline

all: analysis pdf
analysis: verify
intervals: annual decades
annual:
	$(R) code/aes_annual_intervals.R
decades:
	$(R) code/aes_decade_intervals.R
design:
	$(R) code/aes_design.R
holdout: design
	$(R) code/aes_pool_start_holdout.R
expanded: design
	$(R) code/aes_expanded_decade_intervals.R
additions: design
	$(R) code/aes_added_donor_intervals.R $(WORKERS)
age:
	$(R) code/aes_four_outcome.R
	$(R) code/aes_four_outcome_exhibits.R
exhibits: holdout intervals expanded additions
	$(R) code/aes_revision_exhibits.R
labor: exhibits
	$(R) code/aes_spanish_employment.R
	$(R) code/aes_unemployment.R
verify: labor age
	$(R) code/aes_verify.R
# The Monte Carlo experiments run separately from the empirical estimates.
headline:
	$(R) code/aes_headline.R run $(WORKERS)
verify-headline:
	$(R) code/aes_headline.R verify
pdf: analysis
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error spain_multi_outcome_scm_aes_revision.tex
