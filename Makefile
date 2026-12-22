# Climacteric and cognition: rebuild the analysis. Run `make help`.
#
# Only the steps whose code or inputs changed are run again.
# Works with GNU Make 3.81 (the version macOS ships) and later.

RSCRIPT ?= Rscript
QUARTO  ?= quarto

LIB   := R/_functions.R
BAYES := R/_functions.R R/_bayes.R R/robust_regression.stan R/robust_regression.rds
DATA  := data/climacteric.RData

RESULTS := output/descriptives.csv output/associations.csv output/sensitivity.csv \
           output/exploratory.csv output/focus_checks.csv figures/fig1-ace-total.png

.DEFAULT_GOAL := help
.PHONY: help all check results report manuscript

help:
	@echo "make check       test the model functions on simulated data (needs no study data)"
	@echo "make results     tables and figures, in output/ and figures/ (about 5 minutes)"
	@echo "make report      results report, in docs/index.html"
	@echo "make manuscript  manuscript in Word, if its source is available"
	@echo "make all         check, results and report"

all: check results report

check: R/robust_regression.rds
	$(RSCRIPT) R/check-functions.R

results: $(RESULTS)

report: docs/index.html

manuscript: manuscript/manuscript.docx

# Compiled once, before the scripts that use it
R/robust_regression.rds: R/robust_regression.stan
	$(RSCRIPT) -e 'source("R/_bayes.R")'
	@touch $@

$(DATA): data-raw/prep-data.R data-raw/raw_data.csv data-raw/given_names.csv
	$(RSCRIPT) data-raw/prep-data.R

data/climacteric_imputed.RData: R/2-impute.R $(LIB) $(DATA)
	$(RSCRIPT) R/2-impute.R

output/descriptives.csv: R/1-descriptives.R $(LIB) $(DATA)
	$(RSCRIPT) R/1-descriptives.R

output/associations.csv: R/3-associations.R $(BAYES) data/climacteric_imputed.RData
	$(RSCRIPT) R/3-associations.R

output/sensitivity.csv: R/4-sensitivity.R $(BAYES) data/climacteric_imputed.RData
	$(RSCRIPT) R/4-sensitivity.R

output/exploratory.csv: R/5-exploratory.R $(BAYES) $(DATA)
	$(RSCRIPT) R/5-exploratory.R

figures/fig1-ace-total.png: R/6-figures.R output/associations.csv $(DATA)
	$(RSCRIPT) R/6-figures.R

output/focus_checks.csv: R/7-paper-focus.R $(BAYES) $(DATA)
	$(RSCRIPT) R/7-paper-focus.R

docs/index.html: docs/index.qmd $(RESULTS)
	$(QUARTO) render docs/index.qmd

manuscript/manuscript.docx: manuscript/manuscript.qmd $(RESULTS)
	$(QUARTO) render manuscript/manuscript.qmd
