# Sensitivity analyses ----------------------------------------------------

## Load functions
source("R/_bayes.R")

## Load datasets
load("data/climacteric.RData")
load("data/climacteric_imputed.RData")

## Fewer imputed datasets than in the main analysis, to save time
some_imputed <- climacteric_imputed[1:20]

# Bayesian models ---------------------------------------------------------

## Skeptical prior
skeptical <- bayes_all(
  some_imputed,
  names(outcomes),
  climacteric,
  prior_sd = prior_skeptical
)

## Women with observed data only
observed_only <- bayes_all(
  list(climacteric),
  names(outcomes),
  climacteric,
  chains = 4
)

## Women assessed with the full battery only: ACE-R totals of the short
## battery have an unusual distribution (see docs/index.qmd). Measures observed
## in fewer than 20 of these women are not modeled.
full_battery <- climacteric[battery == "Full battery"]
n_available <- full_battery[, colSums(!is.na(.SD)), .SDcols = predictors$predictor]

## Same models, restricted to these women and to the measures they have
full_only <- bayes_all(
  lapply(some_imputed, function(d) d[battery == "Full battery"]),
  names(outcomes),
  full_battery,
  predictor_names = names(n_available)[n_available >= 20]
)

## One table, with a column that names each analysis
sensitivity <- rbind(
  data.table(analysis = "Skeptical prior", skeptical),
  data.table(analysis = "Observed data only", observed_only),
  data.table(analysis = "Full battery only", full_only)
)

# Classical models --------------------------------------------------------

## Least squares with HC3 standard errors and false discovery rate, the first
## analysis of these data
classical <- fit_all(climacteric_imputed, names(outcomes), climacteric)
classical[, family := fifelse(outcome == "ace_total", "Total", "Domains")]
classical[, p_fdr := p.adjust(p, method = "BH"), by = .(family, block)]

# Export ------------------------------------------------------------------

## Results read by the report
fwrite(sensitivity, "output/sensitivity.csv")
fwrite(classical, "output/classical.csv")
