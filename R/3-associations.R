# Main analysis -----------------------------------------------------------
#
# Bayesian robust regressions of the ACE-R total and its five domains on each
# laboratory and reproductive measure, adjusted for age and education. All
# women, with multiple imputation.

## Load functions
source("R/_bayes.R")

## Load datasets
load("data/climacteric.RData")
load("data/climacteric_imputed.RData")

# Fit models --------------------------------------------------------------

## Every measure against the total and the five domains
associations <- bayes_all(climacteric_imputed, names(outcomes), climacteric)

# How many effects of each level would appear by chance? ------------------

## Without any real effect, pd is roughly uniform between 0.5 and 1 when the
## prior is weak, so a share 2 * (1 - cut) of the tests exceeds each cut.
expected_by_chance <- data.table(
  threshold = evidence_cuts,
  observed  = sapply(evidence_cuts, function(cut) sum(associations$pd >= cut)),
  expected  = 2 * (1 - evidence_cuts) * nrow(associations)
)

# Export ------------------------------------------------------------------

## Results read by the figures, the report and the manuscript
fwrite(associations, "output/associations.csv")
fwrite(expected_by_chance, "output/expected_by_chance.csv")
