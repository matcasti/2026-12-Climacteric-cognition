# Multiple imputation of missing values -----------------------------------
#
# Keeps every woman with a cognitive assessment in every model. ACE-R scores
# are complete, so only covariates, laboratory and reproductive measures are
# imputed.

## Load functions
source("R/_functions.R")
library(mice, warn.conflicts = FALSE)

## Load dataset
load("data/climacteric.RData")

# Settings ----------------------------------------------------------------

## Many datasets, because some markers are missing in more than half of the women
n_imputations <- 50
n_iterations <- 10

## Left out of the imputation model: IL-6 (too few values) and variables that
## are calculated from others or used only in R/5-exploratory.R
to_impute <- climacteric[, !c(
  "id",
  "battery",
  "il6",
  "ace_total",
  "years_since_menopause",
  "reproductive_span",
  "bmi",
  "hypertension",
  "diabetes",
  "beta_blockers",
  "gds"
)]

## Every measure is imputed from age, education and the five ACE-R domains,
## plus any other variable correlated with it (|r| > 0.2)
prediction <- quickpred(
  to_impute,
  mincor  = 0.2,
  include = c("age", "education", setdiff(names(outcomes), "ace_total"))
)

# Impute ------------------------------------------------------------------

## Predictive mean matching: imputed values are always observed ones
imputation <- mice(
  to_impute,
  m               = n_imputations,
  maxit           = n_iterations,
  predictorMatrix = prediction,
  method          = "pmm",
  seed            = 2026,
  printFlag       = FALSE
)

## Complete datasets, with the calculated variables added back
climacteric_imputed <- lapply(seq_len(n_imputations), function(i) {
  completed <- as.data.table(complete(imputation, i))

  ## Variables left out of the imputation, or calculated from imputed ones
  completed[, `:=`(
    battery           = climacteric$battery,
    ace_total         = climacteric$ace_total,
    reproductive_span = age_last_period - age_menarche
  )]

  ## Return the completed dataset
  completed[]
})

# Validate ----------------------------------------------------------------

## Every variable that enters a model
analyzed <- c(names(outcomes), predictors$predictor, "age", "education")

## Stop if something is still missing, a woman was lost or real data changed
stopifnot(
  "Values are still missing after imputation" =
    all(sapply(climacteric_imputed, function(d) !anyNA(d[, ..analyzed]))),

  "Women were lost" =
    all(sapply(climacteric_imputed, nrow) == nrow(climacteric)),

  "Observed values changed" =
    all(sapply(climacteric_imputed, function(d) {
      all(d$estradiol == climacteric$estradiol, na.rm = TRUE)
    }))
)

# Export ------------------------------------------------------------------

## Used by the main and the sensitivity analyses
save(climacteric_imputed, file = "data/climacteric_imputed.RData")
