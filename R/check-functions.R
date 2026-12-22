# Self-check of the model functions on simulated data ---------------------

## Load functions and set the size of the simulation
source("R/_bayes.R")
set.seed(1)
n <- 5000

## Women with a skewed marker, as the real ones
simulated <- data.table(
  age       = rnorm(n, 65, 8),
  education = sample(1:6, n, replace = TRUE),
  marker    = exp(rnorm(n))
)

## Score with a known effect of the marker, plus some missing values
simulated[, score := 80 - 0.3 * age + 2 * log(marker) + rnorm(n)]
simulated[1:10, marker := NA]

## The known effect is 2 points per SD of the log marker
fit_simulated <- function(datasets) {
  pool_association(
    datasets,
    outcome    = "score",
    predictor  = "marker",
    observed   = simulated,
    log_scale  = TRUE,
    covariates = c("age", "education")
  )
}

## Fit the classical model with a single dataset
result <- fit_simulated(list(simulated))

## The model recovers the effect and leaves out the missing values
stopifnot(
  abs(result$b - 2) < 0.1,
  result$b_low < result$b,
  result$b < result$b_high,
  result$n == n - 10
)

## Pooling identical datasets must not change the estimate or its interval
pooled <- fit_simulated(list(simulated, simulated, simulated))

## Same estimate and interval as with one dataset
stopifnot(
  all.equal(pooled$b, result$b),
  all.equal(pooled$b_low, result$b_low, tolerance = 1e-3)
)

## The Bayesian model must recover the same effect, in SD of the outcome
simulated_small <- simulated[1:400]

## Fewer women, because sampling is slower
bayes <- bayes_association(
  list(simulated_small),
  outcome    = "score",
  predictor  = "marker",
  log_scale  = TRUE,
  observed   = simulated,
  covariates = c("age", "education"),
  prior_sd   = prior_main,
  chains     = 2
)

## The effect is recovered, its sign is clear and the chains agree
stopifnot(
  abs(bayes$beta - 2 / sd(simulated$score)) < 0.1,
  bayes$pd > 0.99,
  bayes$max_rhat < 1.05
)

## Evidence labels change exactly at their cuts
stopifnot(
  identical(
    as.character(label_evidence(c(0.79, 0.80, 0.90, 0.95, 0.99))),
    evidence_levels
  )
)

## Yes/no predictors keep their 0/1 scale
stopifnot(
  identical(scale_predictor(c(0, 1, NA), FALSE), c(0, 1, NA))
)

## Reached only if nothing failed above
message("All checks passed.")
