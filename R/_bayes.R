# Bayesian models ---------------------------------------------------------

## Shared functions and the package that fits the models
source("R/_functions.R")
suppressPackageStartupMessages(library(rstan))

## rstan needs Apple's compiler on macOS
if (Sys.info()[["sysname"]] == "Darwin") {
  Sys.setenv(PATH = paste("/usr/bin", Sys.getenv("PATH"), sep = ":"))
}

## The compiled model is saved next to the .stan file and reused
rstan_options(auto_write = TRUE)
robust_model <- stan_model("R/robust_regression.stan")

# Settings ----------------------------------------------------------------

## Weakly informative prior for the effect: 95% of its mass within +/- 1 SD
prior_main <- 0.5

## Skeptical prior: 95% of its mass within +/- 0.4 SD. Shrinks chance findings
prior_skeptical <- 0.2

## Effects smaller than 0.1 SD are considered negligible
negligible <- 0.1

## Iterations per chain: warm-up ones are discarded
n_warmup <- 500
n_draws <- 500

# Evidence labels ---------------------------------------------------------

## The probability of direction (pd) goes from 0.5 (no idea about the sign)
## to 1 (certain about the sign)
evidence_levels <- c(
  "Undetermined",
  "Tendency",
  "Plausible",
  "Probable",
  "Very probable"
)

## Smallest pd of each label, from Tendency to Very probable
evidence_cuts <- c(0.80, 0.90, 0.95, 0.99)

## Turn a pd into its label, keeping the order of the levels
label_evidence <- function(pd) {
  factor(
    evidence_levels[findInterval(pd, evidence_cuts) + 1],
    levels = evidence_levels
  )
}

# Sampling ----------------------------------------------------------------

## Express a variable in SD units, taking mean and SD from `reference`
standardize <- function(x, reference = x) {
  (x - mean(reference, na.rm = TRUE)) / sd(reference, na.rm = TRUE)
}

## Posterior draws of the effect of `x` on `y`. All inputs are already on
## their analysis scale; `Z` is the matrix of covariates.
sample_effect <- function(y, x, Z, prior_sd = prior_main, chains = 1, seed = 1) {
  ## The high adapt_delta takes smaller steps, which avoids divergent transitions
  fit <- sampling(
    robust_model,
    data = list(
      N        = length(y),
      K        = ncol(Z),
      y        = y,
      x        = x,
      Z        = Z,
      prior_sd = prior_sd
    ),
    chains  = chains,
    warmup  = n_warmup,
    iter    = n_warmup + n_draws,
    seed    = seed,
    refresh = 0,
    control = list(adapt_delta = 0.95)
  )

  ## Draws of the effect, with the diagnostics of the sampler
  list(
    draws       = rstan::extract(fit, "beta")$beta,
    rhat        = summary(fit, "beta")$summary[, "Rhat"],
    divergences = get_num_divergent(fit)
  )
}

## Summary of the posterior draws in terms of size and direction
summarise_effect <- function(draws) {
  ## Most likely sign of the effect, and probability of that sign
  direction <- sign(median(draws))
  pd <- mean(sign(draws) == direction)

  ## Median, 95% credible interval and probability of a relevant effect
  data.table(
    beta       = median(draws),
    beta_low   = quantile(draws, 0.025),
    beta_high  = quantile(draws, 0.975),
    pd         = pd,
    p_relevant = mean(draws * direction > negligible),
    evidence   = label_evidence(pd)
  )
}

# Models of cognition -----------------------------------------------------

## One chain per imputed dataset. Mixing the draws of all datasets carries the
## uncertainty of the imputation into the posterior.
bayes_association <- function(datasets,
                              outcome,
                              predictor,
                              log_scale,
                              observed,
                              covariates,
                              prior_sd,
                              chains) {
  ## Fit the model in each dataset
  fits <- lapply(seq_along(datasets), function(i) {
    ## Women with every variable of this model
    complete <- na.omit(
      datasets[[i]][, c(outcome, predictor, covariates), with = FALSE]
    )

    ## A covariate with a single value cannot be adjusted for
    covariates <- Filter(
      function(v) uniqueN(complete[[v]]) > 1,
      covariates
    )

    ## The outcome, the measure and the covariates go in SD units. The seed changes
    ## with each dataset, so the results can be reproduced
    fit <- sample_effect(
      y        = standardize(complete[[outcome]], observed[[outcome]]),
      x        = scale_predictor(complete[[predictor]], log_scale, observed[[predictor]]),
      Z        = sapply(covariates, function(v) standardize(as.numeric(complete[[v]]))),
      prior_sd = prior_sd,
      chains   = chains,
      seed     = i
    )

    ## Keep the number of women next to the results
    c(fit, n = nrow(complete))
  })

  ## Summarize the draws of all datasets together
  result <- summarise_effect(unlist(lapply(fits, `[[`, "draws")))

  ## One row per effect, with the worst diagnostics among all chains
  data.table(
    outcome     = outcome,
    predictor   = predictor,
    n           = fits[[1]]$n,
    n_observed  = sum(!is.na(observed[[predictor]])),
    result,
    max_rhat    = max(sapply(fits, `[[`, "rhat")),
    divergences = sum(sapply(fits, `[[`, "divergences"))
  )
}

## Every predictor against the given outcomes, in parallel
bayes_all <- function(datasets,
                      outcome_names,
                      observed,
                      covariates = c("age", "education"),
                      predictor_names = predictors$predictor,
                      prior_sd = prior_main,
                      chains = 1) {
  ## Every combination of outcome and measure
  grid <- CJ(
    outcome   = outcome_names,
    predictor = predictor_names,
    sorted    = FALSE
  )

  ## Models are independent, so they are fitted in parallel
  results <- parallel::mclapply(seq_len(nrow(grid)), mc.cores = 4, function(i) {
    this_predictor <- grid$predictor[i]

    ## Combine the settings of this row with those shared by all
    bayes_association(
      datasets   = datasets,
      outcome    = grid$outcome[i],
      predictor  = this_predictor,
      log_scale  = predictors[predictor == this_predictor, log_scale],
      observed   = observed,
      covariates = covariates,
      prior_sd   = prior_sd,
      chains     = chains
    )
  })

  ## A failure inside a parallel process gives no error, so check for it
  failed <- !sapply(results, is.data.table)
  if (any(failed)) stop("Model failed: ", results[failed][[1]])

  ## Add the labels used in tables and figures
  merge(
    rbindlist(results),
    predictors[, .(predictor, label, block)],
    by   = "predictor",
    sort = FALSE
  )
}

# Follow-up models --------------------------------------------------------

## Laboratory measures on their analysis scale (log if skewed, then SD units),
## and decades since the last period, centered at 20 years
scale_laboratory <- function(data) {
  ## Work on a copy, so the original dataset does not change
  scaled <- copy(data)
  laboratory <- predictors[block == "Laboratory"]

  ## Rescale one measure at a time
  for (i in seq_len(nrow(laboratory))) {
    variable <- laboratory$predictor[i]

    ## Replace the column in place
    set(
      scaled,
      j     = variable,
      value = scale_predictor(data[[variable]], laboratory$log_scale[i])
    )
  }

  ## One unit is a decade, and zero is 20 years since the last period
  scaled[, years_10 := (years_since_menopause - 20) / 10][]
}

## Posterior of the coefficient of `term`, adjusted for the rest of the model
test_term <- function(formula, term, data, prior_sd = prior_main) {
  ## Separate the term of interest from the rest of the model
  frame <- model.frame(formula, data = data)
  design <- model.matrix(formula, frame)[, -1]
  covariates <- design[, colnames(design) != term, drop = FALSE]

  ## Observed data only, so four chains on a single dataset
  fit <- sample_effect(
    y        = standardize(model.response(frame)),
    x        = design[, term],
    Z        = apply(covariates, 2, standardize),
    prior_sd = prior_sd,
    chains   = 4
  )

  ## One row with the effect and its diagnostics
  data.table(
    n = nrow(frame),
    summarise_effect(fit$draws),
    max_rhat    = max(fit$rhat),
    divergences = fit$divergences
  )
}

## Rows of a table of results, fitted in parallel
in_parallel <- function(x, f) {
  results <- parallel::mclapply(x, f, mc.cores = 4)
  failed <- !sapply(results, is.data.table)
  if (any(failed)) stop("Model failed: ", results[failed][[1]])
  rbindlist(results)
}
