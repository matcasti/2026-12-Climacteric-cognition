# Shared labels and functions ---------------------------------------------

## Packages used by every script
suppressPackageStartupMessages(library(data.table))
library(ggplot2)

# Variables ---------------------------------------------------------------

## ACE-R total and domains, with the labels shown in tables and figures
outcomes <- c(
  ace_total        = "ACE-R total",
  ace_attention    = "Attention and orientation",
  ace_memory       = "Memory",
  ace_fluency      = "Verbal fluency",
  ace_language     = "Language",
  ace_visuospatial = "Visuospatial"
)

## Laboratory measures come first: they are the focus of the study.
## IL-6 is left out because only a handful of women have it.
predictors <- rbindlist(list(
  list("estradiol",          "Estradiol",                   "Laboratory",   FALSE),
  list("bdnf",               "BDNF",                        "Laboratory",   TRUE),
  list("neurogranin",        "Neurogranin",                 "Laboratory",   TRUE),
  list("crp",                "C-reactive protein",          "Laboratory",   TRUE),
  list("cortisol",           "Cortisol",                    "Laboratory",   FALSE),
  list("amylase",            "Amylase",                     "Laboratory",   FALSE),
  list("hemoglobin",         "Hemoglobin",                  "Laboratory",   FALSE),
  list("wbc",                "White blood cells",           "Laboratory",   FALSE),
  list("glr",                "Granulocyte-lymphocyte ratio", "Laboratory",  TRUE),
  list("platelets",          "Platelets",                   "Laboratory",   FALSE),
  list("age_menarche",       "Age at menarche",             "Reproductive", FALSE),
  list("age_last_period",    "Age at last period",           "Reproductive", FALSE),
  list("reproductive_span",  "Reproductive span",           "Reproductive", FALSE),
  list("children",           "Number of children",          "Reproductive", FALSE),
  list("surgical_menopause", "Surgical menopause",          "Reproductive", FALSE),
  list("hormone_therapy",    "Hormone therapy (ever)",      "Reproductive", FALSE)
))

## `block` separates the two families of measures; `log_scale` marks skewed ones
setnames(predictors, c("predictor", "label", "block", "log_scale"))

# Classical models --------------------------------------------------------

## Put a predictor on its analysis scale: skewed markers are log-transformed,
## continuous ones are expressed in SD units, and yes/no ones stay as 0/1.
## Mean and SD come from the observed values, so units are the same in every
## imputed dataset.
scale_predictor <- function(x, log_scale, observed = x) {
  ## Yes/no measures are left as they are
  if (all(observed %in% c(0, 1, NA))) return(x)

  ## Reduce the weight of very high values in skewed markers
  if (log_scale) {
    x <- log(x)
    observed <- log(observed)
  }

  ## Express the measure in SD units
  (x - mean(observed, na.rm = TRUE)) / sd(observed, na.rm = TRUE)
}

## Linear model of one outcome on one predictor, adjusted for covariates,
## with heteroscedasticity-consistent (HC3) standard errors.
fit_association <- function(data,
                            outcome,
                            predictor,
                            log_scale,
                            covariates,
                            observed) {
  ## Women with every variable of this model
  complete <- na.omit(
    as.data.table(data)[, c(outcome, predictor, covariates), with = FALSE]
  )

  ## A covariate with a single value cannot be adjusted for
  covariates <- Filter(
    function(v) uniqueN(complete[[v]]) > 1,
    covariates
  )

  ## The predictor is always called `x`, so its coefficient is easy to find
  model_data <- data.table(
    y = complete[[outcome]],
    x = scale_predictor(complete[[predictor]], log_scale, observed[[predictor]]),
    complete[, covariates, with = FALSE]
  )

  ## Fit the model with standard errors that allow for unequal variances
  model <- lm(y ~ ., data = model_data)
  variance <- sandwich::vcovHC(model, type = "HC3")

  ## Only what is needed to pool the results
  data.table(
    n        = nrow(model_data),
    estimate = coef(model)[["x"]],
    variance = variance["x", "x"],
    df       = model$df.residual
  )
}

## Fit the same model in every dataset and pool with Rubin's rules. A list with
## a single dataset gives the ordinary complete-case result.
pool_association <- function(datasets, outcome, predictor, observed, ...) {
  ## One row of results per dataset
  fits <- rbindlist(
    lapply(
      datasets,
      fit_association,
      outcome   = outcome,
      predictor = predictor,
      observed  = observed,
      ...
    )
  )

  ## The pooled estimate is the mean of all datasets
  estimate <- mean(fits$estimate)

  ## With one dataset there is nothing to pool. With several, the standard error
  ## also carries the uncertainty of the imputation
  if (nrow(fits) == 1) {
    se <- sqrt(fits$variance)
    df <- fits$df
    fmi <- 0
  } else {
    pooled <- mice::pool.scalar(
      fits$estimate,
      fits$variance,
      n = fits$n[1],
      k = fits$n[1] - fits$df[1]
    )

    ## Total uncertainty, and share of it due to missing data (fmi)
    se <- sqrt(pooled$t)
    df <- pooled$df
    fmi <- pooled$fmi
  }

  ## Half-width of the 95% interval, and SD used to standardize the effect
  margin <- qt(0.975, df) * se
  sd_outcome <- sd(observed[[outcome]])

  ## Effects in points of the test (b) and in SD of the outcome (beta)
  data.table(
    outcome    = outcome,
    predictor  = predictor,
    n          = fits$n[1],
    n_observed = sum(!is.na(observed[[predictor]])),
    b          = estimate,
    b_low      = estimate - margin,
    b_high     = estimate + margin,
    beta       = estimate / sd_outcome,
    beta_low   = (estimate - margin) / sd_outcome,
    beta_high  = (estimate + margin) / sd_outcome,
    p          = 2 * pt(-abs(estimate / se), df),
    fmi        = fmi
  )
}

## Fit every predictor against the given outcomes. `datasets` is a list of
## imputed datasets and `observed` the original one, with its missing values.
fit_all <- function(datasets,
                    outcome_names,
                    observed,
                    covariates = c("age", "education"),
                    predictor_names = predictors$predictor) {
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
    pool_association(
      datasets   = datasets,
      outcome    = grid$outcome[i],
      predictor  = this_predictor,
      observed   = observed,
      log_scale  = predictors[predictor == this_predictor, log_scale],
      covariates = covariates
    )
  })

  ## Add the labels used in tables and figures
  merge(
    rbindlist(results),
    predictors[, .(predictor, label, block)],
    by   = "predictor",
    sort = FALSE
  )
}

# Text formatting ---------------------------------------------------------

## p values, never shown as 0.000
format_p <- function(p) {
  fifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
}

## Estimate with its interval, as "0.37 (0.13, 0.59)"
format_ci <- function(estimate, low, high, digits = 2) {
  number <- paste0("%.", digits, "f")

  ## Estimate first, then both limits
  sprintf(
    paste0(number, " (", number, ", ", number, ")"),
    estimate, low, high
  )
}

## Probability of direction, never shown as 1.000
format_pd <- function(pd) {
  fifelse(pd > 0.999, "> 0.999", sprintf("%.3f", pd))
}

# Figure theme ------------------------------------------------------------

## Common look of every figure
theme_study <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e8e8e6", linewidth = 0.3),
      strip.text       = element_text(face = "bold", hjust = 0),
      axis.text        = element_text(colour = "#52514e"),
      legend.position  = "top",
      plot.background  = element_rect(fill = "white", colour = NA)
    )
}
