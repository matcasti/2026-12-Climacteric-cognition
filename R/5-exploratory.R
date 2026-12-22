# Exploratory analyses ----------------------------------------------------
#
# Four questions fixed before looking at their results. Every test is
# exported, whatever its result. Observed data only.

## Load functions
source("R/_bayes.R")

## Load dataset
load("data/climacteric.RData")

## Laboratory measures on their analysis scale (log if skewed, then SD units)
laboratory <- predictors[block == "Laboratory"]
elisa <- laboratory[1:6]
scaled <- scale_laboratory(climacteric)

# 1. Does the effect of a marker change with time since last period? ------

## One model per ELISA marker, with its interaction with time
timing <- in_parallel(elisa$predictor, function(marker) {
  ## The interaction needs both variables in the model as well
  formula <- reformulate(
    c(paste0(marker, " * years_10"), "age", "education"),
    response = "ace_total"
  )

  ## Keep the interaction: change in the effect per decade
  data.table(
    question = "Timing",
    outcome  = "ace_total",
    term     = marker,
    test_term(formula, paste0(marker, ":years_10"), scaled)
  )
})

## Evidence for cortisol after leaving out each woman in turn
cortisol_data <- na.omit(
  scaled[, .(ace_total, cortisol, years_10, age, education)]
)

## A finding that depends on a single woman would vanish here
cortisol_leave_one_out <- in_parallel(seq_len(nrow(cortisol_data)), function(i) {
  test_term(
    ace_total ~ cortisol * years_10 + age + education,
    "cortisol:years_10",
    cortisol_data[-i]
  )
})

# 2. Is the relationship curved? ------------------------------------------

## One model per ELISA marker, adding its square
curvature <- in_parallel(elisa$predictor, function(marker) {
  ## I() keeps the square inside the formula
  squared <- paste0("I(", marker, "^2)")

  ## The linear term stays, so the square measures only the curvature
  formula <- reformulate(
    c(marker, squared, "age", "education"),
    response = "ace_total"
  )

  ## Keep the squared term
  data.table(
    question = "Curvature",
    outcome  = "ace_total",
    term     = marker,
    test_term(formula, squared, scaled)
  )
})

# 3. Is reproductive history related to laboratory markers? ---------------

## Every combination of marker and reproductive characteristic
grid <- CJ(
  marker  = laboratory$predictor,
  history = c("years_10", "surgical_menopause", "hormone_therapy"),
  sorted  = FALSE
)

## Here the laboratory marker is the outcome
history <- in_parallel(seq_len(nrow(grid)), function(i) {
  ## Adjusted for age only, since markers may change with it
  formula <- reformulate(c(grid$history[i], "age"), response = grid$marker[i])

  ## Keep the effect of the reproductive characteristic
  data.table(
    question = "Reproductive history",
    outcome  = grid$marker[i],
    term     = grid$history[i],
    test_term(formula, grid$history[i], scaled)
  )
})

## All the effects together, to report how many were examined
exploratory <- rbind(timing, curvature, history)

# 4. Does the amylase-attention association hold? -------------------------

## Women with amylase and education, the same ones in every check
amylase_data <- scaled[!is.na(amylase) & !is.na(education)]

## Covariates added to age and education in each check
confounders <- list(
  "Age and education"         = character(),
  "+ Beta-blockers"           = "beta_blockers",
  "+ Hypertension, diabetes"  = c("hypertension", "diabetes"),
  "+ Body mass index"         = "bmi",
  "+ Depressive symptoms"     = "gds",
  "+ Cortisol"                = "cortisol",
  "+ All except cortisol"     = c("beta_blockers", "hypertension", "diabetes", "bmi", "gds")
)

## Repeat the model with each set of covariates
amylase_checks <- in_parallel(names(confounders), function(label) {
  ## Attention explained by amylase and the covariates of this check
  formula <- reformulate(
    c("amylase", "age", "education", confounders[[label]]),
    response = "ace_attention"
  )

  ## Keep the effect of amylase
  data.table(
    check = label,
    test_term(formula, "amylase", amylase_data)
  )
})

## Permutation test (Freedman-Lane): shuffles the residuals of the model
## without amylase, so it does not depend on the normality of the scores
set.seed(2026)
n_permutations <- 10000
design <- model.matrix(~ amylase + age + education, amylase_data)
null_model <- lm(ace_attention ~ age + education, data = amylase_data)

## t statistic of amylase. It uses the bare fitting function, because it runs
## thousands of times
amylase_t <- function(y) {
  fit <- .lm.fit(design, y)
  residual_variance <- sum(fit$residuals^2) / (nrow(design) - ncol(design))
  fit$coefficients[2] / sqrt(residual_variance * unscaled_variance)
}

## Constant part of the variance, and statistic of the real data
unscaled_variance <- solve(crossprod(design))[2, 2]
observed_t <- amylase_t(amylase_data$ace_attention)

## Statistics expected if amylase had no effect
permuted_t <- replicate(
  n_permutations,
  amylase_t(fitted(null_model) + sample(resid(null_model)))
)

## Share of shuffled results at least as extreme as the real one. Adding 1
## keeps the p value above zero
p_permutation <- (1 + sum(abs(permuted_t) >= abs(observed_t))) / (n_permutations + 1)

## Ordinal model: allows for the ceiling of the attention score (18 points)
ordinal <- MASS::polr(
  factor(ace_attention) ~ amylase + age + education,
  data = amylase_data,
  Hess = TRUE
)

## Log odds ratio of amylase and its standard error
ordinal_coef <- coef(summary(ordinal))["amylase", ]

## Weakest evidence after leaving out each woman in turn
amylase_leave_one_out <- in_parallel(seq_len(nrow(amylase_data)), function(i) {
  test_term(
    ace_attention ~ amylase + age + education,
    "amylase",
    amylase_data[-i]
  )
})

## One row with every robustness check
robustness <- data.table(
  n               = nrow(amylase_data),
  p_permutation   = p_permutation,
  odds_ratio      = exp(ordinal_coef[["Value"]]),
  odds_ratio_low  = exp(ordinal_coef[["Value"]] - 1.96 * ordinal_coef[["Std. Error"]]),
  odds_ratio_high = exp(ordinal_coef[["Value"]] + 1.96 * ordinal_coef[["Std. Error"]]),
  min_beta        = min(amylase_leave_one_out$beta),
  min_pd          = min(amylase_leave_one_out$pd),
  min_pd_cortisol = min(cortisol_leave_one_out$pd)
)

# Figure 5: amylase and attention -----------------------------------------

## Both variables after removing what age and education explain
amylase_data[, `:=`(
  amylase_adjusted   = resid(lm(amylase ~ age + education)),
  attention_adjusted = resid(lm(ace_attention ~ age + education))
)]

## One point per woman, with the linear trend
figure_5 <- ggplot(amylase_data, aes(x = amylase_adjusted, y = attention_adjusted)) +
  geom_point(colour = "#2a78d6", alpha = 0.7, size = 2.2) +
  geom_smooth(
    method    = "lm",
    formula   = y ~ x,
    colour    = "#0b0b0b",
    fill      = "#c3c2b7",
    linewidth = 0.7
  ) +
  labs(
    x = "Amylase (SD), adjusted for age and education",
    y = "Attention and orientation (points), adjusted"
  ) +
  theme_study()

## Saved here because it uses data prepared in this script
ggsave("figures/fig5-amylase-attention.png", figure_5, width = 6, height = 4.2, dpi = 300)

# Export ------------------------------------------------------------------

## Results read by the report and the manuscript
fwrite(exploratory, "output/exploratory.csv")
fwrite(amylase_checks, "output/amylase_confounders.csv")
fwrite(robustness, "output/amylase_robustness.csv")
