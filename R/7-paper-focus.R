# Focus of the paper ------------------------------------------------------
#
# Does the relationship between stress markers and cognition depend on the time
# since menopause? These checks follow up the interaction between cortisol and
# time since the last period found in R/5-exploratory.R. Observed data only.

## Load functions
source("R/_bayes.R")

## Load dataset
load("data/climacteric.RData")

## Laboratory measures in SD units, age in decades, and the women with the full
## battery apart
scaled <- scale_laboratory(climacteric)
scaled[, age_10 := (age - 65) / 10]
complete_record <- scaled[battery == "Full battery"]

## Covariates
clinical <- c("beta_blockers", "hypertension", "diabetes", "bmi", "gds")
climacteric_history <- c("years_10", "surgical_menopause", "hormone_therapy")

# Models ------------------------------------------------------------------

## One row per model: outcome, terms added to age and education, term of
## interest and women included
model_row <- function(check, outcome, terms, term, data) {
  list(
    check   = check,
    outcome = outcome,
    formula = reformulate(c(terms, "age", "education"), response = outcome),
    term    = term,
    data    = data
  )
}

## Change in the effect of cortisol per decade since the last period
timing_term <- "cortisol:years_10"

## Each model adds covariates, or restricts the women, to test the finding
models <- list(
  ## Cortisol and time since the last period
  model_row("All women", "ace_total", "cortisol * years_10", timing_term, scaled),

  ## Is it the time since menopause, or just age?
  model_row(
    "All women, + cortisol x age",
    "ace_total",
    c("cortisol * years_10", "cortisol:age_10"),
    timing_term,
    scaled
  ),

  ## Is it explained by the type of menopause or by hormone therapy?
  model_row(
    "All women, + type of menopause, hormone therapy",
    "ace_total",
    c("cortisol * years_10", "surgical_menopause", "hormone_therapy"),
    timing_term,
    scaled
  ),

  ## Is it explained by diseases, medication, weight or mood?
  model_row(
    "All women, + clinical covariates",
    "ace_total",
    c("cortisol * years_10", clinical),
    timing_term,
    scaled
  ),

  ## The same four models without the ACE-R scores in doubt
  model_row("Full battery", "ace_total", "cortisol * years_10", timing_term, complete_record),

  model_row(
    "Full battery, + cortisol x age",
    "ace_total",
    c("cortisol * years_10", "cortisol:age_10"),
    timing_term,
    complete_record
  ),

  model_row(
    "Full battery, + type of menopause, hormone therapy",
    "ace_total",
    c("cortisol * years_10", "surgical_menopause", "hormone_therapy"),
    timing_term,
    complete_record
  ),

  model_row(
    "Full battery, + clinical covariates",
    "ace_total",
    c("cortisol * years_10", clinical),
    timing_term,
    complete_record
  ),

  ## Amylase, adjusted for the climacteric, and its own interaction with time
  model_row("All women", "ace_attention", "amylase", "amylase", scaled),

  model_row(
    "All women, x time since last period",
    "ace_attention",
    "amylase * years_10",
    "amylase:years_10",
    scaled
  ),

  model_row(
    "Full battery, + climacteric history",
    "ace_attention",
    c("amylase", climacteric_history),
    "amylase",
    complete_record
  ),

  model_row(
    "Full battery, x time since last period",
    "ace_attention",
    "amylase * years_10",
    "amylase:years_10",
    complete_record
  ),

  ## The same models of amylase, for language
  model_row("All women", "ace_language", "amylase", "amylase", scaled),

  model_row(
    "All women, x time since last period",
    "ace_language",
    "amylase * years_10",
    "amylase:years_10",
    scaled
  ),

  model_row(
    "Full battery, + climacteric history",
    "ace_language",
    c("amylase", climacteric_history),
    "amylase",
    complete_record
  ),

  model_row(
    "Full battery, x time since last period",
    "ace_language",
    "amylase * years_10",
    "amylase:years_10",
    complete_record
  )
)

## Fit every model and keep its term of interest
focus_checks <- in_parallel(models, function(model) {
  data.table(
    outcome = model$outcome,
    term    = model$term,
    check   = model$check,
    test_term(model$formula, model$term, model$data)
  )
})

# Effect of cortisol at each time since the last period -------------------

## With time centered at a given year, the coefficient of cortisol is its
## effect at that year. The range covers the central 90% of the women.
cortisol_data <- scaled[
  !is.na(cortisol) & !is.na(years_since_menopause) & !is.na(education)
]

## Every two years, plus the three times quoted in the paper
year_range <- round(quantile(cortisol_data$years_since_menopause, c(0.05, 0.95)))
years <- sort(unique(c(seq(year_range[1], year_range[2], by = 2), 10, 20, 30)))

## Repeat the model with time centered at each year
cortisol_by_year <- in_parallel(years, function(year) {
  ## Zero is now this year
  centered <- copy(cortisol_data)
  centered[, years_10 := (years_since_menopause - year) / 10]

  ## Effect of cortisol at this year
  data.table(
    years = year,
    test_term(
      ace_total ~ cortisol * years_10 + age + education,
      "cortisol",
      centered
    )
  )
})

# Figure 6: effect of cortisol by time since the last period --------------

## Effect over time with its credible band. The marks at the bottom show where
## there are women, and the gray band the negligible effects
figure_6 <- ggplot(cortisol_by_year, aes(x = years, y = beta)) +
  annotate(
    "rect",
    xmin = -Inf, xmax = Inf, ymin = -negligible, ymax = negligible,
    fill = "#f0efec"
  ) +
  geom_hline(yintercept = 0, colour = "#8a8984", linewidth = 0.4) +
  geom_ribbon(aes(ymin = beta_low, ymax = beta_high), fill = "#2a78d6", alpha = 0.2) +
  geom_line(colour = "#2a78d6", linewidth = 0.9) +
  geom_rug(
    data        = cortisol_data[years_since_menopause %between% year_range],
    aes(x = years_since_menopause),
    inherit.aes = FALSE,
    sides       = "b",
    alpha       = 0.5
  ) +
  labs(
    x = "Years since last menstrual period",
    y = "Effect of cortisol on ACE-R total (SD)"
  ) +
  theme_study()

## Main figure of the paper
ggsave("figures/fig6-cortisol-by-time.png", figure_6, width = 6, height = 4.2, dpi = 300)

# Export ------------------------------------------------------------------

## Results read by the report and the manuscript
fwrite(focus_checks, "output/focus_checks.csv")
fwrite(cortisol_by_year, "output/cortisol_by_year.csv")
