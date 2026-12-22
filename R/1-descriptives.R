# Prepare workspace -------------------------------------------------------

## Load functions
source("R/_functions.R")

## Load dataset
load("data/climacteric.RData")

# Sample characteristics --------------------------------------------------

## Variables of table 1 and their labels, in the order of the table
continuous <- c(
  age                   = "Age (years)",
  years_since_menopause = "Years since last menstrual period",
  outcomes,
  estradiol             = "Estradiol",
  bdnf                  = "BDNF",
  neurogranin           = "Neurogranin",
  crp                   = "C-reactive protein",
  cortisol              = "Cortisol",
  amylase               = "Amylase",
  il6                   = "IL-6",
  hemoglobin            = "Hemoglobin (g/dL)",
  wbc                   = "White blood cells (10^3/uL)",
  glr                   = "Granulocyte-lymphocyte ratio",
  platelets             = "Platelets (10^3/uL)",
  age_menarche          = "Age at menarche (years)",
  age_last_period       = "Age at last menstrual period (years)",
  reproductive_span     = "Reproductive span (years)",
  children              = "Number of children"
)

## Yes/no variables, shown as counts
binary <- c(
  surgical_menopause = "Surgical menopause",
  hormone_therapy    = "Hormone therapy (ever)"
)

## Median and quartiles of the women with data, to three significant figures
describe_continuous <- function(variable) {
  x <- na.omit(climacteric[[variable]])
  q <- signif(quantile(x, c(0.25, 0.5, 0.75)), 3)

  ## One row of the table
  data.table(
    Characteristic = continuous[[variable]],
    n              = length(x),
    Summary        = sprintf("%s (%s, %s)", q[2], q[1], q[3])
  )
}

## Number and percentage of women with the characteristic
describe_binary <- function(variable) {
  x <- na.omit(climacteric[[variable]])

  ## One row of the table
  data.table(
    Characteristic = binary[[variable]],
    n              = length(x),
    Summary        = sprintf("%d (%.0f%%)", sum(x), 100 * mean(x))
  )
}

## Table 1: continuous variables first, then yes/no ones
descriptives <- rbind(
  rbindlist(lapply(names(continuous), describe_continuous)),
  rbindlist(lapply(names(binary), describe_binary))
)

# Who has laboratory data? ------------------------------------------------

## ELISA markers were measured in a subset, so compare women with and
## without estradiol to see whether that subset differs from the rest.
compare_availability <- function(variable) {
  has_estradiol <- !is.na(climacteric$estradiol)
  x <- climacteric[[variable]]

  ## Median of each group and Mann-Whitney test
  data.table(
    variable       = variable,
    median_with    = median(x[has_estradiol], na.rm = TRUE),
    median_without = median(x[!has_estradiol], na.rm = TRUE),
    p              = wilcox.test(x[has_estradiol], x[!has_estradiol], exact = FALSE)$p.value
  )
}

## Characteristics that could reveal a selection
availability <- rbindlist(
  lapply(c("age", "education", "ace_total"), compare_availability)
)

# ACE-R by assessment battery ---------------------------------------------

## Mean correlation between the five domains: they should correlate positively
mean_domain_correlation <- function(data) {
  r <- cor(data[, setdiff(names(outcomes), "ace_total"), with = FALSE])
  mean(r[lower.tri(r)])
}

## Distribution of the ACE-R total in each battery. The count at exactly 82
## documents a pattern explained in the report
ace_quality <- climacteric[, .(
  n                  = .N,
  minimum            = min(ace_total),
  median             = as.numeric(median(ace_total)),
  maximum            = max(ace_total),
  n_at_82            = sum(ace_total == 82),
  domain_correlation = mean_domain_correlation(.SD)
), by = battery]

## Same order as in the figure
setorder(ace_quality, battery)

# Export ------------------------------------------------------------------

## Results read by the report and the manuscript
fwrite(ace_quality, "output/ace_quality.csv")
fwrite(descriptives, "output/descriptives.csv")
fwrite(availability, "output/lab_availability.csv")
