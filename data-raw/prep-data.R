# Prepare the climacteric dataset ------------------------------------------
#
# Reads:   data-raw/raw_data.csv     REDCap export, holds direct identifiers
#          data-raw/given_names.csv  sex assigned to each given name (private)
#
# Writes:  data/climacteric.RData    de-identified analysis dataset
#          data/climacteric.csv      same data, plain text
#          data/data_checks.csv      every value corrected or removed
#          data/sample_flow.csv      records left after each selection step
#          data-raw/crosswalk.csv    study code to REDCap record (private)

## Load libraries
library(data.table)

# Load raw data -----------------------------------------------------------

## REDCap export: separated by semicolons, with empty cells as missing
raw <- fread(
  "data-raw/raw_data.csv",
  sep = ";",
  encoding = "UTF-8",
  na.strings = c("", "NA")
)

## Random study codes: `record_id` holds participants' names
set.seed(2026)
raw[, id := sprintf("CLI%03d", sample(.N))]

## Keep the link between codes and records, to trace a value back to its form
fwrite(
  raw[, .(id, record_id)],
  "data-raw/crosswalk.csv"
)

# Correct data-entry errors -----------------------------------------------

## Every correction is stored here and exported at the end
checks <- list()

## One row per corrected value: what it was, what it is now and why
log_check <- function(rows, variable, new_value, reason) {
  data.table(
    id        = raw$id[rows],
    variable  = variable,
    old_value = as.character(raw[[variable]][rows]),
    new_value = as.character(new_value),
    reason    = reason
  )
}

## Hemoglobin without its decimal point: must agree with hematocrit x MCHC
expected_hb <- raw[, hematocrito_hemograma * conc_hemo_corp_med_hemograma / 100]
bad_hb <- which(raw$hemoglobina_hemograma > 25)

## Stop if the corrected values do not agree with the rest of the blood count
stopifnot(
  abs(raw$hemoglobina_hemograma[bad_hb] / 10 - expected_hb[bad_hb]) < 0.5
)

## Record the correction before applying it
checks$hb <- log_check(
  bad_hb,
  "hemoglobina_hemograma",
  raw$hemoglobina_hemograma[bad_hb] / 10,
  "Missing decimal point; corrected value agrees with hematocrit x MCHC"
)

## Restore the decimal point
raw[bad_hb, hemoglobina_hemograma := hemoglobina_hemograma / 10]

## Granulocytes (%) without their decimal point: differential must add to 100
lymphocyte_pct <- raw[, 100 * linfocitos_hemograma / wbc_hemograma]
bad_gran <- which(raw$granulocitos_hemograma > 100)
differential <- lymphocyte_pct + raw$mid_hemograma + raw$granulocitos_hemograma / 100

## Stop if the corrected percentages do not add up to about 100
stopifnot(
  abs(differential[bad_gran] - 100) < 5
)

## Record the correction before applying it
checks$gran <- log_check(
  bad_gran,
  "granulocitos_hemograma",
  raw$granulocitos_hemograma[bad_gran] / 100,
  "Missing decimal point; corrected differential adds up to 100%"
)

## Restore the decimal point
raw[bad_gran, granulocitos_hemograma := granulocitos_hemograma / 100]

## BDNF values that cannot be read as a number
bdnf <- suppressWarnings(as.numeric(raw$bdnf_elisa))
bad_bdnf <- which(is.na(bdnf) & !is.na(raw$bdnf_elisa))

## Record the values that are lost
checks$bdnf <- log_check(
  bad_bdnf,
  "bdnf_elisa",
  NA,
  "Not a valid number; set to missing"
)

## Replace the text column with the numeric one
raw[, bdnf_elisa := bdnf]

# Sex, corrected with the given name --------------------------------------

## The recorded sex has gaps and errors. Each given name was classified by hand
## in a private table; a name that is not in the table stops the script.
given_names <- fread("data-raw/given_names.csv", encoding = "UTF-8")

## First given name, in lower case. When the name is empty, use the record ID,
## which also holds it
raw[, given_name := tolower(
  sub("[[:space:]].*$", "", trimws(fifelse(is.na(nombre), record_id, nombre)))
)]

## Add the sex assigned to each name
raw[given_names, sex := i.sex, on = "given_name"]

## A new name must be classified before going on
stopifnot(
  "Given names without a classification" = !anyNA(raw$sex)
)

## Records whose sex is missing or disagrees with the name
recorded_sex <- c("man", "woman")[raw$sexo]
bad_sex <- which(is.na(recorded_sex) | recorded_sex != raw$sex)

## Record the correction
checks$sex <- log_check(
  bad_sex,
  "sexo",
  raw$sex[bad_sex],
  "Missing or wrong in the export; corrected"
)

## Show the old value as a word, as in the new one, instead of its code
checks$sex[, old_value := recorded_sex[bad_sex]]

# Select the analytic sample ----------------------------------------------

## Women with a cognitive assessment
women <- raw[sex == "woman"]
assessed <- women[!is.na(acer_total)]

## One record per national ID (RUT): keep the one with most laboratory data
lab_columns <- grep("_elisa$|_hemograma$", names(raw), value = TRUE)
assessed[, person := toupper(gsub("[^0-9Kk]", "", rut))]
assessed[is.na(person) | person == "", person := id]
assessed[, n_lab := rowSums(!is.na(.SD)), .SDcols = lab_columns]
setorder(assessed, person, -n_lab, id)
unique_women <- assessed[!duplicated(person)]

## Records left after each step, for the flow table
sample_flow <- data.table(
  step = c(
    "REDCap records",
    "Women",
    "With ACE-R assessment",
    "After removing duplicated participants"
  ),

  n = c(
    nrow(raw),
    nrow(women),
    nrow(assessed),
    nrow(unique_women)
  )
)

# Depressive symptoms (GDS-15) --------------------------------------------

## Items are coded 1 = yes, 2 = no. "No" scores one point in the positively
## worded items and "yes" in the rest.
gds_positive <- paste0("q", c(1, 5, 7, 11, 13), "_gsd15")
gds_negative <- setdiff(paste0("q", 1:15, "_gsd15"), gds_positive)

## Total score: number of answers that suggest depressive symptoms
unique_women[, gds_total :=
  rowSums(unique_women[, gds_positive, with = FALSE] == 2) +
  rowSums(unique_women[, gds_negative, with = FALSE] == 1)
]

# Build the analysis dataset ----------------------------------------------

## Keep only the variables of the analysis, with short names in English.
## Identifiers are left behind
climacteric <- unique_women[, .(
  id,

  ## Covariates
  age             = edad,
  education       = se_escolaridad,

  ## Women assessed with the full battery also answered the EMAS and other
  ## questionnaires; the rest have a shorter record
  battery = factor(
    fifelse(is.na(emas_total), "Short battery", "Full battery")
  ),

  ## Cognition (ACE-R)
  ace_total        = acer_total,
  ace_attention    = acer_orientacion_total,
  ace_memory       = acer_memoria_total,
  ace_fluency      = acer_fluencias_total,
  ace_language     = acer_comprension_total,
  ace_visuospatial = acer_visoespacial_total,

  ## Laboratory: ELISA
  estradiol   = estradiol_elisa,
  bdnf        = bdnf_elisa,
  neurogranin = neurogranina_elisa,
  crp         = crp_elisa,
  cortisol    = cortisol_elisa,
  amylase     = amilasa_elisa,
  il6         = il6_elisa,

  ## Laboratory: complete blood count
  hemoglobin = hemoglobina_hemograma,
  wbc        = wbc_hemograma,
  platelets  = plaquetas_hemograma,

  ## Granulocytes are a percentage and lymphocytes an absolute count
  glr = (wbc_hemograma * granulocitos_hemograma / 100) / linfocitos_hemograma,

  ## Reproductive history
  age_menarche          = gin_edad_menarquia,
  age_last_period       = gin_edad_ultima_menst,
  years_since_menopause = edad - gin_edad_ultima_menst,
  reproductive_span     = gin_edad_ultima_menst - gin_edad_menarquia,
  children              = gin_numero_hijos,
  surgical_menopause    = as.integer(gin_menopausia_tipo == 2),
  hormone_therapy       = as.integer(gin_terapia_hormonal != 1),

  ## Clinical characteristics, used as possible confounders
  bmi           = cc_imc,
  hypertension  = if_enfermedad_hipertension,
  diabetes      = if_enfermedad_diabetes,
  beta_blockers = fifelse(if_medicamentos_toma == 0, 0L, if_medicamento_beta_bloqueantes),
  gds           = gds_total
)]

## Order by code, which does not reveal the order of the export
setorder(climacteric, id)

# Validate ----------------------------------------------------------------

## Domains that must add up to the ACE-R total
ace_domains <- c(
  "ace_attention",
  "ace_memory",
  "ace_fluency",
  "ace_language",
  "ace_visuospatial"
)

## Stop if the final dataset holds impossible values
stopifnot(
  "Duplicated participants" =
    !anyDuplicated(climacteric$id),

  "ACE-R total differs from the sum of its domains" =
    climacteric[, rowSums(.SD) == ace_total, .SDcols = ace_domains],

  "ACE-R out of range" =
    climacteric[, ace_total %between% c(0, 100)],

  "Implausible hemoglobin" =
    climacteric[!is.na(hemoglobin), hemoglobin %between% c(5, 25)],

  "Implausible reproductive span" =
    climacteric[!is.na(reproductive_span), reproductive_span > 0]
)

# Export ------------------------------------------------------------------

## Tables that document the cleaning, and the analysis dataset in both formats
data_checks <- rbindlist(checks)
fwrite(data_checks, "data/data_checks.csv")
fwrite(sample_flow, "data/sample_flow.csv")
fwrite(climacteric, "data/climacteric.csv")
save(climacteric, file = "data/climacteric.RData")
