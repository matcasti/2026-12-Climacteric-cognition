# Data

The files described here hold individual health records and are not included in the repository.

The dataset has one row per woman. It is written by `data-raw/prep-data.R`; do not edit it by hand.

| File | Content |
|:-----|:--------|
| `climacteric.RData`, `climacteric.csv` | Analysis dataset |
| `climacteric_imputed.RData` | List of 50 imputed datasets, written by `R/2-impute.R` |
| `data_checks.csv` | Values corrected or removed |
| `sample_flow.csv` | Records left after each selection step |

## Variables

| Variable | Description |
|:---------|:------------|
| `id` | Random study code |
| `age`, `education` | Age (years), education level (1 to 6) |
| `battery` | Full or short battery: assessments recorded in addition to the ACE-R, which was the same for all |
| `ace_total` | ACE-R total (0 to 100) |
| `ace_attention`, `ace_memory`, `ace_fluency`, `ace_language`, `ace_visuospatial` | ACE-R domains |
| `estradiol`, `bdnf`, `neurogranin`, `crp`, `cortisol`, `amylase`, `il6` | ELISA markers, in the units of the export (not stated) |
| `hemoglobin`, `wbc`, `platelets` | Complete blood count |
| `glr` | Granulocyte-lymphocyte ratio (absolute counts) |
| `age_menarche`, `age_last_period` | Age at menarche and at last menstrual period (years) |
| `years_since_menopause`, `reproductive_span` | Age minus age at last period; age at last period minus age at menarche |
| `children` | Number of children |
| `surgical_menopause`, `hormone_therapy` | 1 = yes, 0 = no (hormone therapy: ever used) |
| `bmi`, `hypertension`, `diabetes`, `beta_blockers`, `gds` | Possible confounders; `gds` is the GDS-15 score |
