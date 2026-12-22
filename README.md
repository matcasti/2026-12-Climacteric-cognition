# Climacteric and cognition

Code and results of a cross-sectional study on the relationship of laboratory markers and reproductive history with cognitive function in 109 climacteric and postmenopausal women. Cognition was assessed with the Addenbrooke's Cognitive Examination Revised (ACE-R).

The results are in the report, [`docs/index.html`](docs/index.html). GitHub shows the source of HTML files, so download it and open it in a browser.

## Repository structure

| Path | Contents |
|:-----|:---------|
| `R/` | Analysis scripts, numbered in the order they run. `_functions.R` and `_bayes.R` hold the shared functions, `robust_regression.stan` the model, and `check-functions.R` its tests on simulated data. |
| `data-raw/` | Cleaning script (`prep-data.R`). The raw data are not included. |
| `data/` | Description of the analysis dataset (`README.md`). The dataset is not included. |
| `output/` | Tables of results (CSV). |
| `figures/` | Figures (PNG). |
| `docs/` | Results report (`index.qmd` and `index.html`). |

## Methods in brief

Associations are estimated with Bayesian linear regressions with Student-t errors, adjusted for age and education. The main analysis keeps every woman with a cognitive assessment and handles missing values with multiple imputation. Results are read by the size of each effect and its probability of direction (pd), not by statistical significance. The report explains the method and the exploratory analyses in detail.

## Data availability

The study data are individual health records and are not public. Requests can be sent to the corresponding author. Without them, the code can be read and its functions tested, but the results cannot be reproduced.

## How to reproduce

Run from the root of the repository. This test needs no study data:

```bash
make check
```

With the study data in `data-raw/`, this rebuilds the tables, figures and report in about five minutes on four cores:

```bash
make all
```

`make help` lists every target. Seeds are fixed, so the results are the same on each run with the same software versions.

## Requirements

R 4.6.1, [Quarto](https://quarto.org) 1.11.9 and a C++ compiler for Stan. Versions of the R packages used:

| Package | Version | Package | Version |
|:--------|:--------|:--------|:--------|
| data.table | 1.18.6.1 | sandwich | 3.1.3 |
| ggplot2 | 4.0.5 | MASS | 7.3.66 |
| scales | 1.4.0 | knitr | 1.52 |
| mice | 3.20.0 | rmarkdown | 2.32 |
| rstan | 2.39.1 | | |

## License and citation

The code and results are under the MIT license (see `LICENSE`). To cite them, see `CITATION.cff`.
