# joinpoint: Trend Analysis by Joinpoint Regression <img src="man/figures/logo.png" align="right" height="139" alt="joinpoint logo" />

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/joinpoint)](https://CRAN.R-project.org/package=joinpoint)
[![R-CMD-check](https://github.com/skhademioore/joinpoint/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/skhademioore/joinpoint/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/skhademioore/joinpoint/actions/workflows/pkgdown.yaml/badge.svg)](https://skhademioore.github.io/joinpoint/)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License: GPL (>= 3)](https://img.shields.io/badge/License-GPL%20(%3E%3D%203)-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![R-universe](https://skhademioore.r-universe.dev/joinpoint/badges/version)](https://skhademioore.r-universe.dev/joinpoint)
<!-- Badges to enable later (uncomment each):
[![DOI](https://zenodo.org/badge/1425996950.svg)](https://zenodo.org/badge/latestdoi/1425996950)
[![Archived on Software Heritage](https://archive.softwareheritage.org/badge/origin/https://github.com/skhademioore/joinpoint/)](https://archive.softwareheritage.org/browse/origin/?origin_url=https://github.com/skhademioore/joinpoint)
-->
<!-- badges: end -->

***joinpoint*** fits joinpoint (segmented line) regression models for trend
analysis (Kim et al. 2000). It finds the points in time at which a trend
changes, summarizes each period by its annual percent change (APC), fixed
periods by the average annual percent change (AAPC), and draws publication
quality figures with ggplot2, static or interactive. Tables, figures and
complete reports are saved for manuscripts in Word, LaTeX, PDF, HTML,
R Markdown and Quarto.

It covers the classical least squares joinpoint model with its error models,
model selection rules and confidence intervals, together with the extensions
of the literature: Poisson and logistic joinpoint models, continuous
joinpoints, covariates, jump and comparability ratio models for coding
changes, pairwise comparisons of trends, and clustering of age groups.

Documentation, articles and the function reference are on the package
website: <https://skhademioore.github.io/joinpoint/>.

![Six panels of age adjusted United States death rates from 1900 to 1998, one per cause of death, with fitted joinpoint models whose segments are colored by trend direction and labeled with their annual percent changes.](man/figures/README-trend.png)

## Installation

Install the released version from [CRAN](https://CRAN.R-project.org/package=joinpoint):

```r
install.packages("joinpoint")
```

or from [R-universe](https://skhademioore.r-universe.dev/joinpoint), which
builds the main branch of the repository:

```r
install.packages(
  "joinpoint",
  repos = c("https://skhademioore.r-universe.dev", "https://cloud.r-project.org")
)
```

On Windows and macOS both provide binary packages, which need no compiler.

The development version is on GitHub:

```r
# install.packages("remotes")
remotes::install_github("skhademioore/joinpoint")
```

Installing from source, as from GitHub, compiles the C++ grid search and
needs a C++ toolchain:

- **macOS**: Xcode Command Line Tools (`xcode-select --install`)
- **Windows**: [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
- **Linux**: `g++` and `make` (usually present by default)

## Quick start

```r
library(joinpoint)

fit <- joinpoint(us_mortality, x = year, y = rate, by = "cause", kmax = 3)
fit                      # joinpoints, APCs and AAPCs for each cause
apc(fit)                 # segment APCs with confidence intervals
aapc(fit)                # average annual percent changes
joinpoints(fit)          # joinpoint locations with confidence intervals
model_selection(fit)     # selection statistics for every model
jp_table(fit)            # formatted table for a manuscript

autoplot(fit, color_by = "trend", log_y = TRUE)
plot_apc(fit)
plot_aapc(fit)
jp_interactive(fit)      # interactive figure with tooltips and zoom

jp_save(jp_table(fit), "trends.docx")      # Word table (also .tex, .md, .csv, ...)
jp_save(autoplot(fit), "trends.png")       # figure (also .pdf, .svg, .tex, ...)
jp_report(fit, "report.qmd")               # Quarto report (also .Rmd, .html, .docx, .pdf)
```

## What is covered

| Method | Function or argument | Reference |
|---|---|---|
| Rates, age adjusted rates, proportions, percents, counts, other values | `joinpoint(type = )`, `age_adjust()` | |
| Linear and log-linear models | `log = ` | Kim et al. (2000) |
| Constant variance, standard errors, Poisson variance | `variance = ` | |
| First order autocorrelated errors (estimated or given), covariance matrix | `autocorrelation = `, `vcov = ` | |
| Exhaustive grid search with placement constraints and points between observations | `jp_control(min_obs_end, min_obs_between, n_grid)` | Lerman (1980) |
| Continuous joinpoints, exact least squares | `continuous = TRUE` | Hudson (1966) |
| Poisson and logistic joinpoint models, exact maximum likelihood, optional quasi-likelihood dispersion | `family = `, `overdispersion = ` | Czajkowski et al. (2008) |
| Survival by year of diagnosis: joinpoint model for life tables, relative survival, annual change of survival, projected survival | `jp_survival()`, `survival_change()`, `jp_life_table()` | Yu et al. (2009); Mariotto et al. (2021) |
| Covariates such as seasonal terms | `covariates = ` | |
| Complex surveys: estimates of the survey package, or individual records with weights, strata, clusters or replicate weights, optionally adjusted for covariates | `jp_survey()`, `jp_survey_records()` | |
| BIC, BIC3, weighted BIC and its alternative, data dependent selection | `method = ` | Kim et al. (2023) |
| Modified BIC | `method = "mbic"` | Zhang and Siegmund (2007) |
| Sequential permutation test | `method = "permutation"` | Kim et al. (2000) |
| Sequential Monte Carlo likelihood ratio test | `method = "lrt"` | Czajkowski et al. (2008) |
| Early stopping of the Monte Carlo tests | `jp_control(n_exceed = , early_stop = )` | Besag and Clifford (1991); Fay et al. (2007); Kim (2010) |
| Minimum APC difference worth detecting | `jp_control(madwd = )` | |
| Parametric intervals: APC, AAPC, joinpoint location | `ci_method = "parametric"` | Kim et al. (2017); Lerman (1980) |
| Empirical quantile intervals and p values | `ci_method = "empirical"` | Kim et al. (2017, 2022) |
| How often each number of joinpoints is selected in resamples; trends over all resamples (experimental intervals) | `jp_selection_uncertainty()` | Efron (2014) |
| AAPC for the full range, last N observations and custom ranges | `jp_control(aapc_full, aapc_last, aapc_ranges)` | Clegg et al. (2009) |
| AAPC interval and comparison of the NCI Joinpoint program | `jp_control(aapc_variance = "nci")` | Clegg et al. (2009) |
| Published conventions of the NCI Joinpoint software in one setting | `jp_control(preset = "nci")` | |
| Projections with prediction intervals, projected counts | `jp_project()` | Li et al. (2022); Miller et al. (2021) |
| Exclusion of data points, shifted x values | `exclude = `, `shift = ` | |
| Excluded years against the values expected from the trend | `jp_excluded()` | Mariotto et al. (2023) |
| Jump model and comparability ratio model | `jump = `, `comparability_ratio = ` | Chen et al. (2020) |
| Pairwise tests of parallelism and coincidence, AAPC comparison, multiplicity adjustment | `jp_compare()` | Kim et al. (2004) |
| Multi-group clustering of age groups | `jp_cluster()` | Kim et al. (2014) |
| Clustering of groups without an order; comparison of given groupings | `jp_cluster(order = "none", partitions = )` | Kim et al. (2014); Chen and Chen (2008) |
| Standard populations: United States 2000, Canada 2011, WHO 2000 to 2025, Europe 2013, Segi, in 18 and 19 age groups | `std_populations` | |
| Model estimates, covariance, goodness of fit (R squared, Durbin-Watson), data and export tables | `model_estimates()`, `vcov()`, `model_selection()`, `as.data.frame()`, `jp_export()` | |
| Bayesian models with an unknown number of joinpoints, with Stan (rstan or cmdstanr) | `jp_bayes()`, `jp_prior()`, `jp_sensitivity()` | Carlin et al. (1992); Tiwari et al. (2005); Martinez-Beneito et al. (2011) |
| SEER*Stat exports with their dictionary (`.dic`), with roles, labels and Joinpoint settings | `read_seerstat()`, `jp_run()` | |
| Interactive graphics with tooltips, linked highlighting and zoom | `jp_interactive()`, `interactive = TRUE` | |
| Tables, figures and reports for Word, LaTeX, PDF, HTML, R Markdown and Quarto | `jp_save()`, `jp_report()` | |

Rates already estimated from a complex survey can be analyzed with their
standard errors (`se = `) or covariance matrix (`vcov = `).
`jp_survey_records()` calculates them from the records, with weights, strata
and clusters or replicate weights.

Not covered: the search for joinpoints in the individual records of a survey
in a single step (`jp_survey_records()` works in two).

The grid search is written in C++ and evaluates each candidate model from
cross products only, so permutation tests and empirical quantile
resampling over thousands of data sets run in seconds.
`jp_control(engine = "R")` runs the same search in R code instead. It is
slower, and is there as a readable reference to check the compiled search
against; the package still needs its compiled code.
`jp_control(cores = 4)` fits many series in four processes at a time, with
the same results.

## Key functions

| Function | Purpose |
|----------|---------|
| `joinpoint()`, `jp_control()` | Fit joinpoint models; search, selection and interval settings |
| `read_seerstat()`, `jp_settings()`, `jp_run()` | Read SEER*Stat exports, show their settings and fit them |
| `apc()`, `aapc()`, `joinpoints()` | Segment APCs, AAPCs and joinpoint locations with confidence intervals |
| `model_selection()`, `model_estimates()`, `jump_estimates()` | Selection statistics and tests, coefficients, jump and comparability ratio |
| `jp_selection_uncertainty()` | How stable the number and the years of the joinpoints are, and what it means for the trends |
| `jp_table()` | Publication table of trends |
| `coef()`, `vcov()`, `fitted()`, `residuals()`, `predict()`, `as.data.frame()` | Standard model methods |
| `tidy()`, `glance()`, `augment()` | Results as data frames with the column names of broom (methods for the generics package) |
| `jp_project()` | Trends extended a few years ahead, with prediction intervals |
| `jp_excluded()` | Excluded years against the values expected from the trend |
| `jp_compare()` | Pairwise tests of parallelism and coincidence, AAPC comparisons |
| `jp_bayes()`, `jp_prior()`, `jp_sensitivity()` | Bayesian models with an unknown number of joinpoints, their prior and its influence |
| `jp_cluster()`, `age_adjust()` | Clustering of age groups, regions or other groups; direct age adjustment |
| `jp_survival()`, `survival_change()`, `jp_proportionality()`, `jp_life_table()` | Survival by year of diagnosis: models, annual change of survival, check of proportional hazards, life tables from individual records |
| `jp_save()`, `jp_report()` | Tables, figures and complete reports in document formats |
| `jp_export()` | Every result table as delimited text or an Excel workbook, also in the layout of the NCI Joinpoint software |
| `autoplot()`, `plot_apc()`, `plot_aapc()`, `plot_models()`, `plot_selection()`, `plot_residuals()` | Figures |
| `jp_interactive()` | Interactive figures |
| `theme_joinpoint()`, `scale_color_joinpoint()`, `scale_fill_joinpoint()` | Theme and color scales of the figures |

## Validation

The test suite checks the package against published analyses and
independent computations:

- the 24 models of the joinpoint tutorial of van Doren (2024) on the US
  mortality data: every joinpoint location, and every published fitted
  value to its two decimals except eight transcription errors and eight
  cells inconsistent with their neighbors at the second decimal (each
  listed in the test); and the selections of its permutation test;
- the prepregnancy BMI analysis of Khademioore et al. (2026, Table 4): the
  BIC values, the joinpoint and its interval (with
  `tau_interval = "literal"` and `tau_limits = "nci"`), the slopes, the segment p values and the
  slope change with its p value;
- brute force maximum likelihood for Poisson and binomial fits, fine grids
  for continuous joinpoints, and `lm()` for covariate adjustment.

## Vignettes

Each vignette tells one analysis from question to figure. Read them on the
[package website](https://skhademioore.github.io/joinpoint/articles/), or
with `vignette(package = "joinpoint")` after installation, in reading order:

*Getting started*

- [`vignette("joinpoint")`](https://skhademioore.github.io/joinpoint/articles/joinpoint.html):
  a century of United States mortality, from a first fit to a manuscript
  table
- [`vignette("published-analysis")`](https://skhademioore.github.io/joinpoint/articles/published-analysis.html):
  reproducing a published analysis of prepregnancy BMI in Ontario, quantity
  by quantity, with interactive figures
- [`vignette("reports")`](https://skhademioore.github.io/joinpoint/articles/reports.html):
  sharing results: tables, figures and reports for Word, LaTeX, PDF, R
  Markdown and Quarto, and interactive graphics

*Methods*

- [`vignette("model-selection")`](https://skhademioore.github.io/joinpoint/articles/model-selection.html):
  how many joinpoints? The selection rules, the permutation test, and
  joinpoints too small to matter
- [`vignette("uncertainty")`](https://skhademioore.github.io/joinpoint/articles/uncertainty.html):
  how certain is a trend? Error models and parametric versus empirical
  quantile intervals, and the uncertain number of joinpoints
- [`vignette("bayesian-models")`](https://skhademioore.github.io/joinpoint/articles/bayesian-models.html):
  how sure is the number of joinpoints? Bayesian models with Stan
- [`vignette("comparing-groups")`](https://skhademioore.github.io/joinpoint/articles/comparing-groups.html):
  did two trends move together? Tests of parallelism and coincidence
- [`vignette("coding-changes")`](https://skhademioore.github.io/joinpoint/articles/coding-changes.html):
  breaks that are not trends, from outliers to coding changes
- [`vignette("clustering")`](https://skhademioore.github.io/joinpoint/articles/clustering.html):
  which age groups share a trend? Age adjustment and clustering
- [`vignette("extensions")`](https://skhademioore.github.io/joinpoint/articles/extensions.html):
  counts, seasons and joinpoints between observations

*Graphics*

- [Graphics gallery](https://skhademioore.github.io/joinpoint/articles/graphics-gallery.html)
  (website only): every figure the package draws, and how to adapt it for a
  paper, a slide or a report

## References

Besag J, Clifford P (1991). Sequential Monte Carlo p-values. *Biometrika*
78:301-304.

Carlin BP, Gelfand AE, Smith AFM (1992). Hierarchical Bayesian analysis of
changepoint problems. *Applied Statistics* 41:389-405.

Chen J, Chen Z (2008). Extended Bayesian information criteria for model
selection with large model spaces. *Biometrika* 95:759-771.

Chen HS, Zeichner S, Anderson RN, Espey DK, Kim HJ, Feuer EJ (2020). The
joinpoint-jump and joinpoint-comparability ratio model for trend analysis
with applications to coding changes in health statistics. *Journal of
Official Statistics* 36:49-62.

Clegg LX, Hankey BF, Tiwari R, Feuer EJ, Edwards BK (2009). Estimating
average annual percent change in trend analysis. *Statistics in Medicine*
28:3670-3682.

Czajkowski M, Gill R, Rempala G (2008). Model selection in logistic
joinpoint regression with applications to analyzing cohort mortality
patterns. *Statistics in Medicine* 27:1508-1526.

Efron B (2014). Estimation and accuracy after model selection. *Journal of
the American Statistical Association* 109:991-1007.

Fay MP, Kim HJ, Hachey M (2007). On using truncated sequential probability
ratio test boundaries for Monte Carlo implementation of hypothesis tests.
*Journal of Computational and Graphical Statistics* 16:946-967.

Hudson DJ (1966). Fitting segmented curves whose join points have to be
estimated. *Journal of the American Statistical Association* 61:1097-1129.

Khademioore S, Darling EK, D'Souza R, Muraca GM, Guo Y, Anderson LN (2026).
Prepregnancy body mass index in Ontario from 2012 to 2022: a
population-based descriptive study. *Canadian Journal of Public Health*.

Kim HJ (2010). Bounding the resampling risk for sequential Monte Carlo
implementation of hypothesis tests. *Journal of Statistical Planning and
Inference* 140:1834-1843.

Kim HJ, Fay MP, Feuer EJ, Midthune DN (2000). Permutation tests for
joinpoint regression with applications to cancer rates. *Statistics in
Medicine* 19:335-351.

Kim HJ, Fay MP, Yu B, Barrett MJ, Feuer EJ (2004). Comparability of
segmented line regression models. *Biometrics* 60:1005-1014.

Kim HJ, Luo J, Kim J, Chen HS, Feuer EJ (2014). Clustering of trend data
using joinpoint regression models. *Statistics in Medicine* 33:4087-4103.

Kim HJ, Luo J, Chen HS, et al. (2017). Improved confidence interval for
average annual percent change in trend analysis. *Statistics in Medicine*
36:3059-3074.

Kim HJ, Chen HS, Byrne J, Wheeler B, Feuer EJ (2022). Twenty years since
Joinpoint 1.0: two major enhancements, their justification, and impact.
*Statistics in Medicine* 41:3102-3130.

Kim HJ, Chen HS, Midthune D, et al. (2023). Data-driven choice of a model
selection method in joinpoint regression. *Journal of Applied Statistics*
50:1992-2013.

Lerman PM (1980). Fitting segmented regression models by grid search.
*Journal of the Royal Statistical Society, Series C* 29:77-84.

Li J, Chan NB, Xue J, Tsoi KKF (2022). Time series models show comparable
projection performance with joinpoint regression: a comparison using
historical cancer data from World Health Organization. *Frontiers in Public
Health* 10:1003162.

Mariotto AB, Feuer EJ, Howlader N, Chen HS, Negoita S, Cronin KA (2023).
Interpreting cancer incidence trends: challenges due to the COVID-19 pandemic.
*Journal of the National Cancer Institute* 115:1109-1111.

Martinez-Beneito MA, Garcia-Donato G, Salmeron D (2011). A Bayesian
joinpoint regression model with an unknown number of break-points. *Annals
of Applied Statistics* 5:2150-2168.

Miller KD, Siegel RL, Liu B, et al. (2021). Updated methodology for
projecting U.S.- and state-level cancer counts for the current calendar year:
Part II: evaluation of incidence and mortality projection methods. *Cancer
Epidemiology, Biomarkers & Prevention* 30:1993-2000.

Tiwari RC, Cronin KA, Davis W, Feuer EJ, Yu B, Chib S (2005). Bayesian model
selection for join point regression with application to age-adjusted cancer
rates. *Journal of the Royal Statistical Society, Series C* 54:919-939.

van Doren T (2024). Estimating time points of significant change in
cause-specific mortality: joinpoint regression in R. *The Denominator*.
doi:10.6069/JK1Y-7Z16

Zhang NR, Siegmund DO (2007). A modified Bayes information criterion with
applications to the analysis of comparative genomic hybridization data.
*Biometrics* 63:22-32.

## Citing joinpoint

```r
citation("joinpoint")
```

Releases will be archived on [Zenodo](https://zenodo.org/) with a citable DOI
(the DOI badge appears after the first release). The repository ships
machine-readable citation and software metadata for FAIR harvesters:

- [`CITATION.cff`](https://github.com/skhademioore/joinpoint/blob/main/CITATION.cff): Citation File Format (GitHub "Cite this
  repository", Zenodo).
- [`codemeta.json`](https://github.com/skhademioore/joinpoint/blob/main/codemeta.json): CodeMeta 2.0 software metadata crosswalk.
- [`.zenodo.json`](https://github.com/skhademioore/joinpoint/blob/main/.zenodo.json): Zenodo deposit metadata (author, ORCID,
  license, related identifiers).
- [`ro-crate-metadata.json`](https://github.com/skhademioore/joinpoint/blob/main/ro-crate-metadata.json): RO-Crate 1.1 packaging
  and provenance.
- [`inst/CITATION`](https://github.com/skhademioore/joinpoint/blob/main/inst/CITATION): the R-level citation
  (`citation("joinpoint")`).

All carry the GPL-3.0-or-later SPDX identifier and the author's ORCID.

## Authors

- [Sahar Khademioore](https://orcid.org/0000-0002-3025-0006) (author, maintainer)

## Acknowledgments

Portions of the package code, documentation, and vignettes were drafted and
reviewed with the assistance of large language models: Anthropic's Claude
Opus 5.5 and Fable 5.1 and OpenAI's ChatGPT 6 Astra. All methodological
choices, design decisions, and the final review and validation were performed
by the author, who takes responsibility for the package's contents.

## License

GPL (>= 3). See [`LICENSE.md`](LICENSE.md) for the full license text.
