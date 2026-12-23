# joinpoint (development version)

**Results that differ from version 0.1.0.** The reasons and the sizes of these
changes are given further below.

* Default analyses (least squares fits with empirical quantile intervals) have
  the same estimates, intervals and p values for the selected model, with
  two exceptions: in series of about 40 or more observations a higher
  maximum number of joinpoints can be compared, so more joinpoints can be
  selected (`kmax` sets it); and a jump has a new interval and p value.
* The other models of a default analysis have parametric intervals, because
  empirical ones are calculated for the selected model only
  (`eq_final_only = TRUE` in `jp_control()`). Their AAPC and joinpoint limits
  change as in the next point. `model = "all"` shows them, and `jp_export()`
  writes them by default.
* Fits with `ci_method = "parametric"`: intervals and p values of AAPCs over
  several segments, and limits of joinpoints.
  `jp_control(aapc_variance = "nci", tau_limits = "nci")` gives the previous
  ones for least squares fits with uncorrelated errors.
* Poisson and binomial fits: standard errors, intervals and p values with
  joinpoints, with `jump` or with `overdispersion = TRUE`.
* `jp_compare()`: p values of the tests, and the comparison of AAPCs.
* Fits with `jump` or a comparability ratio, with
  `autocorrelation = "estimate"`, or with autocorrelated errors in unevenly
  spaced series.
* Error bars of observed values calculated from counts, in `autoplot()`.

**New features and changes**

* `jp_survival()` fits joinpoint models to the survival of patients by year of
  diagnosis, from life tables (Yu et al. 2009): cause specific or all cause
  survival, or relative survival with the expected survival given. It
  estimates the annual percent change of the hazard in each segment, handles
  recent years with a short follow-up, and by default allows for variation
  between years of diagnosis, which the published method does not
  (`overdispersion = FALSE`). `survival_change()` gives the annual change of
  survival in percentage points, `predict()` observed and fitted survival with
  projected values marked, `jp_proportionality()` tests whether all intervals
  since diagnosis share one trend, and `jp_life_table()` makes the life tables
  from individual records. `apc()`, `aapc()`, `joinpoints()`,
  `model_selection()`, `autoplot()`, `tidy()` and `glance()` work on the
  fits. `simulated_survival` is a simulated data set for the examples.
* `jp_bayes()` fits Bayesian joinpoint models with an unknown number of
  joinpoints, with Stan through the rstan or the cmdstanr package: normal
  errors (estimated variance, known standard errors, autocorrelated errors),
  Poisson, negative binomial and binomial counts. It gives the probability
  of each number of joinpoints and of a joinpoint at each time point, and
  trends, yearly changes, AAPCs and predictions averaged over the number of
  joinpoints, with credible intervals. `apc()`, `aapc()`, `joinpoints()`,
  `model_selection()`, `predict()`, `autoplot()`, `tidy()` and `glance()`
  work on the fits, `jp_prior()` sets the prior and `jp_sensitivity()` shows
  what depends on it. Neither rstan nor cmdstanr is needed to install the
  package.
* `joinpoint()` says when a selected joinpoint lies near a long gap in the
  observations (at least three times the usual spacing) and the search did
  not look inside the gap, and names the settings that do. The message is
  also kept as a note of the fit. Estimates do not change. The vignette on
  extensions shows an example.
* `jp_control(engine = "R")` runs the grid search of least squares fits in R
  code instead of the compiled search, which stays the default. It examines
  the same placements under the same rules and gives the same fits up to
  rounding, but is slower (roughly 5 to 20 times); it is a readable
  reference to check the compiled search against. The time budget
  recommends the same maximum number of joinpoints for both engines.
* The grid search accepts a maximum number of joinpoints above the number
  of candidates also when a nearly exact fit is searched again from the
  residual vectors.
* Standard errors, confidence intervals and p values of Poisson and binomial
  fits (`family = "poisson"` or `"binomial"`) allow for the estimated
  joinpoints: they come from the information matrix of all parameters,
  joinpoints included, instead of treating the joinpoints as known. **This
  affects every such fit with at least one joinpoint.** Intervals of APCs,
  AAPCs, intercepts, slope changes, covariate and jump coefficients become
  wider and p values larger, so some trends reported as significant by
  version 0.1.0 may no longer be; analyses made with that version should be
  run again. In simulations with 12 to 40 observations, 95% intervals of the
  segment trends covered 57% to 94% of the time before (80% on average) and
  cover 89% to 100% now (94% on average). Estimates, the selected number of
  joinpoints, the likelihood ratio test, fits without joinpoints and least
  squares fits do not change; joinpoint intervals change only in where their
  limits are located (see below). A segment with fewer than
  two observations beside its joinpoints has no interval, as in least
  squares fits.
* Poisson and binomial fits with an estimated dispersion
  (`overdispersion = TRUE`) use t instead of normal quantiles for all tests
  and intervals (APC, AAPC, intercepts, slope changes, covariate and jump
  coefficients) and an F instead of a chi-square quantile for the profile
  deviance intervals of the joinpoints, as is usual for quasi-likelihood. The
  degrees of freedom are those of the dispersion: observations less all
  parameters, joinpoints included, of the largest model fitted. **This
  affects every fit with `overdispersion = TRUE`, also without joinpoints:**
  intervals become wider and p values larger, most of all in short series and
  with a large `kmax`. In simulations with 12 to 40 observations and a
  dispersion of 3 or 10, 95% intervals covered 93% on average before and 95%
  now. Fits with the dispersion fixed at 1, the default, estimates and the
  selected number of joinpoints do not change.
* `std_populations` gains the Canadian 2011 standard, the World Health
  Organization world standard (2000 to 2025), the European standard (EU-27
  plus EFTA 2011 to 2030) and the 2000 United States standard million, each
  in 19 age groups (0, 1-4, 5-9, ..., 85+) and in 18 (0-4, ..., 85+, names
  ending in `_18`), and the 18 group version of the 2000 United States
  standard. `age_adjust()` and `jp_cluster()` accept the name of a standard,
  as in `standard = "canada2011_18"`, and match its age groups to the labels
  of the data.
* `jp_compare()` has a new argument `permute`. The default, `"nci"`,
  exchanges the null model residuals of the two groups only within the same
  time point, the procedure of Kim et al. (2004) and the exchangeability
  assumption that the NCI Joinpoint software documents for its test of
  parallelism. **Default p values of `jp_compare()`
  therefore change**; test statistics do not. `permute = "all"` permutes the
  residuals over groups and time points and gives the p values of version
  0.1.0 for the same seed. A warning is given when a series is too short for
  the permutation within time points to reach `alpha`. The help page
  describes when each scheme is preferable.
* `tidy()`, `glance()` and `augment()` methods for joinpoint fits, with the
  column names of broom: segment APCs, AAPCs, joinpoints or coefficients,
  one row of model statistics per series, and fitted values, residuals and
  segments per observation or for new data. `tidy()` also takes the results
  of `jp_compare()` and `jp_cluster()`. The methods are available once
  generics or broom is loaded; neither is required.
* The README describes installation from CRAN, R-universe and GitHub, and the
  use of rates estimated from a survey.
* Comparability ratio models with `cr_variance > 0` and the default
  `cr_covariance = "shared"` count the joinpoints of the largest model in the
  degrees of freedom of the error variance, `n - 2 (kmax + 1)`, search the
  joinpoints again under the covariance that includes the ratio, and take the
  standard errors of each model from its own residuals. In 0.1.0 the error
  variance was too small, most of all for short series and a large `kmax`:
  slope intervals usually become wider, with coverage closer to the nominal
  level, and the selected number of joinpoints can change. Results now
  approach those of `cr_variance = 0` as the variance goes to zero.
* The comparability ratio estimated by a jump model (the odds ratio of
  binomial fits) has the test of the jump and the exponentiated limits of its
  interval, instead of normal quantiles on the scale of the ratio. This
  affects the ratio row of `jump_estimates()` for every jump model.
* For least squares jump models with joinpoints, the interval and the p value
  of the jump allow for the estimated joinpoints instead of taking them as
  known. They are similar when the joinpoints are far from the coding change;
  close to it the interval is wider, or available where it was missing. In
  simulations with a joinpoint at the coding change, 0.1.0 often gave no
  interval, and the intervals it gave contained the true ratio in about 60 %
  of samples or fewer instead of 95 %.
* `jump_estimates()` has a new column `confounded`, and `joinpoint()` warns,
  when a joinpoint cannot be told apart from the coding change, so that the
  estimated ratio depends on where the joinpoint is placed.
* `jump_estimates()` tests a supplied comparability ratio against 1 and gives
  its confidence interval; it returned `NULL` for these models before.
* The vignette "Breaks that are not trends" shows how to put the standard
  model, the jump model and the model with a known comparability ratio of one
  series side by side, and rates with and without delay adjustment, and how to
  read their differences.
* `jp_survey()` turns the yearly estimates of `survey::svyby()` (means,
  proportions, ratios, with one or several by-variables) into data for
  `joinpoint()`, with their standard errors and their covariance between
  years. It warns when sampling units are repeated over the years but the
  covariance is missing, and when the covariance rests on too few sampling
  units; `smooth = TRUE` stabilizes it. `scale = "logit"` gives log odds for
  proportions near 0 or 1.
* `jp_survey_records()` calculates yearly means, proportions, ratios or
  totals from the records of a survey (weights, strata, clusters of several
  stages, finite population corrections, or a design object of the survey
  package, also with replicate weights), with their covariance between years
  and optional age standardization, as data for `joinpoint()`. `adjust`
  gives yearly values adjusted for covariates of the records, from a weighted
  regression with a separate effect for every year.
* `joinpoint(known_variance = TRUE)` takes the standard errors or the
  covariance of the estimates as they are, instead of estimating their
  scale from the scatter around the trend, with the degrees of freedom
  `variance_df`.
* `jp_pool()` pools yearly estimates over multiple imputations of individual
  records by Rubin's rules, on the scale of the model and with the covariance
  between years, so that one joinpoint model is fitted to one series. It
  takes a list of estimates, or `mids` (mice) and `imputationList` (mitools)
  objects with a function that calculates the estimates.
* `vcov` can be used with several cohorts; each uses its own rows and columns.
* The vignette "Trends in survey data" explains when each of these is
  appropriate.
* `jp_cluster(order = "none")` clusters groups without an order, such as
  regions or states: all partitions are compared for up to 10 groups, and an
  agglomerative search with the same criterion is used for more. The BIC
  is charged for the larger number of possible partitions.
* `jp_cluster(partitions = )` compares groupings chosen by the user by the
  BIC of the clustering and fits the final models to the best one.
* Parametric confidence intervals and p values of AAPCs over several segments
  allow for the estimated joinpoints: the AAPC on the log scale is the
  difference of the fitted trend at the two ends of the range divided by its
  length, with the variance of that difference and t quantiles (Kim et al.
  2017). The standard error of version 0.1.0 was too large for the whole
  series, often two to three times, and could be too small for a shorter
  range around a joinpoint. Results change for least squares fits with
  `ci_method = "parametric"`, for `aapc(ranges = )` and, in default fits, for
  the models that were not selected, whenever a range spans more than one
  segment: AAPCs over the whole series get much narrower intervals and more of
  them differ significantly from zero; AAPCs over a short range around a
  joinpoint can get wider ones. In a jump model whose jump cannot be separated from a joinpoint
  next to it, the AAPC across the jump, like the jump itself, has no
  interval. Estimates, empirical quantile intervals (the default for the
  selected model), AAPCs inside one segment, APCs and joinpoints do not
  change.
  `jp_control(aapc_variance = "nci")` gives the interval of
  Clegg et al. (2009) used by the NCI Joinpoint program and by version 0.1.0:
  segment lengths taken as known, normal quantiles. It also takes the slopes
  as uncorrelated, so with correlated errors and in Poisson and binomial fits
  it differs from 0.1.0.
* `jp_compare()` compares AAPCs with these variances, by a t test of the
  difference of the average log slopes with Satterthwaite's degrees of
  freedom; the difference, its interval and its standard error (new column
  `se`) are in percentage points. The z test of version 0.1.0 almost never
  rejected equal AAPCs over the whole series and so missed real differences,
  but rejected them too often over a short range around a joinpoint. All p values and intervals of the AAPC
  comparison change; `aapc_variance = "nci"` gives the earlier test.
  `aapc_pairs = "all"` compares the AAPCs of all pairs, not only of those
  whose first test rejects.
* `method = "wbic_alt"` selects the number of joinpoints by the weighted BIC
  with the smallest instead of the largest local partial R squared as weight
  (Kim et al. 2023, remark 4.3). It is meant for comparison only: with clear
  changes it often selects too many joinpoints. The default remains `"wbic"`.
* `autocorrelation = "estimate"` estimates the correlation by restricted
  maximum likelihood, which allows for the fitted coefficients and
  joinpoints, given the model selected by the weighted BIC, and is never
  negative. The estimate of 0.1.0 was far too low, about -0.3 to -0.4 for
  independent errors with the recommended `kmax`. All fits with
  `autocorrelation = "estimate"` change: estimates are higher, intervals
  usually wider and joinpoints often fewer. Coverage is nominal for independent
  errors. With autocorrelated errors it is better than before but still below
  nominal, most of all when they are strongly correlated; the help page gives
  figures. A message is given for series of fewer than 24 observations and a
  warning for estimates above 0.9. The shared variance of a supplied
  comparability ratio is part of the likelihood.
* `autocorrelation = "nci"` keeps the estimate of 0.1.0, the lag one
  autocorrelation of the residuals of the largest model, the model that the
  NCI Joinpoint program uses for its estimate according to its help.
* Autocorrelated errors, with a given or an estimated correlation, follow the
  elapsed time: errors at `x_i` and `x_j` have the correlation
  `rho^(|x_i - x_j| / d)`, with `d` the usual spacing. This changes fits of
  unevenly spaced series, which counted observations (with a warning).
  Evenly spaced series, also with excluded observations, are not affected.
* The limits of the parametric confidence interval of a joinpoint are located
  between the grid points, where the fit stops being close enough to the best
  one. Version 0.1.0 reported the outermost accepted observations, as the help
  of the NCI Joinpoint software describes. When a trend changes between two
  observations that interval was too short: with a sharp change it often
  consisted of a single year and missed the change. In simulations with one
  change between two observations the 95% interval covered 4 to 93% before
  and covers 92 to 99% now. Results change for fits with
  `ci_method = "parametric"`, including Poisson and binomial fits, unless
  `continuous = TRUE`, and in default fits for the models that were not
  selected: each limit moves outward by up to one grid step, so the
  intervals are usually about one step wider in all and their limits are no
  longer whole years. Joinpoints, empirical quantile intervals (the default
  for the selected model) and all other results do not change.
  `jp_control(tau_limits = "nci")` gives the previous limits.
* `read_seerstat()` reads data exported from SEER*Stat with their dictionary
  (`.dic`): labels, missing codes, thousands separators, footnote symbols,
  quoted and compressed files. It recognizes the time, the rate, its standard
  error, counts, populations and by-variables, and turns Joinpoint settings in
  the dictionary into arguments. Entries that are not applied are reported.
  `jp_run()` fits the model from the file, with any argument replaced, and
  `jp_settings()` shows the roles and settings.
* `age_adjust()` keeps the names of the time and by-variables when they are
  not valid R names.
* `jp_control(eq_support = )` chooses how far the resampled residuals of the
  empirical quantile method extend beyond the observed ones: `"kim2017"`
  (Kim et al. 2017, the default and the rule of version 0.1.0) or `"kim2022"`
  (Kim et al. 2022), whose intervals are narrower and cover less often in
  short series. The help page gives the coverage of both. The rule is shown by
  `print()`, in reports and in the run summary of `jp_export()`. Settings and
  fits saved by version 0.1.0 are read as `"kim2017"`.
* `jp_control(early_stop = )` stops the permutation and likelihood ratio
  tests early whether they reject or not: `"curtailed"` when the remaining
  simulations cannot change the decision, `"bvalue"` when the B-value leaves
  the boundary of Fay, Kim and Hachey (2007) and Kim (2010), with valid p
  values at the stopping point. The default, `"none"`, still runs all
  `n_perm` simulations.
* `apc()`, `aapc()`, `joinpoints()` and `model_selection()` are S3 generics
  with methods for `joinpoint` objects, so that other trend models can
  provide them. Arguments and results for `joinpoint` objects do not change;
  other objects get an error that says what is expected.
* The time budget of `jp_control()` estimates the computing time of a search
  much more closely, so fewer analyses have their recommended maximum number
  of joinpoints lowered: a default analysis of 99 points now compares up to 4
  joinpoints instead of 3, and can select more. The message reports the estimated time and how to
  override the budget. The estimate does not depend on the speed of the
  computer, so the same call compares the same models everywhere.
* `jp_control(cores = )` fits the series given by `by` in several processes,
  using the parallel package: forked processes where that is safe, new R
  processes on Windows and in graphical front ends. `jp_compare()` (by
  default with the setting of the fit) compares several pairs and
  `jp_cluster()` analyzes several cohorts at the same time. Results,
  messages, warnings and skipped series are the same for any number of
  processes. The default is one process.
* `jp_export(layout = "nci")` writes the text files that the NCI Joinpoint
  software exports (data, APCs, AAPCs, model estimates, model selection, final
  selected models and jump models), with the same column names in the same
  order, for scripts and spreadsheets that read them. The help page lists the
  columns that are filled differently and the tables that are left out.
* `jp_export(format = "xlsx")` writes an Excel workbook with one sheet per
  table (needs the writexl package).
* `jp_export()` has choices for missing values, line ends, the decimal
  separator and the number of decimals of its text files.
* The interval and the p value of the jump of Poisson and binomial fits, and of
  the ratio or odds ratio calculated from it, are based on the profile
  deviance: the interval has the values of the jump that fit almost as well as
  the estimate when the joinpoints are placed again for each value. **This
  affects every Poisson and binomial fit with `jump`.** Without joinpoints, or
  with joinpoints far from the coding change, the results are close to the
  Wald intervals used before. With a joinpoint at the change, 40 to 60% of
  those intervals were missing in simulations with 24 observations and the
  others contained the true jump in only 45 to 77% of samples; the new
  interval was always given and contained it in 92 to 96%. Estimates and
  standard errors do not change.
* A limit of the interval of a jump is infinite, with a warning, when the data
  do not bound the jump on that side, for example when there are no events
  under the old coding.
* Least squares fits keep a joinpoint among observations that lie extremely
  close together compared with the rest of the series (by a factor of about
  1e7 or more). The search found such a joinpoint, but the fit of version
  0.1.0 left it out.
* Printed Poisson and binomial fits no longer say that their intervals are
  conditional on the estimated joinpoint locations.
* `jp_control(preset = "nci")` sets the published conventions of the NCI
  Joinpoint software at once: the AAPC interval, the limits of joinpoint
  intervals and the resampled residuals and, where the arguments are not
  given, the covariance of a comparability ratio in `joinpoint()` and the
  standardization in `jp_cluster()`. Arguments given in the call keep their
  values, and `print()`, `jp_export()` and `jp_report()` show the settings.
  The help page names the sources and what can still differ. The defaults of
  the package do not change.
* `jp_selection_uncertainty()` shows how much the results of a least squares
  fit depend on the selected number of joinpoints. It resamples each series
  from the largest model, repeats the selection in every resample and reports
  how often each number and each joinpoint location is chosen, with the AAPCs
  and the trend of the last segment over all resamples. Their percentile
  intervals are experimental: in simulations they covered 89% to 99%, where
  the intervals of the fit covered as little as 24% for the last years when a
  weak change was missed, but they can be several times as wide. The help page
  gives the figures. The results of `joinpoint()` do not change.
* `jp_project()` extends the fitted trends a few observations into the future,
  from the last segment or from the average change of a recent period, with
  prediction intervals for the observed values. They allow for the
  uncertainty of the trend, the joinpoints and the residual variance and for
  the variation of a new observation, for constant variance, standard errors,
  autocorrelated errors and Poisson and binomial fits. With future
  populations it also projects counts. The default is three observations, and
  more than five give a warning. The help page describes when the intervals
  fail. `autoplot()`, `jp_table()`, `jp_save()`, `jp_export()` and
  `jp_interactive()` accept the result.
* The parametric p values of the APC and AAPC are 1 for every constant series.
  They were missing when all logarithms (or, in linear models, all values)
  were exactly zero, as in a series of ones. `model_estimates()` also gives
  p = 1 for such a slope, where it gave `NaN` or tested the rounding error.
* `autoplot(error_bars = TRUE)` draws exact Poisson limits for counts given as
  the response, and exact Poisson or binomial limits for all rates,
  proportions and percents calculated from counts. Version 0.1.0 used 1.96
  standard errors for some of them, which gave limits below zero for small
  counts.
* `jp_export()` treats `prefix` as a name only. In version 0.1.0 an export with
  brackets or stars in its prefix, such as `A[1]`, could delete a file of
  another export, `A1`, and keep its own outdated one.
* `jp_export()` writes a supplied covariance matrix in the order of the
  exported observations, so that the two files belong together. In version
  0.1.0 they did not when the input was not sorted by time.
* `jp_export()` keeps quotes inside labels, and its run summary has all digits
  of the settings and those of a comparison, projection or clustering.
* `jp_save()` and `jp_report()` accept file names with a percent sign. Before,
  `%d` in the name of a figure was replaced by a page number, and such a report
  could not be rendered.
* Fits with a supplied covariance matrix are described as such by `print()`
  and `jp_report()`, not as fits with constant variance. Tables and reports
  of fits without an AAPC no longer name one, and `plot_models()` names the
  test or rule that selected the model when it was not a criterion.
* `jp_excluded()` compares the observations left out of a fit with `exclude`
  with the values expected from the trend of the others: the difference in
  percent and a prediction interval, and for rates calculated from counts the
  observed and the expected count.

# joinpoint 0.1.0

## Models

* `joinpoint()` fits joinpoint regression models to one or more series
  (cohorts given by `by`): linear or log-linear models of rates, age adjusted
  rates, proportions, percents, counts or other values, with constant
  variance, supplied standard errors, Poisson variance, first order
  autocorrelated errors (estimated at the actual gaps when observations are
  excluded) or a supplied covariance matrix.
* Joinpoints are found by an exhaustive grid search with placement
  constraints and optional points between observations (Lerman 1980),
  compiled in C++ and evaluated from cross products, with an exact search
  from residual vectors when a model fits almost perfectly. Fitted values
  are evaluated in centered coordinates, so shifted or distant x values keep
  full precision.
* Poisson and logistic joinpoint models fitted by exact maximum likelihood
  (Czajkowski et al. 2008), with every candidate compared at convergence,
  Wald intervals from the QR factorization, profile deviance joinpoint
  intervals, deviance based criteria and optional quasi-likelihood dispersion.
* Continuous joinpoints between observations by an exact search (Hudson 1966).
* Covariates (`covariates = ~ ...`), excluded data points, shifted x values,
  jump and comparability ratio models for coding changes (Chen et al. 2020),
  with the uncertainty of the comparability ratio shared by all old coding
  observations (its known variance kept apart from the estimated residual
  variance) or added to each of them as in the NCI Joinpoint program.

## Model selection

* WBIC, BIC, BIC3, modified BIC, data dependent selection, the sequential
  permutation test (Kim et al. 2000) and a sequential Monte Carlo likelihood
  ratio test, with optional early stopping (Besag and Clifford 1991) and a
  minimum APC difference worth detecting.
* A time budget lowers the recommended maximum number of joinpoints when the
  exhaustive search would be too slow, also across the age group blocks of
  clustering.

## Inference

* APC, AAPC (full range, last N observations, custom ranges) and joinpoint
  location estimates with parametric or empirical quantile confidence
  intervals and p values (Kim et al. 2017).
* Pairwise tests of parallelism and coincidence with AAPC comparisons and
  multiplicity adjustment (`jp_compare()`; Kim et al. 2004).
* Clustering of contiguous age groups (`jp_cluster()`), with final cluster
  rates standardized by the original or the compressed age groups (the
  settings are kept in the result), and
  direct age adjustment with delay factors (`age_adjust()`).

## Output and graphics

* Exact fits are recognized: a constant series has a zero trend with p = 1,
  an unidentified joinpoint gets the whole admissible interval, and
  parameters that are not estimable get no standard error.
* Accessors `apc()`, `aapc()`, `joinpoints()`, `model_selection()`,
  `model_estimates()`, `jump_estimates()`, the publication table `jp_table()`,
  `coef()` and `vcov()` methods with matching parameters, `fitted()`,
  `residuals()`, `predict()` (one prediction per row of `newdata`) and
  `as.data.frame()` methods, and `jp_export()` for delimited text files.
* `ggplot2` graphics: `autoplot()` trend figures with segment labels placed to
  avoid each other, the curves, the points and their error bars (exact
  Poisson or binomial limits for rates calculated from counts);
  `plot_apc()`, `plot_aapc()`, `plot_models()`, `plot_selection()`,
  `plot_residuals()` (autocorrelation lags counted in time steps across
  excluded observations), comparison plots, `theme_joinpoint()` and color
  scales.
* Interactive graphics (`jp_interactive()`, or `interactive = TRUE` in the
  plot functions) built with ggiraph: tooltips with the APC, confidence
  interval and p value of each segment, the values of the observations and
  the joinpoint intervals, linked highlighting and zoom, for the RStudio
  viewer, HTML documents, pkgdown sites and Shiny.

## Export and reports

* `jp_save()` writes tables to delimited text, Markdown, LaTeX (booktabs),
  Word, OpenDocument, PowerPoint, RTF, HTML and PDF; figures to the image
  formats of ggplot2, LaTeX figures and documents; and interactive graphics
  to standalone web pages.
* `jp_report()` writes a complete report of a fit as an R Markdown or Quarto
  source, or renders it to HTML, Word, OpenDocument, PDF, Markdown or LaTeX.
* With `options(joinpoint.knit_table = TRUE)`, fits printed in R Markdown
  and Quarto documents appear as formatted tables.

## Data and documentation

* Data sets `us_mortality`, `std_populations` and `ontario_bmi`.
* Nine vignettes, including a reproduction of a published analysis of
  prepregnancy body mass index (Khademioore et al. 2026).
