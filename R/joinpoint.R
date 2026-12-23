#' Control settings for joinpoint fitting
#'
#' Settings of the grid search, model selection, confidence intervals,
#' AAPC ranges and random number generation.
#'
#' @param min_obs_end Minimum number of observations from a joinpoint to
#'   either end of the data, excluding the joinpoint itself when it falls on
#'   an observation (1 to 9, default 2).
#' @param min_obs_between Minimum number of observations between two
#'   joinpoints, excluding joinpoints that fall on observations (0 to 9,
#'   default 2).
#' @param n_grid Number of grid points placed between adjacent observed x
#'   values in the grid search (0 to 9, default 0).
#' @param alpha Overall significance level of the sequential permutation test.
#' @param n_perm Number of randomly permuted data sets for the permutation
#'   test (default 4499).
#' @param n_exceed Optional early stopping of the permutation and likelihood
#'   ratio tests (Besag and Clifford 1991): simulation stops once
#'   `n_exceed` simulated statistics reach the observed one, at simulation
#'   `L`, and the p value is `n_exceed / L`. `NULL` runs all `n_perm`
#'   simulations. Values of 10 to 20 save most of the time of tests that do
#'   not reject.
#' @param perm_seed Random number seed for the permutation test (`NULL` for
#'   the current random number stream). The global random number state is
#'   saved before the seed is set and restored afterwards (`.Random.seed`;
#'   with the Box-Muller normal generator, a normal deviate R keeps outside
#'   `.Random.seed` is not restored).
#' @param n_resample Number of resampled data sets for the empirical quantile
#'   confidence intervals (default 5001). The empirical p value is twice the
#'   fraction of resampled estimates on the other side of zero, at least
#'   `1 / n_resample` (its resolution); the interval uses interpolated
#'   quantiles, so with few resamples the two can disagree near the
#'   significance level. The significance flags follow the p values.
#' @param eq_seed Random number seed for the empirical quantile method
#'   (`NULL` for the current random number stream). The global random number
#'   state is saved before the seed is set and restored afterwards (except
#'   for the normal deviate cached by the Box-Muller generator; see
#'   [RNGkind()]).
#' @param eq_final_only Use the empirical quantile method only for the final
#'   selected model; other models get parametric intervals.
#' @param seed_mode `"constant"` uses the same seed for every cohort;
#'   `"vary"` uses `seed * g + (g - 1)` (modulo `2^31 - 1`) for cohort `g`.
#' @param alpha_apc,alpha_aapc,alpha_joinpoint,alpha_jump Significance levels
#'   for the APC, AAPC, joinpoint location and jump or comparability ratio
#'   intervals.
#' @param aapc_full Compute the AAPC over the full range of the data.
#' @param aapc_last Integer vector (up to two values) of "Last X observations"
#'   AAPC ranges: the range from the X-th last observation of the cohort,
#'   excluded observations counted, to the last included one.
#' @param aapc_ranges List of up to seven numeric `c(start, end)` ranges
#'   anywhere within the data range.
#' @param madwd Minimum APC difference worth detecting, in percentage points
#'   (`NULL` to disable).
#' @param dds_cutoffs Cutoffs `c < d` of the data dependent selection.
#' @param infeasible What to do when a cohort has too few observations for
#'   the requested `kmax` under the placement constraints: `"reduce"` lowers
#'   `kmax` to the largest feasible value, `"recommended"` uses the
#'   recommended maximum for the cohort, and `"skip"` leaves the cohort out.
#'   A warning is given in every case. A `kmin` above the feasible maximum
#'   is never lowered: the cohort is left out with a warning (the call fails
#'   if no cohort remains).
#' @param tau_interval Cutoff of the parametric interval of joinpoint
#'   locations. A location is accepted when the best fit with the joinpoint
#'   there has a residual sum of squares of at most
#'   `Q (1 + k F / (n - p))` (`"lerman"`, Lerman 1980), where `Q` is the
#'   minimum, `k` the number of joinpoints, `p` the number of parameters
#'   (joinpoints included) and `F` the quantile of the F distribution on `k`
#'   and `n - p` degrees of freedom. `"literal"` uses
#'   `Q (1 + k / (n - p)) F`, the formula as printed in the help of the NCI
#'   Joinpoint software; it multiplies the whole bracket by `F` and gives
#'   wider intervals. Either cutoff allows for all `k` locations together, so
#'   the intervals of one model are simultaneous: with several joinpoints
#'   each interval is wider than one for that joinpoint alone. See
#'   `tau_limits` for where the limits lie.
#' @param time_budget Approximate computing time, in seconds, allowed for
#'   the exhaustive search of each series (in [jp_cluster()], of all age
#'   group blocks) when `kmax` is left to its recommended value. The
#'   recommended maximum is lowered, with a message, when the search (with
#'   its permutation tests or resamples) is estimated to take longer; `Inf`
#'   removes the budget, and an explicit `kmax` is always honored. The
#'   estimate counts the operations of the search and assumes a fixed,
#'   deliberately low speed: a recent computer often needs about half the
#'   estimated time, an old one may need more. The speed of the computer in
#'   use is not measured, so the same call compares the same models on every
#'   computer. The estimate is also the same for both `engine`s, although
#'   the `"R"` engine takes longer.
#' @param engine Implementation of the grid search of least squares fits:
#'   `"compiled"` (default, C++) or `"R"`. Both examine the same placements
#'   with the same rules and give the same fits up to rounding, which can
#'   also decide between placements that fit equally well. The R engine is
#'   a separately written, readable reference to check the compiled search
#'   against, not a faster or more accurate choice: it is roughly 5 to 10
#'   times slower for a single series and 10 to 20 times slower for the
#'   simulated series of permutation tests and empirical quantile intervals.
#'   The package needs its compiled code with either engine. Continuous
#'   joinpoints and the Poisson and logistic models have their own searches,
#'   which this option does not affect.
#' @param aapc_variance Parametric interval of an AAPC whose range spans
#'   several segments. `"first-last"` (default): the AAPC on the log scale is
#'   the difference of the fitted trend at the two ends of the range divided
#'   by its length, so its variance follows from the lines of the first and
#'   the last segment and allows for the estimated joinpoints; the interval
#'   uses t quantiles (Kim et al. 2017, section 3; Muggeo 2010). `"nci"`: the
#'   interval of Clegg et al. (2009) used by the NCI Joinpoint program, which
#'   takes the segment lengths as known and the slopes as uncorrelated and
#'   uses normal quantiles. Its standard error is far too large for the whole
#'   series but can be too small for a shorter range around a joinpoint. The
#'   two agree for a range inside one segment, and empirical quantile
#'   intervals do not depend on this setting. The first-last interval is
#'   approximate: in simulations with the number of joinpoints known, the
#'   95% interval covered the AAPC of the whole series in 91 to 96% of the
#'   samples and that of a short range around a joinpoint in 86 to 97%, least
#'   with weak changes of slope. When weak changes are missed by the
#'   selection, any interval covers less.
#' @param tau_limits Limits of the parametric interval of joinpoint
#'   locations when joinpoints are estimated on the grid. `"between"`: each
#'   limit lies where the residual sum of squares (deviance) crosses the
#'   cutoff, in general between the outermost accepted grid point and its
#'   neighbor; if the whole gap between them is accepted and a joinpoint may
#'   lie in it, the limit is that neighbor. `"nci"`: the outermost accepted
#'   grid points themselves, as the help of the NCI Joinpoint software
#'   describes. When the trend changes between two observations the latter is
#'   too short: in simulations with one such change the 95% interval covered
#'   92 to 99% with `"between"` and 4 to 93% with `"nci"`, least for sharp
#'   changes, where it often consists of a single year. The estimates do not
#'   depend on this choice, nor do empirical intervals and continuous
#'   joinpoints.
#' @param early_stop Early stopping of the permutation and likelihood ratio
#'   tests that saves simulations of significant tests too, not together with
#'   `n_exceed`. `"none"` (default) runs all `n_perm` simulations.
#'   `"curtailed"` stops once the remaining simulations cannot change the
#'   decision, so every test decides as with all simulations.
#'   `"bvalue"` also stops when the B-value of the simulations so far leaves
#'   (-1.645, 1.645) (Fay et al. 2007; Kim 2010), which saves much more. A
#'   test then decides differently from all `n_perm` simulations of the same
#'   seed with a probability of about 0.001 at most, reached when the p value
#'   is at the level of the test. The p value of a stopped test is valid but
#'   less precise than that of all simulations: report it as significant or
#'   not at the level of the test. These are the early stopping options that
#'   the NCI Joinpoint software documents for Hudson's method.
#' @param eq_support How far the resampled residuals of the empirical quantile
#'   method can go beyond the observed ones: the rule of Kim et al. (2017),
#'   `"kim2017"`, or that of Kim et al. (2022), `"kim2022"`, which gives
#'   narrower intervals. The default is `"kim2017"`. See Details.
#' @param cores Number of processes that fit the series given by `by`
#'   (default 1). See the section on parallel computing.
#' @param preset `"nci"` changes the defaults of the other arguments to the
#'   published conventions of the NCI Joinpoint software; every argument given
#'   in the call keeps its value. `"none"` (default) uses the defaults shown
#'   above. See the section on the NCI conventions.
#' @details
#' The empirical quantile method draws residuals from the empirical
#' distribution of the `n` observed ones, interpolated linearly between them
#' and up to an end point on each side. With `Q1` and `Q3` the quartiles of
#' the residuals and `IQR = Q3 - Q1`, `eq_support` sets the end points:
#'
#' * `"kim2017"`: the smallest residual minus and the largest plus
#'   `log(3 + log(n)) IQR`.
#' * `"kim2022"`: `Q1 - 1.5 IQR` and `Q3 + 1.5 IQR`. When the smallest or
#'   largest residual is already at or beyond its end point, that end point is
#'   `(2 / n) IQR` beyond the residual instead, so that an outlying residual
#'   is not extended much further.
#'
#' The further the end points, the wider the intervals. With few observations
#' the intervals can cover the true value less often than 95%. Coverage (%) of
#' the 95% intervals of APCs and AAPCs in simulations with normal errors and
#' constant variance, lowest and highest over all segments, the full and the
#' most recent range, and a small and a large change of slope (0.5 and 2
#' error standard deviations per time point):
#'
#' | Observations | Joinpoints | `"kim2017"` | `"kim2022"` |
#' |---|---|---|---|
#' | 12 | 0 | 97 | 94 |
#' | 12 | 1 | 94 to 96 | 90 to 93 |
#' | 12 | 2 | 90 to 95 | 84 to 90 |
#' | 20 | 0 | 97 | 95 |
#' | 20 | 1 | 97 to 98 | 94 to 95 |
#' | 20 | 2 | 94 to 99 | 89 to 97 |
#' | 40 | 0 | 97 | 95 |
#' | 40 | 1 | 96 to 97 | 94 to 95 |
#' | 40 | 2 | 96 to 97 | 92 to 94 |
#'
#' The correct number of joinpoints was fitted, with 4000 series per setting
#' (standard error 0.3 to 0.6 points). When the number is selected from the
#' data and the changes are small, coverage can be much lower with either rule.
#' The coverage of `"kim2022"` in these simulations is lower than that
#' reported by Kim et al. (2022).
#'
#' The draws are centered at the mean of the distribution they come from. The
#' papers do not describe this step. It changes nothing in the slopes,
#' percent changes and joinpoints of a fit with constant variance, where an
#' offset common to all residuals only moves the intercept (and the band of
#' the fitted curve). With weights or correlated errors the
#' standardized residuals need not average zero, and without centering the
#' resampled trends would be shifted.
#' @section Conventions of the NCI Joinpoint software:
#' `jp_control(preset = "nci")` sets what the help pages of the software and
#' the articles they refer to describe. These differ from the defaults of the
#' package:
#'
#' * `aapc_variance = "nci"`: the AAPC interval of Clegg et al. (2009), also
#'   used by [jp_compare()] ([help
#'   page](https://surveillance.cancer.gov/help/joinpoint/setting-parameters/method-and-parameters-tab/apc-aapc-tau-confidence-intervals/average-annual-percent-change-aapc)).
#' * `tau_limits = "nci"`: a joinpoint interval holds the accepted grid points
#'   ([help
#'   page](https://surveillance.cancer.gov/help/joinpoint/setting-parameters/method-and-parameters-tab/apc-aapc-tau-confidence-intervals/parametric-confidence-intervals-for-tau)).
#' * `eq_support = "kim2022"`: the modification of the empirical quantile
#'   method in Kim et al. (2022) ([help
#'   page](https://surveillance.cancer.gov/help/joinpoint/setting-parameters/method-and-parameters-tab/apc-aapc-tau-confidence-intervals/empirical-quantile)).
#' * In [joinpoint()], `cr_covariance = "nci"` when that argument is not given
#'   ([help
#'   page](https://surveillance.cancer.gov/help/joinpoint/setting-parameters/advanced-analysis-tools-tab/jump-model-comparability-ratio)).
#' * In [jp_cluster()], `standardize = "compressed"` when that argument is not
#'   given ([help
#'   page](https://surveillance.cancer.gov/help/joinpoint/setting-parameters/advanced-analysis-tools-tab/clustering/multi-group-clustering-steps)).
#'
#' The placement rules, significance levels, numbers of permutations and
#' resamples and the seeds are set to the published values too, which are also
#' the defaults here. The weighted BIC, empirical quantile intervals and the
#' recommended `kmax` are the defaults of [joinpoint()] and of the software
#' since its version 5.0. `print()` shows the settings of the preset and those
#' changed in the call, and [jp_export()] and [jp_report()] record them.
#'
#' The preset does not change what is chosen in the call of [joinpoint()]:
#' `autocorrelation = "estimate"` is the estimate of this package, and
#' `"nci"` the one that comes closest to the help of the software.
#'
#' The preset follows published conventions only. The results are those of
#' this package, not of the NCI software, and can still differ: random
#' numbers and rounding differ, and not every detail of the software is
#' published. In particular:
#'
#' * For parametric joinpoint intervals the preset uses equation 6 of Lerman
#'   (1980), which the help of the software cites (`tau_interval =
#'   "lerman"`). The formula printed in that help differs and is available as
#'   `"literal"`. Joinpoint limits can differ by one observation from those
#'   of the software.
#' * `time_budget` can lower a recommended `kmax`, with a message; `Inf`
#'   prevents it.
#' @section Parallel computing:
#' With `cores` above 1, [joinpoint()] fits several series at the same time,
#' [jp_cluster()] analyzes several cohorts at the same time, and
#' [jp_compare()] several pairs. One series, cohort or pair is not divided, so
#' more processes than there are of them are not used. The package never uses
#' more than one process unless asked to; `parallel::detectCores()` gives the
#' number of cores of the computer, and each process needs memory of its own.
#'
#' The results do not depend on `cores`, with either `seed_mode`. When a
#' seed that is used is `NULL`, the simulations of a series continue the
#' random numbers of the series before it, so one process is used, with a
#' message. Messages and warnings of all series are given in the usual order
#' once all are fitted. `time_budget` applies to each series and to the time
#' it takes in one process: more `cores` shorten the wait but never change the
#' models that are compared.
#'
#' The processes are forked from the current one where that is safe. On
#' Windows and in graphical front ends such as RStudio new R processes are
#' started instead, which takes about a second and needs the package to be
#' installed. The processes end with the call, also when it is interrupted.
#' In a process that was itself forked by the parallel package (for example
#' inside `parallel::mclapply()`) the series are fitted in that process.
#' @return A list of class `jp_control`.
#' @references Besag J, Clifford P (1991). Sequential Monte Carlo p-values.
#'   Biometrika 78:301-304.
#'
#'   Clegg LX, Hankey BF, Tiwari R, Feuer EJ, Edwards BK (2009). Estimating
#'   average annual percent change in trend analysis. Statistics in Medicine
#'   28:3670-3682.
#'
#'   Fay MP, Kim HJ, Hachey M (2007). On using truncated sequential
#'   probability ratio test boundaries for Monte Carlo implementation of
#'   hypothesis tests. Journal of Computational and Graphical Statistics
#'   16:946-967. \doi{10.1198/106186007X257025}
#'
#'   Kim HJ (2010). Bounding the resampling risk for sequential Monte Carlo
#'   implementation of hypothesis tests. Journal of Statistical Planning and
#'   Inference 140:1834-1843. \doi{10.1016/j.jspi.2010.01.003}
#'
#'   Kim HJ, Luo J, Chen HS, et al. (2017). Improved confidence interval for
#'   average annual percent change in trend analysis. Statistics in Medicine
#'   36:3059-3074. \doi{10.1002/sim.7344}
#'
#'   Kim HJ, Chen HS, Byrne J, Wheeler B, Feuer EJ (2022). Twenty years since
#'   Joinpoint 1.0: two major enhancements, their justification, and impact.
#'   Statistics in Medicine 41:3102-3130.
#'
#'   Muggeo VMR (2010). Comment on 'Estimating average annual per cent change
#'   in trend analysis' by Clegg et al. Statistics in Medicine 29:1958-1960.
#'   \doi{10.1002/sim.3850}
#' @export
#' @examples
#' jp_control(n_grid = 1, aapc_last = c(5, 10))
#' # Published conventions of the NCI Joinpoint software, but 999 permutations
#' nci <- jp_control(preset = "nci", n_perm = 999)
#' nci[c("aapc_variance", "tau_limits", "eq_support", "n_perm")]
#' # Two processes for data with many series
#' jp_control(cores = 2)$cores
jp_control <- function(min_obs_end = 2, min_obs_between = 2, n_grid = 0,
                       alpha = 0.05, n_perm = 4499, n_exceed = NULL,
                       perm_seed = 7160,
                       n_resample = 5001, eq_seed = 10000,
                       eq_final_only = TRUE,
                       seed_mode = c("constant", "vary"),
                       alpha_apc = 0.05, alpha_aapc = 0.05,
                       alpha_joinpoint = 0.05, alpha_jump = 0.05,
                       aapc_full = TRUE, aapc_last = NULL,
                       aapc_ranges = NULL, madwd = NULL,
                       dds_cutoffs = c(10, 200),
                       infeasible = c("reduce", "recommended", "skip"),
                       tau_interval = c("lerman", "literal"),
                       time_budget = 60, engine = c("compiled", "R"),
                       aapc_variance = c("first-last", "nci"),
                       tau_limits = c("between", "nci"),
                       early_stop = c("none", "curtailed", "bvalue"),
                       eq_support = c("kim2017", "kim2022"),
                       cores = 1, preset = c("none", "nci")) {
  given <- names(match.call())[-1L]
  preset <- match.arg(preset)
  for (nm in setdiff(names(jp_presets[[preset]]), given)) {
    assign(nm, jp_presets[[preset]][[nm]])
  }
  seed_mode <- match.arg(seed_mode)
  engine <- match.arg(engine)
  early_stop <- match.arg(early_stop)
  infeasible <- match.arg(infeasible)
  tau_interval <- match.arg(tau_interval)
  aapc_variance <- match.arg(aapc_variance)
  tau_limits <- match.arg(tau_limits)
  eq_support <- match.arg(eq_support)
  whole <- function(v, lo, hi) {
    length(v) == 1L && is.finite(v) && v == round(v) && v >= lo && v <= hi
  }
  prob <- function(v) length(v) == 1L && is.finite(v) && v > 0 && v < 1
  seed <- function(v) is.null(v) || whole(v, -.Machine$integer.max, .Machine$integer.max)
  flag <- function(v) isTRUE(v) || isFALSE(v)
  ok <- c(
    min_obs_end = whole(min_obs_end, 1, 9),
    min_obs_between = whole(min_obs_between, 0, 9),
    n_grid = whole(n_grid, 0, 9),
    n_perm = whole(n_perm, 1, Inf), n_resample = whole(n_resample, 10, Inf),
    n_exceed = is.null(n_exceed) || whole(n_exceed, 1, Inf),
    perm_seed = seed(perm_seed), eq_seed = seed(eq_seed),
    eq_final_only = flag(eq_final_only), aapc_full = flag(aapc_full),
    alpha = prob(alpha), alpha_apc = prob(alpha_apc),
    alpha_aapc = prob(alpha_aapc), alpha_joinpoint = prob(alpha_joinpoint),
    alpha_jump = prob(alpha_jump),
    aapc_last = length(aapc_last) <= 2 &&
      all(vapply(aapc_last, whole, logical(1), lo = 2, hi = Inf)),
    aapc_ranges = length(aapc_ranges) <= 7 &&
      all(vapply(aapc_ranges, function(r) {
        length(r) == 2L && all(is.finite(r)) && r[1L] < r[2L]
      }, logical(1))),
    madwd = is.null(madwd) ||
      (length(madwd) == 1L && is.finite(madwd) && madwd >= 0),
    dds_cutoffs = length(dds_cutoffs) == 2L && all(is.finite(dds_cutoffs)) &&
      dds_cutoffs[1L] > 0 && dds_cutoffs[1L] < dds_cutoffs[2L],
    time_budget = is.numeric(time_budget) && length(time_budget) == 1L &&
      !is.na(time_budget) && time_budget > 0,
    cores = whole(cores, 1, Inf)
  )
  if (!all(ok)) {
    stop("Invalid control settings: ", paste(names(ok)[!ok], collapse = ", "),
         ".", call. = FALSE)
  }
  if (early_stop != "none" && !is.null(n_exceed)) {
    stop("Use either `n_exceed` or `early_stop`, not both.", call. = FALSE)
  }
  structure(as.list(environment())[c(
    "min_obs_end", "min_obs_between", "n_grid", "alpha", "n_perm",
    "n_exceed", "perm_seed", "n_resample", "eq_seed", "eq_final_only", "seed_mode",
    "alpha_apc", "alpha_aapc", "alpha_joinpoint", "alpha_jump", "aapc_full",
    "aapc_last", "aapc_ranges", "madwd", "dds_cutoffs", "infeasible",
    "tau_interval", "time_budget", "engine", "aapc_variance",
    "tau_limits", "early_stop", "eq_support", "cores", "preset"
  )], class = "jp_control")
}

#' Fit joinpoint regression models
#'
#' Fits joinpoint (segmented line) regression models to one or more trend
#' series (Kim et al. 2000). For each cohort (combination of `by` values)
#' the best fitting model with `kmin` to `kmax` joinpoints is found by an
#' exhaustive grid search, the number of joinpoints is selected with the
#' chosen criterion, and the annual percent change (APC), average annual
#' percent change (AAPC) and joinpoint locations are estimated with
#' confidence intervals.
#'
#' @param data A data frame, or yearly estimates from [jp_survey()], which
#'   bring `x`, `y`, `by`, `se` and `vcov` with them.
#' @param x Independent variable (column name, bare or quoted), usually the
#'   calendar year. Values must be unique within each cohort.
#' @param y Dependent variable (a rate, proportion, count or other value).
#'   May be omitted when `count` and `population` are given.
#' @param by Optional character vector of by-variables defining cohorts.
#' @param se Optional column of standard errors of `y` (on the original
#'   scale). As in weighted least squares, they give the relative variances
#'   of the observations (the weights); the residual variance scale is
#'   estimated from the data.
#' @param count,population Optional columns of counts and populations (or
#'   numerators and denominators) used to calculate crude rates, proportions
#'   or percents and their standard errors.
#' @param type Type of dependent variable: `"rate"` (a provided crude or age
#'   adjusted rate), `"crude_rate"`, `"proportion"`, `"percent"`, `"count"`
#'   or `"other"`.
#' @param rate_per Rate multiplier for calculated crude rates.
#' @param family `"gaussian"` (default) fits by (weighted or generalized)
#'   least squares. `"poisson"` fits a Poisson regression of `count` with
#'   log link and `population` as exposure, and `"binomial"` a logistic
#'   regression of `count` events out of `population` trials, both by
#'   maximum likelihood (Czajkowski et al. 2008); for these the segment
#'   changes are percent changes in the rate or in the odds.
#' @param log Fit the log-linear model `ln(y) = xb` (`TRUE`, default) or the
#'   linear model `y = xb` (`FALSE`).
#' @param variance Heteroscedastic errors option: `"constant"`, `"se"`
#'   (standard errors provided or calculated) or `"poisson"`. Defaults to
#'   `"se"` when standard errors are available and `"constant"` otherwise.
#' @param autocorrelation First order autocorrelation of the errors: a number
#'   in (-1, 1), `"estimate"` or `"nci"`. Errors at `x_i` and `x_j` have the
#'   correlation `rho^(|x_i - x_j| / d)`, with `d` the usual spacing (the
#'   median interval between neighboring observations of the cohort, excluded
#'   ones included, or the lower of the two middle intervals when their number
#'   is even), so `rho` is the correlation of errors `d` apart and
#'   unevenly spaced observations are handled by the elapsed time. A negative
#'   value needs observations at whole multiples of `d`. See the section on
#'   autocorrelated errors.
#' @param vcov Optional variance-covariance matrix of the responses, with one
#'   row and column per row of `data`. Every cohort uses its own rows and
#'   columns; the covariance between cohorts is not used. Like `se`, it
#'   gives the relative covariance of the errors; the residual variance
#'   scale is estimated from the data. It cannot be combined with
#'   `autocorrelation`.
#' @param kmin,kmax Minimum and maximum number of joinpoints. `kmax = NULL`
#'   uses the recommended maximum for the number of observations.
#' @param method Model selection method: `"wbic"` (weighted BIC, default),
#'   `"bic"`, `"bic3"`, `"mbic"` (modified BIC), `"dds"` (data dependent
#'   selection), `"permutation"` or `"wbic_alt"` for least squares fits;
#'   `"wbic"`, `"wbic_alt"`, `"bic"`, `"bic3"` or `"lrt"` (sequential Monte
#'   Carlo likelihood ratio test) for Poisson and binomial fits. The weighted
#'   BIC lies between BIC and BIC3, with the largest local partial R squared
#'   of the joinpoints as the weight of BIC3. `"wbic_alt"` uses the smallest
#'   instead (Kim et al. 2023, remark 4.3). It is less conservative and meant
#'   only for comparison. The NCI Joinpoint program also offers a less
#'   conservative "weighted BIC alternative", but its formula is not
#'   published, so results need not agree. The National Center for Health
#'   Statistics reports that NCI does not generally recommend that method and
#'   that it performs worst of the data-driven BIC methods (Irimata et al.
#'   2022). An unnecessary joinpoint
#'   has a small partial R squared, which lowers the weight and so the penalty
#'   of the larger model: with clear changes `"wbic_alt"` often selects too
#'   many joinpoints, more often than BIC. The modified BIC follows
#'   the NCI Joinpoint definition, which depends on the units of `y` and `x`.
#'   Two uses of the criteria go beyond the settings in which they were derived
#'   and validated: the weighted BIC of Poisson and binomial fits computes its
#'   weights from the working response and weights of the final iteratively
#'   reweighted least squares step, and with covariates or jumps the modified
#'   BIC keeps the dimension terms of the model without them. Results of these
#'   combinations should be checked against another criterion.
#' @param ci_method Confidence interval method for APCs, AAPCs and joinpoint
#'   locations: `"empirical"` (empirical quantile, the default for least
#'   squares fits with grid joinpoints) or `"parametric"` (the only method for
#'   Poisson and binomial fits and for continuous joinpoints). Parametric
#'   standard errors of segment trends come from separate regressions of the
#'   segments, which allows for estimated joinpoints in large samples. For
#'   Poisson and binomial fits these are Wald intervals with normal quantiles,
#'   or t quantiles when the dispersion is estimated (`overdispersion`): their
#'   covariance is the inverse information of all parameters, joinpoints
#'   included, and also holds for the AAPC, whose weights depend on the
#'   joinpoints; the interval of a joinpoint is based on the profile deviance.
#'   A segment with fewer than two observations beside its joinpoints gets no
#'   interval. Parametric intervals rest on large samples: in simulations 95%
#'   intervals covered about 90% when a slope change was small for the
#'   precision of the data, and up to 99% when a very large change fell
#'   exactly on an observed `x`, where the joinpoint is always found. A large
#'   change between two observations needs candidates there (`n_grid` in
#'   [jp_control()]); otherwise the intervals can miss it. A message says
#'   so when a selected joinpoint lies near a long gap. The interval
#'   of an AAPC over several segments allows for the estimated joinpoints in
#'   every fit (see `aapc_variance` in [jp_control()]). Empirical
#'   quantile intervals re-estimate the joinpoints in every resample; see
#'   `eq_support` in [jp_control()] for the resampled residuals. All
#'   intervals condition on the selected number of joinpoints;
#'   [jp_selection_uncertainty()] shows how much depends on it.
#' @param covariates Optional one-sided formula of covariates adjusted for in
#'   every segment, for example `~ factor(month)` for seasonality. The
#'   covariates are centered, so the fitted trend refers to their average.
#'   Their names must differ from those of the model's own coefficients:
#'   `intercept`, `slope`, `jump` and `delta1`, `delta2`, and so on.
#' @param continuous Estimate joinpoints anywhere between observations
#'   (Hudson 1966) instead of only at the grid points: every placement of
#'   joinpoints at observations or inside the gaps between them is examined,
#'   so the least squares solution is exact. Placements are those allowed by
#'   the placement rules and their limits, in which an observation on a
#'   joinpoint counts toward one of its two segments. The limits of the
#'   parametric joinpoint intervals are located inside the gaps, whatever
#'   the `tau_limits` of [jp_control()]. Available
#'   for least squares fits with parametric intervals and selection by a
#'   criterion; `n_grid` is not used.
#' @param overdispersion For Poisson and binomial fits, estimate a
#'   dispersion parameter (quasi-likelihood) instead of fixing it at 1
#'   (maximum likelihood): the Pearson statistic of the largest model divided
#'   by the number of observations less its coefficients and joinpoints, and
#'   at least 1. It scales the Wald covariances and the deviances in the
#'   criteria and is reported by [model_selection()]. Since it is estimated,
#'   all tests and intervals of every model, with or without joinpoints, then
#'   use its degrees of freedom, that same number of observations less
#'   parameters: t quantiles, and an F quantile for the profile deviance
#'   intervals of the joinpoints. With the dispersion fixed at 1 they use
#'   normal and chi-square quantiles. For counts without overdispersion these
#'   intervals are wider than needed.
#' @param exclude Values of `x` to exclude from model fitting. Excluded
#'   points are kept in the data and graphs; their responses are not checked
#'   or transformed, so an excluded zero does not prevent a log-linear fit.
#' @param shift Constant added to `x` before fitting.
#' @param jump For coding changes: the last value of `x` under the old
#'   coding. Fits the jump model, or the comparability ratio model when
#'   `comparability_ratio` is given.
#' @param comparability_ratio,cr_variance Comparability ratio (new coding
#'   over old coding) and its variance for the comparability ratio model.
#'   Every observation before the change is multiplied by the ratio.
#'   [jump_estimates()] tests the ratio against 1.
#' @param cr_covariance How the uncertainty of the comparability ratio
#'   enters the error covariance. `"shared"` (default): the one estimated
#'   ratio multiplies every old coding observation, so by the delta method
#'   it adds the known variance `v = cr_variance / comparability_ratio^2` to
#'   the covariance of every pair of them on the log scale. The error
#'   covariance is `s R + v u u'`, with `R` the relative covariance of the
#'   observations (constant variance, `se`, autocorrelation or `vcov`), `u`
#'   the indicator of the old coding observations and `s` estimated so that
#'   the largest model, with its best joinpoints under this covariance, has a
#'   weighted residual sum of squares equal to its residual degrees of freedom, `n - 2 (kmax + 1)` less the covariates.
#'   The known term is not rescaled. Standard errors use the `s` estimated in
#'   the same way from the model they belong to, so a very small `cr_variance`
#'   gives the results of `cr_variance = 0`. An exact fit (no residual
#'   variance) makes it degenerate and is refused. `"nci"`: as documented for
#'   the [NCI Joinpoint
#'   program](https://surveillance.cancer.gov/help/joinpoint/setting-parameters/advanced-analysis-tools-tab/jump-model-comparability-ratio),
#'   the standard error of each adjusted old coding rate comes from the delta
#'   method, here with the variance `CR^2 Var(r) + r^2 cr_variance`,
#'   independently for each observation, and `cr_variance` is not used with
#'   constant variance. It cannot be combined with `vcov`. It is the default
#'   with `jp_control(preset = "nci")`.
#' @param known_variance For estimates whose standard errors (`se`) or
#'   covariance (`vcov`) contain all of their variation around the trend,
#'   such as survey estimates: take them as they are (`TRUE`) instead of
#'   as relative values multiplied by an estimated residual variance
#'   (`FALSE`, default). The weighted residual sum of squares then takes the
#'   place of `n log(SSE / n)` in the criteria, and parametric intervals use
#'   normal quantiles, or t quantiles with `variance_df`. This finds the
#'   number of joinpoints more often and gives shorter intervals in short
#'   series, but it is wrong when the true values also move around the trend
#'   from year to year: the intervals are then too short and joinpoints are
#'   found where there are none. A warning is given when the largest model
#'   leaves more variation than the standard errors allow. Needs
#'   parametric intervals and the methods `"wbic"`, `"bic"` or `"bic3"`.
#' @param variance_df Degrees of freedom of the known variances, for a survey
#'   the sampling units less the strata (`survey::degf()`).
#' @param interval Interval label of `x` used in output, e.g. `"Annual"` or
#'   `"Monthly"`.
#' @param control Settings from [jp_control()].
#' @return An object of class `joinpoint`.
#' @section Autocorrelated errors:
#' `autocorrelation = "estimate"` estimates the correlation by restricted
#' maximum likelihood (Cheang and Reinsel 2000), which allows for the
#' estimated coefficients and joinpoints: residuals are less correlated than
#' the errors, because the model follows part of them. It is estimated first
#' given the largest model fitted under independence, then given the model
#' that the weighted BIC selects under the first value, whatever `method`. A
#' negative estimate is replaced by zero. The shared variance of a supplied
#' comparability ratio is part of the likelihood, so that the common shift of
#' the old coding observations is not taken for autocorrelation; `"nci"`
#' ignores it.
#'
#' `autocorrelation = "nci"` is the lag one autocorrelation of the residuals
#' of the largest model fitted under independence, not corrected for the
#' fitted parameters and not truncated at zero. The [NCI Joinpoint
#' program](https://surveillance.cancer.gov/help/joinpoint/tech-help/frequently-asked-questions/estimating-the-autocorrelation-parameter)
#' also estimates the parameter from the model with the maximum number of
#' joinpoints; its help refers to section 2.3 of Kim et al. (2000). Lags count observations, excluded ones
#' included, so they are assumed equally spaced. With excluded observations it
#' is the maximum likelihood value of an AR(1) process observed at the
#' included positions (when every gap between them is even the sign is not
#' identified, and the nonnegative value is used). It is strongly biased
#' downwards when the largest model has many joinpoints for the length of the
#' series: with independent errors it averaged -0.3 to -0.4 in simulated
#' series of 12 to 40 observations with the recommended `kmax`, which makes
#' the intervals too narrow and finds too many joinpoints.
#'
#' Intervals take the estimate as known and stay too narrow when the errors are
#' autocorrelated, most of all strongly. In the same simulations the 95%
#' parametric interval of the first APC, with the right number of joinpoints,
#' contained the true value in 95% or more of the series with independent
#' errors, in 90 to 95% at a correlation of 0.3, and in only 82 to 90% at 0.6,
#' against 68 to 85% when that correlation was ignored and 65 to 78% with
#' `"nci"`. Allowing for autocorrelation also costs power: a weak change of
#' slope that was missed in 15% of simulated series of 40 independent
#' observations was missed in 21% with `"estimate"`.
#'
#' The estimate also depends on `kmax`, because slow autocorrelated swings and
#' changes of trend look alike: a warning is given when it exceeds 0.9, and a
#' message with fewer than 24 observations, where any estimate is poor (Turner
#' et al. 2021). Fitting a few fixed values, for example 0, 0.3 and 0.6, shows
#' how far the conclusions depend on it.
#' @references
#' Kim HJ, Fay MP, Feuer EJ, Midthune DN (2000). Permutation tests for
#' joinpoint regression with applications to cancer rates. Statistics in
#' Medicine 19:335-351.
#'
#' Clegg LX, Hankey BF, Tiwari R, Feuer EJ, Edwards BK (2009). Estimating
#' average annual percent change in trend analysis. Statistics in Medicine
#' 28:3670-3682.
#'
#' Kim HJ, Luo J, Chen HS, et al. (2017). Improved confidence interval for
#' average annual percent change in trend analysis. Statistics in Medicine
#' 36:3059-3074.
#'
#' Kim HJ, Chen HS, Byrne J, Wheeler B, Feuer EJ (2022). Twenty years since
#' Joinpoint 1.0: two major enhancements, their justification, and impact.
#' Statistics in Medicine 41:3102-3130.
#'
#' Kim HJ, Chen HS, Midthune D, et al. (2023). Data-driven choice of a model
#' selection method in joinpoint regression. Journal of Applied Statistics
#' 50:1992-2013. \doi{10.1080/02664763.2022.2063265}
#'
#' Irimata KE, Bastian BA, Clarke TC, Curtin SC, Rui P (2022). Guidance for
#' selecting model options in the National Cancer Institute Joinpoint
#' Regression Software. Vital and Health Statistics 2(194).
#' \doi{10.15620/cdc:118050}
#'
#' Hudson DJ (1966). Fitting segmented curves whose join points have to be
#' estimated. Journal of the American Statistical Association 61:1097-1129.
#'
#' Czajkowski M, Gill R, Rempala G (2008). Model selection in logistic
#' joinpoint regression with applications to analyzing cohort mortality
#' patterns. Statistics in Medicine 27:1508-1526.
#'
#' Cheang WK, Reinsel GC (2000). Bias reduction of autoregressive estimates in
#' time series regression model through restricted maximum likelihood. Journal
#' of the American Statistical Association 95:1173-1184.
#'
#' Turner SL, Forbes AB, Karahalios A, Taljaard M, McKenzie JE (2021).
#' Evaluation of statistical methods used in the analysis of interrupted time
#' series studies: a simulation study. BMC Medical Research Methodology
#' 21:181.
#' @export
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, x = year, y = rate, kmax = 3, ci_method = "parametric")
#' fit
#' apc(fit)
joinpoint <- function(data, x, y = NULL, by = NULL, se = NULL, count = NULL,
                      population = NULL,
                      type = c("rate", "crude_rate", "proportion", "percent",
                               "count", "other"),
                      rate_per = 100000,
                      family = c("gaussian", "poisson", "binomial"),
                      log = TRUE, variance = NULL, autocorrelation = 0,
                      vcov = NULL, kmin = 0, kmax = NULL,
                      method = c("wbic", "bic", "bic3", "mbic", "dds",
                                 "permutation", "lrt", "wbic_alt"),
                      ci_method = NULL, covariates = NULL,
                      continuous = FALSE, overdispersion = FALSE,
                      exclude = NULL, shift = 0, jump = NULL,
                      comparability_ratio = NULL, cr_variance = 0,
                      cr_covariance = c("shared", "nci"),
                      known_variance = FALSE, variance_df = Inf,
                      interval = "Annual", control = jp_control()) {
  cl <- match.call()
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  est <- if (inherits(data, "jp_estimates")) attr(data, "jp")
  xn <- if (missing(x) && !is.null(est)) est$x else {
    jp_col(substitute(x), data, "x")
  }
  yn <- jp_col(substitute(y), data, "y")
  sen <- jp_col(substitute(se), data, "se")
  cn <- jp_col(substitute(count), data, "count")
  pn <- jp_col(substitute(population), data, "population")
  byn <- if (is.null(by)) NULL else jp_col(by, data, "by")
  # Estimates that carry their covariance (see jp_survey()) bring everything
  # that is not given here.
  if (!is.null(est) && is.null(cn) &&
      (is.null(yn) || identical(yn, "estimate"))) {
    jp_check_estimates(data)
    yn <- "estimate"
    if (is.null(sen) && is.null(variance)) sen <- "se"
    if (is.null(vcov) && identical(sen, "se") &&
        (is.null(variance) || identical(variance, "se"))) {
      vcov <- attr(data, "vcov")
    }
    if (is.null(by) && length(est$by)) byn <- est$by
    if (missing(type)) type <- est$type
    if (missing(log)) log <- est$log
    if (isTRUE(log) && !est$log) {
      stop("Log odds are fitted with `log = FALSE`.", call. = FALSE)
    }
    if (missing(variance_df) && isTRUE(known_variance)) {
      variance_df <- est$df %||% Inf
    }
    data <- jp_plain_estimates(data)
  }
  # Cohort keys become columns of every result table, beside the results.
  clash <- intersect(byn, jp_reserved_names)
  if (length(clash)) {
    stop("By-variables cannot be named like columns of the result tables; ",
         "rename ", toString(clash), ".", call. = FALSE)
  }
  type <- match.arg(type)
  family <- match.arg(family)
  method <- match.arg(method)
  # A preset of `control` decides only when the argument is not given.
  if (missing(cr_covariance) && inherits(control, "jp_control") &&
      jp_is_nci(control)) {
    cr_covariance <- "nci"
  }
  cr_covariance <- match.arg(cr_covariance)
  # Zero in any form (0L, a named zero) means independent errors.
  if (is.numeric(autocorrelation) && length(autocorrelation) == 1L &&
      isTRUE(autocorrelation == 0)) {
    autocorrelation <- 0
  }
  glm <- family != "gaussian"
  ci_method <- match.arg(ci_method %||%
                           if (glm || continuous || isTRUE(known_variance)) {
                             "parametric"
                           } else {
                             "empirical"
                           },
                         c("empirical", "parametric"))
  if (is.null(yn) && !is.null(cn) && !is.null(pn) && type == "rate") {
    type <- "crude_rate"
  }
  if (glm) {
    if (is.null(cn) || is.null(pn) || !is.null(yn) || !log ||
        !is.null(vcov) || !identical(autocorrelation, 0) ||
        ci_method != "parametric" || continuous ||
        !(method %in% c("wbic", "wbic_alt", "bic", "bic3", "lrt")) ||
        !is.null(comparability_ratio)) {
      stop("Poisson and binomial fits need `count` and `population` (and ",
           "no `y`), the log or logit scale, independent errors, parametric ",
           "intervals, grid joinpoints, a method among \"wbic\", ",
           "\"wbic_alt\", \"bic\", \"bic3\" and \"lrt\", and no ",
           "comparability ratio.", call. = FALSE)
    }
    if (method == "lrt" && overdispersion) {
      stop("The likelihood ratio test simulates Poisson or binomial counts ",
           "and cannot allow for overdispersion; use a criterion.",
           call. = FALSE)
    }
    type <- if (family == "poisson") "crude_rate" else if (type == "percent") {
      "percent"
    } else {
      "proportion"
    }
    variance <- "glm"
  } else if (method == "lrt") {
    stop("`method = \"lrt\"` is for Poisson and binomial fits; use ",
         "\"permutation\" for least squares fits.", call. = FALSE)
  }
  if (continuous && (ci_method != "parametric" || method == "permutation")) {
    stop("Continuous joinpoints are available with parametric intervals and ",
         "selection by a criterion.", call. = FALSE)
  }
  if (is.null(variance)) {
    variance <- if (!is.null(sen) ||
                    (type %in% c("crude_rate", "proportion", "percent") &&
                     is.null(yn) && !is.null(cn))) "se" else "constant"
  }
  variance <- match.arg(variance, if (glm) "glm" else
                          c("constant", "se", "poisson"))
  if (!(identical(autocorrelation, "estimate") ||
        identical(autocorrelation, "nci") ||
        (is.numeric(autocorrelation) && length(autocorrelation) == 1L &&
         isTRUE(abs(autocorrelation) < 1)))) {
    stop("`autocorrelation` must be \"estimate\", \"nci\" or a number in ",
         "(-1, 1).",
         call. = FALSE)
  }
  ar <- is.character(autocorrelation) || autocorrelation != 0
  if (!is.null(vcov) && ar) {
    stop("`vcov` already gives the correlation of the errors; leave ",
         "`autocorrelation` at 0.", call. = FALSE)
  }
  if (!is.null(vcov) && (!is.matrix(vcov) || any(dim(vcov) != nrow(data)))) {
    stop("`vcov` must be a square matrix with one row and column per row ",
         "of `data`.", call. = FALSE)
  }
  if (ar && variance == "poisson") {
    stop("Autocorrelated errors are available with constant variance or ",
         "standard errors only.", call. = FALSE)
  }
  if (!is.null(jump) &&
      !(is.numeric(jump) && length(jump) == 1L && is.finite(jump))) {
    stop("`jump` must be a single number, the last x of the old coding.",
         call. = FALSE)
  }
  if (!is.null(jump) && !log) {
    stop("Jump and comparability ratio models require `log = TRUE`.",
         call. = FALSE)
  }
  if (!is.null(comparability_ratio)) {
    if (is.null(jump)) {
      stop("A comparability ratio needs `jump`, the last x of the old coding.",
           call. = FALSE)
    }
    in_range <- function(v, lo, hi) {
      is.numeric(v) && length(v) == 1L && !is.na(v) && v >= lo && v <= hi
    }
    if (!in_range(comparability_ratio, 0.01, 100) ||
        !in_range(cr_variance, 0, 100)) {
      stop("`comparability_ratio` must lie in [0.01, 100] and `cr_variance` ",
           "in [0, 100].", call. = FALSE)
    }
    if (!is.null(vcov) && cr_covariance == "nci") {
      stop("`vcov` can be combined with a comparability ratio only with ",
           "`cr_covariance = \"shared\"`.", call. = FALSE)
    }
  }
  if (!inherits(control, "jp_control")) {
    stop("`control` must be created by jp_control().", call. = FALSE)
  }
  control$eq_support <- jp_eq_support(control)
  flag <- function(v) isTRUE(v) || isFALSE(v)
  if (!flag(log) || !flag(continuous) || !flag(overdispersion)) {
    stop("`log`, `continuous` and `overdispersion` must be TRUE or FALSE.",
         call. = FALSE)
  }
  if (!flag(known_variance) || !(is.numeric(variance_df) &&
                                 length(variance_df) == 1L &&
                                 isTRUE(variance_df >= 1))) {
    stop("`known_variance` must be TRUE or FALSE and `variance_df` a number ",
         "of at least 1.", call. = FALSE)
  }
  if (known_variance &&
      (!(variance == "se" || !is.null(vcov)) || ci_method != "parametric" ||
       !(method %in% c("wbic", "bic", "bic3")) ||
       !identical(autocorrelation, 0) || !is.null(comparability_ratio))) {
    stop("Known variances need standard errors (`se`) or `vcov`, parametric ",
         "intervals, a method among \"wbic\", \"bic\" and \"bic3\", and no ",
         "autocorrelation or comparability ratio.", call. = FALSE)
  }
  nonneg <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v == round(v) && v >= 0
  }
  if (!nonneg(kmin) || !(is.null(kmax) || nonneg(kmax))) {
    stop("`kmin` and `kmax` must be nonnegative whole numbers.", call. = FALSE)
  }
  if (!is.null(kmax) && kmin > kmax) {
    stop("`kmin` must not exceed `kmax`.", call. = FALSE)
  }
  if (!(length(rate_per) == 1L && is.finite(rate_per) && rate_per > 0) ||
      !(length(shift) == 1L && is.finite(shift))) {
    stop("`rate_per` must be positive and `shift` finite.", call. = FALSE)
  }
  if (method %in% c("wbic", "wbic_alt") && control$min_obs_end == 1 &&
      control$min_obs_between == 0 && control$n_grid == 0) {
    stop("WBIC cannot be used with the grid settings (1, 0, 0).",
         call. = FALSE)
  }
  if (method == "permutation" && control$n_perm < 4499) {
    message("Fewer than 4499 permutations give less consistent p values.")
  }

  if (!is.null(byn) && anyNA(data[byn])) {
    warning(sum(!stats::complete.cases(data[byn])), " rows with missing ",
            "by-variable values are left out.", call. = FALSE)
  }
  groups <- if (is.null(byn)) {
    list(seq_len(nrow(data)))
  } else {
    unname(jp_split_keys(data[byn]))
  }
  keys <- if (is.null(byn)) {
    data.frame(cohort = "All")[, 0, drop = FALSE]
  } else {
    do.call(rbind, lapply(groups, function(i) data[i[1L], byn, drop = FALSE]))
  }
  rownames(keys) <- NULL

  settings <- list(
    x = xn, y = yn, se = sen, count = cn, population = pn, type = type,
    rate_per = rate_per, family = family, log = log, variance = variance,
    covariates = covariates, continuous = continuous,
    overdispersion = overdispersion,
    autocorrelation = autocorrelation, vcov = vcov, kmin = kmin,
    kmax = kmax, method = method, ci_method = ci_method, exclude = exclude,
    shift = shift, jump = jump, comparability_ratio = comparability_ratio,
    cr_covariance = cr_covariance,
    cr_variance = cr_variance, known_variance = known_variance,
    variance_df = variance_df, interval = interval, control = control
  )
  get <- function(nm, i) if (is.null(nm)) NULL else data[[nm]][i]
  prepare <- function(g) {
    i <- groups[[g]]
    d <- jp_prepare(
      x = get(xn, i), r = get(yn, i), se = get(sen, i),
      count = get(cn, i), population = get(pn, i), type = type,
      variance = variance, log = log, rate_per = rate_per,
      exclude = exclude, shift = shift
    )
    spec <- settings
    spec$label <- jp_cohort_label(list(by = byn, cohorts = keys), g)
    if (!is.null(covariates)) {
      mf <- stats::model.frame(covariates, data[i, , drop = FALSE],
                               na.action = stats::na.pass)
      Z0 <- stats::model.matrix(stats::terms(mf), mf)
      Z <- Z0[d$row, colnames(Z0) != "(Intercept)", drop = FALSE]
      # Excluded rows are only shown, so their covariates may be missing
      # (their predictions are then missing).
      if (anyNA(Z[d$included, , drop = FALSE])) {
        stop("Missing covariate values.", call. = FALSE)
      }
      # Coefficients are looked up by name, so covariates must not take
      # the names of the model's own coefficients.
      clash <- colnames(Z) %in% c("intercept", "slope", "jump") |
        grepl("^delta[0-9]+$", colnames(Z))
      if (any(clash)) {
        stop("Covariates cannot be named intercept, slope, jump or delta1, ",
             "delta2, ..., the names of the model's own coefficients; ",
             "rename ", toString(colnames(Z)[clash]), ".", call. = FALSE)
      }
      ctr <- colMeans(Z[d$included, , drop = FALSE])
      spec$covariates <- sweep(Z, 2L, ctr)
      # Everything needed to rebuild the design for new data: the terms
      # with their data dependent transformations, factor levels,
      # contrasts and centering. It stays in this process, because the
      # terms carry the environment of the formula.
      infos[[g]] <<- list(
        terms = stats::terms(mf), xlev = stats::.getXlevels(stats::terms(mf), mf),
        contrasts = attr(Z0, "contrasts"), center = ctr
      )
    }
    if (!is.null(vcov)) spec$vcov <- vcov[i[d$row], i[d$row], drop = FALSE]
    if (!is.null(jump)) {
      spec$jump <- jump + shift
      if (!is.null(comparability_ratio)) {
        d <- jp_apply_cr(d, spec$jump, comparability_ratio,
                         if (cr_covariance == "nci") cr_variance else 0,
                         variance, log)
      }
    }
    list(d = d, spec = spec, index = g)
  }
  # Without a seed the simulations use the current random number stream.
  random <- (method %in% c("permutation", "lrt") &&
               is.null(control$perm_seed)) ||
    (ci_method == "empirical" && is.null(control$eq_seed))
  infos <- vector("list", length(groups))
  fit_one <- jp_parallel(seq_along(groups), prepare, jp_fit_task,
                         control$cores, random)
  # A cohort whose data cannot be analyzed is skipped with a warning; the call fails only when no cohort can be fitted.
  errs <- rep(NA_character_, length(groups))
  fits <- lapply(seq_along(groups), function(g) {
    tryCatch({
      f <- fit_one(g)
      if (!is.null(covariates)) f$covariate_info <- infos[[g]]
      f
    }, error = function(e) {
      errs[g] <<- conditionMessage(e)
      NULL
    })
  })
  if (all(!is.na(errs))) stop(unique(errs), call. = FALSE)
  for (g in which(!is.na(errs))) {
    warning("Cohort ", jp_cohort_label(list(by = byn, cohorts = keys), g),
            " skipped: ", errs[g], call. = FALSE)
  }
  skipped <- if (any(!is.na(errs))) {
    cbind(keys[!is.na(errs), , drop = FALSE], reason = errs[!is.na(errs)])
  }
  structure(list(call = cl, fits = fits, cohorts = keys, by = byn,
                 settings = settings, skipped = skipped), class = "joinpoint")
}

# One task of jp_parallel(): fits one prepared cohort.
jp_fit_task <- function(a) jp_fit_cohort(a$d, a$spec, a$index)

# Comparability ratio model: observations before the coding change are
# multiplied by the ratio. The model scale variances of the rates do not
# change (the model is log-linear); the uncertainty of the ratio, shared by
# all old coding observations, is added to their covariance when the cohort
# is fitted.
# Applies the comparability ratio to the old coding rates; `cr_var` is the
# variance added to each of them separately (cr_covariance = "nci").
jp_apply_cr <- function(d, last_old, cr, cr_var, variance, log) {
  pre <- d$x <= last_old
  r_adj <- d$r
  r_adj[pre] <- cr * d$r[pre]
  if (variance != "constant" && cr_var > 0) {
    v_orig <- if (log) d$v * d$r^2 else d$v
    v_adj <- v_orig
    # Delta method for the product of the rate and the ratio.
    v_adj[pre] <- cr^2 * v_orig[pre] + d$r[pre]^2 * cr_var
    d$v <- if (log) v_adj / r_adj^2 else v_adj
  }
  d$y <- if (log) {
    suppressWarnings(ifelse(!is.na(r_adj) & r_adj > 0, base::log(r_adj),
                            NA_real_))
  } else {
    r_adj
  }
  d
}

# Column names of the result tables, which by-variables must not take.
jp_reserved_names <- c(
  "model", "final", "ci_method", "segment", "start", "end", "estimate",
  "lower", "upper", "statistic", "p_value", "significant", "range",
  "within_segment", "se_log", "log_estimate", "joinpoint", "parameter", "se",
  "df", "x", "fit", "joinpoints", "deviance", "dispersion", "sse", "bic",
  "bic3", "mbic", "weight", "wbic", "wbic_alt", "mse", "r_squared",
  "durbin_watson",
  "selected", "statistical", "method", "kmin", "kmax", "rho", "observed",
  "count", "population", "modeled", "included", "zero_count", "apc",
  "test_statistic", "reason", "null", "alternative", "alpha", "reject",
  "simulations", "group1", "group2", "test", "k_null", "k_group1",
  "k_group2", "df1", "df2", "result", "p_unadjusted", "aapc1", "aapc2",
  "difference", "confounded", "horizon", "count_lower", "count_upper",
  "expected", "percent_difference", "outside", "expected_count",
  "Trend", "Period", "Joinpoints", "Model", "Final", "p"
)
