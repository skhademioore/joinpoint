# Resampling that repeats the selection of the number of joinpoints.

#' Trends that allow for the uncertain number of joinpoints
#'
#' All confidence intervals of a fit take the selected number of joinpoints
#' as known. `jp_selection_uncertainty()` shows how much depends on it: it
#' resamples each series, repeats the whole analysis in every resample,
#' including the selection of the number of joinpoints, and reports how often
#' each number and each joinpoint location is chosen. It also gives the AAPCs
#' and the trend of the last segment over all resamples, with an experimental
#' confidence interval. The fit itself and its results do not change.
#'
#' The resamples are the fitted values of the largest model compared (with
#' `kmax` joinpoints) plus resampled residuals of that model, drawn as for the
#' empirical quantile intervals (see `eq_support` in [jp_control()]). The
#' largest model is used because it contains the others: a resample from the
#' selected model would repeat its error when a joinpoint was missed. In every
#' resample all models with `kmin` to `kmax` joinpoints are fitted and one is
#' selected with the method and settings of the fit, including the minimum
#' difference worth detecting (`madwd`). An estimated autocorrelation or
#' covariance is not estimated again.
#'
#' The frequencies describe how stable the selection is. They are not
#' probabilities that a model is true: the largest model follows part of the
#' errors, so resamples have joinpoints more often than new data would.
#'
#' The mean over all resamples is the smoothed estimate of Efron (2014), who
#' describes repeating the selection in every resample.
#'
#' Permutation tests are repeated in every resample with `n_perm`
#' permutations, which takes much longer than selection by a criterion: with
#' long series and a large `kmax`, hours instead of seconds. Use `early_stop`
#' in [jp_control()] or a criterion such as the weighted BIC there.
#' @param object A `joinpoint` object: a least squares fit with grid
#'   joinpoints.
#' @param n_resample Number of resamples of each series.
#' @param ranges Optional list of `c(start, end)` ranges for the AAPC; by
#'   default those of the fit.
#' @param alpha One minus the confidence level of the intervals.
#' @param n_perm Number of permutations of each test in a resample
#'   (`method = "permutation"` only).
#' @param seed Random number seed, used for every series as set by
#'   `seed_mode` in [jp_control()]; `NULL` uses the current random number
#'   stream.
#' @param cores Number of processes that analyze the series. `NULL` (default)
#'   uses the setting of the fit; the results do not depend on it (see the
#'   section on parallel computing of [jp_control()]).
#' @section Coverage of the intervals:
#' The intervals of a fit cover too little after the number of joinpoints has
#' been selected from the same data. In simulated series of 15, 25 and 40
#' observations with no, weak, moderate or clear changes of trend, selection
#' by the weighted BIC and the recommended `kmax` (300 series for each of 21
#' settings), 95% empirical quantile intervals contained the true value in 65
#' to 98% of the series for the AAPC of the whole series, but in only 24 to
#' 97% for the last 5 or 10 observations and in 25 to 97% for the last
#' segment. The cause is a wrong number of joinpoints, not the intervals
#' themselves: with the correct number selected they covered 96% on average,
#' and with too few joinpoints 73% for the whole series and 8% for the last
#' observations and the last segment. The lowest value, 24%, occurred for the
#' last 10 of 40 observations with two weak opposite changes, where a
#' joinpoint was missed in 78% of the series. Parametric intervals behaved
#' alike (21 to 97%).
#'
#' The percentile intervals of this function covered 93 to 99% for the whole
#' series, 89 to 99% for the last observations and 90 to 99% for the last
#' segment. Part of this is bought with width:
#'
#' * With moderate or clear changes they were 1.0 to 1.3 times as wide as the
#'   empirical quantile intervals for the whole series and the last
#'   observations, and 1.0 to 2.4 times for the last segment.
#' * With weak changes they were 1.0 to 1.5 times as wide for the whole series,
#'   1.3 to 4.9 times for the last observations and 1.4 to 11 times for the
#'   last segment.
#' * Without any change they were 1.2 to 1.4, 2.5 to 4.2 and 4.9 to 7.5 times as
#'   wide, although the intervals of the fit already covered 93 to 98%.
#'
#' So for the last years of a series with a weak change, or none, the interval
#' covers because it is very wide: it allows for a late change that the data
#' can neither show nor exclude. It then says that the recent trend is
#' uncertain, not what it is.
#'
#' With the permutation test (15 observations) the pattern was the same: 89 to
#' 98% against 32 to 98%. With `eq_support = "kim2022"`, also set by
#' `jp_control(preset = "nci")`, the percentile intervals covered less, 88 to
#' 96%. The simulations had independent normal errors and never more
#' joinpoints than `kmax`; other situations have not been examined, so the
#' intervals are experimental and may change.
#' @return An object of class `jp_selection_uncertainty`, a list of three data
#'   frames that begin with the cohort keys:
#' * `selection`: the number of `joinpoints`, whether it is the `selected` one
#'   of the fit, and the `percent` of resamples that select it;
#' * `joinpoints`: every location `x` chosen in a resample or in the fit, whether it
#'   is a joinpoint of the fit (`selected`), and the `percent` of resamples
#'   with a joinpoint there;
#' * `trends`: for every AAPC range and for the last segment, the `estimate`
#'   of the fit, the `mean` of the estimates over all resamples and the
#'   percentile interval, `lower` and `upper`. The last segment is
#'   the one that ends with the series, wherever it begins in the resample;
#'   `start` is its first point in the fit. For linear models these are average
#'   changes instead of percent changes.
#' @references
#' Efron B (2014). Estimation and accuracy after model selection. Journal of
#' the American Statistical Association 109:991-1007.
#' \doi{10.1080/01621459.2013.823775}
#'
#' Kim HJ, Chen HS, Byrne J, Wheeler B, Feuer EJ (2022). Twenty years since
#' Joinpoint 1.0: two major enhancements, their justification, and impact.
#' Statistics in Medicine 41:3102-3130. \doi{10.1002/sim.9407}
#' @export
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' jp_selection_uncertainty(fit, n_resample = 100)
jp_selection_uncertainty <- function(object, n_resample = 1000, ranges = NULL,
                                     alpha = 0.05, n_perm = 199, seed = 7160,
                                     cores = NULL) {
  stopifnot(inherits(object, "joinpoint"))
  s <- object$settings
  if (s$family != "gaussian" || s$continuous) {
    stop("The uncertainty of the selection is available for least squares ",
         "fits with grid joinpoints.", call. = FALSE)
  }
  whole <- function(v, min) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v == round(v) &&
      v >= min
  }
  if (!whole(n_resample, 2) || !whole(n_perm, 1)) {
    stop("`n_resample` (at least 2) and `n_perm` must be positive whole ",
         "numbers.", call. = FALSE)
  }
  if (!(is.numeric(alpha) && length(alpha) == 1L &&
        isTRUE(alpha > 0 && alpha < 1))) {
    stop("`alpha` must be a number in (0, 1).", call. = FALSE)
  }
  if (!(is.null(seed) || (whole(seed, -Inf) &&
                          abs(seed) <= .Machine$integer.max))) {
    stop("`seed` must be NULL or a whole number.", call. = FALSE)
  }
  if (!(is.null(cores) || whole(cores, 1))) {
    stop("`cores` must be NULL or a positive whole number.", call. = FALSE)
  }
  ctrl <- s$control
  ctrl$n_perm <- n_perm
  ids <- which(!vapply(object$fits, is.null, logical(1)))
  resample_one <- jp_parallel(ids, function(g) {
    f <- object$fits[[g]]
    list(f = f[c("x", "S", "models", "candidates", "constraints", "extra",
                 "kmin", "kmax", "k_selected")],
         ranges = if (is.null(ranges)) f$ranges else {
           jp_aapc_ranges(f$data$x, f$data$included, FALSE, NULL, ranges)
         },
         method = s$method, log = s$log, ctrl = ctrl, B = n_resample,
         alpha = alpha, seed = jp_cohort_seed(seed, g, ctrl$seed_mode))
  }, jp_reselect_task, cores %||% ctrl$cores, is.null(seed))
  res <- lapply(seq_along(ids), resample_one)
  bind <- function(what) {
    out <- do.call(rbind, lapply(seq_along(ids), function(i) {
      tab <- res[[i]][[what]]
      if (is.null(tab)) {
        return(NULL)
      }
      key <- object$cohorts[rep(ids[i], nrow(tab)), , drop = FALSE]
      rownames(key) <- NULL
      cbind(key, tab)
    }))
    if (!is.null(out)) rownames(out) <- NULL
    out
  }
  structure(list(
    selection = bind("selection"), joinpoints = bind("joinpoints"),
    trends = bind("trends"), n_resample = n_resample, alpha = alpha,
    by = object$by, cohorts = object$cohorts[ids, , drop = FALSE],
    names = jp_stat_names(s$interval, s$log, s$family)
  ), class = "jp_selection_uncertainty")
}

# One task of jp_parallel(): all resamples of one series.
jp_reselect_task <- function(a) {
  f <- a$f
  final <- f$models[[as.character(f$k_selected)]]
  draws <- jp_with_seed(a$seed, jp_reselect(f, a$B, a$method, a$ctrl, a$log))
  draws <- Filter(Negate(is.null), draws)
  B <- length(draws)
  if (!B) stop("No resample could be analyzed.", call. = FALSE)
  if (B < a$B) {
    warning(a$B - B, " resamples could not be analyzed and are left out.",
            call. = FALSE)
  }
  k <- vapply(draws, `[[`, numeric(1), "k")
  ks <- f$kmin:f$kmax
  # A joinpoint at one location is counted once per resample.
  at <- unlist(lapply(draws, `[[`, "tau"))
  x <- sort(unique(c(at, final$tau)))
  ends <- range(final$bounds)
  trend <- function(m, r) {
    if (is.null(r)) {
      return(m$slopes[length(m$slopes)])
    }
    sum(jp_range_weights(c(ends[1L], m$tau, ends[2L]), r[1L], r[2L]) *
          m$slopes)
  }
  last <- c(final$bounds[length(final$bounds) - 1L], ends[2L])
  ranges <- c(a$ranges, list("Last segment" = NULL))
  trends <- lapply(seq_along(ranges), function(i) {
    r <- ranges[[i]]
    th <- vapply(draws, trend, numeric(1), r = r)
    q <- stats::quantile(th, c(a$alpha / 2, 1 - a$alpha / 2), names = FALSE)
    data.frame(
      range = names(ranges)[i], start = (r %||% last)[1L],
      end = (r %||% last)[2L], estimate = jp_pct(trend(final, r), a$log),
      mean = mean(jp_pct(th, a$log)), lower = jp_pct(q[1L], a$log),
      upper = jp_pct(q[2L], a$log)
    )
  })
  list(
    selection = data.frame(joinpoints = ks, selected = ks == f$k_selected,
                           percent = 100 * tabulate(match(k, ks), length(ks)) / B),
    joinpoints = if (length(x)) {
      data.frame(x = x, selected = x %in% final$tau,
                 percent = 100 * tabulate(match(at, x), length(x)) / B)
    },
    trends = do.call(rbind, trends)
  )
}

# Resamples a series from its largest model and selects a model in every
# resample. Returns the number of joinpoints, their locations and the slopes
# of each, or NULL when no model could be fitted.
jp_reselect <- function(f, B, method, ctrl, log) {
  m <- f$models[[as.character(f$kmax)]]
  U <- jp_whiten_mat(f$S)
  E <- jp_eq_residuals(drop(jp_apply_whiten(U, m$resid)), B,
                       jp_eq_support(ctrl))
  Y <- m$fitted + jp_unwhiten(U, E)
  engine <- ctrl$engine %||% "compiled"
  g <- jp_grid_batch(f$x, Y, f$S, f$candidates, f$constraints, f$kmax,
                     f$extra, engine = engine)
  lapply(seq_len(B), function(i) {
    models <- jp_light_models(f$x, Y[, i], f$S, f$candidates, f$constraints,
                              f$kmin, f$kmax, f$extra, engine, g, i)
    if (!length(models)) {
      return(NULL)
    }
    k <- jp_light_select(f$x, Y[, i], f$S, models, method, ctrl,
                         f$candidates, f$constraints, f$extra)
    if (!is.null(ctrl$madwd) && ctrl$madwd > 0) {
      k <- jp_madwd(models, k, ctrl$madwd, min(as.numeric(names(models))),
                    log)$k
    }
    models[[as.character(k)]][c("k", "tau", "slopes")]
  })
}

#' @export
print.jp_selection_uncertainty <- function(x, digits = 3, ...) {
  cat("Uncertain number of joinpoints: ", x$n_resample, " resamples of each ",
      "series\nfrom its largest model, with the selection repeated\n", sep = "")
  row_of <- function(d, g) {
    if (is.null(d)) {
      return(d)
    }
    keep <- rep(TRUE, nrow(d))
    for (b in x$by) keep <- keep & d[[b]] == x$cohorts[[b]][g]
    d[keep, , drop = FALSE]
  }
  for (g in seq_len(max(1L, nrow(x$cohorts)))) {
    cat("\nCohort: ", jp_cohort_label(x, g), "\n", sep = "")
    d <- row_of(x$selection, g)
    cat("  Joinpoints selected: ",
        paste0(d$joinpoints, ifelse(d$selected, "*", ""), " (",
               round(d$percent), "%)", collapse = ", "), "\n", sep = "")
    d <- row_of(x$joinpoints, g)
    d <- d[d$selected | d$percent >= 5, , drop = FALSE]
    if (NROW(d)) {
      # Lines break between the locations only.
      txt <- strwrap(paste0("Locations: ", paste0(
        format(d$x, trim = TRUE), ifelse(d$selected, "*", ""), "~(",
        round(d$percent), "%)", collapse = ", ")), indent = 2, exdent = 4)
      cat(gsub("~", " ", txt, fixed = TRUE), sep = "\n")
    }
    d <- row_of(x$trends, g)
    for (i in seq_len(nrow(d))) {
      seg <- d$range[i] == "Last segment"
      cat(sprintf("  %s %s = %s, mean %s  [%s, %s]\n",
                  if (seg) x$names$apc_abbr else x$names$aapc_abbr, d$range[i],
                  jp_fmt(d$estimate[i], digits), jp_fmt(d$mean[i], digits),
                  jp_fmt(d$lower[i], digits), jp_fmt(d$upper[i], digits)))
    }
  }
  cat("\n* In the fitted model. Locations in fewer than 5% of the resamples ",
      "are not\nprinted. The ", 100 * (1 - x$alpha), "% percentile intervals ",
      "are experimental; see the help page.\n", sep = "")
  invisible(x)
}
