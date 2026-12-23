# tidy(), glance() and augment() methods for the generics package, on which
# broom and the table packages build. They are registered when generics is
# loaded, so the package does not depend on it.

#' Tidy the results of a joinpoint fit
#'
#' Methods for `tidy()`, `glance()` and `augment()` of the generics package
#' (also available through broom), with the column names of broom. The
#' by-variables come first, with one set of rows per series.
#'
#' `tidy()` gives one row per
#' * segment, with its annual percent change, or slope for a linear model
#'   (`what = "apc"`, the default),
#' * range, with its average annual percent change, or average annual change
#'   (`what = "aapc"`),
#' * joinpoint, with its location (`what = "joinpoints"`), or
#' * regression coefficient, on the scale of the model (`what =
#'   "coefficients"`, see [model_estimates()]).
#'
#' Estimates and confidence limits are those of [apc()], [aapc()] and
#' [joinpoints()]. The limits have the confidence levels chosen in the fit
#' (`alpha_apc`, `alpha_aapc` and `alpha_joinpoint` of [jp_control()]). The
#' `std.error` is on the scale of the estimate: for a percent change it is
#' the delta method standard error, `100 * exp(b)` times the standard error
#' of the slope `b`, while the test statistic and the limits come from the
#' log scale, so `estimate / std.error` is close to `statistic` but not
#' equal to it. For fits with empirical quantile intervals it is the standard
#' deviation of the resampled estimates (percent changes for a log-linear
#' model) and `statistic` is missing. Joinpoint
#' locations have no test, and no standard error with parametric intervals.
#'
#' `glance()` gives one row per series: the number of joinpoints, `r.squared`,
#' `sigma` (residual standard deviation, on the log scale for a log-linear
#' model; `dispersion` for Poisson and binomial fits), `deviance` (the
#' weighted sum of squared residuals of a least squares fit), `df.residual`,
#' `nobs`, the Durbin-Watson statistic and the selection criteria. The
#' criteria are those of [model_selection()], which are not on the scale of
#' [stats::BIC()].
#'
#' `augment()` gives one row per observation with the fitted value
#' (`.fitted`, on the original scale and including covariate effects), the
#' residual (`.resid`, observed minus fitted, missing for excluded points),
#' the segment (`.segment`; a joinpoint belongs to the segment it ends) and
#' whether the observation entered the fit (`.included`). With `data`, the
#' data of the fit, these columns are added to it. With `newdata` only
#' `.fitted` and `.segment` are added.
#'
#' @param x A `joinpoint` object; for `tidy()` also the result of
#'   [jp_compare()] or [jp_cluster()].
#' @param what The estimates to return; see Details. For the result of
#'   [jp_compare()], `"test"` for the tests of all pairs or `"aapc"` for the
#'   differences of the AAPCs.
#' @param model `"final"` for the final selected model, a number of
#'   joinpoints, or (not for `augment()`) `"all"` for every fitted model,
#'   with the columns `model` (number of joinpoints) and `final` in
#'   `tidy()` and `final` in `glance()`.
#' @param conf.int Include the confidence limits `conf.low` and `conf.high`?
#' @param conf.level Confidence level of the limits of coefficients, a number
#'   between 0 and 1; the default is that of the segment trends. All other
#'   limits have the level of the fit, and any other level is an error.
#' @param data The data of the fit.
#' @param newdata A data frame as for [predict.joinpoint()].
#' @param ... Not used; for a `jp_cluster` object, passed to the method for
#'   the fit of the cluster rates.
#' @return A data frame. For the result of [jp_compare()], the p value
#'   adjusted for multiple comparisons, if any, is `adj.p.value`, and
#'   `p.value` is the unadjusted one; the `std.error` of an AAPC difference
#'   is missing when the comparison does not store it. For the result of [jp_cluster()], the
#'   estimates of the age adjusted rates of the clusters.
#' @seealso [apc()], [model_selection()], [as.data.frame.joinpoint()]
#' @examplesIf requireNamespace("generics", quietly = TRUE)
#' d <- subset(us_mortality, cause %in% c("Cancer", "Stroke"))
#' fit <- joinpoint(d, year, rate, by = "cause", kmax = 2,
#'                  ci_method = "parametric")
#' generics::tidy(fit)
#' generics::tidy(fit, what = "aapc")
#' generics::tidy(fit, what = "joinpoints")
#' generics::glance(fit)
#' head(generics::augment(fit))
#' generics::augment(fit, newdata = data.frame(cause = "Cancer", year = 2000))
#' @name tidy.joinpoint
#' @exportS3Method generics::tidy
tidy.joinpoint <- function(x, what = c("apc", "aapc", "joinpoints",
                                       "coefficients"),
                           model = "final", conf.int = TRUE,
                           conf.level = NULL, ...) {
  what <- match.arg(what)
  ctrl <- x$settings$control
  alpha <- switch(what, apc = ctrl$alpha_apc, aapc = ctrl$alpha_aapc,
                  joinpoints = ctrl$alpha_joinpoint)
  # The coefficients have no stored limits: any level can be computed.
  if (what == "coefficients") {
    if (!is.null(conf.level) &&
        !(is.numeric(conf.level) && length(conf.level) == 1L &&
          isTRUE(conf.level > 0 && conf.level < 1))) {
      stop("`conf.level` must be a number between 0 and 1.", call. = FALSE)
    }
    alpha <- if (is.null(conf.level)) ctrl$alpha_apc else 1 - conf.level
  } else {
    jp_check_level(conf.level, alpha)
  }
  out <- jp_collect(x, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      tab <- switch(what,
        apc = jp_tidy_apc(mm), aapc = jp_tidy_aapc(mm),
        joinpoints = jp_tidy_tau(mm)
      )
      if (is.null(tab)) NULL else cbind(jp_model_cols(f, mm), tab)
    }))
  }, model)
  if (what == "coefficients") {
    out <- model_estimates(x, model)
    crit <- ifelse(is.finite(out$df) & out$df > 0,
                   stats::qt(1 - alpha / 2, pmax(out$df, 1)),
                   ifelse(out$df > 0, stats::qnorm(1 - alpha / 2), NA_real_))
    id <- setdiff(names(out), c("parameter", "estimate", "se", "statistic",
                                "p_value", "df"))
    out <- data.frame(
      out[id], term = out$parameter, estimate = out$estimate,
      std.error = out$se, statistic = out$statistic, p.value = out$p_value,
      conf.low = out$estimate - crit * out$se,
      conf.high = out$estimate + crit * out$se, df = out$df,
      check.names = FALSE
    )
  }
  if (is.null(out)) {
    # No joinpoints or ranges: the same columns without rows.
    none <- numeric(0)
    out <- data.frame(
      x$cohorts[0L, , drop = FALSE], model = none, final = logical(0),
      ci_method = character(0), term = character(0),
      if (what == "aapc") data.frame(start = none, end = none),
      estimate = none, std.error = none, statistic = none, p.value = none,
      conf.low = none, conf.high = none, check.names = FALSE
    )
  }
  drop <- c("ci_method", if (!identical(model, "all")) c("model", "final"),
            if (!isTRUE(conf.int)) c("conf.low", "conf.high"))
  jp_drop_cols(out, drop, x$by)
}

# Removes columns by name, never a by-variable (they come first).
jp_drop_cols <- function(d, drop, by) {
  key <- seq_along(d) <= length(by)
  clash <- intersect(by, setdiff(names(d)[!key], drop))
  if (length(clash)) {
    stop("Rename the by-variable ", toString(clash),
         ": the result has a column of that name.", call. = FALSE)
  }
  d <- d[key | !names(d) %in% drop]
  rownames(d) <- NULL
  d
}

jp_check_level <- function(conf.level, alpha) {
  if (!is.null(conf.level) && !isTRUE(all.equal(conf.level, 1 - alpha))) {
    stop("The confidence limits have the level of the fit, ", 1 - alpha,
         "; choose another with the alpha settings of jp_control().",
         call. = FALSE)
  }
}

# Standard error on the scale of the estimate (delta method for percents).
jp_se_scale <- function(b, se, log) if (log) 100 * exp(b) * se else se

jp_tidy_cols <- function(tab, se) {
  data.frame(estimate = tab$estimate, std.error = se,
             statistic = tab$statistic, p.value = tab$p_value,
             conf.low = tab$lower, conf.high = tab$upper)
}

jp_tidy_apc <- function(m) {
  a <- m$apc
  # Resampled estimates are transformed before their standard deviation is
  # taken: far from zero the delta method does not give it.
  se <- if (m$ci_method == "empirical" && !is.null(m$eq)) {
    apply(jp_pct(m$eq$slopes, m$log), 2L, stats::sd, na.rm = TRUE)
  } else {
    jp_se_scale(m$slopes, m$se_slopes, m$log)
  }
  cbind(data.frame(term = paste("Segment", a$segment), segment = a$segment,
                   start = a$start, end = a$end),
        jp_tidy_cols(a, unname(se)))
}

jp_tidy_aapc <- function(m) {
  a <- m$aapc
  if (is.null(a)) {
    return(NULL)
  }
  se <- if (m$ci_method == "empirical" && !is.null(m$eq)) {
    vapply(seq_len(nrow(a)), function(i) {
      th <- jp_eq_average(m, m$eq, a$start[i], a$end[i])
      stats::sd(jp_pct(th, m$log), na.rm = TRUE)
    }, numeric(1))
  } else {
    jp_se_scale(a$log_estimate, a$se_log, m$log)
  }
  cbind(data.frame(term = a$range, start = a$start, end = a$end),
        jp_tidy_cols(a, se))
}

jp_tidy_tau <- function(m) {
  t <- m$joinpoints
  if (is.null(t)) {
    return(NULL)
  }
  t$statistic <- t$p_value <- NA_real_
  se <- if (m$ci_method == "empirical" && !is.null(m$eq)) {
    apply(m$eq$tau, 2L, stats::sd, na.rm = TRUE)
  } else {
    NA_real_
  }
  cbind(data.frame(term = paste("Joinpoint", t$joinpoint)),
        jp_tidy_cols(t, se))
}

#' @rdname tidy.joinpoint
#' @exportS3Method generics::glance
glance.joinpoint <- function(x, model = "final", ...) {
  crit <- model_selection(x)$criteria
  nk <- length(x$by)
  # Number of observations of the series of each row.
  g <- jp_row_cohort(x, crit)
  n <- vapply(x$fits, function(f) if (is.null(f)) NA_integer_ else length(f$x),
              integer(1))
  gaussian <- x$settings$family == "gaussian"
  known <- c("joinpoints", "sse", "deviance", "mse", "dispersion", "df",
             "r_squared", "durbin_watson", "selected")
  stat <- if (nk) crit[-seq_len(nk)] else crit
  out <- data.frame(
    crit[seq_len(nk)], joinpoints = stat$joinpoints, final = stat$selected,
    r.squared = stat$r_squared, check.names = FALSE
  )
  if (gaussian) {
    out$sigma <- sqrt(stat$mse)
  } else {
    out$dispersion <- stat$dispersion
  }
  out$deviance <- if (gaussian) stat$sse else stat$deviance
  out$df.residual <- stat$df
  out$nobs <- n[g]
  out$durbin.watson <- stat$durbin_watson
  out <- cbind(out, stat[setdiff(names(stat), known)])
  if (identical(model, "all")) return(jp_drop_cols(out, NULL, x$by))
  keep <- if (identical(model, "final")) {
    stat$selected
  } else {
    lapply(Filter(Negate(is.null), x$fits), jp_pick, model = model)
    stat$joinpoints == model
  }
  jp_drop_cols(out[keep, , drop = FALSE], "final", x$by)
}

#' @rdname tidy.joinpoint
#' @exportS3Method generics::augment
augment.joinpoint <- function(x, data = NULL, newdata = NULL,
                              model = "final", ...) {
  s <- x$settings
  if (!is.null(newdata) || !is.null(data)) {
    d <- as.data.frame(if (is.null(newdata)) data else newdata)
    p <- stats::predict(x, newdata = d, model = model)
    g <- jp_row_cohort(x, d)
    at <- p$x
    out <- d
    fit <- p$fit
  } else {
    p <- stats::predict(x, model = model)
    ok <- which(!vapply(x$fits, is.null, logical(1)))
    g <- rep(ok, vapply(x$fits[ok], function(f) nrow(f$data), integer(1)))
    at <- p$x
    out <- x$cohorts[g, , drop = FALSE]
    rownames(out) <- NULL
    out[[s$x]] <- at - s$shift
    out[[if (is.null(s$y)) "observed" else s$y]] <-
      unlist(lapply(x$fits[ok], function(f) f$data$r))
    fit <- p$fit
  }
  seg <- rep(NA_integer_, nrow(out))
  obs <- rep(NA_real_, nrow(out))
  inc <- rep(FALSE, nrow(out))
  for (i in which(!vapply(x$fits, is.null, logical(1)))) {
    f <- x$fits[[i]]
    r <- which(g %in% i)
    seg[r] <- findInterval(at[r], jp_pick(f, model)$tau, left.open = TRUE) + 1L
    j <- match(at[r], f$data$x)
    obs[r] <- f$data$r[j]
    inc[r] <- f$data$included[j] %in% TRUE
  }
  out$.fitted <- fit
  if (is.null(newdata)) out$.resid <- ifelse(inc, obs - fit, NA_real_)
  out$.segment <- seg
  if (is.null(newdata)) out$.included <- inc
  out
}

#' @rdname tidy.joinpoint
#' @exportS3Method generics::tidy
tidy.jp_comparison <- function(x, what = c("test", "aapc"), conf.int = TRUE,
                               conf.level = NULL, ...) {
  what <- match.arg(what)
  d <- if (what == "test") jp_plain(x) else attr(x, "aapc")
  if (is.null(d)) {
    return(data.frame())
  }
  by <- seq_len(match("group2", names(d)))
  if (what == "aapc") {
    jp_check_level(conf.level, attr(x, "object")$settings$control$alpha_aapc)
    # Only a stored standard error is that of the difference in percentage
    # points: the test statistic may belong to another scale.
    se <- if (is.null(d$se)) NA_real_ else d$se
    out <- data.frame(
      d[by], term = d$range, estimate = d$difference, estimate1 = d$aapc1,
      estimate2 = d$aapc2, std.error = se, statistic = d$statistic,
      p.value = d$p_value, check.names = FALSE
    )
    if (isTRUE(conf.int)) {
      out$conf.low <- d$lower
      out$conf.high <- d$upper
    }
    return(out)
  }
  out <- data.frame(
    d[by], term = d$test, joinpoints = d$joinpoints, statistic = d$statistic,
    num.df = d$df1, den.df = d$df2, check.names = FALSE
  )
  adjusted <- !is.null(d$p_unadjusted)
  out$p.value <- if (adjusted) d$p_unadjusted else d$p_value
  if (adjusted) out$adj.p.value <- d$p_value
  out
}

#' @rdname tidy.joinpoint
#' @exportS3Method generics::tidy
tidy.jp_cluster <- function(x, ...) {
  tidy.joinpoint(x$fit, ...)
}
