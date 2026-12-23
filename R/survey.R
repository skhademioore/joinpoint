# Yearly estimates that carry their covariance: conversion of results of the
# survey package into data for joinpoint().

#' Yearly survey estimates for joinpoint models
#'
#' Turns a table of survey estimates by year, made with `svyby()` of the
#' survey package, into data for [joinpoint()], together with the standard
#' errors and, when the table has it, the covariance of the estimates
#' between years. The result is passed to [joinpoint()] as `data` and
#' nothing else has to be named.
#'
#' Many surveys keep the same sampling units (areas, schools, households)
#' for several years. The estimates of those years are then correlated, and
#' the correlation belongs in the model. Ask `svyby()` for it with
#' `covmat = TRUE`. With `design`, `jp_survey()` checks whether units are
#' repeated and warns when they are and the covariance is missing. Without
#' `design` it cannot know, and says so. If the units of every year were
#' drawn anew, the design should say it, with the year as a stratum (or
#' part of the unit identifiers); otherwise a unit number that occurs in two
#' years is taken for the same unit.
#'
#' The order of the covariance follows the rows of the table, whatever the
#' order of the years, and it is checked against the standard errors, so
#' an altered table is refused. Rows can be selected or reordered
#' afterwards with `[` or [subset()]; the covariance follows.
#'
#' A covariance estimated from few sampling units is itself uncertain, and
#' the model uses its inverse, which magnifies the error. It has at most
#' as many degrees of freedom as the design, the sampling units less the
#' strata. In simulations the full covariance improved the number of joinpoints
#' and the APC intervals when the design had at least about three degrees of
#' freedom per year, and made both worse than no covariance at all when it
#' had little more than one. `jp_survey()` warns below three. `smooth = TRUE`
#' then keeps the variance of every year but draws the correlations towards
#' their average (Ledoit and Wolf 2004), with the weight years / degrees of
#' freedom, at most 1. A negative average counts as zero: the sampling errors
#' of different years are rarely negatively correlated. In the same simulations
#' this was much better than the covariance as estimated below three degrees of
#' freedom per year, and about as good above.
#'
#' With `scale = "response"` the model is fitted to the logarithm of the
#' estimates, as for other rates, and [joinpoint()] converts the covariance
#' to that scale by the delta method: `Cov(log p_s, log p_t) =
#' Cov(p_s, p_t) / (p_s p_t)`. A straight line of the logarithm can exceed
#' 1, which matters for proportions that come near 1. With
#' `scale = "logit"` the estimates are converted to log odds, with
#' covariance `Cov(p_s, p_t) / (p_s (1 - p_s) p_t (1 - p_t))`, and the model
#' is linear in them. The slope `b` of a segment is then the yearly change of
#' the log odds and `100 (exp(b) - 1)` the yearly percent change of the
#' *odds*. It is not an APC, the percent change of the proportion, although
#' the two are close for rare outcomes.
#'
#' @param object Result of `survey::svyby()` for means, proportions, totals
#'   or ratios, with the year among its by-variables.
#' @param x The time variable among the by-variables (column name, bare or
#'   quoted). The other by-variables define the series.
#' @param y The estimate to use when the table has several, for example one
#'   level of a factor (column name, bare or quoted).
#' @param design Optional survey design object from which `object` was
#'   calculated, used to check whether sampling units are repeated over time
#'   and for the degrees of freedom of the covariance.
#' @param scale `"response"` or `"logit"` (log odds, for proportions strictly
#'   between 0 and 1).
#' @param smooth Draw the correlations between years towards their average
#'   within each series (needs `design`).
#' @return A data frame of class `jp_estimates` with the by-variables, the
#'   time variable, `estimate` and `se`, one row per year and series. The
#'   covariance matrix of the rows is kept in the attribute `vcov` (`NULL`
#'   for uncorrelated estimates).
#' @references
#' Ledoit O, Wolf M (2004). Honey, I shrunk the sample covariance matrix.
#' Journal of Portfolio Management 30(4):110-119.
#' \doi{10.3905/jpm.2004.110}
#'
#' Liu B, Kim HJ, Zou J, Feuer EJ, Graubard BI (2026). Extended joinpoint
#' regression methodology for complex survey data. Statistics in Medicine
#' 45(1-2). \doi{10.1002/sim.70374}
#' @seealso [joinpoint()]
#' @export
#' @examplesIf requireNamespace("survey", quietly = TRUE)
#' # 40 areas visited every year, 10 people in each
#' set.seed(1)
#' d <- expand.grid(person = 1:10, area = 1:40, year = 2011:2020)
#' level <- rnorm(40, 0, 0.4)
#' d$smoker <- rbinom(nrow(d), 1, plogis(-1 - 0.05 * (d$year - 2011) +
#'                                         level[d$area]))
#' des <- survey::svydesign(ids = ~area, weights = ~1, data = d)
#' est <- survey::svyby(~smoker, ~year, des, survey::svymean, covmat = TRUE)
#' smoking <- jp_survey(est, year, design = des)
#' fit <- joinpoint(smoking, kmax = 1, ci_method = "parametric")
#' apc(fit)
jp_survey <- function(object, x, y = NULL, design = NULL,
                      scale = c("response", "logit"), smooth = FALSE) {
  scale <- match.arg(scale)
  info <- attr(object, "svyby")
  if (!inherits(object, "svyby") || is.null(info)) {
    stop("`object` must be a result of survey::svyby(), not a part of one ",
         "or a table made from it.", call. = FALSE)
  }
  if (!requireNamespace("survey", quietly = TRUE)) {
    stop("Package survey is needed to read the result of svyby().",
         call. = FALSE)
  }
  tab <- as.data.frame(object)
  keys <- names(tab)[info$margins]
  xn <- jp_col(substitute(x), tab[keys], "x")
  stats <- info$variables
  yn <- substitute(y)
  yn <- if (is.null(yn)) {
    if (length(stats) > 1L) {
      stop("The table has several estimates; choose one with `y`: ",
           toString(stats), ".", call. = FALSE)
    }
    stats
  } else {
    jp_col(yn, tab[stats], "y")
  }
  n <- nrow(tab)
  se <- tryCatch(as.matrix(as.data.frame(survey::SE(object))),
                 error = function(e) NULL)
  if (is.null(se) || !identical(dim(se), c(n, length(stats)))) {
    stop("The table has no standard errors; use vartype = \"se\" in ",
         "svyby().", call. = FALSE)
  }
  # Estimates are stacked: all rows of the first estimate, then all rows of
  # the second one, and so on.
  j <- match(yn, stats)
  se <- unname(se[, j])
  V <- attr(object, "var")
  if (!is.null(V)) {
    if (!identical(dim(V), rep(n * length(stats), 2L))) {
      stop("The covariance does not match the rows of the table.",
           call. = FALSE)
    }
    V <- unname(V[(j - 1L) * n + seq_len(n), (j - 1L) * n + seq_len(n),
                  drop = FALSE])
  }
  time <- jp_numeric_time(tab[[xn]], xn)
  if (is.null(V)) jp_survey_units(design, xn)
  by <- setdiff(keys, xn)
  df <- if (!is.null(design)) survey::degf(design)
  out <- jp_estimates(tab[by], xn, time, tab[[yn]], se, V, df)
  jp_finish_estimates(out, df, smooth, scale)
}

# Smooths the covariance or warns about it, and changes the scale.
jp_finish_estimates <- function(out, df, smooth, scale) {
  if (isTRUE(smooth)) {
    if (is.null(df)) {
      stop("`smooth = TRUE` needs `design`, for the degrees of freedom of ",
           "the covariance.", call. = FALSE)
    }
    out <- jp_smooth_estimates(out)
  } else if (!is.null(attr(out, "vcov"))) {
    years <- max(table(jp_series(out)))
    if (!is.null(df) && df < 3 * years) {
      warning("The covariance of ", years, " years rests on ", df, " degrees ",
              "of freedom (sampling units less strata), too few for a ",
              "reliable estimate; use smooth = TRUE.", call. = FALSE)
    }
  }
  if (scale == "logit") jp_estimates_logit(out) else out
}

jp_numeric_time <- function(time, xn) {
  if (!is.numeric(time)) {
    given <- is.na(time)
    time <- suppressWarnings(as.numeric(as.character(time)))
    if (any(is.na(time) & !given)) {
      stop("The time variable `", xn, "` must have numeric values.",
           call. = FALSE)
    }
  }
  time
}

# Tells the user about a covariance that is, or may be, missing.
jp_survey_units <- function(design, xn) {
  advice <- paste("Recalculate the table with covmat = TRUE in svyby().")
  units <- design$cluster[[1L]]
  time <- design$variables[[xn]]
  if (is.null(units) || is.null(time) || length(units) != length(time)) {
    message("The table has no covariance between years. If the survey uses ",
            "the same sampling units in several years, the estimates are ",
            "correlated and the results may be wrong. ", advice)
  } else {
    pairs <- unique(data.frame(units, time)[!is.na(time), ])
    if (anyDuplicated(pairs$units)) {
      warning("The same sampling units occur in several years, so the ",
              "yearly estimates are correlated, but the table has no ",
              "covariance between years: the number of joinpoints and the ",
              "confidence intervals may be wrong. ", advice, call. = FALSE)
    }
  }
}

# Series of each row of a table of estimates.
jp_series <- function(d) {
  jp_key_factor(jp_plain_estimates(d)[attr(d, "jp")$by])
}

# Shrinks the correlations of each series towards their mean; variances are
# kept. Covariances between series, which no model uses, are set to zero.
jp_smooth_estimates <- function(d) {
  V <- attr(d, "vcov")
  if (is.null(V)) {
    return(d)
  }
  df <- attr(d, "jp")$df
  out <- matrix(0, nrow(V), ncol(V))
  for (i in split(seq_len(nrow(d)), jp_series(d), drop = TRUE)) {
    out[i, i] <- jp_shrink_cor(V[i, i, drop = FALSE], length(i) / df)
  }
  attr(d, "vcov") <- out
  d
}

# Covariance with the correlations drawn towards their mean with weight `w`
# (at most 1). A negative mean counts as zero: sampling errors of different
# years are rarely negatively correlated, and the mean over n years is never
# below -1 / (n - 1), where the common correlation would be singular. Values
# without variance stay uncorrelated.
jp_shrink_cor <- function(V, w) {
  s <- sqrt(diag(V))
  ok <- which(s > 0)
  if (length(ok) < 2L) {
    return(V)
  }
  w <- min(1, w)
  C <- V[ok, ok] / outer(s[ok], s[ok])
  C <- w * max(mean(C[upper.tri(C)]), 0) + (1 - w) * C
  diag(C) <- 1
  V[ok, ok] <- C * outer(s[ok], s[ok])
  V
}

# Builds the data frame of estimates. `V` is the covariance of the rows or
# NULL; a diagonal one adds nothing to the standard errors and is dropped,
# so that uncorrelated series are treated as such everywhere. `df` are the
# degrees of freedom of the standard errors, if known.
jp_estimates <- function(by, xn, time, estimate, se, V = NULL, df = NULL) {
  clash <- intersect(c(names(by), xn), c("estimate", "se"))
  if (length(clash)) {
    stop("Rename the by-variable or time variable ", toString(clash),
         ": the result has columns of that name.", call. = FALSE)
  }
  out <- data.frame(by, time, estimate = as.numeric(estimate), se = se,
                    check.names = FALSE)
  names(out)[length(by) + 1L] <- xn
  rownames(out) <- NULL
  if (!is.null(V) && all(V[row(V) != col(V)] == 0, na.rm = TRUE)) {
    jp_check_estimates_cov(V, se)
    V <- NULL
  }
  out <- structure(out, class = c("jp_estimates", "data.frame"), vcov = V,
                   jp = list(x = xn, by = names(by), log = TRUE,
                             type = "rate", df = df))
  jp_check_estimates(out)
  # Years without data give no estimate.
  empty <- is.na(out$estimate)
  if (any(empty)) {
    message(sum(empty), " rows without an estimate are left out.")
    out <- out[!empty, ]
  }
  out
}

jp_check_estimates_cov <- function(V, se) {
  if (!is.matrix(V) || any(dim(V) != length(se)) ||
      !isTRUE(all.equal(sqrt(diag(V)), se, tolerance = 1e-6,
                        check.attributes = FALSE))) {
    stop("The covariance does not belong to these standard errors: the ",
         "table was changed after the covariance was calculated.",
         call. = FALSE)
  }
}

jp_check_estimates <- function(d) {
  V <- attr(d, "vcov")
  if (!is.null(V)) jp_check_estimates_cov(V, d$se)
}

# Log odds of proportions, with the covariance by the delta method.
jp_estimates_logit <- function(d) {
  p <- d$estimate
  if (any(p <= 0 | p >= 1)) {
    stop("The log odds need proportions strictly between 0 and 1.",
         call. = FALSE)
  }
  g <- 1 / (p * (1 - p))
  V <- attr(d, "vcov")
  if (!is.null(V)) attr(d, "vcov") <- V * outer(g, g)
  d$se <- d$se * g
  d$estimate <- stats::qlogis(p)
  jp <- attr(d, "jp")
  jp$log <- FALSE
  jp$type <- "other"
  attr(d, "jp") <- jp
  d
}

jp_plain_estimates <- function(d) {
  structure(d, class = "data.frame", vcov = NULL, jp = NULL)
}

# Selecting rows selects the rows and columns of the covariance. Without the
# columns it belongs to, the result is an ordinary data frame.
#' @export
`[.jp_estimates` <- function(x, i, j, ..., drop) {
  V <- attr(x, "vcov")
  jp <- attr(x, "jp")
  row <- seq_len(nrow(x))
  names(row) <- rownames(x)
  plain <- jp_plain_estimates(x)
  rows <- nargs() - (!missing(drop)) > 2L
  if (rows && !missing(i)) {
    if (is.logical(i)) i <- which(rep_len(i, nrow(x)))
    row <- unname(row[i])
  }
  out <- if (!rows) {
    if (missing(i)) plain else plain[i]
  } else if (missing(drop)) {
    plain[row, j]
  } else {
    plain[row, j, drop = drop]
  }
  if (!is.data.frame(out) ||
      !all(c(jp$by, jp$x, "estimate", "se") %in% names(out))) {
    return(out)
  }
  structure(out, class = c("jp_estimates", "data.frame"), jp = jp,
            vcov = if (!is.null(V)) V[row, row, drop = FALSE])
}
