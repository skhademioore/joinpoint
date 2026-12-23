# Accessors and S3 methods for joinpoint fits.

# Picks the model for a cohort: "final" or a number of joinpoints.
jp_pick <- function(f, model) {
  if (identical(model, "final")) model <- f$k_selected
  m <- f$models[[as.character(model)]]
  if (is.null(m)) {
    stop("No fitted model with ", model, " joinpoints.", call. = FALSE)
  }
  m
}

# Row binds a per cohort table with the cohort keys.
jp_collect <- function(object, fun, model = "final") {
  out <- lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    if (is.null(f)) {
      return(NULL)
    }
    tab <- fun(f, if (identical(model, "all")) NULL else jp_pick(f, model))
    if (is.null(tab) || !nrow(tab)) {
      return(NULL)
    }
    key <- object$cohorts[rep(g, nrow(tab)), , drop = FALSE]
    rownames(key) <- NULL
    cbind(key, tab)
  })
  out <- do.call(rbind, out)
  if (!is.null(out)) rownames(out) <- NULL
  out
}

jp_model_cols <- function(f, m) {
  data.frame(
    model = m$k, final = m$k == f$k_selected,
    ci_method = m$ci_method
  )
}

# The result functions are generic; objects without a method get an error
# that says what is expected.
jp_no_method <- function(object, fun) {
  stop("`", fun, "()` needs a fitted trend model, such as the result of ",
       "joinpoint(), not an object of class ",
       paste0("\"", class(object), "\"", collapse = ", "), ".", call. = FALSE)
}

#' @export
apc.default <- function(object, ...) jp_no_method(object, "apc")

#' @export
aapc.default <- function(object, ...) jp_no_method(object, "aapc")

#' @export
joinpoints.default <- function(object, ...) jp_no_method(object, "joinpoints")

#' @export
model_selection.default <- function(object, ...) {
  jp_no_method(object, "model_selection")
}

# A misspelled argument must not disappear in the dots of a method.
jp_no_dots <- function(...) {
  if (...length()) {
    nm <- names(list(...))
    stop("Unused argument", if (...length() > 1L) "s",
         if (any(nzchar(nm))) paste0(": ", toString(nm[nzchar(nm)])), ".",
         call. = FALSE)
  }
}

#' Trend estimates from a joinpoint fit
#'
#' `apc()` returns the annual percent change of each segment (the slope of
#' each segment for linear models), `aapc()` the average annual percent
#' change over the requested ranges, and `joinpoints()` the estimated
#' joinpoint locations with confidence intervals.
#'
#' For linear models (`log = FALSE`) `aapc()` returns the average annual
#' change (AAC), the length weighted mean of the segment slopes over the
#' range, with the same interval construction as the AAPC.
#'
#' The AAPC is the average slope of the fitted trend over the range: on the
#' log scale, the difference of the trend at the two ends divided by the
#' length of the range. Its parametric variance is that of this difference
#' (Kim et al. 2017; see `aapc_variance` in [jp_control()] for the interval of
#' the NCI Joinpoint program). When an end of the range lies on a joinpoint,
#' the segment inside the range is used, so the AAPC of a range equal to one
#' segment has the interval of its APC. The standard error changes abruptly
#' there: with the joinpoint estimated slightly further inside the range, the
#' other segment would hold the end. In a jump model the trend excludes
#' the jump, so a coding change inside the range does not count as a change
#' of the rate. The interval is missing when the segment at either end is not
#' estimable, or when the range includes a jump that cannot be separated from
#' a joinpoint next to it.
#'
#' The trend of a constant series is zero with a standard error of zero.
#' There is nothing to test it against, so its p value is missing (`NA`), with
#' parametric and empirical intervals, and it is not marked as significant.
#'
#' The parametric intervals of `joinpoints()` hold for all joinpoints of the
#' model together, and their limits usually lie between two grid points; see
#' `tau_interval` and `tau_limits` in [jp_control()].
#'
#' All three, like [model_selection()], are S3 generics, so that other kinds
#' of trend model can provide them; the arguments below are those of the
#' methods for `joinpoint` objects.
#'
#' @param object A `joinpoint` object.
#' @param model `"final"` for the final selected model, a number of
#'   joinpoints, or `"all"` for every fitted model.
#' @param ranges Optional list of `c(start, end)` ranges; recomputes the
#'   AAPC with parametric intervals for these ranges, clipped to the included
#'   data.
#' @param ... Arguments of the methods. The methods for `joinpoint` objects
#'   take no others than those listed.
#' @return A data frame with one row per segment, range or joinpoint and the
#'   cohort keys.
#' @references
#' Kim HJ, Luo J, Chen HS, et al. (2017). Improved confidence interval for
#' average annual percent change in trend analysis. Statistics in Medicine
#' 36:3059-3074. \doi{10.1002/sim.7344}
#' @export
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 3, ci_method = "parametric")
#' apc(fit)
#' aapc(fit)
#' joinpoints(fit)
apc <- function(object, ...) {
  UseMethod("apc")
}

#' @rdname apc
#' @export
apc.joinpoint <- function(object, model = "final", ...) {
  jp_no_dots(...)
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) cbind(jp_model_cols(f, mm), mm$apc)))
  }, model)
}

#' @rdname apc
#' @export
aapc <- function(object, ...) {
  UseMethod("aapc")
}

#' @rdname apc
#' @export
aapc.joinpoint <- function(object, model = "final", ranges = NULL, ...) {
  jp_no_dots(...)
  ctrl <- object$settings$control
  if (!is.null(ranges)) {
    if (!is.list(ranges)) ranges <- list(ranges)
    ctrl <- do.call(jp_control, utils::modifyList(unclass(ctrl),
                                                  list(aapc_ranges = ranges)))
  }
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    rr <- if (!is.null(ranges)) {
      jp_aapc_ranges(f$data$x, f$data$included, FALSE, NULL, ranges)
    }
    do.call(rbind, lapply(ms, function(mm) {
      if (!is.null(ranges)) mm$ci_method <- "parametric"
      tab <- if (is.null(ranges)) {
        mm$aapc
      } else {
        jp_aapc_table(mm, rr, ctrl$alpha_aapc, "parametric",
                      variance = ctrl$aapc_variance)
      }
      if (is.null(tab)) NULL else cbind(jp_model_cols(f, mm), tab)
    }))
  }, model)
}

#' @rdname apc
#' @export
joinpoints <- function(object, ...) {
  UseMethod("joinpoints")
}

#' @rdname apc
#' @export
joinpoints.joinpoint <- function(object, model = "final", ...) {
  jp_no_dots(...)
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      if (is.null(mm$joinpoints)) NULL else {
        cbind(jp_model_cols(f, mm), mm$joinpoints)
      }
    }))
  }, model)
}

#' Model selection results
#'
#' Returns, for each cohort, the selection statistics of all fitted models
#' (SSE, BIC, BIC3 and, depending on the method, the weight and value of WBIC
#' or the modified BIC; for Poisson and binomial fits the deviance and
#' dispersion, the criteria using the deviance divided by the dispersion),
#' R squared and the Durbin-Watson statistic (undefined for constant series
#' and exact fits), the permutation or likelihood ratio tests performed, the
#' data dependent selection details and the MADWD steps.
#'
#' The penalties of BIC, BIC3 and WBIC count the parameters of the trend:
#' intercept, slopes and joinpoints. Jump and covariate coefficients, common
#' to all models of a fit, are not counted, so the criteria compare numbers
#' of joinpoints within a fit but not fits with different adjustments.
#'
#' @param object A `joinpoint` object.
#' @param ... Arguments of the methods; none for `joinpoint` objects.
#' @return A list with data frames `criteria`, `tests`, `dds` and `madwd`
#'   (the last three may be `NULL`), and `selected` with the selected number
#'   of joinpoints per cohort.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' model_selection(fit)$criteria
#' @export
model_selection <- function(object, ...) {
  UseMethod("model_selection")
}

#' @rdname model_selection
#' @export
model_selection.joinpoint <- function(object, ...) {
  jp_no_dots(...)
  crit <- jp_collect(object, function(f, m) {
    tab <- f$criteria
    tab$df <- vapply(f$models, function(mm) {
      mm$n - 2 * (mm$k + 1) - length(mm$extra_names)
    }, numeric(1))
    if ("sse" %in% names(tab)) {
      tab$mse <- ifelse(tab$df > 0, tab$sse / tab$df, NA_real_)
    } else {
      tab$dispersion <- vapply(f$models, `[[`, numeric(1), "mse")
    }
    # Weighted R^2 and the Durbin-Watson statistic of the standardized
    # residuals (values well below 2 suggest positive autocorrelation); both
    # are undefined for a constant series or an exact fit.
    U <- jp_whiten_mat(f$S)
    tol <- jp_tiny(U, f$y, f$x, f$extra, rel = 0)
    sst <- sum(qr.resid(qr(jp_apply_whiten(U, rep(1, length(f$y)))),
                        drop(jp_apply_whiten(U, f$y)))^2)
    tab$r_squared <- vapply(f$models, function(mm) {
      if (is.null(mm$W) && sst > tol) 1 - mm$sse / sst else NA_real_
    }, numeric(1))
    # The zero test is on the scale of the residuals themselves: the
    # Pearson residuals of likelihood fits do not depend on rate_per.
    tol_dw <- if (object$settings$family == "gaussian") {
      tol
    } else {
      length(f$y) * .Machine$double.eps
    }
    tab$durbin_watson <- vapply(f$models, function(mm) {
      e2 <- sum(mm$wresid^2)
      if (e2 > tol_dw) sum(diff(mm$wresid)^2) / e2 else NA_real_
    }, numeric(1))
    tab$selected <- tab$joinpoints == f$k_selected
    tab
  })
  tests <- jp_collect(object, function(f, m) f$permutation$table)
  dds <- jp_collect(object, function(f, m) {
    if (is.null(f$dds)) NULL else as.data.frame(f$dds)
  })
  madwd <- jp_collect(object, function(f, m) f$madwd$table)
  selected <- jp_collect(object, function(f, m) {
    data.frame(joinpoints = f$k_selected, statistical = f$k_statistical,
               method = f$method, kmin = f$kmin, kmax = f$kmax, rho = f$rho)
  })
  list(criteria = crit, tests = tests, dds = dds, madwd = madwd,
       selected = selected)
}

#' Model estimates
#'
#' Regression coefficients of the selected (or a specified) model in the
#' general changepoint parameterization: segment intercepts, segment slopes,
#' slope changes and any jump and covariate coefficients, with standard
#' errors from the unconstrained fit, test statistics and p values. For
#' Poisson and binomial fits they are Wald standard errors from the
#' information of all parameters, the estimated joinpoints included. Their
#' `df` is infinite (normal tests) with the dispersion fixed at 1, and the
#' degrees of freedom of the dispersion (t tests) when it is estimated.
#'
#' @inheritParams apc
#' @return A data frame.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' model_estimates(fit)
#' @export
model_estimates <- function(object, model = "final") {
  stopifnot(inherits(object, "joinpoint"))
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      k <- mm$k
      V <- mm$vcov_gp
      si <- 2L * seq_len(k + 1L)
      est <- c(mm$intercepts, mm$slopes, if (k) diff(mm$slopes))
      se <- c(mm$se_intercepts, mm$se_slopes, if (k) {
        vapply(seq_len(k), function(j) {
          sqrt(V[si[j], si[j]] + V[si[j + 1L], si[j + 1L]] -
                 2 * V[si[j], si[j + 1L]])
        }, numeric(1))
      })
      lab <- c(paste("Intercept", seq_len(k + 1L)),
               paste("Slope", seq_len(k + 1L)),
               if (k) paste0("Slope ", 2:(k + 1L), " - Slope ", 1:k))
      # Jump and covariate coefficients follow the segment parameters.
      en <- mm$extra_names
      lab <- c(lab, ifelse(en == "jump", "Jump", en))
      est <- c(est, mm$coef[en])
      se <- c(se, sqrt(diag(V))[2L * (k + 1L) + seq_along(en)])
      tt <- est / se
      tt[jp_untested_par(mm, est, se)] <- NA_real_
      out <- data.frame(
        parameter = lab, estimate = est, se = se, statistic = tt,
        p_value = if (mm$df > 0) 2 * stats::pt(-abs(tt), mm$df) else NA_real_,
        df = mm$df
      )
      cbind(jp_model_cols(f, mm), out)
    }))
  }, model)
}

# Parameters of model_estimates() without a test: zero divided by zero, and
# slopes and slope changes that are rounding error (see jp_untested()).
jp_untested_par <- function(m, est, se) {
  k <- m$k
  tol <- jp_slope_tol(m, m$x, seq_len(k + 1L))
  if (k) tol <- c(tol, tol[-1L] + tol[-(k + 1L)])
  at <- k + 1L + seq_along(tol)
  out <- est == 0 & se == 0
  out[at] <- jp_untested(est[at], se[at], tol)
  out %in% TRUE
}

#' Observed and modeled values
#'
#' Observed values, standard errors, the supplied counts and populations,
#' modeled values (the fitted trend, with covariates at their average) for
#' the selected model (or all models) and flags for excluded points, zero
#' counts replaced by 0.5 in the observed value and joinpoints.
#'
#' @param x A `joinpoint` object.
#' @param row.names,optional Ignored.
#' @param model `"final"`, a number of joinpoints, or `"all"`.
#' @param ... Ignored.
#' @return A data frame.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' head(as.data.frame(fit))
#' @export
as.data.frame.joinpoint <- function(x, row.names = NULL, optional = FALSE,
                                    model = "final", ...) {
  object <- x
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      d <- f$data
      fit <- f$fitted[[as.character(mm$k)]]
      seg <- findInterval(d$x, mm$tau, left.open = TRUE) + 1L
      data.frame(
        model = mm$k, final = mm$k == f$k_selected, x = d$x, observed = d$r,
        se = d$se, count = d$count, population = d$population,
        modeled = fit, included = d$included,
        zero_count = d$corrected, joinpoint = d$x %in% mm$tau, segment = seg,
        apc = mm$apc$estimate[pmin(seg, nrow(mm$apc))]
      )
    }))
  }, model)
}

#' @export
fitted.joinpoint <- function(object, model = "final", ...) {
  p <- stats::predict(object, model = model)
  p[[ncol(p)]]
}

#' @export
residuals.joinpoint <- function(object, model = "final",
                                type = c("response", "model", "weighted"),
                                ...) {
  type <- match.arg(type)
  unlist(lapply(object$fits, function(f) {
    if (is.null(f)) {
      return(NULL)
    }
    m <- jp_pick(f, model)
    switch(type,
      response = {
        inc <- f$data$included
        (f$data$r - jp_fitted_at(f, m, f$data$x, f$covariates))[inc]
      },
      model = m$resid,
      weighted = m$wresid
    )
  }), use.names = FALSE)
}

# Applies `fun` to the chosen model of each fitted cohort; one cohort gives
# the value itself, several a list named by cohort.
jp_by_cohort <- function(object, model, fun) {
  ok <- which(!vapply(object$fits, is.null, logical(1)))
  out <- lapply(ok, function(g) fun(jp_pick(object$fits[[g]], model)))
  names(out) <- vapply(ok, function(g) jp_cohort_label(object, g), "")
  if (length(out) == 1L) out[[1L]] else out
}

#' Coefficients and their covariance
#'
#' `coef()` returns, by default, the segment intercepts and slopes followed
#' by any jump and covariate coefficients, the parameters whose covariance
#' `vcov()` returns: names and order agree. The covariance is that of the
#' unconstrained segment fit used for the standard errors (for Poisson and
#' binomial fits the Wald covariance, from the information of all
#' parameters, the estimated joinpoints included). `type = "hinge"` gives instead
#' the coefficients of the continuous fit in its hinge form: intercept,
#' first slope and the slope changes `delta1`, `delta2`, ... at the
#' joinpoints.
#'
#' @param object A `joinpoint` object.
#' @param model `"final"` or a number of joinpoints.
#' @param type `"segment"` or `"hinge"` (for `coef()`).
#' @param ... Ignored.
#' @return A vector or matrix, or a list of them named by cohort.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' coef(fit)
#' vcov(fit)
#' coef(fit, type = "hinge")
#' @name coef.joinpoint
#' @export
coef.joinpoint <- function(object, model = "final",
                           type = c("segment", "hinge"), ...) {
  type <- match.arg(type)
  jp_by_cohort(object, model, function(m) {
    if (type == "hinge") {
      return(m$coef)
    }
    nseg <- m$k + 1L
    b <- c(as.vector(rbind(m$intercepts, m$slopes)),
           m$coef[m$extra_names])
    names(b) <- c(as.vector(rbind(paste("Intercept", seq_len(nseg)),
                                  paste("Slope", seq_len(nseg)))),
                  m$extra_names)
    b
  })
}

#' @rdname coef.joinpoint
#' @export
vcov.joinpoint <- function(object, model = "final", ...) {
  jp_by_cohort(object, model, jp_vcov)
}

jp_vcov <- function(m) {
  V <- m$vcov_gp
  nseg <- m$k + 1L
  nm <- as.vector(rbind(paste("Intercept", seq_len(nseg)),
                        paste("Slope", seq_len(nseg))))
  dimnames(V) <- rep(list(c(nm, m$extra_names)), 2L)
  V
}

#' @export
nobs.joinpoint <- function(object, ...) {
  sum(vapply(object$fits, function(f) {
    if (is.null(f)) 0L else length(f$x)
  }, integer(1)))
}

#' Predictions from a joinpoint fit
#'
#' Predictions include the effects of the covariates at their values in the
#' data (or in `newdata`). The fitted trend at the average of the
#' covariates, which the plots show, is the `modeled` column of
#' [as.data.frame.joinpoint()].
#'
#' @param object A `joinpoint` object.
#' @param newdata Optional data frame with the independent variable (and
#'   by-variables for multiple cohorts, and covariates of a fit with
#'   covariates). Defaults to the fitted data.
#' @param model `"final"` or a number of joinpoints.
#' @param scale `"response"` (original scale) or `"link"` (model scale).
#' @param ... Ignored.
#' @return A data frame with cohort keys, `x` and `fit`. With `newdata`, one
#'   row per row of `newdata`, in its order; rows whose by-variable values
#'   match no fitted cohort get a missing `fit`.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' predict(fit, newdata = data.frame(year = c(1950, 1990)))
#' @export
predict.joinpoint <- function(object, newdata = NULL, model = "final",
                              scale = c("response", "link"), ...) {
  scale <- match.arg(scale)
  xn <- object$settings$x
  cv <- object$settings$covariates
  # Cohort of each row of newdata, matched on the tuple of by-variable
  # values (missing or unknown keys match no cohort).
  if (!is.null(newdata)) {
    need <- c(xn, object$by, if (!is.null(cv)) all.vars(cv))
    if (!all(need %in% names(newdata))) {
      stop("`newdata` needs the columns ", paste(need, collapse = ", "),
           ".", call. = FALSE)
    }
    row_cohort <- jp_row_cohort(object, newdata)
  }
  out <- lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    if (is.null(f)) {
      return(NULL)
    }
    m <- jp_pick(f, model)
    Z <- f$covariates
    xv <- if (is.null(newdata)) {
      f$data$x
    } else {
      rows <- which(row_cohort %in% g)
      nd <- newdata[rows, , drop = FALSE]
      if (!is.null(cv)) {
        ci <- f$covariate_info
        mf <- stats::model.frame(ci$terms, nd, xlev = ci$xlev,
                                 na.action = stats::na.pass)
        Z <- stats::model.matrix(ci$terms, mf, contrasts.arg = ci$contrasts)
        Z <- sweep(Z[, names(ci$center), drop = FALSE], 2L, ci$center)
      }
      nd[[xn]] + object$settings$shift
    }
    if (!length(xv)) {
      return(NULL)
    }
    fit <- if (scale == "response") {
      jp_fitted_at(f, m, xv, Z)
    } else {
      jp_linear(m, xv, Z)
    }
    key <- object$cohorts[rep(g, length(xv)), , drop = FALSE]
    rownames(key) <- NULL
    res <- cbind(key, data.frame(x = xv, fit = fit))
    if (!is.null(newdata)) res$.row <- rows
    res
  })
  out <- do.call(rbind, out)
  if (is.null(newdata)) {
    return(out)
  }
  # One row per row of newdata, in its order.
  res <- newdata[object$by]
  res$x <- newdata[[xn]] + object$settings$shift
  res$fit <- rep(NA_real_, nrow(res))
  if (!is.null(out)) res$fit[out$.row] <- out$fit
  rownames(res) <- NULL
  res
}

# Display labels of cohorts g: their by-variable values joined by commas.
# Cohorts whose labels coincide (such as ("A, B", "C") and ("A", "B, C"))
# get their number appended, so that each label names one cohort in plots,
# legends and interactive graphics.
jp_cohort_label <- function(object, g) {
  if (is.null(object$by)) {
    return(rep("All", length(g)))
  }
  all <- do.call(paste, c(unname(lapply(object$cohorts, as.character)),
                          sep = ", "))
  out <- all[g]
  dup <- out %in% all[duplicated(all)]
  out[dup] <- paste0(out[dup], " [", g[dup], "]")
  out
}

# Cohort (row of object$cohorts) of each row of `d`, matched on the tuple of
# by-variable values; NA for missing or unknown keys.
jp_row_cohort <- function(object, d) {
  if (is.null(object$by)) {
    return(rep(1L, nrow(d)))
  }
  chr <- function(df) {
    as.data.frame(lapply(df[object$by], as.character),
                  stringsAsFactors = FALSE, optional = TRUE)
  }
  n <- nrow(d)
  id <- as.integer(jp_key_factor(rbind(chr(d), chr(object$cohorts))))
  match(id[seq_len(n)], id[n + seq_len(nrow(object$cohorts))])
}

# Cohort display label of each row of a result table.
jp_row_labels <- function(object, d) {
  jp_cohort_label(object, jp_row_cohort(object, d))
}

# Labels of the trend statistics: percent changes for log-linear models,
# absolute changes (slopes) for linear models.
jp_stat_names <- function(interval, log = TRUE, family = "gaussian") {
  ab <- toupper(substr(interval, 1L, 1L))
  if (family == "binomial") {
    list(apc = paste(interval, "Percent Change in the Odds"),
         apc_abbr = paste0(ab, "PC (odds)"),
         aapc = paste("Average", interval, "Percent Change in the Odds"),
         aapc_abbr = paste0("A", ab, "PC (odds)"))
  } else if (log) {
    list(apc = paste(interval, "Percent Change"), apc_abbr = paste0(ab, "PC"),
         aapc = paste("Average", interval, "Percent Change"),
         aapc_abbr = paste0("A", ab, "PC"))
  } else {
    list(apc = paste(interval, "Change"), apc_abbr = "Slope",
         aapc = paste("Average", interval, "Change"),
         aapc_abbr = paste0("A", ab, "C"))
  }
}

#' @export
print.joinpoint <- function(x, digits = 3, ...) {
  s <- x$settings
  nm <- jp_stat_names(s$interval, s$log, s$family)
  cat("Joinpoint regression (", switch(s$family,
    gaussian = paste0(if (s$log) "log-linear" else "linear", " model, ",
                      if (is.null(s$vcov)) paste(s$variance, "variance") else {
                        "supplied covariance matrix"
                      }, if (isTRUE(s$known_variance)) " (known)"),
    poisson = "Poisson regression, log link",
    binomial = "binomial regression, logit link"), ")\n", sep = "")
  cat("Model selection: ", toupper(s$method), "; confidence intervals: ",
      s$ci_method, if (s$ci_method == "empirical") {
        paste0(" (", jp_eq_support(s$control), " support)")
      }, "\n", sep = "")
  p <- jp_preset_text(s)
  if (!is.null(p)) {
    txt <- c(paste0("Published conventions of the NCI Joinpoint software",
                    if (length(p$used)) ": ", p$used),
             if (length(p$changed)) paste0("Changed in the call: ", p$changed))
    # Lines are not broken around the equal signs.
    txt <- strwrap(gsub(" = ", "\001", txt, fixed = TRUE), exdent = 2L)
    cat(gsub("\001", " = ", txt, fixed = TRUE), sep = "\n")
  }
  for (g in seq_along(x$fits)) {
    f <- x$fits[[g]]
    cat("\nCohort: ", jp_cohort_label(x, g), "\n", sep = "")
    if (is.null(f)) {
      cat("  not fitted\n")
      next
    }
    m <- jp_pick(f, "final")
    cat("  Joinpoints: ", m$k, if (m$k) {
      paste0(" (", paste(format(m$tau), collapse = ", "), ")")
    }, "\n", sep = "")
    a <- m$apc
    lab <- nm$apc_abbr
    for (i in seq_len(nrow(a))) {
      cat(sprintf("  %s-%s  %s = %s%s  [%s, %s]\n", format(a$start[i]),
                  format(a$end[i]), lab,
                  jp_fmt(a$estimate[i], digits),
                  if (a$significant[i]) "*" else " ",
                  jp_fmt(a$lower[i], digits),
                  jp_fmt(a$upper[i], digits)))
    }
    if (!is.null(m$aapc)) {
      for (i in seq_len(nrow(m$aapc))) {
        r <- m$aapc[i, ]
        cat(sprintf("  %s %s = %s%s  [%s, %s]\n", nm$aapc_abbr, r$range,
                    jp_fmt(r$estimate, digits),
                    if (r$significant) "*" else " ",
                    jp_fmt(r$lower, digits),
                    jp_fmt(r$upper, digits)))
      }
    }
    for (nt in f$notes) cat("  Note: ", nt, "\n", sep = "")
  }
  ctl <- s$control
  if (ctl$alpha_apc == ctl$alpha_aapc || is.null(aapc(x))) {
    cat("\n* Significantly different from zero at alpha = ",
        ctl$alpha_apc, ".\n", sep = "")
  } else {
    cat("\n* Significantly different from zero: ", nm$apc_abbr,
        " at alpha = ", ctl$alpha_apc, ", ", nm$aapc_abbr, " at alpha = ",
        ctl$alpha_aapc, ".\n", sep = "")
  }
  cat("Intervals are conditional on the selected number of joinpoints.\n")
  invisible(x)
}

#' @export
summary.joinpoint <- function(object, ...) {
  structure(list(
    object = object, apc = apc(object), aapc = aapc(object),
    joinpoints = joinpoints(object), selection = model_selection(object),
    estimates = model_estimates(object)
  ), class = "summary.joinpoint")
}

#' @export
print.summary.joinpoint <- function(x, ...) {
  print(x$object)
  cat("\nModel selection:\n")
  print(x$selection$criteria, digits = 4, row.names = FALSE)
  if (!is.null(x$selection$tests)) {
    cat(if (x$object$settings$method == "lrt") "\nMonte Carlo likelihood ratio tests:\n"
        else "\nPermutation tests:\n")
    print(x$selection$tests, digits = 4, row.names = FALSE)
  }
  cat("\nModel estimates:\n")
  print(x$estimates, digits = 4, row.names = FALSE)
  if (!is.null(x$joinpoints)) {
    cat("\nJoinpoints:\n")
    print(x$joinpoints, digits = 6, row.names = FALSE)
  }
  invisible(x)
}

#' Publication table of trends
#'
#' Formats the APCs of the segments (slopes for linear models) and the
#' AAPCs (AACs) of the final, or a given, model as a table of text with
#' estimates, confidence intervals and p values, ready for
#' `knitr::kable()` or other table packages. With `model = "all"`, the
#' columns `Model` (number of joinpoints) and `Final` identify the model of
#' each row. The result of [jp_project()] gives a table of the projected
#' values with their prediction intervals.
#'
#' @inheritParams apc
#' @param object A `joinpoint` object, or a projection from [jp_project()]
#'   (for which `model` and `aapc` are not used).
#' @param digits Decimals of estimates and confidence limits.
#' @param aapc Append the AAPC rows.
#' @return A data frame. The trend, period, estimates and p values are
#'   character columns; the by-variables keep their type and `Model` is a
#'   number.
#' @export
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 3, ci_method = "parametric")
#' jp_table(fit)
jp_table <- function(object, model = "final", digits = 2, aapc = TRUE) {
  if (inherits(object, "jp_projection")) {
    return(jp_projection_table(object, digits))
  }
  stopifnot(inherits(object, "joinpoint"))
  nm <- jp_stat_names(object$settings$interval, object$settings$log,
                      object$settings$family)
  pv <- function(p) ifelse(is.na(p), "", sub("^= ", "", jp_pformat(p)))
  est <- function(d) {
    paste0(jp_fmt(d$estimate, digits), ifelse(d$significant, "*", ""), " (",
           jp_fmt(d$lower, digits), ", ", jp_fmt(d$upper, digits), ")")
  }
  keys <- object$by
  # With every model, the number of joinpoints and the final model flag
  # identify the rows of each model.
  all_models <- identical(model, "all")
  id <- function(d) {
    if (all_models) {
      data.frame(Model = d$model, Final = ifelse(d$final, "Yes", ""),
                 check.names = FALSE)
    } else {
      data.frame(row.names = seq_len(nrow(d)))
    }
  }
  a <- apc(object, model)
  out <- data.frame(
    a[keys], id(a), Trend = paste("Segment", a$segment),
    Period = paste0(format(a$start), "-", format(a$end)),
    Estimate = est(a), p = pv(a$p_value), check.names = FALSE
  )
  if (aapc) {
    b <- aapc(object, model)
    # Without a range there is no AAPC, and the heading does not name one.
    aapc <- !is.null(b)
    if (aapc) {
      out <- rbind(out, data.frame(
        b[keys], id(b), Trend = nm$aapc_abbr,
        Period = paste0(format(b$start), "-", format(b$end)),
        Estimate = est(b), p = pv(b$p_value), check.names = FALSE
      ))
    }
  }
  ctl <- object$settings$control
  ci <- function(a) paste0(" (", 100 * (1 - a), "% CI)")
  first <- if (object$settings$log) nm$apc_abbr else "Slope"
  names(out)[names(out) == "Estimate"] <- if (!aapc) {
    paste0(first, ci(ctl$alpha_apc))
  } else if (ctl$alpha_apc == ctl$alpha_aapc) {
    paste0(first, " / ", nm$aapc_abbr, ci(ctl$alpha_apc))
  } else {
    paste0(first, ci(ctl$alpha_apc), " / ", nm$aapc_abbr, ci(ctl$alpha_aapc))
  }
  ord <- c(keys, if (all_models) "Model")
  if (length(ord)) out <- out[do.call(order, unname(out[ord])), ]
  rownames(out) <- NULL
  out
}

#' Jump and comparability ratio estimates
#'
#' For jump models (see the `jump` argument of [joinpoint()]), the estimated
#' jump on the log scale and the comparability ratio `exp(jump)` with
#' standard errors, confidence intervals and tests (null values 0 and 1).
#' For binomial fits the jump is on the logit scale and `exp(jump)` is an
#' odds ratio, labeled as such.
#'
#' A jump of 0 and a ratio of 1 are the same hypothesis: the ratio has the
#' test statistic and p value of the jump, and its limits are the
#' exponentiated limits of the jump, so the two rows always agree. The
#' standard error of the ratio is that of the delta method.
#'
#' For least squares fits with joinpoints the interval contains the values of
#' the jump that fit almost as well as the estimate when the joinpoints are
#' placed again for each value: those whose smallest residual sum of squares
#' is at most `1 + F / df` times the minimum, with `F` the `1 - alpha_jump`
#' quantile of the F distribution with 1 and `df` degrees of freedom and `df`
#' the observations less all coefficients and joinpoints (with
#' `known_variance = TRUE`, at most `F` above the minimum, with `variance_df`
#' degrees of freedom). The p value is that
#' of the same comparison at a jump of 0 and `test_statistic` its signed
#' square root, on the scale of a t statistic. Without joinpoints this is the
#' t interval and test of the regression coefficient. The standard error
#' takes the joinpoints as known; it is missing when a joinpoint lies next to
#' the coding change.
#'
#' Poisson and binomial fits, with or without joinpoints, do the same with the
#' deviance: the interval contains the values of the jump whose smallest
#' deviance over the placements exceeds the minimum by at most the
#' `1 - alpha_jump` quantile of the chi-square distribution with 1 degree of
#' freedom, or by the dispersion times `F` when it is estimated
#' (`overdispersion = TRUE`; `df` is then that of the dispersion). The standard
#' error allows for joinpoints away from the coding change by a separate line
#' in every segment, and is missing when a joinpoint lies next to the change.
#' The interval is not symmetric about the estimate and does not use the
#' standard error.
#'
#' With joinpoints the values that fit well enough can form two ranges, one for
#' each of two placements. The interval then runs from the lowest to the
#' highest, and can contain 0 although the p value is below `alpha_jump`.
#'
#' A limit is infinite when the data do not bound the jump on that side: with
#' no events before or after the coding change, or when joinpoints on both
#' sides of the change can take the place of the jump. [joinpoint()] warns
#' when this happens in the selected model.
#'
#' `confounded` is `TRUE` when the parametric interval of a joinpoint
#' (at the level `alpha_joinpoint`) reaches the observations on either side
#' of the coding change. A change of slope there can stand for part of the
#' jump, with the same or almost the same fitted values: with yearly data,
#' moving a joinpoint from the last year of the old coding to the first year
#' of the new coding is offset exactly by the jump. The estimate then depends
#' on where the joinpoint is placed and should not be reported by itself. The
#' interval covers the possible placements. A ratio from another source, such
#' as a bridge coding study (`comparability_ratio`), avoids the problem.
#' [joinpoint()] warns when this happens in the selected model.
#'
#' For comparability ratio models the table shows the supplied ratio with a
#' normal test against 1, `(ratio - 1) / sqrt(cr_variance)`, and the interval
#' `ratio -/+ z sqrt(cr_variance)`. They describe the supplied values only,
#' not the fit, and are missing when `cr_variance` is 0.
#'
#' The confidence level is set by `alpha_jump` in [jp_control()].
#'
#' @inheritParams apc
#' @return A data frame, or `NULL` when the model has neither a jump nor a
#'   comparability ratio.
#' @examples
#' heart <- subset(us_mortality, cause == "Heart Disease" & year >= 1950)
#' fit <- joinpoint(heart, year, rate, kmax = 2, jump = 1978,
#'                  ci_method = "parametric")
#' jump_estimates(fit)
#'
#' # A ratio from a bridge coding study (values for illustration).
#' fit_cr <- joinpoint(heart, year, rate, kmax = 2, jump = 1978,
#'                     comparability_ratio = 1.03, cr_variance = 0.01^2,
#'                     ci_method = "parametric")
#' jump_estimates(fit_cr)
#' @export
jump_estimates <- function(object, model = "final") {
  stopifnot(inherits(object, "joinpoint"))
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      if (is.null(mm$jump_table)) NULL else {
        mm$ci_method <- "parametric"
        cbind(jp_model_cols(f, mm), mm$jump_table)
      }
    }))
  }, model)
}

# p values with three decimals, never shown as zero.
jp_pformat <- function(p) {
  ifelse(p < 0.001, "< 0.001", paste("=", formatC(p, digits = 3, format = "f")))
}
