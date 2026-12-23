# Yearly estimates from multiply imputed records, pooled into one series.

#' Pool yearly estimates over multiple imputations
#'
#' When values of individual records are missing and were multiply imputed,
#' every completed data set gives its own series of yearly estimates.
#' `jp_pool()` combines them into one series by Rubin's rules, with standard
#' errors that include the uncertainty of the imputation, ready for one
#' joinpoint model.
#'
#' For a year with estimates `q_1, ..., q_m` on the scale of the model (their
#' logarithms unless `log = FALSE`), the pooled estimate is their mean. Its
#' variance is `W + (1 + 1/m) B`, where `W` is the mean of the `m` sampling
#' variances and `B` the variance of the estimates between the imputations
#' (Rubin 1987).
#'
#' **Covariance between years.** Estimates that share people have a covariance
#' (`vcov`), which is averaged in the same way as the variances. In addition,
#' one imputation model for all years makes the imputation errors of the years
#' similar: a coefficient that is a little too high in one imputation raises
#' many years at once. The covariance `B` between years is therefore included. It
#' is known only roughly from a few imputations, so its correlations are drawn
#' towards their average within the series, with weight years / (m - 1), at
#' most 1. A negative average counts as zero, because imputation errors of
#' different years are rarely negatively correlated. If every year was imputed
#' on its own, `independent = TRUE` leaves them out.
#'
#' **Why pool before the model is fitted.** The models of the single
#' imputations have joinpoints in different years, or different numbers of
#' them. Averaging their APCs, or their joinpoints, mixes trends of
#' different periods. The pooled series has one model with one set of
#' joinpoints.
#'
#' **Not for missing years.** Imputing the yearly series itself is not
#' supported. [joinpoint()] fits series with gaps, so years without data are
#' simply left out. An imputed year would add no information, and an
#' imputation from a smooth trend would hide a joinpoint. For the same reason
#' the imputation model for the records should contain the year as a factor,
#' or be fitted separately by year: a model linear in the year pulls the
#' imputed values towards a straight line.
#'
#' By default [joinpoint()] uses the pooled standard errors as relative
#' weights and estimates the size of the errors from the scatter around the
#' trend, which contains the imputation error of each year. With
#' `known_variance = TRUE` the pooled variances are used as they are, with the
#' degrees of freedom of Rubin's rules for the average year, combined with
#' those of the survey design if known (Barnard and Rubin 1999).
#'
#' @param object One of
#'   * a list with the yearly estimates of every imputation: data frames with
#'     the same years, or results of [jp_survey()];
#'   * a `mids` object of the mice package or an `imputationList` of the
#'     mitools package, together with `fun`.
#' @param x,y,se Columns of the time variable, the estimate and its standard
#'   error (bare or quoted). Not needed for results of [jp_survey()].
#' @param by Optional character vector of by-variables defining several
#'   series.
#' @param fun Function that calculates the yearly estimates from one completed
#'   data set and returns them as a data frame or by [jp_survey()].
#' @param vcov Optional list with the covariance matrix of the estimates of
#'   every imputation, rows and columns as the rows of the data frames.
#'   Results of [jp_survey()] bring their own.
#' @param independent `TRUE` if the values of each year were imputed separately,
#'   so that the imputation errors of different years are independent.
#' @param log Pool the logarithms of the estimates, for the log-linear model
#'   (`TRUE`, default), or the estimates themselves for the linear model.
#'   Results of [jp_survey()] are pooled on their own scale.
#' @return A data frame of class `jp_estimates` with the by-variables, the
#'   time variable, the pooled `estimate` and `se` and
#'   `imputation_share`, the share of the variance that is due to the missing
#'   values. Pass it to [joinpoint()] as `data`; no columns need to be named.
#' @references
#' Rubin DB (1987). Multiple Imputation for Nonresponse in Surveys. Wiley,
#' New York. \doi{10.1002/9780470316696}
#'
#' Barnard J, Rubin DB (1999). Small-sample degrees of freedom with multiple
#' imputation. Biometrika 86:948-955. \doi{10.1093/biomet/86.4.948}
#' @seealso [jp_survey()], [joinpoint()]
#' @export
#' @examples
#' # Smoking in yearly samples of 400 people; the answer is missing for some.
#' set.seed(1)
#' d <- data.frame(year = rep(2011:2020, each = 400))
#' d$smoker <- rbinom(nrow(d), 1, 0.30 * 0.96^(d$year - 2011))
#' d$smoker[runif(nrow(d)) < 0.25] <- NA
#'
#' # Ten imputations: observed answers drawn within each year, from a
#' # bootstrap sample of them so that their uncertainty is included.
#' impute <- function(v) {
#'   seen <- sample(v[!is.na(v)], replace = TRUE)
#'   v[is.na(v)] <- sample(seen, sum(is.na(v)), replace = TRUE)
#'   v
#' }
#' yearly <- function(d) {
#'   p <- tapply(d$smoker, d$year, mean)
#'   data.frame(year = as.numeric(names(p)), p = as.vector(p),
#'              se = as.vector(sqrt(p * (1 - p) / 400)))
#' }
#' estimates <- lapply(1:10, function(i) {
#'   yearly(transform(d, smoker = ave(smoker, year, FUN = impute)))
#' })
#' pooled <- jp_pool(estimates, year, p, se)
#' pooled
#' joinpoint(pooled, kmax = 1, ci_method = "parametric")
jp_pool <- function(object, x, y, se, by = NULL, fun = NULL, vcov = NULL,
                    independent = FALSE, log = TRUE) {
  flag <- function(v) isTRUE(v) || isFALSE(v)
  if (!flag(log) || !flag(independent)) {
    stop("`log` and `independent` must be TRUE or FALSE.", call. = FALSE)
  }
  records <- jp_completed(object)
  if (is.null(records)) {
    if (!is.null(fun)) {
      stop("`fun` is for `mids` and `imputationList` objects; `object` is a ",
           "list of yearly estimates.", call. = FALSE)
    }
    tabs <- object
  } else {
    if (!is.function(fun)) {
      stop("`fun` is needed: a function that calculates the yearly ",
           "estimates and their standard errors from the completed records ",
           "of one imputation. ", jp_no_series, call. = FALSE)
    }
    tabs <- jp_warn_once(lapply(records, fun))
  }
  if (!is.list(tabs) || is.data.frame(tabs) || length(tabs) < 2L ||
      !all(vapply(tabs, is.data.frame, logical(1)))) {
    stop("Pooling needs the yearly estimates of at least two imputations, ",
         "as a list of data frames.", call. = FALSE)
  }
  tabs <- unname(tabs)
  first <- tabs[[1L]]
  est <- vapply(tabs, inherits, logical(1), what = "jp_estimates")
  if (all(est)) {
    if (!is.null(vcov)) {
      stop("Results of jp_survey() bring their own covariance; leave `vcov` ",
           "out.", call. = FALSE)
    }
    jp <- attr(first, "jp")
    jp_check_same_kind(tabs)
    lapply(tabs, jp_check_estimates)
    vcov <- lapply(tabs, attr, "vcov")
    df <- min(unlist(lapply(tabs, function(d) attr(d, "jp")$df)), Inf)
    cols <- c(jp$x, "estimate", "se")
    tabs <- lapply(tabs, jp_plain_estimates)
  } else if (any(est)) {
    stop("All imputations must give the same kind of result.", call. = FALSE)
  } else {
    if (missing(x) || missing(y) || missing(se)) {
      stop("Name the columns `x`, `y` and `se`. Pooling needs the standard ",
           "error of every estimate. ", jp_no_series, call. = FALSE)
    }
    cols <- c(jp_col(substitute(x), first, "x"),
              jp_col(substitute(y), first, "y"),
              jp_col(substitute(se), first, "se"))
    jp <- list(x = cols[1L], by = if (is.null(by)) character(0) else {
      jp_col(by, first, "by")
    }, log = log, type = if (log) "rate" else "other")
    df <- Inf
    if (is.null(vcov)) vcov <- vector("list", length(tabs))
    if (!is.list(vcov) || length(vcov) != length(tabs)) {
      stop("`vcov` must be a list with one matrix for each imputation.",
           call. = FALSE)
    }
  }
  keys <- c(jp$by, jp$x)
  jp_check_not_series(records, keys)
  first <- tabs[[1L]]
  m <- length(tabs)
  n <- nrow(first)
  id <- lapply(tabs, function(d) {
    if (!all(c(keys, cols) %in% names(d))) {
      stop("All imputations must have the same columns.", call. = FALSE)
    }
    gone <- keys[vapply(d[keys], anyNA, logical(1))]
    if (length(gone)) {
      stop("Missing values in ", toString(gone), ": every estimate needs its ",
           "time and by-variables. Leave these rows out or name the group.",
           call. = FALSE)
    }
    do.call(paste, c(unname(lapply(d[keys], as.character)), sep = "\r"))
  })
  if (anyDuplicated(id[[1L]])) {
    stop("Each year must occur once in every series; are by-variables ",
         "missing?", call. = FALSE)
  }
  same <- vapply(id, function(k) length(k) == n && setequal(k, id[[1L]]), NA)
  if (!all(same)) {
    stop("All imputations must have estimates for the same years.",
         call. = FALSE)
  }
  Q <- matrix(0, n, m)
  W <- matrix(0, n, n)
  for (i in seq_len(m)) {
    o <- match(id[[1L]], id[[i]])
    q <- tabs[[i]][[cols[2L]]][o]
    s <- tabs[[i]][[cols[3L]]][o]
    if (!all(is.finite(q)) || !all(is.finite(s)) || any(s <= 0)) {
      stop("Every estimate needs a finite value and a positive standard ",
           "error.", call. = FALSE)
    }
    V <- vcov[[i]]
    if (is.null(V)) {
      V <- diag(s^2, n)
    } else {
      jp_check_estimates_cov(V, tabs[[i]][[cols[3L]]])
      V <- unname(V)[o, o, drop = FALSE]
    }
    if (jp$log) {
      if (any(q <= 0)) {
        stop("The log transformation requires positive estimates.",
             call. = FALSE)
      }
      V <- V / outer(q, q)
      q <- base::log(q)
    }
    Q[, i] <- q
    W <- W + V / m
  }
  r <- jp_rubin(Q, W, jp_key_factor(first[jp$by]), independent, df)
  q <- r$estimate
  total <- r$total
  if (jp$log) {
    q <- exp(q)
    total <- total * outer(q, q)
  }
  time <- first[[jp$x]]
  if (!is.numeric(time)) time <- as.numeric(as.character(time))
  out <- jp_estimates(first[jp$by], jp$x, time, q, sqrt(diag(total)), total,
                      r$df)
  out$imputation_share <- r$share
  attr(out, "jp")[c("log", "type")] <- jp[c("log", "type")]
  if (all(r$share == 0)) {
    message("The estimates are the same in all imputations.")
  }
  out
}

# Rubin's rules for the estimates `Q` (rows are years, columns imputations)
# with mean sampling covariance `W`. The covariance between imputations is
# used within each `series`. `df` are the degrees of freedom of the sampling
# variances; the result combines them with those of the imputations (Barnard
# and Rubin 1999) for the average relative increase in variance.
jp_rubin <- function(Q, W, series, independent, df = Inf) {
  m <- ncol(Q)
  B <- matrix(0, nrow(Q), nrow(Q))
  for (i in split(seq_len(nrow(Q)), series, drop = TRUE)) {
    b <- stats::cov(t(Q[i, , drop = FALSE]))
    B[i, i] <- if (independent) diag(diag(b), length(i)) else {
      jp_shrink_cor(b, length(i) / (m - 1))
    }
  }
  B <- (1 + 1 / m) * B
  total <- W + B
  r <- mean(diag(B) / diag(W))
  if (r > 0) {
    lambda <- r / (1 + r)
    obs <- if (is.finite(df)) (df + 1) / (df + 3) * df * (1 - lambda) else Inf
    df <- 1 / (lambda^2 / (m - 1) + 1 / obs)
  }
  list(estimate = rowMeans(Q), total = total, share = diag(B) / diag(total),
       df = max(df, 1))
}

# Results of jp_survey() can be pooled when they are estimates of the same
# quantity: one scale, one time variable and the same by-variables.
jp_check_same_kind <- function(tabs) {
  kind <- lapply(tabs, function(d) {
    jp <- attr(d, "jp")
    list(scale = jp[c("log", "type")], keys = list(jp$x, sort(jp$by)))
  })
  same <- function(part) {
    length(unique(lapply(kind, `[[`, part))) == 1L
  }
  if (!same("scale")) {
    stop("The estimates of the imputations are on different scales; use the ",
         "same `scale` (\"response\" or \"logit\") for all of them.",
         call. = FALSE)
  }
  if (!same("keys")) {
    stop("The estimates of the imputations have different time or ",
         "by-variables.", call. = FALSE)
  }
}

jp_no_series <- paste(
  "Years without data need no imputation: joinpoint() fits series with gaps,",
  "so leave them out."
)

# Completed data sets of an object with imputations of records; NULL for
# anything else.
jp_completed <- function(object) {
  if (inherits(object, "mids")) {
    if (!requireNamespace("mice", quietly = TRUE)) {
      stop("Package mice is needed to complete a `mids` object.",
           call. = FALSE)
    }
    return(lapply(seq_len(object$m), function(i) mice::complete(object, i)))
  }
  if (inherits(object, "imputationList")) object$imputations
}

# Records with one row per year are the yearly series.
jp_check_not_series <- function(records, keys) {
  d <- records[[1L]]
  if (is.data.frame(d) && all(keys %in% names(d)) &&
      !anyDuplicated(as.data.frame(d)[keys])) {
    stop("The imputed data have one row per year: they are the yearly ",
         "series, not individual records. ", jp_no_series, call. = FALSE)
  }
}

# Gives each different warning or message of repeated calculations once.
jp_warn_once <- function(expr) {
  seen <- character(0)
  once <- function(restart) {
    function(cnd) {
      if (conditionMessage(cnd) %in% seen) invokeRestart(restart)
      seen <<- c(seen, conditionMessage(cnd))
    }
  }
  withCallingHandlers(expr, warning = once("muffleWarning"),
                      message = once("muffleMessage"))
}
