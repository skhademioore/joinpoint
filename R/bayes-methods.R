# Results of Bayesian joinpoint models.

# Collects a table over the series, with their keys.
jp_bayes_collect <- function(object, fun) {
  out <- lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    tab <- if (!is.null(f)) fun(f, object$settings)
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

# Numbers of joinpoints asked for with `model`; "average" is NULL.
jp_bayes_numbers <- function(f, model, average = TRUE) {
  if (identical(model, "average") && average) {
    return(NULL)
  }
  if (identical(model, "final")) {
    return(f$k_selected)
  }
  if (identical(model, "all")) {
    return(which(f$models > 0L) - 1L)
  }
  if (!(is.numeric(model) && length(model) == 1L && model %in% 0:f$kmax &&
        f$models[model + 1L] > 0L)) {
    stop("`model` must be ", if (average) "\"average\", ",
         "\"final\", \"all\" or a number of joinpoints in the model.",
         call. = FALSE)
  }
  as.integer(model)
}

# Posterior median, equal-tailed limits and probability of an increase of
# each column of draws. Fewer than 100 draws give no summary.
jp_bayes_summary <- function(v, alpha, pct = FALSE, type = 7) {
  v <- as.matrix(v)
  if (nrow(v) < 100L) {
    na <- rep(NA_real_, ncol(v))
    return(data.frame(estimate = na, lower = na, upper = na,
                      prob_increase = na))
  }
  q <- apply(v, 2L, stats::quantile, c(0.5, alpha / 2, 1 - alpha / 2),
             names = FALSE, type = type)
  up <- colMeans(v > 0)
  if (pct) q <- 100 * expm1(q)
  data.frame(estimate = q[1L, ], lower = q[2L, ], upper = q[3L, ],
             prob_increase = up)
}

# Posterior median and limits (rows) of each column of draws, for figures and
# predictions; missing with fewer than 100 draws or with missing draws.
jp_bayes_band <- function(v, level) {
  a <- (1 - level) / 2
  apply(v, 2L, function(z) {
    if (length(z) < 100L || anyNA(z)) return(rep(NA_real_, 3L))
    stats::quantile(z, c(0.5, a, 1 - a), names = FALSE)
  })
}

# Seed of the random errors of predicted observations. The seed of the fit
# itself has drawn the coefficients: with the same stream the errors would
# repeat their random numbers.
jp_bayes_error_seed <- function(seed) {
  jp_with_seed(seed, sample.int(.Machine$integer.max, 1L))
}

jp_bayes_model_cols <- function(f, k) {
  if (is.null(k)) {
    return(data.frame(model = "average", probability = 1,
                      draws = length(f$draws$k)))
  }
  data.frame(model = as.character(k), probability = f$probability[k + 1L],
             draws = sum(f$draws$k == k))
}

jp_bayes_ranges <- function(f, ctl, ranges = NULL) {
  if (is.null(ranges)) {
    jp_aapc_ranges(f$data$x, f$data$included, ctl$aapc_full, ctl$aapc_last,
                   ctl$aapc_ranges)
  } else {
    jp_aapc_ranges(f$data$x, f$data$included, FALSE, NULL, ranges)
  }
}

jp_bayes_aapc <- function(f, s, ranges, k) {
  if (!length(ranges)) {
    return(NULL)
  }
  rows <- if (is.null(k)) seq_along(f$draws$k) else which(f$draws$k == k)
  ends <- do.call(rbind, ranges)
  a <- jp_bayes_link(f, ends[, 1L], rows)
  b <- jp_bayes_link(f, ends[, 2L], rows)
  sl <- sweep(b - a, 2L, ends[, 2L] - ends[, 1L], "/")
  data.frame(jp_bayes_model_cols(f, k), range = names(ranges),
             start = ends[, 1L], end = ends[, 2L],
             jp_bayes_summary(sl, s$control$alpha_aapc, s$log),
             row.names = NULL)
}

#' Results of a Bayesian joinpoint model
#'
#' `aapc()` returns the average annual percent change, `apc()` the change of
#' each segment or of each year, `joinpoints()` the joinpoint locations or
#' the probability of a joinpoint at each time point, and `model_selection()`
#' the posterior probabilities of the number of joinpoints.
#'
#' Estimates are posterior medians, the limits are equal-tailed credible
#' intervals with the levels of [jp_control()] (95% by default), and
#' `prob_increase` is the posterior probability of an increase. `probability`
#' is the posterior probability of the number of joinpoints a row is for, and
#' `draws` the number of posterior draws behind it. Fewer than 100 draws
#' give no estimate.
#'
#' With `model = "average"` a result allows for the uncertain number of
#' joinpoints. Segments and joinpoint locations exist only for a given
#' number; their intervals are conditional on it. A second joinpoint of the
#' model with two joinpoints is not the second joinpoint of the model with
#' three. The limits of a location are candidate positions of the grid.
#'
#' For linear models (`log = FALSE`) all changes are slopes, for binomial
#' models percent changes of the odds.
#'
#' @param object A `jp_bayes` object.
#' @param type For `apc()`, `"segment"` or `"yearly"`: the change from each
#'   observation to the next. For `joinpoints()`, `"location"` or
#'   `"probability"`: the probability of a joinpoint at every candidate
#'   position, averaged over the number.
#' @param model `"average"` over the number of joinpoints, `"final"` for the
#'   most probable number, a number, or `"all"` for every number. The default
#'   of `apc()` is `"final"` for segments and `"average"` for years.
#' @param ranges Optional list of `c(start, end)` ranges for the AAPC,
#'   clipped to the included data.
#' @param ... Not used.
#' @return A data frame with the by-variables first. `model_selection()`
#'   gives a list with the data frame `criteria`: `joinpoints`, the number of
#'   `placements`, `prior` and posterior `probability`, `bayes_factor`
#'   against the most probable number, and `selected`.
#' @seealso [jp_bayes()], [jp_sensitivity()]
#' @name apc.jp_bayes
#' @examples
#' # A stored fit, so that the example runs without Stan
#' fit <- readRDS(system.file("extdata", "bayes_cancer.rds",
#'                            package = "joinpoint"))
#' model_selection(fit)$criteria
#' aapc(fit, ranges = c(1990, 1998))
#' apc(fit)
#' apc(fit, type = "yearly")
#' joinpoints(fit, model = "all")
#' joinpoints(fit, type = "probability")
NULL

#' @rdname apc.jp_bayes
#' @export
apc.jp_bayes <- function(object, model = NULL,
                         type = c("segment", "yearly"), ...) {
  jp_no_dots(...)
  type <- match.arg(type)
  model <- model %||% if (type == "segment") "final" else "average"
  jp_bayes_collect(object, function(f, s) {
    ks <- jp_bayes_numbers(f, model, type == "yearly")
    one <- function(k) {
      rows <- if (is.null(k)) seq_along(f$draws$k) else which(f$draws$k == k)
      if (type == "yearly") {
        r <- lapply(seq_len(f$n - 1L), function(i) f$x[i + 0:1])
        names(r) <- rep("", length(r))
        s$control$alpha_aapc <- s$control$alpha_apc
        a <- jp_bayes_aapc(f, s, r, k)
        return(a[names(a) != "range"])
      }
      b <- jp_bayes_slopes(f, rows)[, seq_len(k + 1L), drop = FALSE]
      # Median locations as the limits of the segments.
      tau <- jp_bayes_tau(f, rows, k)
      mid <- if (nrow(tau) >= 100L) {
        apply(tau, 2L, stats::quantile, 0.5, type = 1, names = FALSE)
      } else {
        rep(NA_real_, k)
      }
      data.frame(jp_bayes_model_cols(f, k), segment = seq_len(k + 1L),
                 start = c(f$x[1L], mid), end = c(mid, f$x[f$n]),
                 jp_bayes_summary(b, s$control$alpha_apc, s$log),
                 row.names = NULL)
    }
    if (is.null(ks)) one(NULL) else do.call(rbind, lapply(ks, one))
  })
}

# Joinpoint locations of the draws with k joinpoints.
jp_bayes_tau <- function(f, rows, k) {
  matrix(f$basis$cand[f$draws$at[rows, seq_len(k)]], length(rows), k)
}

#' @rdname apc.jp_bayes
#' @export
aapc.jp_bayes <- function(object, model = "average", ranges = NULL, ...) {
  jp_no_dots(...)
  if (!is.null(ranges) && !is.list(ranges)) ranges <- list(ranges)
  jp_bayes_collect(object, function(f, s) {
    r <- jp_bayes_ranges(f, s$control, ranges)
    ks <- jp_bayes_numbers(f, model)
    if (is.null(ks)) {
      jp_bayes_aapc(f, s, r, NULL)
    } else {
      do.call(rbind, lapply(ks, function(k) jp_bayes_aapc(f, s, r, k)))
    }
  })
}

#' @rdname apc.jp_bayes
#' @export
joinpoints.jp_bayes <- function(object, model = "final",
                                type = c("location", "probability"), ...) {
  jp_no_dots(...)
  type <- match.arg(type)
  if (type == "probability") {
    if (!missing(model) && !identical(model, "average")) {
      stop("The probability of a joinpoint at each position is averaged ",
           "over the number of joinpoints; leave out `model`.", call. = FALSE)
    }
    return(jp_bayes_collect(object, function(f, s) {
      data.frame(x = f$basis$cand, probability = f$p_at)
    }))
  }
  jp_bayes_collect(object, function(f, s) {
    do.call(rbind, lapply(jp_bayes_numbers(f, model, FALSE), function(k) {
      if (k == 0L) return(NULL)
      tau <- jp_bayes_tau(f, which(f$draws$k == k), k)
      q <- jp_bayes_summary(tau, s$control$alpha_joinpoint, type = 1)
      data.frame(jp_bayes_model_cols(f, k), joinpoint = seq_len(k), q[1:3],
                 row.names = NULL)
    }))
  })
}

#' @rdname apc.jp_bayes
#' @export
model_selection.jp_bayes <- function(object, ...) {
  jp_no_dots(...)
  list(criteria = jp_bayes_collect(object, function(f, s) {
    i <- f$k_selected + 1L
    odds <- f$probability / f$p_prior
    data.frame(joinpoints = 0:f$kmax, placements = f$models,
               prior = f$p_prior, probability = f$probability,
               bayes_factor = ifelse(f$p_prior > 0, odds / odds[i], NA_real_),
               selected = 0:f$kmax == f$k_selected)
  }))
}

# The prior in words, for one series.
jp_bayes_prior_text <- function(f, s) {
  num <- function(v) format(signif(v, 3))
  unit <- s$prior$per %||% 1
  c(
    paste0("change of slope SD ", num(f$prior$shown[1L]),
           if (s$log) " percentage points" else " units of the response",
           if (unit != 1) paste0(" per ", format(unit), " units of x"),
           if (!s$log && is.null(s$prior$change)) " (from the data)"),
    paste0("number of joinpoints ", if (is.character(s$prior$joinpoints)) {
      if (s$prior$joinpoints == "poisson") "Poisson(1)" else "uniform"
    } else {
      "as given"
    }, ", at most ", f$kmax)
  )
}

#' @export
print.jp_bayes <- function(x, digits = 2, ...) {
  s <- x$settings
  nm <- jp_stat_names(s$interval, s$log, if (s$family == "negbin") "poisson" else s$family)
  cat("Bayesian joinpoint regression (", switch(s$family,
    gaussian = paste0(
      if (s$log) "log-linear" else "linear", " model, ",
      if (s$known_variance) "known standard errors" else {
        paste(s$variance, "variance")
      },
      if (!identical(s$autocorrelation, 0)) ", autocorrelated errors"
    ),
    poisson = "Poisson counts, log link", negbin =
      "negative binomial counts, log link",
    binomial = "binomial counts, logit link"
  ), "), ", s$sampler$backend, "\n", sep = "")
  lim <- function(r) {
    paste0(jp_fmt(r$estimate, digits), "  [", jp_fmt(r$lower, digits), ", ",
           jp_fmt(r$upper, digits), "]")
  }
  for (g in seq_along(x$fits)) {
    f <- x$fits[[g]]
    cat("\nCohort: ", jp_cohort_label(x, g), "\n", sep = "")
    if (is.null(f)) {
      cat("  not fitted\n")
      next
    }
    one <- x
    one$fits <- x$fits[g]
    one$cohorts <- x$cohorts[g, , drop = FALSE]
    cat("  Prior: ", paste(jp_bayes_prior_text(f, s), collapse = "; "), "\n",
        sep = "")
    p <- f$probability
    cat("  Probability of the number of joinpoints:\n    ",
        paste0(0:f$kmax, ": ", jp_fmt(p, 2), collapse = "   "), "\n", sep = "")
    cat("  Averaged over the number of joinpoints:\n")
    a <- aapc(one)
    for (i in seq_len(NROW(a))) {
      cat("    ", nm$aapc_abbr, " ", a$range[i], " = ", lim(a[i, ]), "\n",
          sep = "")
    }
    k <- f$k_selected
    cat("  Given the most probable number, ", k, " (probability ",
        jp_fmt(p[k + 1L], 2), "):\n", sep = "")
    j <- joinpoints(one)
    for (i in seq_len(NROW(j))) {
      cat("    joinpoint ", i, " at ", format(j$estimate[i]), "  [",
          format(j$lower[i]), ", ", format(j$upper[i]), "]\n", sep = "")
    }
    b <- apc(one)
    for (i in seq_len(NROW(b))) {
      cat("    ", format(b$start[i]), "-", format(b$end[i]), "  ",
          nm$apc_abbr, " = ", lim(b[i, ]), "\n", sep = "")
    }
    for (nt in f$diagnostics$notes) cat("  WARNING: ", nt, "\n", sep = "")
  }
  ctl <- s$control
  lev <- unique(c(ctl$alpha_aapc, ctl$alpha_apc, ctl$alpha_joinpoint))
  cat("\nPosterior medians and ", paste0(format(100 * (1 - lev)), "%",
                                         collapse = "/"),
      " credible intervals. The probabilities depend on the prior;\n",
      "see jp_sensitivity().\n", sep = "")
  invisible(x)
}

#' @export
summary.jp_bayes <- function(object, ...) {
  structure(list(
    object = object, selection = model_selection(object)$criteria,
    apc = apc(object, "all"), joinpoints = joinpoints(object, "all"),
    diagnostics = jp_bayes_collect(object, function(f, s) f$diagnostics$table)
  ), class = "summary.jp_bayes")
}

#' @export
print.summary.jp_bayes <- function(x, ...) {
  print(x$object)
  cat("\nNumber of joinpoints:\n")
  print(x$selection, digits = 3, row.names = FALSE)
  cat("\nSegments given each number:\n")
  print(x$apc, digits = 3, row.names = FALSE)
  if (!is.null(x$joinpoints)) {
    cat("\nJoinpoints given each number:\n")
    print(x$joinpoints, digits = 6, row.names = FALSE)
  }
  cat("\nConvergence:\n")
  print(x$diagnostics, digits = 4, row.names = FALSE)
  invisible(x)
}

#' @export
nobs.jp_bayes <- function(object, ...) {
  sum(vapply(object$fits, function(f) if (is.null(f)) 0L else f$n,
             integer(1)))
}

# Rows of draws used for `model` (one number or the average).
jp_bayes_rows <- function(f, model) {
  k <- jp_bayes_numbers(f, model)
  if (length(k) > 1L) {
    stop("Choose one number of joinpoints or \"average\".", call. = FALSE)
  }
  if (is.null(k)) seq_along(f$draws$k) else which(f$draws$k == k)
}

#' Predictions from a Bayesian joinpoint model
#'
#' The posterior of the trend at given time points, or of new observations,
#' averaged over the number of joinpoints by default.
#'
#' Beyond the data the last segment is continued; joinpoints after the last
#' observation are not considered, so the limits are too narrow there.
#' Predicted observations of autocorrelated series use the residual variance
#' and not the last residuals.
#'
#' @param object,x A `jp_bayes` object.
#' @param newdata Optional data frame with the independent variable and the
#'   by-variables. `interval = "prediction"` also needs the standard errors
#'   (if the fit has them) or the populations. Defaults to the data of the
#'   fit.
#' @param interval `"trend"` for the fitted trend, `"prediction"` for new
#'   observations.
#' @param model `"average"`, `"final"` or a number of joinpoints.
#' @param scale `"response"` or, for the trend, `"link"` (model scale).
#' @param level Probability of the interval.
#' @param row.names,optional Ignored.
#' @param ... Not used.
#' @return A data frame with the by-variables, `x`, `fit` (posterior median),
#'   `lower` and `upper`, missing with fewer than 100 draws; for `as.data.frame()` the observed values and the
#'   trend of every observation.
#' @export
#' @examples
#' # A stored fit, so that the example runs without Stan
#' fit <- readRDS(system.file("extdata", "bayes_cancer.rds",
#'                            package = "joinpoint"))
#' predict(fit, data.frame(year = 1999:2001), interval = "prediction")
predict.jp_bayes <- function(object, newdata = NULL,
                             interval = c("trend", "prediction"),
                             model = "average",
                             scale = c("response", "link"), level = 0.95,
                             ...) {
  jp_no_dots(...)
  interval <- match.arg(interval)
  scale <- match.arg(scale)
  s <- object$settings
  if (interval == "prediction" && scale == "link") {
    stop("Predicted observations are on the scale of the response.",
         call. = FALSE)
  }
  if (!(is.numeric(level) && length(level) == 1L &&
        isTRUE(level > 0 && level < 1))) {
    stop("`level` must lie between 0 and 1.", call. = FALSE)
  }
  use_se <- s$family == "gaussian" && s$variance == "se"
  use_pop <- s$family != "gaussian"
  if (!is.null(newdata)) {
    need <- c(s$x, object$by, if (interval == "prediction") {
      c(if (use_se) s$se %||% NA, if (use_pop) s$population)
    })
    if (anyNA(need)) {
      stop("The standard errors of this fit were calculated from counts; ",
           "predicted observations are available for its own data only.",
           call. = FALSE)
    }
    if (!all(need %in% names(newdata))) {
      stop("`newdata` needs the columns ", toString(need), ".", call. = FALSE)
    }
    cohort <- jp_row_cohort(object, newdata)
  }
  out <- lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    if (is.null(f)) {
      return(NULL)
    }
    rows <- if (is.null(newdata)) seq_len(nrow(f$data)) else which(cohort %in% g)
    if (!length(rows)) {
      return(NULL)
    }
    at <- if (is.null(newdata)) f$data$x else newdata[[s$x]][rows] + s$shift
    dr <- jp_bayes_rows(f, model)
    v <- jp_bayes_link(f, at, dr)
    if (interval == "prediction") {
      new <- if (is.null(newdata)) {
        f$data[c("se", "population")]
      } else {
        list(se = if (use_se) newdata[[s$se]][rows],
             population = if (use_pop) newdata[[s$population]][rows])
      }
      v <- jp_with_seed(jp_bayes_error_seed(s$sampler$seed),
                        jp_bayes_observe(f, s, v, dr, new))
    } else if (scale == "response") {
      v <- jp_bayes_response(v, s)
    }
    q <- jp_bayes_band(v, level)
    key <- object$cohorts[rep(g, length(at)), , drop = FALSE]
    rownames(key) <- NULL
    cbind(key, data.frame(x = at, fit = q[1L, ], lower = q[2L, ],
                          upper = q[3L, ], .row = rows))
  })
  out <- do.call(rbind, out)
  if (is.null(newdata)) {
    out$.row <- NULL
    return(out)
  }
  res <- newdata[object$by]
  res$x <- newdata[[s$x]] + s$shift
  for (nm in c("fit", "lower", "upper")) {
    res[[nm]] <- rep(NA_real_, nrow(res))
    if (!is.null(out)) res[[nm]][out$.row] <- out[[nm]]
  }
  rownames(res) <- NULL
  res
}

# Draws of new observations around the draws `v` of the trend (model scale).
jp_bayes_observe <- function(f, s, v, rows, new) {
  d <- f$draws
  n <- length(v)
  if (s$family == "gaussian") {
    # Relative standard deviations as in the fit: divided by the geometric
    # mean over the included observations. On the log scale they are the
    # standard errors relative to the trend.
    sdv <- matrix(1, nrow(v), ncol(v))
    if (s$variance == "se") {
      sdv <- matrix(new$se, nrow(v), ncol(v), byrow = TRUE)
      if (s$log) sdv <- sdv / exp(v)
      if (!s$known_variance) {
        ref <- f$data$v[f$data$included]
        sdv <- sdv / exp(mean(base::log(ref)) / 2)
      }
    }
    sg <- if (s$known_variance) 1 else d$sigma[rows]
    return(jp_bayes_response(v + sg * sdv * stats::rnorm(n), s))
  }
  pop <- matrix(new$population, nrow(v), ncol(v), byrow = TRUE)
  miss <- !is.finite(pop) | pop < 0
  pop[miss] <- 0
  y <- if (s$family == "binomial") {
    stats::rbinom(n, round(pop), stats::plogis(v))
  } else {
    mu <- exp(v) * pop
    if (s$family == "negbin") {
      cv2 <- pmax(d$cv[rows], 1e-6)^2
      mu <- mu * stats::rgamma(n, 1 / cv2, 1 / cv2)
    }
    stats::rpois(n, mu)
  }
  y <- matrix(y, nrow(v)) / pop
  y[miss] <- NA_real_
  y * if (s$family == "binomial") {
    if (s$type == "percent") 100 else 1
  } else {
    s$rate_per
  }
}

#' @rdname predict.jp_bayes
#' @export
as.data.frame.jp_bayes <- function(x, row.names = NULL, optional = FALSE,
                                   model = "average", ...) {
  p <- predict.jp_bayes(x, model = model)
  d <- jp_bayes_collect(x, function(f, s) {
    data.frame(x = f$data$x, observed = f$data$r, se = f$data$se,
               count = f$data$count, population = f$data$population,
               included = f$data$included)
  })
  cbind(d, p[c("fit", "lower", "upper")])
}

#' @export
fitted.jp_bayes <- function(object, model = "average", ...) {
  predict.jp_bayes(object, model = model)$fit
}

#' Figures of a Bayesian joinpoint model
#'
#' @param object,x A `jp_bayes` object.
#' @param type `"trend"`: observed values and the trend with its credible
#'   band; `"joinpoints"`: the probability of a joinpoint at each position;
#'   `"number"`: prior and posterior probabilities of the number of
#'   joinpoints; `"yearly"`: the yearly percent change with its band.
#' @param model `"average"` over the number of joinpoints, `"final"` or a
#'   number, for the trend and the yearly change. A number with fewer than 100
#'   draws has no trend line and no band.
#' @param level Probability of the bands.
#' @param log_y Logarithmic y axis for the trend.
#' @param ncol Number of columns of panels for several series.
#' @param ... For `plot()`, passed to `autoplot()`; otherwise not used.
#' @return A ggplot object.
#' @export
#' @examples
#' # A stored fit, so that the example runs without Stan
#' fit <- readRDS(system.file("extdata", "bayes_cancer.rds",
#'                            package = "joinpoint"))
#' ggplot2::autoplot(fit)
#' ggplot2::autoplot(fit, type = "joinpoints")
autoplot.jp_bayes <- function(object,
                              type = c("trend", "joinpoints", "number",
                                       "yearly"),
                              model = "average", level = 0.95, log_y = FALSE,
                              ncol = NULL, ...) {
  jp_no_dots(...)
  type <- match.arg(type)
  s <- object$settings
  nm <- jp_stat_names(s$interval, s$log, if (s$family == "negbin") "poisson" else s$family)
  aes <- ggplot2::aes
  label <- function(d) {
    g <- jp_row_cohort(object, d)
    lab <- jp_cohort_label(object, seq_along(object$fits))
    d$cohort <- factor(lab[g], lab)
    d
  }
  how <- if (identical(model, "average")) {
    "averaged over the number of joinpoints"
  } else if (identical(model, "final")) {
    "given the most probable number of joinpoints"
  } else {
    paste("given", model, "joinpoints")
  }
  band <- paste0("Posterior median and ", format(100 * level),
                 "% credible band, ", how, ".")
  g <- if (type == "trend") {
    d <- label(as.data.frame(object, model = model))
    new <- jp_bayes_collect(object, function(f, s) {
      # Every candidate position, so that the kinks are drawn.
      xs <- sort(unique(c(f$basis$cand, seq(f$x[1L], f$x[f$n],
                                            length.out = 100L))))
      v <- jp_bayes_response(jp_bayes_link(f, xs, jp_bayes_rows(f, model)), s)
      q <- jp_bayes_band(v, level)
      data.frame(x = xs, fit = q[1L, ], lower = q[2L, ], upper = q[3L, ])
    })
    new <- label(new)
    d <- d[!is.na(d$observed), ]
    g <- ggplot2::ggplot(new, aes(.data$x)) +
      ggplot2::geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                           fill = jp_pal[1L], alpha = 0.18) +
      ggplot2::geom_point(aes(y = .data$observed, shape = .data$included), d,
                          color = jp_ink[["secondary"]], size = 1.6,
                          alpha = 0.6, show.legend = FALSE) +
      ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1)) +
      ggplot2::geom_line(aes(y = .data$fit), color = jp_pal[1L],
                         linewidth = 0.9) +
      ggplot2::labs(x = jp_title(s$x), y = jp_ylab(s), caption = band)
    if (log_y) g + ggplot2::scale_y_continuous(transform = jp_log10()) else g
  } else if (type == "joinpoints") {
    d <- label(joinpoints(object, type = "probability"))
    ggplot2::ggplot(d, aes(.data$x, .data$probability)) +
      ggplot2::geom_segment(aes(xend = .data$x, yend = 0),
                            color = jp_pal[1L], linewidth = 1.1) +
      ggplot2::scale_y_continuous(
        limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.05))
      ) +
      ggplot2::labs(x = jp_title(s$x), y = "Probability of a joinpoint",
                    caption = "Averaged over the number of joinpoints.")
  } else if (type == "number") {
    d <- label(model_selection(object)$criteria)
    d <- data.frame(d[c("cohort", "joinpoints")],
                    p = c(d$prior, d$probability),
                    key = factor(rep(c("Prior", "Posterior"), each = nrow(d)),
                                 c("Prior", "Posterior")))
    ggplot2::ggplot(d, aes(.data$joinpoints, .data$p, fill = .data$key)) +
      ggplot2::geom_col(position = "dodge", width = 0.7) +
      ggplot2::scale_fill_manual(values = c(Prior = jp_ink[["axis"]],
                                            Posterior = jp_pal[1L]),
                                 name = NULL) +
      ggplot2::scale_x_continuous(breaks = unique(d$joinpoints)) +
      ggplot2::scale_y_continuous(
        limits = c(0, 1), expand = ggplot2::expansion(mult = c(0, 0.05))
      ) +
      ggplot2::labs(x = "Number of joinpoints", y = "Probability")
  } else {
    object$settings$control$alpha_apc <- 1 - level
    d <- label(apc(object, model, type = "yearly"))
    d <- data.frame(d["cohort"], x = c(d$start, d$end),
                    d[c("estimate", "lower", "upper")],
                    piece = rep(seq_len(nrow(d)), 2L))
    d <- d[order(d$piece, d$x), ]
    ggplot2::ggplot(d, aes(.data$x)) +
      ggplot2::geom_hline(yintercept = 0, color = jp_ink[["axis"]]) +
      ggplot2::geom_ribbon(aes(ymin = .data$lower, ymax = .data$upper),
                           fill = jp_pal[1L], alpha = 0.18) +
      ggplot2::geom_line(aes(y = .data$estimate), color = jp_pal[1L],
                         linewidth = 0.9) +
      ggplot2::labs(x = jp_title(s$x), y = nm$apc, caption = band)
  }
  if (length(object$fits) > 1L) {
    g <- g + ggplot2::facet_wrap(~cohort, ncol = ncol,
                                 scales = if (type == "number") "fixed" else "free_y")
  }
  g + theme_joinpoint()
}

#' @rdname autoplot.jp_bayes
#' @export
plot.jp_bayes <- function(x, ...) {
  print(autoplot.jp_bayes(x, ...))
  invisible(x)
}

#' Tidy a Bayesian joinpoint model
#'
#' Methods for `tidy()` and `glance()` of the generics package (also
#' available through broom).
#'
#' @param x A `jp_bayes` object.
#' @param what `"aapc"`, `"apc"` (segments), `"yearly"` (yearly change),
#'   `"joinpoints"`, `"probability"` (of a joinpoint at each position) or
#'   `"number"` (probabilities of the number of joinpoints).
#' @param model As in [apc.jp_bayes()]; `NULL` for its default.
#' @param conf.int Include the credible limits `conf.low` and `conf.high`?
#' @param ... Not used.
#' @return A data frame. `glance()` gives one row per series: the most
#'   probable number of `joinpoints` and its `probability`, `nobs`, the
#'   number of `draws`, and the largest `rhat`, smallest effective sample
#'   sizes `ess.bulk` and `ess.tail` and the number of `divergent`
#'   transitions.
#' @exportS3Method generics::tidy
tidy.jp_bayes <- function(x, what = c("aapc", "apc", "yearly", "joinpoints",
                                      "probability", "number"),
                          model = NULL, conf.int = TRUE, ...) {
  what <- match.arg(what)
  if (what == "number") {
    return(model_selection(x)$criteria)
  }
  if (what == "probability") {
    return(joinpoints(x, type = "probability"))
  }
  out <- switch(what,
    aapc = aapc(x, model %||% "average"),
    apc = apc(x, model),
    yearly = apc(x, model, type = "yearly"),
    joinpoints = joinpoints(x, model %||% "final")
  )
  if (is.null(out)) {
    out <- data.frame(x$cohorts[0L, , drop = FALSE], model = character(0),
                      probability = numeric(0), draws = integer(0),
                      joinpoint = integer(0), estimate = numeric(0),
                      lower = numeric(0), upper = numeric(0),
                      check.names = FALSE)
  }
  i <- match(c("lower", "upper"), names(out))
  names(out)[i] <- c("conf.low", "conf.high")
  if (conf.int) out else out[-i]
}

#' @rdname tidy.jp_bayes
#' @exportS3Method generics::glance
glance.jp_bayes <- function(x, ...) {
  jp_bayes_collect(x, function(f, s) {
    t <- f$diagnostics$table
    data.frame(
      joinpoints = f$k_selected, probability = f$probability[f$k_selected + 1L],
      nobs = f$n, draws = length(f$draws$k), rhat = max(t$rhat),
      ess.bulk = min(t$ess_bulk), ess.tail = min(t$ess_tail),
      divergent = f$diagnostics$divergent
    )
  })
}

#' Posterior draws of a Bayesian joinpoint model
#'
#' The posterior draws in the formats of the posterior package, for example
#' for bayesplot.
#'
#' @param x A `jp_bayes` object.
#' @param series Number of the series, in the order of the printed output.
#' @param ... Not used.
#' @return Draws of the number of `joinpoints`, the locations `tau[j]` and
#'   segment slopes `slope[j]` on the model scale (missing beyond the
#'   segments of a draw), the trend `trend[i]` on the model scale at each
#'   included observation, and the parameters of the errors (`sigma`, `rho`
#'   or `cv`).
#' @exportS3Method posterior::as_draws_array
as_draws_array.jp_bayes <- function(x, series = 1, ...) {
  f <- if (length(series) == 1L && series %in% seq_along(x$fits)) {
    x$fits[[series]]
  }
  if (is.null(f)) {
    stop("`series` must be the number of a fitted series.", call. = FALSE)
  }
  d <- f$draws
  all <- seq_along(d$k)
  sl <- jp_bayes_slopes(f)
  sl[col(sl) > d$k + 1L] <- NA_real_
  block <- function(v, name) {
    colnames(v) <- sprintf("%s[%d]", name, seq_len(ncol(v)))
    v
  }
  v <- cbind(
    joinpoints = d$k,
    if (f$kmax > 0L) block(jp_bayes_tau(f, all, f$kmax), "tau"),
    block(sl, "slope"), block(jp_bayes_link(f, f$x), "trend"),
    sigma = d$sigma, rho = d$rho, cv = d$cv
  )
  n <- length(d$k) / d$chains
  posterior::as_draws_array(array(
    v, c(n, d$chains, ncol(v)),
    list(iteration = NULL, chain = NULL, variable = colnames(v))
  ))
}

#' @rdname as_draws_array.jp_bayes
#' @exportS3Method posterior::as_draws_df
as_draws_df.jp_bayes <- function(x, series = 1, ...) {
  posterior::as_draws_df(as_draws_array.jp_bayes(x, series))
}

#' @rdname as_draws_array.jp_bayes
#' @exportS3Method posterior::as_draws
as_draws.jp_bayes <- function(x, series = 1, ...) {
  as_draws_array.jp_bayes(x, series)
}
