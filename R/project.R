# Projections of fitted trends beyond the last observation.

#' Project a fitted trend
#'
#' Extends the fitted trend of each series a few observations into the future
#' and gives projected values with prediction intervals, on the scale of the
#' data.
#'
#' @section Which trend is extended:
#' `trend = "segment"` continues the last segment, that is, it assumes that
#' the present trend goes on. `trend = "average"` starts from the fitted value
#' at the last observation and continues with the AAPC (for linear models the
#' average change) of the last `last` observations. It reacts less to a
#' recent joinpoint, but it is wrong if the change of trend is real and
#' lasts.
#'
#' @section How far ahead:
#' A projection is a statement about what happens if nothing changes, so it
#' should be short. The American Cancer Society estimates the cancer cases and
#' deaths of the current year by projections of this kind; a joinpoint method
#' was the most accurate of those tested for it over three to four years
#' (Miller et al. 2021). In a comparison over 66 cancer registries (41 of them
#' at ten years) the mean squared error of projections from the last segment
#' grew from 2.4% at three years to 3.5% at five and 7.8% at ten years, and
#' that of projections from the AAPC from 1.5% to 2.1% and 3.3% (Li et al.
#' 2022; the errors are relative, and prostate cancer has a large part in the
#' figure at ten years).
#' The default is therefore three observations, and more than five give a
#' warning.
#'
#' @section Prediction intervals:
#' The interval is meant to contain the *observed* value of a future year, so
#' it is wider than a confidence interval of the trend. It allows for the
#' uncertainty of the fitted trend, of the joinpoint locations and of the
#' residual variance, and for the variation of a single new observation:
#' \itemize{
#'   \item constant variance: the residual variance;
#'   \item standard errors: the residual variance times the squared standard
#'     error of the new observation, taken from the column of standard errors
#'     in `newdata`; for rates and proportions calculated from counts it
#'     follows from the projected count and the population in `newdata`.
#'     Otherwise the mean of the last three observations is used, as it is
#'     for a supplied covariance matrix (whose correlations with future
#'     observations are not known and are left out);
#'   \item Poisson and binomial fits: Poisson or binomial variation of the new
#'     count, larger with `overdispersion = TRUE`. Without a population in
#'     `newdata` the last one is used;
#'   \item autocorrelated errors: the last residuals carry over to the next
#'     observations and fade with distance, which moves the projection
#'     towards them (so it differs from [predict()][predict.joinpoint], which
#'     gives the trend) and narrows the interval of the first
#'     observations. The autocorrelation is taken as known.
#' }
#'
#' For least squares fits with joinpoints from the grid search the interval
#' comes from simulation: `n_resample` series (see [jp_control()], with its
#' `eq_seed`) are drawn from the fitted model with normal errors, the
#' joinpoints are searched and the model is fitted again in each, and the
#' quantiles of the prediction errors, relative to the residual standard
#' deviation of the series, give the limits. In our tests these limits were
#' too narrow when a clear change of trend left a short last segment, and
#' those of the formula below when the change was weak, so the outer limits of
#' the two are used.
#'
#' In all other cases only the formula is used. Without joinpoints it is the
#' exact t interval of a regression line. With joinpoints the standard error
#' of the trend comes from separate regressions of the segments, which allows
#' for estimated joinpoints in large samples only; this concerns Poisson and
#' binomial fits and continuous joinpoints, whose search is too slow to
#' repeat.
#'
#' For log-linear models the projected value is the back transformed trend,
#' the median and not the mean of the future values.
#'
#' @section When the intervals fail:
#' The intervals assume that the trend does not change again and that the
#' model is right. Neither can be checked with the data at hand, and in
#' practice the intervals contain the observed value less often than the
#' level says, the more so the further ahead.
#' \itemize{
#'   \item Real series: the six causes of death in [us_mortality] were
#'     projected from each year between 1930 and 1993, fitted to the 30 years
#'     before. The 95% intervals contained 90% of the observed rates one year
#'     ahead, 74% three years, 66% five years and 48% ten years ahead (with
#'     `trend = "average"` 89%, 69%, 57% and 36%).
#'   \item A new change of trend after the last observation: when the slope
#'     changes by a quarter of the residual standard deviation per
#'     observation, coverage falls to 88%, 80% and 46% at three, five and ten
#'     observations; for half a standard deviation to 73%, 42% and 3%.
#'   \item A recent change that the selection misses: with a joinpoint four
#'     observations before the end, coverage was 75% to 93% one, 55% to 92%
#'     three and 28% to 90% ten observations ahead. Weak late changes are
#'     often missed (in 58% to 88% of these series when the slope changed by
#'     at most half a standard deviation per observation), and then the
#'     projection continues the wrong trend. As with the other intervals of
#'     the last segment, the number of joinpoints is taken as known.
#'   \item Variation left out of the model: for counts with three times the
#'     Poisson variance and `overdispersion = FALSE`, coverage was 73%; for
#'     errors with an autocorrelation of 0.4 it was about 91% with the
#'     estimated autocorrelation and 87% to 93% when it was ignored.
#' }
#' When the trend does go on, the intervals work: with a known number of
#' joinpoints they covered 88% to 99% in simulations with 20 and 40
#' observations, usually about 95%, and with a selected number and a change
#' in the middle of the series 91% to 96% three observations ahead. With
#' real data, read the limits as the least uncertainty there is.
#'
#' @param object A `joinpoint` object.
#' @param h Number of observations to project beyond the last included one,
#'   at the usual spacing of the series. Ignored when `newdata` is given.
#' @param trend `"segment"` (default) or `"average"`; see below.
#' @param last For `trend = "average"`, the number of last observations whose
#'   average change is continued (excluded observations counted, as for
#'   `aapc_last` in [jp_control()]).
#' @param newdata Optional data frame of future observations: the independent
#'   variable, the by-variables and, under the column names used in the fit,
#'   the population (needed for projected counts), the standard error and the
#'   covariates (needed when the model has any).
#' @param model `"final"` or a number of joinpoints.
#' @param level Probability of the prediction intervals.
#' @return A data frame of class `jp_projection` with the cohort keys, `x`,
#'   `horizon` (the number of observations ahead), `estimate`, `lower` and
#'   `upper`; for rates and proportions calculated from counts also the
#'   `population` and the projected `count` with its limits `count_lower` and
#'   `count_upper` (missing without a future population). [jp_table()] formats
#'   it, [jp_save()] writes it to a file, and `jp_export(fit, dir, projection =
#'   p)` exports the projection `p` together with its fit.
#' @references
#' Li J, Chan NB, Xue J, Tsoi KKF (2022). Time series models show comparable
#' projection performance with joinpoint regression: a comparison using
#' historical cancer data from World Health Organization. Frontiers in Public
#' Health 10:1003162. \doi{10.3389/fpubh.2022.1003162}
#'
#' Miller KD, Siegel RL, Liu B, et al. (2021). Updated methodology for
#' projecting U.S.- and state-level cancer counts for the current calendar
#' year: Part II: evaluation of incidence and mortality projection methods.
#' Cancer Epidemiology, Biomarkers & Prevention 30:1993-2000.
#' \doi{10.1158/1055-9965.EPI-20-1780}
#'
#' Goldberger AS (1962). Best linear unbiased prediction in the generalized
#' linear regression model. Journal of the American Statistical Association
#' 57:369-375.
#' @seealso [autoplot.jp_projection()]
#' @examples
#' cancer <- subset(us_mortality, cause == "Cancer" & year >= 1960)
#' fit <- joinpoint(cancer, year, rate, kmax = 3,
#'                  control = jp_control(n_resample = 500))
#' p <- jp_project(fit)
#' p
#' ggplot2::autoplot(p)
#'
#' # Projected counts for given future populations.
#' ob <- subset(ontario_bmi, category == "Obesity class III")
#' fit <- joinpoint(ob, year, count = count, population = births,
#'                  family = "binomial", type = "percent", kmax = 1,
#'                  overdispersion = TRUE)
#' jp_project(fit, newdata = data.frame(year = 2022:2023, births = 116000))
#' @export
jp_project <- function(object, h = 3, trend = c("segment", "average"),
                       last = 10, newdata = NULL, model = "final",
                       level = 0.95) {
  stopifnot(inherits(object, "joinpoint"))
  trend <- match.arg(trend)
  whole <- function(v, lo) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v == round(v) && v >= lo
  }
  if (!whole(h, 1)) {
    stop("`h` must be a positive whole number.", call. = FALSE)
  }
  if (!whole(last, 2)) {
    stop("`last` must be a whole number of at least 2.", call. = FALSE)
  }
  jp_projection_level(level)
  s <- object$settings
  rows <- jp_new_rows(object, newdata)
  notes <- character(0)
  short <- character(0)
  out <- lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    if (is.null(f) || (!is.null(newdata) && !any(rows %in% g))) {
      return(NULL)
    }
    m <- jp_pick(f, model)
    step <- jp_spacing(f$data$x)
    end <- max(f$x)
    pop <- se <- NA_real_
    Z <- NULL
    if (is.null(newdata)) {
      if (!is.null(f$covariates)) {
        stop("A model with covariates needs their future values in ",
             "`newdata`.", call. = FALSE)
      }
      x0 <- end + step * seq_len(h)
    } else {
      nd <- newdata[which(rows %in% g), , drop = FALSE]
      nd <- nd[order(nd[[s$x]]), , drop = FALSE]
      x0 <- nd[[s$x]] + s$shift
      if (!all(is.finite(x0)) || any(x0 <= end)) {
        stop("`newdata` must hold values of `", s$x, "` after the last ",
             "included observation.", call. = FALSE)
      }
      if (!is.null(s$population) && s$population %in% names(nd)) {
        pop <- jp_positive(nd[[s$population]], s$population)
      }
      if (!is.null(s$se) && s$se %in% names(nd)) {
        se <- jp_positive(nd[[s$se]], s$se)
      }
      Z <- jp_new_covariates(f, nd)
    }
    given <- !is.na(pop)
    if (s$family != "gaussian" && !all(given)) {
      # Counts vary with the population at risk; without a future one the
      # interval of the rate uses the last.
      pop <- ifelse(given, pop, f$data$population[f$data$x == end])
      notes <<- c(notes, paste("Intervals assume the population of the last",
                               "observation where none is given."))
    }
    range <- NULL
    if (trend == "average") {
      pos <- which(f$data$x == end) - last + 1L
      a <- if (pos >= 1L) f$data$x[pos] else -Inf
      if (a < min(f$x)) {
        short <<- c(short, jp_cohort_label(object, g))
        a <- min(f$x)
      }
      range <- c(a, end)
    }
    p <- jp_predict_new(object, g, m, x0, level, range, Z, pop, se)
    if (!is.null(p$count)) {
      p[rep_len(!given, nrow(p)),
        c("population", "count", "count_lower", "count_upper")] <- NA_real_
    }
    key <- object$cohorts[rep(g, length(x0)), , drop = FALSE]
    rownames(key) <- NULL
    res <- cbind(key, x = x0, horizon = (x0 - end) / step, p)
    attr(res, "how") <- jp_prediction_method(s, m)
    res
  })
  out <- out[!vapply(out, is.null, logical(1))]
  if (!length(out)) {
    stop("No row of `newdata` belongs to a fitted cohort.", call. = FALSE)
  }
  how <- unique(vapply(out, attr, character(1), "how"))
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  attr(out, "how") <- NULL
  if (length(short)) {
    warning("Fewer than ", last, " observations; the average trend covers ",
            "the full range of: ", toString(short), ".", call. = FALSE)
  }
  if (any(out$horizon > 5 + 1e-6)) {
    warning("Projections more than 5 observations ahead are unreliable: ",
            "their intervals assume that the trend does not change.",
            call. = FALSE)
  }
  structure(out, class = c("jp_projection", "data.frame"), trend = trend,
            last = last, level = level, model = model, how = how,
            notes = unique(notes), object = object)
}

jp_projection_level <- function(level) {
  if (!(is.numeric(level) && length(level) == 1L && isTRUE(level > 0) &&
        level < 1)) {
    stop("`level` must be a number between 0 and 1.", call. = FALSE)
  }
}

jp_positive <- function(v, name) {
  if (!is.numeric(v) || any(!is.na(v) & !(is.finite(v) & v > 0))) {
    stop("`", name, "` must be positive in `newdata`.", call. = FALSE)
  }
  as.numeric(v)
}

# Cohort of each row of `newdata`, after checking its columns.
jp_new_rows <- function(object, newdata) {
  if (is.null(newdata)) {
    return(NULL)
  }
  if (!is.data.frame(newdata)) {
    stop("`newdata` must be a data frame.", call. = FALSE)
  }
  cv <- object$settings$covariates
  need <- c(object$settings$x, object$by, if (!is.null(cv)) all.vars(cv))
  if (!all(need %in% names(newdata))) {
    stop("`newdata` needs the columns ", toString(need), ".", call. = FALSE)
  }
  rows <- jp_row_cohort(object, newdata)
  fitted <- !vapply(object$fits, is.null, logical(1))
  lost <- !(rows %in% which(fitted))
  if (any(lost) && !all(lost)) {
    warning(sum(lost), " rows of `newdata` match no fitted cohort and are ",
            "left out.", call. = FALSE)
  }
  rows
}

# Centered covariates of new data, as in the fit.
jp_new_covariates <- function(f, nd) {
  ci <- f$covariate_info
  if (is.null(ci)) {
    return(NULL)
  }
  mf <- stats::model.frame(ci$terms, nd, xlev = ci$xlev,
                           na.action = stats::na.pass)
  Z <- stats::model.matrix(ci$terms, mf, contrasts.arg = ci$contrasts)
  Z <- Z[, names(ci$center), drop = FALSE]
  if (anyNA(Z)) stop("Missing covariate values in `newdata`.", call. = FALSE)
  sweep(Z, 2L, ci$center)
}

#' @export
print.jp_projection <- function(x, digits = 4, ...) {
  if (is.null(attr(x, "object"))) {
    print(jp_plain_projection(x), digits = digits, row.names = FALSE)
    return(invisible(x))
  }
  s <- attr(x, "object")$settings
  nm <- jp_stat_names(s$interval, s$log, s$family)
  cat("Projection from the ", if (attr(x, "trend") == "segment") {
    "last segment"
  } else {
    paste0(nm$aapc_abbr, " of the last ", attr(x, "last"), " observations")
  }, " with ", format(100 * attr(x, "level")), "% prediction intervals (",
  paste(attr(x, "how"), collapse = ", "), ")\n\n", sep = "")
  tab <- jp_plain_projection(x)
  # Without future populations there are no counts to show.
  tab <- tab[!vapply(tab, function(v) all(is.na(v)) && is.numeric(v),
                     logical(1)) | names(tab) %in% c("lower", "upper")]
  print(tab, digits = digits, row.names = FALSE)
  cat("\nThe intervals assume that the trend does not change.",
      attr(x, "notes"), sep = "\n")
  invisible(x)
}

# The table without its class and attributes.
jp_plain_projection <- function(x) {
  a <- attributes(x)[c("names", "row.names")]
  attributes(x) <- c(a, class = "data.frame")
  x
}

# Character table for jp_table().
jp_projection_table <- function(x, digits = 2) {
  keys <- attr(x, "object")$by
  ci <- paste0(" (", format(100 * (attr(x, "level") %||% 0.95)), "% PI)")
  num <- function(e, l, u, digits) {
    ifelse(is.na(e), "", paste0(jp_fmt(e, digits), " (", jp_fmt(l, digits),
                                ", ", jp_fmt(u, digits), ")"))
  }
  out <- data.frame(jp_plain_projection(x)[keys], Period = format(x$x),
                    est = num(x$estimate, x$lower, x$upper, digits),
                    check.names = FALSE)
  names(out)[ncol(out)] <- paste0("Projected", ci)
  if (!is.null(x$count) && !all(is.na(x$count))) {
    out[[paste0("Projected count", ci)]] <-
      num(x$count, x$count_lower, x$count_upper, 0)
  }
  rownames(out) <- NULL
  out
}

#' Plot a projection
#'
#' The figure of the fit ([autoplot()][autoplot.joinpoint]) continued by the
#' projected values (dashed line) and their prediction intervals (shaded).
#'
#' @param object A `jp_projection` object from [jp_project()].
#' @param layout,cohorts,interactive,... Passed to
#'   [autoplot()][autoplot.joinpoint], as further arguments such as `log_y`
#'   and `labels`. `aapc` and `color_by` keep their meaning for the fitted
#'   part. With `interactive = TRUE`, show the figure with
#'   [jp_interactive()].
#' @return A ggplot object.
#' @examples
#' d <- subset(us_mortality, cause %in% c("Cancer", "Stroke") & year >= 1960)
#' fit <- joinpoint(d, year, rate, by = "cause", kmax = 2,
#'                  control = jp_control(n_resample = 200))
#' ggplot2::autoplot(jp_project(fit))
#' @export
autoplot.jp_projection <- function(object, layout = c("facet", "overlay"),
                                   cohorts = NULL, interactive = FALSE, ...) {
  layout <- match.arg(layout)
  fit <- attr(object, "object")
  if (is.null(fit)) {
    stop("This table no longer holds its fit; plot the object returned by ",
         "jp_project().", call. = FALSE)
  }
  model <- attr(object, "model")
  g <- autoplot.joinpoint(fit, model = model, layout = layout,
                          cohorts = cohorts, interactive = interactive, ...)
  id <- jp_row_cohort(fit, object)
  shown <- seq_along(fit$fits)
  if (!is.null(cohorts)) shown <- shown[cohorts]
  p <- jp_plain_projection(object)[id %in% shown, , drop = FALSE]
  id <- id[id %in% shown]
  if (!nrow(p)) {
    return(g)
  }
  # The line starts at the last fitted value; the band opens from there.
  start <- do.call(rbind, lapply(unique(id), function(i) {
    f <- fit$fits[[i]]
    end <- max(f$x)
    y <- jp_fitted_at(f, jp_pick(f, model), end)
    data.frame(id = i, x = end, estimate = y, lower = y, upper = y)
  }))
  d <- rbind(start, data.frame(id = id, p[c("x", "estimate", "lower",
                                            "upper")]))
  labs <- vapply(shown, function(i) jp_cohort_label(fit, i), character(1))
  labs <- labs[!vapply(fit$fits[shown], is.null, logical(1))]
  # Panels and colors are those of the fitted part, whose cohort labels may
  # hold the AAPC.
  name <- jp_cohort_label(fit, d$id)
  keys <- Find(Negate(is.null), lapply(g$layers, function(l) {
    if (is.data.frame(l$data)) levels(l$data$cohort)
  }))
  d$cohort <- factor(keys[match(name, unique(labs))], keys)
  colored <- layout == "overlay" && nlevels(d$cohort) > 1L
  d$tooltip <- paste0("<b>", jp_html(name), "</b><br>",
                      jp_html(jp_title(fit$settings$x)), " ", jp_num(d$x),
                      "<br>Projected ", jp_num(d$estimate), " (",
                      jp_num(d$lower), ", ", jp_num(d$upper), ")")
  d$data_id <- paste0(name, "|projection")
  geom <- function(name) jp_geom(name, isTRUE(interactive))
  aes <- function(m) jp_ia_aes(m, isTRUE(interactive))
  pts <- d[-match(unique(id), d$id), ]
  layers <- if (colored) {
    list(
      geom("geom_ribbon")(data = d, aes(ggplot2::aes(
        x = .data$x, ymin = .data$lower, ymax = .data$upper,
        fill = .data$cohort, group = .data$cohort)),
        inherit.aes = FALSE, alpha = 0.18, show.legend = FALSE),
      geom("geom_line")(data = d, aes(ggplot2::aes(
        x = .data$x, y = .data$estimate, color = .data$cohort,
        group = .data$cohort)),
        inherit.aes = FALSE, linewidth = 0.8, linetype = "22",
        show.legend = FALSE),
      geom("geom_point")(data = pts, aes(ggplot2::aes(
        x = .data$x, y = .data$estimate, color = .data$cohort)),
        inherit.aes = FALSE, size = 1.4, show.legend = FALSE)
    )
  } else {
    list(
      geom("geom_ribbon")(data = d, aes(ggplot2::aes(
        x = .data$x, ymin = .data$lower, ymax = .data$upper,
        group = .data$cohort)),
        inherit.aes = FALSE, fill = jp_pal[1L], alpha = 0.18),
      geom("geom_line")(data = d, aes(ggplot2::aes(
        x = .data$x, y = .data$estimate, group = .data$cohort)),
        inherit.aes = FALSE, color = jp_pal[1L], linewidth = 0.8,
        linetype = "22"),
      geom("geom_point")(data = pts, aes(ggplot2::aes(
        x = .data$x, y = .data$estimate)),
        inherit.aes = FALSE, color = jp_pal[1L], size = 1.4)
    )
  }
  cap <- paste0("Dashed: projection of the ",
                if (attr(object, "trend") == "segment") "last segment" else {
                  "average recent trend"
                }, " with ", format(100 * attr(object, "level")),
                "% prediction intervals.")
  g + layers +
    ggplot2::labs(caption = paste(c(g$labels$caption, cap), collapse = "\n"))
}
