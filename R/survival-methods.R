# Results of joinpoint models for survival: fitted survival, its annual change,
# the check of proportional hazards, and the methods of the class.

# Cumulative hazards of the intervals 1, ..., j in year x from the line of
# segment s, and the gradient of their logs with respect to the parameters of
# `vcov_ends` (intercept at `ctr` and slope of each segment, then the common
# effects of the intervals).
jp_surv_hazard <- function(m, x, s) {
  cl <- m$cells
  J <- nrow(cl$each)
  g <- m$coef[-seq_len(2L + m$k)]
  h <- exp(m$intercepts[s] + m$slopes[s] * x + drop(cl$each %*% g))
  h[cl$none] <- 0
  G <- matrix(0, J, ncol(m$vcov_ends$V))
  G[, 2L * s - 1L] <- 1
  G[, 2L * s] <- x - m$vcov_ends$ctr
  if (length(g)) G[, -seq_len(2L * (m$k + 1L))] <- cl$each
  list(h = h, G = G)
}

# Survival to the end of interval `time` for diagnosis year x, with its
# gradient (dS = -S sum_j h_j d log h_j).
jp_surv_at <- function(m, x, time, s) {
  v <- jp_surv_hazard(m, x, s)
  j <- seq_len(time)
  H <- sum(v$h[j])
  list(S = exp(-H), H = H,
       grad = -exp(-H) * colSums(v$h[j] * v$G[j, , drop = FALSE]))
}

# Standard error of a linear combination; coefficients that do not enter it
# may be missing.
jp_surv_se <- function(g, V) {
  nz <- g != 0
  if (!any(nz)) {
    return(0)
  }
  sqrt(max(0, drop(g[nz] %*% V[nz, nz, drop = FALSE] %*% g[nz])))
}

# Were the intervals `j` observed for diagnosis year x? By default those up to
# `time`: survival to its end is a projection otherwise.
jp_surv_projected <- function(t, x, time, j = seq_len(time)) {
  i <- match(x, t$x)
  is.na(i) || !all(t$seen[j, i])
}

jp_surv_times <- function(object, times, f) {
  tt <- times %||% object$settings$times
  if (!is.numeric(tt) || anyNA(tt) || any(tt < 1) || any(tt != round(tt))) {
    stop("`times` must be intervals since diagnosis, numbered from 1.",
         call. = FALSE)
  }
  tt <- sort(unique(tt))
  if (is.null(times)) {
    # The default times may lie beyond the data; the last interval is always
    # reported.
    tt <- if (any(tt <= f$table$J)) tt[tt <= f$table$J] else f$table$J
  } else if (any(tt > f$table$J)) {
    stop("The life tables have ", f$table$J, " intervals; `times` must not ",
         "exceed it.", call. = FALSE)
  }
  tt
}

#' Annual change of survival
#'
#' The average annual absolute change of cumulative survival over the year of
#' diagnosis, in percentage points, for the segments of a survival joinpoint
#' model and for ranges of years.
#'
#' The change of survival `S_t` to the end of interval `t` over the years of
#' diagnosis from `a` to `b` is
#'
#' `100 (S_t(b) - S_t(a)) / (b - a)`,
#'
#' the mean of the yearly differences `S_t(x + 1) - S_t(x)` (Mariotto et al.
#' 2021). In contrast to the annual percent change of the hazard, it depends on
#' the time since diagnosis `t` and on the level of survival. The interval
#' comes from the delta method, with the covariance of all effects of
#' intervals and segments, so that it allows for the correlation of the two
#' ends and for estimated joinpoints. The start and the end are taken as given
#' years, also where they are estimated joinpoints. Within one segment the test
#' asks the same question as that of the hazard in [apc()] but on another
#' scale, and the two can disagree near the significance level.
#'
#' `projected` marks changes for which survival to time `t` was not observed
#' at the start or the end of the range, because these patients were not
#' followed for so long. They rest on the assumption that the hazards of later
#' intervals follow the common trend.
#'
#' @param object A `jp_survival` object.
#' @param times Intervals since diagnosis; the default is that of the fit.
#' @param ranges Optional list of ranges `c(start, end)` of years of
#'   diagnosis; replaces the ranges of the fit. Ranges are clipped to the data.
#' @param model `"final"`, a number of joinpoints or `"all"`.
#' @return A data frame with the by-variables and one row for each time and
#'   each segment (`segment` numbered) and range (`segment` missing): the
#'   `estimate` in percentage points a year, `lower`, `upper`, `statistic`,
#'   `p_value`, `significant` and `projected`.
#' @references
#' Mariotto AB, Zhang F, Buckman DW, Miller D, Cho H, Feuer EJ (2021).
#' Characterizing trends in cancer patients' survival using the JPSurv
#' software. Cancer Epidemiology, Biomarkers and Prevention 30:2001-2009.
#' \doi{10.1158/1055-9965.EPI-21-0423}
#' @seealso [jp_survival()], [apc()]
#' @export
#' @examples
#' distant <- subset(simulated_survival, stage == "Distant")
#' fit <- jp_survival(distant, year, interval, at_risk, deaths, losses,
#'                    expected = expected, kmax = 1)
#' survival_change(fit)
#' survival_change(fit, times = 1, ranges = c(2010, 2017))
survival_change <- function(object, times = NULL, ranges = NULL,
                            model = "final") {
  jp_surv_check(object)
  if (!is.null(ranges)) {
    if (!is.list(ranges)) ranges <- list(ranges)
    # Checks the form of the ranges.
    jp_control(aapc_ranges = ranges)
  }
  alpha <- object$settings$control$alpha_aapc
  jp_collect(object, function(f, m) {
    t <- f$table
    tt <- jp_surv_times(object, times, f)
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      b <- mm$bounds
      seg <- data.frame(range = paste("Segment", seq_len(mm$k + 1L)),
                        segment = seq_len(mm$k + 1L), start = b[-length(b)],
                        end = b[-1L])
      rr <- if (is.null(ranges)) {
        ct <- object$settings$control
        jp_aapc_ranges(t$x, rep(TRUE, length(t$x)), ct$aapc_full,
                       ct$aapc_last, ct$aapc_ranges)
      } else {
        jp_aapc_ranges(t$x, rep(TRUE, length(t$x)), FALSE, NULL, ranges)
      }
      if (length(rr)) {
        seg <- rbind(seg, data.frame(
          range = names(rr), segment = NA_integer_,
          start = vapply(rr, `[`, numeric(1), 1L),
          end = vapply(rr, `[`, numeric(1), 2L)
        ))
      }
      rows <- lapply(seq_len(nrow(seg)), function(i) {
        do.call(rbind, lapply(tt, function(time) {
          cbind(seg[i, ], jp_surv_change(mm, t, seg$start[i], seg$end[i],
                                         time, alpha))
        }))
      })
      cbind(jp_model_cols(f, mm), do.call(rbind, rows))
    }))
  }, model)
}

# One change of survival. As for the AAPC, only the lines of the segments
# that hold the two ends matter, and an end on a joinpoint belongs to the
# segment inside the range.
jp_surv_change <- function(m, t, a, e, time, alpha) {
  sa <- findInterval(a, m$tau) + 1L
  se <- findInterval(e, m$tau, left.open = TRUE) + 1L
  u <- jp_surv_at(m, a, time, sa)
  v <- jp_surv_at(m, e, time, se)
  est <- 100 * (v$S - u$S) / (e - a)
  sd <- jp_surv_se(100 * (v$grad - u$grad) / (e - a), m$vcov_ends$V)
  crit <- stats::qt(1 - alpha / 2, m$df)
  p <- if (isTRUE(sd > 0)) 2 * stats::pt(-abs(est / sd), m$df) else NA_real_
  data.frame(time = time, estimate = est, lower = est - crit * sd,
             upper = est + crit * sd,
             statistic = if (isTRUE(sd > 0)) est / sd else NA_real_,
             p_value = p, significant = !is.na(p) & p < alpha, se = sd,
             projected = jp_surv_projected(t, a, time) ||
               jp_surv_projected(t, e, time))
}

jp_surv_check <- function(object) {
  if (!inherits(object, "jp_survival")) {
    stop("`object` must be a fit from jp_survival().", call. = FALSE)
  }
}

#' Observed and fitted survival
#'
#' Survival by year of diagnosis from a survival joinpoint model, with the
#' observed values.
#'
#' The intervals are calculated on the log(-log) scale of the survival, so
#' they stay between 0 and 1. They are intervals for the survival given by the
#' trend, not for a future observed value.
#'
#' @param object A `jp_survival` object.
#' @param years Years of diagnosis; the default is the years of the data. Later
#'   years extend the last segment.
#' @param times Intervals since diagnosis; the default is that of the fit.
#' @param type `"cumulative"` for survival from diagnosis to the end of the
#'   interval, `"interval"` for survival of the interval when alive at its
#'   start, or `"death"` for the probability of dying in the interval (one
#'   less the interval survival).
#' @param model `"final"` or a number of joinpoints.
#' @param ... Not used.
#' @return A data frame with the by-variables, the year of diagnosis (named as
#'   in the data), `time`, the `fit` with `lower` and `upper` limits (level
#'   from `alpha_apc` of [jp_control()]), the `observed` value, missing where
#'   the interval was not observed, and `projected`, `TRUE` where the interval
#'   (for cumulative survival any interval up to it) was not observed for that
#'   year of diagnosis. With expected survival all values are relative survival; the
#'   observed one can exceed 1.
#' @export
#' @examples
#' distant <- subset(simulated_survival, stage == "Distant")
#' fit <- jp_survival(distant, year, interval, at_risk, deaths, losses,
#'                    expected = expected, kmax = 1)
#' p <- predict(fit, times = 5)
#' tail(p)
#' predict(fit, years = 2017, type = "death")
predict.jp_survival <- function(object, years = NULL, times = NULL,
                                type = c("cumulative", "interval", "death"),
                                model = "final", ...) {
  type <- match.arg(type)
  if (identical(model, "all")) {
    stop("`model` must be \"final\" or a number of joinpoints.", call. = FALSE)
  }
  if (!is.null(years) && !(is.numeric(years) && all(is.finite(years)))) {
    stop("`years` must be years of diagnosis.", call. = FALSE)
  }
  yn <- object$settings$x
  out <- jp_collect(object, function(f, m) {
    t <- f$table
    x <- years %||% t$x
    if (any(x < min(t$x))) {
      stop("`years` must not lie before the first year of the data.",
           call. = FALSE)
    }
    tt <- jp_surv_times(object, times, f)
    q <- stats::qt(1 - object$settings$control$alpha_apc / 2, m$df)
    P <- ifelse(t$seen, (1 - t$D / t$R) / t$E, NA_real_)
    one <- function(x, time) {
      s <- findInterval(x, m$tau, left.open = TRUE) + 1L
      v <- jp_surv_hazard(m, x, s)
      j <- if (type == "cumulative") seq_len(time) else time
      H <- sum(v$h[j])
      # d log H = sum_j h_j d log h_j / H.
      se <- if (H > 0) {
        jp_surv_se(colSums(v$h[j] * v$G[j, , drop = FALSE]) / H, m$vcov_ends$V)
      } else {
        NA_real_
      }
      r <- exp(-H * exp(c(0, 1, -1) * c(0, q * se, q * se)))
      if (H == 0) r[1L] <- 1
      i <- match(x, t$x)
      data.frame(x = x, time = time, fit = r[1L], lower = r[2L],
                 upper = r[3L], observed = if (is.na(i)) NA_real_ else prod(P[j, i]),
                 projected = jp_surv_projected(t, x, time, j))
    }
    r <- do.call(rbind, lapply(tt, function(time) {
      do.call(rbind, lapply(x, one, time = time))
    }))
    if (type == "death") {
      r[c("fit", "lower", "upper", "observed")] <-
        1 - r[c("fit", "upper", "lower", "observed")]
    }
    r
  }, model)
  names(out)[length(object$by) + 1L] <- yn
  out
}

#' Does the trend of the hazard differ between intervals since diagnosis?
#'
#' Checks the assumption of [jp_survival()] that the hazards of all intervals
#' since diagnosis follow one trend over the year of diagnosis (proportional
#' hazards).
#'
#' The test asks whether the intervals have different trends. The model it
#' starts from has an effect for each interval and a free effect for each year
#' of diagnosis, so it assumes nothing about the form of the common trend or
#' its joinpoints. The alternative adds, for every interval but one, a
#' linear trend of its own (`test = "linear"`) and, with joinpoints, its own
#' change of slope at each joinpoint of the model (`"segments"`).
#' The likelihood ratio is divided by the degrees of freedom of the test and
#' by the dispersion of the cells in the alternative, at least 1, and compared
#' with an F distribution (without `overdispersion`, with the chi-square
#' distribution).
#'
#' The yearly dispersion of the trend has no place here: variation that moves
#' all intervals of a year of diagnosis together is taken up by the effects of
#' the years. In simulated life tables with a common trend (28 years, five
#' intervals, 500 to 10,000 patients a year, 500 samples each) the linear test
#' was significant at 5% in 3% to 5% of the samples, with and without such
#' variation.
#'
#' The table `apc` shows the annual percent change of the hazard for each
#' interval analyzed alone, with the joinpoints of the model held fixed. When
#' the assumption fails, analyze fewer intervals (`intervals` of
#' [jp_survival()]), or the intervals one at a time. With many patients also
#' small differences are significant: compare the values as well as the test.
#'
#' @param object A `jp_survival` object.
#' @param model `"final"` or a number of joinpoints, for the joinpoints used.
#' @return A list with two data frames: `test` with `test`, `statistic`,
#'   `df1`, `df2`, `dispersion` and `p_value`, and `apc` with `interval`,
#'   `segment`, `start`, `end`, `estimate`, `lower` and `upper` (missing where
#'   an interval has too few years with deaths).
#' @seealso [jp_survival()]
#' @export
#' @examples
#' distant <- subset(simulated_survival, stage == "Distant")
#' fit <- jp_survival(distant, year, interval, at_risk, deaths, losses,
#'                    expected = expected, kmax = 1)
#' jp_proportionality(fit)
jp_proportionality <- function(object, model = "final") {
  jp_surv_check(object)
  over <- object$settings$overdispersion
  alpha <- object$settings$control$alpha_apc
  if (!any(vapply(object$fits, function(f) {
    !is.null(f) && f$table$J > 1L
  }, logical(1)))) {
    stop("A single interval has no other trend to compare with.",
         call. = FALSE)
  }
  list(
    test = jp_collect(object, function(f, m) {
      jp_surv_ph_test(f$table, m, over)
    }, model),
    apc = jp_collect(object, function(f, m) {
      jp_surv_ph_apc(f$table, m, over, alpha)
    }, model)
  )
}

# Fisher scoring for any design with one row per cell; bounded steps, so that
# effects without a finite estimate only run towards their limit. Aliased
# columns are left out by the pivoted decomposition.
jp_surv_irls <- function(X, tc, maxit = 100L) {
  b <- numeric(ncol(X))
  eta <- rep(log(-log(min(0.999, (1 - (sum(tc$D) + 0.5) / (sum(tc$R) + 1)) /
                            stats::weighted.mean(tc$E, tc$R)))), nrow(X))
  sat <- list(D = tc$D, R = tc$R, E = tc$E, seen = rep(TRUE, nrow(X)))
  m <- jp_surv_mean(eta, tc)
  l <- jp_surv_loglik(m, tc)
  rank <- 0L
  for (it in seq_len(maxit)) {
    W <- tc$R * m$slope^2 / (m$mu * m$q)
    ok <- W > 1e-10 * max(W)
    z <- eta + (tc$D / tc$R - m$mu) / m$slope
    qx <- qr(X[ok, , drop = FALSE] * sqrt(W[ok]), tol = 1e-9)
    rank <- qx$rank
    cf <- qr.coef(qx, z[ok] * sqrt(W[ok]))
    cf[is.na(cf)] <- 0
    step <- drop(X %*% cf) - eta
    step <- step * min(1, 5 / max(abs(step), 1e-300))
    f <- 1
    repeat {
      e1 <- pmin(pmax(eta + f * step, jp_surv_lim[1L]), jp_surv_lim[2L])
      m1 <- jp_surv_mean(e1, tc)
      l1 <- jp_surv_loglik(m1, tc)
      if (isTRUE(l1 >= l - 1e-10 * abs(l)) || f < 1e-5) break
      f <- f / 2
    }
    done <- abs(l1 - l) <= 1e-10 * (abs(l) + 1)
    eta <- e1
    m <- m1
    l <- l1
    b <- cf
    if (done) break
  }
  W <- tc$R * m$slope^2 / (m$mu * m$q)
  list(deviance = 2 * (jp_surv_sat(sat) - l), b = b, eta = eta, m = m, W = W,
       rank = rank, converged = done)
}

jp_surv_ph_test <- function(t, m, over) {
  seen <- t$seen
  seen[m$cells$none, ] <- FALSE
  # A year in which only one interval was observed, or without deaths, says
  # nothing about differences between intervals.
  seen[, colSums(seen) < 2L | colSums(t$D * seen) == 0] <- FALSE
  # Likewise an interval seen in one of these years only.
  seen[rowSums(seen) < 2L | rowSums(t$D * seen) == 0, ] <- FALSE
  cell <- which(seen, arr.ind = TRUE)
  iv <- factor(cell[, 1L])
  yr <- factor(cell[, 2L])
  if (nlevels(iv) < 2L || nlevels(yr) < 3L) {
    return(NULL)
  }
  tc <- list(D = t$D[seen], R = t$R[seen], E = t$E[seen])
  x <- t$x[cell[, 2L]]
  ind <- function(g) {
    outer(as.integer(g), seq_len(nlevels(g))[-1L], `==`) + 0
  }
  X0 <- cbind(1, ind(iv), ind(yr))
  own <- function(v) {
    v <- v - mean(v)
    ind(iv) * (v / max(abs(v), 1e-300))
  }
  add <- list(linear = own(x))
  if (m$k) {
    add$segments <- do.call(cbind, c(add, lapply(m$tau, function(tau) {
      own(pmax(x - tau, 0))
    })))
  }
  f0 <- jp_surv_irls(X0, tc)
  do.call(rbind, lapply(names(add), function(nm) {
    f1 <- jp_surv_irls(cbind(X0, add[[nm]]), tc)
    df1 <- f1$rank - f0$rank
    df2 <- length(x) - f1$rank
    v <- tc$R * f1$m$mu * f1$m$q
    phi <- if (!over) 1 else if (df2 > 0) {
      max(1, sum((tc$D - tc$R * f1$m$mu)^2 / v) / df2)
    } else {
      NA_real_
    }
    if (!over) df2 <- Inf
    lr <- max(0, f0$deviance - f1$deviance)
    fs <- if (df1 > 0) lr / df1 / phi else NA_real_
    data.frame(test = nm, statistic = fs, df1 = df1, df2 = df2,
               dispersion = phi,
               p_value = if (is.na(fs)) NA_real_ else {
                 stats::pf(fs, df1, df2, lower.tail = FALSE)
               })
  }))
}

# APC of each interval alone, with the joinpoints of the common model.
jp_surv_ph_apc <- function(t, m, over, alpha) {
  k <- m$k
  do.call(rbind, lapply(seq_len(t$J), function(j) {
    out <- data.frame(interval = j, segment = seq_len(k + 1L),
                      start = m$bounds[-(k + 2L)], end = m$bounds[-1L],
                      estimate = NA_real_, lower = NA_real_, upper = NA_real_)
    i <- which(t$seen[j, ])
    tc <- list(D = t$D[j, i], R = t$R[j, i], E = t$E[j, i])
    x <- t$x[i]
    # Number of years with this interval at or beyond the joinpoints.
    s <- seq_len(k + 1L)
    s <- s[vapply(s, function(v) {
      v == 1L || sum(x > m$tau[v - 1L]) >= 2L
    }, logical(1))]
    X <- jp_design(x - mean(x), m$tau[s[-1L] - 1L] - mean(x))
    if (length(x) <= ncol(X) || sum(tc$D) == 0 || j %in% m$cells$none) {
      return(out)
    }
    f <- jp_surv_irls(X, tc)
    df <- length(x) - f$rank
    if (!f$converged || f$rank < ncol(X) || any(f$eta <= jp_surv_lim[1L] + 5)) {
      return(out)
    }
    phi <- if (over) {
      max(1, sum((tc$D - tc$R * f$m$mu)^2 / (tc$R * f$m$mu * f$m$q)) / df)
    } else {
      1
    }
    V <- phi * chol2inv(chol(crossprod(X * sqrt(f$W))))
    L <- cbind(0, 1, matrix(1, length(s), length(s) - 1L))
    if (length(s) > 1L) {
      L[, -(1:2)] <- outer(seq_along(s), seq_along(s)[-1L], `>=`) + 0
    }
    b <- drop(L %*% f$b)
    q <- stats::qt(1 - alpha / 2, if (over) df else Inf) *
      sqrt(rowSums((L %*% V) * L))
    out[s, c("estimate", "lower", "upper")] <-
      100 * expm1(cbind(b, b - q, b + q))
    out
  }))
}

# The estimates of the models of each series, as for class "joinpoint".
jp_surv_models <- function(object, model, table) {
  jp_collect(object, function(f, m) {
    ms <- if (is.null(m)) f$models else list(m)
    do.call(rbind, lapply(ms, function(mm) {
      tab <- table(f, mm)
      if (is.null(tab)) NULL else cbind(jp_model_cols(f, mm), tab)
    }))
  }, model)
}

#' @export
apc.jp_survival <- function(object, model = "final", ...) {
  jp_surv_models(object, model, function(f, m) m$apc)
}

#' @export
aapc.jp_survival <- function(object, model = "final", ranges = NULL, ...) {
  ctrl <- object$settings$control
  if (!is.null(ranges)) {
    if (!is.list(ranges)) ranges <- list(ranges)
    # Checks the form of the ranges.
    jp_control(aapc_ranges = ranges)
  }
  jp_surv_models(object, model, function(f, m) {
    if (is.null(ranges)) {
      return(m$aapc)
    }
    rr <- jp_aapc_ranges(f$data$x, f$data$included, FALSE, NULL, ranges)
    jp_aapc_table(m, rr, ctrl$alpha_aapc, "parametric",
                  variance = ctrl$aapc_variance)
  })
}

#' @export
joinpoints.jp_survival <- function(object, model = "final", ...) {
  jp_surv_models(object, model, function(f, m) m$joinpoints)
}

#' @export
model_selection.jp_survival <- function(object, ...) {
  crit <- jp_collect(object, function(f, m) {
    tab <- f$criteria
    tab$selected <- tab$joinpoints == f$k_selected
    tab
  })
  disp <- jp_collect(object, function(f, m) {
    data.frame(cells = f$dispersion$phi[["cells"]],
               years = f$dispersion$phi[["years"]],
               df_cells = f$dispersion$df[["cells"]],
               df_years = f$dispersion$df[["years"]],
               used = f$dispersion_from)
  })
  selected <- jp_collect(object, function(f, m) {
    data.frame(joinpoints = f$k_selected, method = f$method, kmin = f$kmin,
               kmax = f$kmax, n = f$n_cells)
  })
  list(criteria = crit, dispersion = disp, selected = selected)
}

#' @export
print.jp_survival <- function(x, digits = 3, ...) {
  s <- x$settings
  cat("Joinpoint model for ", if (s$relative) "relative ",
      "survival by year of diagnosis\n", sep = "")
  cat("Model selection: ", toupper(s$method), "; dispersion ",
      if (s$overdispersion) "estimated" else "fixed at 1", "\n", sep = "")
  star <- function(v) if (isTRUE(v)) "*" else " "
  ch <- survival_change(x)
  for (g in seq_along(x$fits)) {
    f <- x$fits[[g]]
    cat("\nCohort: ", jp_cohort_label(x, g), "\n", sep = "")
    if (is.null(f)) {
      cat("  not fitted\n")
      next
    }
    m <- jp_pick(f, "final")
    cat("  ", length(f$table$x), " years of diagnosis (", min(f$table$x), "-",
        max(f$table$x), "), ", f$table$J, " intervals, ",
        format(sum(f$table$D), big.mark = ","), " deaths, dispersion ",
        jp_fmt(m$mse, 2), if (f$dispersion_from != "none" && m$mse > 1) {
          paste0(" (", f$dispersion_from, ")")
        }, "\n", sep = "")
    cat("  Joinpoints: ", m$k, if (m$k) {
      paste0(" (", paste(format(m$tau), collapse = ", "), ")")
    }, "\n", sep = "")
    cat("  Annual percent change of the hazard\n")
    line <- function(lab, r, dg = digits, mark = "") {
      cat(sprintf("    %s  %s%s  [%s, %s]%s\n", lab, jp_fmt(r$estimate, dg),
                  star(r$significant), jp_fmt(r$lower, dg),
                  jp_fmt(r$upper, dg), mark))
    }
    for (i in seq_len(nrow(m$apc))) {
      line(paste0(m$apc$start[i], "-", m$apc$end[i]), m$apc[i, ])
    }
    for (i in seq_len(NROW(m$aapc))) {
      line(paste("average", m$aapc$range[i]), m$aapc[i, ])
    }
    cat("  Annual change of survival, percentage points\n")
    cc <- ch[jp_row_cohort(x, ch) == g, ]
    # Without joinpoints the full range is the only segment.
    cc <- cc[!duplicated(cc[c("start", "end", "time")]), ]
    for (i in seq_len(nrow(cc))) {
      line(paste0("to ", cc$time[i], ", ", cc$start[i], "-", cc$end[i]),
           cc[i, ], digits, if (cc$projected[i]) " p" else "")
    }
    for (nt in f$notes) cat("  Note: ", nt, "\n", sep = "")
  }
  cat("\n* Significantly different from zero.\n")
  if (any(ch$projected)) {
    cat("p Survival at one end of the range is projected: it was not observed.\n")
  }
  cat("Intervals are conditional on the selected number of joinpoints.\n")
  invisible(x)
}

#' @export
summary.jp_survival <- function(object, ...) {
  structure(list(fit = object, selection = model_selection(object),
                 joinpoints = joinpoints(object)),
            class = "summary.jp_survival")
}

#' @export
print.summary.jp_survival <- function(x, ...) {
  print(x$fit)
  if (!is.null(x$joinpoints)) {
    cat("\nJoinpoints:\n")
    print(x$joinpoints[setdiff(names(x$joinpoints),
                               c("model", "final", "ci_method"))],
          row.names = FALSE)
  }
  cat("\nModel selection:\n")
  print(x$selection$criteria, row.names = FALSE, digits = 6)
  cat("\nDispersion of the largest model:\n")
  print(x$selection$dispersion, row.names = FALSE, digits = 4)
  invisible(x)
}

#' @export
nobs.jp_survival <- function(object, ...) {
  sum(vapply(object$fits, function(f) if (is.null(f)) 0L else f$n_cells,
             integer(1)))
}

#' Tidy the results of a survival joinpoint model
#'
#' Methods for `tidy()` and `glance()` of the generics package (also available
#' through broom), with the column names of broom.
#'
#' @param x A `jp_survival` object.
#' @param what `"apc"` for the annual percent change of the hazard in each
#'   segment, `"aapc"` for its averages, `"change"` for the annual change of
#'   survival in percentage points, or `"joinpoints"`.
#' @param model `"final"`, a number of joinpoints or `"all"`.
#' @param ... Not used.
#' @return A data frame. `tidy()` gives one row per estimate, for `"change"`
#'   with the columns `time` and `projected`; `glance()` one row per model.
#' @examplesIf requireNamespace("generics", quietly = TRUE)
#' fit <- jp_survival(simulated_survival, year, interval, at_risk, deaths,
#'                    losses, expected = expected, by = "stage", kmax = 1)
#' generics::tidy(fit)
#' generics::tidy(fit, what = "change")
#' generics::glance(fit)
#' @name tidy.jp_survival
#' @exportS3Method generics::tidy
tidy.jp_survival <- function(x, what = c("apc", "aapc", "change",
                                         "joinpoints"),
                             model = "final", ...) {
  what <- match.arg(what)
  out <- if (what == "change") {
    d <- survival_change(x, model = model)
    keep <- seq_along(x$by)
    cbind(d[keep], d[c("model", "final")],
          data.frame(term = d$range, start = d$start, end = d$end,
                     time = d$time),
          jp_tidy_cols(d, d$se), projected = d$projected)
  } else {
    jp_collect(x, function(f, m) {
      ms <- if (is.null(m)) f$models else list(m)
      do.call(rbind, lapply(ms, function(mm) {
        tab <- switch(what, apc = jp_tidy_apc(mm), aapc = jp_tidy_aapc(mm),
                      joinpoints = jp_tidy_tau(mm))
        if (is.null(tab)) NULL else {
          cbind(jp_model_cols(f, mm)[c("model", "final")], tab)
        }
      }))
    }, model)
  }
  if (is.null(out)) {
    none <- numeric(0)
    out <- data.frame(x$cohorts[0L, , drop = FALSE], model = none,
                      final = logical(0), term = character(0),
                      estimate = none, std.error = none, statistic = none,
                      p.value = none, conf.low = none, conf.high = none,
                      check.names = FALSE)
  }
  jp_drop_cols(out, if (!identical(model, "all")) c("model", "final"), x$by)
}

#' @rdname tidy.jp_survival
#' @exportS3Method generics::glance
glance.jp_survival <- function(x, model = "final", ...) {
  out <- jp_collect(x, function(f, m) {
    tab <- f$criteria
    out <- data.frame(joinpoints = tab$joinpoints,
                      final = tab$joinpoints == f$k_selected,
                      logLik = tab$loglik, deviance = tab$deviance,
                      dispersion = tab$dispersion, BIC = tab$bic,
                      AIC = tab$aic, nobs = f$n_cells,
                      df.residual = f$n_cells - tab$parameters)
    if (is.null(m)) out else out[tab$joinpoints == m$k, ]
  }, model)
  jp_drop_cols(out, if (!identical(model, "all")) "final", x$by)
}

#' Plot a survival joinpoint model
#'
#' Survival, or the probability of dying in an interval, by year of diagnosis:
#' observed values as points and the fitted model as lines. Lines are dashed
#' where survival is projected, because these patients were not followed for so
#' long. Triangles on the axis mark the joinpoints.
#'
#' @param object A `jp_survival` object.
#' @param type `"survival"` for cumulative survival to the end of the
#'   intervals `times`, `"deaths"` for the probability of dying in each of
#'   these intervals when alive at its start. When the lines of `"deaths"`
#'   leave the points of some intervals, the trend differs between intervals
#'   ([jp_proportionality()]).
#' @param times Intervals since diagnosis; the default is that of the fit.
#' @param model `"final"` or a number of joinpoints.
#' @param band Draw the confidence intervals of the fitted values?
#' @param ncol Number of columns of panels with several series.
#' @param ... Not used.
#' @return A ggplot object.
#' @export
#' @examples
#' fit <- jp_survival(simulated_survival, year, interval, at_risk, deaths,
#'                    losses, expected = expected, by = "stage", kmax = 1)
#' autoplot(fit)
#' autoplot(fit, type = "deaths")
autoplot.jp_survival <- function(object, type = c("survival", "deaths"),
                                 times = NULL, model = "final", band = TRUE,
                                 ncol = NULL, ...) {
  type <- match.arg(type)
  s <- object$settings
  p <- stats::predict(object, times = times, model = model,
                      type = if (type == "survival") "cumulative" else "death")
  names(p)[length(object$by) + 1L] <- "x"
  lab <- vapply(seq_along(object$fits), function(g) {
    jp_cohort_label(object, g)
  }, character(1))
  p$cohort <- factor(lab[jp_row_cohort(object, p)], unique(lab))
  p$Interval <- factor(p$time)
  solid <- p[!p$projected, ]
  # The dashed part starts where the observed part ends.
  dash <- do.call(rbind, lapply(
    split(p, list(p$cohort, p$Interval), drop = TRUE), function(d) {
      if (!any(d$projected)) return(NULL)
      last <- max(c(-Inf, d$x[!d$projected]))
      d[d$x >= last, ]
    }
  ))
  tau <- joinpoints(object, model)
  aes <- ggplot2::aes
  g <- ggplot2::ggplot(p, aes(x = .data$x, color = .data$Interval))
  if (isTRUE(band)) {
    g <- g + ggplot2::geom_ribbon(
      aes(ymin = 100 * .data$lower, ymax = 100 * .data$upper,
          fill = .data$Interval), alpha = 0.14, color = NA,
      show.legend = FALSE
    )
  }
  g <- g +
    ggplot2::geom_point(data = p[!is.na(p$observed), ],
                        aes(y = 100 * .data$observed), size = 1.5,
                        alpha = 0.6) +
    ggplot2::geom_line(data = solid, aes(y = 100 * .data$fit),
                       linewidth = 0.9)
  if (!is.null(dash)) {
    g <- g + ggplot2::geom_line(data = dash, aes(y = 100 * .data$fit),
                                linewidth = 0.9, linetype = "22")
  }
  if (!is.null(tau)) {
    tau$cohort <- factor(lab[jp_row_cohort(object, tau)], unique(lab))
    g <- g + ggplot2::geom_point(
      data = tau, aes(x = .data$estimate, y = -Inf), inherit.aes = FALSE,
      shape = 17, size = 3, color = jp_ink[["secondary"]]
    )
  }
  if (length(unique(lab)) > 1L) {
    g <- g + ggplot2::facet_wrap(~cohort, ncol = ncol,
                                 scales = if (type == "deaths") "free_y" else "fixed")
  }
  cap <- c(if (!is.null(dash)) {
    "Dashed: projected, not observed for these years of diagnosis."
  }, if (!is.null(tau)) "Triangles: joinpoints.")
  rel <- if (s$relative) "relative "
  g +
    scale_color_joinpoint(
      name = if (type == "survival") "Survival to the end of interval" else {
        "Interval since diagnosis"
      }, aesthetics = c("colour", "fill")
    ) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_pretty()) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      x = "Year of diagnosis",
      y = if (type == "survival") {
        jp_title(paste0(rel, "survival (%)"))
      } else {
        paste0(if (s$relative) "Excess p" else "P",
               "robability of dying in the interval (%)")
      },
      caption = if (length(cap)) paste(cap, collapse = " ")
    ) +
    theme_joinpoint()
}
