# Prediction of new observations (projections beyond the data and expected
# values of excluded observations) with prediction intervals.
#
# The prediction is the fitted trend at x0, or the last fitted value moved
# along the average slope of a recent range. With correlated errors the
# residuals of the observations near x0 carry over to it, and the best linear
# unbiased prediction (Goldberger 1962) adds A e, with e the residuals and
# A = c0' S^-1 their weights. Its error has two independent parts,
#   - (D(x0) - A D(x))  and  the part of the new error that A e leaves,
# with D the error of the estimated trend.

# Weights that make the prediction at x0 from the trend at the points p:
# the trend itself, or, for the average slope over range = c(a, e),
# f(e) + (x0 - e) (f(e) - f(a)) / (e - a).
jp_trend_weights <- function(x0, range = NULL) {
  if (is.null(range)) {
    return(list(p = x0, G = diag(length(x0))))
  }
  r <- (x0 - range[2L]) / diff(range)
  list(p = range, G = rbind(-r, 1 + r))
}

# Values at the points p of the trends given by the rows of the centered
# hinge coefficients `coef` and of the joinpoints `tau` (without the extra
# coefficients of jumps and covariates).
jp_eval_rows <- function(coef, tau, p, ctr) {
  vapply(p, function(v) {
    out <- coef[, 1L] + coef[, 2L] * (v - ctr)
    for (j in seq_len(ncol(tau))) {
      out <- out + coef[, 2L + j] * pmax(v - tau[, j], 0)
    }
    out
  }, numeric(nrow(coef)))
}

# Model scale variance of new observations with expected values `mu`, relative
# to the residual variance: from the supplied standard errors `se`, from the
# expected counts for rates and proportions calculated from counts (with
# `pop`), from the variances `v` of the observations themselves, or the mean
# of the three nearest observations. `mu` is on the scale of the new coding of
# a comparability ratio model, `se` on the scale of the data.
jp_new_variance <- function(f, s, x0, mu, pop, se, v) {
  if (identical(s$variance, "constant") && is.null(s$vcov)) {
    return(rep(1, length(x0)))
  }
  own <- if (is.null(s$vcov)) f$data$v[f$data$included] else {
    if (is.matrix(f$S)) diag(f$S) else f$S
  }
  near <- vapply(x0, function(u) {
    mean(own[order(abs(f$x - u))[seq_len(min(3L, length(own)))]])
  }, numeric(1))
  out <- ifelse(is.na(v), near, v)
  cr <- ifelse(!is.null(f$jump_at) & x0 < (f$jump_at %||% -Inf),
               f$comparability_ratio %||% 1, 1)
  # Separate uncertainty of the ratio in each old coding observation.
  by_ratio <- if (identical(s$cr_covariance, "nci")) {
    (cr != 1) * s$cr_variance / cr^2
  } else {
    0
  }
  if (is.null(s$vcov) && is.null(s$se)) {
    m0 <- pmax(mu / cr, 0)
    top <- if (s$type == "percent") 100 else 1
    se2 <- switch(s$type,
      crude_rate = s$rate_per * m0 / pop,
      proportion = , percent = pmax(m0 * (top - m0), 0) / pop,
      count = m0, NA_real_
    )
    byc <- (if (s$log) se2 / m0^2 else se2) + by_ratio
    out <- ifelse(is.finite(byc), byc, out)
  }
  if (any(!is.na(se))) {
    bys <- (if (s$log) (se * cr / mu)^2 else se^2) + by_ratio
    out <- ifelse(is.na(se), out, bys)
  }
  out
}

# Model scale variances `v` of the observations `obs` (rows of the data of
# cohort g) and their covariances `cross` with the included ones, from the
# supplied covariance matrix; NULL without one. On the log scale (delta
# method) the observations are divided by their expected values `mu`, as they
# may be missing, and the included ones by their own values, as in the fit.
# An observation without a variance in the matrix has none here.
jp_supplied_cov <- function(object, g, obs, mu) {
  f <- object$fits[[g]]
  s <- object$settings
  # The rows of a single series are known, those of several series are kept
  # with their part of the matrix.
  V <- f$vcov
  if (is.null(V) && is.null(object$by) && !is.null(s$vcov)) {
    V <- s$vcov[f$data$row, f$data$row, drop = FALSE]
  }
  if (is.null(V)) {
    return(NULL)
  }
  inc <- f$data$included
  v <- diag(V)[obs]
  cross <- unname(V[obs, inc, drop = FALSE])
  if (s$log) {
    v <- v / mu^2
    cross <- cross / outer(mu, f$data$r[inc])
  }
  none <- !(is.finite(v) & v > 0) | !is.finite(rowSums(cross))
  v[none] <- NA_real_
  cross[none, ] <- 0
  list(v = v, cross = cross)
}

# Weights A of the residuals (NULL for independent errors) and the variance
# v0 of the rest of the new errors, in units of the residual variance.
# `cross` holds the covariances of the new observations with the included ones
# under a supplied covariance matrix, where they are known.
jp_new_error <- function(f, s, x0, v, cross = NULL) {
  if (!is.null(cross) && any(cross != 0)) {
    A <- cross %*% jp_weights(f$S)
    return(list(A = A, v0 = pmax(v - rowSums(A * cross), 0)))
  }
  if (!is.matrix(f$S) || !is.null(s$vcov)) {
    return(list(A = NULL, v0 = v))
  }
  n <- length(f$x)
  vi <- f$data$v[f$data$included]
  if (all(is.na(vi))) vi <- rep(1, n)
  c0 <- matrix(0, length(x0), n)
  # The covariance s R + v u u' of a comparability ratio model holds its scale;
  # the last observation, always of the new coding, shows it.
  shared <- attr(f$S, "shared")
  sc <- if (is.null(shared)) 1 else f$S[n, n] / vi[n]
  if (f$rho != 0) {
    lag <- jp_new_lag(f, s, x0)
    c0 <- sc * outer(sqrt(v), sqrt(vi)) * f$rho^lag
  }
  v0 <- sc * v
  if (!is.null(shared)) {
    old <- x0 < f$jump_at
    c0 <- c0 + shared$v * outer(old, shared$u)
    v0 <- v0 + shared$v * old
  }
  if (all(c0 == 0)) {
    return(list(A = NULL, v0 = v0))
  }
  A <- c0 %*% jp_weights(f$S)
  list(A = A, v0 = pmax(v0 - rowSums(A * c0), 0))
}

# Distances between x0 and the included observations in the unit of the
# autocorrelation: the usual spacing or, for the "nci" estimate, the number
# of observations.
jp_new_lag <- function(f, s, x0) {
  x <- f$data$x
  unit <- jp_spacing(x)
  pos <- (x - x[1L]) / unit
  new <- (x0 - x[1L]) / unit
  if (identical(s$autocorrelation, "nci")) {
    n <- length(x)
    new <- stats::approx(x, seq_len(n), x0, rule = 2)$y +
      (pmax(x0 - x[n], 0) - pmax(x[1L] - x0, 0)) / unit
    pos <- seq_len(n)
  }
  lag <- abs(outer(new, pos[f$data$included], "-"))
  whole <- abs(lag - round(lag)) < 1e-6
  lag[whole] <- round(lag[whole])
  if (f$rho < 0 && !all(whole)) {
    stop("A negative autocorrelation needs observations at whole multiples ",
         "of the usual spacing.", call. = FALSE)
  }
  lag
}

# Usual spacing of the observations: the median interval (the lower of two
# middle ones, so that it is an interval of the data).
jp_spacing <- function(x) {
  stats::quantile(diff(sort(x)), 0.5, type = 1, names = FALSE)
}

# Variance of the error of the trend part, D(x0) - A D(x), from separate
# lines in the segments, which allows for the estimated joinpoints in large
# samples (as the intervals of the APC). `V` is the covariance of the segment
# lines, with x centered at `ctr`, and of the extra coefficients.
jp_trend_var <- function(V, ctr, tau, w, ex0, A = NULL, x = NULL,
                         extra = NULL) {
  nseg <- length(tau) + 1L
  lines <- function(p, seg) {
    L <- matrix(0, length(p), 2L * nseg)
    L[cbind(seq_along(p), 2L * seg - 1L)] <- 1
    L[cbind(seq_along(p), 2L * seg)] <- p - ctr
    L
  }
  # A joinpoint at a limit belongs to the segment inside the range.
  seg <- findInterval(w$p, tau, left.open = TRUE) + 1L
  if (nrow(w$G) == 2L && length(w$p) == 2L && any(w$G[1L, ] < 0)) {
    seg[1L] <- findInterval(w$p[1L], tau) + 1L
  }
  g <- cbind(crossprod(w$G, lines(w$p, seg)), ex0)
  if (!is.null(A)) {
    g <- g - A %*% cbind(lines(x, findInterval(x, tau, left.open = TRUE) + 1L),
                         extra)
  }
  apply(g, 1L, function(gi) {
    nz <- gi != 0
    drop(gi[nz] %*% V[nz, nz, drop = FALSE] %*% gi[nz])
  })
}

# Variance of the prediction error of least squares fits by the formula, in
# units of the residual variance: trend and new observation.
jp_error_var <- function(f, m, w, ex0, err) {
  tau <- m$tau
  covars <- setdiff(m$extra_names, "jump")
  S <- f$S
  attr(S, "shared") <- NULL
  un <- jp_unconstrained(
    f$x, f$y, S, tau, m$jump,
    if (length(covars)) f$extra[, covars, drop = FALSE], scale = 1
  )
  jp_trend_var(un$vcov_c, un$ctr, tau, w, ex0, err$A, f$x, f$extra) + err$v0
}

# Simulated distribution of the prediction error for joinpoints found by the
# grid search. Series are drawn from the fitted model with normal errors,
# the joinpoints are searched and the model is fitted again, and a new
# observation is drawn as well. The errors are divided by the residual
# standard deviation of their own series, so that their quantiles allow for
# the estimated variance: without joinpoints they would be t quantiles.
jp_simulate_errors <- function(f, m, w, ex0, err, B, engine) {
  n <- length(f$x)
  k <- m$k
  sigma <- sqrt(jp_error_scale(m, f$S)$scale)
  E <- matrix(stats::rnorm(n * B), n, B)
  Y <- m$fitted + sigma * jp_unwhiten(jp_whiten_mat(f$S), E)
  g <- jp_grid_batch(f$x, Y, f$S, f$candidates, f$constraints, k, f$extra,
                     engine = engine)
  taus <- matrix(f$candidates[g$idx[[k + 1L]]], B, k)
  r <- jp_refit_many(f$x, Y, f$S, taus, k, f$extra)
  extra_col <- 2L + k + seq_along(m$extra_names)
  trend <- function(p) {
    fit <- jp_eval_rows(matrix(m$coef_c, 1L), matrix(m$tau, 1L), p, m$ctr)
    jp_eval_rows(r$coef_c, r$tau, p, r$ctr) - rep(drop(fit), each = B)
  }
  extras <- function(ex) {
    (r$coef_c[, extra_col, drop = FALSE] -
       rep(m$coef_c[extra_col], each = B)) %*% t(ex)
  }
  D <- matrix(trend(w$p), B) %*% w$G
  if (length(extra_col)) D <- D + extras(ex0)
  if (!is.null(err$A)) {
    Dx <- trend(f$x)
    if (length(extra_col)) Dx <- Dx + extras(f$extra)
    D <- D - Dx %*% t(err$A)
  }
  # The same draw for every x0 keeps the widths smooth along x0.
  new <- outer(stats::rnorm(B), sigma * sqrt(err$v0))
  # Known sampling variances are not estimated from the residuals.
  df <- m$variance_df
  s2 <- if (is.null(df)) g$sse[, k + 1L] / jp_resid_df(m) else {
    if (is.finite(df)) stats::rchisq(B, df) / df else 1
  }
  (new - D) / sqrt(s2)
}

# Residual variance (the scale of the error covariance) of a least squares
# fit and the degrees of freedom of its estimate.
jp_error_scale <- function(m, S) {
  if (!is.null(m$variance_df)) {
    return(list(scale = 1, df = m$variance_df))
  }
  df <- jp_resid_df(m)
  scale <- if (df <= 0) NA_real_ else if (jp_known_scale(S)) 1 else m$sse / df
  list(scale = scale, df = df)
}

# The covariance s R + v u u' of a comparability ratio model takes its scale s
# from the largest model; for the intervals of model m it is estimated from
# the residuals of m, as for its other standard errors.
jp_own_cov <- function(f, m) {
  sh <- attr(f$S, "shared")
  df <- jp_resid_df(m)
  if (is.null(sh) || df <= 0) {
    return(f$S)
  }
  s <- jp_shared_scale(function(s) {
    jp_fit_fixed(f$x, f$y, jp_shared_cov(s, sh$R, sh$v, sh$u), m$tau,
                 f$extra)$sse
  }, df, sh$s, sh$v)
  # An exact fit leaves only the variance of the ratio.
  sh$s <- if (is.na(s)) 1e-10 * sh$v else s
  structure(jp_shared_cov(sh$s, sh$R, sh$v, sh$u), known_scale = TRUE,
            shared = sh)
}

# Prediction limits of new counts: quantiles of the Poisson or binomial
# distribution mixed over the normal (t with `df`) distribution of the
# estimated linear predictor. An estimated dispersion phi > 1 makes them
# negative binomial or beta-binomial with phi times the variance. `size` is
# the population in units of the rate, or the number of trials.
jp_count_limits <- function(family, eta, se, df, size, phi, level) {
  if (anyNA(c(eta, se, size))) {
    return(c(NA_real_, NA_real_))
  }
  e <- eta + se * stats::qt(stats::ppoints(200, 0.5), df)
  if (family == "poisson") {
    mu <- pmin(size * exp(e), 1e12)
    cdf <- function(q) {
      mean(if (phi > 1) stats::pnbinom(q, size = mu / (phi - 1), mu = mu) else
        stats::ppois(q, mu))
    }
    top <- Inf
    hi <- ceiling(max(mu)) + 10
  } else {
    p <- stats::plogis(e)
    if (phi > 1 && size > 1) {
      icc <- min((phi - 1) / (size - 1), 0.999)
      p <- as.vector(outer(stats::ppoints(60, 0.5), p, function(u, p) {
        stats::qbeta(u, p * (1 / icc - 1), (1 - p) * (1 / icc - 1))
      }))
    }
    cdf <- function(q) mean(stats::pbinom(q, size, p))
    top <- hi <- size
  }
  vapply(c(1 - level, 1 + level) / 2, function(pr) {
    while (hi < top && cdf(hi) < pr) hi <- 2 * hi
    lo <- -1
    while (hi - lo > 1) {
      mid <- floor((lo + hi) / 2)
      if (cdf(mid) >= pr) hi <- mid else lo <- mid
    }
    hi
  }, numeric(1))
}

# How the intervals of a model are computed: simulation, checked against the
# formula, when the joinpoints come from the grid search of a least squares
# fit, and the formula alone otherwise.
# Without joinpoints the formula is exact.
jp_prediction_method <- function(s, m) {
  if (s$family == "gaussian" && !isTRUE(s$continuous) && m$k > 0 &&
      jp_resid_df(m) > 0 && isTRUE(m$sse > m$sse_floor)) {
    "simulation"
  } else {
    "formula"
  }
}

# Predictions of new observations of cohort g at x0 on the response scale.
# `Z` holds their centered covariates, `pop` populations, `se` standard
# errors and `v` model scale variances where known. `range` is the range of
# the average slope (NULL: the fitted trend itself). `obs` are the rows of
# the data of excluded observations, NULL for future ones.
jp_predict_new <- function(object, g, m, x0, level, range = NULL, Z = NULL,
                           pop = NA_real_, se = NA_real_, v = NA_real_,
                           obs = NULL) {
  f <- object$fits[[g]]
  s <- object$settings
  h <- length(x0)
  pop <- rep_len(pop, h)
  se <- rep_len(se, h)
  v <- rep_len(v, h)
  a <- (1 - level) / 2
  w <- jp_trend_weights(x0, range)
  ex0 <- cbind(if (!is.null(m$jump)) as.numeric(x0 >= m$jump), Z)
  eta <- drop(crossprod(w$G, drop(jp_eval_rows(
    matrix(m$coef_c, 1L), matrix(m$tau, 1L), w$p, m$ctr
  ))))
  if (length(m$extra_names)) {
    eta <- eta + drop(ex0 %*% m$coef_c[2L + m$k + seq_along(m$extra_names)])
  }
  cr <- if (is.null(f$comparability_ratio)) 1 else {
    ifelse(x0 < f$jump_at, f$comparability_ratio, 1)
  }
  if (s$family != "gaussian") {
    size <- if (s$family == "poisson") pop / s$rate_per else pop
    var <- jp_trend_var(m$vcov_ends$V, m$vcov_ends$ctr, m$tau, w, ex0)
    lim <- vapply(seq_len(h), function(i) {
      jp_count_limits(s$family, eta[i], sqrt(var[i]), m$df, size[i], m$mse,
                      level)
    }, numeric(2))
    unit <- if (s$family == "poisson") 1 else m$scale %||% 1
    out <- data.frame(estimate = jp_linkinv(m, eta),
                      lower = unit * lim[1L, ] / size,
                      upper = unit * lim[2L, ] / size)
  } else {
    f$S <- jp_own_cov(f, m)
    mu <- jp_linkinv(m, eta)
    known <- if (!is.null(obs)) jp_supplied_cov(object, g, obs, mu)
    if (!is.null(known)) v <- known$v
    err <- jp_new_error(f, s, x0, jp_new_variance(f, s, x0, mu, pop, se, v),
                        known$cross)
    if (!is.null(err$A)) eta <- eta + drop(err$A %*% m$resid)
    es <- jp_error_scale(m, f$S)
    q <- matrix(NA_real_, 2L, h)
    if (es$df > 0) {
      half <- stats::qt(1 - a, es$df) *
        sqrt(es$scale * jp_error_var(f, m, w, ex0, err))
      q <- rbind(-half, half)
    }
    if (jp_prediction_method(s, m) == "simulation") {
      ctrl <- s$control
      t <- jp_with_seed(
        jp_cohort_seed(ctrl$eq_seed, g, ctrl$seed_mode),
        jp_simulate_errors(f, m, w, ex0, err, ctrl$n_resample,
                           ctrl$engine %||% "compiled")
      )
      qs <- sqrt(es$scale) * matrix(
        apply(t, 2L, stats::quantile, c(a, 1 - a), na.rm = TRUE, names = FALSE),
        2L
      )
      # Each of the two is too narrow in some situations: the simulation when
      # a clear joinpoint leaves a short last segment, the formula when a
      # change of slope is weak. The outer limits hold in both.
      q <- rbind(pmin(qs[1L, ], q[1L, ], na.rm = TRUE),
                 pmax(qs[2L, ], q[2L, ], na.rm = TRUE))
    }
    lim <- rep(eta, each = 2L) + q
    out <- data.frame(estimate = jp_linkinv(m, eta) / cr,
                      lower = jp_linkinv(m, lim[1L, ]) / cr,
                      upper = jp_linkinv(m, lim[2L, ]) / cr)
    # A linear trend can leave the values the variable can take.
    if (s$type != "other") {
      top <- switch(s$type, proportion = 1, percent = 100, Inf)
      out[] <- lapply(out, function(u) pmin(pmax(u, 0), top))
    }
  }
  rownames(out) <- NULL
  # Counts for rates and proportions that are ratios of counts.
  if (s$type %in% c("crude_rate", "proportion", "percent")) {
    per <- switch(s$type, crude_rate = s$rate_per, proportion = 1,
                  percent = 100)
    out$population <- pop
    out$count <- out$estimate * pop / per
    out$count_lower <- out$lower * pop / per
    out$count_upper <- out$upper * pop / per
  }
  out
}
