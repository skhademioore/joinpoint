# Bayesian joinpoint models. The number of joinpoints and their placement on
# the grid are summed out: every admissible placement of 0 to kmax joinpoints
# has its own regression coefficients, which are integrated out (normal
# errors) or put on a common scale (counts), so that Stan samples a few
# parameters with a simple posterior.
#
# Trend at x on the model scale, with xc = x - mean(x):
#   f(x) = a + b xc + sum_j d_j h_j(x),
# where h_j is the hinge (x - tau_j)+ less its least squares line. d_j is the
# change of slope at tau_j; a and b, the overall level and slope, mean the
# same in every model (after Martinez-Beneito et al. 2011).

#' Prior distributions of a Bayesian joinpoint model
#'
#' The prior distributions used by [jp_bayes()], on the scale of the annual
#' percent change.
#'
#' **The number of joinpoints depends on `change`.** A wide prior for the
#' changes of slope favors fewer joinpoints: it spreads its probability over
#' large changes that the data do not show, and a model pays for this with
#' every joinpoint. A narrow prior favors more joinpoints, because one large
#' change becomes less plausible than two or three small ones that add up to
#' it. Try other values with [jp_sensitivity()] and report the prior with the
#' results.
#'
#' The table shows how often the most probable number of joinpoints was the
#' true one in simulated series of 25 years (log-linear, `kmax = 3`), for a
#' `change` of 3, 5 and 10 and a uniform or the default Poisson prior of the
#' number. It comes from only 50 series for each setting, so a share is
#' accurate to about 0.07 (one standard error, at worst), and the settings are
#' examples, not a proof that the default suits every series.
#'
#' | Joinpoints | Change of slope | Residual SD | uniform: 3 | 5 | 10 | Poisson: 3 | 5 | 10 |
#' |---|---|---|---|---|---|---|---|---|
#' | 0 | - | 0.05 | 0.88 | 0.96 | 1.00 | 0.90 | 0.96 | 1.00 |
#' | 1 | 0.02 | 0.03 | 0.68 | 0.94 | 0.96 | 0.98 | 1.00 | 1.00 |
#' | 1 | 0.05 | 0.03 | 0.42 | 0.80 | 0.90 | 0.84 | 0.90 | 0.94 |
#' | 1 | 0.05 | 0.10 | 0.06 | 0.28 | 0.64 | 0.84 | 0.86 | 0.90 |
#' | 1 | 0.12 | 0.05 | 0.04 | 0.26 | 0.78 | 0.20 | 0.72 | 0.94 |
#' | 2 | 0.05 | 0.03 | 0.00 | 0.08 | 0.60 | 0.76 | 0.92 | 0.94 |
#' | 2 | 0.05 | 0.08 | 0.00 | 0.06 | 0.36 | 0.48 | 0.62 | 0.58 |
#'
#' @param change Standard deviation of the change of slope at a joinpoint,
#'   whose prior is normal around zero. On the log and logit scale in
#'   percentage points of the annual percent change (default 10: about two
#'   thirds of the changes within 10 and 95% within 20 points). For a linear
#'   model (`log = FALSE`) in units of the response per `per` units of `x`;
#'   there `NULL` takes four times the range of the response divided by the
#'   range of `x`, that is, four times the slope of a line across the whole
#'   plot. This default is taken from the data: the most probable number was
#'   right in 40% to 96% of 50 simulated series in each of eight settings,
#'   mostly more often than with once or twice the slope. Give a value of your
#'   own when you know what a plausible change is.
#' @param per Length of the period, in units of `x`, that `change` and
#'   `trend` refer to. With `x` in years 1 (the default); with `x` counting
#'   months 12, so that `change` still is a change per year; with `x`
#'   counting periods of five years 0.2.
#' @param trend Standard deviation of the overall slope over the whole
#'   series, in the units of `change` (default twice `change`). It is common
#'   to all models and has little effect on the number of joinpoints.
#' @param sigma Scale of the prior of the residual standard deviation, a half
#'   Student t distribution with 3 degrees of freedom. On the log scale 0.1
#'   by default, a scatter of about 10% around the trend; for a linear model
#'   `NULL` takes the standard deviation of the response. For negative
#'   binomial counts it is the scale of the coefficient of variation beyond
#'   Poisson variation. Not used with known standard errors, Poisson or
#'   binomial counts.
#' @param joinpoints Prior of the number of joinpoints: `"poisson"` (default),
#'   a Poisson distribution with mean 1 cut at `kmax`, `"uniform"`, or a
#'   vector of `kmax + 1` weights for 0, 1, ..., `kmax` joinpoints. Given the
#'   number, every admissible placement is equally probable.
#' @return A list of class `jp_prior`.
#' @seealso [jp_bayes()], [jp_sensitivity()]
#' @export
#' @examples
#' jp_prior()
#' # x counts months
#' jp_prior(per = 12)
#' # changes of the annual percent change are rarely beyond 10 points
#' jp_prior(change = 5, joinpoints = "uniform")
jp_prior <- function(change = NULL, per = NULL, trend = NULL, sigma = NULL,
                     joinpoints = "poisson") {
  pos <- function(v) {
    is.null(v) || (is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0)
  }
  ok <- c(change = pos(change), per = pos(per), trend = pos(trend),
          sigma = pos(sigma))
  if (!all(ok)) {
    stop("Prior settings must be positive numbers: ",
         toString(names(ok)[!ok]), ".", call. = FALSE)
  }
  if (is.character(joinpoints)) {
    joinpoints <- match.arg(joinpoints, c("poisson", "uniform"))
  } else if (!is.numeric(joinpoints) || !length(joinpoints) ||
             !all(is.finite(joinpoints)) || any(joinpoints < 0) ||
             !any(joinpoints > 0)) {
    stop("`joinpoints` must be \"poisson\", \"uniform\" or a vector of ",
         "nonnegative weights.", call. = FALSE)
  }
  structure(list(change = change, per = per, trend = trend, sigma = sigma,
                 joinpoints = joinpoints), class = "jp_prior")
}

#' @export
print.jp_prior <- function(x, ...) {
  num <- function(v, default) {
    if (is.null(v)) paste0(default, " (default)") else format(v)
  }
  cat("Prior of a Bayesian joinpoint model\n",
      "  change of slope, SD:   ",
      num(x$change, "10 percentage points, from the data if linear"), "\n",
      "  per units of x:        ", num(x$per, 1), "\n",
      "  overall slope, SD:     ", num(x$trend, "twice the change"), "\n",
      "  residual SD, scale:    ", num(x$sigma, "0.1, from the data if linear"),
      "\n  number of joinpoints:  ", toString(x$joinpoints), "\n", sep = "")
  invisible(x)
}

# Prior standard deviations on the model scale, per unit of x, for one
# series: y on the model scale (linear models only) and x.
jp_prior_scale <- function(prior, log, x = NULL, y = NULL) {
  per <- prior$per %||% 1
  if (log) {
    change <- prior$change %||% 10
    trend <- prior$trend %||% (2 * change)
    return(list(level = 5, change = log1p(change / 100) / per,
                trend = log1p(trend / 100) / per,
                sigma = prior$sigma %||% 0.1, shown = c(change, trend)))
  }
  span <- diff(range(y))
  if (span <= 0 && (is.null(prior$change) || is.null(prior$sigma))) {
    stop("The response is constant, so the prior cannot be taken from it; ",
         "set `change` and `sigma` in jp_prior().", call. = FALSE)
  }
  change <- prior$change %||% (4 * span / diff(range(x)) * per)
  trend <- prior$trend %||% (2 * change)
  # The level is known to within the size of the response itself.
  list(level = 10 * max(span, abs(mean(y)) / 10, change / per),
       change = change / per, trend = trend / per,
       sigma = prior$sigma %||% stats::sd(y), shown = c(change, trend))
}

# Log prior probabilities of 0..kmax joinpoints; `ok` marks the possible
# numbers.
jp_prior_number <- function(prior, kmin, kmax, ok = rep(TRUE, kmax + 1L)) {
  ks <- 0:kmax
  p <- if (identical(prior, "poisson")) {
    stats::dpois(ks, 1)
  } else if (identical(prior, "uniform")) {
    rep(1, kmax + 1L)
  } else {
    if (length(prior) < kmax + 1L) {
      stop("`joinpoints` in jp_prior() needs a weight for each of 0 to ",
           kmax, " joinpoints.", call. = FALSE)
    }
    prior[ks + 1L]
  }
  p[ks < kmin | !ok] <- 0
  if (sum(p) <= 0) {
    stop("No number of joinpoints has a positive prior probability.",
         call. = FALSE)
  }
  p / sum(p)
}

# Every admissible placement of kmin..kmax joinpoints with its log prior
# probability. `at` holds the candidate of each joinpoint (0 if none).
jp_placements <- function(cand, cons, kmax, p_number) {
  cf <- lapply(which(p_number > 0) - 1L, function(k) jp_configs(cons, k))
  ks <- vapply(cf, nrow, integer(1))
  M <- vapply(cf, ncol, integer(1))
  at <- do.call(rbind, lapply(seq_along(cf), function(i) {
    out <- matrix(0L, M[i], max(kmax, 1L))
    if (ks[i]) out[, seq_len(ks[i])] <- t(cf[[i]])
    out
  }))
  k <- rep(ks, M)
  list(at = at, k = k,
       log_prior = base::log(p_number[k + 1L]) - base::log(rep(M, M)))
}

# Columns of the design (intercept, centered x, hinges without their least
# squares line) and what is needed to evaluate them at other x.
jp_bayes_basis <- function(x, cand) {
  xm <- mean(x)
  xc <- x - xm
  H <- outer(x, cand, function(a, b) pmax(a - b, 0))
  hm <- colMeans(H)
  hs <- drop(crossprod(H, xc)) / sum(xc^2)
  list(B = cbind(1, xc, sweep(H, 2L, hm) - outer(xc, hs), deparse.level = 0),
       xm = xm, hm = hm, hs = hs, cand = cand)
}

# Columns of placement m, scaled by the prior standard deviations.
jp_bayes_cols <- function(pl, m) c(1L, 2L, pl$at[m, seq_len(pl$k[m])] + 2L)

# Data of joinpoint_normal.stan from the whitened, scaled design and response.
jp_stan_normal <- function(Bw, yw, pl, kmax, sigma, known) {
  M <- length(pl$k)
  P <- kmax + 2L
  val <- pr <- matrix(0, M, P)
  rest <- numeric(M)
  for (m in seq_len(M)) {
    s <- svd(Bw[, jp_bayes_cols(pl, m), drop = FALSE], nv = 0L)
    i <- seq_along(s$d)
    uy <- drop(crossprod(s$u, yw))
    val[m, i] <- s$d^2
    pr[m, i] <- uy^2
    rest[m] <- sum((yw - drop(s$u %*% uy))^2)
  }
  list(N = length(yw), M = M, P = P, kmax = kmax, C = ncol(Bw) - 2L,
       eigval = val, proj2 = pr, rest = as.array(rest),
       log_prior = as.array(pl$log_prior), k = as.array(pl$k), at = pl$at,
       known_scale = as.integer(known), prior_sigma = sigma)
}

# Number of the first placement that reproduces the response exactly although
# it leaves residual degrees of freedom, or NULL. The marginal density of the
# response grows like sigma^-(n - rank) there as the residual scale goes to 0,
# where the prior of the scale is positive, so the posterior has no finite
# integral, whatever the weights or the autocorrelation. A fit is exact when
# its residuals are within the rounding error of the response (relative to the
# measured value, so at least one unit on the log scale) and of x; any larger
# residual gives a proper posterior.
jp_bayes_exact <- function(B, x, y, pl, log) {
  size <- max(abs(y), if (log) 1,
              max(abs(x)) * max(abs(diff(y) / diff(x))))
  tol <- 100 * length(y) * (.Machine$double.eps * size)^2
  y <- y - mean(y)
  for (m in seq_along(pl$k)) {
    f <- stats::.lm.fit(B[, jp_bayes_cols(pl, m), drop = FALSE], y, tol = 1e-9)
    if (f$rank < length(y) && sum(f$residuals^2) <= tol) {
      return(m)
    }
  }
  NULL
}

# Draws of the scaled coefficients of the normal model given placement and
# scale: independent along the eigenvectors of the cross products.
jp_coef_normal <- function(Bw, yw, pl, m, sigma, P) {
  out <- matrix(0, length(m), P)
  z <- matrix(stats::rnorm(length(m) * P), length(m))
  for (g in split(seq_along(m), m)) {
    j <- jp_bayes_cols(pl, m[g[1L]])
    X <- Bw[, j, drop = FALSE]
    e <- eigen(crossprod(X), symmetric = TRUE)
    val <- pmax(e$values, 0)
    v <- outer(sigma[g]^2, val, "+")
    b <- sweep(1 / v, 2L, drop(crossprod(e$vectors, crossprod(X, yw))), "*") +
      z[g, seq_along(j), drop = FALSE] * sigma[g] / sqrt(v)
    out[g, seq_along(j)] <- tcrossprod(b, e$vectors)
  }
  out
}

# Whitening by AR(1) errors at the times `pos`.
jp_ar1_whiten <- function(A, rho, gap) {
  A <- as.matrix(A)
  n <- nrow(A)
  r <- rho^gap
  rbind(A[1L, ], (A[-1L, , drop = FALSE] - r * A[-n, , drop = FALSE]) /
          sqrt(1 - r^2))
}

jp_coef_ar1 <- function(B, y, gap, pl, m, sigma, rho, P) {
  out <- matrix(0, length(m), P)
  for (i in seq_along(m)) {
    j <- jp_bayes_cols(pl, m[i])
    w <- jp_ar1_whiten(cbind(B[, j], y), rho[i], gap)
    X <- w[, seq_along(j), drop = FALSE]
    R <- chol(crossprod(X) + diag(sigma[i]^2, length(j)))
    b <- backsolve(R, crossprod(X, w[, length(j) + 1L]), transpose = TRUE)
    out[i, seq_along(j)] <- backsolve(
      R, b + sigma[i] * stats::rnorm(length(j))
    )
  }
  out
}

# First and second derivatives of the log-likelihood of counts by the linear
# predictor, with the expected information, and the log-likelihood.
jp_count_terms <- function(eta, y, trials, family, cv = 0) {
  if (family == "binomial") {
    p <- stats::plogis(eta)
    return(list(s = y - trials * p, w = trials * p * (1 - p),
                l = sum(y * eta - trials * (pmax(eta, 0) + log1p(exp(-abs(eta)))))))
  }
  mu <- exp(eta)
  if (family == "poisson" || cv == 0) {
    return(list(s = y - mu, w = mu, l = sum(y * eta - mu)))
  }
  a <- 1 + cv^2 * mu
  list(s = (y - mu) / a, w = mu / a,
       l = sum(y * eta - (y + 1 / cv^2) * log1p(cv^2 * mu)))
}

# Posterior mode of the scaled coefficients of one placement (standard normal
# prior) and L with L L' = inverse information, by Newton steps that are
# halved until the posterior increases.
jp_count_mode <- function(X, offset, y, trials, family, cv) {
  b <- numeric(ncol(X))
  obj <- function(b, t) t$l - sum(b^2) / 2
  t <- jp_count_terms(offset + drop(X %*% b), y, trials, family, cv)
  for (it in seq_len(50L)) {
    H <- crossprod(X, X * t$w) + diag(length(b))
    step <- drop(solve(H, crossprod(X, t$s) - b))
    old <- obj(b, t)
    f <- 1
    repeat {
      b1 <- b + f * step
      t1 <- jp_count_terms(offset + drop(X %*% b1), y, trials, family, cv)
      if (isTRUE(obj(b1, t1) >= old - 1e-9 * abs(old)) || f < 1e-6) break
      f <- f / 2
    }
    b <- b1
    t <- t1
    if (max(abs(step)) < 1e-8) break
  }
  H <- crossprod(X, X * t$w) + diag(length(b))
  list(b = b, L = backsolve(chol(H), diag(length(b))), eta = offset +
         drop(X %*% b))
}

# Data of joinpoint_counts.stan, with the map of each placement kept for the
# coefficients.
jp_stan_counts <- function(B, offset, y, trials, pl, kmax, family, cv_scale) {
  N <- length(y)
  M <- length(pl$k)
  P <- kmax + 2L
  # A working value of the coefficient of variation beyond Poisson, by
  # moments from the largest model; it only shapes the map.
  cv <- 0
  if (family == "negbin") {
    big <- which(pl$k == max(pl$k))
    fit <- lapply(big[unique(round(seq(1, length(big), length.out = 50)))],
                  function(m) {
      f <- jp_count_mode(B[, jp_bayes_cols(pl, m), drop = FALSE], offset, y,
                         trials, "poisson", 0)
      mu <- exp(f$eta)
      list(x2 = sum((y - mu)^2 / mu), mu = mu)
    })
    best <- fit[[which.min(vapply(fit, `[[`, numeric(1), "x2"))]]
    df <- max(N - max(pl$k) - 2, 1)
    # sum (y - mu)^2 / (mu + cv^2 mu^2) = df
    g <- function(v) sum((y - best$mu)^2 / (best$mu + v * best$mu^2)) - df
    cv <- if (g(0) <= 0) 0.1 * cv_scale else {
      sqrt(stats::uniroot(g, c(0, 1e4), extendInt = "downX")$root)
    }
  }
  eta0 <- numeric(N * M)
  A <- matrix(0, N * M, P)
  u <- numeric(P * M)
  V <- matrix(0, P * M, P)
  unused <- matrix(1, M, P)
  constant <- pl$log_prior
  map <- vector("list", M)
  for (m in seq_len(M)) {
    X <- B[, jp_bayes_cols(pl, m), drop = FALSE]
    p <- ncol(X)
    f <- jp_count_mode(X, offset, y, trials, family, cv)
    i <- (m - 1L) * N + seq_len(N)
    ii <- (m - 1L) * P + seq_len(p)
    eta0[i] <- f$eta
    A[i, seq_len(p)] <- X %*% f$L
    u[ii] <- f$b
    V[ii, seq_len(p)] <- f$L
    unused[m, seq_len(p)] <- 0
    constant[m] <- constant[m] + sum(base::log(diag(f$L)))
    map[[m]] <- f[c("b", "L")]
  }
  id <- rep(seq_len(M), each = N)
  list(map = map, data = list(
    N = N, M = M, P = P, kmax = kmax, C = ncol(B) - 2L,
    family = match(family, c("poisson", "negbin", "binomial")), y = y,
    trials = trials, eta0 = eta0, A = A, u = u, V = V,
    y_eta0 = as.array(unname(rowsum(y * eta0, id)[, 1L])),
    y_A = unname(rowsum(rep(y, M) * A, id)), unused = unused,
    constant = as.array(constant), k = as.array(pl$k), at = pl$at,
    prior_cv = cv_scale
  ))
}

jp_coef_counts <- function(map, pl, m, z) {
  out <- matrix(0, nrow(z), ncol(z))
  for (g in split(seq_along(m), m)) {
    f <- map[[m[g[1L]]]]
    p <- length(f$b)
    out[g, seq_len(p)] <- sweep(
      tcrossprod(z[g, seq_len(p), drop = FALSE], f$L), 2L, f$b, "+"
    )
  }
  out
}

# Largest number of joinpoints of a series. Only the placements that enter the
# sum count against `max_placements`: those of the numbers from `kmin` with a
# positive prior weight.
jp_bayes_kmax <- function(n, cons, s) {
  most <- length(cons$first_ok)
  rec <- jp_recommended_kmax(n)
  want <- s$kmax %||% max(rec, s$kmin)
  possible <- function(k) k == 0 || jp_node_counts(cons, k)$models[k] > 0
  top <- min(want, most)
  while (!possible(top)) top <- top - 1L
  if (top < want) {
    how <- s$control$infeasible
    if (how == "skip" || top < s$kmin) {
      stop("Too few observations for ", want, " joinpoints.", call. = FALSE)
    }
    if (how == "recommended") top <- min(top, max(rec, s$kmin))
    if (!is.null(s$kmax)) {
      warning(s$label, ": too few observations for ", want,
              " joinpoints; at most ", top, " are used.", call. = FALSE)
    }
  }
  use <- 0:top >= s$kmin
  if (is.numeric(s$prior$joinpoints)) {
    # Weights that are missing are reported by jp_prior_number().
    use <- use & !(s$prior$joinpoints[0:top + 1L] %in% 0)
  }
  total <- cumsum(c(1, if (top > 0) jp_node_counts(cons, top)$models) * use)
  if (total[top + 1L] > s$max_placements) {
    fit <- max(which(total <= s$max_placements)) - 1L
    if (!is.null(s$kmax) || fit < s$kmin || total[fit + 1L] == 0) {
      stop(format(total[top + 1L], big.mark = ","), " placements of up to ",
           top, " joinpoints exceed `max_placements` (",
           format(s$max_placements, big.mark = ",", scientific = FALSE),
           "). Lower `kmax`",
           if (s$control$n_grid > 0) " or `n_grid` in jp_control()",
           ", or raise `max_placements` and wait longer.", call. = FALSE)
    }
    message(s$label, ": at most ", fit, " joinpoints instead of the ",
            "recommended ", top, ", whose ",
            format(total[top + 1L], big.mark = ","), " placements exceed ",
            "`max_placements`.")
    top <- fit
  }
  as.integer(top)
}

# Fits one series: d from jp_prepare(), s the settings.
jp_bayes_series <- function(d, s) {
  inc <- d$included
  x <- d$x[inc]
  n <- length(x)
  if (n < 3L) stop("At least three observations are needed.", call. = FALSE)
  ctl <- s$control
  cand <- jp_candidates(x, ctl$n_grid)
  cons <- jp_constraints(x, cand, ctl$min_obs_end, ctl$min_obs_between)
  kmax <- jp_bayes_kmax(n, cons, s)
  p_number <- jp_prior_number(s$prior$joinpoints, s$kmin, kmax, c(
    TRUE, if (kmax) jp_node_counts(cons, kmax)$models > 0
  ))
  pl <- jp_placements(cand, cons, kmax, p_number)
  basis <- jp_bayes_basis(x, cand)
  counts <- s$family != "gaussian"
  y <- d$y[inc]
  sc <- jp_prior_scale(s$prior, s$log, x, y)
  prior_sd <- c(sc$level, sc$trend, rep(sc$change, length(cand)))
  Bs <- sweep(basis$B, 2L, prior_sd, "*")
  P <- kmax + 2L
  opt <- s$sampler
  shared <- c("p_number", "p_at", "placement")
  known <- isTRUE(s$known_variance)
  ar <- identical(s$autocorrelation, "estimate")

  if (counts) {
    cnt <- d$count[inc]
    pop <- d$population[inc]
    binomial <- s$family == "binomial"
    center <- if (binomial) {
      stats::qlogis((sum(cnt) + 0.5) / (sum(pop) + 1))
    } else {
      base::log((sum(cnt) + 0.5) / sum(pop))
    }
    offset <- center + if (binomial) 0 else base::log(pop)
    st <- jp_stan_counts(Bs, rep_len(offset, n), cnt,
                         if (binomial) pop else rep(0, n), pl, kmax,
                         s$family, sc$sigma)
    out <- jp_stan_sample("joinpoint_counts", st$data,
                          c("z", if (s$family == "negbin") "cv", shared), opt)
  } else {
    center <- mean(y)
    if (!known && !is.null(m <- jp_bayes_exact(Bs, x, y, pl, s$log))) {
      stop("The response lies exactly on a trend with ", pl$k[m],
           if (pl$k[m] == 1L) " joinpoint" else " joinpoints", if (pl$k[m]) {
             paste0(" (", toString(format(cand[pl$at[m, seq_len(pl$k[m])]],
                                          trim = TRUE)), ")")
           }, ", so the residual variance cannot be estimated: its posterior ",
           "distribution does not exist. Give standard errors with ",
           "`known_variance = TRUE`, or use joinpoint().", call. = FALSE)
    }
    v <- d$v[inc]
    # The residual scale refers to an observation of average precision.
    if (!known && !all(is.na(v))) v <- v / exp(mean(base::log(v)))
    pos <- jp_time_pos(d$x)[inc]
    if (ar) {
      sdv <- if (all(is.na(v))) rep(1, n) else sqrt(v)
      gap <- diff(pos)
      out <- jp_stan_sample("joinpoint_ar1", list(
        N = n, M = length(pl$k), P = P, kmax = kmax, C = length(cand),
        B = Bs / sdv, y = (y - center) / sdv, gap = as.array(gap),
        log_prior = as.array(pl$log_prior), k = as.array(pl$k), at = pl$at,
        prior_sigma = sc$sigma
      ), c("sigma", "rho", shared), opt)
    } else {
      U <- jp_whiten_mat(jp_covariance(v, s$autocorrelation, pos = pos))
      Bw <- as.matrix(jp_apply_whiten(U, Bs))
      yw <- drop(jp_apply_whiten(U, y - center))
      out <- jp_stan_sample(
        "joinpoint_normal",
        jp_stan_normal(Bw, yw, pl, kmax, sc$sigma, known),
        c(if (!known) "sigma", shared), opt, fixed = known
      )
    }
  }

  a <- out$draws
  vars <- dimnames(a)[[3L]]
  get <- function(name) {
    j <- which(vars == name | startsWith(vars, paste0(name, "[")))
    matrix(a[, , j], ncol = length(j))
  }
  m <- as.integer(get("placement"))
  coefs <- jp_with_seed(opt$seed, if (counts) {
    jp_coef_counts(st$map, pl, m, get("z"))
  } else if (ar) {
    jp_coef_ar1(Bs / sdv, (y - center) / sdv, gap, pl, m, get("sigma")[, 1L],
                get("rho")[, 1L], P)
  } else {
    jp_coef_normal(Bw, yw, pl, m, if (known) rep(1, length(m)) else {
      get("sigma")[, 1L]
    }, P)
  })
  coefs <- sweep(coefs, 2L, c(sc$level, sc$trend, rep(sc$change, kmax)), "*")
  coefs[, 1L] <- coefs[, 1L] + center
  at <- pl$at[m, seq_len(kmax), drop = FALSE]
  at[at == 0L] <- NA_integer_
  k <- pl$k[m]
  coefs[, -(1:2)][is.na(at)] <- NA_real_
  p_draws <- get("p_number")
  fit <- list(
    data = d, x = x, n = n, kmax = kmax, basis = basis[c("xm", "hm", "hs",
                                                         "cand")],
    prior = sc, p_prior = p_number, placements = length(pl$k),
    models = as.integer(tabulate(pl$k + 1L, kmax + 1L)),
    probability = colMeans(p_draws), p_at = colMeans(get("p_at")),
    draws = list(
      chains = dim(a)[2L], k = k, at = at, coef = coefs, p_number = p_draws,
      sigma = if (!counts && !known) get("sigma")[, 1L],
      rho = if (ar) get("rho")[, 1L],
      cv = if (s$family == "negbin") get("cv")[, 1L]
    )
  )
  fit$k_selected <- which.max(fit$probability) - 1L
  extra <- list(lp = if (!known) get("lp__")[, 1L], z = if (counts) get("z"))
  fit$diagnostics <- jp_bayes_diagnose(fit, s, extra, out)
  fit
}

# Convergence of the parameters and of the main results: R-hat and effective
# sample sizes (Vehtari et al. 2021), and the sampler's own warnings.
jp_bayes_diagnose <- function(fit, s, extra, out) {
  dr <- fit$draws
  ch <- dr$chains
  p <- fit$probability
  # A probability of nearly 0 or 1 has no variation worth a diagnosis, and
  # with known standard errors the probabilities are exact.
  js <- if (!isTRUE(s$known_variance)) which(p > 0.01 & p < 0.99)
  xs <- unique(stats::quantile(fit$x, c(0, 0.5, 1), type = 1, names = FALSE))
  f <- jp_bayes_link(fit, xs)
  v <- c(
    list(lp__ = extra$lp, sigma = dr$sigma, rho = dr$rho, cv = dr$cv),
    if (!is.null(extra$z)) {
      stats::setNames(lapply(seq_len(ncol(extra$z)), function(j) extra$z[, j]),
                      paste0("z", seq_len(ncol(extra$z))))
    },
    stats::setNames(lapply(js, function(j) dr$p_number[, j]),
                    sprintf("P(k = %d)", js - 1L)),
    stats::setNames(lapply(seq_along(xs), function(j) f[, j]),
                    paste0("trend at ", format(xs, trim = TRUE))),
    list(`overall slope` = (f[, length(xs)] - f[, 1L]) /
           (xs[length(xs)] - xs[1L]))
  )
  v <- v[!vapply(v, is.null, logical(1))]
  tab <- do.call(rbind, lapply(names(v), function(nm) {
    m <- matrix(v[[nm]], ncol = ch)
    data.frame(quantity = nm, rhat = posterior::rhat(m),
               ess_bulk = posterior::ess_bulk(m),
               ess_tail = posterior::ess_tail(m))
  }))
  need <- 100 * ch
  # Draws that never change have no R-hat: the worst case, not a good one.
  rhat <- ifelse(is.na(tab$rhat), Inf, tab$rhat)
  low <- pmin(tab$ess_bulk, tab$ess_tail)
  low[is.na(low)] <- 0
  total <- length(dr$k)
  notes <- c(
    if (any(rhat > 1.01)) {
      sprintf(paste0("R-hat is above 1.01 (largest %.3f, %s): the chains ",
                     "disagree and the results are not reliable. Raise ",
                     "`iter_warmup` and `iter_sampling`, and look for a ",
                     "series with too little information or a prior far from ",
                     "the data."),
              max(rhat), tab$quantity[which.max(rhat)])
    },
    if (any(low < need)) {
      sprintf(paste0("The effective sample size is low (%.0f for %s; at ",
                     "least %d wanted): estimates and interval limits are ",
                     "imprecise. Raise `iter_sampling`."),
              min(low), tab$quantity[which.min(low)],
              as.integer(need))
    },
    if (out$divergent > 0) {
      sprintf(paste0("%d of %d transitions diverged: parts of the posterior ",
                     "may be missed. Raise `adapt_delta` (now %s)."),
              as.integer(out$divergent), total,
              format(s$sampler$adapt_delta))
    },
    if (out$max_treedepth > 0) {
      sprintf(paste0("%d of %d transitions reached the maximum tree depth: ",
                     "sampling is slow, and the effective sample size ",
                     "matters more."),
              as.integer(out$max_treedepth), total)
    }
  )
  list(table = tab, divergent = out$divergent,
       max_treedepth = out$max_treedepth, notes = notes)
}

# Draws of the trend on the model scale: one row per draw, one column per x.
jp_bayes_link <- function(fit, x, rows = NULL) {
  dr <- fit$draws
  rows <- rows %||% seq_along(dr$k)
  b <- dr$coef[rows, , drop = FALSE]
  xc <- x - fit$basis$xm
  f <- b[, 1L] + outer(b[, 2L], xc)
  for (j in seq_len(fit$kmax)) {
    at <- dr$at[rows, j]
    i <- which(!is.na(at))
    if (!length(i)) next
    h <- pmax(outer(-fit$basis$cand[at[i]], x, "+"), 0) -
      fit$basis$hm[at[i]] - outer(fit$basis$hs[at[i]], xc)
    f[i, ] <- f[i, , drop = FALSE] + b[i, j + 2L] * h
  }
  f
}

# Draws of the segment slopes: kmax + 1 columns, missing beyond the segments
# of the draw.
jp_bayes_slopes <- function(fit, rows = NULL) {
  dr <- fit$draws
  rows <- rows %||% seq_along(dr$k)
  d <- dr$coef[rows, -(1:2), drop = FALSE]
  hs <- matrix(fit$basis$hs[dr$at[rows, ]], length(rows), fit$kmax)
  first <- dr$coef[rows, 2L] - rowSums(d * hs, na.rm = TRUE)
  out <- matrix(first, length(rows), fit$kmax + 1L)
  for (j in seq_len(fit$kmax)) out[, j + 1L] <- out[, j] + d[, j]
  out
}

# From the model scale to the scale of the response (and back for y).
jp_bayes_response <- function(f, s) {
  if (s$family == "binomial") {
    return(stats::plogis(f) * if (s$type == "percent") 100 else 1)
  }
  if (s$family != "gaussian") {
    return(exp(f) * s$rate_per)
  }
  if (s$log) exp(f) else f
}

#' Bayesian joinpoint models
#'
#' Fits a joinpoint model with an unknown number of joinpoints by Bayesian
#' inference with Stan (Carlin, Gelfand and Smith 1992; Tiwari et al. 2005;
#' Martinez-Beneito et al. 2011). The result is a probability for every
#' number of joinpoints and for a joinpoint at every time point, and trends
#' whose intervals allow for not knowing either.
#'
#' **Software.** The sampler is Stan, through the rstan or the cmdstanr
#' package; the posterior package is needed as well, and rstan needs the BH
#' and RcppEigen packages to compile models. None of them is installed with
#' this package. The Stan program is compiled on first use, which takes about
#' a minute, and reused in the session.
#'
#' **Model.** The trend is a continuous piecewise linear function on the log,
#' logit or linear scale, as in [joinpoint()]. Joinpoints lie on the same
#' grid and follow the same rules (`min_obs_end`, `min_obs_between` and
#' `n_grid` in [jp_control()]). All placements of `kmin` to `kmax` joinpoints
#' are summed in one fit; their probabilities are exact given the few
#' parameters that Stan samples. The change of slope at a joinpoint has a
#' normal prior, see [jp_prior()].
#'
#' The responses are
#' * `family = "gaussian"`: normal errors with an estimated residual
#'   variance, constant or proportional to `se^2`; with
#'   `known_variance = TRUE` the standard errors are taken as they are. The
#'   errors can follow a first order autoregression with a given or an
#'   estimated correlation (uniform prior between 0 and 1, in elapsed time).
#'   Joinpoints and autocorrelation can explain the same pattern; a short
#'   series cannot tell them apart. A series that lies exactly on one of the
#'   trends compared, such as a constant series, has no residual variance to
#'   estimate and is refused, unless the standard errors are known.
#' * `family = "poisson"`, `"binomial"`: `count` with `population` as
#'   exposure or number of trials.
#' * `family = "negbin"`: counts with more variation than Poisson, with the
#'   variance `mu + (cv mu)^2`.
#'
#' **Results.** Quantities that exist whatever the number of joinpoints are
#' averaged over it: the trend, the yearly percent change, the AAPC,
#' predictions and the probability of a joinpoint at each time point.
#' Segments and joinpoint locations need a number and are given for the most
#' probable one. **The most probable number is not certain**: look at the
#' probabilities of all numbers, which every printed result shows, and at
#' [jp_sensitivity()], because they depend on the prior.
#'
#' **Check of the sampler.** A warning is given when R-hat (Vehtari et al.
#' 2021) is above 1.01 or the bulk or tail effective sample size is below 100
#' per chain, for the parameters, the probabilities of the numbers and the
#' trend, and when transitions diverged. No divergent transitions is not
#' enough: a chain that stays at one of two possible locations of a joinpoint
#' gives none, and only R-hat between several chains shows it. So keep at
#' least four chains. A failed chain is an error.
#'
#' **Computing time** grows with the number of placements times the number of
#' observations. Up to 3 joinpoints in 30 years there are 1,843 placements,
#' up to 4 there are 6,688. Close to the default limits (`max_placements`) one
#' series took 3 minutes with normal errors (18,694 placements), and with
#' 4,456 placements 5 minutes with Poisson counts, 11 minutes with negative
#' binomial counts and 12 minutes with estimated autocorrelation, on an
#' Apple M4 laptop with two chains at a time.
#'
#' Covariates, jump and comparability ratio models, a covariance matrix
#' (`vcov`), autocorrelated counts and joinpoints between the grid points are
#' not available here.
#'
#' @inheritParams joinpoint
#' @param data A data frame.
#' @param by Optional character vector of by-variables; every series is
#'   fitted on its own.
#' @param se Optional column of standard errors of `y` (on the original
#'   scale). They give the relative variances, or with `known_variance` the
#'   variances themselves.
#' @param family `"gaussian"`, `"poisson"`, `"binomial"` or `"negbin"`.
#' @param variance `"constant"` or `"se"`; by default `"se"` when standard
#'   errors are given or can be calculated.
#' @param known_variance Take the standard errors as known (`TRUE`) instead
#'   of as relative values multiplied by an estimated variance.
#' @param autocorrelation A number between -1 and 1 or `"estimate"`.
#' @param kmin,kmax Smallest and largest number of joinpoints. `kmax = NULL`
#'   takes the recommended number for the length of the series, lowered with a
#'   message if its placements exceed `max_placements`.
#' @param prior Prior distributions from [jp_prior()].
#' @param backend `"rstan"` or `"cmdstanr"`. `NULL` takes cmdstanr when
#'   CmdStan is installed and rstan otherwise.
#' @param chains,iter_warmup,iter_sampling Number of chains, and of warmup
#'   and kept iterations of each chain.
#' @param cores Number of chains run at the same time.
#' @param seed Random number seed, for reproducible results with the same
#'   backend and version. `NULL` draws one.
#' @param adapt_delta Target acceptance rate of the sampler.
#' @param max_placements Largest number of placements to sum over, those of
#'   all numbers of joinpoints with a positive prior probability: by default
#'   20,000 for normal errors, 5,000 for counts and with estimated
#'   autocorrelation.
#' @param cache_dir Folder in which the compiled program is kept for later
#'   sessions, for example `tools::R_user_dir("joinpoint", "cache")`. `NULL`
#'   keeps it for this session only.
#' @param control Settings from [jp_control()]: the grid, the AAPC ranges and
#'   the levels of the intervals (`alpha_apc`, `alpha_aapc`,
#'   `alpha_joinpoint`) are used.
#' @param ... Not used; arguments of [joinpoint()] that have no Bayesian
#'   counterpart are refused.
#' @return An object of class `jp_bayes`. See [apc.jp_bayes()] for its
#'   results, [autoplot.jp_bayes()] for figures.
#' @references
#' Carlin BP, Gelfand AE, Smith AFM (1992). Hierarchical Bayesian analysis of
#' changepoint problems. Applied Statistics 41:389-405.
#' \doi{10.2307/2347570}
#'
#' Tiwari RC, Cronin KA, Davis W, Feuer EJ, Yu B, Chib S (2005). Bayesian
#' model selection for join point regression with application to age-adjusted
#' cancer rates. Journal of the Royal Statistical Society C 54:919-939.
#' \doi{10.1111/j.1467-9876.2005.00518.x}
#'
#' Martinez-Beneito MA, Garcia-Donato G, Salmeron D (2011). A Bayesian
#' joinpoint regression model with an unknown number of break-points. Annals
#' of Applied Statistics 5:2150-2168. \doi{10.1214/11-AOAS471}
#'
#' Vehtari A, Gelman A, Simpson D, Carpenter B, Buerkner PC (2021).
#' Rank-normalization, folding, and localization: an improved R-hat for
#' assessing convergence of MCMC. Bayesian Analysis 16:667-718.
#' \doi{10.1214/20-BA1221}
#' @seealso [jp_prior()], [jp_sensitivity()], [joinpoint()]
#' @export
#' @examples
#' \dontrun{
#' tb <- subset(us_mortality, cause == "Cancer" & year >= 1969)
#' fit <- jp_bayes(tb, year, rate, kmax = 3, seed = 1)
#' fit
#' aapc(fit)
#' joinpoints(fit, type = "probability")
#' ggplot2::autoplot(fit)
#' }
jp_bayes <- function(data, x, y = NULL, by = NULL, se = NULL, count = NULL,
                     population = NULL,
                     type = c("rate", "crude_rate", "proportion", "percent",
                              "count", "other"),
                     rate_per = 100000,
                     family = c("gaussian", "poisson", "binomial", "negbin"),
                     log = TRUE, variance = NULL, known_variance = FALSE,
                     autocorrelation = 0, kmin = 0, kmax = NULL,
                     exclude = NULL, shift = 0, interval = "Annual",
                     prior = jp_prior(), backend = NULL, chains = 4,
                     iter_warmup = 1000, iter_sampling = 1000, cores = 1,
                     seed = NULL, adapt_delta = 0.9, max_placements = NULL,
                     cache_dir = NULL, control = jp_control(), ...) {
  cl <- match.call()
  if (...length()) {
    nm <- names(match.call(expand.dots = FALSE)$...)
    known <- c("covariates", "jump", "comparability_ratio", "cr_variance",
               "cr_covariance", "vcov", "continuous", "overdispersion",
               "method", "ci_method", "variance_df")
    no <- intersect(nm, known)
    if (length(no)) {
      stop("Not available in Bayesian models: ", toString(no), ".",
           if ("overdispersion" %in% no) " Use `family = \"negbin\"`.",
           call. = FALSE)
    }
    jp_no_dots(...)
  }
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  if (inherits(data, "jp_estimates")) {
    stop("Bayesian models do not use the covariance of jp_survey() ",
         "estimates; give a data frame with their standard errors.",
         call. = FALSE)
  }
  xn <- jp_col(substitute(x), data, "x")
  yn <- jp_col(substitute(y), data, "y")
  sen <- jp_col(substitute(se), data, "se")
  cn <- jp_col(substitute(count), data, "count")
  pn <- jp_col(substitute(population), data, "population")
  byn <- if (is.null(by)) NULL else jp_col(by, data, "by")
  clash <- intersect(byn, c(jp_reserved_names, "probability", "prior",
                            "prob_increase", "draws", "bayes_factor"))
  if (length(clash)) {
    stop("By-variables cannot be named like columns of the result tables; ",
         "rename ", toString(clash), ".", call. = FALSE)
  }
  type <- match.arg(type)
  family <- match.arg(family)
  counts <- family != "gaussian"
  flag <- function(v) isTRUE(v) || isFALSE(v)
  if (!flag(log) || !flag(known_variance)) {
    stop("`log` and `known_variance` must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(yn) && !is.null(cn) && !is.null(pn) && type == "rate") {
    type <- "crude_rate"
  }
  # Zero in any form (0L, a named zero) means independent errors.
  if (is.numeric(autocorrelation) && length(autocorrelation) == 1L &&
      isTRUE(autocorrelation == 0)) {
    autocorrelation <- 0
  }
  if (counts) {
    if (is.null(cn) || is.null(pn) || !is.null(yn) || !is.null(sen) || !log ||
        !identical(autocorrelation, 0) || known_variance) {
      stop("Counts need `count` and `population` (and no `y` or `se`), the ",
           "log or logit scale, independent errors and no `known_variance`.",
           call. = FALSE)
    }
    type <- if (family != "binomial") "crude_rate" else if (type == "percent") {
      "percent"
    } else {
      "proportion"
    }
    variance <- "glm"
  } else {
    variance <- match.arg(
      variance %||% if (!is.null(sen) || (
        type %in% c("crude_rate", "proportion", "percent") && is.null(yn) &&
          !is.null(cn))) "se" else "constant",
      c("constant", "se")
    )
  }
  if (!(identical(autocorrelation, "estimate") ||
        (is.numeric(autocorrelation) && length(autocorrelation) == 1L &&
         isTRUE(abs(autocorrelation) < 1)))) {
    stop("`autocorrelation` must be \"estimate\" or a number in (-1, 1).",
         call. = FALSE)
  }
  if (known_variance && variance != "se") {
    stop("Known variances need standard errors (`se`).", call. = FALSE)
  }
  if (known_variance && !identical(autocorrelation, 0)) {
    stop("Known variances cannot be combined with autocorrelation.",
         call. = FALSE)
  }
  whole <- function(v, lo) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v == round(v) && v >= lo
  }
  if (!whole(kmin, 0) || !(is.null(kmax) || whole(kmax, kmin))) {
    stop("`kmin` and `kmax` must be nonnegative whole numbers with `kmin` ",
         "at most `kmax`.", call. = FALSE)
  }
  max_placements <- max_placements %||%
    if (counts || identical(autocorrelation, "estimate")) 5000 else 20000
  ok <- c(chains = whole(chains, 1), iter_warmup = whole(iter_warmup, 1),
          iter_sampling = whole(iter_sampling, 4), cores = whole(cores, 1),
          max_placements = whole(max_placements, 1),
          seed = is.null(seed) || whole(seed, 1),
          adapt_delta = is.numeric(adapt_delta) && length(adapt_delta) == 1L &&
            isTRUE(adapt_delta > 0 && adapt_delta < 1),
          rate_per = is.numeric(rate_per) && length(rate_per) == 1L &&
            isTRUE(rate_per > 0 && is.finite(rate_per)),
          shift = is.numeric(shift) && length(shift) == 1L && is.finite(shift),
          cache_dir = is.null(cache_dir) ||
            (is.character(cache_dir) && length(cache_dir) == 1L))
  if (!all(ok)) {
    stop("Invalid settings: ", toString(names(ok)[!ok]), ".", call. = FALSE)
  }
  if (!inherits(control, "jp_control") || !inherits(prior, "jp_prior")) {
    stop("`control` must be created by jp_control() and `prior` by ",
         "jp_prior().", call. = FALSE)
  }
  if (chains < 4) {
    message("With fewer than four chains R-hat can miss chains that did not ",
            "find the whole posterior.")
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
  col <- function(nm, i) if (is.null(nm)) NULL else data[[nm]][i]
  labels <- jp_cohort_label(list(by = byn, cohorts = keys), seq_along(groups))
  # The data are checked before the sampler is looked for.
  prepared <- lapply(groups, function(i) {
    tryCatch(jp_prepare(
      x = col(xn, i), r = col(yn, i), se = col(sen, i), count = col(cn, i),
      population = col(pn, i), type = type, variance = variance, log = log,
      rate_per = rate_per, exclude = exclude, shift = shift
    ), error = function(e) conditionMessage(e))
  })
  errs <- vapply(prepared, function(d) {
    if (is.character(d)) d else NA_character_
  }, "")
  if (all(!is.na(errs))) stop(unique(errs), call. = FALSE)
  if (is.null(prior$per) && (log || !is.null(prior$change))) {
    step <- vapply(prepared[is.na(errs)], function(d) {
      stats::median(diff(d$x))
    }, numeric(1))
    if (any(abs(step - 1) > 1e-6) || !identical(interval, "Annual")) {
      message("The prior of the slope changes refers to one unit of `x`. If ",
              "that is not a year, set `per` in jp_prior() (12 when `x` ",
              "counts months).")
    }
  }
  sampler <- list(
    backend = jp_stan_backend(backend), chains = chains,
    iter_warmup = iter_warmup, iter_sampling = iter_sampling, cores = cores,
    seed = seed %||% sample.int(.Machine$integer.max - 1L, 1L),
    adapt_delta = adapt_delta, cache_dir = cache_dir
  )
  settings <- list(
    x = xn, y = yn, se = sen, count = cn, population = pn, type = type,
    rate_per = rate_per, family = family, log = log, variance = variance,
    known_variance = known_variance, autocorrelation = autocorrelation,
    kmin = kmin, kmax = kmax, exclude = exclude, shift = shift,
    interval = interval, prior = prior, sampler = sampler,
    max_placements = max_placements, control = control
  )
  jp_bayes_all(prepared, errs, settings, labels, list(
    call = cl, cohorts = keys, by = byn
  ))
}

# Fits every series; one that cannot be fitted is left out with a warning.
jp_bayes_all <- function(prepared, errs, settings, labels, base) {
  fits <- lapply(seq_along(prepared), function(g) {
    if (!is.na(errs[g])) return(NULL)
    tryCatch(jp_bayes_series(prepared[[g]], c(settings, label = labels[g])),
             error = function(e) {
               errs[g] <<- conditionMessage(e)
               NULL
             })
  })
  if (all(!is.na(errs))) stop(unique(errs), call. = FALSE)
  for (g in which(!is.na(errs))) {
    warning("Cohort ", labels[g], " skipped: ", errs[g], call. = FALSE)
  }
  for (g in which(is.na(errs))) {
    for (nt in fits[[g]]$diagnostics$notes) {
      warning(if (!is.null(base$by)) paste0(labels[g], ": "), nt,
              call. = FALSE)
    }
  }
  skipped <- if (any(!is.na(errs))) {
    cbind(base$cohorts[!is.na(errs), , drop = FALSE],
          reason = errs[!is.na(errs)])
  }
  structure(c(base, list(fits = fits, settings = settings,
                         skipped = skipped)), class = "jp_bayes")
}

#' Sensitivity of a Bayesian joinpoint model to its prior
#'
#' Fits the model again with other prior standard deviations of the slope
#' changes and compares the probabilities of the number of joinpoints and the
#' AAPC. Conclusions that change with the prior are not supported by the data
#' alone.
#'
#' @param object A `jp_bayes` object.
#' @param change Values of `change` for [jp_prior()]; by default half, once
#'   and twice the value of the fit (for a linear model with the default
#'   prior, of each series).
#' @param joinpoints Optional other priors of the number, a list or vector of
#'   values for `joinpoints` in [jp_prior()]; every combination is fitted.
#' @return A data frame with one row per series, prior and number of
#'   joinpoints: `change`, `number_prior`, `joinpoints`, `prior`,
#'   `probability`, and the averaged AAPC of the first range with its limits
#'   (`aapc`, `aapc_lower`, `aapc_upper`).
#' @seealso [jp_prior()]
#' @export
#' @examples
#' \dontrun{
#' tb <- subset(us_mortality, cause == "Cancer" & year >= 1969)
#' fit <- jp_bayes(tb, year, rate, kmax = 3, seed = 1)
#' jp_sensitivity(fit)
#' jp_sensitivity(fit, joinpoints = c("poisson", "uniform"))
#' }
jp_sensitivity <- function(object, change = NULL, joinpoints = NULL) {
  if (!inherits(object, "jp_bayes")) {
    stop("`object` must be a fit of jp_bayes().", call. = FALSE)
  }
  s <- object$settings
  numbers <- as.list(joinpoints %||% list(s$prior$joinpoints))
  if (is.numeric(joinpoints)) numbers <- list(joinpoints)
  labels <- jp_cohort_label(object, seq_along(object$fits))
  rows <- list()
  for (g in seq_along(object$fits)) {
    f <- object$fits[[g]]
    if (is.null(f)) next
    s$kmax <- f$kmax
    for (nb in numbers) {
      for (ch in change %||% (f$prior$shown[1L] * c(0.5, 1, 2))) {
        same <- isTRUE(all.equal(ch, f$prior$shown[1L]))
        p <- s$prior
        # The overall slope keeps its prior, so that only one thing changes.
        p <- jp_prior(ch, p$per, f$prior$shown[2L], p$sigma, nb)
        one <- if (same && identical(nb, s$prior$joinpoints)) {
          f
        } else {
          s$prior <- p
          r <- jp_bayes_series(f$data, c(s, label = labels[g]))
          for (nt in r$diagnostics$notes) {
            warning(labels[g], ", change ", format(ch), ": ", nt,
                    call. = FALSE)
          }
          s$prior <- object$settings$prior
          r
        }
        rg <- utils::head(jp_bayes_ranges(f, s$control), 1L)
        a <- if (length(rg)) {
          jp_bayes_aapc(one, s, rg, NULL)
        } else {
          data.frame(estimate = NA_real_, lower = NA_real_, upper = NA_real_)
        }
        key <- object$cohorts[rep(g, f$kmax + 1L), , drop = FALSE]
        rownames(key) <- NULL
        rows[[length(rows) + 1L]] <- cbind(key, data.frame(
          change = ch,
          number_prior = if (is.character(nb)) nb else "own",
          joinpoints = 0:f$kmax, prior = one$p_prior,
          probability = one$probability, aapc = a$estimate,
          aapc_lower = a$lower, aapc_upper = a$upper
        ))
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
