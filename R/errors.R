# Error structures. The covariance of the model scale response is stored as
# `S`: a vector of variances (diagonal case, possibly all ones for constant
# variance) or a full covariance matrix (autocorrelated errors or a supplied
# variance-covariance matrix). Only relative values matter for estimation:
# the residual variance scale is estimated from the data, as in weighted
# least squares.

# AR(1) correlation rho^|t_i - t_j| of observations at the times `pos`, in
# units of the usual spacing (jp_time_pos).
jp_ar1_corr <- function(n, rho, pos = seq_len(n)) {
  rho^abs(outer(pos, pos, "-"))
}

# Times of the observations of a cohort in units of the usual spacing: the
# median interval between neighboring observations (the lower one of the two
# middle intervals, so that it is an interval of the data). Excluded
# observations are part of `x`, so the included ones on either side of an
# excluded one are two units apart. Whole numbers up to rounding error (dates
# in decimal years) are made exact.
jp_time_pos <- function(x) {
  if (length(x) < 2L) {
    return(rep(0, length(x)))
  }
  pos <- (x - x[1L]) / stats::quantile(diff(x), 0.5, type = 1, names = FALSE)
  whole <- abs(pos - round(pos)) < 1e-6
  ifelse(whole, round(pos), pos)
}

# Builds S for the included observations (at the times `pos`).
jp_covariance <- function(v, rho = 0, vcov = NULL, r = NULL, log = TRUE,
                          pos = seq_along(v)) {
  n <- length(v)
  sd <- if (all(is.na(v))) rep(1, n) else sqrt(v)
  if (!is.null(vcov)) {
    if (!is.matrix(vcov) || any(dim(vcov) != n)) {
      stop("`vcov` must be an n x n matrix matching the included ",
           "observations.", call. = FALSE)
    }
    if (!isSymmetric(unname(vcov)) || any(diag(vcov) <= 0) ||
        all(vcov == 0)) {
      stop("`vcov` must be symmetric with positive diagonal.", call. = FALSE)
    }
    # A covariance estimated from fewer degrees of freedom than observations
    # is singular and has no inverse to weight the observations with.
    ev <- eigen(stats::cov2cor(unname(vcov)), TRUE, only.values = TRUE)$values
    if (ev[n] <= 1e-10 * ev[1L]) {
      stop("`vcov` is not positive definite. A covariance between years ",
           "needs more degrees of freedom (for a survey, sampling units ",
           "less strata) than years; see `smooth` in jp_survey().",
           call. = FALSE)
    }
    return(if (log) vcov / outer(r, r) else vcov)
  }
  if (rho != 0) {
    return(outer(sd, sd) * jp_ar1_corr(n, rho, pos))
  }
  sd^2
}

# Weight (inverse covariance) representation used by the fitting code.
# The weight matrix W = S^-1 and its Cholesky factor U (U'U = W) of the
# last covariance matrix are cached: a fit factors the same matrix many
# times, at a cost cubic in the number of observations.
jp_cov_cache <- new.env(parent = emptyenv())

jp_cov_factors <- function(S) {
  if (!identical(S, jp_cov_cache$S)) {
    W <- chol2inv(chol(S))
    jp_cov_cache$U <- chol(W)
    jp_cov_cache$W <- W
    jp_cov_cache$S <- S
  }
  jp_cov_cache
}

# TRUE for a covariance matrix whose scale is known (it is not multiplied by
# an estimated residual variance).
jp_known_scale <- function(S) isTRUE(attr(S, "known_scale"))

# Covariance with the uncertainty of a comparability ratio shared by the old
# coding observations (indicator u): s R + v u u', v known.
jp_shared_cov <- function(s, R, v, u) s * R + v * tcrossprod(u)

# The scale s of that covariance at which the weighted residual sum of
# squares `rss(s)` equals its degrees of freedom. The update multiplies s by
# rss(s) / df; s rss(s) increases with s, so it converges monotonically, but
# slowly when most of rss(s) comes from the known part and hardly depends on
# s. The root is then bracketed (rss decreases with s, to zero) and found on
# the scale of log(s). NA when s is zero or negligible against v (an exact
# fit).
jp_shared_scale <- function(rss, df, s, v) {
  for (it in seq_len(100L)) {
    if (!is.finite(s) || s <= 1e-10 * v) {
      return(NA_real_)
    }
    r <- rss(s) / df
    s <- s * r
    if (abs(r - 1) < 1e-8) {
      return(if (is.finite(s) && s > 1e-10 * v) s else NA_real_)
    }
  }
  f <- function(l) rss(exp(l)) - df
  low <- log(1e-10 * v)
  a <- b <- log(s)
  while (f(a) < 0) {
    if (a <= low) {
      return(NA_real_)
    }
    b <- a
    a <- max(a - 1, low)
  }
  while (f(b) > 0) {
    a <- b
    b <- b + 1
  }
  if (a == b) s else exp(stats::uniroot(f, c(a, b), tol = 1e-10)$root)
}

# Marks the covariance of estimates whose sampling variance is known
# (`known_variance`), itself estimated with `df` degrees of freedom. NULL for
# every other covariance.
jp_known_variance <- function(S, df) {
  structure(S, known_scale = TRUE, variance_df = df)
}
jp_variance_df <- function(S) attr(S, "variance_df")

jp_weights <- function(S) {
  if (is.matrix(S)) jp_cov_factors(S)$W else 1 / as.vector(S)
}

jp_subset_cov <- function(S, idx) {
  if (is.matrix(S)) S[idx, idx, drop = FALSE] else S[idx]
}

# Whitening transform U with U' U = W, so that U e has identity covariance.
jp_whiten_mat <- function(S) {
  if (is.matrix(S)) {
    jp_cov_factors(S)$U
  } else {
    1 / sqrt(as.vector(S))
  }
}

jp_apply_whiten <- function(U, A) {
  if (is.matrix(U)) U %*% A else A * U
}

jp_unwhiten <- function(U, A) {
  if (is.matrix(U)) backsolve(U, A) else A / U
}

# Restricted maximum likelihood estimate of the correlation of AR(1) errors
# at the times `pos` (Cheang and Reinsel 2000), given a joinpoint model. The
# residuals of a regression are less correlated than its errors, the more so
# the more parameters are fitted; the restricted likelihood is that of the
# n - rank(X) contrasts of the responses free of the regression coefficients.
# Each joinpoint adds its derivative, a step at the joinpoint, to the design,
# so that its estimation counts as well. The estimate is truncated at zero
# and at 0.99; without residual variation it is zero.
#
# `shared` holds the known variance v of a comparability ratio shared by the
# old coding observations u: the covariance is then s R(rho) + v u u' with
# the scale s unknown. Whitened by R(rho), the contrasts have the variance
# s + b'b along b = sqrt(v) K'u and s in the other directions, and the
# likelihood is maximized over s for each rho.
jp_reml_rho <- function(x, y, sd, tau, extra, pos, tol = 0, shared = NULL) {
  step <- outer(x, tau, function(a, b) (a > b) + (a == b) / 2)
  X <- cbind(jp_design(x - mean(x), tau - mean(x), extra), step) / sd
  # Scaled columns: the rank does not depend on the units of x.
  X <- sweep(X, 2L, pmax(sqrt(colSums(X^2)), .Machine$double.xmin), "/")
  qx <- qr(X)
  m <- length(y) - qx$rank
  if (m < 2L) {
    return(0)
  }
  K <- qr.Q(qx, complete = TRUE)[, -seq_len(qx$rank), drop = FALSE]
  w <- drop(crossprod(K, y / sd))
  if (sum(w^2) <= tol) {
    return(0)
  }
  lag <- abs(outer(pos, pos, "-"))
  b <- if (!is.null(shared)) sqrt(shared$v) * crossprod(K, shared$u / sd)
  crit <- function(r) {
    C <- chol(crossprod(K, r^lag %*% K))
    a <- backsolve(C, w, transpose = TRUE)
    det <- 2 * sum(log(diag(C)))
    if (is.null(b)) {
      return(det + m * log(sum(a^2)))
    }
    b <- backsolve(C, b, transpose = TRUE)
    bb <- sum(b^2)
    along <- if (bb > 0) sum(a * b)^2 / bb else 0
    rest <- max(sum(a^2) - along, .Machine$double.xmin)
    nll <- function(ls) {
      s <- exp(ls)
      (m - 1) * ls + rest / s + log(s + bb) + along / (s + bb)
    }
    lim <- log(c(rest / m, max(rest / (m - 1), along - bb)))
    det + stats::optimize(nll, lim, tol = 1e-8)$objective
  }
  # The likelihood can have more than one maximum: a grid finds the best.
  grid <- c(seq(0, 0.95, by = 0.05), 0.99)
  v <- vapply(grid, crit, numeric(1))
  i <- which.min(v)
  best <- stats::optimize(crit, grid[c(max(i - 1L, 1L),
                                       min(i + 1L, length(grid)))])
  if (best$objective < v[1L]) best$minimum else 0
}

# Two step estimate of the autocorrelation. The first value is given the
# largest model, fitted under independence, whose joinpoints cannot leave a
# change of trend in the residuals; it is still too small when autocorrelated
# errors were taken for joinpoints. The models are then fitted and compared
# by the weighted BIC under this value, and the estimate is repeated given
# the selected one. `search(S, ks)` returns the best joinpoints for each k,
# `share(S)` adds the variance `shared` of a comparability ratio to S.
jp_fit_rho <- function(x, y, v, r, log, pos, extra, kmin, kmax, search,
                       share = identity, shared = NULL) {
  S0 <- jp_covariance(v, 0, NULL, r, log)
  sd <- sqrt(S0)
  tol <- jp_tiny(1 / sd, y, x, extra)
  ks <- kmin:kmax
  tau <- Filter(Negate(is.null), rev(search(share(S0), ks)))
  if (!length(tau)) {
    return(0)
  }
  rho <- jp_reml_rho(x, y, sd, tau[[1L]], extra, pos, tol, shared)
  S1 <- share(jp_covariance(v, rho, NULL, r, log, pos))
  models <- lapply(Filter(Negate(is.null), search(S1, ks)), function(t) {
    c(list(k = length(t)), jp_fit_fixed(x, y, S1, t, extra))
  })
  w <- jp_criteria(x, y, S1, models, "wbic", extra)$wbic
  jp_reml_rho(x, y, sd, models[[which.min(w)]]$tau, extra, pos, tol,
              shared)
}

# `autocorrelation = "nci"`: the lag one autocorrelation of the residuals of
# the model with the maximum number of joinpoints fitted under independence.
# The NCI Joinpoint help names this model for its estimate and refers to
# section 2.3 of Kim et al. (2000). Residuals are standardized by the heteroscedastic weights
# first. The estimate is truncated to (-0.99, 0.99).
#
# With excluded observations the included ones are `gaps` time steps apart
# (positions in the time sequence), and their correlation is rho^gap, the
# model used to build the covariance. rho is then the maximum of the
# Gaussian AR(1) likelihood of the residuals at these gaps (profiled over
# the innovation variance). When every gap is even, rho and -rho give the
# same covariance of the included observations, and the nonnegative value
# is used.
jp_estimate_rho <- function(wresid, tol = 0, gaps = NULL) {
  e <- wresid - mean(wresid)
  n <- length(e)
  if (n < 3 || sum(e^2) <= tol) {
    return(0)
  }
  if (is.null(gaps) || all(gaps == 1)) {
    rho <- sum(e[-1] * e[-n]) / sum(e^2)
    return(max(min(rho, 0.99), -0.99))
  }
  nll <- function(r) {
    rg <- r^gaps
    v <- 1 - rg^2
    ss <- e[1L]^2 + sum((e[-1L] - rg * e[-n])^2 / v)
    n * log(ss / n) + sum(log(v))
  }
  # Uneven gaps can give the likelihood a maximum on either side of zero:
  # every minimum of `nll` on a grid is refined and the best one is taken.
  grid <- seq(if (all(gaps %% 2 == 0)) 0 else -99, 99) / 100
  v <- vapply(grid, nll, numeric(1))
  m <- length(grid)
  at <- which(v <= c(Inf, v[-m]) & v <= c(v[-1L], Inf))
  best <- lapply(at, function(i) {
    o <- stats::optimize(nll, grid[c(max(i - 1L, 1L), min(i + 1L, m))],
                         tol = 1e-8)
    if (o$objective < v[i]) c(o$minimum, o$objective) else c(grid[i], v[i])
  })
  best[[which.min(vapply(best, `[`, numeric(1), 2L))]][1L]
}
